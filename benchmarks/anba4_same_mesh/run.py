"""ASM's solid section against ANBA4 on the same meshes: 6 x 6, mass, centres and 3D stresses.

    python benchmarks/anba4_same_mesh/run.py            # ASM; ANBA4 too where it is available
    python benchmarks/anba4_same_mesh/run.py --anba4    # fail if ANBA4 cannot be run

Cases: the published BECAS and VABS sections of ``benchmarks/vabs_becas`` and the composite
sections built for ``benchmarks/becas_same_mesh``. Each is cut into straight-sided ``T6``
triangles (``external.anba4.straight_t6``), the mesh ANBA4 solves with quadratic Lagrange
elements, and both codes solve that mesh. A second set refines the mesh: ANBA4 on finer
triangle meshes against ASM converged on quadratic quadrilaterals.

ANBA4 (GPL-3.0) and DOLFIN are never part of this repository. With ``ANBA4_PYTHON`` naming an
interpreter that has them (``ANBA4_VERSION`` its git commit), each mesh is run through ASM's
driver ``external/run_anba4.py`` and the numbers are stored in ``anba4_reference.json`` with
their ``_provenance`` and a fingerprint of each input. Without ANBA4 the stored numbers are
used, so ``RESULTS.md`` can be regenerated and ``tests/test_benchmark_anba4_same_mesh.py`` can
gate every case anywhere.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, List

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "vabs_becas"))
sys.path.insert(0, str(HERE.parent / "becas_same_mesh"))

from anisotropic_section_model.axes import _mass_matrix_swapped  # noqa: E402
from anisotropic_section_model.external.anba4 import (  # noqa: E402
    ANBA4_FROM_ASM, anba4_python, cell_mean_stresses, run_anba4, straight_t6, write_anba4)
from anisotropic_section_model.solid import SolidSectionAnalysis  # noqa: E402

import becas_cases  # noqa: E402
import cases as vabs_cases  # noqa: E402

REFERENCE = HERE / "anba4_reference.json"
WORK = HERE / "_work"

#: case -> (builder(n, kind), element kind of the level-1 mesh before it is cut, description)
CASES: Dict[str, tuple] = {
    "S1": (vabs_cases.s1, "Q4", "BECAS user guide isotropic square"),
    "S2": (vabs_cases.s2, "Q4", "BECAS user guide two-material square"),
    "S3_22.5": (vabs_cases.s3(22.5), "Q4", "BECAS user guide orthotropic square, 22.5 deg"),
    "C2": (vabs_cases.c2, "Q8", "BECAS user guide half tube"),
    "tube": (vabs_cases.tube, "Q8", "Chen et al. thick aluminium tube"),
    "pipe": (vabs_cases.pipe, "Q8", "Yu et al. multi-layer composite pipe"),
    "layered_cylinder": (lambda n, kind: becas_cases.layered_cylinder(n), "Q8", "layered composite cylinder"),
    "box_cus": (lambda n, kind: becas_cases.box_cus(n), "Q8", "CUS box beam"),
    "box_cas": (lambda n, kind: becas_cases.box_cas(n), "Q8", "CAS box beam"),
    "mh104": (lambda n, kind: becas_cases.mh104(n), "Q8", "MH-104-style two-web blade section"),
}
#: cases refined for the converged comparison, and the refinement levels
CONVERGED = {"S3_22.5": (1, 2, 4), "C2": (1, 2, 4), "pipe": (1, 2, 4), "box_cus": (1, 2, 4),
             "box_cas": (1, 2, 4)}
ASM_CONVERGED_LEVEL = 4
#: the general load whose stresses are compared, ANBA4 order [Fx, Fy, Fz, Mx, My, Mz], scaled per case
LOAD_SHAPE = (0.3, -0.2, 1.0, 0.25, -0.4, 0.15)
#: stresses are stored for at most this many cells per case, evenly spread
MAX_CELLS = 96
SIGNIFICANT = 1e-6


def mesh_for(case: str, n: int = 1):
    build, kind, _ = CASES[case]
    return straight_t6(build(n, kind))


def size_of(mesh) -> float:
    return float(np.ptp(mesh.nodes, axis=0).max())


def load_for(K) -> List[float]:
    """The general load for a case: ``LOAD_SHAPE`` scaled so each part strains the section
    about equally (forces by ``K_ii``, moments by ``K_ii`` too, in ANBA4's order)."""
    d = np.sqrt(np.abs(np.diag(np.asarray(K))))
    return [float(s * d[i] ** 2 * 1e-3) for i, s in enumerate(LOAD_SHAPE)]


def sampled_cells(n_cells: int) -> List[int]:
    if n_cells <= MAX_CELLS:
        return list(range(n_cells))
    return sorted({int(round(v)) for v in np.linspace(0, n_cells - 1, MAX_CELLS)})


def fingerprint(path: Path) -> Dict:
    """What identifies a driver input across machines (as ``becas_same_mesh``): the SHA-256 of
    its integers (cells, material numbers) and three sums of its reals (coordinates, constants,
    angles), compared to a relative 1e-10."""
    d = json.loads(path.read_text())
    ints = json.dumps([d["cells"], d["material"], d["degree"], d["quadrature_degree"]])
    reals = np.concatenate([np.ravel(d["nodes"]), np.ravel([m["props"] + [m["rho"]] for m in d["materials"]]),
                            np.ravel(d["fibre"]), np.ravel(d["plane"])])
    w = np.arange(1, len(reals) + 1)
    return {"ints_sha256": hashlib.sha256(ints.encode()).hexdigest(), "reals": int(len(reals)),
            "sums": [float(reals.sum()), float(np.abs(reals).sum()), float((w * reals).sum())]}


def fingerprints_match(a: Dict, b: Dict, rtol: float = 1e-10) -> bool:
    if a["ints_sha256"] != b["ints_sha256"] or a["reals"] != b["reals"]:
        return False
    scale = max(abs(a["sums"][1]), 1.0)
    return bool(np.allclose(a["sums"], b["sums"], rtol=rtol, atol=rtol * scale))


def asm(mesh, load=None, cells=None) -> Dict:
    t = time.perf_counter()
    a = SolidSectionAnalysis(mesh)
    p = list(ANBA4_FROM_ASM)
    out = dict(K=a.stiffness[np.ix_(p, p)].tolist(), M=_mass_matrix_swapped(a.mass_properties).tolist(),
               shear_centre=list(a.shear_centre), tension_centre=list(a.tension_centre),
               elements=len(mesh.elements), nodes=int(mesh.nodes.shape[0]), dof=a.n_dof)
    if load is not None:
        for ref in ("global", "local"):
            out[ref] = cell_mean_stresses(a, load, ref)[cells].tolist()
    out["seconds"] = time.perf_counter() - t
    return out


def centres_from_K(K) -> Dict[str, List[float]]:
    """Shear and tension centres from a 6 x 6 in ANBA4's order (as ANBA4's ``utils``)."""
    C = np.linalg.inv(np.asarray(K))
    x = C[3, 3] * C[4, 4] - C[3, 4] ** 2
    return {"shear_centre": [-C[1, 5] / C[5, 5], C[0, 5] / C[5, 5]],
            "tension_centre": [(C[2, 4] * C[3, 3] - C[2, 3] * C[3, 4]) / x,
                               (C[2, 4] * C[3, 4] - C[2, 3] * C[4, 4]) / x]}


def scaled(K, R) -> float:
    K, R = np.asarray(K, float), np.asarray(R, float)
    d = np.sqrt(np.abs(np.outer(np.diag(R), np.diag(R))))
    return float((np.abs(K - R) / d).max())


def worst_term(K, R) -> Dict:
    K, R = np.asarray(K, float), np.asarray(R, float)
    d = np.sqrt(np.abs(np.outer(np.diag(R), np.diag(R))))
    best = dict(term="", rel=0.0)
    for i in range(6):
        for j in range(i, 6):
            if abs(R[i, j]) / d[i, j] > SIGNIFICANT and abs(K[i, j] / R[i, j] - 1) >= abs(best["rel"]):
                best = dict(term=f"K{i + 1}{j + 1}", rel=float(K[i, j] / R[i, j] - 1))
    return best


def stress_error(A, R) -> float:
    """Largest stress difference over the stored cells, relative to the largest stress there."""
    A, R = np.asarray(A), np.asarray(R)
    return float(np.abs(A - R).max() / np.abs(R).max())


def run_one(case: str, n: int, stored: Dict, key: str, can_run: bool, with_stress: bool) -> Dict:
    mesh = mesh_for(case, n)
    with tempfile.TemporaryDirectory() as tmp:
        probe = write_anba4(mesh, Path(tmp) / "probe.json")
        fp = fingerprint(probe)
    n_cells = len(mesh.elements)
    cells = sampled_cells(n_cells) if with_stress else None
    a0 = SolidSectionAnalysis(mesh)
    p = list(ANBA4_FROM_ASM)
    load = load_for(a0.stiffness[np.ix_(p, p)]) if with_stress else None
    if can_run:
        WORK.mkdir(exist_ok=True)
        inp = write_anba4(mesh, WORK / f"{key}.json", loads=[load] if load else [])
        r = run_anba4(inp, WORK / f"{key}.out.json")
        entry = dict(K=r["K"], M=r["M"], cells=r["cells"], vertices=r["vertices"], seconds=r["seconds"],
                     fingerprint=fp, program_version=r["program_version"], runtime=r.get("runtime", ""))
        if load:
            entry.update(load=load, stress_cells=cells,
                         **{ref: [[float(f"{x:.13g}") for x in r["loads"][0][ref][c]] for c in cells]
                            for ref in ("global", "local")})
        stored[key] = entry
    return dict(mesh=mesh, cells=cells, load=load, fingerprint=fp, n_cells=n_cells)


def run(require: bool = False) -> Dict:
    stored = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    can_run = anba4_python() is not None
    if require and not can_run:
        raise SystemExit("ANBA4 cannot be run here: set ANBA4_PYTHON to an interpreter with anba4 and dolfin")
    out: Dict = {"same_mesh": {}, "converged": {}}
    for case in CASES:
        info = run_one(case, 1, stored, case, can_run, with_stress=True)
        ref = stored.get(case)
        row = dict(description=CASES[case][2], cells=info["n_cells"])
        if ref is not None:
            A = asm(info["mesh"], ref.get("load"), ref.get("stress_cells"))
            c = centres_from_K(ref["K"])
            size = size_of(info["mesh"])
            row.update(
                same_input=fingerprints_match(info["fingerprint"], ref["fingerprint"]),
                K_max_scaled=scaled(A["K"], ref["K"]), K_worst=worst_term(A["K"], ref["K"]),
                M_max_scaled=scaled(A["M"], ref["M"]),
                shear_centre=dict(asm=A["shear_centre"], anba4=c["shear_centre"],
                                  diff_over_size=float(np.hypot(*np.subtract(A["shear_centre"], c["shear_centre"])) / size)),
                tension_centre=dict(asm=A["tension_centre"], anba4=c["tension_centre"],
                                    diff_over_size=float(np.hypot(*np.subtract(A["tension_centre"], c["tension_centre"])) / size)),
                stress_global=stress_error(A["global"], ref["global"]),
                stress_local=stress_error(A["local"], ref["local"]),
                asm_seconds=A["seconds"], anba4_seconds=ref["seconds"])
        out["same_mesh"][case] = row
        print(f"{case}: same mesh done", flush=True)
    for case, levels in CONVERGED.items():
        build, kind, _ = CASES[case]
        a = SolidSectionAnalysis(build(ASM_CONVERGED_LEVEL, "Q8"))
        p = list(ANBA4_FROM_ASM)
        K_asm = a.stiffness[np.ix_(p, p)]
        rows = []
        for n in levels:
            key = f"{case}@{n}"
            if n == 1:
                ref = stored.get(case)
            else:
                run_one(case, n, stored, key, can_run, with_stress=False)
                ref = stored.get(key)
            if ref is None:
                continue
            same = SolidSectionAnalysis(mesh_for(case, n)).stiffness[np.ix_(p, p)]
            rows.append(dict(level=n, cells=ref["cells"], anba4_vs_asm_converged=scaled(ref["K"], K_asm),
                             worst=worst_term(ref["K"], K_asm), anba4_vs_asm_same_mesh=scaled(same, ref["K"])))
        out["converged"][case] = dict(asm_level=ASM_CONVERGED_LEVEL, asm_elements=len(a.mesh.elements), rows=rows)
        print(f"{case}: converged done", flush=True)
    if can_run:
        stored["_provenance"] = dict(
            program="ANBA4", version=next((v["program_version"] for k, v in stored.items()
                                           if not k.startswith("_") and v.get("program_version")), ""),
            source="https://github.com/ANBA4/anba4", runtime=next((v.get("runtime") for k, v in stored.items()
                                                       if not k.startswith("_") and v.get("runtime")), ""),
            recorded=datetime.date.today().isoformat(),
            command="python benchmarks/anba4_same_mesh/run.py --anba4",
            driver="src/anisotropic_section_model/external/run_anba4.py")
        REFERENCE.write_text(json.dumps(stored, indent=1))
    (HERE / "results.json").write_text(json.dumps(out, indent=1))
    (HERE / "RESULTS.md").write_text(report(out))
    return out


def report(out: Dict) -> str:
    lines = ["# ASM solid section against ANBA4 on the same meshes: results", "",
             "Generated by `run.py`. Both codes solve the same straight-sided `T6` mesh "
             "(`external.anba4.straight_t6` of the case's level-1 mesh). `K` and `M` are in ANBA4's "
             "order `[Fx, Fy, Fz, Mx, My, Mz]`; `max scaled` is `|X_ij(ASM) - X_ij(ANBA4)| / "
             "sqrt(X_ii X_jj)` over all 36 terms. Centres are ASM's against those of ANBA4's 6 x 6, "
             "as a fraction of the section size. Stresses are cell means for one general load, "
             "the largest difference over the stored cells relative to the largest stress there, "
             "in section axes (`global`) and material axes (`local`).", "",
             "## Same mesh", "",
             "| case | cells | K max scaled | worst term | M max scaled | shear centre | tension centre | stress global | stress local |",
             "|---|---|---|---|---|---|---|---|---|"]
    for case, r in out["same_mesh"].items():
        if "K_max_scaled" not in r:
            lines.append(f"| {case} | {r['cells']} | not run | | | | | | |")
            continue
        w = r["K_worst"]
        lines.append(f"| {case} | {r['cells']} | {r['K_max_scaled']:.1e} | {w['term']} {w['rel']:.1e} | "
                     f"{r['M_max_scaled']:.1e} | {r['shear_centre']['diff_over_size']:.1e} | "
                     f"{r['tension_centre']['diff_over_size']:.1e} | {r['stress_global']:.1e} | "
                     f"{r['stress_local']:.1e} |")
    lines += ["", "## Converged", "",
              "ANBA4 on refined triangle meshes (level n cuts each cell of the case's builder n x n "
              f"times finer) against ASM on quadratic quadrilaterals at level {ASM_CONVERGED_LEVEL}: "
              "the two codes converge to the same 6 x 6.", "",
              "| case | level | cells | ANBA4 vs ASM converged, max scaled | worst term | same mesh, max scaled |",
              "|---|---|---|---|---|---|"]
    for case, c in out["converged"].items():
        for row in c["rows"]:
            lines.append(f"| {case} | {row['level']} | {row['cells']} | {row['anba4_vs_asm_converged']:.1e} | "
                         f"{row['worst']['term']} {row['worst']['rel']:+.2e} | {row['anba4_vs_asm_same_mesh']:.1e} |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    run(require="--anba4" in sys.argv)
