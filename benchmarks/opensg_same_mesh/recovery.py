"""ASM's stresses, thermal loads and failure exposures against OpenSG's, on ANBA4's meshes.

    python benchmarks/opensg_same_mesh/recovery.py            # compare with the recorded numbers
    python benchmarks/opensg_same_mesh/recovery.py --opensg   # rerun OpenSG (OPENSG_PYTHON) and record it

``run.py`` shows that the two codes solve the same section problem. This compares what is
recovered from it, on the ten straight ``T6`` meshes of ``benchmarks/anba4_same_mesh``, so ASM,
ANBA4 and OpenSG are compared on one set of meshes. OpenSG gets the material constants and
each element's material axes (``write_opensg_section(material_axes=True)``) and turns them
itself.

- **Stresses** under each of the six section forces alone, as cell means in section axes.
  Combined into ANBA4's stored general load they are compared with ANBA4's stresses as well.
- **Thermal**: a uniform change with generic expansion coefficients (``expansion``): the free
  beam's extension, curvatures and twist, and its residual stresses.
- **Failure**: Tsai-Wu, Hashin and maximum stress at integration points, for the general load
  without its shear forces, with generic strengths (``strengths``).

Two differences of definition are taken into account, and measured:

- *The excess of a shear force.* The stresses OpenSG recovers under ``V_y`` or ``V_z`` integrate
  to the applied shear, but also to an axial force, moments and a torque that were not applied
  (on a section whose couplings or origin allow it). OpenSG's changelog (2.2) names this
  "classical excess" and says VABS 4.1 has the same. ASM's and ANBA4's fields carry the applied
  forces only. The excess is integrated from OpenSG's own field (``excess``) and the stresses it
  carries, by OpenSG's own unit solutions, are taken off before comparing.
- *The thermal shear strain.* OpenSG returns no thermal shear force for a Timoshenko beam, so
  only the four classical free strains are compared. The residual stresses need no such care.

OpenSG's ``tsai_wu`` uses the Hoffman interaction terms ``F12 = F33 - F11 - F22`` (as
SwiftComp), laminate-constitutive-model's ``"hoffman"``; its ``hashin`` takes ``S12`` for both
longitudinal shears.
"""

from __future__ import annotations

import argparse
import datetime
import importlib.util
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Dict, List

import numpy as np

HERE = Path(__file__).resolve().parent
ANBA4 = HERE.parent / "anba4_same_mesh"

from laminate_constitutive_model import HygrothermalProperties, HygrothermalState, StrengthProperties3D  # noqa: E402

from anisotropic_section_model import ply_failure  # noqa: E402
from anisotropic_section_model.external import opensg as osg  # noqa: E402
from anisotropic_section_model.external.anba4 import STRESS_FROM_ASM, cell_mean_stresses, from_anba4, to_anba4  # noqa: E402
from anisotropic_section_model.solid import SolidSectionAnalysis  # noqa: E402


def _module(name: str, path: Path):
    """A benchmark's ``run.py`` under its own name, leaving ``sys.path`` as it was."""
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, path)
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        before = list(sys.path)
        try:
            spec.loader.exec_module(mod)
        finally:
            sys.path[:] = before
    return sys.modules[name]


anba4_run = _module("anba4_same_mesh_run", ANBA4 / "run.py")

REFERENCE = HERE / "opensg_recovery_reference.json"
WORK = HERE / "_work" / "recovery"
CASES = list(anba4_run.CASES)
FORCES = ("N", "M_y", "M_z", "V_y", "V_z", "T")
CLASSICAL = list(osg.CLASSICAL_STRAINS)
SHEAR = [3, 4]
DELTA_T = -100.0
CRITERIA = ("tsai_wu", "hashin", "max_stress")
#: cells whose stresses are stored, and integration points whose failure is stored, per case
MAX_CELLS, MAX_POINTS = 32, 48


# ------------------------------------------------------------------ inputs (generic, ours)
def expansion(material, number: int) -> HygrothermalProperties:
    """Generic expansion coefficients [1/K]: isotropic, different for each material of the
    section, or a fibre composite's."""
    if material.E1 == material.E2 == material.E3:
        a = 12e-6 * (1.0 + 0.5 * number)
        return HygrothermalProperties(a, a, a)
    return HygrothermalProperties(1e-6, 30e-6, 25e-6)


def strengths(material) -> StrengthProperties3D:
    """Generic strengths in proportion to the material's moduli, all nine different."""
    m = material
    return StrengthProperties3D(Xt=0.020 * m.E1, Xc=0.012 * m.E1, Yt=0.005 * m.E2, Yc=0.020 * m.E2,
                                Zt=0.004 * m.E3, Zc=0.018 * m.E3, S12=0.015 * m.G12, S13=0.013 * m.G13,
                                S23=0.011 * m.G23)


def mesh_for(case: str):
    mesh = anba4_run.mesh_for(case)
    for k, (m, mat) in enumerate(sorted(mesh.materials.items())):
        mesh.materials[m] = replace(mat, hygrothermal=expansion(mat, k))
    return mesh


def loads_for(general: np.ndarray) -> np.ndarray:
    """The six section forces one at a time, each at its size in the general load."""
    return np.diag(general)


def failure_load(general: np.ndarray) -> np.ndarray:
    f = np.array(general, float)
    f[SHEAR] = 0.0
    return f


# ------------------------------------------------------------------ fields
def carried_forces(case: Dict) -> np.ndarray:
    """The section forces (engine order) that a recovered stress field integrates to."""
    s, w = case["stress"], case["weight"]
    y, z = case["points"][:, 0], case["points"][:, 1]
    return np.array([w @ s[:, 0], w @ (s[:, 0] * z), -w @ (s[:, 0] * y), w @ s[:, 5], w @ s[:, 4],
                     w @ (s[:, 4] * y - s[:, 5] * z)])


def cell_means(case: Dict, cells: List[int]) -> np.ndarray:
    e, w = case["element"], case["weight"]
    n = int(e.max()) + 1
    area = np.bincount(e, w, n)
    return np.column_stack([np.bincount(e, w * case["stress"][:, k], n) / area for k in range(6)])[cells]


def natural(mesh, e: int, point) -> np.ndarray:
    """Natural coordinates of a point of a straight triangle."""
    a, b, c = mesh.nodes[mesh.elements[e][:3]]
    return np.linalg.solve(np.column_stack([b - a, c - a]), np.asarray(point)[:2] - a)


def sample(n: int, most: int) -> List[int]:
    return sorted({int(round(v)) for v in np.linspace(0, n - 1, min(n, most))})


# ------------------------------------------------------------------ OpenSG side
def _round(x) -> list:
    return [[float(f"{v:.12g}") for v in row] for row in np.atleast_2d(x)]


def write_inputs(case: str, mesh, general: np.ndarray, folder: Path) -> Dict[str, Path]:
    unit = loads_for(general)
    loads = [*unit, np.zeros(6)]
    st = {m: strengths(mat) for m, mat in mesh.materials.items()}
    out = {"recovery": osg.write_opensg_section(mesh, folder / f"{case}.yaml", material_axes=True, loads=loads,
                                                delta_temperature=[0.0] * 6 + [DELTA_T])}
    for c in CRITERIA:
        out[c] = osg.write_opensg_section(mesh, folder / f"{case}_{c}.yaml", material_axes=True,
                                          loads=[failure_load(general)], strengths=st, criterion=c)
    return out


def record_case(case: str, general: np.ndarray) -> Dict:
    mesh = mesh_for(case)
    paths = write_inputs(case, mesh, general, WORK)
    r = osg.run_opensg(paths["recovery"])
    cells = sample(len(mesh.elements), MAX_CELLS)
    out = dict(version=r["version"], load=general.tolist(), cells=cells, const_law=_round(r["const_law"]),
               stress=[_round(cell_means(c, cells)) for c in r["cases"][:6]],
               carried=_round([carried_forces(c) for c in r["cases"][:6]]),
               thermal_strains=[float(v) for v in r["thermal"]["strains"]],
               thermal_stress=_round(cell_means(r["cases"][6], cells)), failure={},
               input_sha256={k: osg.input_sha256(p) for k, p in paths.items()})
    for c in CRITERIA:
        f = osg.run_opensg(paths[c])["cases"][0]
        pts = sample(len(f["element"]), MAX_POINTS)
        out["failure"][c] = dict(element=[int(f["element"][p]) for p in pts], points=_round(f["points"][pts]),
                                 exposure=[float(f"{1.0 / f['sr'][p]:.12g}") for p in pts])
    print(f"  {case}: done", flush=True)
    return out


def record() -> Dict:
    anba = json.loads((ANBA4 / "anba4_reference.json").read_text())
    WORK.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        rows = list(pool.map(lambda c: record_case(c, np.asarray(from_anba4(anba[c]["load"]))), CASES))
    data = dict(zip(CASES, rows))
    data["_provenance"] = dict(
        program="OpenSG", version=rows[0]["version"], recorded=datetime.date.today().isoformat(),
        command="python benchmarks/opensg_same_mesh/recovery.py --opensg",
        adapter="anisotropic_section_model.external.opensg (driver run_opensg.py: msg_homo, msg_dehom, msg_failure)",
        loads="anba4_reference.json's general load, engine order [N, M_y, M_z, V_y, V_z, T], one force at a time",
        orders="stresses [xx, yy, zz, yz, xz, xy]; const_law and thermal_strains [e11 2e12 2e13 k1 k2 k3]")
    REFERENCE.write_text(json.dumps(data) + "\n")
    return data


# ------------------------------------------------------------------ comparison
def without_excess(ref: Dict) -> np.ndarray:
    """OpenSG's cell stresses per section force, ``(6, cells, 6)``, less those of the forces its
    shear solutions carry beyond the applied one."""
    S, load = np.asarray(ref["stress"]), np.asarray(ref["load"])
    extra = np.asarray(ref["carried"]) - np.diag(load)
    out = S.copy()
    for j in SHEAR:
        for i in CLASSICAL:
            out[j] -= extra[j, i] / load[i] * S[i]
    return out


def excess(ref: Dict) -> float:
    """The largest force OpenSG's shear solutions carry beyond the applied one, each force
    against its own size in the general load."""
    load = np.asarray(ref["load"])
    extra = np.asarray(ref["carried"]) - np.diag(load)
    return float(np.abs(extra[SHEAR] / load).max())


def _asm_exposure(criterion: str, stress, st: StrengthProperties3D) -> float:
    if criterion == "tsai_wu":
        f = ply_failure.tsai_wu(stress, st, tsai_wu_interaction="hoffman")
    elif criterion == "hashin":
        f = ply_failure.hashin(stress, replace(st, S13=st.S12))[0]
    else:
        f = ply_failure.max_stress(stress, st)[0]
    return float(np.ravel(f)[0])


def compare_case(case: str, ref: Dict, anba: Dict) -> Dict:
    mesh = mesh_for(case)
    an = SolidSectionAnalysis(mesh)
    load, cells = np.asarray(ref["load"]), ref["cells"]
    back = np.argsort(STRESS_FROM_ASM)                       # ANBA4's stress order to ASM's

    def asm_cells(f):
        return cell_mean_stresses(an, to_anba4(f), "global")[cells][:, back]

    A = np.array([asm_cells(f) for f in loads_for(load)])
    R = without_excess(ref)
    err = [float(np.abs(a - r).max() / np.abs(r).max()) for a, r in zip(A, R)]
    # the three codes under ANBA4's general load, on the cells both references store
    both = [c for c in cells if c in anba["stress_cells"]]
    total = R.sum(axis=0)[[cells.index(c) for c in both]]
    B = np.asarray(anba["global"])[[anba["stress_cells"].index(c) for c in both]][:, back]
    # thermal
    hot = an.hygrothermal(HygrothermalState(delta_temperature=DELTA_T))
    strain = osg.to_engine_vector(ref["thermal_strains"]) * DELTA_T
    d = np.sqrt(np.diag(an.stiffness))
    eig = max(float(np.abs(m.stiffness() @ m.free_strain_in_section(DELTA_T)).max()) for m in mesh.materials.values())
    T = np.zeros((len(cells), 6))
    for i, c in enumerate(cells):
        # a straight T6's stress is linear, so its mean is the centroid value; the eigenstress is uniform
        T[i] = an.stress_at(c, 1 / 3, 1 / 3, hygrothermal=hot).stress
    out = dict(
        stiffness=anba4_run.scaled(an.stiffness, osg.to_engine(ref["const_law"])),
        stress={k: v for k, v in zip(FORCES, err)}, excess=excess(ref),
        anba4_opensg=float(np.abs(total - B).max() / np.abs(B).max()), shared_cells=len(both),
        thermal_strain=float(np.abs((hot.free_strains - strain) * d)[CLASSICAL].max() / np.abs(strain * d).max()),
        thermal_stress=float(np.abs(T - np.asarray(ref["thermal_stress"])).max() / eig),
        residual_over_eigenstress=float(np.abs(T).max() / eig), exposure={})
    f = failure_load(load)
    for c, r in ref["failure"].items():
        mine = [_asm_exposure(c, an.stress_at(e, *natural(mesh, e, p), forces=f).stress_material,
                              strengths(mesh.materials[mesh.material_ids[e]]))
                for e, p in zip(r["element"], r["points"])]
        out["exposure"][c] = float(np.abs(np.asarray(mine) - r["exposure"]).max() / max(r["exposure"]))
    return out


def compare(ref: Dict) -> Dict:
    anba = json.loads((ANBA4 / "anba4_reference.json").read_text())
    return {c: compare_case(c, ref[c], anba[c]) for c in CASES}


def write_results(rows: Dict, ref: Dict) -> None:
    prov = ref["_provenance"]
    lines = ["# Results: stresses, thermal loads and failure against OpenSG", "",
             f"OpenSG {prov['version']}, recorded {prov['recorded']} (`{prov['command']}`). Written by `recovery.py`.", "",
             ("All on the straight `T6` meshes of `benchmarks/anba4_same_mesh`. Stresses are cell means, the largest "
              "difference over the stored cells relative to the largest stress there; thermal stresses relative to "
              "the largest eigenstress; exposures relative to the largest exposure."), "",
             "## Stresses under each section force", "",
             "| section | 6 x 6 | " + " | ".join(f"`{f}`" for f in FORCES) + " | OpenSG against ANBA4 | excess taken off |",
             "| --- | " + " | ".join("---" for _ in range(9)) + " |"]
    for c, r in rows.items():
        lines.append(f"| `{c}` | {r['stiffness']:.1e} | " + " | ".join(f"{r['stress'][f]:.1e}" for f in FORCES)
                     + f" | {r['anba4_opensg']:.1e} | {r['excess']:.1e} |")
    lines += ["", ("`excess taken off`: the largest force that OpenSG's shear-force stresses carry beyond the applied one, "
                   "relative to that force in the general load. `OpenSG against ANBA4`: the general load, neither "
                   "code being ASM."), "",
              "## Thermal loads and failure exposures", "",
              "| section | free strains | residual stress | largest residual / eigenstress | Tsai-Wu (Hoffman) | Hashin | maximum stress |",
              "| --- | --- | --- | --- | --- | --- | --- |"]
    for c, r in rows.items():
        lines.append(f"| `{c}` | {r['thermal_strain']:.1e} | {r['thermal_stress']:.1e} | {r['residual_over_eigenstress']:.2g} | "
                     + " | ".join(f"{r['exposure'][k]:.1e}" for k in CRITERIA) + " |")
    (HERE / "RECOVERY_RESULTS.md").write_text("\n".join(lines) + "\n")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--opensg", action="store_true", help="rerun OpenSG and record its numbers")
    args = p.parse_args(argv)
    ref = record() if args.opensg else json.loads(REFERENCE.read_text())
    rows = compare(ref)
    write_results(rows, ref)
    (HERE / "recovery_results.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
