"""ASM's solid-section stresses and Tsai-Wu exposures against BECAS's, on the same meshes.

    python benchmarks/becas_same_mesh/stresses.py            # ASM; BECAS too where it is available
    python benchmarks/becas_same_mesh/stresses.py --becas    # fail if BECAS cannot be run

The stiffness check (``run.py``) shows the two codes solve the same section problem. This one
compares what is recovered from it: the 3D stresses at the element centres, in section axes and
in material axes, and BECAS's Tsai-Wu failure index there, for a general load (all six section
forces) on the built composite cases of ``becas_cases.py`` and on a composite blade cut meshed by
``solid.from_geometry.section_mesh_from_cut`` from an implicit-geometry-kernel cut. Every case is
written to BECAS's input with ASM's adapter (``write_becas``, ``write_failmat``) and run with its
driver ``run_becas.m``.

BECAS's Tsai-Wu index is the failure function itself, ``a + b`` with ``a = s . FF s`` and
``b = F . s`` (its interaction is ``-1/2``, LCM's ``"tsai-wu"``), not a load factor. Each case
is run at the load ``L`` and at ``2 L``; the two indices give ``a`` and ``b`` per element, and
from them the exposure ``f`` with ``f**2 - b f - a = 0``, which is what laminate-constitutive-model
(and so ASM) reports.

Strengths are generic values chosen for this benchmark (``STRENGTHS``), not published data.

BECAS is licensed and never part of this repository. With ``BECAS_HOME`` set and MATLAB or GNU
Octave on ``PATH`` (or ``BECAS_RUNTIME`` naming one), the numbers BECAS returns are stored in
``becas_stress_reference.json`` (numbers only), with their provenance; without it the stored
numbers are used, so ``tests/test_benchmark_becas_stresses.py`` gates the comparison anywhere.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import sys
import tempfile
import time
import warnings
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE))
sys.path.append(str(HERE.parent / "vabs_becas"))

from laminate_constitutive_model import StrengthProperties3D  # noqa: E402

from anisotropic_section_model.external.becas import (  # noqa: E402
    MATERIAL_STRESS_FROM_ASM,
    STRESS_FROM_ASM,
    becas_home,
    becas_runtime,
    run_becas,
    write_becas,
    write_failmat,
)
from anisotropic_section_model.ply_failure import tsai_wu  # noqa: E402
from anisotropic_section_model.solid import SolidSectionAnalysis  # noqa: E402
from becas_cases import BUILT  # noqa: E402
from becas_interpolation import stress_offset  # noqa: E402
from reference import BECAS_FROM_ASM  # noqa: E402
import importlib.util  # noqa: E402

# becas_same_mesh/run.py under its own name: a bare "import run" would take whichever run.py
# is first on sys.path (scripts/validation.py has several)
_spec = importlib.util.spec_from_file_location("becas_same_mesh_run", HERE / "run.py")
_same_mesh = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = _same_mesh
_path = list(sys.path)
_spec.loader.exec_module(_same_mesh)
sys.path[:] = _path        # run.py puts its folder first on sys.path; keep the caller's order
fingerprints_match, input_fingerprint = _same_mesh.fingerprints_match, _same_mesh.input_fingerprint

REFERENCE = HERE / "becas_stress_reference.json"
WORK = HERE / "_work" / "stresses"        # generated BECAS input and output (git-ignored)
#: the general load, BECAS order ``[Vx, Vy, N, Mx, My, Mz]``, scaled per case (``load_for``)
LOAD_SHAPE = (0.3, -0.2, 1.0, 0.25, -0.4, 0.15)
#: the largest ASM exposure the load is scaled to
TARGET_EXPOSURE = 0.5
#: stresses are stored for at most this many elements per case, evenly spread
MAX_CELLS = 96
#: BECAS's element-centre values are point values at the natural centre (``BECAS_CalcStrainsElementCenter``);
#: every case here is Q8 (for BECAS's T6, ``(0, 0)`` is a corner, so T6 is not compared)
CENTRE = {"Q4": (0.0, 0.0), "Q8": (0.0, 0.0)}


#: How close ASM's element-centre values come to BECAS's on each case (fraction of the largest).
#: On straight elements the two codes solve the same discrete problem and agree to round-off.
#: On curved ``Q8`` elements they do not: the 6 x 6 still agrees to 1e-11 and the in-plane strains to
#: 1e-9, but the strains that take the point's position times a curvature or the twist (``gamma_xy``,
#: ``gamma_xz``, ``eps_xx``) differ by up to 5e-4 on MH104, because BECAS places the point slightly
#: off (``becas_interpolation.py``). With ASM's strains taken at BECAS's point the gap closes
#: (``TOLERANCE_AS_BECAS``).
#: Each bound is about twice the recorded value.
TOLERANCE: Dict[str, Dict[str, float]] = {
    "layered_cylinder": dict(stress=2e-5, exposure=2e-5),
    "box_cus": dict(stress=1e-9, exposure=1e-9),
    "box_cas": dict(stress=1e-9, exposure=1e-9),
    "mh104": dict(stress=1e-3, exposure=2.5e-3),
    "blade_cut": dict(stress=1.5e-4, exposure=1.5e-3),
}
#: The same with ASM's strains taken where BECAS puts the element centre
TOLERANCE_AS_BECAS: Dict[str, Dict[str, float]] = {
    "layered_cylinder": dict(stress=1e-7, exposure=1e-7),
    "box_cus": dict(stress=1e-9, exposure=1e-9),
    "box_cas": dict(stress=1e-9, exposure=1e-9),
    "mh104": dict(stress=3e-6, exposure=3e-6),
    "blade_cut": dict(stress=1e-6, exposure=1e-6),
}
#: BECAS 3.3 against ASM on MH104 refined (``n`` = 1, 2, 4; same load shape), over all elements,
#: recorded on 2026-12-15 by a scratch copy of this script; the largest section-stress gap and
#: the strain gaps by component, and the same with every ply angle ``theta`` set to zero
FINDINGS = {
    "mh104_refined": {"elements": [668, 2672, 10688], "K": [1.9e-11, 8.6e-11, 8.3e-12],
                      "stress": [5.04e-4, 2.11e-4, 6.95e-5], "strain_xz": [2.36e-5, 1.88e-5, 5.65e-6],
                      "strain_yz": [7.44e-5, 3.16e-5, 1.14e-5], "strain_zz": [5.42e-4, 2.34e-4, 8.70e-5],
                      "strain_in_plane": [5.9e-10, 1.2e-9, 2.7e-9]},
    "mh104_theta_zero": {"K": 7.9e-14, "stress": 5.36e-4, "strain_zz": 5.06e-4, "strain_in_plane": 1.8e-10},
    "mh104_moduli_scaled_1e-9": {"stress": 5.041e-4, "note": "unchanged: not conditioning"},
}


# ------------------------------------------------------------------------ strengths (ours)
def _st(Xt, Xc, Yt, Yc, S12, S23, Zt=None, Zc=None, S13=None) -> StrengthProperties3D:
    return StrengthProperties3D(Xt=Xt, Xc=Xc, Yt=Yt, Yc=Yc, S12=S12, Zt=Zt, Zc=Zc, S13=S13, S23=S23)


#: material E1 -> strengths, in the material's own units. Generic values for this benchmark.
STRENGTHS: Dict[float, Tuple[str, StrengthProperties3D]] = {
    480.0: ("ortho (BECAS UG units)", _st(10.0, 8.0, 1.0, 3.0, 1.5, 1.0, Zt=1.2, Zc=3.5, S13=1.6)),
    20.59e6: ("AS4/3501-6 [psi]", _st(2.1e5, 1.7e5, 7.5e3, 2.5e4, 1.3e4, 8.0e3)),
    39.0e9: ("glass UD [Pa]", _st(900e6, 600e6, 40e6, 130e6, 60e6, 40e6, Zt=35e6, Zc=120e6, S13=55e6)),
    80e6: ("PVC foam [Pa]", _st(1.6e6, 1.0e6, 1.6e6, 1.0e6, 0.8e6, 0.8e6, Zt=1.6e6, Zc=1.0e6, S13=0.8e6)),
    38.6e9: ("glass ply [Pa]", _st(900e6, 600e6, 40e6, 130e6, 60e6, 40e6)),
    181e9: ("carbon ply [Pa]", _st(2000e6, 1200e6, 50e6, 200e6, 80e6, 50e6)),
}


def strengths_for(mesh) -> Dict[object, StrengthProperties3D]:
    out = {}
    for m, mat in mesh.materials.items():
        key = min(STRENGTHS, key=lambda e1: abs(e1 - mat.E1) / e1)
        if abs(key - mat.E1) > 1e-9 * key:
            raise KeyError(f"no benchmark strengths for material {m} (E1 = {mat.E1})")
        out[m] = STRENGTHS[key][1]
    return out


# ------------------------------------------------------------------------ the blade cut
def blade_cut(n: int = 1):
    """A composite box-spar blade section from the geometry kernel: NACA 0024, chord 1 m, two
    shear webs, glass skins and webs, carbon caps, one element row per ply, as in
    ``tests/test_solid_section_from_geometry.py``."""
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

    from anisotropic_section_model.solid.from_geometry import section_mesh_from_cut
    from laminate_constitutive_model.laminate_mechanics import Ply
    from anisotropic_section_model.thin_walled import WallLaminate
    from anisotropic_section_model.thin_walled.laminate import card_from_constants

    glass = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
    carbon = card_from_constants(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)

    def lam(mat, angles, t=0.5e-3):
        return WallLaminate([Ply(mat, t, a) for a in angles])

    by_kind = {"skin": lam(glass, [0, 45, -45, -45, 45, 0]), "web": lam(glass, [45, -45, -45, 45]),
               "cap": lam(carbon, [0] * 16)}

    def laminates(wall):
        for key in (wall.label, wall.label.split(":")[0], wall.kind):
            if key in by_kind:
                return by_kind[key]
        raise KeyError(wall.label)

    af = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(6.0, 1.0, af, pitch_axis=0.3)]
    cut = BladeGeometry(stations, "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48),
                        pitch_axis=0.3, trailing_edge="pinch").section_at(3.0)
    return section_mesh_from_cut(cut, laminates, element_size=0.02 / n, velocities=False)


CASES: Dict[str, Tuple[Callable, str]] = {
    "layered_cylinder": (BUILT["layered_cylinder"], "three-layer orthotropic cylinder (BECAS UG material)"),
    "box_cus": (BUILT["box_cus"], "CUS box beam, AS4/3501-6, [15]6"),
    "box_cas": (BUILT["box_cas"], "CAS box beam, AS4/3501-6, [15]6 / [-15]6"),
    "mh104": (BUILT["mh104"], "MH104-style airfoil: glass skins and webs, foam cores"),
    "blade_cut": (blade_cut, "kernel blade cut: NACA 0024 box spar, glass and carbon, Q8 one row per ply"),
}


# ------------------------------------------------------------------------ ASM side
def load_for(K) -> List[float]:
    """``LOAD_SHAPE`` scaled so each part strains the section about equally (BECAS order)."""
    d = np.abs(np.diag(np.asarray(K)))
    return [float(s * d[i] * 1e-3) for i, s in enumerate(LOAD_SHAPE)]


def engine_forces(load) -> np.ndarray:
    """BECAS section forces ``[Vx, Vy, N, Mx, My, Mz]`` (about BECAS's origin) -> ASM's engine
    forces (about the same origin, ASM's ``(y, z)`` being BECAS's ``(x, y)``)."""
    f = np.zeros(6)
    f[list(BECAS_FROM_ASM)] = np.asarray(load, dtype=np.float64)
    return f


def tsai_wu_terms(s_material: np.ndarray, st: StrengthProperties3D) -> Tuple[np.ndarray, np.ndarray]:
    """``(a, b)`` of the Tsai-Wu function ``a + b`` (interaction ``-1/2``) for ASM material-axes
    stresses ``[11, 22, 33, 23, 13, 12]`` (``(n, 6)``), written out here independently of LCM."""
    s = np.atleast_2d(s_material)
    X = np.array([st.Xt, st.Yt, st.Zt]), np.array([st.Xc, st.Yc, st.Zc])
    F = 1.0 / X[0] - 1.0 / X[1]
    Fd = 1.0 / (X[0] * X[1])
    FF = np.diag(Fd)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        FF[i, j] = FF[j, i] = -0.5 * np.sqrt(Fd[i] * Fd[j])
    n = s[:, :3]
    shear = s[:, 3:] / np.array([st.S23, st.S13, st.S12])
    a = np.einsum("ki,ij,kj->k", n, FF, n) + (shear**2).sum(axis=1)
    b = n @ F
    return a, b


def exposure_from_terms(a, b):
    """The exposure ``f`` with ``f**2 - b f - a = 0`` (the load factor to ``a + b = 1`` is ``1 / f``)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    return 0.5 * (b + np.sqrt(b * b + 4.0 * a))


def terms_from_indices(f1, f2):
    """``(a, b)`` from the Tsai-Wu indices at the load and at twice the load."""
    f1, f2 = np.asarray(f1, float), np.asarray(f2, float)
    a = 0.5 * (f2 - 2.0 * f1)
    return a, f1 - a


def asm_centres(mesh, load, as_becas: bool = False) -> Dict[str, np.ndarray]:
    """ASM at every element centre for the BECAS load ``load``: section-axes and material-axes
    stresses in BECAS's order, and the Tsai-Wu ``a``, ``b`` and LCM's exposure. ``as_becas``
    takes the strains where BECAS puts the element centre (``becas_interpolation``)."""
    t = time.perf_counter()
    an = SolidSectionAnalysis(mesh)
    f = engine_forces(load)
    strains = np.linalg.solve(an.stiffness, f)
    st = strengths_for(mesh)
    perm, mperm = list(STRESS_FROM_ASM), list(MATERIAL_STRESS_FROM_ASM)
    n = len(mesh.elements)
    glob, mat, a, b, lcm = (np.zeros((n, 6)), np.zeros((n, 6)), np.zeros(n), np.zeros(n), np.zeros(n))
    for e in range(n):
        xi, eta = CENTRE[mesh.kinds[e]]
        p = an.stress_at(e, xi, eta, forces=f)
        section, material = p.stress, p.stress_material
        if as_becas:
            ds, dm = stress_offset(mesh, e, xi, eta, strains)
            section, material = section + ds, material + dm
        glob[e], mat[e] = section[perm], material[mperm]
        s = st[mesh.material_ids[e]]
        a[e], b[e] = (v[0] for v in tsai_wu_terms(material, s))
        lcm[e] = float(np.ravel(tsai_wu(material, s))[0])
    return dict(global_=glob, material=mat, a=a, b=b, exposure=lcm, stiffness=an.stiffness,
                seconds=time.perf_counter() - t)


def sampled_cells(n_cells: int, extra=()) -> List[int]:
    base = range(n_cells) if n_cells <= MAX_CELLS else (int(round(v)) for v in np.linspace(0, n_cells - 1, MAX_CELLS))
    return sorted(set(base) | {int(c) for c in extra})


def _g(x) -> float:
    return float(f"{float(x):.13g}")


def mesh_fingerprint(mesh) -> Dict:
    """What identifies a case's mesh across machines, from the mesh rather than its BECAS text
    (``input_fingerprint`` reads the text, where a coordinate of order 1e-17 on one platform is
    an exact ``0`` on another and moves between its integer and real tokens): the SHA-256 of
    the connectivity and material ids, and sums of the coordinates and angles, compared to a
    relative 1e-10."""
    conn = np.asarray(mesh.elements, dtype=np.int64)
    ints = hashlib.sha256(conn.tobytes() + np.asarray(mesh.material_ids, dtype=np.int64).tobytes()).hexdigest()
    x = np.concatenate([np.ravel(mesh.nodes), np.asarray(mesh.theta, float), np.asarray(mesh.alpha, float)])
    w = np.arange(1, len(x) + 1)
    return {"ints_sha256": ints, "reals": int(len(x)),
            "sums": [float(x.sum()), float(np.abs(x).sum()), float((w * x).sum())]}


def mesh_fingerprints_match(a: Dict, b: Dict, rtol: float = 1e-10) -> bool:
    if a["ints_sha256"] != b["ints_sha256"] or a["reals"] != b["reals"]:
        return False
    scale = max(abs(a["sums"][1]), 1.0)
    return bool(np.allclose(a["sums"], b["sums"], rtol=rtol, atol=rtol * scale))


def failmat_sha256(folder: Path) -> str:
    """SHA-256 of ``FAILMAT.in`` with ``\n`` line ends (Python writes ``\r\n`` on Windows)."""
    return hashlib.sha256((Path(folder) / "FAILMAT.in").read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def write_case(case: str, mesh, folder: Path) -> Path:
    write_becas(mesh, folder)
    write_failmat(mesh, folder, strengths_for(mesh), flag=3)
    return folder


def mesh_for(case: str):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        return CASES[case][0](1)


def run_one(case: str, stored: Dict, can_run: bool) -> Dict:
    mesh = mesh_for(case)
    with tempfile.TemporaryDirectory() as tmp:
        probe = write_case(case, mesh, Path(tmp) / case)
        fp, fail_sha = input_fingerprint(probe), failmat_sha256(probe)
    p = list(BECAS_FROM_ASM)
    base = SolidSectionAnalysis(mesh)
    shape_load = load_for(base.stiffness[np.ix_(p, p)])
    # scale to the target exposure (exposure is homogeneous of degree one in the load)
    probe_asm = asm_centres(mesh, shape_load)
    load = [_g(v * TARGET_EXPOSURE / probe_asm["exposure"].max()) for v in shape_load]
    if can_run:
        folder = write_case(case, mesh, WORK / case)
        r = run_becas(folder, WORK / f"{case}_out.txt", loads=[load, [2.0 * v for v in load]])
        s1, s2 = r["stresses"]
        f1, f2 = np.asarray(s1["failure"]), np.asarray(s2["failure"])
        worst = int(np.argmax(exposure_from_terms(*terms_from_indices(f1, f2))))
        cells = sampled_cells(len(mesh.elements), extra=(worst,))
        stored[case] = dict(
            load=load, elements=len(mesh.elements), fingerprint=fp, mesh_fingerprint=mesh_fingerprint(mesh),
            failmat_sha256=fail_sha,
            stress_cells=cells,
            **{"global": [[_g(x) for x in s1["global"][c]] for c in cells],
               "material": [[_g(x) for x in s1["material"][c]] for c in cells],
               "failure_1": [_g(f1[c]) for c in cells], "failure_2": [_g(f2[c]) for c in cells]},
            failure_max=dict(element=worst, failure_1=_g(f1[worst]), failure_2=_g(f2[worst])),
            seconds=r["seconds"], program_version=r["program_version"], runtime=r["runtime"])
    return dict(mesh=mesh, fingerprint=fp, mesh_fingerprint=mesh_fingerprint(mesh), failmat_sha256=fail_sha)


def compare(case: str, info: Dict, ref: Dict) -> Dict:
    mesh = info["mesh"]
    A = asm_centres(mesh, ref["load"])
    cells = ref["stress_cells"]
    G, M = np.asarray(ref["global"]), np.asarray(ref["material"])
    a_ref, b_ref = terms_from_indices(ref["failure_1"], ref["failure_2"])
    f_ref = exposure_from_terms(a_ref, b_ref)
    idx_asm = A["a"][cells] + A["b"][cells]
    B = asm_centres(mesh, ref["load"], as_becas=True)
    w = ref["failure_max"]["element"]
    wa, wb = terms_from_indices(ref["failure_max"]["failure_1"], ref["failure_max"]["failure_2"])
    return dict(
        description=CASES[case][1], elements=len(mesh.elements), stored_cells=len(cells),
        same_input=mesh_fingerprints_match(info["mesh_fingerprint"], ref["mesh_fingerprint"])
        and info["failmat_sha256"] == ref["failmat_sha256"],
        same_text=fingerprints_match(info["fingerprint"], ref["fingerprint"]),
        stress_global=float(np.abs(A["global_"][cells] - G).max() / np.abs(G).max()),
        stress_material=float(np.abs(A["material"][cells] - M).max() / np.abs(M).max()),
        index=float(np.abs(idx_asm - np.asarray(ref["failure_1"])).max() / np.abs(ref["failure_1"]).max()),
        exposure=float(np.abs(A["exposure"][cells] - f_ref).max() / f_ref.max()),
        stress_as_becas=max(float(np.abs(B["global_"][cells] - G).max() / np.abs(G).max()),
                            float(np.abs(B["material"][cells] - M).max() / np.abs(M).max())),
        exposure_as_becas=float(np.abs(B["exposure"][cells] - f_ref).max() / f_ref.max()),
        lcm_vs_formula=float(np.abs(A["exposure"] - exposure_from_terms(A["a"], A["b"])).max() / A["exposure"].max()),
        worst=dict(element=w, becas_exposure=float(exposure_from_terms(wa, wb)),
                   asm_exposure=float(A["exposure"][w]), asm_worst_element=int(np.argmax(A["exposure"])),
                   asm_max_exposure=float(A["exposure"].max())),
        asm_seconds=A["seconds"], becas_seconds=ref.get("seconds"))


def run(require: bool = False) -> Dict:
    stored = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    can_run = becas_home() is not None and becas_runtime() is not None
    if require and not can_run:
        raise SystemExit("BECAS cannot be run here: set BECAS_HOME and put MATLAB or Octave on PATH")
    out: Dict = {}
    for case in CASES:
        info = run_one(case, stored, can_run)
        if case in stored:
            out[case] = compare(case, info, stored[case])
        print(f"{case}: done", flush=True)
    if can_run:
        first = next(v for k, v in stored.items() if not k.startswith("_"))
        stored["_provenance"] = dict(
            program="BECAS", version=first.get("program_version", ""), runtime=first.get("runtime", ""),
            recorded=datetime.date.today().isoformat(),
            command="python benchmarks/becas_same_mesh/stresses.py --becas",
            driver="src/anisotropic_section_model/external/run_becas.m",
            strengths="benchmarks/becas_same_mesh/stresses.py STRENGTHS (generic, not published)")
        REFERENCE.write_text(json.dumps(stored, indent=1) + "\n")
    (HERE / "stress_results.json").write_text(json.dumps(out, indent=1) + "\n")
    (HERE / "STRESS_RESULTS.md").write_text(report(out, stored.get("_provenance", {})))
    return out


def report(out: Dict, prov: Dict) -> str:
    lines = ["# ASM solid-section stresses and Tsai-Wu against BECAS on the same meshes: results", "",
             ("Generated by `stresses.py`. Element-centre values for a general load (all six section "
             "forces, scaled so ASM's largest Tsai-Wu exposure is 0.5). Stresses: largest difference "
             "over the stored elements relative to the largest stress there. Index: BECAS's Tsai-Wu "
             "function `a + b`. Exposure: `f` with `f**2 - b f - a = 0`, BECAS's from its indices at "
             "the load and twice the load, ASM's from laminate-constitutive-model."), ""]
    if prov:
        lines += [f"BECAS {prov.get('version', '?')} on {prov.get('runtime', '?')}, recorded "
                  f"{prov.get('recorded', '?')}.", ""]
    if not out:
        return "\n".join(lines + ["No BECAS reference stored yet: run `stresses.py --becas` where BECAS is installed.", ""])
    lines += ["| case | elements | same input | stress, section axes | stress, material axes | index | exposure | stress, BECAS's points | exposure, BECAS's points | worst element: BECAS / ASM exposure |",
              "|---|---:|:-:|---:|---:|---:|---:|---:|---:|---|"]
    for case, r in out.items():
        w = r["worst"]
        lines.append(f"| {case} | {r['elements']} | {'yes' if r['same_input'] else 'NO'} | {r['stress_global']:.1e} | "
                     f"{r['stress_material']:.1e} | {r['index']:.1e} | {r['exposure']:.1e} | "
                     f"{r['stress_as_becas']:.1e} | {r['exposure_as_becas']:.1e} | "
                     f"{w['element']}: {w['becas_exposure']:.6f} / {w['asm_exposure']:.6f} |")
    f = FINDINGS["mh104_refined"]
    lines += ["", "## Straight and curved elements", "",
              ("The boxes' walls are straight and the two codes agree to round-off. On curved `Q8` elements "
              "they do not, though the 6 x 6 still agrees to 1e-11: the in-plane strains agree to 1e-9 and "
              "only the strains that take the point's position differ. The cause is where BECAS 3.3 puts the "
              "point: on an element's third edge it gives the mid-side node's departure from the straight edge "
              "half its weight (`becas_interpolation.py`). ASM's strains taken at BECAS's point give the "
              "columns headed BECAS's points, and the same offset accounts for BECAS's mass matrix "
              "(`RESULTS.md`). The gap falls as the mesh is refined, since the elements get straighter. MH104 "
              "refined, BECAS against ASM over all elements:"), "",
              "| n | elements | K | stress | strain xz | strain yz | strain zz | in-plane strain |",
              "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for i, n in enumerate((1, 2, 4)):
        lines.append(f"| {n} | {f['elements'][i]} | {f['K'][i]:.1e} | {f['stress'][i]:.2e} | {f['strain_xz'][i]:.2e} | "
                     f"{f['strain_yz'][i]:.2e} | {f['strain_zz'][i]:.2e} | {f['strain_in_plane'][i]:.1e} |")
    gates = ("Gates (`TOLERANCE`, `TOLERANCE_AS_BECAS`): round-off on the boxes, about twice the recorded gap on "
             "the curved cases, and a few 1e-6 or better at BECAS's points.")
    lines += ["", gates]
    return "\n".join(lines + [""])


if __name__ == "__main__":
    run(require="--becas" in sys.argv)
