"""ASM's solid section against VABS on the same meshes (parity check C2).

    python benchmarks/vabs_same_mesh/run.py          # the published run; recorded numbers if any
    python benchmarks/vabs_same_mesh/run.py --vabs   # run a local, licensed VABS and record it

- **Published run.** OpenSG's tests publish a VABS 4.1 run of an isotropic rectangle: the 6 x 6
  and the stresses under six unit loads (``vabs_public_reference.json``). VABS solved two 9-node
  quads; ASM solves the same two cells as 8-node quads. Extension and bending are exact on both;
  shear differs by the element. It fixes the orders and signs the adapter ``anisotropic_section_model.external.vabs`` uses.
- **Same meshes.** ANBA4's ten straight ``T6`` meshes: the 6 x 6, the mass matrix and the stresses
  under each section force. Two of them again with an initial twist and curvatures, which no
  other code here solves for a section. These wait for a licence: nothing is recorded until
  ``--vabs`` has run.

VABS is licensed. Its input, output and examples stay in ``_work/`` (git-ignored); only numbers
it computed for our own meshes may be recorded, in ``vabs_reference.json``.
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import sys
from pathlib import Path
from typing import Dict, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / d) for d in ("becas_same_mesh", "vabs_becas")]

import becas_cases  # noqa: E402
import cases as vabs_cases  # noqa: E402

from anisotropic_section_model.external import vabs  # noqa: E402
from anisotropic_section_model.external.anba4 import straight_t6  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402

PUBLIC = HERE / "vabs_public_reference.json"
REFERENCE = HERE / "vabs_reference.json"
WORK = HERE / "_work"
#: case -> mesh builder: the sections of ``benchmarks/anba4_same_mesh``
SECTIONS = {
    "S1": lambda: vabs_cases.s1(1, "Q4"), "S2": lambda: vabs_cases.s2(1, "Q4"),
    "S3_22.5": lambda: vabs_cases.s3(22.5)(1, "Q4"), "C2": lambda: vabs_cases.c2(1, "Q8"),
    "tube": lambda: vabs_cases.tube(1, "Q8"), "pipe": lambda: vabs_cases.pipe(1, "Q8"),
    "layered_cylinder": lambda: becas_cases.layered_cylinder(1), "box_cus": lambda: becas_cases.box_cus(1),
    "box_cas": lambda: becas_cases.box_cas(1), "mh104": lambda: becas_cases.mh104(1),
}
#: case -> (section, twist and curvatures ``(k_X, k_Y, k_Z)`` in frame B times the section's size)
CURVED: Dict[str, Tuple[str, Tuple[float, float, float]]] = {
    "box_cus_twisted": ("box_cus", (0.0, 0.0, 0.05)),
    "box_cus_curved": ("box_cus", (0.03, 0.02, 0.0)),
    "mh104_twisted": ("mh104", (0.0, 0.0, 0.05)),
}
MAX_POINTS = 64
FORCES = ("N", "M_y", "M_z", "V_y", "V_z", "T")


def build(case: str):
    """``(mesh, initial_curvature or None)`` of a case."""
    section, rates = CURVED.get(case, (case, None))
    mesh = straight_t6(SECTIONS[section]())
    if rates is None:
        return mesh, None
    size = float(np.ptp(mesh.nodes, axis=0).max())
    return mesh, tuple(k / size for k in rates)


def scaled(K, R) -> float:
    K, R = np.asarray(K, float), np.asarray(R, float)
    d = np.sqrt(np.abs(np.outer(np.diag(R), np.diag(R))))
    return float((np.abs(K - R) / d).max())


def stresses(an: SolidSectionAnalysis, forces) -> Tuple[np.ndarray, np.ndarray]:
    ps = an.point_stresses(forces)
    return np.array([[p.y, p.z] for p in ps]), np.array([p.stress for p in ps])


def nearest(P: np.ndarray, pts: np.ndarray) -> np.ndarray:
    """The rows of ``P`` at the points ``pts``; both codes must have the same Gauss points."""
    d = np.sqrt(((P[None, :, :] - pts[:, None, :]) ** 2).sum(axis=2))
    if d.min(axis=1).max() > 1e-6 * np.ptp(P):
        raise ValueError("VABS's Gauss points are not ASM's")
    return d.argmin(axis=1)


# ------------------------------------------------------------------ the published run
def published() -> Dict[str, float]:
    """Relative differences from the published run: the diagonal terms, and the largest stress
    difference at the Gauss points under each unit section force."""
    ref = json.loads(PUBLIC.read_text())
    mesh = SectionMesh.rectangle(1.0, 2.0, 1, 2, SolidMaterial.isotropic(2.6e9, 0.3, 1.0))
    an = SolidSectionAnalysis(mesh)
    R = vabs.to_engine(ref["stiffness"])
    out = {n: float(an.stiffness[i, i] / R[i, i] - 1.0) for i, n in enumerate(("EA", "EI_y", "EI_z", "GA_y", "GA_z", "GJ"))}
    pts = np.asarray(ref["points"])
    for i, force in enumerate(FORCES):
        P, S = stresses(an, np.eye(6)[i])
        load = "F1 F2 F3 M1 M2 M3".split()[vabs.VABS_FROM_ENGINE.index(i)]
        want = np.asarray(ref["stress"][load])                      # s11 s12 s13
        got = S[nearest(P, pts)][:, list(vabs.STRESS_FROM_ASM[:3])]
        out[f"stress {force}"] = float(np.abs(got - want).max() / np.abs(want).max())
    return out


# ------------------------------------------------------------------ the same meshes
def loads(K) -> np.ndarray:
    return np.diag([float(f"{v:.3g}") for v in 1e-3 * np.diag(K)])


def input_sha256(case: str, folder: Path) -> str:
    mesh, k = build(case)
    return hashlib.sha256(vabs.write_vabs(mesh, folder / f"{case}.sg", k).read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def asm(case: str):
    mesh, k = build(case)
    return SolidSectionAnalysis(mesh, initial_curvature=k)


def record() -> Dict:
    data: Dict = {}
    for case in [*SECTIONS, *CURVED]:
        mesh, k = build(case)
        F = loads(asm(case).stiffness) if k is None else []
        r = vabs.run_vabs(mesh, WORK, case, loads=list(F), initial_curvature=k)
        data[case] = dict(stiffness=r["stiffness"].tolist(), mass=r["mass"].tolist(), input_sha256=input_sha256(case, WORK))
        if len(F):
            n = len(r["stresses"][0]["points"])
            keep = sorted({int(round(v)) for v in np.linspace(0, n - 1, min(n, MAX_POINTS))})
            data[case].update(points=r["stresses"][0]["points"][keep].tolist(),
                              stress=[s["section"][keep].tolist() for s in r["stresses"]])
        print(f"  {case}: done", flush=True)
    data["_provenance"] = dict(program="VABS", version=os.environ.get("VABS_VERSION", "set VABS_VERSION"),
                               recorded=datetime.date.today().isoformat(),
                               command="python benchmarks/vabs_same_mesh/run.py --vabs",
                               adapter="anisotropic_section_model.external.vabs")
    REFERENCE.write_text(json.dumps(data) + "\n")
    return data


def compare_case(case: str, ref: Dict) -> Dict:
    an = asm(case)
    m = an.mass_properties
    M = np.zeros((6, 6))                    # engine order [N, M_y, M_z, V_y, V_z, T]
    M[0, 0] = M[3, 3] = M[4, 4] = m["m"]
    M[1, 1], M[2, 2], M[5, 5] = m["I_yy"], m["I_zz"], m["I_p"]
    M[1, 2] = M[2, 1] = -m["I_yz"]
    M[0, 1] = M[1, 0] = m["m"] * m["z_m"]
    M[0, 2] = M[2, 0] = -m["m"] * m["y_m"]
    M[3, 5] = M[5, 3] = -m["m"] * m["z_m"]
    M[4, 5] = M[5, 4] = m["m"] * m["y_m"]
    # VABS's documentation writes the M2-M3 entry as +i23; the product of inertia there is
    # -int rho y z here. The first licensed run on an unsymmetric section (mh104) settles it.
    out = dict(stiffness=scaled(an.stiffness, ref["stiffness"]), mass=scaled(M, ref["mass"]))
    if "stress" in ref:
        pts, worst = np.asarray(ref["points"]), []
        for F, want in zip(loads(an.stiffness), np.asarray(ref["stress"])):
            P, S = stresses(an, F)
            worst.append(float(np.abs(S[nearest(P, pts)] - want).max() / np.abs(want).max()))
        out["stress"] = worst
    return out


def write_results(pub: Dict[str, float], rows: Dict, ref: Dict) -> None:
    lines = ["# Results: ASM's solid section against VABS", "", "Written by `run.py`.", "",
             "## Published VABS 4.1 run: isotropic rectangle, two 9-node quads", "",
             "ASM solves the same two cells as 8-node quads, so the shear terms differ by the element.", "",
             "| term | difference |", "| --- | --- |"]
    lines += [f"| {k} | {v:+.1e} |" for k, v in pub.items()]
    lines += ["", "## Same meshes", ""]
    if not rows:
        lines.append("Not run yet: waiting for a VABS licence (`run.py --vabs`).")
    else:
        lines += [f"VABS {ref['_provenance']['version']}, recorded {ref['_provenance']['recorded']}.", "",
                  "| case | 6 x 6, scaled | mass, scaled | worst stress, of max |", "| --- | --- | --- | --- |"]
        lines += [f"| `{c}` | {r['stiffness']:.1e} | {r['mass']:.1e} | "
                  + (f"{max(r['stress']):.1e} |" if "stress" in r else "- |") for c, r in rows.items()]
    (HERE / "RESULTS.md").write_text("\n".join(lines) + "\n")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vabs", action="store_true", help="run a local VABS and record its numbers")
    args = p.parse_args(argv)
    ref = record() if args.vabs else (json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {})
    rows = {c: compare_case(c, ref[c]) for c in [*SECTIONS, *CURVED] if c in ref}
    write_results(published(), rows, ref)


if __name__ == "__main__":
    main()
