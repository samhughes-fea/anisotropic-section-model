"""ASM's thin-walled section against PreComp on the same sections.

PreComp (Bir 2006, run through WISDEM by :mod:`anisotropic_section_model.external.precomp`)
and ASM's :class:`~anisotropic_section_model.thin_walled.section_analysis.ThinWalledSectionAnalysis`
are both thin-wall section models. On circular tubes their only modelling difference is
where the wall sits: PreComp measures each lamina inward from the outer surface but
integrates along the outer perimeter, while ASM puts the wall on its mid-line. For a tube
of outer radius ``R_o`` and wall ``t`` that makes PreComp's EA, EI and GJ larger than the
mid-line values by ``R_o / R_m = 1 + t / (2 R_m)``, ``R_m = R_o - t/2`` (Bir 2006, section
2; the same overstatement 1d-fem reports on blade roots). This benchmark checks ASM against
PreComp after that factor, on public, synthetic tubes:

- ``iso_tube``: aluminium-like isotropic wall;
- ``ud_tube``: one 0 deg carbon ply set (axial E1, shear G12);
- ``pm45_tube``: a symmetric [+45/-45/+45] carbon wall, where GJ comes from the rotated plies;
- ``pm45_unsym_tube``: an unsymmetric [+45/-45] carbon wall.

On the +-45 walls the two codes also differ in where the hoop stress is condensed out.
PreComp condenses it ply by ply (WISDEM ``precomp.properties.q_tildas``:
``Q66~ = Q66 - Q26^2 / Q22`` for each ply, then sums), so each rotated ply gives up the shear
stiffness that its shear-hoop coupling carries, even where its neighbour cancels that
coupling. ASM condenses the hoop resultant once for the whole wall (``hoop="free"``), so a
balanced wall keeps it. That is a modelling difference, not a fault in either code: the
benchmark predicts PreComp's GJ from ASM's wall and the per-ply condensation
(:func:`precomp_shear_ratio`) and checks the recorded GJ against that prediction.

Run::

    python benchmarks/precomp_same_section/run.py            # compare with the recorded numbers
    python benchmarks/precomp_same_section/run.py --precomp  # rerun PreComp and record it

``--precomp`` needs WISDEM (``pip install wisdem``). The PreComp numbers are recorded in
``precomp_reference.json`` with their provenance (WISDEM version, date, command, SHA-256 of
the inputs), and ``RESULTS.md`` is rewritten.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Dict

import numpy as np

HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "precomp_reference.json"
QUANTITIES = ("EA", "EI_flap", "EI_edge", "GJ")
TOLERANCE = 2e-3          # after the outer-perimeter factor; the polygon tube has 256 sides

R_OUTER = 0.5              # chord = outer diameter = 1 m
N_SIDES = 256              # ASM's polygon tube
N_NODES = 401              # PreComp's aerofoil nodes per surface

ALU = {"E1": 70e9, "E2": 70e9, "G12": 70e9 / 2.6, "nu12": 0.3, "rho": 2700.0}
CARBON = {"E1": 140e9, "E2": 10e9, "G12": 5e9, "nu12": 0.3, "rho": 1600.0}

CASES = {
    "iso_tube": (ALU, [(0.0, 10e-3)]),
    "ud_tube": (CARBON, [(0.0, 8e-3)]),
    "pm45_tube": (CARBON, [(45.0, 2e-3), (-45.0, 4e-3), (45.0, 2e-3)]),
    "pm45_unsym_tube": (CARBON, [(45.0, 4e-3), (-45.0, 4e-3)]),
}


def wall_thickness(case: str) -> float:
    return sum(t for _, t in CASES[case][1])


def precomp_section(case: str):
    """The case as a :class:`PrecompSection`: a circle of chord 2 R_outer, pitch axis at its centre."""
    from anisotropic_section_model.external.precomp import (
        PrecompLamina, PrecompMaterial, PrecompSection, PrecompSurface, aerofoil_nodes)

    mat, plies = CASES[case]
    th = np.linspace(0.0, np.pi, N_NODES)
    upper = np.c_[0.5 - 0.5 * np.cos(th), 0.5 * np.sin(th)]
    lower = np.c_[0.5 - 0.5 * np.cos(th), -0.5 * np.sin(th)]
    x, y = aerofoil_nodes(upper, lower)
    laminae = [PrecompLamina(0, t, angle) for angle, t in plies]
    surface = PrecompSurface([0.0, 1.0], [laminae])
    return PrecompSection(chord=2 * R_OUTER, le_loc=0.5, xnode=x, ynode=y,
                          materials=[PrecompMaterial(**mat)], upper=surface, lower=surface)


def input_sha256(case: str) -> str:
    """SHA-256 of the case's PreComp inputs, as JSON with reals at 9 significant digits.

    The node table comes from ``np.cos``, whose last bits differ between CPUs (SIMD
    dispatch); at 9 digits a value would have to sit within 1e-16 of a rounding boundary for
    that to change the hash, so the same inputs hash the same on every machine."""
    sec = precomp_section(case)
    data = asdict(sec)

    def canon(v):
        if isinstance(v, float):
            return float(f"{v:.9g}")
        if isinstance(v, np.ndarray):
            return [canon(float(a)) for a in v]
        if isinstance(v, (list, tuple)):
            return [canon(a) for a in v]
        if isinstance(v, dict):
            return {k: canon(a) for k, a in v.items()}
        return v
    return hashlib.sha256(json.dumps(canon(data), sort_keys=True).encode()).hexdigest()


def wall_laminate(case: str):
    """The case's wall as ASM's :class:`WallLaminate` of laminate-constitutive-model plies,
    listed from the inside (bottom) out; transverse shear moduli = G12 (unused here)."""
    from anisotropic_section_model.thin_walled import WallLaminate
    from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

    mat, plies = CASES[case]
    card = card_from_constants(E1=mat["E1"], E2=mat["E2"], G12=mat["G12"], nu12=mat["nu12"],
                             G13=mat["G12"], G23=mat["G12"], rho=mat["rho"], name=case)
    return WallLaminate([make_ply(card, t, angle) for angle, t in reversed(plies)])


def asm(case: str) -> Dict[str, float]:
    """ASM's thin-walled tube on the wall mid-line (radius R_outer - t/2)."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

    lam = wall_laminate(case)
    R = R_OUTER - wall_thickness(case) / 2
    n = N_SIDES
    pts = {i + 1: (R * np.cos(2 * np.pi * i / n), R * np.sin(2 * np.pi * i / n)) for i in range(n)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]
    K = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: lam}, hoop="free").stiffness
    C = np.linalg.inv(K)
    keep = [0, 1, 2, 5]                      # N, M_y, M_z, T with the shears free
    K4 = np.linalg.inv(C[np.ix_(keep, keep)])
    return {"EA": float(K4[0, 0]), "EI_flap": float(K4[1, 1]), "EI_edge": float(K4[2, 2]),
            "GJ": float(1.0 / np.linalg.inv(K4)[3, 3])}


def _ply_condensed_shear(mat: Dict[str, float], angle: float) -> float:
    """One ply's shear stiffness with its own hoop stress condensed out, as PreComp does it:
    ``Q66~ = Q66 - Q26^2 / Q22`` in the wall axes (s along the contour, x along the span)."""
    e1, e2, g12, nu12 = mat["E1"], mat["E2"], mat["G12"], mat["nu12"]
    d = 1.0 - nu12 * nu12 * e2 / e1
    q11, q22, q12, q66 = e1 / d, e2 / d, nu12 * e2 / d, g12
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    kmm, kmp = q11 - q12 - 2 * q66, q12 - q22 + 2 * q66
    qb22 = q11 * s**4 + 2 * (q12 + 2 * q66) * s * s * c * c + q22 * c**4
    qb26 = kmm * s**3 * c + kmp * s * c**3
    qb66 = (kmm + q22 - q12) * s * s * c * c + q66 * (s**4 + c**4)
    return qb66 - qb26**2 / qb22


def precomp_shear_ratio(case: str) -> float:
    """PreComp's wall shear stiffness over ASM's, from the per-ply hoop condensation.

    PreComp sums :func:`_ply_condensed_shear` x thickness over the plies; ASM takes the
    shear diagonal of its wall law with the hoop resultant free (``wall_law``). 1 for a
    wall whose plies have no shear-hoop coupling (isotropic, 0 and 90 deg)."""
    from anisotropic_section_model.thin_walled.section_analysis import wall_law

    mat, plies = CASES[case]
    asm_shear = wall_law(wall_laminate(case))[1, 1]
    return float(sum(_ply_condensed_shear(mat, a) * t for a, t in plies) / asm_shear)


def expected_ratio(case: str, quantity: str) -> float:
    """PreComp / ASM that the two models predict: the perimeter factor, times the per-ply
    shear ratio for GJ."""
    f = perimeter_factor(case)
    return f * precomp_shear_ratio(case) if quantity == "GJ" else f


def perimeter_factor(case: str) -> float:
    """PreComp's outer-perimeter overstatement for a tube: R_outer / R_mid."""
    return R_OUTER / (R_OUTER - wall_thickness(case) / 2)


def record_precomp() -> Dict:
    """Run PreComp on every case and write ``precomp_reference.json``."""
    from anisotropic_section_model.external.precomp import run_precomp

    out: Dict = {}
    version = None
    for case in CASES:
        r = run_precomp(precomp_section(case))
        version = r.program_version
        out[case] = {q: getattr(r, q) for q in QUANTITIES}
    out["_provenance"] = {
        "program": "PreComp", "version": version,
        "recorded": datetime.date.today().isoformat(),
        "command": "python benchmarks/precomp_same_section/run.py --precomp",
        "adapter": "anisotropic_section_model.external.precomp.run_precomp",
        "input_sha256": {case: input_sha256(case) for case in CASES},
    }
    REFERENCE.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")
    return out


def compare() -> Dict:
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    rows = {}
    for case in CASES:
        a = asm(case)
        rows[case] = {q: {"asm": a[q], "precomp": ref[case][q],
                          "expected_ratio": expected_ratio(case, q),
                          "difference": ref[case][q] / (expected_ratio(case, q) * a[q]) - 1.0}
                      for q in QUANTITIES}
        rows[case]["perimeter_factor"] = perimeter_factor(case)
        rows[case]["shear_ratio"] = precomp_shear_ratio(case)
    return {"cases": rows, "provenance": ref["_provenance"]}


def report(out: Dict) -> str:
    prov = out["provenance"]
    lines = ["# ASM thin-walled against PreComp", "",
             f"PreComp from {prov['version']}, recorded {prov['recorded']} (`{prov['command']}`). "
             "Difference = PreComp / (expected x ASM) - 1. Expected = factor = R_outer / R_mid "
             "(PreComp's outer-perimeter overstatement) for EA and EI, and factor x shear ratio "
             "(PreComp's per-ply hoop condensation over ASM's wall-level one) for GJ. "
             f"Tolerance {TOLERANCE:.1%}. Generated by `run.py`; see `README.md`.", "",
             "| Case | factor | shear ratio | " + " | ".join(QUANTITIES) + " |",
             "|---|---|---|" + "---|" * len(QUANTITIES)]
    for case, r in out["cases"].items():
        lines.append(f"| `{case}` | {r['perimeter_factor']:.5f} | {r['shear_ratio']:.5f} | "
                     + " | ".join(f"{r[q]['difference']:+.3%}" for q in QUANTITIES) + " |")
    return "\n".join(lines) + "\n"


def main(argv=None) -> Dict:
    argv = sys.argv[1:] if argv is None else argv
    if "--precomp" in argv:
        record_precomp()
    out = compare()
    (HERE / "RESULTS.md").write_text(report(out), encoding="utf-8")
    return out


if __name__ == "__main__":
    print(report(main()))
