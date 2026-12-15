"""ASM's solid section against OpenSG: same-mesh sections, tapered and pretwisted segments.

    python benchmarks/opensg_same_mesh/run.py            # compare with the recorded numbers, rewrite RESULTS.md
    python benchmarks/opensg_same_mesh/run.py --opensg   # rerun OpenSG (OPENSG_PYTHON) and record it

OpenSG is never imported here: ``anisotropic_section_model.external.opensg`` writes its
input, runs it in its own Python and reads the numbers back. ``opensg_reference.json``
keeps only those numbers, with their provenance and the SHA-256 of every input.
"""

from __future__ import annotations

import argparse
import datetime
import json
import sys
from pathlib import Path
from typing import Callable, Dict

import numpy as np
import scipy.linalg as sl

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from opensg_cases import SECTIONS, SEGMENTS, Segment  # noqa: E402

from anisotropic_section_model.external import opensg as osg  # noqa: E402
from anisotropic_section_model.solid import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled.section_analysis import T_RATE  # noqa: E402

REFERENCE = HERE / "opensg_reference.json"
WORK = HERE / "_work"
CLASSICAL = list(osg.CLASSICAL_STRAINS)
LABELS = ["EA", "EI_y", "EI_z", "GA_y", "GA_z", "GJ"]
CLASSICAL_LABELS = ["EA", "EI_y", "EI_z", "GJ"]


# ------------------------------------------------------------------ ASM side
def section_stiffness(mesh) -> np.ndarray:
    return SolidSectionAnalysis(mesh).stiffness


def section_mass(mesh) -> Dict[str, float]:
    return SolidSectionAnalysis(mesh).mass_properties


def turn(angle: float) -> np.ndarray:
    """Engine-order rotation of forces (or strains) by ``angle`` about ``+x``."""
    R = np.eye(6)
    c, s = np.cos(angle), np.sin(angle)
    for i, j in ((1, 2), (3, 4)):
        R[i, i], R[i, j], R[j, i], R[j, j] = c, -s, s, c
    return R


def segment_law(flexibility: Callable[[float], np.ndarray], length: float, ends: np.ndarray,
                n: int = 10) -> np.ndarray:
    """The classical law of a beam segment whose ends move as a uniform strain would move
    them, its interior free: OpenSG's aperiodic segment at the beam level.

    With the forces ``F(x) = expm(T_RATE x) F0`` of a beam with no distributed load, the
    relative motion of the ends is ``Phi F0``, ``Phi = int G^T S G dx``, and a uniform strain
    ``psi`` moves them by ``H psi``, ``H = int G^T dx``. The energy per unit length is then
    ``psi^T (H^T Phi^-1 H / L) psi / 2``. OpenSG's end faces carry their classical (shear
    free) solutions of the prismatic section, so the shear strains of ``psi`` are those
    ``ends`` (the middle section's prismatic 6 x 6) gives with no shear force,
    ``psi = P psi_c``. Returned in the classical order."""
    g, w = np.polynomial.legendre.leggauss(n)
    Phi, H = np.zeros((6, 6)), np.zeros((6, 6))
    for gi, wi in zip(g, w):
        x = 0.5 * length * gi
        G = sl.expm(T_RATE * x)
        Phi += 0.5 * length * wi * G.T @ flexibility(x) @ G
        H += 0.5 * length * wi * G.T
    K0 = ends
    c, s = CLASSICAL, [3, 4]
    P = np.zeros((6, 4))
    P[c, :] = np.eye(4)
    P[s, :] = -np.linalg.solve(K0[np.ix_(s, s)], K0[np.ix_(s, c)])
    return P.T @ H.T @ np.linalg.solve(Phi, H) @ P / length


def station_flexibility(seg: Segment, solved: bool = True) -> Callable[[float], np.ndarray]:
    """ASM's flexibility at ``x`` in the segment's fixed axes: tapered (``taper_rates``) or
    pretwisted (``initial_curvature``; frame B's ``k_Z`` is minus the engine rate), or the
    prismatic station's when ``solved`` is false."""
    if seg.twist:
        mesh0 = seg.section(0.0)
        k = (0.0, 0.0, -seg.twist) if solved else None
        S = SolidSectionAnalysis(mesh0, initial_curvature=k).flexibility
        return lambda x: turn(seg.twist * x) @ S @ turn(seg.twist * x).T

    def at(x: float) -> np.ndarray:
        mesh = seg.section(x)
        rates = seg.taper_rates(x) if (solved and seg.taper_rates is not None) else None
        return SolidSectionAnalysis(mesh, taper_rates=rates).flexibility
    return at


def asm_segment(seg: Segment) -> Dict[str, np.ndarray]:
    K0 = section_stiffness(seg.section(0.0))
    if seg.refined:
        return {"law": K0}
    return {"law": segment_law(station_flexibility(seg), seg.length, K0),
            "untapered": segment_law(station_flexibility(seg, solved=False), seg.length, K0)}


# ------------------------------------------------------------------ comparison
def scaled(K: np.ndarray, R: np.ndarray) -> float:
    """``max |K_ij - R_ij| / sqrt(R_ii R_jj)``."""
    K, R = np.asarray(K), np.asarray(R)
    return float((np.abs(K - R) / np.sqrt(np.abs(np.outer(np.diag(R), np.diag(R))))).max())


def mass_from_opensg(M) -> Dict[str, float]:
    """ASM's ``mass_properties`` keys from OpenSG's mass matrix (Timoshenko order)."""
    M = np.asarray(M)
    m = M[0, 0]
    return {"m": m, "y_m": M[2, 3] / m, "z_m": -M[1, 3] / m, "I_yy": M[4, 4], "I_zz": M[5, 5],
            "I_yz": -M[4, 5], "I_p": M[3, 3]}


def mass_error(asm: Dict[str, float], ref: Dict[str, float], size: float) -> float:
    m = ref["m"]
    errs = [abs(asm["m"] / m - 1)]
    errs += [abs(asm[k] - ref[k]) / size for k in ("y_m", "z_m")]
    errs += [abs(asm[k] - ref[k]) / ref["I_p"] for k in ("I_yy", "I_zz", "I_yz", "I_p")]
    return max(errs)


# ------------------------------------------------------------------ OpenSG side
def write_inputs() -> Dict[str, Path]:
    WORK.mkdir(exist_ok=True)
    paths = {}
    for name, build in SECTIONS.items():
        paths[name] = osg.write_opensg_section(build(), WORK / f"{name}.yaml", refined=1)
    for name, make in SEGMENTS.items():
        seg = make()
        xs = seg.positions()
        paths[name] = osg.write_opensg_segment([seg.section(x) for x in xs], xs, WORK / f"{name}.yaml",
                                               refined=seg.refined, aperiodic=seg.aperiodic)
    return paths


def record() -> dict:
    paths = write_inputs()
    data: dict = {}
    version = None
    for name, path in paths.items():
        out = osg.run_opensg(path)
        version = out["version"]
        data[name] = {"const_law": np.asarray(out["const_law"]).tolist()}
        if name in SECTIONS and out.get("mass") is not None:
            data[name]["mass"] = np.asarray(out["mass"]).tolist()
        print(f"  {name}: done")
    data["_provenance"] = {
        "program": "OpenSG", "version": version, "recorded": datetime.date.today().isoformat(),
        "command": "python benchmarks/opensg_same_mesh/run.py --opensg",
        "adapter": "anisotropic_section_model.external.opensg (driver run_opensg.py, opensg.msg_homo)",
        "orders": "sections: Timoshenko [e11 2e12 2e13 k1 k2 k3]; segments: classical [e11 k1 k2 k3] "
                  "(refined 0), prismatic_layered Timoshenko",
        "input_sha256": {name: osg.input_sha256(p) for name, p in paths.items()},
    }
    REFERENCE.write_text(json.dumps(data, indent=1) + "\n")
    return data


# ------------------------------------------------------------------ report
def compare(ref: dict) -> dict:
    rows: dict = {"sections": {}, "segments": {}}
    for name, build in SECTIONS.items():
        mesh = build()
        K = section_stiffness(mesh)
        R = osg.to_engine(ref[name]["const_law"])
        size = float(np.ptp(mesh.nodes, axis=0).max())
        rows["sections"][name] = {"scaled": scaled(K, R),
                                  "mass": mass_error(section_mass(mesh), mass_from_opensg(ref[name]["mass"]), size)}
    for name, make in SEGMENTS.items():
        seg = make()
        a = asm_segment(seg)
        if seg.refined:
            R = osg.to_engine(ref[name]["const_law"])
            rows["segments"][name] = {"scaled": scaled(a["law"], R), "note": seg.note}
            continue
        R = osg.to_engine_classical(ref[name]["const_law"])
        rel = np.diag(a["law"]) / np.diag(R) - 1
        rel0 = np.diag(a["untapered"]) / np.diag(R) - 1
        row = {"note": seg.note, "diag": rel.tolist(), "diag_prismatic": rel0.tolist()}
        if seg.twist:
            row["coupling"] = float(a["law"][0, 3] / R[0, 3] - 1)
            row["coupling_value"] = float(R[0, 3] / np.sqrt(R[0, 0] * R[3, 3]))
        rows["segments"][name] = row
    return rows


def write_results(rows: dict, ref: dict) -> None:
    prov = ref["_provenance"]
    out = ["# Results: ASM against OpenSG", "",
           f"OpenSG {prov['version']}, recorded {prov['recorded']} (`{prov['command']}`). Written by `run.py`.", "",
           "## Same mesh (Q4), 6 x 6 and mass", "",
           "| section | 6 x 6, max scaled | mass, max relative |", "| --- | --- | --- |"]
    for name, r in rows["sections"].items():
        out.append(f"| `{name}` | {r['scaled']:.1e} | {r['mass']:.1e} |")
    out += ["", "## Segments, classical law (ASM stations folded into the segment law)", "",
            ("Relative difference of each diagonal term, ASM / OpenSG - 1, with ASM's solved stations "
             "(tapered or pretwisted) and, in brackets, with the prismatic stations of the same geometry."), "",
            "| segment | " + " | ".join(CLASSICAL_LABELS) + " | extension-twist |",
            "| --- | " + " | ".join("---" for _ in CLASSICAL_LABELS) + " | --- |"]
    for name, r in rows["segments"].items():
        if "diag" not in r:
            out.append(f"| `{name}` ({r['note']}) | 6 x 6 max scaled {r['scaled']:.1e} | | | | |")
            continue
        cells = [f"{a:+.1e} ({b:+.1e})" for a, b in zip(r["diag"], r["diag_prismatic"])]
        tw = f"{r['coupling']:+.1e} (coupling {r['coupling_value']:.3f})" if "coupling" in r else ""
        out.append(f"| `{name}` ({r['note']}) | " + " | ".join(cells) + f" | {tw} |")
    (HERE / "RESULTS.md").write_text("\n".join(out) + "\n")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--opensg", action="store_true", help="rerun OpenSG and record its numbers")
    args = p.parse_args(argv)
    ref = record() if args.opensg else json.loads(REFERENCE.read_text())
    rows = compare(ref)
    write_results(rows, ref)
    print(json.dumps(rows, indent=1))
    (HERE / "results.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
