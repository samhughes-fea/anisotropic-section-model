"""ASM's section damping matrix against ANBA4's own solution of the section.

    python benchmarks/anba4_damping/run.py            # ASM against the stored ANBA4 numbers
    python benchmarks/anba4_damping/run.py --anba4    # runs ANBA4 again first

ANBA4 has no damping. Two code-to-code checks take it from ANBA4's elastic answers:

1. **Energies, ply by ply.** ANBA4's stresses under each unit force give the energy each ply loses,
   ``int s^T S C'' S s dA`` (Adams and Bacon's method). It is the loss of the section's flexibility
   under an axial force, two bending moments and a torque, where the warping minimises the
   energy. ASM's side is ``F D F`` with only that ply damped.
2. **The whole 6 x 6.** ANBA4 solves the section with every ply's stiffness changed to
   ``C + t C''`` at six real ``t``. The odd polynomial through its answers, taken at ``t = i``, is
   ``Im K(C + i C'')``, which is ASM's ``damping_matrix``, shear included.

The sections are those of ``../anba4_layup_derivatives``, the strip without its tilts.
"""

from __future__ import annotations

import datetime
import importlib.util
import json
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from typing import Dict, List, Optional

import numpy as np
from laminate_constitutive_model import DampingProperties

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE.parent / "anba4_layup_derivatives"))

from anisotropic_section_model.external.anba4 import (  # noqa: E402
    ANBA4_FROM_ASM, STRESS_FROM_ASM, anba4_python, run_anba4, write_anba4)
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402

from layup_sections import CARBON, CORE, GLASS, SECTIONS  # noqa: E402

_spec = importlib.util.spec_from_file_location("anba4_same_mesh_tools", HERE.parent / "anba4_same_mesh" / "run.py")
_tools = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_tools)
fingerprint, fingerprints_match = _tools.fingerprint, _tools.fingerprints_match

REFERENCE = HERE / "anba4_reference.json"
WORK = HERE / "_work"

#: made-up loss factors, a different one on every modulus (material number -> eta)
LOSS = {1: DampingProperties(eta11=0.002, eta22=0.011, eta33=0.013, eta23=0.017, eta13=0.014, eta12=0.016),
        2: DampingProperties(eta11=0.004, eta22=0.009, eta33=0.012, eta23=0.015, eta13=0.010, eta12=0.013),
        3: DampingProperties(eta11=0.018, eta22=0.025, eta33=0.021, eta23=0.030, eta13=0.027, eta12=0.023)}
ELASTIC = {1: CARBON, 2: GLASS, 3: CORE}
#: the factor on the loss factors of the energy check: ``Im F*`` is linear in them to ``eta^2``, and
#: complex arithmetic loses no digits in a small imaginary part
SMALL = 1e-5
#: the real ``t`` of the second check, either sign
STEPS = (1, 2, 3)
#: ANBA4's axial force, two bending moments and torque
ENERGY_LOADS = [2, 3, 4, 5]
#: largest difference allowed, over the largest entry (README, "Tolerance")
TOLERANCE = 1e-7


def engine_to_anba4(K) -> np.ndarray:
    p = list(ANBA4_FROM_ASM)
    return np.asarray(K)[np.ix_(p, p)]


def scaled(eta: DampingProperties, by: float) -> DampingProperties:
    return DampingProperties(*(by * getattr(eta, f"eta{k}") for k in ("11", "22", "33", "23", "13", "12")))


def base_mesh(section: str) -> SectionMesh:
    return replace(SECTIONS[section].mesh(), tilt=None, velocities=None)


def ply_numbers(mesh: SectionMesh):
    """The plies in order, and each element's number among them."""
    names = sorted(set(mesh.plies))
    return names, [names.index(p) for p in mesh.plies]


def damped(section: str, ply: Optional[int] = None, by: float = 1.0) -> SectionMesh:
    """The section with loss factors in every ply, or in ply number ``ply`` only."""
    mesh = base_mesh(section)
    names, number = ply_numbers(mesh)
    of = {n: m for n, m in zip(number, mesh.material_ids)}
    materials = {n + 1: (replace(ELASTIC[m], damping=scaled(LOSS[m], by)) if ply in (None, n) else ELASTIC[m])
                 for n, m in of.items()}
    return replace(mesh, material_ids=[n + 1 for n in number], materials=materials)


def stiffened(section: str, t: float) -> SectionMesh:
    """The elastic section with every material's stiffness changed to ``C + t C''``."""
    mesh = base_mesh(section)
    materials = {}
    for m in mesh.materials:
        p = ELASTIC[m]
        S = np.linalg.inv(p.stiffness() + t * replace(p, damping=LOSS[m]).loss_stiffness())
        E1, E2, E3, G23, G13, G12 = 1.0 / np.diag(S)
        materials[m] = SolidMaterial(E1, E2, E3, G12, G13, G23, -S[0, 1] * E1, -S[0, 2] * E1, -S[1, 2] * E2, rho=p.rho)
    return replace(mesh, materials=materials)


# ------------------------------------------------------------------ ANBA4
def runs(section: str):
    yield "design", base_mesh(section)
    for k in STEPS:
        yield f"t{k:+d}", stiffened(section, k)
        yield f"t{-k:+d}", stiffened(section, -k)


def fingerprints(section: str) -> Dict[str, Dict]:
    with tempfile.TemporaryDirectory() as tmp:
        return {name: fingerprint(write_anba4(mesh, Path(tmp) / "x.json")) for name, mesh in runs(section)}


def solve(section: str) -> Dict:
    WORK.mkdir(exist_ok=True)

    def one(item):
        name, mesh = item
        groups = ply_numbers(mesh)[1] if name == "design" else None
        inp = write_anba4(mesh, WORK / f"{section}_{name}.json", groups=groups)
        return name, run_anba4(inp, WORK / f"{section}_{name}.out.json")

    todo = list(runs(section))
    first = one(todo[0])
    with ThreadPoolExecutor(4) as pool:
        got = dict([first, *pool.map(one, todo[1:])])
    H = np.array(got["design"]["stress_products"]).reshape(-1, 36, 36)
    return dict(K={n: r["K"] for n, r in got.items()}, fingerprints=fingerprints(section),
                plies=[list(p) for p in ply_numbers(base_mesh(section))[0]],
                stress_products=[[float(f"{v:.13g}") for v in h[np.triu_indices(36)]] for h in H],
                runtime=got["design"]["runtime"], version=got["design"]["program_version"])


def stress_products(ref: Dict) -> np.ndarray:
    """Per ply, ``int s_ia s_jb dA`` on ``[i, a, j, b]`` in ANBA4's order."""
    out = np.zeros((len(ref["stress_products"]), 36, 36))
    iu = np.triu_indices(36)
    for h, v in zip(out, ref["stress_products"]):
        h[iu] = v
        h.T[iu] = v
    return out.reshape(-1, 6, 6, 6, 6)


# ------------------------------------------------------------------ comparison
def energy(H: np.ndarray, law: np.ndarray) -> np.ndarray:
    """``int s_i^T law s_j dA`` (6, 6) of one ply, ``law`` (6, 6) in ASM's material order."""
    p = list(STRESS_FROM_ASM)
    return np.einsum("iajb,ab->ij", H, law[np.ix_(p, p)])


def error(A, R, by) -> float:
    A, R = np.asarray(A) / by, np.asarray(R) / by
    return float(np.abs(A - R).max() / np.abs(R).max())


def scale(K) -> np.ndarray:
    d = np.sqrt(np.abs(np.diag(np.asarray(K))))
    return np.outer(d, d)


def compare(section: str, ref: Dict) -> Dict:
    """The largest differences: ANBA4's own energy balance, ASM's loss per ply on the four loads the
    energies hold for (and what they miss under a shear force), and the whole damping matrix."""
    K = np.asarray(ref["K"]["design"])
    F = np.linalg.inv(K)
    by_F, by_K = scale(F), scale(K)
    H, mesh = stress_products(ref), base_mesh(section)
    names, number = ply_numbers(mesh)
    material = {n: m for n, m in zip(number, mesh.material_ids)}
    stored = sum(energy(H[n], ELASTIC[material[n]].compliance()) for n in range(len(names)))
    four = np.ix_(ENERGY_LOADS, ENERGY_LOADS)
    out = dict(energy_balance=error(stored, F, by_F), plies={})
    total_asm, total_energy = np.zeros((6, 6)), np.zeros((6, 6))
    for n, ply in enumerate(names):
        p = replace(ELASTIC[material[n]], damping=scaled(LOSS[material[n]], SMALL))
        lost = energy(H[n], p.compliance() @ p.loss_stiffness() @ p.compliance()) / SMALL
        an = SolidSectionAnalysis(damped(section, n, SMALL))
        FA = np.linalg.inv(engine_to_anba4(an.stiffness))
        asm = FA @ engine_to_anba4(an.damping_matrix) @ FA / SMALL
        out["plies"][f"L{ply[0]}.p{ply[1] + 1}"] = error(asm[four], lost[four], by_F[four])
        total_asm += asm
        total_energy += lost
    out["energy_missing_in_shear"] = error(total_energy, total_asm, by_F)
    odd = [0.5 * (np.asarray(ref["K"][f"t{k:+d}"]) - np.asarray(ref["K"][f"t{-k:+d}"])) for k in STEPS]
    powers = np.array([[k, k ** 3, k ** 5] for k in STEPS], dtype=float)
    c = np.linalg.solve(powers, np.array(odd).reshape(3, 36)).reshape(3, 6, 6)
    D = engine_to_anba4(SolidSectionAnalysis(damped(section)).damping_matrix)
    out.update(damping=error(D, c[0] - c[1] + c[2], by_K), damping_first_order_only=error(D, c[0], by_K))
    return out


def results_md(res: Dict, prov: Dict) -> str:
    head = ("| section | ANBA4's strain energy against its own flexibility | loss of each ply by its energy "
            "(axial force, bending, torque), worst ply | whole 6 × 6 |")
    missing = ("What the energies miss once shear forces are included, because their warping does not minimise the energy "
               "(R16 section 3.3):")
    lines = ["# ASM's damping matrix against ANBA4's solution", "",
             f"Written by `run.py`. ANBA4 commit {prov['version']}, {prov['runtime']}, {prov['date']}.", "",
             "Largest difference over the largest entry, each entry scaled by the section's own diagonal.", "",
             head, "|---|---|---|---|"]
    for s, r in res.items():
        lines.append(f"| {s} | {r['energy_balance']:.1e} | {max(r['plies'].values()):.1e} ({len(r['plies'])} plies) "
                     f"| {r['damping']:.1e} |")
    lines += ["", missing, "", "| section | difference |", "|---|---|"]
    lines += [f"| {s} | {r['energy_missing_in_shear']:.1e} |" for s, r in res.items()]
    return "\n".join(lines) + "\n"


def main(argv: List[str]) -> int:
    stored = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    if "--anba4" in argv:
        if anba4_python() is None:
            raise SystemExit("set ANBA4_PYTHON to an interpreter with anba4 and dolfin")
        stored = {}
        for s in SECTIONS:
            stored[s] = solve(s)
            prov = dict(program="ANBA4", source="https://github.com/ANBA4/anba4", version=stored[s].pop("version"),
                        runtime=stored[s].pop("runtime"), date=datetime.date.today().isoformat(),
                        command="python benchmarks/anba4_damping/run.py --anba4")
        stored["_provenance"] = prov
        REFERENCE.write_text(json.dumps(stored, separators=(",", ":")) + "\n")
    res = {s: compare(s, stored[s]) for s in SECTIONS}
    text = results_md(res, stored["_provenance"])
    (HERE / "RESULTS.md").write_text(text, encoding="utf-8")
    print(text)
    for s, r in res.items():
        print(s, {k: f"{v:.1e}" for k, v in r["plies"].items()}, f"{r['damping_first_order_only']:.1e}")
    worst = max(max(r["energy_balance"], r["damping"], *r["plies"].values()) for r in res.values())
    return int(worst > TOLERANCE)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
