"""Layup derivatives of ASM's solid section against finite differences of ANBA4.

    python benchmarks/anba4_layup_derivatives/run.py            # ASM against the stored ANBA4 numbers
    python benchmarks/anba4_layup_derivatives/run.py --anba4    # runs ANBA4 again first

A code-to-code check. For each parameter (a ply's angle, tilt or thickness) the section is
rebuilt at six values either side of its design (``layup_sections``), ANBA4 solves all six, and
their seven-point central difference is compared with ``solid.solid_section_derivative`` and
``solid.layup_sensitivity.point_stress_derivative`` at the design. ANBA4 never sees ASM's
derivative code, and ASM never sees the changed sections.

ANBA4 (GPL-3.0) and DOLFIN are never part of this repository: ``../anba4_same_mesh/README.md``
says how to install them. ``anba4_reference.json`` keeps ANBA4's numbers, with their provenance
and a fingerprint of every input, so ``tests/test_benchmark_anba4_layup_derivatives.py`` can
gate ASM anywhere.
"""

from __future__ import annotations

import datetime
import importlib.util
import json
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Dict, List

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.append(str(HERE))

from anisotropic_section_model.axes import to_swapped  # noqa: E402
from anisotropic_section_model.external.anba4 import (  # noqa: E402
    ANBA4_FROM_ASM, STRESS_FROM_ASM, anba4_python, from_anba4, run_anba4, write_anba4)
from anisotropic_section_model.solid import SolidSectionAnalysis, solid_section_derivative  # noqa: E402
from anisotropic_section_model.solid.layup_sensitivity import (  # noqa: E402
    TiltParameter, point_stress_derivative)
from anisotropic_section_model.thin_walled import LayupParameter  # noqa: E402

from layup_sections import PARAMETERS, SECTIONS, without_tilt  # noqa: E402

_spec = importlib.util.spec_from_file_location("anba4_same_mesh_tools", HERE.parent / "anba4_same_mesh" / "run.py")
_tools = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_tools)
fingerprint, fingerprints_match, load_for = _tools.fingerprint, _tools.fingerprints_match, _tools.load_for

REFERENCE = HERE / "anba4_reference.json"
WORK = HERE / "_work"

#: seven-point central difference: step -> weight. Its error is ``h^6 f^(7) / 140``.
WEIGHTS = {-3: -1 / 60, -2: 3 / 20, -1: -3 / 4, 1: 3 / 4, 2: -3 / 20, 3: 1 / 60}
#: five-point difference of the inner runs, to show how far the seven-point one has converged
WEIGHTS_5 = {-2: 1 / 12, -1: -2 / 3, 1: 2 / 3, 2: -1 / 12}
#: step of an angle or a tilt [deg], and of a thickness (as a part of the ply's thickness)
STEP_DEG, STEP_THICKNESS = 0.5, 0.025
#: stresses are compared in this many cells per section, evenly spread
CELLS = 16
#: largest difference allowed, over the largest entry of the derivative (README, "Tolerance")
TOLERANCE = 1e-7


def key(ply, kind) -> str:
    return f"L{ply[0]}.p{ply[1] + 1}.{kind}"


def step_of(section: str, ply, kind) -> float:
    return STEP_THICKNESS * SECTIONS[section].layup[ply[0]][ply[1]].t if kind == "thickness" else STEP_DEG


def parameter(ply, kind):
    return TiltParameter(*ply) if kind == "tilt" else LayupParameter(*ply, kind)


def cells_of(mesh) -> List[int]:
    return sorted({int(round(v)) for v in np.linspace(0, len(mesh.elements) - 1, CELLS)})


def engine_to_anba4(K) -> np.ndarray:
    p = list(ANBA4_FROM_ASM)
    return np.asarray(K)[np.ix_(p, p)]


# ------------------------------------------------------------------ ASM
def asm(section: str) -> Dict:
    """ASM's derivatives at the design, in ANBA4's order; stresses per cell, in material axes."""
    mesh = SECTIONS[section].mesh()
    an = SolidSectionAnalysis(mesh)
    out = dict(K=engine_to_anba4(an.stiffness), derivatives={})
    load = load_for(out["K"])
    f, order, cells = from_anba4(load), list(STRESS_FROM_ASM), cells_of(mesh)
    element = np.array([p.element for p in an._points])
    weight = np.array([p.weight for p in an._points])
    mean = {c: weight * (element == c) / weight[element == c].sum() for c in cells}
    sig = np.array([mean[c] @ np.array([s.stress_material for s in an.point_stresses(f)]) for c in cells])
    out.update(load=load, cells=cells, stress=sig[:, order])
    for ply, kind in PARAMETERS[section]:
        par = parameter(ply, kind)
        d = solid_section_derivative(an, par)
        ds = point_stress_derivative(an, par) @ f
        out["derivatives"][key(ply, kind)] = dict(K=to_swapped(d.stiffness), M=to_swapped(d.mass_matrix),
                                                  stress=np.array([mean[c] @ ds for c in cells])[:, order])
    return out


# ------------------------------------------------------------------ ANBA4
def runs(section: str):
    """Every ANBA4 input of a section: ``(name, mesh)``, the design first."""
    s = SECTIONS[section]
    yield "design", without_tilt(s.mesh())
    for ply, kind in PARAMETERS[section]:
        for k in WEIGHTS:
            yield f"{key(ply, kind)}{k:+d}", without_tilt(s.mesh((ply, kind, k * step_of(section, ply, kind))))


def fingerprints(section: str) -> Dict[str, Dict]:
    with tempfile.TemporaryDirectory() as tmp:
        return {name: fingerprint(write_anba4(mesh, Path(tmp) / "x.json")) for name, mesh in runs(section)}


def solve(section: str) -> Dict:
    """Run ANBA4 on every input of ``section`` and keep its numbers."""
    WORK.mkdir(exist_ok=True)
    todo = list(runs(section))
    an = SolidSectionAnalysis(todo[0][1])
    load, cells = load_for(engine_to_anba4(an.stiffness)), cells_of(todo[0][1])

    def one(item):
        name, mesh = item
        stem = f"{section}_{name}"
        r = run_anba4(write_anba4(mesh, WORK / f"{stem}.json", loads=[load]), WORK / f"{stem}.out.json")
        return name, dict(K=r["K"], M=r["M"], stress=[[float(f"{v:.13g}") for v in r["loads"][0]["local"][c]] for c in cells],
                          runtime=r["runtime"], version=r["program_version"])

    first = one(todo[0])                                # compiles DOLFIN's forms once
    with ThreadPoolExecutor(4) as pool:
        got = dict([first, *pool.map(one, todo[1:])])
    runtime, version = first[1]["runtime"], first[1]["version"]
    for r in got.values():
        del r["runtime"], r["version"]
    return dict(load=load, cells=cells, runs=got, fingerprints=fingerprints(section), runtime=runtime,
                version=version)


def in_ply_axes(section: str, change, cells, stress) -> np.ndarray:
    """ANBA4's material-axis stresses of ``cells`` in the axes of the tilted ply.

    ``without_tilt`` keeps the fibre and turns the other two axes about it, so a tilted ply's
    stresses come back in turned axes. Nothing changes in a section without tilt.
    """
    mesh = SECTIONS[section].mesh(change)
    stress = np.array(stress)
    if not any(mesh.tilt):
        return stress
    seen, order = without_tilt(mesh), list(STRESS_FROM_ASM)
    for i, c in enumerate(cells):
        turn = mesh.element_axes(c).T @ seen.element_axes(c)
        s = np.empty(6)
        s[order] = stress[i]
        t = turn @ np.array([[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]]) @ turn.T
        stress[i] = np.array([t[0, 0], t[1, 1], t[2, 2], t[1, 2], t[0, 2], t[0, 1]])[order]
    return stress


def difference(ref: Dict, section: str, ply, kind, weights=WEIGHTS) -> Dict[str, np.ndarray]:
    """ANBA4's central difference for one parameter: ``K``, ``M`` and ``stress``."""
    h, name = step_of(section, ply, kind), key(ply, kind)
    out = {q: sum(w * np.asarray(ref["runs"][f"{name}{k:+d}"][q]) for k, w in weights.items()) / h for q in ("K", "M")}
    out["stress"] = sum(w * in_ply_axes(section, (ply, kind, k * h), ref["cells"], ref["runs"][f"{name}{k:+d}"]["stress"])
                        for k, w in weights.items()) / h
    return out


# ------------------------------------------------------------------ comparison
def scale(K) -> np.ndarray:
    d = np.sqrt(np.abs(np.diag(np.asarray(K))))
    return np.outer(d, d)


def error(A, R, by=1.0) -> float:
    """Largest entry of ``A - R`` over the largest of ``R``, both divided by ``by`` entry by entry."""
    A, R = np.asarray(A) / by, np.asarray(R) / by
    top = float(np.abs(R).max())
    return float(np.abs(A - R).max()) / top if top > 0 else float(np.abs(A).max())


def compare(section: str, ref: Dict) -> Dict[str, Dict[str, float]]:
    """Per parameter: the differences between ASM's derivatives and ANBA4's, and how far ANBA4's
    difference itself still moves from five points to seven."""
    A = asm(section)
    by_K, by_M = scale(ref["runs"]["design"]["K"]), scale(ref["runs"]["design"]["M"])
    out = {}
    for ply, kind in PARAMETERS[section]:
        a = A["derivatives"][key(ply, kind)]
        r, r5 = difference(ref, section, ply, kind), difference(ref, section, ply, kind, WEIGHTS_5)
        row = dict(K=error(a["K"], r["K"], by_K), K_5_to_7=error(r5["K"], r["K"], by_K),
                   stress=error(a["stress"], r["stress"]), stress_5_to_7=error(r5["stress"], r["stress"]))
        if kind == "thickness":
            row["M"] = error(a["M"], r["M"], by_M)
        else:                                           # turning a ply moves no mass
            row["M"] = float(np.abs(a["M"] / by_M).max())
        out[key(ply, kind)] = row
    return out


def results_md(res: Dict, prov: Dict) -> str:
    def f(v):
        return f"{v:.1e}"

    lines = ["# ASM's layup derivatives against ANBA4's finite differences", "",
             f"Written by `run.py`. ANBA4 commit {prov['version']}, {prov['runtime']}, {prov['date']}.", "",
             "Largest difference over the largest entry of each derivative (6 × 6 and mass matrix entries",
             "scaled by the section's own diagonal). \"5 to 7\" is how far ANBA4's difference moves when",
             "two more runs are used: what is left of its own error is smaller still.", "",
             "| section | parameter | 6 × 6 | (5 to 7) | mass matrix | cell-mean stresses | (5 to 7) |",
             "|---|---|---|---|---|---|---|"]
    for s, rows in res.items():
        for k, r in rows.items():
            lines.append(f"| {s} | {k} | {f(r['K'])} | {f(r['K_5_to_7'])} | {f(r['M'])} | "
                         f"{f(r['stress'])} | {f(r['stress_5_to_7'])} |")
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
                        command="python benchmarks/anba4_layup_derivatives/run.py --anba4")
        stored["_provenance"] = prov
        REFERENCE.write_text(json.dumps(stored, separators=(",", ":")) + "\n")
    res = {s: compare(s, stored[s]) for s in SECTIONS}
    text = results_md(res, stored["_provenance"])
    (HERE / "RESULTS.md").write_text(text, encoding="utf-8")
    print(text)
    worst = max(v for rows in res.values() for r in rows.values() for k, v in r.items() if not k.endswith("_7"))
    return int(worst > TOLERANCE)


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
