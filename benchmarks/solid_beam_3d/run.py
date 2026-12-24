"""ASM's sections against 3D solid models of whole beams in CalculiX and Abaqus.

    python benchmarks/solid_beam_3d/run.py              # compare with the recorded numbers
    python benchmarks/solid_beam_3d/run.py --calculix   # rerun CalculiX and record it
    python benchmarks/solid_beam_3d/run.py --abaqus     # rerun Abaqus (licensed) and record it

A section code assumes the beam's Saint-Venant state; a 3D solid model does not. Each beam here
is meshed with 20-node bricks, clamped at the root and loaded at the tip by the six section
forces one at a time. Far from both ends the strain energy of a slab, for every pair of forces,
must be the section flexibility's (``external.solid_beam``)::

    W_ij = int_slab eps_i . sigma_j dV = int_slab F_i(x)^T S(x) F_j(x) dx

For a uniform beam the 21 energies give the full 6 x 6 back, couplings included. For a tapered
or twisted beam the energies themselves are compared, with ``S(x)`` ASM's solved tapered or
twisted stations, and with the prismatic stations to show the size of the effect.

The beams are synthetic. ``solid_beam_reference.json`` holds only the programs' energies, with
their provenance and the SHA-256 of the input deck (the same deck for both programs).
"""

from __future__ import annotations

import argparse
import datetime
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Callable, Dict

import numpy as np

from anisotropic_section_model.external import solid_beam as sb
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.material import material_axes
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh

HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "solid_beam_reference.json"
WORK = HERE / "_work"
FORCES = ("N", "M_y", "M_z", "V_y", "V_z", "T")
PROGRAMS = {"calculix": "CalculiX", "abaqus": "Abaqus"}

ALUMINIUM = SolidMaterial.isotropic(70e9, 0.33, 2700.0)
CARBON = SolidMaterial(140e9, 10e9, 10e9, 5e9, 5e9, 3.5e9, 0.3, 0.3, 0.45, 1600.0)
GLASS = SolidMaterial(45e9, 12e9, 12e9, 5e9, 5e9, 4e9, 0.28, 0.28, 0.4, 1950.0)


# ------------------------------------------------------------------ sections and beams
def rectangle(b: float, h: float, n_y: int, n_z: int, materials, data) -> SectionMesh:
    return structured_mesh([rectangle_patch(-b / 2, -h / 2, b, h, n_y, n_z, data)], materials)


def box(materials, along: int = 1) -> SectionMesh:
    """The 0.3 x 0.1 box with 10 mm walls of ``benchmarks/opensg_same_mesh`` in ``Q8``: walls at
    +30 degrees to their own direction going round, material 2 in the left web's outer half."""
    b, d, t = 0.3, 0.1, 0.01
    nw, nd = 28 // along, 8 // along
    patches = []
    for z, a in ((d / 2 - t, 0.0), (-d / 2, 180.0)):
        for y, w, n in ((-b / 2, t / 2, 1), (-b / 2 + t / 2, t / 2, 1), (-b / 2 + t, b - 2 * t, nw), (b / 2 - t, t, 1)):
            patches.append(rectangle_patch(y, z, w, t, n, 1, lambda u, v, a=a: (1, 30.0, a)))
    patches.append(rectangle_patch(-b / 2, -d / 2 + t, t, d - 2 * t, 2, nd,
                                   lambda u, v: (2, 0.0, 270.0) if u < 0.5 else (1, 30.0, 270.0)))
    patches.append(rectangle_patch(b / 2 - t, -d / 2 + t, t, d - 2 * t, 1, nd, lambda u, v: (1, 30.0, 90.0)))
    return structured_mesh(patches, materials)


def _moved(m: SectionMesh, nodes, turn: float = 0.0) -> SectionMesh:
    return SectionMesh(nodes, m.elements, m.kinds, m.material_ids, m.theta, [a + turn for a in m.alpha], m.materials)


@dataclass
class Case:
    """``solved(x)`` and ``prismatic(x)`` are ASM's flexibilities at ``x`` in the fixed axes."""
    note: str
    beam: sb.SolidBeam
    solved: Callable[[float], np.ndarray]
    prismatic: Callable[[float], np.ndarray]
    uniform: bool = False


def _uniform(note: str, mesh: SectionMesh, length: float, n: int, slab) -> Case:
    S = SolidSectionAnalysis(mesh).flexibility
    return Case(note, sb.SolidBeam(lambda x: mesh, np.linspace(0.0, length, n + 1), slab), lambda x: S, lambda x: S, True)


def _tapered(note: str, mesh: SectionMesh, rate: float, length: float, n: int, slab) -> Case:
    """The depth grows as ``exp(rate (x - length / 2))`` and the fibres follow the walls."""
    @lru_cache(maxsize=None)
    def section(x: float) -> SectionMesh:
        return _moved(mesh, mesh.nodes * [1.0, np.exp(rate * (x - length / 2))])

    def axes(x: float, e: int) -> np.ndarray:
        nodes = section(x).nodes[np.asarray(mesh.elements[e])[:4]]
        t = np.array([1.0, 0.0, rate * nodes[:, 1].mean()])
        t /= np.linalg.norm(t)
        c, s = t[0], t[2]                   # the smallest rotation taking x to the fibre line t
        return np.array([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]]) @ material_axes(mesh.theta[e], mesh.alpha[e])

    def solved(x: float) -> np.ndarray:
        m = section(x)
        return SolidSectionAnalysis(m, taper_rates=m.nodes * [0.0, rate]).flexibility
    return Case(note, sb.SolidBeam(section, np.linspace(0.0, length, n + 1), slab, axes), solved,
                lambda x: SolidSectionAnalysis(section(x)).flexibility)


def _turn(phi: float) -> np.ndarray:
    """Section forces of the section turned by ``phi`` about ``+x``, in the fixed axes."""
    c, s = np.cos(phi), np.sin(phi)
    R = np.eye(6)
    for i in (1, 3):
        R[i:i + 2, i:i + 2] = [[c, -s], [s, c]]
    return R


def _twisted(note: str, mesh: SectionMesh, k: float, length: float, n: int, slab) -> Case:
    """The section turns about ``+x`` at the rate ``k``; frame B's ``k_Z`` is ``-k``."""
    def section(x: float) -> SectionMesh:
        c, s = np.cos(k * x), np.sin(k * x)
        return _moved(mesh, mesh.nodes @ np.array([[c, s], [-s, c]]), np.degrees(k * x))

    S = SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, -k)).flexibility
    S0 = SolidSectionAnalysis(mesh).flexibility
    return Case(note, sb.SolidBeam(section, np.linspace(0.0, length, n + 1), slab),
                lambda x: _turn(k * x) @ S @ _turn(k * x).T, lambda x: _turn(k * x) @ S0 @ _turn(k * x).T)


CASES: Dict[str, Callable[[], Case]] = {
    "layered_rectangle": lambda: _uniform(
        "carbon 0.1 x 0.05, +45 over -20 deg, the right half's walls turned by 90 deg",
        rectangle(0.1, 0.05, 8, 6, {1: CARBON}, lambda u, v: (1, 45.0 if v > 0.5 else -20.0, 0.0 if u < 0.5 else 90.0)),
        1.0, 40, (0.5, 0.6)),
    "composite_box": lambda: _uniform("carbon box 0.3 x 0.1, walls at 30 deg, glass in the left web",
                                      box({1: CARBON, 2: GLASS}), 6.0, 80, (2.7, 3.3)),
    "alu_box_taper": lambda: _tapered("aluminium box 0.3 x 0.1, depth slope 0.05",
                                      box({1: ALUMINIUM, 2: ALUMINIUM}), 0.5, 6.0, 80, (2.7, 3.3)),
    "composite_box_taper": lambda: _tapered("carbon box 0.3 x 0.1, depth slope 0.05",
                                            box({1: CARBON, 2: GLASS}), 0.5, 6.0, 80, (2.7, 3.3)),
    "strip_twist": lambda: _twisted("carbon strip 0.1 x 0.01 at 20 deg, pretwisted 0.2 rad per width",
                                    rectangle(0.1, 0.01, 10, 2, {1: CARBON}, lambda u, v: (1, 20.0, 0.0)),
                                    2.0, 1.0, 80, (0.45, 0.55)),
}


# ------------------------------------------------------------------ the programs
def input_sha256(name: str, folder: Path) -> str:
    deck = sb.write_solid_beam(CASES[name]().beam, folder / f"{name}.inp")
    return hashlib.sha256(deck.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def record(program: str, workers: int) -> Dict:
    run = sb.run_calculix if program == "calculix" else sb.run_abaqus
    folder = WORK / program

    def one(name: str) -> Dict:
        # its own folder: the programs write scratch files of fixed names
        (folder / name).mkdir(parents=True, exist_ok=True)
        r = run(CASES[name]().beam, folder / name, name, 2)
        print(f"  {name}: done", flush=True)
        return dict(version=r["version"], input_sha256=input_sha256(name, folder / name),
                    energies=[[float(f"{v:.8g}") for v in row] for row in r["energies"]])
    with ThreadPoolExecutor(workers) as pool:
        rows: Dict = dict(zip(CASES, pool.map(one, CASES)))
    rows["_provenance"] = dict(
        program=PROGRAMS[program], version=rows[next(iter(CASES))]["version"], recorded=datetime.date.today().isoformat(),
        command=f"python benchmarks/solid_beam_3d/run.py --{program}",
        adapter="anisotropic_section_model.external.solid_beam", element="C3D20R",
        orders="energies W_ij [J] of the slab for unit tip forces [N, M_y, M_z, V_y, V_z, T]")
    return rows


# ------------------------------------------------------------------ comparison
def relative(A, B) -> list:
    return (np.diag(A) / np.diag(B) - 1.0).tolist()


def coupling(A, B) -> float:
    d = np.sqrt(np.outer(np.diag(B), np.diag(B)))
    E = np.abs(np.asarray(A) - B) / d
    np.fill_diagonal(E, 0.0)
    return float(E.max())


def compare_case(name: str, ref: Dict) -> Dict:
    case = CASES[name]()
    W, W0 = sb.beam_energies(case.beam, case.solved), sb.beam_energies(case.beam, case.prismatic)
    out: Dict = dict(note=case.note, uniform=case.uniform)
    for program, rows in ref.items():
        E = np.asarray(rows[name]["energies"])
        A, B, P = W, E, W0
        if case.uniform:
            A = np.linalg.inv(case.solved(0.0))
            B = np.linalg.inv(sb.flexibility_from_energies(case.beam, E))
            P = A
        out[program] = dict(solved=relative(A, B), solved_coupling=coupling(A, B),
                            prismatic=relative(P, B), prismatic_coupling=coupling(P, B))
    return out


def write_results(rows: Dict, ref: Dict) -> None:
    lines = ["# Results: ASM's sections against 3D solid beams", ""]
    for program, data in ref.items():
        p = data["_provenance"]
        lines.append(f"- {p['program']} {p['version']}, {p['element']}, recorded {p['recorded']} (`{p['command']}`)")
    note = ("Written by `run.py`. `couplings` is the largest off-diagonal difference over the square root of the "
            "diagonal terms it couples.")
    lines += ["", note]
    head = "| beam | program | ASM's stations | {} | couplings |"
    for uniform, title, labels in (
            (True, "Uniform beams: the 6 x 6 stiffness, ASM against the 3D model", ("EA", "EI_y", "EI_z", "GA_y", "GA_z", "GJ")),
            (False, "Tapered and twisted beams: the slab's strain energy per tip force, ASM against the 3D model", FORCES)):
        lines += ["", f"## {title}", "", head.format(" | ".join(labels)), "| --- | --- | --- |" + " --- |" * 7]
        for name, r in rows.items():
            if r["uniform"] != uniform:
                continue
            for program in ref:
                for kind in ("solved",) if uniform else ("solved", "prismatic"):
                    v = r[program][kind]
                    lines.append(f"| `{name}` ({r['note']}) | {PROGRAMS[program]} | {'uniform' if uniform else kind} | "
                                 + " | ".join(f"{100 * a:+.2f} %" for a in v)
                                 + f" | {100 * r[program][kind + '_coupling']:.2f} % |")
    (HERE / "RESULTS.md").write_text("\n".join(lines) + "\n")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--calculix", action="store_true", help="rerun CalculiX and record its numbers")
    p.add_argument("--abaqus", action="store_true", help="rerun Abaqus and record its numbers")
    p.add_argument("--workers", type=int, default=2, help="beams solved at the same time")
    args = p.parse_args(argv)
    ref = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    for program in PROGRAMS:
        if getattr(args, program):
            ref[program] = record(program, args.workers)
            REFERENCE.write_text(json.dumps(ref, indent=1) + "\n")
    rows = {name: compare_case(name, ref) for name in CASES}
    write_results(rows, ref)
    (HERE / "results.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
