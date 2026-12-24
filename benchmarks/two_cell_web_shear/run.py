"""How the webs of a two-cell box share a shear force: which assumption sets it.

    python benchmarks/two_cell_web_shear/run.py       # rewrites RESULTS.md and results.json (half a minute)

An aluminium box 0.4 m x 0.2 m with a web at y = 0.05 m carries a vertical force of 10 kN through the
origin. The shear stress at mid-height of its three webs is computed four ways:

- ``textbook``: thin-walled shear flow solved here from its equations, without ASM's section code
  (a cut section, one constant per cell, equal twist rates, no torque);
- ``rigid``: ASM's thin-walled section, whose section is rigid in its own plane (R2, assumption A1);
- ``deformable``: the same thin Kirchhoff walls free to move in the section plane. This is the ring
  model of ``thin_walled.initial_curvature`` at zero rates, before the part that is subtracted there;
- ``solid``: ASM's solid section on the same walls meshed through their thickness.

Poisson's ratio and the wall thickness are varied, because a difference that comes from the
in-plane Poisson bending goes with Poisson's ratio and stays when the walls get thinner, and one
that comes from the walls' thickness does the opposite.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import numpy as np

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.section_analysis import T_RATE
from anisotropic_section_model.thin_walled import (
    MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.initial_curvature import _GAUSS, RING_ELEMENTS, _Model
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

HERE = Path(__file__).resolve().parent
A, H, YW = 0.2, 0.1, 0.05           # half width, half height, position of the inner web [m]
E, V = 70e9, 1e4                    # Young's modulus [Pa], shear force [N]
WEBS = {"left": (6, -A), "inner": (7, YW), "right": (3, A)}      # wall id, y
NUS, THICKNESSES = (0.0, 0.15, 0.3), (4e-3, 2e-3)


def textbook(t: float) -> np.ndarray:
    """Mid-height shear stress of the three webs by textbook shear flow (independent of Poisson's ratio)."""
    c = V * t / (2 * (2 * A) * t * H**2 + 3 * t * (2 * H) ** 3 / 12)      # dq/ds = -c z

    def cut(b):
        """Of the section cut at the foot of the web, over the cell side ``b`` wide: the flow at the
        bottom corner and its integrals up the outer web and over both flanges."""
        q = c * H * b
        return q, q * 2 * H + c * (2 * H) ** 3 / 12, q * b

    right, left = A - YW, A + YW
    (qR, webR, flR), (qL, webL, flL) = cut(right), cut(left)
    web = c * (2 * H) ** 3 / 12

    def perimeter(b):
        return 2 * b + 4 * H

    # anticlockwise constants of the right and left cells: equal twist rates, no torque
    M = np.array([[perimeter(right) / right + 2 * H / left, -2 * H / right - perimeter(left) / left], [right, left]])
    circulation = (flR + webR - web) / right - (web - flL - webL) / left
    torque = H * flR + A * webR + YW * web - H * flL - A * webL
    X = np.linalg.solve(M, [-circulation, -torque / (4 * H)])
    mid = c * H * H / 2
    return np.abs([qL + mid - X[1], mid + X[1] - X[0], qR + mid + X[0]]) / t


def section(nu: float, t: float) -> ThinWalledSectionAnalysis:
    points = {1: (-A, -H), 2: (YW, -H), 3: (A, -H), 4: (A, H), 5: (YW, H), 6: (-A, H)}
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5)]
    G = E / (2 * (1 + nu))
    wall = WallLaminate([make_ply(card_from_constants(E, E, G, nu, G, G, 2700.0), t, 0)])
    return ThinWalledSectionAnalysis(
        MidlineGeometry(points, [MidlineWall(i + 1, p, q, 1) for i, (p, q) in enumerate(pairs)]), {1: wall})


FORCE = np.array([0.0, 0.0, 0.0, 0.0, V, 0.0])


def rigid(an: ThinWalledSectionAnalysis, nu: float) -> np.ndarray:
    G = E / (2 * (1 + nu))
    return np.array([G * abs(an.wall_strains_at(w, H, FORCE)[1]) for w, _ in WEBS.values()])


def deformable(an: ThinWalledSectionAnalysis, nu: float) -> np.ndarray:
    model = _Model(an, (0.0, 0.0, 0.0))
    X = model._solution(T_RATE)[3]
    n = RING_ELEMENTS * an.n_sub                    # elements per wall
    s = np.array([(e + 0.5 * (x + 1.0)) / n for e in range(n) for x in _GAUSS[0]])
    walls = [w.wall_id for w in an.section.walls]
    out = []
    for wall, _ in WEBS.values():
        first = walls.index(wall) * len(s)
        gamma = [(op0 @ X[i] + op1 @ X[i] @ T_RATE)[2] @ FORCE for i, op0, op1, _, _ in
                 model.points[first:first + len(s)]]
        out.append(abs(np.polyfit(s - 0.5, gamma, 4)[-1]) * E / (2 * (1 + nu)))
    return np.array(out)


def solid(an: ThinWalledSectionAnalysis, t: float, elements_along: int = 40) -> np.ndarray:
    mesh = SectionMesh.from_thin_walled(an.section, an.laminates, elements_along=elements_along, rows_per_ply=2)
    points = SolidSectionAnalysis(mesh).point_stresses(FORCE)
    return np.array([np.mean([abs(p.stress[4]) for p in points if abs(p.y - y) < t / 2 and abs(p.z) < H / 25])
                     for _, y in WEBS.values()])


def case(nu: float, t: float) -> Dict[str, List[float]]:
    an = section(nu, t)
    return dict(textbook=textbook(t).tolist(), rigid=rigid(an, nu).tolist(),
                deformable=deformable(an, nu).tolist(), solid=solid(an, t).tolist())


def difference(row: Dict[str, List[float]], a: str, b: str) -> np.ndarray:
    return np.array(row[a]) / np.array(row[b]) - 1.0


def report(rows: List[Dict]) -> str:
    def pct(v):
        return " / ".join(f"{100 * x:+.2f}" for x in v)
    head = ("| Poisson's ratio | wall [mm] | rigid thin-walled against textbook | rigid thin-walled against solid | "
            "deformable thin-walled against solid |")
    lines = ["# Results: the webs of a two-cell box under a shear force", "",
             "Written by `run.py`. Mid-height shear stress of the left / inner / right web, relative differences in %.", "",
             head, "|---:|---:|---|---|---|"]
    for r in rows:
        lines.append(f"| {r['nu']:g} | {1e3 * r['t']:g} | {' / '.join(f'{100 * x:+.3f}' for x in difference(r, 'rigid', 'textbook'))} | "
                     f"{pct(difference(r, 'rigid', 'solid'))} | {pct(difference(r, 'deformable', 'solid'))} |")
    r = next(r for r in rows if r["nu"] == 0.3 and r["t"] == 4e-3)
    lines += ["", "Stresses [MPa] at Poisson's ratio 0.3 and 4 mm walls:", "", "| web | textbook | rigid | deformable | solid |",
              "|---|---:|---:|---:|---:|"]
    lines += [f"| {w} | " + " | ".join(f"{r[k][i] / 1e6:.3f}" for k in ("textbook", "rigid", "deformable", "solid")) + " |"
              for i, w in enumerate(WEBS)]
    return "\n".join(lines) + "\n"


def main() -> None:
    rows = [dict(nu=nu, t=t, **case(nu, t)) for nu in NUS for t in THICKNESSES]
    (HERE / "results.json").write_text(json.dumps(rows, indent=1) + "\n")
    (HERE / "RESULTS.md").write_text(report(rows))
    print(report(rows))


if __name__ == "__main__":
    main()
