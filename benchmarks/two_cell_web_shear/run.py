"""How the webs of a two-cell box share a shear force: which assumption sets it.

    python benchmarks/two_cell_web_shear/run.py       # rewrites RESULTS.md and results.json (a minute)

An aluminium box 0.4 m x 0.2 m with a web at y = 0.05 m carries a vertical force of 10 kN through the
origin. The shear stress at mid-height of its three webs is computed four ways:

- ``textbook``: thin-walled shear flow solved here from its equations, without ASM's section code
  (a cut section, one constant per cell, equal twist rates, no torque);
- ``rigid``: ASM's thin-walled section held rigid in its own plane (``hoop="free"``);
- ``deformable``: ASM's standard thin-walled section, the same thin Kirchhoff walls free to move in
  the section plane (``hoop="deformable"``);
- ``solid``: ASM's solid section on the same walls meshed through their thickness.

Poisson's ratio and the wall thickness are varied, because a difference that comes from the
in-plane Poisson bending goes with Poisson's ratio and stays when the walls get thinner, and one
that comes from the walls' thickness does the opposite.

The second part takes composite walls: the errors of both thin-walled sections in the shear
stiffnesses and in the webs' shear flows, against a 2D solid mesh whose elements meet at the joints.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import (
    MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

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


def geometry(outer: int = 1, outer_webs: int = 1, inner_web: int = 1) -> MidlineGeometry:
    """The box's mid-lines, with the laminate id of its flanges, outer webs and inner web."""
    points = {1: (-A, -H), 2: (YW, -H), 3: (A, -H), 4: (A, H), 5: (YW, H), 6: (-A, H)}
    walls = [(1, 2, outer), (2, 3, outer), (3, 4, outer_webs), (4, 5, outer), (5, 6, outer), (6, 1, outer_webs),
             (2, 5, inner_web)]
    return MidlineGeometry(points, [MidlineWall(i + 1, *w) for i, w in enumerate(walls)])


def isotropic(nu: float, t: float) -> WallLaminate:
    G = E / (2 * (1 + nu))
    return WallLaminate([make_ply(card_from_constants(E, E, G, nu, G, G, 2700.0), t, 0)])


FORCE = np.array([0.0, 0.0, 0.0, 0.0, V, 0.0])


def thin(hoop: str, nu: float, t: float) -> np.ndarray:
    G = E / (2 * (1 + nu))
    an = ThinWalledSectionAnalysis(geometry(), {1: isotropic(nu, t)}, hoop=hoop)
    return np.array([G * abs(an.wall_strains_at(w, H, FORCE)[1]) for w, _ in WEBS.values()])


def solid(nu: float, t: float, elements_along: int = 40) -> np.ndarray:
    mesh = SectionMesh.from_thin_walled(geometry(), {1: isotropic(nu, t)}, elements_along=elements_along, rows_per_ply=2)
    points = SolidSectionAnalysis(mesh).point_stresses(FORCE)
    return np.array([np.mean([abs(p.stress[4]) for p in points if abs(p.y - y) < t / 2 and abs(p.z) < H / 25])
                     for _, y in WEBS.values()])


def case(nu: float, t: float) -> Dict[str, List[float]]:
    return dict(textbook=textbook(t).tolist(), rigid=thin("free", nu, t).tolist(),
                deformable=thin("deformable", nu, t).tolist(), solid=solid(nu, t).tolist())


def difference(row: Dict[str, List[float]], a: str, b: str) -> np.ndarray:
    return np.array(row[a]) / np.array(row[b]) - 1.0


# ---------------------------------------------------------------------- composite walls
CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
ALUMINIUM = card_from_constants(E, E, E / 2.6, 0.3, E / 2.6, E / 2.6, 2700.0)
QUASI = (0, 45, -45, 90, 90, -45, 45, 0)
BIAX = (45, -45, -45, 45)
#: name: the (card, ply angles) of the flanges, the outer webs and the inner web
LAYUPS = {
    "aluminium": [(ALUMINIUM, (0,))] * 3,
    "carbon 0": [(CARBON, (0,))] * 3,
    "carbon 0/90": [(CARBON, (0, 90, 90, 0))] * 3,
    "carbon quasi-isotropic": [(CARBON, QUASI)] * 3,
    "glass triax 0/+-45": [(GLASS, (0, 45, -45, -45, 45, 0))] * 3,
    "carbon +-30": [(CARBON, (30, -30, -30, 30))] * 3,
    "carbon +-45": [(CARBON, BIAX)] * 3,
    "carbon 0 flanges, +-45 webs": [(CARBON, (0,))] + [(CARBON, BIAX)] * 2,
    "quasi-isotropic flanges, +-45 webs": [(CARBON, QUASI)] + [(CARBON, BIAX)] * 2,
    "carbon 20 all round, +-45 inner web": [(CARBON, (20,))] * 2 + [(CARBON, BIAX)],
}


def one_layer(card, angles, t: float) -> WallLaminate:
    """The laminate as one layer with its in-plane stiffness, so that a solid mesh needs no ply
    interfaces to meet at a joint. A single ply stays as it is."""
    if len(angles) == 1:
        return WallLaminate([make_ply(card, t, angles[0])])
    lam = WallLaminate([make_ply(card, t / len(angles), a) for a in angles])
    S = np.linalg.inv(lam.ABD()[:3, :3]) * t
    smeared = card_from_constants(1 / S[0, 0], 1 / S[1, 1], 1 / S[2, 2], -S[0, 1] / S[0, 0], 4.4e9, 4.4e9, 1600.0)
    return WallLaminate([make_ply(smeared, t, 0)])


def composite(name: str, t: float) -> Tuple[MidlineGeometry, Dict[int, WallLaminate]]:
    return geometry(1, 2, 3), {i + 1: one_layer(card, angles, t) for i, (card, angles) in enumerate(LAYUPS[name])}


def conforming_mesh(geo: MidlineGeometry, laminates: Dict[int, WallLaminate], t: float, along: int = 30,
                    across: int = 3) -> SectionMesh:
    """The box in 8-node elements that share their nodes at the joints: a grid of the plane, fine
    towards the joints, without its holes. The flanges run through at the joints.

    Independent of ``SectionMesh.from_thin_walled``, whose ``junctions="butt"`` makes the same joints;
    its default turns the plies round the corners, which is another section (D6 SM-022)."""
    def graded(a, b):
        return a + (b - a) * (1.0 - np.cos(np.linspace(0.0, np.pi, along + 1)[:-1])) / 2.0

    def lines(centres):
        """Grid lines through walls of thickness ``t`` at ``centres``, and between them."""
        out = []
        for k, c in enumerate(centres):
            out.extend(np.linspace(c - t / 2, c + t / 2, across + 1)[:-1])
            out.extend(graded(c + t / 2, centres[k + 1] - t / 2) if k + 1 < len(centres) else [c + t / 2])
        return np.array(out)

    # materials, ply angles and wall directions as ASM's own mesh of the same walls has them
    walls = SectionMesh.from_thin_walled(geo, laminates, elements_along=2, rows_per_ply=1)
    centre = np.array([walls.nodes[e].mean(axis=0) for e in walls.elements])
    in_flange = np.abs(np.abs(centre[:, 1]) - H) < t / 2
    index: Dict[Tuple[float, float], int] = {}
    nodes, elements, like = [], [], []

    def node(y, z):
        key = (round(y, 12), round(z, 12))
        if key not in index:
            index[key] = len(nodes)
            nodes.append((y, z))
        return index[key]

    ys, zs = lines([-A, YW, A]), lines([-H, H])
    for y0, y1 in zip(ys[:-1], ys[1:]):
        for z0, z1 in zip(zs[:-1], zs[1:]):
            y, z = 0.5 * (y0 + y1), 0.5 * (z0 + z1)
            web = min((-A, YW, A), key=lambda c: abs(y - c))
            flange = abs(abs(z) - H) < t / 2
            if not flange and abs(y - web) > t / 2:
                continue
            elements.append([node(*p) for p in ((y0, z0), (y1, z0), (y1, z1), (y0, z1), (y, z0), (y1, z), (y, z1), (y0, z))])
            on = (y, np.sign(z) * H) if flange else (web, 0.0)
            same = np.flatnonzero(in_flange == flange)
            like.append(same[np.argmin(np.hypot(*(centre[same] - on).T))])
    return SectionMesh(np.array(nodes), elements, ["Q8"] * len(elements), [walls.material_ids[k] for k in like],
                       [walls.theta[k] for k in like], [walls.alpha[k] for k in like], dict(walls.materials))


def solid_web_flows(analysis: SolidSectionAnalysis, t: float) -> np.ndarray:
    """Shear flow of the three webs at mid-height under a unit vertical force."""
    mesh = analysis.mesh
    centre = np.array([mesh.nodes[e].mean(axis=0) for e in mesh.elements])
    out = []
    points = analysis.point_stresses(np.eye(6)[4])
    for _, y in WEBS.values():
        inside = np.abs(centre[:, 0] - y) < t / 2
        z = np.abs(centre[inside, 1]).min()
        row = set(np.flatnonzero(inside & (np.abs(centre[:, 1]) < z + 1e-9)))
        mine = [(p.weight, s.stress[4]) for p, s in zip(analysis._points, points) if p.element in row]
        area = sum(w for w, _ in mine)
        out.append(t * sum(w * tau for w, tau in mine) / area)
    return np.array(out)


def composite_case(name: str, t: float, along: int = 30) -> Dict[str, Dict[str, List[float]]]:
    """Shear stiffnesses ``GA_y``, ``GA_z`` (``1 / F[V, V]``) and web shear flows of the three sections."""
    geo, laminates = composite(name, t)
    out = {}
    up = np.eye(6)[4]
    for key, hoop in (("rigid", "free"), ("deformable", "deformable")):
        an = ThinWalledSectionAnalysis(geo, laminates, hoop=hoop)
        recovery = SaintVenantRecovery(an)
        flows = []
        for wall, _ in WEBS.values():
            a, b = geo.endpoints(geo.wall(wall))
            flows.append(np.sign(b[1] - a[1]) * recovery.at(wall, H, up).resultants[2])
        out[key] = dict(GA=(1.0 / np.diag(an.flexibility)[3:5]).tolist(), webs=np.array(flows).tolist())
    analysis = SolidSectionAnalysis(conforming_mesh(geo, laminates, t, along))
    out["solid"] = dict(GA=(1.0 / np.diag(np.linalg.inv(analysis.stiffness))[3:5]).tolist(),
                        webs=solid_web_flows(analysis, t).tolist())
    return out


def composite_errors(row: Dict, key: str) -> np.ndarray:
    """``[GA_y, GA_z, worst web shear flow]``: relative errors against the solid section, the last
    as a share of the largest web shear flow."""
    GA = np.array(row[key]["GA"]) / np.array(row["solid"]["GA"]) - 1.0
    q, q0 = np.array(row[key]["webs"]), np.array(row["solid"]["webs"])
    return np.append(GA, np.abs(q - q0).max() / np.abs(q0).max())


def composite_report(rows: List[Dict]) -> str:
    intro = ("Errors in % against a solid mesh whose elements meet at the joints: the shear stiffnesses `1 / F[V, V]` "
             "and, under a vertical force, the worst web's shear flow as a share of the largest.")
    head = ("| walls | wall [mm] | GA_y rigid | GA_y deformable | GA_z rigid | GA_z deformable | web shear rigid | "
            "web shear deformable |")
    lines = ["", "## Composite walls", "", intro, "", head, "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        a, b = composite_errors(r, "rigid"), composite_errors(r, "deformable")
        cells = [f"{100 * v:+.1f}" for pair in zip(a[:2], b[:2]) for v in pair] + [f"{100 * v:.1f}" for v in (a[2], b[2])]
        lines.append(f"| {r['name']} | {1e3 * r['t']:g} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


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
    walls = [dict(name=name, t=t, **composite_case(name, t)) for name in LAYUPS for t in THICKNESSES]
    (HERE / "results.json").write_text(json.dumps(dict(aluminium=rows, composite=walls), indent=1) + "\n")
    text = report(rows) + composite_report(walls)
    (HERE / "RESULTS.md").write_text(text)
    print(text)


if __name__ == "__main__":
    main()
