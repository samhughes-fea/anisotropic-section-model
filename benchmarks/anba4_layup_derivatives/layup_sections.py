"""Three made-up layered sections, each a function of its ply angles, tilts and thicknesses.

``Section.mesh(change)`` rebuilds the section from its layup with one parameter changed, so a
difference of two meshes owes nothing to ASM's derivative code. All three are conforming meshes
of straight ``T6`` triangles (``external.anba4.straight_t6``), which ANBA4 solves as they are.

- ``box``: two closed cells, sandwich skins and three webs of another laminate. The skins grow
  inward from a fixed outer surface, the webs about their mid-planes.
- ``shell``: one closed curved wall with an uneven outline, every wall angle different.
- ``strip``: an inclined strip, off the origin, whose plies are also tilted out of its plane.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable, Dict, List, Mapping, Optional, Tuple

import numpy as np

from anisotropic_section_model.external.anba4 import straight_t6
from anisotropic_section_model.solid import SectionMesh, SolidMaterial

Ply = Tuple[int, int]                                   # (laminate, ply), 0-based, bottom first

#: invented values of ordinary size: carbon, glass (E3 != E2, G13 != G12) and core
CARBON = SolidMaterial.transversely_isotropic(E1=131e9, E2=8.7e9, G12=4.6e9, nu12=0.31, G23=3.1e9, rho=1570.0)
GLASS = SolidMaterial(E1=41e9, E2=12.3e9, E3=11.1e9, G12=4.1e9, G13=3.7e9, G23=3.3e9,
                      nu12=0.27, nu13=0.29, nu23=0.38, rho=1930.0)
CORE = SolidMaterial(E1=3.1e9, E2=0.9e9, E3=1.4e9, G12=0.35e9, G13=0.42e9, G23=0.31e9,
                     nu12=0.32, nu13=0.28, nu23=0.25, rho=155.0)
MATERIALS = {1: CARBON, 2: GLASS, 3: CORE}


@dataclass(frozen=True)
class Layer:
    """One ply: material number, thickness [m], angle and tilt [deg]."""

    material: int
    t: float
    angle: float
    tilt: float = 0.0


Layup = Dict[int, Tuple[Layer, ...]]


@dataclass(frozen=True)
class Section:
    description: str
    layup: Layup
    build: Callable[[Layup], SectionMesh]

    def changed(self, ply: Ply, kind: str, step: float) -> Layup:
        name = {"angle": "angle", "tilt": "tilt", "thickness": "t"}[kind]
        lam, k = ply
        layers = list(self.layup[lam])
        layers[k] = replace(layers[k], **{name: getattr(layers[k], name) + step})
        return {**self.layup, lam: tuple(layers)}

    def mesh(self, change: Optional[Tuple[Ply, str, float]] = None) -> SectionMesh:
        """The section, or the section rebuilt with ``change = (ply, kind, step)``."""
        if change is not None:
            return straight_t6(self.build(self.changed(*change)))
        base = self.build(self.layup)
        # every node's place is affine in the thicknesses, so a unit step gives its rate exactly
        base.velocities = {}
        for lam, layers in self.layup.items():
            for k in range(len(layers)):
                h = layers[k].t
                base.velocities[(lam, k)] = (self.build(self.changed((lam, k), "thickness", h)).nodes
                                             - base.nodes) / h
        return straight_t6(base)


def _mesh(nodes, cells) -> SectionMesh:
    """``cells``: ``(nodes, layer, alpha, ply)``, corners counter-clockwise."""
    return SectionMesh(np.array(nodes), [np.array(c[0]) for c in cells], ["Q4"] * len(cells),
                       [c[1].material for c in cells], [c[1].angle for c in cells], [c[2] for c in cells],
                       dict(MATERIALS), plies=[c[3] for c in cells], tilt=[c[1].tilt for c in cells])


def _interfaces(start: float, layers, sense: float = 1.0) -> List[float]:
    return [start + sense * v for v in np.concatenate([[0.0], np.cumsum([p.t for p in layers])])]


def _box(layup: Layup, width=0.40, height=0.16, webs=(0.0, 0.17, 0.40), bays=(4, 5), up=5,
         origin=(0.09, 0.05)) -> SectionMesh:
    """Laminate 1 in both skins (bottom ply outside), laminate 2 in the webs (bottom ply on the left)."""
    skin, web = layup[1], layup[2]
    tw = sum(p.t for p in web)
    middles = (webs[0] + 0.012, webs[1], webs[2] - 0.012)
    ys: List[float] = []
    columns: List[Optional[int]] = []                   # web ply of each column, None between webs
    for i, m in enumerate(middles):
        lines = _interfaces(m - 0.5 * tw, web)
        if i:
            a, b = ys[-1], lines[0]
            ys += [a + (b - a) * j / bays[i - 1] for j in range(1, bays[i - 1])]
            columns += [None] * bays[i - 1]
        ys += lines
        columns += list(range(len(web)))
    low, high = _interfaces(0.0, skin), _interfaces(height, skin, -1.0)[::-1]
    zs = low + [low[-1] + (high[0] - low[-1]) * j / up for j in range(1, up)] + high
    n, ns = len(ys), len(skin)
    nodes = [(y - origin[0], z - origin[1]) for z in zs for y in ys]
    cells = []
    for r in range(len(zs) - 1):
        for c in range(n - 1):
            q = (r * n + c, r * n + c + 1, (r + 1) * n + c + 1, (r + 1) * n + c)
            if r < ns:                                  # bottom skin: normal up, wall direction +y
                cells.append((q, skin[r], 0.0, (1, r)))
            elif r >= ns + up:                          # top skin: normal down, wall direction -y
                k = ns - 1 - (r - ns - up)
                cells.append((q, skin[k], 180.0, (1, k)))
            elif columns[c] is not None:                # web: normal +y, wall direction -z
                cells.append((q, web[columns[c]], -90.0, (2, columns[c])))
    return _drop_unused(nodes, cells)


def _drop_unused(nodes, cells) -> SectionMesh:
    used = sorted({i for c in cells for i in c[0]})
    new = {i: k for k, i in enumerate(used)}
    return _mesh([nodes[i] for i in used], [(tuple(new[i] for i in c[0]),) + c[1:] for c in cells])


def _shell(layup: Layup, a=0.21, b=0.11, around=26) -> SectionMesh:
    """Laminate 1 around an egg-shaped outline that stays put, the bottom ply outside."""
    wall = layup[1]
    phi = 2.0 * np.pi * np.arange(around) / around
    outer = np.column_stack([a * np.cos(phi) + 0.12 * a * np.cos(2.0 * phi) + 0.03,
                             b * np.sin(phi) * (1.0 + 0.25 * np.cos(phi)) - 0.02])
    chord = np.roll(outer, -1, axis=0) - np.roll(outer, 1, axis=0)
    inward = np.column_stack([-chord[:, 1], chord[:, 0]]) / np.linalg.norm(chord, axis=1)[:, None]
    depth = _interfaces(0.0, wall)
    nodes = [tuple(x + d * m) for d in depth for x, m in zip(outer, inward)]
    side = np.roll(outer, -1, axis=0) - outer
    alpha = np.degrees(np.arctan2(side[:, 1], side[:, 0]))
    cells = []
    for k, layer in enumerate(wall):
        for i in range(around):
            j = (i + 1) % around
            cells.append(((k * around + i, k * around + j, (k + 1) * around + j, (k + 1) * around + i),
                          layer, float(alpha[i]), (1, k)))
    return _mesh(nodes, cells)


def _strip(layup: Layup, width=0.07, along=8, alpha=25.0, corner=(0.04, -0.03)) -> SectionMesh:
    """Laminate 1 as an inclined strip whose bottom surface stays put."""
    plies = layup[1]
    al = np.radians(alpha)
    s, n = np.array([np.cos(al), np.sin(al)]), np.array([-np.sin(al), np.cos(al)])
    m = along + 1
    nodes = [tuple(np.array(corner) + width * i / along * s + h * n)
             for h in _interfaces(0.0, plies) for i in range(m)]
    cells = [((k * m + i, k * m + i + 1, (k + 1) * m + i + 1, (k + 1) * m + i), p, alpha, (1, k))
             for k, p in enumerate(plies) for i in range(along)]
    return _mesh(nodes, cells)


SECTIONS: Dict[str, Section] = {
    "box": Section("two-cell box, sandwich skins, three webs",
                   {1: (Layer(2, 0.003, 40.0), Layer(1, 0.005, 12.0), Layer(3, 0.008, 0.0), Layer(2, 0.002, -35.0)),
                    2: (Layer(2, 0.002, 50.0), Layer(3, 0.006, 0.0), Layer(1, 0.002, -30.0))}, _box),
    "shell": Section("closed curved wall, uneven outline",
                     {1: (Layer(2, 0.004, 25.0), Layer(1, 0.006, -20.0), Layer(2, 0.003, 70.0))}, _shell),
    "strip": Section("inclined strip with tilted plies",
                     {1: (Layer(1, 0.004, 30.0, 6.0), Layer(1, 0.005, -45.0, 10.0), Layer(1, 0.003, 0.0, -8.0),
                          Layer(1, 0.004, 80.0, 4.0))}, _strip),
}


def without_tilt(mesh: SectionMesh) -> SectionMesh:
    """The same section with every fibre direction given by two angles, as ANBA4 takes them.

    A material that is isotropic across its fibre is fixed by the fibre's direction alone:
    ``alpha`` then points along the fibre's part in the section plane and ``theta`` is its angle
    from the beam axis. Raises ``ValueError`` for any other material in a tilted element.
    """
    tilt = mesh.tilt or [0.0] * len(mesh.elements)
    theta, alpha = list(mesh.theta), list(mesh.alpha)
    for e, phi in enumerate(tilt):
        if phi == 0.0:
            continue
        p = mesh.materials[mesh.material_ids[e]]
        if not (p.E2 == p.E3 and p.G12 == p.G13 and p.nu12 == p.nu13
                and abs(p.G23 * 2.0 * (1.0 + p.nu23) / p.E2 - 1.0) < 1e-12):
            raise ValueError(f"element {e}: a tilted ply must be isotropic across its fibre")
        t, f, a = np.radians([theta[e], phi, alpha[e]])
        s, n = np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)])
        across = np.cos(t) * np.sin(f) * n + np.sin(t) * s
        theta[e] = float(np.degrees(np.arctan2(np.hypot(*across), np.cos(t) * np.cos(f))))
        alpha[e] = float(np.degrees(np.arctan2(across[1], across[0])))
    return replace(mesh, theta=theta, alpha=alpha, tilt=None)


#: section -> the parameters compared, ``((laminate, ply), kind)``
PARAMETERS: Mapping[str, Tuple[Tuple[Ply, str], ...]] = {
    "box": (((1, 1), "angle"), ((1, 2), "thickness"), ((2, 0), "angle"), ((2, 2), "thickness")),
    "shell": (((1, 0), "angle"), ((1, 1), "angle"), ((1, 1), "thickness")),
    "strip": (((1, 1), "angle"), ((1, 1), "tilt"), ((1, 0), "tilt"), ((1, 3), "thickness")),
}
