"""The sections and segments of the OpenSG benchmark, all built here and synthetic.

Sections (``SECTIONS``) are solved by both codes on the same ``Q4`` mesh. Segments
(``SEGMENTS``) are 3D extrusions of a ``Q4`` section that tapers or twists along the beam;
OpenSG solves the 3D segment and ASM its stations (``Segment.station``), whose laws ``run.py``
folds into the law of the whole segment.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, Optional, Tuple

import numpy as np

from anisotropic_section_model.solid import SectionMesh, SolidMaterial
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh

ALUMINIUM = SolidMaterial.isotropic(70e9, 0.33, 2700.0)
CARBON = SolidMaterial(140e9, 10e9, 10e9, 5e9, 5e9, 3.5e9, 0.3, 0.3, 0.45, 1600.0)
GLASS = SolidMaterial(45e9, 12e9, 12e9, 5e9, 5e9, 4e9, 0.28, 0.28, 0.4, 1950.0)
UNIT = SolidMaterial.isotropic(1.0, 0.3, 1.0)
CORE = SolidMaterial.isotropic(0.01, 0.3, 0.1)         # a hundredth of UNIT's stiffness


def q4_rectangle(b: float, h: float, n_y: int, n_z: int, materials: Dict[int, SolidMaterial],
                 data: Callable[[float, float], Tuple[int, float, float]] = lambda y, z: (1, 0.0, 0.0),
                 centre: Tuple[float, float] = (0.0, 0.0)) -> SectionMesh:
    """A ``b x h`` rectangle of ``n_y x n_z`` ``Q4`` elements; ``data(y, z)`` gives each
    element's ``(material, theta, alpha)`` from its centre, ``z`` scaled to ``[-1/2, 1/2]``."""
    y0, z0 = centre[0] - b / 2, centre[1] - h / 2
    ys, zs = np.linspace(y0, y0 + b, n_y + 1), np.linspace(z0, z0 + h, n_z + 1)
    nodes = np.array([[y, z] for z in zs for y in ys])
    elements, mids, theta, alpha = [], [], [], []
    for j in range(n_z):
        for i in range(n_y):
            a = j * (n_y + 1) + i
            elements.append([a, a + 1, a + n_y + 2, a + n_y + 1])
            m, t, al = data(0.5 * (ys[i] + ys[i + 1]) - centre[0], (0.5 * (zs[j] + zs[j + 1]) - centre[1]) / h)
            mids.append(m)
            theta.append(t)
            alpha.append(al)
    return SectionMesh(nodes, elements, ["Q4"] * len(elements), mids, theta, alpha, materials)


def composite_box(depth: float = 0.1, width: float = 0.3, t: float = 0.01, n: int = 2,
            materials: Optional[Dict[int, SolidMaterial]] = None) -> SectionMesh:
    """A closed carbon box, every wall at +30 degrees to its own wall direction ``alpha``
    going round the box, which gives extension-twist and bending-shear couplings (0.52 and
    0.69 of the diagonals), with glass at 0 degrees in the left web's outer half for a mass
    centre off the origin. ``n`` elements through each wall."""
    e = t / n
    nw = int(round((width - 2 * t) / e))
    nd = int(round((depth - 2 * t) / e))
    y0, z0 = -width / 2, -depth / 2
    patches = [
        rectangle_patch(y0, depth / 2 - t, width, t, nw + 2 * n, n, lambda u, v: (1, 30.0, 0.0)),
        rectangle_patch(y0, z0, width, t, nw + 2 * n, n, lambda u, v: (1, 30.0, 180.0)),
        rectangle_patch(y0, z0 + t, t, depth - 2 * t, n, nd,
                        lambda u, v: (2, 0.0, 270.0) if u < 0.5 else (1, 30.0, 270.0)),
        rectangle_patch(width / 2 - t, z0 + t, t, depth - 2 * t, n, nd, lambda u, v: (1, 30.0, 90.0)),
    ]
    return structured_mesh(patches, materials or {1: CARBON, 2: GLASS}, "Q4")


def layered_rectangle() -> SectionMesh:
    """Carbon, unsymmetric: +45 above the mid-plane, -20 below, the right half's wall turned
    by 90 degrees, so every coupling of the 6 x 6 is present."""
    return q4_rectangle(0.1, 0.05, 12, 8, {1: CARBON},
                        lambda y, z: (1, 45.0 if z > 0 else -20.0, 0.0 if y < 0 else 90.0))


SECTIONS: Dict[str, Callable[[], SectionMesh]] = {
    "iso_rectangle": lambda: q4_rectangle(0.1, 0.05, 12, 6, {1: ALUMINIUM}),
    "carbon_rectangle_30": lambda: q4_rectangle(0.1, 0.05, 12, 6, {1: CARBON}, lambda y, z: (1, 30.0, 0.0)),
    "layered_rectangle": layered_rectangle,
    "composite_box": composite_box,
}


@dataclass
class Segment:
    """A segment ``x`` in ``[-L/2, L/2]``: ``section(x)`` is the mesh at ``x`` (same topology
    everywhere), ``taper_rates(x)`` its nodes' ``dr/dx`` (or ``None``), ``twist`` the rate at
    which the section turns about ``+x``. ``n_x`` hexahedra along the segment."""

    length: float
    n_x: int
    section: Callable[[float], SectionMesh]
    taper_rates: Optional[Callable[[float], np.ndarray]] = None
    twist: float = 0.0
    note: str = ""
    refined: int = 0
    aperiodic: bool = False
    gates: Dict[str, float] = field(default_factory=dict)

    def positions(self) -> np.ndarray:
        return np.linspace(-self.length / 2, self.length / 2, self.n_x + 1)


def _scaled_depth(build: Callable[[float], SectionMesh], rate: float):
    """A section whose depth (``z``) grows as ``1 + rate x`` about ``z = 0``, and its rates."""
    def section(x: float) -> SectionMesh:
        m = build(1.0)
        nodes = m.nodes.copy()
        nodes[:, 1] *= 1.0 + rate * x
        return SectionMesh(nodes, m.elements, m.kinds, m.material_ids, m.theta, m.alpha, m.materials)

    def rates(x: float) -> np.ndarray:
        m = section(x)
        V = np.zeros_like(m.nodes)
        V[:, 1] = m.nodes[:, 1] * rate / (1.0 + rate * x)
        return V
    return section, rates


def _twisted(build: Callable[[], SectionMesh], k: float):
    base = build()

    def section(x: float) -> SectionMesh:
        c, s = np.cos(k * x), np.sin(k * x)
        nodes = base.nodes @ np.array([[c, s], [-s, c]])
        return SectionMesh(nodes, base.elements, base.kinds, base.material_ids, base.theta, base.alpha,
                           base.materials)
    return section


def _strip(scale: float) -> SectionMesh:
    return q4_rectangle(1.0, scale, 4, 12, {1: UNIT})


def _sandwich(scale: float) -> SectionMesh:
    """Faces a tenth of the depth each on a core a hundredth as stiff."""
    return q4_rectangle(1.0, scale, 4, 20, {1: UNIT, 2: CORE},
                        lambda y, z: (1 if abs(z) > 0.4 else 2, 0.0, 0.0))


def _box(scale: float) -> SectionMesh:
    return composite_box()


def _alu_box(scale: float) -> SectionMesh:
    return composite_box(materials={1: ALUMINIUM, 2: ALUMINIUM})


def _thin_strip() -> SectionMesh:
    return q4_rectangle(1.0, 0.1, 16, 2, {1: UNIT})


def _segment_taper(build, rate, length, n_x, note):
    section, rates = _scaled_depth(build, rate)
    return Segment(length, n_x, section, rates, note=note)


SEGMENTS: Dict[str, Callable[[], Segment]] = {
    "prismatic_layered": lambda: Segment(0.2, 8, lambda x: layered_rectangle(), refined=1, aperiodic=True,
                                         note="prismatic, OpenSG's aperiodic route: the 2D law"),
    "strip_taper_05": lambda: _segment_taper(_strip, 0.05, 4.0, 32, "unit strip, h'/h = 0.05 per depth, L = 4 h"),
    "strip_taper_10": lambda: _segment_taper(_strip, 0.10, 4.0, 32, "unit strip, h'/h = 0.10 per depth, L = 4 h"),
    "sandwich_taper_10": lambda: _segment_taper(_sandwich, 0.10, 4.0, 32,
                                                "faces on a core 1/100 as stiff, h'/h = 0.10 per depth, L = 4 h"),
    "composite_box_taper": lambda: _segment_taper(_box, 0.5, 0.4, 32, "carbon box 0.3 x 0.1, depth slope 0.05, L = 4 depths"),
    "alu_box_taper": lambda: _segment_taper(_alu_box, 0.5, 0.4, 32,
                                            "aluminium box 0.3 x 0.1, depth slope 0.05, L = 4 depths"),
    "strip_twist_02": lambda: Segment(2.0, 64, _twisted(_thin_strip, 0.2), twist=0.2,
                                      note="strip 1 x 0.1 pretwisted 0.2 rad per width, L = 2 widths"),
    "strip_twist_04": lambda: Segment(2.0, 64, _twisted(_thin_strip, 0.4), twist=0.4,
                                      note="strip 1 x 0.1 pretwisted 0.4 rad per width, L = 2 widths"),
}
