"""Layup derivatives of a blade cut's thin-walled taper in a 2D mesh's ply numbering
(``section_taper_from_geometry(ply_laminates=)``, section contract 3.2).

A blade cut's taper is split by wall stack (a cap on a skin is one stack), while its 2D
mesh tags plies by layer (skin, web, cap). ``ply_rates`` maps each layer ply to the stacks
holding it; checked against central differences of the taper re-computed with the ply
changed in every stack that holds it.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402

from laminate_constitutive_model import Ply

from anisotropic_section_model.solid import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.from_kernel import kernel_layer_split  # noqa: E402
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter  # noqa: E402
from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut  # noqa: E402
from anisotropic_section_model.thin_walled.taper import section_taper, section_taper_from_geometry  # noqa: E402
from laminate_binding import by_kind  # noqa: E402

GLASS = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = card_from_constants(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)
Z, STEP = 1.0, 1e-3


def lam(mat, angles, t=0.5e-3):
    return WallLaminate([Ply(mat, t, a) for a in angles])


def _laminates():
    angles = {"skin": (GLASS, [0, 45, -45, -45, 45, 0]), "web": (GLASS, [45, -45, -45, 45]),
              "cap": (CARBON, [0, 30, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0])}
    out = {}
    for name, (mat, a) in angles.items():
        plies = [Ply(mat, 0.5e-3, ang) for ang in a]
        out[name] = WallLaminate(plies)
    return by_kind(out)


def _geometry():
    af = Airfoil.naca4("0024")
    # chord and thickness both change along the span: every wall is inclined
    return BladeGeometry([Station(0.0, 1.2, af, pitch_axis=0.3), Station(2.0, 0.8, af, pitch_axis=0.3)],
                         "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch")


@pytest.fixture(scope="module")
def cut():
    geo = _geometry()
    lams = _laminates()
    at = geo.section_at(Z)
    mesh = SectionMesh.from_kernel(section_solid_mesh(at, element_size=0.04, order=2, regions="walls",
                                                      split=kernel_layer_split(at, lams)), lams, origin=at.offset)
    taper = section_taper_from_geometry(geo, Z, lams, STEP, ply_laminates=mesh.laminates)
    return geo, lams, mesh, taper


@pytest.mark.parametrize("layer, ply, kind", [("skin", 1, "angle"), ("skin", 0, "thickness"),
                                              ("cap", 1, "angle"), ("cap", 3, "thickness"),
                                              ("web", 0, "thickness")])
def test_ply_rates_match_central_differences(cut, layer, ply, kind):
    geo, lams, mesh, taper = cut
    lid = {id(v): k for k, v in mesh.laminates.items()}[id(lams[layer])]
    rate = taper.ply_rates[(lid, ply, kind)]
    h = 0.5 if kind == "angle" else 6e-5
    # the cuts' lines stay, and a wall keeps the face that its cut keeps (LayupParameter.fixed_surface)
    ends = [thin_walled_from_cut(geo.section_at(Z + s), lams) for s in (-STEP, STEP)]
    layers = {w.laminate_id: ends[0].wall_layers[w.wall_id] for w in ends[0].section.walls}

    def row(change):
        stacks = dict(ends[0].laminates)
        for stack, labels in layers.items():
            first = 0
            for label in labels:
                own = lams[next(name for name in ("web", "cap", "skin") if name in label)]
                if own is lams[layer]:
                    stacks[stack] = stacks[stack].with_ply_change(first + ply, kind, change, ends[0].fixed_surfaces.get(stack, "mid-plane"))
                first += len(own.plies)
        return section_taper(ends[0].section, ends[1].section, stacks, 2 * STEP).as_row()[:21]

    np.testing.assert_allclose(row(0.0), taper.as_row()[:21], rtol=1e-12)
    # of eighth order, for a step long enough to drown the solves' rounding, which the cut's shortest walls magnify
    fd = sum(c * (row(k * h) - row(-k * h)) for k, c in ((1, 672.0), (2, -168.0), (3, 32.0), (4, -3.0))) / (840.0 * h)
    assert np.abs(fd).max() > 0.0
    assert rate[21] == 0.0                                      # a ply does not change the pretwist that the row names
    np.testing.assert_allclose(rate[:21], fd, rtol=0, atol=3e-5 * np.abs(fd).max())


def test_ply_rates_feed_the_2d_section_derivative(cut):
    """``solid_section_derivative(taper=)`` takes the rate of its parameter as ``d.taper``."""
    geo, lams, mesh, taper = cut
    lid = {id(v): k for k, v in mesh.laminates.items()}[id(lams["cap"])]
    p = LayupParameter(lid, 1, "angle")
    d = solid_section_derivative(SolidSectionAnalysis(mesh), p, taper=taper)
    np.testing.assert_allclose(d.taper.as_row(), taper.ply_rates[(lid, 1, "angle")], rtol=0, atol=0)


def test_ply_rates_need_the_meshs_laminates(cut):
    geo, lams, mesh, taper = cut
    with pytest.raises(ValueError, match="does not name"):
        section_taper_from_geometry(geo, Z, lams, STEP, ply_laminates={1: lams["web"]})
