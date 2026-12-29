"""ASM's own section mesher warns where the skins touch ahead of the trailing edge (D6 SM-038, #565).

It joins the two skins at the tip only. Where they touch ahead of it no shear flow crosses
between them, so the section is too soft in torsion and flapwise shear.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402
from laminate_constitutive_model import Ply  # noqa: E402

from anisotropic_section_model import SolidSection  # noqa: E402
from anisotropic_section_model.solid import compare_cut  # noqa: E402
from anisotropic_section_model.solid.from_geometry import section_mesh_from_cut  # noqa: E402
from anisotropic_section_model.solid.from_kernel import kernel_layer_split  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402

GLASS = card_from_constants(38.6e9, 8.27e9, 4.14e9, 0.26, 4.14e9, 3.063e9, 1800.0)
SKIN = 0.003
WALL = WallLaminate([Ply(GLASS, SKIN / 2, a) for a in (45.0, -45.0)])
APART = "leaves the two skins apart.*issue 565.*SectionMesh.from_kernel"


def laminates(wall):
    return WALL


def cut_of(trailing_edge="pinch", base=0.0):
    """A 12 % thick aerofoil of 1 m chord with 3 mm skins, whose end is ``base`` high."""
    x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 121)))
    y = 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4) + 0.5 * base * x
    if base:
        af = Airfoil(np.r_[np.c_[x[::-1], y[::-1]], np.c_[x[1:], -y[1:]]])
    else:
        af = Airfoil.naca4("0012")
    stations = [Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)]
    return BladeGeometry(stations, "0A-LC-0R", SKIN, pitch_axis=0.3, trailing_edge=trailing_edge).section_at(3.0)


def said(build):
    """Whether ``build()`` warns that the skins are left apart, and where from."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        build()
    return [w.filename for w in caught if "leaves the two skins apart" in str(w.message)]


@pytest.mark.parametrize("trailing_edge", ["pinch", "medial"])
@pytest.mark.parametrize("element_size", [0.01, 0.06])
def test_it_warns_at_a_sharp_edge_whatever_the_mesh(trailing_edge, element_size):
    cut = cut_of(trailing_edge)
    with pytest.warns(UserWarning, match=APART):
        section_mesh_from_cut(cut, laminates, element_size=element_size, velocities=False)


@pytest.mark.parametrize("base, touch", [(0.002, True), (0.005, True), (0.012, False)])
def test_a_blunt_edge_warns_only_if_its_skins_touch(base, touch):
    """Two 3 mm skins touch behind a base lower than 6 mm. At 12 mm they stay apart, and nothing is said."""
    cut = cut_of("medial", base)
    assert bool(said(lambda: section_mesh_from_cut(cut, laminates, element_size=0.03, velocities=False))) is touch


def test_every_way_into_the_mesher_warns_at_the_callers_line():
    cut = cut_of()
    for build in (lambda: section_mesh_from_cut(cut, laminates, element_size=0.06, velocities=False),
                  lambda: SolidSection.from_cut(cut, laminates, element_size=0.06, velocities=False),
                  lambda: compare_cut(cut, laminates, element_size=0.06)):
        assert said(build) == [__file__]


def test_the_kernels_mesh_does_not_warn():
    cut = cut_of()

    def build():
        mesh = section_solid_mesh(cut, element_size=0.06, order=2, regions="walls", split=kernel_layer_split(cut, laminates))
        compare_cut(cut, laminates, mesh=mesh)

    assert said(build) == []
