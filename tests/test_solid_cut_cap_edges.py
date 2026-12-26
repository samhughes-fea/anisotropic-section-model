"""Cap edges beside a web in ``section_mesh_from_cut`` (D6 SM-020, #348).

A cap that reaches under a web ends beyond the web's foot. Along a tapered blade its edge
could land a micrometre past the foot, and the column of elements between the two drowned the
6 x 6 of a tapered, prebent and pretwisted cut in round-off.
"""

import dataclasses

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from laminate_constitutive_model.laminate_mechanics import Ply  # noqa: E402

from anisotropic_section_model.solid.from_geometry import section_mesh_from_cut  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from laminate_binding import by_kind  # noqa: E402

GLASS = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = card_from_constants(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)
CAP = 8e-3


@pytest.fixture(scope="module")
def cut():
    """``cut(z)``: worked example 59's 2 m tapered and twisted segment, meshed at ``z``."""
    af = Airfoil.naca4("0024")
    blade = BladeGeometry([Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3),
                           Station(2.0, 0.8, af, twist=2.0, pitch_axis=0.3)],
                          "2D-F-LC-0R", 0.003, CAP, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3,
                          trailing_edge="pinch")
    laminates = by_kind({"skin": WallLaminate([Ply(GLASS, 1e-3, a) for a in (45.0, 0.0, -45.0)]),
                         "web": WallLaminate([Ply(GLASS, 1e-3, a) for a in (45.0, -45.0)]),
                         "cap": WallLaminate([Ply(CARBON, CAP / 4, a) for a in (0.0, 30.0, 0.0, 0.0)])})
    return lambda z: section_mesh_from_cut(blade.section_at(z), laminates, element_size=0.08, velocities=False)


def _shortest_edge(mesh):
    corners = np.array([mesh.nodes[conn[:4]] for conn in mesh.elements])
    return np.linalg.norm(corners - np.roll(corners, 1, axis=1), axis=2).min()


@pytest.mark.parametrize("z", [0.7, 0.99, 1.0, 1.3])
def test_no_column_is_thinner_than_the_caps_margin(cut, z):
    """The columns narrow a little inwards, round the section; before, 107, 6.6, 3.1 and 42 um."""
    assert _shortest_edge(cut(z)) > 0.9 * 0.02 * CAP


def test_a_tapered_prebent_and_pretwisted_cut_is_quiet(cut):
    """Moving every node by 1e-13 m changes the 6 x 6 by round-off only (2e-5 before)."""
    mesh, dz = cut(1.0), 1e-3
    rates = (cut(1.0 + dz).nodes - cut(1.0 - dz).nodes) / (2.0 * dz)

    def stiffness(step):
        return SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + step), taper_rates=rates,
                                    initial_curvature=(0.0, -0.05, np.radians(-3.0))).stiffness

    K = stiffness(0.0)
    assert np.abs(stiffness(1e-13) - K).max() < 1e-6 * np.abs(K).max()
