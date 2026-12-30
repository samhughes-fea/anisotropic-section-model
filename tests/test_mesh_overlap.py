"""Walls that lie inside each other in ``SectionMesh.from_thin_walled`` (D6 SM-049).

Each wall is meshed on its own, so walls closer together than they are thick hold the same area
twice. The measure of that area is checked against closed forms (numerics), and the mesher
warns or stops where it matters.
"""
import warnings

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh
from anisotropic_section_model.solid.mesh_overlap import strip_overlaps
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate


def _ring(points):
    n = len(points)
    return MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(points)}, [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)])


def _skin(t, offset=0.0):
    return {1: WallLaminate(4 * WallLaminate.isotropic(70e9, 0.3, t / 4).lcm_plies, offset=offset)}


def _curled_edge(n, radius=0.07):
    """Two skins that leave a sharp edge at 35 degrees to the chord, curl to 5 degrees over ``n`` walls and run on straight."""
    a = np.radians(np.linspace(35.0, 5.0, n + 1))
    upper = [radius * np.array([np.sin(a[0]) - np.sin(x), np.cos(x) - np.cos(a[0])]) for x in a]
    for length in (0.15, 0.30):
        upper.append(upper[-1] + length * np.array([np.cos(a[-1]), np.sin(a[-1])]))
    return _ring([*upper, *(p * [1, -1] for p in upper[:0:-1])])


def _waist(gap):
    """A box whose two skins come within ``gap`` of each other half-way, where no wall joins them."""
    return _ring([(0.0, -0.05), (0.2, -gap / 2), (0.4, -0.05), (0.4, 0.05), (0.2, gap / 2), (0.0, 0.05)])


def _quad(y0, z0, y1, z1, turn=0.0):
    c, s = np.cos(turn), np.sin(turn)
    return np.array([(y0, z0), (y1, z0), (y1, z1), (y0, z1)]) @ np.array([[c, s], [-s, c]])


@pytest.mark.parametrize("turn", [0.0, 0.3, 2.0])
@pytest.mark.parametrize("a, b, area", [
    ((0, 0, 1, 1), (0.5, 0.25, 2, 2), 0.375),            # corner in corner
    ((0, 0, 1, 1), (0.25, 0.25, 0.5, 0.75), 0.125),      # one inside the other
    ((0, 0, 1, 1), (-1, 0.4, 2, 0.5), 0.1),              # a cross: no corner of either is in the other
    ((0, 0, 1, 1), (1, 0, 2, 1), 0.0),                   # a shared face
    ((0, 0, 1, 1), (0, 0, 1, 1), 1.0),
])
def test_the_common_area_of_two_rectangles(a, b, area, turn):
    nodes = np.vstack([_quad(*a, turn), _quad(*b, turn)])
    common, total = strip_overlaps(nodes, [np.arange(4), np.arange(4, 8)], {1: [0], 2: [1]}, {1: 1, 2: 1})
    assert sum(common.values()) == pytest.approx(area, abs=1e-12)
    assert total == pytest.approx((a[2] - a[0]) * (a[3] - a[1]) + (b[2] - b[0]) * (b[3] - b[1]))


@pytest.mark.parametrize("gap", [0.012, 0.006])
def test_skins_that_nearly_touch_between_joints_warn_with_the_share(gap):
    """The two skins of 20 mm overlap in two triangles beside the waist. Their faces cross where the gap between the lines is a wall's
    thickness across the slope: the closed form of a triangle's area, twice."""
    t, slope = 0.02, (0.05 - gap / 2) / 0.2
    height = t * np.sqrt(1.0 + slope**2) - gap                # of the overlap at the waist
    twice = 2 * 0.5 * height * height / (2 * slope)
    with pytest.warns(UserWarning, match="walls lie inside each other away from their joints") as caught:
        mesh = SectionMesh.from_thin_walled(_waist(gap), _skin(t))
    said = next(str(w.message) for w in caught if "lie inside" in str(w.message))
    assert float(said.split(": ")[1].split(" %")[0]) == pytest.approx(100 * twice / mesh.properties()["A"], rel=0.05)
    assert "2 and 4" in said and "1 and 5" in said


def test_walls_that_only_touch_do_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        SectionMesh.from_thin_walled(_waist(0.021), _skin(0.02))
        SectionMesh.from_thin_walled(_curled_edge(30), _skin(0.036, offset=-0.018))


def test_butted_skins_of_a_sharp_edge_are_refused():
    """They ran 0.3 m along inside each other: 31 % more area than with a mitred edge, and EA 30 % too high."""
    section, skin = _curled_edge(30), _skin(0.036, offset=-0.018)
    with pytest.warns(UserWarning, match="counted twice"), pytest.raises(ValueError, match="17 % of the section's area is there twice"):
        SectionMesh.from_thin_walled(section, skin, junctions="butt")


def test_a_wall_cut_back_past_its_end_is_named():
    """A wall 26 mm high between two curved skins 30 mm thick, which stop at its faces, has no length left."""
    a = np.radians(np.linspace(10.0, 0.0, 13))
    upper = [0.15 / np.sin(a[0]) * np.array([np.sin(a[0]) - np.sin(x), np.cos(x) - np.cos(a[0])]) for x in a]
    with pytest.raises(ValueError, match="the walls 13 are cut back past their own other end"):
        SectionMesh.from_thin_walled(_ring([*upper, *(p * [1, -1] for p in upper[:0:-1])]), _skin(0.03))


def test_a_butted_edge_of_curved_skins_in_short_pieces_is_meshed():
    """It was refused with the walls 1 and 29 cut back past their end (D6 SM-053). 12 pieces and 30 have the same arc to 0.3 %."""
    areas = []
    for n in (12, 30):
        mesh = SectionMesh.from_thin_walled(_curled_edge(n), _skin(0.02, offset=-0.01), junctions="butt")
        assert not mesh.ties
        areas.append(mesh.properties()["A"])
    assert areas[0] == pytest.approx(areas[1], rel=5e-3)

