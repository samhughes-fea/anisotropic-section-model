"""The curvature that straight walls take from the curve they are drawn on (R4 section 3.1)."""
import numpy as np
import pytest

from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall
from anisotropic_section_model.thin_walled.line_curvature import line_curvature

R = 0.7


def _arc(angles, back=()):
    """Walls between points of an arc of radius ``R``, drawn to the left; those of ``back`` run the other way."""
    points = {i: (R * np.cos(a), R * np.sin(a)) for i, a in enumerate(angles, 1)}
    walls = [MidlineWall(i, *((i + 1, i) if i in back else (i, i + 1)), 1) for i in range(1, len(angles))]
    return points, walls


def test_uneven_chords_of_an_arc_have_its_curvature():
    got = line_curvature(MidlineGeometry(*_arc([0.0, 0.1, 0.4, 0.45, 0.8, 1.0], back=(3,))))
    assert [got[i] for i in (2, 3, 4)] == pytest.approx([1 / R, -1 / R, 1 / R], rel=5e-3)      # chords for arcs


def test_the_pieces_of_a_straight_wall_are_one():
    points, walls = _arc([0.0, 0.2, 0.4, 0.6])
    whole = line_curvature(MidlineGeometry(points, walls))
    a, b = np.array(points[2]), np.array(points[3])
    points.update({5: tuple(a + 0.1 * (b - a)), 6: tuple(a + 0.7 * (b - a))})
    pieces = [MidlineWall(2, 2, 5, 1), MidlineWall(4, 6, 5, 1), MidlineWall(5, 6, 3, 1)]
    got = line_curvature(MidlineGeometry(points, [walls[0], *pieces, walls[2]]))
    assert [got[i] for i in (1, 2, 4, 5, 3)] == pytest.approx([whole[i] * s for i, s in ((1, 1), (2, 1), (2, -1), (2, 1), (3, 1))])


@pytest.mark.parametrize("sizes", [[1e-5], [1e-6], [5e-9], [6e-9, 5e-9, 7e-9], [1e-6, 1e-9]])
@pytest.mark.parametrize("lean", [0.0, 0.1, 2.0])
def test_slivers_between_two_walls_change_nothing(sizes, lean):
    """Whatever way they point, up to a turn that is not taken for a corner."""
    points, walls = _arc([0.0, 0.2, 0.4, 0.6])
    whole = line_curvature(MidlineGeometry(points, walls))
    at, last = np.array(points[2]), 2
    for k, size in enumerate(sizes):
        at = at + size * np.array([-np.sin(0.2 + lean / 5), np.cos(0.2 + lean / 5)])
        points[10 + k] = tuple(at)
        walls.append(MidlineWall(10 + k, last, 10 + k, 1))
        last = 10 + k
    walls[1] = MidlineWall(2, last, 3, 1)
    got = line_curvature(MidlineGeometry(points, walls))
    # moved by the slivers' length, the points change the chords (0.14 m) and the turns between them by as much
    assert [got[i] for i in (1, 2, 3)] == pytest.approx([whole[i] for i in (1, 2, 3)], rel=2 * sum(sizes) / 0.14)
    assert max(abs(v) for v in got.values()) < 2 / R


def test_corners_and_single_walls_are_straight():
    points = {1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 0.5), 4: (0.0, 0.5)}
    box = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    assert set(line_curvature(box).values()) == {0.0}


def test_a_curve_becomes_a_corner_without_a_jump():
    """A turn counts in full up to 30 degrees and not at all from 45, with nothing sudden on the way."""
    def middle(degrees):
        a, r = np.radians(degrees), 0.3
        points = {1: (-r, 0.0), 2: (0.0, 0.0), 3: (r * np.cos(a), r * np.sin(a))}
        return line_curvature(MidlineGeometry(points, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)]))[1]

    assert middle(29.0) == pytest.approx(np.radians(29.0) / 0.6)
    assert middle(37.5) == pytest.approx(0.5 * np.radians(37.5) / 0.6)
    assert middle(46.0) == 0.0
    for at in (30.0, 45.0):
        assert abs(middle(at + 1e-6) - middle(at - 1e-6)) < 1e-6
