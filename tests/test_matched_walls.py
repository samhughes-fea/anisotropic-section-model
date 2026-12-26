"""The same walls on neighbouring cuts (``thin_walled.matched_walls``)."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.from_geometry import GeometrySection
from anisotropic_section_model.thin_walled.matched_walls import matched_sections

SKIN, CAP, WEB = (WallLaminate.isotropic(E, 0.3, t) for E, t in ((20e9, 0.02), (40e9, 0.05), (10e9, 0.03)))


def cut(z=0.0, a=1.0, b=0.6, n=40, web=0.25, cap=0.12, start=0, clockwise=False, corner=False):
    """An elliptic tube (or, with ``corner``, one pointed at +y) of ``n`` walls that starts at wall
    ``start``, with caps within ``cap`` of the quarter points and a web between two points at the
    fraction ``web`` of a turn (``None``: none)."""
    t = np.linspace(0.0, 2.0 * np.pi, n, endpoint=False)
    if web is not None:                                  # the feet are points of the outline
        feet = 2.0 * np.pi * np.array([web, 1.0 - web])
        for f in feet:
            t[np.argmin(np.abs(t - f))] = f
    y, x = a * np.cos(t), b * np.sin(t) * (np.sin(0.5 * t) if corner else 1.0)
    order = np.roll(np.arange(n), -start)
    order = order[::-1] if clockwise else order
    points = {k + 1: (y[i], x[i]) for k, i in enumerate(order)}
    walls, names = [], {}
    for k in range(n):
        i, j = order[k], order[(k + 1) % n]
        mid = 0.5 * (y[i] + y[j])
        capped = abs(mid) < cap
        walls.append(MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 2 if capped else 1))
        names[k + 1] = ("cap_upper" if x[i] + x[j] > 0 else "cap_lower") if capped else ("skin_front" if mid > 0 else "skin_rear")
    if web is not None:
        p, q = (int(np.flatnonzero(order == np.argmin(np.abs(t - f)))[0]) + 1 for f in feet)
        points[n + 1] = tuple(0.5 * (np.array(points[p]) + np.array(points[q])))
        walls += [MidlineWall(n + 1, p, n + 1, 3), MidlineWall(n + 2, n + 1, q, 3)]
        names.update({n + 1: "web_1", n + 2: "web_1"})
    laminates = {1: SKIN, 2: CAP, 3: WEB}
    section = MidlineGeometry(points, walls, laminates)
    return GeometrySection(section, laminates, names, {k: (v,) for k, v in names.items()},
                           {1: "skin", 2: "cap", 3: "web"}, (0.0, 0.0), z)


def stiffness(g):
    return g.analysis("restrained").stiffness


def topology(g):
    return sorted(g.section.points), [(w.wall_id, w.start, w.end) for w in g.section.walls]


def agree(a, b, rel):
    d = np.sqrt(np.outer(np.diag(a), np.diag(a)))
    return np.abs((a - b) / d).max() < rel


@pytest.mark.parametrize("clockwise", [False, True])
def test_the_middle_cut_is_kept_and_the_others_take_its_walls(clockwise):
    """Cuts with other wall counts, first walls and sizes: one topology, and each cut's own section."""
    cuts = [cut(0.0, 1.0, 0.60, n=90, start=7, clockwise=clockwise), cut(1.0, 1.05, 0.58, n=48, clockwise=clockwise),
            cut(2.0, 1.1, 0.55, n=110, start=30, clockwise=clockwise)]
    out = matched_sections(cuts)
    assert topology(out[0]) == topology(out[1]) == topology(out[2])
    assert [g.z for g in out] == [0.0, 1.0, 2.0]
    np.testing.assert_allclose(stiffness(out[1]), stiffness(cuts[1]), atol=1e-6 * stiffness(cuts[1]).max())
    for new, old in zip(out[::2], cuts[::2]):
        assert agree(stiffness(old), stiffness(new), 0.01)       # the cap edges are paired


def test_points_follow_the_shape_smoothly():
    """On evenly spaced cuts of a smoothly changing tube the points move evenly: no pairing jumps."""
    cuts = [cut(z, 1.0 + 0.1 * z, 0.6 - 0.05 * z, n=n, start=s, cap=0.0) for z, n, s in ((0, 200, 0), (1, 48, 5), (2, 260, 90))]
    p = [np.array([g.section.points[k] for k in sorted(g.section.points)]) for g in matched_sections(cuts)]
    move = np.linalg.norm(p[2] - p[0], axis=1).max()
    assert np.linalg.norm(p[0] - 2 * p[1] + p[2], axis=1).max() < 0.05 * move


def test_fewer_walls_keep_feet_and_laminates():
    fine = cut(n=400)
    [coarse] = matched_sections([fine], n_around=50)
    assert 50 <= len(coarse.section.walls) <= 70
    assert agree(stiffness(fine), stiffness(coarse), 0.01)

    def lengths(g):
        return [sum(g.section.length(w) for w in g.section.walls if g.wall_names[w.wall_id] == name)
                for name in ("cap_upper", "cap_lower", "web_1")]

    assert lengths(coarse) == pytest.approx(lengths(fine), rel=1e-3)


def test_a_web_that_starts_between_two_cuts():
    """The middle decides: its web is drawn on a cut that lacks it, and a cut's extra web is left out."""
    bare, webbed = cut(0.0, web=None), cut(1.0)
    first, second = matched_sections([bare, webbed, webbed])[:2]
    assert topology(first) == topology(second)
    assert agree(stiffness(second), stiffness(first), 0.05)       # the same tube, so the same web
    out = matched_sections([bare, bare, webbed])
    assert not any("web" in name for g in out for name in g.wall_names.values())


@pytest.mark.parametrize("rate", [0.1, 0.35])
def test_a_corner_stays_a_corner(rate):
    """A pointed outline: the point is paired with the next cut's, wherever the walls start, also
    where it moves by 8 % of the outline."""
    cuts = [cut(z, 1.0 + rate * z, 0.5, n=n, start=s, web=None, corner=True) for z, n, s in ((0, 90, 11), (1, 60, 3), (2, 74, 40))]
    for g in matched_sections(cuts):
        ends = np.array(list(g.section.points.values()))
        assert np.linalg.norm(ends - [1.0 + rate * g.z, 0.0], axis=1).min() < 1e-9


@pytest.mark.parametrize("hook", [0.001, -0.001])
def test_two_close_corners_beside_a_round_cut(hook):
    """A hooked tip: its two corners fall on nearly one point of a round neighbour, in the order of
    the walls or against it, and the neighbour still keeps its whole outline."""
    t = 2.0 * np.pi * (np.arange(60) + 0.5) / 60
    ring = np.c_[np.cos(t), 0.6 * np.sin(t)]
    hooked = np.r_[[[1.13, -hook]], ring[4:56], [[1.1, hook]]]

    def tube(z, p):
        n = len(p)
        walls = [MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 1) for k in range(n)]
        section = MidlineGeometry({k + 1: tuple(q) for k, q in enumerate(p)}, walls, {1: SKIN})
        every = range(1, n + 1)
        return GeometrySection(section, {1: SKIN}, {k: "skin" for k in every}, {k: ("skin",) for k in every},
                               {1: "skin"}, (0.0, 0.0), z)

    def around(g):
        return sum(g.section.length(w) for w in g.section.walls)

    cuts = [tube(0.0, ring), tube(1.0, hooked), tube(2.0, ring)]
    for g, was in zip(matched_sections(cuts, n_around=30), cuts):
        assert around(g) == pytest.approx(around(was), rel=0.02)


def test_matched_cuts_make_a_section_that_changes_shape():
    cuts = [cut(z, 1.0 + 0.1 * z, 0.6 - 0.05 * z, n=n) for z, n in ((0, 90), (1, 64), (2, 120), (3, 70), (4, 80))]
    a = [g.analysis("restrained") for g in matched_sections(cuts, n_around=30)]
    s = SectionAnalysis.from_thin_walled(a[2], gbt=True, gbt_modes=4, gbt_neighbours=[*a[:2], *a[3:]], gbt_step=1.0)
    assert s.tapered and np.linalg.eigvalsh(s.gbt_stiffness).min() > 0.0


def test_refusals():
    good = cut()
    with pytest.raises(ValueError, match="odd number"):
        matched_sections([good, good])
    with pytest.raises(ValueError, match="at least 3"):
        matched_sections([good], n_around=2)
    pts, walls = dict(good.section.points), list(good.section.walls)

    def changed(points, walls):
        return GeometrySection(MidlineGeometry(points, walls), good.laminates, {w.wall_id: "x" for w in walls},
                               good.wall_layers, good.stack_names, good.origin, good.z)

    with pytest.raises(ValueError, match="joins no other"):
        matched_sections([changed({k: v for k, v in pts.items() if k <= 40}, walls[:39])])
    first = walls[0]
    with pytest.raises(ValueError, match="same way round"):
        matched_sections([changed(pts, [MidlineWall(1, first.end, first.start, 1), *walls[1:]])])
