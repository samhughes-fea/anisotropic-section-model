"""Walls drawn in many short pieces end at each other's faces as whole walls do (D6 TW-009, #526; TW-015, #632).

How finely a wall is drawn says nothing about its material, so with ``junctions="faces"`` every result has to be
the one of the wall drawn in one piece. The reference is the same section with one piece per wall. The
tolerance is round-off where the walls' elements are exact, and the elements' own error elsewhere.
"""
import warnings

import numpy as np
import pytest
from test_thin_walled_junctions import CARBON, GLASS, H, _box, _cap, _diagonal, _web

from anisotropic_section_model.solid import SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import (CrossSectionModes, MidlineGeometry, MidlineWall,
                                                   TaperedCrossSectionModes, ThinWalledSectionAnalysis, WallLaminate,
                                                   make_ply, trimmed_walls, wall_ends)
from anisotropic_section_model.thin_walled.junctions import shared_joints
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _engine_section_derivative

LAMINATES = {1: _cap(0.07), 2: _web(20e-3)}
PIECES = (2, 4, 7, 8, 16, 33)


def _split(section, n, only=None):
    """Every wall (or those of laminate ``only``) in ``n`` equal pieces; the first keeps the wall's id."""
    points, walls = dict(section.points), []
    for w in section.walls:
        a, b = section.endpoints(w)
        m = n if only in (None, w.laminate_id) else 1
        ids = [w.start, *(max(points) + 1 + j for j in range(m - 1)), w.end]
        points.update({ids[j]: tuple(a + (b - a) * j / m) for j in range(1, m)})
        walls += [MidlineWall(w.wall_id + 100 * j, ids[j], ids[j + 1], w.laminate_id) for j in range(m)]
    return MidlineGeometry(points, walls)


def _faces(section, laminates=None, **options):
    return ThinWalledSectionAnalysis(section, laminates or LAMINATES, junctions="faces", **options)


def _close(a, b, tol):
    """Equal to ``tol`` of the entries' own scale."""
    scale = np.sqrt(np.abs(np.outer(np.diag(b), np.diag(b))))
    assert np.abs((a - b) / scale).max() < tol


@pytest.mark.parametrize("lean", [0.0, 0.25])
@pytest.mark.parametrize("n", PIECES)
def test_the_section_does_not_depend_on_how_finely_its_walls_are_drawn(lean, n):
    """Mass, stiffness, warping and the walls' ends. Before the fix 8 or more pieces gave the mass and the
    stiffness of ``junctions="points"``: 3 % too heavy, 14 % too soft in flapwise shear."""
    section = _split(_box(lean), n)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        an, one = _faces(section), _faces(_box(lean))
    for key, value in one.mass_properties.items():
        assert an.mass_properties[key] == pytest.approx(value, rel=1e-10, abs=1e-9)
    _close(an.stiffness, one.stiffness, 1e-8)
    assert an.warping_constant == pytest.approx(one.warping_constant, rel=2e-3)
    np.testing.assert_allclose(an.geometric_terms, one.geometric_terms, atol=1e-7)
    ends = wall_ends(section, LAMINATES)
    assert sum(e.clear > 0.0 for both in ends.values() for e in both) == 4


@pytest.mark.parametrize("lean", [0.0, 0.25])
def test_only_the_webs_or_only_the_caps_in_pieces(lean):
    one = _faces(_box(lean)).stiffness
    for only in (1, 2):
        _close(_faces(_split(_box(lean), 16, only)).stiffness, one, 1e-8)


@pytest.mark.parametrize("lean", [0.0, 0.25])
@pytest.mark.parametrize("n", [7, 8, 16])
def test_shear_deformable_walls_do_not_depend_on_it_either(lean, n):
    """``WallMesh``. Its elements follow the turn of the normals beside a foot, so one piece per wall is
    0.7 % off; four are the reference."""
    def solved(m):
        return SolidSectionAnalysis(WallMesh.from_thin_walled(_split(_box(lean), m), LAMINATES, junctions="faces"))

    an, few = solved(n), solved(4)
    assert an.mass_properties["m"] == pytest.approx(few.mass_properties["m"], rel=1e-10)
    np.testing.assert_allclose(_diagonal(an.stiffness), _diagonal(few.stiffness), rtol=3e-4)


def test_curved_beams_and_gbt_modes_do_not_depend_on_it():
    one, many = _box(0.15), _split(_box(0.15), 16)
    a, b = (_faces(s, initial_curvature=(0.1, 0.05, 0.3), n_sub=k) for s, k in ((many, 1), (one, 16)))
    _close(a.stiffness, b.stiffness, 1e-4)
    assert a.mass_properties["m"] == pytest.approx(b.mass_properties["m"], rel=1e-10)
    # the modes' frame has a node wherever a wall is drawn, so the same nodes are drawn by n_sub
    a, b = (CrossSectionModes(_faces(s, n_sub=k)) for s, k in ((_split(_box(0.15), 8), 1), (one, 8)))
    np.testing.assert_allclose(a.eigenvalues[:4], b.eigenvalues[:4], rtol=5e-3)


def test_every_piece_keeps_material_of_its_own_and_every_id():
    """The points between the pieces slide along the web, those where walls meet stay, and a second pass
    changes nothing."""
    section = _split(_box(0.25), 16)
    trimmed = trimmed_walls(section, LAMINATES)
    assert [(w.wall_id, w.start, w.end) for w in trimmed.section.walls] == [(w.wall_id, w.start, w.end) for w in section.walls]
    for pid in _box().points:
        np.testing.assert_array_equal(trimmed.section.points[pid], section.points[pid])
    an = _faces(section)
    spans = {w.wall_id: np.subtract(*an.wall_span(w.wall_id)[::-1]) for w in an.section.walls}
    webs = [v for i, v in spans.items() if i % 100 in (7, 8)]
    whole = np.hypot(2 * H, 0.5)
    assert min(webs) > 0.4 * whole / 16
    one = _faces(_box(0.25))
    assert sum(webs) == pytest.approx(2 * np.subtract(*one.wall_span(7)[::-1]), rel=1e-12)
    for w in trimmed.section.walls:              # the moved points are still on their webs
        if w.wall_id % 100 == 7:
            a, t = section.points[2], section.tangent(section.wall(7))
            for p in trimmed.section.endpoints(w):
                assert abs((p - a) @ [-t[1], t[0]]) < 1e-14
    again = trimmed_walls(trimmed.section, LAMINATES)
    assert again.section is trimmed.section


def test_pieces_of_unequal_length():
    """A web with a point inside each cap and slivers at both faces, its pieces listed in any order."""
    section = _box()
    places = {20: -H + 0.01, 21: -H + 0.0702, 22: 0.02, 23: H - 0.071, 24: H - 0.069}
    points = {**section.points, **{pid: (section.points[2][0], z) for pid, z in places.items()}}
    walls = [w for w in section.walls if w.wall_id != 7]
    walls += [MidlineWall(70 + k, *pair, 2) for k, pair in
              enumerate([(22, 23), (2, 20), (21, 22), (24, 7), (20, 21), (23, 24)])]
    _close(_faces(MidlineGeometry(points, walls)).stiffness, _faces(section).stiffness, 1e-8)


def test_a_corner_of_two_short_pieces():
    """A box drawn by its outer faces, whose walls each lose half the other's thickness at a corner."""
    b, h = 0.4, 0.2
    points = {1: (0.0, 0.0), 2: (b, 0.0), 3: (b, h), 4: (0.0, h)}
    section = MidlineGeometry(points, [MidlineWall(i + 1, i + 1, i % 4 + 2 if i < 3 else 1, 1) for i in range(4)])
    laminates = {1: WallLaminate([make_ply(GLASS, 0.03, 0)], offset=0.015)}
    one, many = _faces(section, laminates), _faces(_split(section, 24), laminates)
    assert many.mass_properties["m"] == pytest.approx(one.mass_properties["m"], rel=1e-12)
    _close(many.stiffness, one.stiffness, 1e-8)


def test_layup_derivatives_of_a_web_in_pieces():
    from anisotropic_section_model.thin_walled import LayupParameter, section_derivative

    for param in (LayupParameter(1, 0, "thickness"), LayupParameter(2, 0, "thickness"), LayupParameter(2, 1, "angle")):
        a, b = (section_derivative(_faces(s), param).stiffness for s in (_split(_box(0.15), 16), _box(0.15)))
        np.testing.assert_allclose(a, b, atol=1e-5 * np.abs(b).max())


def test_stresses_at_the_same_place():
    from anisotropic_section_model.thin_walled import SaintVenantRecovery

    one, many = _faces(_box()), _faces(_split(_box(), 16))
    forces = [1e5, 2e4, 1e4, 0.0, 1e5, 3e3]
    whole = SaintVenantRecovery(one)
    for w in many.section.walls:
        if w.wall_id % 100 == 7:
            for state in SaintVenantRecovery(many).along(w.wall_id, forces, n_points=3):
                np.testing.assert_allclose(state.resultants, whole.at(7, state.position[1] + H, forces).resultants,
                                           rtol=1e-6, atol=1.0)


@pytest.mark.parametrize("cap", [0.07, 0.0825])
def test_a_tapered_gbt_section_in_pieces(cap):
    """The five stations share how the pieces slide, also where one station alone would not need it (the
    face passes a point between two pieces along the beam)."""
    def station(x, n):
        section = _box(0.15)
        points = {pid: np.asarray(p) * (1.0 - 0.1 * x) for pid, p in section.points.items()}
        whole = MidlineGeometry(points, section.walls)
        an = _faces(_split(whole, n), {1: _cap(cap * (1.0 - 0.02 * x)), 2: _web(20e-3)}, hoop="restrained", n_sub=8 // n)
        return CrossSectionModes(an)

    step = 0.05
    got = [TaperedCrossSectionModes([station(k * step, n) for k in (-2, -1, 0, 1, 2)], step).stiffness(2) for n in (8, 1)]
    # the transverse shear and torsion entries still depend on the elements' length (GB-014, #531)
    free = [0, 1, 2, 3]
    _close(got[0][np.ix_(free, free)], got[1][np.ix_(free, free)], 1e-6)
    m = len(got[0]) - 2                           # the distortional modes' own stiffness, whatever their signs
    np.testing.assert_allclose(np.diag(got[0])[m:], np.diag(got[1])[m:], rtol=2e-2)


def test_a_joint_with_no_room_says_so():
    """A web shorter than the caps are thick keeps its section points, now with a warning."""
    points = {1: (-0.5, 0.0), 2: (0.0, 0.0), 3: (0.5, 0.0), 4: (-0.5, 0.1), 5: (0.0, 0.1), 6: (0.5, 0.1)}
    pairs = [(1, 2, 1), (2, 3, 1), (6, 5, 1), (5, 4, 1), (4, 1, 2), (3, 6, 2), (2, 5, 2)]
    section = MidlineGeometry(points, [MidlineWall(i + 1, *p) for i, p in enumerate(pairs)])
    laminates = {1: WallLaminate([make_ply(CARBON, 0.045, 0)], offset=0.0225), 2: _web(4e-3)}
    with pytest.warns(UserWarning, match="section points .*2.*5"):
        an = _faces(section, laminates)
    assert an.wall_span(7) == pytest.approx((0.0, 0.1))
    with pytest.warns(UserWarning, match="section points"):
        WallMesh.from_thin_walled(section, laminates, junctions="faces")
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        ThinWalledSectionAnalysis(section, laminates)


@pytest.mark.parametrize("off", [0.0, 1e-9])
def test_a_corner_with_no_room_is_left_whole_where_one_wall_is_centred(off):
    """A shallow box, caps on their outer faces and webs on their mid-lines, or a hair off them. A web has no room between the caps, so
    all the walls run to the section points; leaving only the webs there doubled the torsional stiffness."""
    section = MidlineGeometry({1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 0.036), 4: (0.0, 0.036)},
                              [MidlineWall(i, i, i % 4 + 1, 2 - i % 2) for i in range(1, 5)])
    laminates = {1: WallLaminate([make_ply(CARBON, 0.03, 0)], offset=0.015), 2: WallLaminate([make_ply(CARBON, 0.01, 0)], offset=off)}
    with pytest.warns(UserWarning, match="section points 1, 2, 3, 4 "):
        got = _faces(section, laminates)
    _close(got.stiffness, ThinWalledSectionAnalysis(section, laminates).stiffness, 1e-12)


def _arch(lean, left, right, piece=2e-3, turn=1.0, m=6):
    """A box whose top is an arc in 2 mm pieces that turn 1 degree each, of laminate ``left`` and ``right`` of the
    foot of a web that leans ``lean`` over its height."""
    R = piece / np.radians(turn)
    a = np.arange(-m, m + 1) * np.radians(turn)
    points = {i + 1: (float(R * np.sin(x)), float(R * (np.cos(x) - 1.0))) for i, x in enumerate(a)}
    n, end = len(points), points[len(points)][0]
    corners = [(end + 0.3, -0.02), (end + 0.3, -0.4), (lean, -0.4), (-end - 0.3, -0.4), (-end - 0.3, -0.02)]
    points.update({n + 1 + k: p for k, p in enumerate(corners)})
    walls = [(n + 5, 1, 1), *((i, i + 1, left if i <= m else right) for i in range(1, n)), (n, n + 1, 1),
             *((n + k, n + k + 1, 1) for k in range(1, 5)), (m + 1, n + 3, 2)]
    return MidlineGeometry(points, [MidlineWall(k + 1, *w) for k, w in enumerate(walls)])


def _arch_laminates():
    skin = [make_ply(GLASS, 1.5e-3, a) for a in (45, -45, -45, 45)]
    return {1: WallLaminate(skin), 2: _web(6e-3), 3: WallLaminate([make_ply(CARBON, 20e-3, 0), *skin], offset=-10e-3)}


@pytest.mark.parametrize("lean", [0.1, -0.1])
def test_a_foot_several_pieces_along_a_curved_wall_finds_the_wall_it_stands_on(lean):
    """The foot under the 23 mm deep end lies on the next piece but one, which has turned: with corners that
    strain the foot hangs from the section point, whose walls have other normals (StopIteration before)."""
    section, laminates = _arch(lean, 3, 3), _arch_laminates()
    assert any(e.near is not None for e in wall_ends(section, laminates)[len(section.walls)])
    rigid, straining = (SolidSectionAnalysis(WallMesh.from_thin_walled(section, laminates, elements_along=1, corners=c,
                                                                       junctions="faces")) for c in ("rigid", "straining"))
    np.testing.assert_allclose(_diagonal(straining.stiffness), _diagonal(rigid.stiffness), rtol=0.05)


@pytest.mark.parametrize("left, right", [(1, 3), (3, 1)])
def test_a_web_at_the_edge_of_a_cap_runs_beside_it_to_the_skin(left, right):
    """Where the wall under a web changes from a skin to a skin with a cap, the web's middle is at the cap's edge
    and the web runs on beside the cap (D6 TW-010, #538). It was cut at the cap's inner face, 23 mm in place of 3."""
    section, laminates = _arch(0.0, left, right), _arch_laminates()
    assert wall_ends(section, laminates)[len(section.walls)][0].clear == pytest.approx(3e-3, rel=1e-3)
    laminates[1] = WallLaminate(laminates[1].plies, offset=-1e-3)         # to the lower of the two faces
    assert wall_ends(section, laminates)[len(section.walls)][0].clear == pytest.approx(4e-3, rel=1e-3)
    whole = wall_ends(_arch(0.0, 3, 3), laminates)[len(section.walls)][0]  # under the cap itself, its face
    assert whole.clear == pytest.approx(23e-3, rel=1e-3)


def test_a_foot_on_a_tight_bend_still_ends_at_the_face():
    """Pieces that turn faster than the wall is thick have no room to end on the bisectors of their turns. That
    is the wall's own matter: the web on it still ends at its face (it was left at the section point)."""
    section, laminates = _arch(0.0, 3, 3, piece=0.5e-3, turn=5.0), _arch_laminates()
    trimmed = trimmed_walls(section, laminates)
    assert 6 in trimmed.left and 7 not in trimmed.left             # the web's own point is not one to warn of
    assert trimmed.ends[len(section.walls)][0].clear == pytest.approx(23e-3, rel=2e-3)


def test_the_foot_of_a_leaning_web_lies_on_the_piece_under_it():
    """Caps in 33 pieces of 18 to 24 mm and whole webs: the foot is past the first piece of the cap. It was put
    beyond that piece's end: 3.8 % too little flapwise shear stiffness, 1.8 % with ``WallMesh``, and the right mass."""
    laminates = {1: _cap(0.03), 2: _web(20e-3)}
    one, many = (_split(_box(0.25), n, 1) for n in (1, 33))
    np.testing.assert_allclose(_diagonal(_faces(many, laminates).stiffness), _diagonal(_faces(one, laminates).stiffness), rtol=1e-8)
    few, many = (SolidSectionAnalysis(WallMesh.from_thin_walled(_split(_box(0.25), n, 1), laminates, junctions="faces")).stiffness
                 for n in (4, 33))
    np.testing.assert_allclose(_diagonal(many), _diagonal(few), rtol=1e-3)


def test_a_wall_that_turns_within_the_depth_of_the_cut():
    """A blunt trailing edge drawn from its curve: the long walls turn over their last 5 mm, less than the 15 mm that
    the corner takes. From 1 degree on the corner was left as it was, 2.9 % too heavy and 7.5 % too stiff edgewise."""
    laminates = {1: WallLaminate([make_ply(GLASS, 0.03, 0)], offset=0.015)}

    def solved(turn):
        c, d = 5e-3 * np.cos(np.radians(turn)), 5e-3 * np.sin(np.radians(turn))
        points = {1: (0, 0), 2: (1 - c, 0), 3: (1, d), 4: (1, 0.1 - d), 5: (1 - c, 0.1), 6: (0, 0.1)}
        section = MidlineGeometry(points, [MidlineWall(i, i, i % 6 + 1, 1) for i in range(1, 7)])
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            an = _faces(section, laminates)
            walls = SolidSectionAnalysis(WallMesh.from_thin_walled(section, laminates, elements_along=2, junctions="faces"))
        return [np.r_[a.mass_properties["m"], _diagonal(a.stiffness)] for a in (an, walls)]

    straight = solved(0.0)
    for turn in (0.8, 1.2, 3.0, 12.0):          # the outline shrinks with the turn: 0.12 % per degree at the most
        for got, want in zip(solved(turn), straight):
            np.testing.assert_allclose(got, want, rtol=1.3e-3 * turn)


def test_a_wall_that_turns_too_far_within_the_cut_is_left():
    """Five 2 mm pieces that turn 12 degrees each have no one direction to end in at the corner."""
    a = np.radians(12.0) * np.arange(6)
    curl = np.cumsum(2e-3 * np.stack([np.cos(a), np.sin(a)], axis=1), axis=0)
    line = [(0.0, 0.0), (1.0, 0.0), *(curl + [1.0, 0.0])]
    points = {i + 1: tuple(p) for i, p in enumerate([*line, (line[-1][0] - 0.2, line[-1][1] + 0.1), (0.0, 0.1)])}
    n = len(points)
    section = MidlineGeometry(points, [MidlineWall(i, i, i % n + 1, 1) for i in range(1, n + 1)])
    trimmed = trimmed_walls(section, {1: WallLaminate([make_ply(GLASS, 0.03, 0)], offset=0.015)})
    assert len(line) in trimmed.left


# --------------------------------------------------------------------------- walls that curve within the cut (TW-015)
def _curled(n, scale=1.0):
    """Two skins, drawn on their outer faces, that leave a sharp edge at 35 degrees to the chord, curl to 5 degrees on a radius
    of 70 mm over ``n`` pieces and run on straight."""
    a = np.radians(np.linspace(35.0, 5.0, n + 1))
    upper = [0.07 * np.array([np.sin(a[0]) - np.sin(x), np.cos(x) - np.cos(a[0])]) for x in a]
    for length in (0.15, 0.30):
        upper.append(upper[-1] + length * np.array([np.cos(a[-1]), np.sin(a[-1])]))
    ring = [*upper, *(p * [1, -1] for p in upper[:0:-1])]
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % len(ring) + 1, 1) for i in range(len(ring))]
    return MidlineGeometry({i + 1: scale * p for i, p in enumerate(ring)}, walls)


def _skin(t):
    return {1: WallLaminate([make_ply(GLASS, t / 4, a) for a in (45, -45, -45, 45)], offset=-0.5 * t)}


def _free(K):
    """Axial, bending and torsional stiffness, each with the other strains free, but the axial one."""
    return np.r_[K[0, 0], 1.0 / np.diag(np.linalg.inv(K))[[3, 4, 5]]]


@pytest.mark.parametrize("t", [0.010, 0.020])
@pytest.mark.parametrize("n", [4, 8, 12, 30, 60])
def test_skins_that_curve_at_the_corner_they_meet_in(n, t):
    """Numerics: thin and shear-deformable walls do not depend on how finely the curve is drawn, but for the
    error of straight pieces on a curve, which falls with their number squared (measured 0.56 % with 4, 0.04 % with 12). Before the fix a piece was cut back past its other end, and ``GJ`` of the
    shear-deformable walls fell by 27 %. Every piece has material of its own, on which stresses can be read."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        an, fine = (_faces(_curled(m), _skin(t)) for m in (n, 40))
        mesh, fine_mesh = (WallMesh.from_thin_walled(_curled(m), _skin(t), junctions="faces") for m in (n, 40))
    for w in an.section.walls:
        first, last = an.wall_span(w.wall_id)
        assert -1e-12 <= first < last <= an.section.length(w) + 1e-12
        an.point_at(w.wall_id, 0.5 * (first + last))
    np.testing.assert_allclose(_free(an.stiffness), _free(fine.stiffness), rtol=0.1 / n**2 + 1e-3)
    np.testing.assert_allclose(_free(SolidSectionAnalysis(mesh).stiffness), _free(SolidSectionAnalysis(fine_mesh).stiffness),
                               rtol=0.1 / n**2 + 1e-3)


def test_the_curved_corner_against_the_2d_section():
    """Numerics: the 2D mesh of the same section, ``EA`` 0.3 % and ``GJ`` 2 % (measured 0.05 % and 1.4 %; with
    ``junctions="points"`` 4 % and 6 %)."""
    from anisotropic_section_model.solid import SectionMesh

    K = SolidSectionAnalysis(SectionMesh.from_thin_walled(_curled(12), _skin(0.010))).stiffness
    got = _faces(_curled(12), _skin(0.010)).stiffness
    assert got[0, 0] == pytest.approx(K[0, 0], rel=3e-3)
    assert np.linalg.inv(got)[5, 5] == pytest.approx(np.linalg.inv(K)[5, 5], rel=2e-2)


def test_a_curved_corner_keeps_the_direction_of_its_walls():
    """Equations: each skin's material starts where the mid-planes meet, by symmetry on the chord, and its first piece runs
    along the drawn one that is there, not along a chord from the old corner."""
    n, t = 30, 0.020
    drawn = _curled(n)
    out = trimmed_walls(drawn, _skin(t))
    w = out.section.wall(1)
    angles = [np.degrees(np.arctan2(*drawn.tangent(drawn.wall(i))[::-1])) for i in range(1, n + 1)]
    angle = np.degrees(np.arctan2(*out.section.tangent(w)[::-1]))
    assert min(abs(np.array(angles) - angle)) < 1e-6
    a, _ = out.section.endpoints(w)
    joint = a + out.ends[1][0].clear * out.section.tangent(w) - 0.5 * t * out.section.normal(w)
    assert joint[1] == pytest.approx(0.0, abs=1e-9)


def test_skins_that_curve_until_they_run_beside_each_other_are_left():
    """The mid-planes of 36 mm skins meet only where the two are 10 degrees apart: no corner, as for straight walls."""
    with pytest.warns(UserWarning, match="section points 1 .*17 degrees"):
        an = _faces(_curled(12), _skin(0.036))
    assert an.wall_span(1)[0] == 0.0


@pytest.mark.parametrize("surface", ["top", "bottom", "mid-plane"])
@pytest.mark.parametrize("n", [4, 12, 30])
def test_thickness_derivatives_follow_a_curved_corner(n, surface):
    """Numerics: against the difference of sections drawn again, 1e-3 of the entries' scale (measured 5e-6 to 3e-4,
    the round-off of the differences in the shear entries on 1 mm pieces; the others 1e-7). Before the fix they were
    wrong by a factor of 100 and more where a piece was turned."""
    param = LayupParameter(1, 1, "thickness", surface)

    def stiffness(h):
        return _faces(_curled(n), {1: _skin(0.020)[1].with_ply_change(1, "thickness", h, surface)}).stiffness

    want = (stiffness(5e-6) - stiffness(-5e-6)) / 1e-5
    _close(_engine_section_derivative(_faces(_curled(n), _skin(0.020)), param).stiffness, want, 1e-3)


def test_a_tapered_gbt_section_with_a_curved_corner():
    """Numerics: the stations share how the pieces slide, so the axial and bending stiffness do not depend on the drawing: 0.1 %
    (measured 0.02 %). The shear entries still depend on the elements' length (GB-014, #531)."""
    def station(x, n):
        return CrossSectionModes(_faces(_curled(n, 1.0 - 0.1 * x), _skin(0.010 * (1.0 - 0.1 * x)), hoop="restrained"))

    step = 0.05
    got = [TaperedCrossSectionModes([station(k * step, n) for k in (-2, -1, 0, 1, 2)], step).stiffness(0) for n in (12, 24)]
    beam = np.arange(3)
    _close(got[0][np.ix_(beam, beam)], got[1][np.ix_(beam, beam)], 1e-3)


@pytest.mark.parametrize("web", [False, True])
@pytest.mark.parametrize("at", [0.5005, 0.51, 0.9, 0.96, 0.999])
def test_a_sliver_in_a_thick_wall(at, web):
    """Numerics: a 0.5 mm piece in a 34 mm wall that turns by 1 degree there, anywhere along it, beside a web's foot and in
    the depth of a corner's cut: 1e-4 of the section without it (measured 4e-5)."""
    def solved(small):
        a = np.radians(1.0)
        line = [(at, 0.0)] + ([(at + small * np.cos(a / 2), small * np.sin(a / 2))] if small else [])
        end = (1.0, line[-1][1] + (1.0 - line[-1][0]) * np.tan(a))
        ring = [(0.0, 0.0), *([(0.5, 0.0)] if web else []), *line, end, (1.0, 0.4), *([(0.5, 0.4)] if web else []), (0.0, 0.4)]
        m = len(ring)
        walls = [MidlineWall(i, i, i % m + 1, 1) for i in range(1, m + 1)] + ([MidlineWall(99, 2, m - 1, 2)] if web else [])
        section = MidlineGeometry({i + 1: p for i, p in enumerate(ring)}, walls)
        lam = {1: WallLaminate([make_ply(GLASS, 0.034, 0)], offset=0.017), 2: WallLaminate([make_ply(GLASS, 0.01, 45)])}
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            return [_diagonal(_faces(section, lam).stiffness),
                    _diagonal(SolidSectionAnalysis(WallMesh.from_thin_walled(section, lam, junctions="faces")).stiffness)]

    for got, want in zip(solved(5e-4), solved(0.0)):
        np.testing.assert_allclose(got, want, rtol=1e-4)


def test_a_wall_left_without_material_is_refused():
    """The joints of a thin section forced on a thick one leave its short walls nothing: an error that names them."""
    points = {1: (0.0, 0.0), 2: (0.5, 0.0), 3: (0.5, 0.05), 4: (0.0, 0.05)}
    section = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    thin, thick = ({1: WallLaminate([make_ply(GLASS, t, 0)], offset=0.5 * t)} for t in (0.005, 0.06))
    joints = shared_joints([(section, thin)], 0)
    with pytest.raises(ValueError, match=r"walls \[2, 4\] have no material"):
        trimmed_walls(section, thick, joints)


@pytest.mark.parametrize("sliver", [1e-3, 1e-5, 1e-7])
def test_a_piece_that_keeps_almost_no_length(sliver):
    """A point drawn ``sliver`` metres from a sharp corner: the first piece reaches back to the corner and keeps that much
    material, 0.3 to 3e-5 of its length. The plain section is the reference for stiffness, derivative and stresses, those in the
    piece too."""
    from anisotropic_section_model.solid import solid_section_derivative
    from anisotropic_section_model.thin_walled import SaintVenantRecovery

    lam = {1: WallLaminate([make_ply(GLASS, 3e-3, a) for a in (45, -45, -45, 45)], offset=6e-3)}
    corners = np.array([(0.0, 0.0), (0.4, -0.08), (0.4, 0.10)])

    def drawn(d):
        points = {k + 1: tuple(p) for k, p in enumerate(corners)}
        if not d:
            return MidlineGeometry(points, [MidlineWall(k, k, k % 3 + 1, 1) for k in (1, 2, 3)])
        points.update({4: tuple(d * corners[1] / np.hypot(*corners[1])), 5: tuple(d * corners[2] / np.hypot(*corners[2]))})
        return MidlineGeometry(points, [MidlineWall(k + 1, *w, 1) for k, w in enumerate([(1, 4), (2, 3), (5, 1), (4, 2), (3, 5)])])

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        one, many = (_faces(drawn(d), lam) for d in (0.0, sliver))
        walls = [SolidSectionAnalysis(WallMesh.from_thin_walled(drawn(d), lam, junctions="faces", elements_along=4)) for d in (0.0, sliver)]
    lo, hi = many.wall_span(1)
    assert 0.0 < hi - lo < sliver and lo > 0.02
    _close(many.stiffness, one.stiffness, 1e-9)
    _close(walls[1].stiffness, walls[0].stiffness, 1e-4)
    param = LayupParameter(1, 0, "thickness")
    for derivative, pair, tol in ((_engine_section_derivative, (many, one), 1e-5), (solid_section_derivative, walls[::-1], 1e-3)):
        a, b = (np.asarray(derivative(an, param).stiffness) for an in pair)
        np.testing.assert_allclose(a, b, atol=tol * np.abs(b).max())
    forces = [1e5, 2e4, 3e4, 4e3, 5e3, 3e3]
    for part in (0.1, 0.5, 0.9):
        a, b = (SaintVenantRecovery(an).at(1, an.wall_span(1)[0] + part * (hi - lo), forces) for an in (many, one))
        size = max(np.abs(p.stress_wall).max() for p in b.plies)
        for p, q in zip(a.plies, b.plies):
            np.testing.assert_allclose(p.stress_ply, q.stress_ply, atol=1e-8 * size)
            for name in ("tau_xn", "tau_sn", "sigma_nn"):          # what the shortest walls leave out (D6 TW-008)
                np.testing.assert_allclose(getattr(p, name), getattr(q, name), atol=1e-2 * size)
    a, b = (np.abs([p.stress for p in an.point_stresses(forces)]).max(axis=0) for an in walls[::-1])
    np.testing.assert_allclose(a, b, rtol=5e-3)


def _curling(n):
    """Two skins that leave a sharp edge at 35 and 14 degrees and curl on to 20 and 8 on a 0.12 m radius, in ``n`` pieces, then run straight."""
    turn = np.radians(np.linspace(35.0, 20.0, n + 1))
    p = 0.12 * np.stack([-np.sin(turn), np.cos(turn)], axis=1)
    p = p - p[0]
    for length in (0.15, 0.30):
        p = np.vstack([p, p[-1] + length * np.array([np.cos(turn[-1]), np.sin(turn[-1])])])
    ring = np.vstack([p, (p * [1.0, -0.4])[:0:-1]])
    return MidlineGeometry({i + 1: tuple(q) for i, q in enumerate(ring)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % len(ring) + 1, 1) for i in range(len(ring))])


def test_pieces_share_a_wall_as_they_are_drawn():
    """The cut takes the whole curl and part of the long straight piece behind it. Shared evenly, that piece gave half its
    length to the curl's, whose points left the curve: the mass and the stiffness then changed with the number of pieces, by
    up to 0.35 % and 0.8 % here, though no wall was turned round."""
    lam = {1: WallLaminate([make_ply(GLASS, 4e-3, a) for a in (45, -45, -45, 45)], offset=-8e-3)}
    few, many = (_faces(_curling(n), lam) for n in (6, 24))
    assert few.mass_properties["m"] == pytest.approx(many.mass_properties["m"], rel=5e-4)
    _close(few.stiffness, many.stiffness, 1.5e-3)
