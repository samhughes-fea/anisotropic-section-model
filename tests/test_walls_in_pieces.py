"""Walls drawn in many short pieces end at each other's faces as whole walls do (D6 TW-009, #526).

How finely a wall is drawn says nothing about its material, so with ``junctions="faces"`` every result has to be
the one of the wall drawn in one piece. The reference is the same section with one piece per wall. The
tolerance is round-off where the walls' elements are exact, and the elements' own error elsewhere.
"""
import warnings

import numpy as np
import pytest
from scipy.linalg import eigh
from test_thin_walled_junctions import CARBON, GLASS, H, _box, _cap, _diagonal, _web

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import (CrossSectionModes, MidlineGeometry, MidlineWall,
                                                   TaperedCrossSectionModes, ThinWalledSectionAnalysis, WallLaminate,
                                                   make_ply, trimmed_walls, wall_ends)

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
    _close(got[0][:6, :6], got[1][:6, :6], 1e-4)           # the elements' own error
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


def _condensed(modes, n_modes):
    """The GBT stiffness with the warping amplitudes and the modes free, uniform along the beam."""
    K, p = modes.stiffness(n_modes), modes.n_sv_warping
    free = np.r_[6 + p:6 + 2 * p, 6 + 2 * p + 2 * n_modes:len(K)]
    return K[:6, :6] - K[:6, free] @ np.linalg.solve(K[np.ix_(free, free)], K[free, :6])


@pytest.mark.parametrize("lean", [0.0, 0.25])
def test_restrained_warping_does_not_depend_on_the_elements_along_a_wall(lean):
    """D6 GB-014: the arm between a joint and a wall's end warps with the section. Left out, the shear energy
    grew with the elements: 16 of them doubled ``benscoter_stiffness[6, 6]`` and the GBT flapwise shear entry."""
    one, four, many = (_faces(_box(lean), n_sub=n) for n in (1, 4, 16))
    np.testing.assert_allclose(many.benscoter_stiffness[6:, 6:], one.benscoter_stiffness[6:, 6:],
                               atol=1e-3 * one.benscoter_stiffness[6, 6], rtol=1e-3)
    np.testing.assert_allclose(np.diag(many.third_order_stiffness), np.diag(one.third_order_stiffness), rtol=1e-2)
    # it settles from above, by the coarse elements' own error: 1.4e-3 from one element, 4e-4 from four
    assert one.warping_inertia == pytest.approx(many.warping_inertia, rel=2e-3)
    assert four.warping_inertia == pytest.approx(many.warping_inertia, rel=5e-4)
    # d does no work against the section's own Saint-Venant state
    assert abs(one.benscoter_stiffness[5, 6]) < 1e-9 * one.benscoter_stiffness[6, 6]
    coarse, fine = (CrossSectionModes(an) for an in (one, many))
    p = coarse.n_sv_warping
    assert fine.n_sv_warping == p
    decays = []
    for modes in (coarse, fine):                # a warping field is scaled by its largest node: compare what is free of it
        K = modes.stiffness(0)
        decays.append(eigh(K[6:6 + p, 6:6 + p], K[6 + p:, 6 + p:], eigvals_only=True))
    np.testing.assert_allclose(decays[1], decays[0], rtol=1e-3)
    _close(fine.stiffness(0)[:6, :6], coarse.stiffness(0)[:6, :6], 1e-3)
    _close(fine.mass(0)[:6, :6], coarse.mass(0)[:6, :6], 1e-3)


@pytest.mark.parametrize("lean", [0.0, 0.25])
@pytest.mark.parametrize("n", [1, 16])
def test_the_gbt_stiffness_holds_the_sections_own(lean, n):
    """Away from the ends of a beam the GBT section is the section's 6 x 6, walls ending at faces or not."""
    modes = CrossSectionModes(_faces(_box(lean), hoop="restrained", n_sub=n))
    _close(_condensed(modes, 3), modes.analysis.stiffness, 1.5e-3 if n == 1 else 1e-4)


def test_the_warping_shear_of_a_thin_cap_is_the_solid_sections():
    from test_thin_walled_junctions import _solid

    laminates = {1: _cap(0.01), 2: _web(20e-3)}
    got = _faces(_box(), laminates, n_sub=8).benscoter_stiffness
    want = _solid(_box(), laminates).benscoter_stiffness
    assert got[6, 6] == pytest.approx(want[6, 6], rel=0.01)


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


@pytest.mark.parametrize("points, walls, named", [
    # three walls at 120 degrees; the outer ends are free
    ({1: (0, 0), 2: (0.5, 0), 3: (-0.25, 0.433), 4: (-0.25, -0.433)}, [(1, 2), (1, 3), (1, 4)], (1,)),
    # two walls 10 degrees apart, a sharp trailing edge, closed by a third
    ({1: (0, 0), 2: (1, 0.0875), 3: (1, -0.0875)}, [(1, 2), (2, 3), (3, 1)], (1,)),
    # a wall that leaves a straight one at 10 degrees
    ({1: (0, 0), 2: (0.5, 0), 3: (1, 0), 4: (1, 0.0882)}, [(1, 2), (2, 3), (2, 4)], (2,)),
])
def test_a_joint_without_a_rule_is_named(points, walls, named):
    """Where no wall ends at a face the option does what ``"points"`` does, and now says so."""
    section = MidlineGeometry(points, [MidlineWall(i, a, b, 1) for i, (a, b) in enumerate(walls, 1)])
    laminates = {1: WallLaminate([make_ply(GLASS, 5e-3, 0)])}
    trimmed = trimmed_walls(section, laminates)
    assert trimmed.unowned == named and trimmed.left == ()
    with pytest.warns(UserWarning, match=rf"section points {named[0]} running.*three or more walls"):
        _faces(section, laminates)


@pytest.mark.parametrize("t, offset, slight", [
    (5e-3, 0.0, False),        # 0.7 % of the area is counted twice
    (5e-4, 0.0, True),         # 0.07 %
    (5e-4, 2.5e-4, False),     # skins inside their lines: 0.26 %
    (5e-3, -2.5e-3, True)])    # outside them: nothing
def test_a_sharp_trailing_edge_is_named_where_it_matters(t, offset, slight):
    """The overlap of two walls 10 degrees apart, against that of the 2D strips' outlines."""
    points = {1: (1.0, 0.0), 2: (0.0, 0.0875), 3: (0.0, -0.0875)}                 # normals inward
    section = MidlineGeometry(points, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 1, 1)])
    laminates = {1: WallLaminate([make_ply(GLASS, t, 0)], offset=offset)}
    trimmed = trimmed_walls(section, laminates)
    assert trimmed.unowned == (1,) and trimmed.slight == ((1,) if slight else ())
    angle = 2.0 * np.arctan(0.0875)
    inner = 0.5 * t + offset
    y = np.linspace(0.0, 2.0 * inner / angle, 20001) if inner else np.zeros(2)
    twice = np.trapezoid(np.clip(inner - y * np.tan(0.5 * angle), 0.0, None), y) if inner else 0.0
    assert (twice * 1.0 < 1e-3 * t * sum(section.length(w) for w in section.walls)) == slight
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        _faces(section, laminates)
    assert len(caught) == (0 if slight else 1)


def test_joints_with_a_rule_are_not_named():
    for lean in (0.0, 0.25):
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            assert trimmed_walls(_box(lean), LAMINATES).unowned == ()
            _faces(_box(lean))


def _meshed(section, laminates=None, along=1):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return SectionMesh.from_thin_walled(section, laminates or LAMINATES, elements_along=along, rows_per_ply=1)


@pytest.mark.parametrize("lean", [0.0, 0.25])
@pytest.mark.parametrize("n", [4, 8, 16])
def test_the_2d_mesh_of_walls_in_pieces(lean, n):
    """D6 SM-033 (#528): from 8 pieces on (5 to 7 with leaning webs) the webs' feet were tied into the caps, with 3 %
    too much mass and 17 % too little flapwise shear stiffness. The meshes differ along the walls: 1 % in shear."""
    whole, pieces = _meshed(_box(lean), along=16), _meshed(_split(_box(lean), n), along=max(1, 16 // n))
    assert not pieces.ties and pieces.n_parts() == 1
    a, b = (SolidSectionAnalysis(m) for m in (pieces, whole))
    assert a.mass_properties["m"] == pytest.approx(b.mass_properties["m"], rel=1e-9)
    np.testing.assert_allclose(_diagonal(a.stiffness), _diagonal(b.stiffness), rtol=0.01)


@pytest.mark.parametrize("lean, piece, on_the_face", [(0.0, 20e-3, True), (0.1, 20e-3, True), (0.0, 4e-3, True), (0.1, 4e-3, False)])
def test_the_2d_mesh_of_a_foot_on_a_curved_wall_in_pieces(lean, piece, on_the_face):
    """Points that slide along a curved wall turn its pieces a little; the strips still share their nodes. Where the slid
    pieces would fold on the inside of the bend, the foot is tied as it was, with a warning."""
    section, laminates = _arch(lean, 3, 3, piece=piece, turn=5.0), _arch_laminates()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=1)
    assert mesh.n_parts() == 1
    named = " ".join(str(w.message) for w in caught)
    assert on_the_face == (" 7" not in named.split("run to the point")[0])


def test_the_nodes_of_slid_pieces_move_with_the_plies():
    """``velocities`` hold the points between the pieces, and the area changes as that of whole walls."""
    def area_rate(mesh, key):
        v = mesh.velocities[key]
        return sum(q.weight * np.sum(q.dN * v[q.nodes].T) for q in mesh.quadrature_points())

    pieces, whole = _meshed(_split(_box(0.25), 16)), _meshed(_box(0.25), along=4)
    assert len(pieces.velocities) == 5
    for key in pieces.velocities:
        assert area_rate(pieces, key) == pytest.approx(area_rate(whole, key), rel=1e-8)


def test_the_2d_mesh_names_the_walls_it_leaves_overlapping():
    points = {1: (0, 0), 2: (0.5, 0), 3: (-0.25, 0.433), 4: (-0.25, -0.433)}
    section = MidlineGeometry(points, [MidlineWall(i, 1, i + 1, 1) for i in (1, 2, 3)])
    with pytest.warns(UserWarning, match="section points 1 run to the point and are tied"):
        SectionMesh.from_thin_walled(section, {1: WallLaminate([make_ply(GLASS, 5e-3, 0)])}, elements_along=2)
