"""Shear flow that crosses between two skins that touch (``thin_walled.skin_contact``, TW-011).

A wedge of two straight skins closed at the front by a wall: everything about where its skins touch is
known in closed form. The check against the solid section is in
``test_trailing_edge_thin_vs_solid.py``.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.thin_walled import CrossSectionModes, MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis, section_derivative
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter
from anisotropic_section_model.thin_walled.section_analysis import T_RATE
from anisotropic_section_model.thin_walled.skin_contact import CROSSING, TouchingSkins, blunt_edges, sharp_edges
from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls

E, NU, T = 70e9, 0.3, 0.004
G = E / (2.0 * (1.0 + NU))
CHORD, HALF = 0.5, 0.05                                # the wedge's length and half its height
SLOPE = np.arctan2(HALF, CHORD)


def wedge(n=(5, 5), touching=True, spare=None):
    """Skins of ``n`` walls from the front corners (1, 2) to the sharp edge (3), going round one way."""
    points = {1: (0.0, -HALF), 2: (0.0, HALF), 3: (CHORD, 0.0)}
    walls = [MidlineWall(1, 2, 1, 1)]
    for first, last, m in ((1, 3, n[0]), (3, 2, n[1])):
        a, b = np.array(points[first]), np.array(points[last])
        ids = [first, *range(len(points) + 1, len(points) + m), last]
        points.update({k: tuple(a + (i + 1) / m * (b - a)) for i, k in enumerate(ids[1:-1])})
        walls += [MidlineWall(len(walls) + i + 1, p, q, 1) for i, (p, q) in enumerate(zip(ids, ids[1:]))]
    edges = sharp_edges(points, walls)
    assert edges == (3,)
    return MidlineGeometry(points, walls, touching=TouchingSkins(edges, spare or {}) if touching else None)


def blunt_wedge(base, n=(5, 5), base_walls=1):
    """``wedge`` cut off where it is ``base`` high, its base (corners 3 and 4) of ``base_walls`` walls."""
    x = CHORD - 0.5 * base / np.tan(SLOPE)
    points = {1: (0.0, -HALF), 2: (0.0, HALF), 3: (x, -0.5 * base), 4: (x, 0.5 * base)}
    walls = [MidlineWall(1, 2, 1, 1)]
    for first, last, m in ((1, 3, n[0]), (3, 4, base_walls), (4, 2, n[1])):
        a, b = np.array(points[first]), np.array(points[last])
        ids = [first, *range(len(points) + 1, len(points) + m), last]
        points.update({k: tuple(a + (i + 1) / m * (b - a)) for i, k in enumerate(ids[1:-1])})
        walls += [MidlineWall(len(walls) + i + 1, p, q, 1) for i, (p, q) in enumerate(zip(ids, ids[1:]))]
    assert sharp_edges(points, walls) == ()
    edges = blunt_edges(points, walls)
    assert edges == ((3, 4),)
    return MidlineGeometry(points, walls, touching=TouchingSkins(edges))


def laminates(t=T, param=None, step=0.0):
    lam = WallLaminate.isotropic(E, NU, t)
    return {1: lam if param is None else lam.with_ply_change(param.ply, param.kind, step, param.fixed_surface)}


def _length(section, contacts, side):
    return sum(abs(v - u) * section.length(section.wall(k)) for k, (u, v) in
               ((getattr(c, f"wall_{side}"), getattr(c, f"along_{side}")) for c in contacts))


@pytest.mark.parametrize("n", [(5, 5), (7, 4), (1, 1)])
def test_the_skins_touch_as_far_as_their_faces_meet(n):
    """Equations: two skins of thickness ``T`` at an angle ``2 a`` touch over ``T / 2 / tan(a)`` of each, however they
    are cut into walls. The stiffness across is ``1 / (2 CROSSING^2 T / G)``."""
    section = wedge(n)
    contacts = ThinWalledSectionAnalysis(section, laminates())._contacts
    for side in "ab":
        assert _length(section, contacts, side) == pytest.approx(0.5 * T / np.tan(SLOPE), rel=1e-6)
    assert [c.shear for c in contacts] == pytest.approx([G / (2.0 * CROSSING**2 * T)] * len(contacts))


def drawn(section, lam, way):
    """``section`` with its walls drawn ``way`` round, or every other one turned, and laminates that stay where they are."""
    turned = [way == "backwards" or (way == "mixed" and w.wall_id % 2 == 0) for w in section.walls]
    walls = [MidlineWall(w.wall_id, w.end, w.start, 2) if t else w for w, t in zip(section.walls, turned)]
    return MidlineGeometry(section.points, walls, touching=section.touching), {1: lam, 2: WallLaminate(lam.lcm_plies[::-1], offset=-lam.offset)}


@pytest.mark.parametrize("way", ["onwards", "backwards", "mixed"])
@pytest.mark.parametrize("inward", [0.0, 0.5, -0.5, 0.2])
@pytest.mark.parametrize("shape, base", [(wedge, 0.0), (lambda: blunt_wedge(0.5 * T), 0.5 * T)], ids=["sharp", "blunt"])
def test_the_skins_touch_whichever_way_their_walls_run(shape, base, inward, way):
    """Equations: skins that reach ``d = (1/2 + inward) T`` inward from their lines touch where the lines are less than
    ``2 d / cos a`` apart, and nowhere if they lie outside: 1e-6. The section is the same one: 1e-9 of the stiffness."""
    section, lam = drawn(shape(), WallLaminate(laminates()[1].lcm_plies, offset=inward * T), way)
    an, d = ThinWalledSectionAnalysis(section, lam), (0.5 + inward) * T
    for side in "ab":
        length = max(2.0 * d * np.cos(SLOPE) - base, 0.0) / (2.0 * np.sin(SLOPE))
        assert _length(section, an._contacts, side) == pytest.approx(length, rel=1e-6)
    K = ThinWalledSectionAnalysis(*drawn(shape(), lam[1], "onwards")).stiffness
    assert np.abs(an.stiffness - K).max() < 1e-9 * np.abs(K).max()


@pytest.mark.parametrize("n, base_walls", [((5, 5), 1), ((7, 4), 3), ((1, 1), 1)])
@pytest.mark.parametrize("share", [0.02, 0.5, 0.9])
def test_the_skins_of_a_blunt_edge_touch_from_its_base(n, base_walls, share):
    """Equations: behind a base ``b`` high the skins touch over ``(T cos a - b) / (2 sin a)`` of each, whether the skins or
    the base are one wall or several."""
    base = share * T
    section = blunt_wedge(base, n, base_walls)
    contacts = ThinWalledSectionAnalysis(section, laminates())._contacts
    for side in "ab":
        assert _length(section, contacts, side) == pytest.approx((T * np.cos(SLOPE) - base) / (2.0 * np.sin(SLOPE)), rel=1e-6)


def test_a_small_base_tends_to_the_sharp_edge():
    """Numerics: a base a thousandth of the skin's thickness high moves the stiffness by under 1e-3."""
    K, sharp = (ThinWalledSectionAnalysis(s, laminates()).stiffness for s in (blunt_wedge(1e-3 * T), wedge()))
    assert np.abs(K - sharp).max() < 1e-3 * np.abs(sharp).max()
    assert K[5, 5] == pytest.approx(sharp[5, 5], rel=1e-3)


def test_skins_apart_at_the_base_do_not_touch():
    assert ThinWalledSectionAnalysis(blunt_wedge(1.01 * T), laminates())._contacts == []


def _ring(upper, lower, backwards=False, mirrored=False):
    """A section round ``upper`` from its base forward and back along ``lower``, its points numbered either way round."""
    ring = [*upper, *lower[::-1]]
    ring = [(x, -y) for x, y in ring] if mirrored else ring
    points = dict(enumerate(ring[::-1] if backwards else ring, start=1))
    walls = [MidlineWall(i, i, i % len(ring) + 1, 1) for i in points]
    return MidlineGeometry(points, walls, touching=TouchingSkins(blunt_edges(points, walls)))


@pytest.mark.parametrize("base, ahead", [(0.98, 0.2), (0.98, -0.2), (0.6, 0.3), (0.98, 0.0)])
@pytest.mark.parametrize("n", [(6, 6), (3, 9)])
def test_a_leaning_base_reads_the_same_from_either_corner(base, ahead, n):
    """Equations: numbered the other way round, or mirrored, it is the same section, here with a base that leans by ``ahead``
    thicknesses and skins that touch over a short length. Round-off."""
    def skin(x, side, m):
        s = np.linspace(0.0, 0.3, m + 1)
        return [(x - k, side * (0.5 * base * T + np.tan(np.radians(3.0)) * k)) for k in s]

    upper, lower = skin(ahead * T, 1.0, n[0]), skin(0.0, -1.0, n[1])
    K, lengths = [], []
    for backwards in (False, True):
        for mirrored in (False, True):
            section = _ring(upper, lower, backwards, mirrored)
            contacts = section.touching.contacts(section, laminates())
            lengths += [_length(section, contacts, side) for side in "ab"]
            K.append(ThinWalledSectionAnalysis(section, laminates()).stiffness[5, 5])
    assert min(lengths) > 0.0 and lengths == pytest.approx([lengths[0]] * 8, rel=1e-6)
    assert K == pytest.approx([K[0]] * 4, rel=1e-9)


@pytest.mark.parametrize("backwards", [False, True])
def test_the_contact_ends_where_the_skins_part_between_a_walls_ends(backwards):
    """Equations: one skin is a single wall, the other rises from it, comes back and runs on beside it. The skins touch
    from the base to where they first part, as in ``test_the_skins_of_a_blunt_edge_touch_from_its_base``."""
    rise = 0.1
    base = 0.6 * T
    x = np.array([0.0, 0.08, 0.16, 0.4])
    upper = [(-a, b) for a, b in zip(x, base + rise * np.array([0.0, 0.08, 0.0, 0.0]))]
    section = _ring(upper, [(0.0, 0.0), (-0.4, 0.0)], backwards)
    half = 0.5 * np.arctan(rise)
    # the front end is an edge like the other: look at the one at x = 0
    edge = next(e for e in section.touching.edges if section.points[e[0]][0] == 0.0)
    contacts = TouchingSkins((edge,)).contacts(section, laminates())
    want = (T * np.cos(half) - base * np.cos(half)) / (2.0 * np.sin(half))      # the base stands on the lower skin
    assert _length(section, contacts, "a") == pytest.approx(want, rel=0.02)
    assert want < 0.08


def test_a_short_first_wall_does_not_hide_a_blunt_edge():
    """Two skins that close towards the base but for a first wall of a tenth of its height, which leans the other way."""
    base = 0.5 * T
    def skin(side):
        return [(0.0, side * 0.5 * base), (-0.1 * base, side * 0.46 * base), (-0.3, side * (0.5 * base + 0.03))]

    section = _ring(skin(1.0), skin(-1.0))
    assert section.touching.edges == ((1, 6),)
    assert section.touching.contacts(section, laminates())


def test_a_flat_box_whose_skins_touch_all_along_counts_them_once():
    box = {1: (0.0, 0.0), 2: (0.2, 0.0), 3: (0.2, 0.5 * T), 4: (0.0, 0.5 * T)}
    walls = [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]
    edges = blunt_edges(box, walls)
    assert edges == ((1, 4), (2, 3))
    section = MidlineGeometry(box, walls, touching=TouchingSkins(edges))
    assert _length(section, section.touching.contacts(section, laminates()), "a") == pytest.approx(0.2)


def test_a_pressed_skin_touches_where_the_whole_one_would():
    spare = {w.wall_id: 0.5 * T for w in wedge().walls}
    section = wedge(spare=spare)
    contacts = ThinWalledSectionAnalysis(section, laminates())._contacts
    assert _length(section, contacts, "a") == pytest.approx(T / np.tan(SLOPE), rel=1e-6)


def test_the_flow_crosses_in_the_length_of_the_plane_problem():
    """Numerics: a strip free on one half of its face and held on the other passes its shear flow over as if it
    ended ``CROSSING`` thicknesses past the change. Finite differences on 20 and 40 cells through the
    thickness, extrapolated (the error falls with the cell), against ``2 ln 2 / pi``: 0.5 %."""
    import scipy.sparse as sp
    from scipy.sparse.linalg import spsolve

    def extra(cells):
        ahead, m = 3, 6 * cells + 1
        line = lambda k: sp.diags([np.r_[1.0, 2.0 * np.ones(k - 2), 1.0], -np.ones(k - 1), -np.ones(k - 1)], [0, 1, -1])  # noqa: E731
        across, along = np.r_[0.5, np.ones(cells - 1), 0.5], np.r_[0.5, np.ones(m - 2), 0.5]
        A = (sp.kron(line(m), sp.diags(across)) + sp.kron(sp.diags(along), line(cells + 1))).tocsr()
        b = np.zeros(A.shape[0])
        b[:cells + 1] = across / cells
        free = np.setdiff1d(np.arange(len(b)), np.arange(ahead * cells, m) * (cells + 1))
        w = np.zeros(len(b))
        w[free] = spsolve(A[free][:, free].tocsc(), b[free])
        return across @ w[:cells + 1] / cells - ahead

    coarse, fine = extra(20), extra(40)
    assert 2.0 * fine - coarse == pytest.approx(CROSSING, rel=5e-3)


def test_the_cell_ends_where_the_flow_has_crossed():
    """Equations: Bredt's formula for the cell in front of the contact, its shear flow turning
    ``CROSSING T`` past where the skins first touch. The contact is made long against ``T`` (it holds the
    aft third of the wedge). The skins that are held together twist as one plate, which adds
    ``2 G T d^2`` per length a distance ``d`` apart, as the parallel axis term of ``4 D_66``. 0.5 %."""
    lam = laminates()
    reach = CHORD / np.cos(SLOPE) / 3.0
    spare = {w.wall_id: reach * np.tan(SLOPE) - 0.5 * T for w in wedge().walls}
    side = CHORD / np.cos(SLOPE) - reach + CROSSING * T
    back = (reach - CROSSING * T) * np.sin(SLOPE)                 # half the cell's height at its aft end
    area = side * np.cos(SLOPE) * (HALF + back)
    bredt = 4.0 * area**2 * G * T / (2.0 * side + 2.0 * HALF)
    plate = 2.0 * G * T * (2.0 * np.sin(SLOPE)) ** 2 * reach**3 / 3.0
    total = 2.0 * CHORD / np.cos(SLOPE) + 2.0 * HALF
    an = ThinWalledSectionAnalysis(wedge((30, 30), spare=dict.fromkeys(range(1, 62), spare[1])), lam)
    assert 1.0 / an.flexibility[5, 5] == pytest.approx(bredt + plate + G * T**3 / 3.0 * total, rel=5e-3)
    without = ThinWalledSectionAnalysis(wedge((30, 30), touching=False), lam)
    assert abs(without.flexibility[5, 5] * bredt - 1.0) > 0.05


@pytest.mark.parametrize("options", [{}, {"junctions": "faces"}, {"hoop": "restrained"}, {"n_sub": 2}])
def test_axial_and_bending_stiffness_do_not_change(options):
    """Equations: the line across only shears, so a section symmetric about its chord keeps its axial and bending
    stiffness and its mass, whatever the walls' options."""
    a, b = (ThinWalledSectionAnalysis(wedge(touching=t), laminates(), **options) for t in (True, False))
    Fa, Fb = a.flexibility, b.flexibility
    for i in range(3):
        assert Fa[i, i] == pytest.approx(Fb[i, i], rel=1e-9)
    assert Fa[5, 5] < Fb[5, 5] * (1.0 - 1e-4)
    assert a.mass_properties == b.mass_properties


def test_the_section_does_not_depend_on_its_origin():
    """Equations: moving the axes changes the stiffness by the transfer rule alone."""
    from anisotropic_section_model.thin_walled.section_analysis import translation_matrix

    base = wedge()
    y, z = 0.3, -0.2
    moved = MidlineGeometry({k: p - np.array([y, z]) for k, p in base.points.items()}, base.walls, touching=base.touching)
    P = translation_matrix(y, z)
    K = ThinWalledSectionAnalysis(base, laminates()).stiffness
    Km = ThinWalledSectionAnalysis(moved, laminates()).stiffness
    assert np.allclose(P.T @ Km @ P, K, rtol=0.0, atol=1e-8 * np.abs(K).max())


@pytest.mark.parametrize("junctions", ["points", "faces"])
@pytest.mark.parametrize("off_lines", [False, True])
@pytest.mark.parametrize("n", [(5, 5), (1, 1)])
def test_the_restrained_warping_does_not_depend_on_the_origin(n, junctions, off_lines):
    """Equations: the warping is measured from a plane, whose slope the lines across the skins see as the walls do. Moving
    the axes leaves the section's warping stiffness and its shear stiffness, with laminates off their lines too: 1e-6. A
    line's shear in free twist is its warping's and that of the turn about the shear centre: 1e-12."""
    base, plies = wedge(n), WallLaminate.isotropic(E, NU, T).lcm_plies
    skin = WallLaminate(plies, offset=0.5 * T) if off_lines else WallLaminate(plies)
    other = WallLaminate(plies * 2, offset=T) if off_lines else skin
    lower = 1 + n[0]
    walls = [MidlineWall(w.wall_id, w.start, w.end, 1 if w.wall_id <= lower else 2) for w in base.walls]

    def terms(y, z):
        points = {k: p - np.array([y, z]) for k, p in base.points.items()}
        an = ThinWalledSectionAnalysis(MidlineGeometry(points, walls, touching=base.touching), {1: skin, 2: other}, junctions=junctions)
        assert an._contacts
        omega, c = an._torsion_warping
        for g in an._contact_points:
            t, (p, q) = np.array([g.normal[1], -g.normal[0]]), g.position
            turn = p * t[1] - q * t[0] + c[1] * t[1] - c[2] * t[0]
            assert g.Z[1, 5] + g.B_local[1] @ omega[g.dofs] == pytest.approx(an._omega_at(g)[1] + turn, abs=1e-12)
        return np.diag(an.benscoter_stiffness)[6:]

    assert terms(3.0, -2.0) == pytest.approx(terms(0.0, 0.0), rel=1e-6)


@pytest.mark.parametrize("shape", [wedge, lambda: blunt_wedge(0.5 * T)], ids=["sharp", "blunt"])
@pytest.mark.parametrize("kind", ["thickness", "angle"])
def test_the_layup_derivatives_follow_the_contact(kind, shape):
    """Numerics: against the difference of the section with the ply changed, of the stiffness and of Benscoter's
    terms: 1e-5 of the largest term."""
    from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

    glass = card_from_constants(38.6e9, 8.27e9, 4.14e9, 0.26, 4.14e9, 3.063e9, 1800.0)
    lam = WallLaminate([make_ply(glass, 0.002, a) for a in (10.0, 45.0)])
    param = LayupParameter(1, 1, kind, "top") if kind == "thickness" else LayupParameter(1, 1, kind)

    def section(step=0.0):
        return ThinWalledSectionAnalysis(shape(), {1: lam.with_ply_change(1, kind, step, param.fixed_surface)})

    from anisotropic_section_model.thin_walled.layup_sensitivity import _engine_section_derivative

    d = _engine_section_derivative(section(), param, benscoter=True)
    h = 1e-6 if kind == "thickness" else 1e-2
    up, down = section(h), section(-h)
    for got, want in ((d.stiffness, (up.stiffness - down.stiffness) / (2 * h)),
                      (d.benscoter_stiffness, (up.benscoter_stiffness - down.benscoter_stiffness) / (2 * h))):
        assert np.abs(got - want).max() < 1e-5 * np.abs(want).max()
    assert section_derivative(section(), param).frame == "B"


def test_a_curved_beam_tends_to_the_straight_one():
    straight = ThinWalledSectionAnalysis(wedge(), laminates()).stiffness
    curved = ThinWalledSectionAnalysis(wedge(), laminates(), initial_curvature=(1e-7, 0.0, 0.0)).stiffness
    assert np.allclose(curved, straight, rtol=0.0, atol=1e-6 * np.abs(straight).max())


def test_the_gbt_section_twists_as_the_saint_venant_one():
    """Numerics: free warping condensed out, the GBT stiffness gives the torsional stiffness of the section it is
    built on: 1e-6."""
    modes = CrossSectionModes(ThinWalledSectionAnalysis(wedge(), laminates(), hoop="restrained"))
    K = modes.stiffness(0)
    p = modes.n_warping()
    beam, free = np.arange(6), np.arange(6 + p, 6 + 2 * p)
    Kc = K[np.ix_(beam, beam)] - K[np.ix_(beam, free)] @ np.linalg.solve(K[np.ix_(free, free)], K[np.ix_(free, beam)])
    assert np.linalg.inv(Kc)[5, 5] == pytest.approx(modes.analysis.flexibility[5, 5], rel=1e-6)


@pytest.mark.parametrize("pieces", [4, 60])
def test_the_skins_still_touch_when_points_slide_for_a_joint(pieces):
    """A web's end at the skin takes its first pieces where it is finely drawn. ``junctions="faces"`` slides the points
    between those (D6 TW-009) and draws the section again, which must keep the lines across the trailing edge."""
    drawn = wedge((10, 10))
    foot, top = drawn.walls[2].end, drawn.walls[18].start      # opposite points of the skins, a fifth of the chord aft
    a, b = np.array(drawn.points[foot]), np.array(drawn.points[top])
    ids = [foot, *range(100, 99 + pieces), top]
    points = {**drawn.points, **{k: a + (i + 1) / pieces * (b - a) for i, k in enumerate(ids[1:-1])}}
    walls = [*drawn.walls, *(MidlineWall(100 + i, p, q, 1) for i, (p, q) in enumerate(zip(ids, ids[1:])))]
    section = MidlineGeometry(points, walls, touching=drawn.touching)
    an = ThinWalledSectionAnalysis(section, laminates(), junctions="faces")
    slid = any(not np.allclose(an.section.points[k], p) for k, p in section.points.items())
    assert slid == (pieces == 60)                              # four pieces are long enough for the joints
    assert len(an._contacts) == len(ThinWalledSectionAnalysis(section, laminates())._contacts) > 0
    without = ThinWalledSectionAnalysis(MidlineGeometry(points, walls), laminates(), junctions="faces")
    assert an.stiffness[5, 5] > 1.01 * without.stiffness[5, 5]


def test_no_contact_at_a_blunt_corner_and_unknown_points_are_refused():
    box = {1: (0.0, 0.0), 2: (0.2, 0.0), 3: (0.2, 0.1), 4: (0.0, 0.1)}
    walls = [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]
    assert sharp_edges(box, walls) == ()
    an = ThinWalledSectionAnalysis(MidlineGeometry(box, walls, touching=TouchingSkins((1, 2))), laminates())
    assert an._contacts == []
    with pytest.raises(ValueError, match="unknown points"):
        MidlineGeometry(box, walls, touching=TouchingSkins((9,)))


@pytest.mark.parametrize("axis", [0, 1])
def test_a_uniform_beam_seen_on_a_slope_keeps_its_stresses(axis):
    """Equations: every point follows one slope, so this is a uniform beam on axes turned by it. The shear flows are those of the turned
    section under the turned forces, to second order in the slope."""
    c, an = 0.02, ThinWalledSectionAnalysis(wedge(), laminates())
    tapered = TaperedWalls(an, {p: c * np.eye(2)[axis] for p in an.section.points})
    turn, forces = np.eye(3), np.zeros((6, 6))
    turn[0, 1 + axis], turn[1 + axis, 0] = c, -c
    forces[np.ix_([0, 3, 4], [0, 3, 4])] = forces[np.ix_([5, 1, 2], [5, 1, 2])] = turn
    got, want = [], []
    for w in an.section.walls:
        for u in (0.1, 0.5, 0.9):
            s, K = u * an.section.length(w), an._full_laws[w.laminate_id]
            x = c * (an.section.points[w.start] + s * an.section.tangent(w))[axis]       # where the turned section cuts the beam's axis
            plain = K @ np.column_stack([an.law_strains_at(w.wall_id, s, f) for f in np.eye(6)])
            got.append((K @ tapered.strains_and_rates(w.wall_id, s)[0])[2])
            want.append((plain @ forces @ (np.eye(6) + x * T_RATE))[2])
    assert np.all(np.abs(np.subtract(got, want)) < c**2 * np.abs(want).max(axis=0) + 2e-4)
