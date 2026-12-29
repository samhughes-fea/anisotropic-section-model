"""Shear flow that crosses between two skins that touch (``thin_walled.skin_contact``, TW-011).

A wedge of two straight skins closed at the front by a wall: everything about where its skins touch is
known in closed form. The check against the solid section is in
``test_trailing_edge_thin_vs_solid.py``.
"""

from __future__ import annotations

import numpy as np
import pytest
from laminate_constitutive_model import Laminate

from anisotropic_section_model import ThinWalledSection
from anisotropic_section_model.solid import SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import CrossSectionModes, MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis, section_derivative
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter
from anisotropic_section_model.thin_walled.skin_contact import CROSSING, TouchingSkins, blunt_edges, sharp_edges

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


def test_no_contact_at_a_blunt_corner_and_unknown_points_are_refused():
    box = {1: (0.0, 0.0), 2: (0.2, 0.0), 3: (0.2, 0.1), 4: (0.0, 0.1)}
    walls = [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]
    assert sharp_edges(box, walls) == ()
    an = ThinWalledSectionAnalysis(MidlineGeometry(box, walls, touching=TouchingSkins((1, 2))), laminates())
    assert an._contacts == []
    with pytest.raises(ValueError, match="unknown points"):
        MidlineGeometry(box, walls, touching=TouchingSkins((9,)))


# --------------------------------------------------------------------------- shear-deformable walls
def wall_mesh(touching=True, elements_along=1, order=4, section=None, **options):
    return WallMesh.from_thin_walled(section or wedge(touching=touching), laminates(), elements_along=elements_along,
                                     order=order, **options)


@pytest.mark.parametrize("rates", [None, (0.3, 0.0, 0.0), (0.0, 0.4, 0.0), (0.3, 0.2, -0.5)])
@pytest.mark.parametrize("taper", [False, True])
def test_the_line_between_shear_deformable_walls_reads_a_linear_field_exactly(rates, taper):
    """Equations: a displacement field linear across the section strains the line as it strains the solid at
    the line's middle, on a curved, twisted and tapered beam too: round-off."""
    from anisotropic_section_model.solid.section_analysis import _curved, _operators

    mesh, rng = wall_mesh(elements_along=2), np.random.default_rng(1)
    A, c, strain = rng.normal(size=(3, 2)), rng.normal(size=3), rng.normal(size=6)
    field = np.empty((len(mesh.nodes), 3))
    field[0::2], field[1::2] = mesh.nodes[0::2] @ A.T + c, mesh.nodes[1::2] @ A.T
    g = field.ravel()
    M = rng.normal(size=(2, 2)) * 0.1                       # how the section's points move along the beam
    points = mesh.corner_points(rates, mesh.nodes @ M.T if taper else None)
    assert len(points) == len(mesh.contacts) > 0
    for p in points:
        t = np.linalg.eigh(p.C[4:, 4:])[1][:, 1]            # the line's direction, on (gamma_xz, gamma_xy)
        N, dN = np.array([1.0 - p.y - p.z, p.y, p.z]), np.array([[-1.0, 1.0, 0.0], [-1.0, 0.0, 1.0]])
        corners = np.concatenate([c, c + A[:, 0], c + A[:, 1]])
        (Z, B, Nx), sg = _operators(p.y, p.z, N, dN), 1.0
        if rates is not None:
            Z, B, Nx, sg = _curved(p.y, p.z, N, dN, Z, B, Nx, rates)[:4]
        want = Z @ strain + B @ corners + Nx @ (2.0 * corners)
        if taper:
            drift = A @ (M @ [p.y, p.z]) / sg
            want[[4, 5]] -= drift[[2, 1]]
        got = p.Z @ strain + p.B @ g[p.dofs] + p.Nx @ (2.0 * g[p.dofs])
        assert t @ got[4:] == pytest.approx(t @ want[4:], abs=1e-10)


@pytest.mark.parametrize("base", [0.0, 0.3 * T], ids=["sharp", "blunt"])
def test_shear_deformable_walls_close_to_the_stiffness_of_thin_ones(base):
    """Numerics: the two engines on one thin wedge, 0.1 % in ``GJ`` once the walls are short beside where the skins
    touch (5 mm against 20 mm; measured 0.02 %, and 0.01 % with 2.5 mm walls behind a blunt base, where 5 mm gave
    0.14 %). Walls five times longer than that read ``GJ`` 0.8 % high in both."""
    section = blunt_wedge(base, (40, 40)) if base else wedge((20, 20))
    thin = ThinWalledSectionAnalysis(section, laminates()).flexibility[5, 5]
    fine = SolidSectionAnalysis(wall_mesh(section=section)).flexibility[5, 5]
    assert fine == pytest.approx(thin, rel=1e-3)
    if base:
        return
    assert SolidSectionAnalysis(wall_mesh(touching=False)).flexibility[5, 5] > fine * 1.02
    for other in (wall_mesh(), wall_mesh(order=3), wall_mesh(elements_along=3), wall_mesh(corners="straining", junctions="faces")):
        assert fine * 0.99 < SolidSectionAnalysis(other).flexibility[5, 5] < fine * 1.001


def test_a_uniformly_heated_section_stays_free_of_stress():
    """Equations: an isotropic section that is heated evenly only grows, touching skins included."""
    from laminate_constitutive_model import HygrothermalState

    from anisotropic_section_model.solid import SolidMaterial

    alpha = 23e-6
    mesh = wall_mesh(corners="straining")
    mesh = mesh._with(materials={k: SolidMaterial.isotropic(E, NU, 2700.0, alpha) for k in mesh.materials})
    r = SolidSectionAnalysis(mesh).hygrothermal(HygrothermalState(delta_temperature=100.0))
    assert np.abs(r.free_strains - 100.0 * alpha * np.eye(6)[0]).max() < 1e-6 * 100.0 * alpha


def test_the_layup_derivative_of_shear_deformable_walls_follows_the_contact():
    """Numerics: against the difference of sections built again: 1e-4 of the largest term."""
    from anisotropic_section_model.solid.layup_sensitivity import _engine_solid_section_derivative

    param, h = LayupParameter(1, 0, "thickness"), 1e-6
    got = _engine_solid_section_derivative(SolidSectionAnalysis(wall_mesh()), param).stiffness
    up, down = (SolidSectionAnalysis(WallMesh.from_thin_walled(wedge(), laminates(param=param, step=x))).stiffness for x in (h, -h))
    want = (up - down) / (2.0 * h)
    assert np.abs(got - want).max() < 1e-4 * np.abs(want).max()


# --------------------------------------------------------------------------- walls given one by one
def by_hand(offset=0.0, inward=False, base=0.0, **options):
    """The wedge as a ``ThinWalledSection``, drawn with its normals out or in."""
    lam = laminates()[1]
    flip = -1.0 if inward else 1.0
    lam = Laminate(lam.lcm_plies, offset=flip * offset)
    g = blunt_wedge(base, (10, 10)) if base else wedge((10, 10))
    order = {k: i for i, k in enumerate(g.points)}
    P = np.array([g.points[k][::-1] for k in g.points])
    walls = [(order[w.end], order[w.start], lam) if inward else (order[w.start], order[w.end], lam) for w in g.walls]
    return ThinWalledSection(P, walls, **options)


@pytest.mark.parametrize("base", [0.0, 0.3 * T], ids=["sharp", "blunt"])
def test_walls_given_one_by_one_warn_where_their_skins_touch(base):
    with pytest.warns(UserWarning, match="the two skins touch near the edge at"):
        without = by_hand(base=base)
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        same, found = by_hand(base=base, touching="omit"), by_hand(base=base, touching="find")
        plate = Laminate(laminates()[1].lcm_plies)
        square = ThinWalledSection([(0, 0), (1, 0), (1, 1), (0, 1)], [(i, (i + 1) % 4, plate) for i in range(4)])
    assert same.GJ == without.GJ < found.GJ and square.n_cells == 1
    drawn = blunt_wedge(base, (10, 10)) if base else wedge((10, 10))
    want = ThinWalledSectionAnalysis(drawn, laminates()).flexibility[5, 5]
    assert 1.0 / found.GJ_free == pytest.approx(want, rel=1e-9)
    with pytest.raises(ValueError, match="touching must be"):
        by_hand(touching="yes")


@pytest.mark.parametrize("base", [0.0, 0.3 * T], ids=["sharp", "blunt"])
@pytest.mark.parametrize("offset", [0.0, 0.001, -0.001])
def test_which_way_a_wall_is_drawn_does_not_matter(offset, base):
    """Equations: how far a skin reaches inward is read on the side the other skin is on: round-off."""
    out, into = (by_hand(offset, inward, base, touching="find") for inward in (False, True))
    assert out.GJ_free == pytest.approx(into.GJ_free, rel=1e-9)


@pytest.mark.parametrize("ahead", [0.2, -0.2])
def test_the_drawing_direction_does_not_matter_at_a_leaning_base(ahead):
    """Equations: the same, with a laminate off its reference line and a base that leans."""
    contacts = []
    for inward in (False, True):
        lam = {1: WallLaminate(laminates()[1].lcm_plies, offset=-0.001 if inward else 0.001)}
        skins = [[(x - k, side * (0.3 * T + np.tan(np.radians(3.0)) * k)) for k in np.linspace(0.0, 0.3, 7)]
                 for side, x in ((1.0, ahead * T), (-1.0, 0.0))]
        section = _ring(*skins, backwards=inward)
        contacts.append(_length(section, section.touching.contacts(section, lam), "a"))
    assert contacts[0] > 0.0 and contacts[0] == pytest.approx(contacts[1], rel=1e-6)
