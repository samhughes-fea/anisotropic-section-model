"""Foam in the cells of a thin-walled section under pressure (R2 section 3.22), against closed forms and the 2D section."""

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, Ply, create_default_library

from anisotropic_section_model import ThinWalledSection, Wall
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionLoads, SolidMaterial, SolidSectionAnalysis, structured_mesh
from anisotropic_section_model.solid.structured import Patch
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.foam_fill import (_cells, _edge, _edge_movement, _edge_stiffness, _free_contraction, _pieces,
                                                             edge_stress)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

E, NU, P = 70e9, 0.3, 1e5
ALU = card_from_constants(E, E, E / 2 / (1 + NU), NU, E / 2 / (1 + NU), E / 2 / (1 + NU), 2700.0)
GLASS = create_default_library().get("E-glass/epoxy")
FOAM = SolidMaterial.isotropic(E=60e6, nu=0.3, rho=100.0)


def _box(t=0.008, a=0.4, b=0.2, n_sub=1, t_web=None, beside=()):
    """An aluminium box, ``a`` x ``b`` outside, with a web off its middle, of ``t_web`` if given. The top wall may be drawn with
    more points, ``beside`` the web's middle."""
    y, z, w = (a - t) / 2, (b - t) / 2, 0.05
    points = {1: (-y, -z), 2: (w, -z), 3: (y, -z), 4: (y, z), 5: (w, z), 6: (-y, z)}
    ends = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5)]
    if beside:                                                    # wall 5 keeps its far end, the new ones follow the web
        points |= {10 + i: (w - d, z) for i, d in enumerate(sorted(beside))}
        chain = [5, *(10 + i for i in range(len(beside)))]
        ends[4] = (chain[-1], 6)
        ends += list(zip(chain, chain[1:]))
    g = MidlineGeometry(points, [MidlineWall(k, i, j, 2 if k == 7 else 1) for k, (i, j) in enumerate(ends, start=1)])
    laminates = {1: WallLaminate([make_ply(ALU, t, 0.0)]), 2: WallLaminate([make_ply(ALU, t_web or t, 0.0)])}
    return ThinWalledSectionAnalysis(g, laminates, n_sub=n_sub)


def _tail(n_sub=1):
    """The rear cell of a made-up blade: skins that meet at a sharp trailing edge, thicker than the gap there."""
    y = np.linspace(0.0, 0.5, 7)
    half = 0.08 * (1.0 - y / 0.5) ** 1.2 + 0.0005
    points = {i: (y[i], half[i]) for i in range(7)} | {10 + i: (y[i], -half[i]) for i in range(7)}
    ends = [(i, i + 1) for i in range(6)] + [(10 + i, 11 + i) for i in range(6)] + [(10, 0), (16, 6)]
    g = MidlineGeometry(points, [MidlineWall(k, i, j, 1) for k, (i, j) in enumerate(ends)])
    return ThinWalledSectionAnalysis(g, {1: WallLaminate([make_ply(ALU, 0.006, 0.0)])}, n_sub=n_sub)


@pytest.mark.parametrize("make", [_box, _tail])
def test_uniform_strain_of_the_foam_has_its_exact_energy(make):
    """equations: the edge's stiffness on the strains of a body in plane strain, for a box and a sharp cell."""
    an = make()
    nu, m = FOAM.nu12, FOAM.E1
    stiff, shear = m * (1 - nu) / (1 + nu) / (1 - 2 * nu), m / 2 / (1 + nu)
    for cell in _cells(an.section):
        walls, corners = _edge(an, cell)
        A, B, _ = _pieces(corners)
        y, z = 0.5 * (A + B).T
        area = 0.5 * abs(np.sum(A[:, 0] * B[:, 1] - B[:, 0] * A[:, 1]))
        S = _edge_stiffness(A, B, m, nu)
        for u, k in (((y, 0 * y), stiff), ((0 * y, z), stiff), ((z, 0 * y), shear), ((1 + z, 2 - y), 0.0)):
            u = np.column_stack(u).ravel()
            assert u @ S @ u / area == pytest.approx(k, rel=0.01, abs=1e-6 * stiff)


def test_ring_shares_the_pressure_with_its_foam():
    """equations: a round tube full of foam, whose hoop force and foam pressure are known."""
    n, R, t = 48, 0.2, 0.004
    points = {i: (R * np.cos(2 * np.pi * i / n), R * np.sin(2 * np.pi * i / n)) for i in range(n)}
    g = MidlineGeometry(points, [MidlineWall(i, i, (i + 1) % n, 1) for i in range(n)])
    an = ThinWalledSectionAnalysis(g, {1: WallLaminate([make_ply(ALU, t, 0.0)])})
    foam = SolidMaterial.isotropic(E=2e9, nu=0.3, rho=1.0)        # stiff enough to take half of it
    r = an.pressure(P, foam)
    hoop = np.mean([r.law_strains_at(k, 0.5 * g.length(g.wall(k)))[1] for k in range(n)])
    axial = r.strain_offset[0]
    # hoop strain e of the wall at the axial strain a: p R = N + R q, N = A11 (e + nu a),
    # and the foam's edge, at R - t/2, takes q = (e_f + nu_f a) E_f / ((1 + nu_f) (1 - 2 nu_f))
    A11 = E * t / (1 - NU**2)
    e = -hoop
    foam_share = 2e9 / (1.3 * 0.4) * (e * R / (R - t / 2) - 0.3 * axial) * (R - t / 2) / R
    wall_share = A11 * (e - NU * axial) / R
    assert foam_share / P > 0.4
    assert foam_share + wall_share == pytest.approx(P, rel=0.01)


def _filled_mesh(t=0.008, a=0.4, b=0.2, w=0.05, t_web=None, foam=FOAM):
    """The box of ``_box`` with its two cells full, in 2D."""
    f = (t_web or t) / 2
    ys = [np.linspace(-a / 2, -a / 2 + t, 3), None, np.linspace(w - f, w + f, 3 if t_web is None else 7), None, np.linspace(a / 2 - t, a / 2, 3)]
    grade = lambda p, q, n: p + (q - p) * 0.5 * (1 - np.cos(np.pi * np.arange(n + 1) / n))  # noqa: E731
    ys[1], ys[3] = grade(ys[0][-1], ys[2][0], 16), grade(ys[2][-1], ys[4][0], 12)
    zs = [np.linspace(-b / 2, -b / 2 + t, 3), grade(-b / 2 + t, b / 2 - t, 14 if t_web is None else 22), np.linspace(b / 2 - t, b / 2, 3)]
    patches = []
    for j, z in enumerate(zs):
        for i, y in enumerate(ys):
            m = 2 if j == 1 and i in (1, 3) else 1
            at = lambda u, v, y=y, z=z: (np.interp(u * (len(y) - 1), range(len(y)), y),  # noqa: E731
                                         np.interp(v * (len(z) - 1), range(len(z)), z))
            patches.append(Patch(at, len(y) - 1, len(z) - 1, lambda u, v, m=m: (m, 0.0, 0.0)))
    return structured_mesh(patches, {1: SolidMaterial.isotropic(E=E, nu=NU, rho=1.0), 2: foam}, kind="Q8")


@pytest.mark.parametrize("top_only", [False, True])
def test_filled_box_against_the_2d_section(top_only):
    """code to code: hoop bending of the top wall. The hollow box bends more than 3 times as much."""
    an, mesh = _box(), _filled_mesh()
    loads = SectionLoads(SolidSectionAnalysis(mesh))
    edge = lambda y, z: abs(z - 0.1) < 1e-9 or (not top_only and (abs(abs(y) - 0.2) < 1e-9 or abs(z + 0.1) < 1e-9))  # noqa: E731
    ref = loads.response(SectionLoad.pressure(mesh, P, where=edge))
    pressures = {4: P, 5: P} if top_only else P
    r, hollow = an.pressure(pressures, FOAM), an.pressure(pressures)
    np.testing.assert_allclose(r.resultant, ref.resultant, rtol=0.03, atol=1.0)
    k = 1 if top_only else 0
    assert r.strain_offset[k] == pytest.approx(ref.strain_offset[k], rel=0.08)
    # hoop stress at the wall's faces: from the outer row of stresses in 2D, at the middle of the wide cell and beside the web
    top = np.array([(y, z, s[1]) for _, y, z, s in ref.stresses if z > 0.092])
    got, want, bare = [], [], []
    for y0 in np.linspace(-0.17, 0.03, 9):
        near = top[np.abs(top[:, 0] - y0) < 0.012]
        c = np.polynomial.polynomial.polyvander2d(near[:, 0] - y0, near[:, 1] - 0.096, [2, 1])
        fit = np.linalg.lstsq(c * np.array([1, 1e2, 1, 1e2, 1, 1e2]), near[:, 2], rcond=None)[0]
        want.append(-fit[1] * 1e2 * 0.004)                          # bending stress at the face, against the wall's normal
        for out, resp in ((got, r), (bare, hollow)):
            e = resp.law_strains_at(5, 0.05 - y0)
            out.append(E / (1 - NU**2) * (e[4] + NU * e[3]) * 0.004)
    got, want, bare = np.array(got), np.array(want), np.array(bare)
    size = np.abs(want).max()
    assert np.abs(got - want).max() < 0.15 * size
    assert np.abs(bare).max() > 3.0 * size


def _hoop(r, wall, s, t):
    """Membrane and bending hoop stress at the face of an aluminium wall."""
    e = r.law_strains_at(wall, s)
    return E / (1 - NU**2) * (e[1] + NU * e[0]), E / (1 - NU**2) * (e[4] + NU * e[3]) * t / 2


@pytest.mark.parametrize("t, t_web", [(0.004, 0.008), (0.004, 0.024)])
def test_skin_at_the_face_of_a_thick_web_against_the_2d_section(t, t_web):
    """code to code: the skin bends most at the web's face, whatever the web's thickness (D6 TW-018: 17 and 54 % low), and the
    web's foot takes the pressure over its whole width."""
    mesh = _filled_mesh(t=t, t_web=t_web)
    edge = lambda y, z: abs(abs(y) - 0.2) < 1e-9 or abs(abs(z) - 0.1) < 1e-9  # noqa: E731
    ref = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.pressure(mesh, P, where=edge))
    st = np.array([(y, z, s[1], s[2]) for _, y, z, s in ref.stresses])
    r = _box(t=t, t_web=t_web).pressure(P, FOAM)
    skin = st[(st[:, 1] > 0.1 - t) & (st[:, 0] < 0.05 - t_web / 2)]
    for back in (0.0, t, 2 * t):
        y0 = skin[np.argmin(abs(skin[:, 0] - (0.05 - t_web / 2 - back))), 0]
        at = skin[abs(skin[:, 0] - y0) < 1e-9]
        want = -np.polyfit(at[:, 1] - (0.1 - t / 2), at[:, 2], 1)[0] * t / 2
        got = _hoop(r, 5, 0.05 - y0, t)[1]
        assert 0.94 < got / want < 1.15
    web = st[(abs(st[:, 0] - 0.05) < t_web / 2) & (abs(st[:, 1]) < 0.1 - t)]
    z0 = web[np.argmin(abs(web[:, 1] - (0.1 - t - t_web))), 1]
    row = web[abs(web[:, 1] - z0) < 1e-9]
    want = np.tile([5.0, 8.0, 5.0], 6) @ row[np.argsort(row[:, 0]), 3] / 108.0      # Gauss weights of its six elements
    assert _hoop(r, 7, z0 + 0.1 - t / 2, t_web)[0] == pytest.approx(want, rel=0.06)


def test_a_skin_in_short_pieces_over_the_web():
    """numerics: points of the skin inside the web's thickness, as a blade section's are drawn, change nothing."""
    whole, pieces = (_box(t=0.004, t_web=0.024, beside=b).pressure(P, FOAM) for b in ((), (0.004, 0.009, 0.015, 0.03)))
    assert set(pieces._buried) >= {8, 9, 10}                        # 8 and 9 whole, the web's face is in 10
    size = abs(_hoop(whole, 5, 0.012, 0.004)[1])
    for d, wall, s in ((0.0125, 10, 0.0035), (0.02, 11, 0.005), (0.05, 5, 0.02), (0.12, 5, 0.09)):
        assert _hoop(pieces, wall, s, 0.004)[1] == pytest.approx(_hoop(whole, 5, d, 0.004)[1], abs=0.03 * size)


def test_shear_through_the_skin_on_unsplit_walls():
    """equations: the shear stress through a wall is that of its own bending, ``Q = dM/ds``, though the wall is drawn
    in one element and bends over a tenth of it (D6 TW-018)."""
    t, stiff = 0.004, SolidMaterial.isotropic(E=400e6, nu=0.3, rho=1.0)
    D = E * t**3 / 12 / (1 - NU**2)
    one, many = _box(t=t, n_sub=1), _box(t=t, n_sub=16)
    ra, rb = one.pressure(P, stiff), many.pressure(P, stiff)
    moment = lambda s: D * (ra.law_strains_at(5, s)[4] + NU * ra.law_strains_at(5, s)[3])  # noqa: E731
    # at mid-depth, less the mean of the faces, where the foam's own shear acts
    middle = lambda an, r, s: (lambda p: p[1].tau_23 - 0.5 * (p[0].tau_23 + p[2].tau_23))(  # noqa: E731
        SaintVenantRecovery(an).at(5, s, np.zeros(6), pressure=r).plies)
    size = abs(middle(many, rb, 0.0))
    for s in (0.0, 0.004, 0.0065, 0.012, 0.03):
        a = middle(one, ra, s)
        assert a == pytest.approx(middle(many, rb, s), abs=0.05 * size)
        if s > 0.002:
            Q = (moment(s + 1e-5) - moment(s - 1e-5)) / 2e-5
            assert abs(a) == pytest.approx(1.5 * abs(Q) / t, rel=1e-3)


def test_interlaminar_stresses_do_not_depend_on_the_walls_direction():
    """A wall drawn the other way round is the same wall (D6 TW-021): foam on one side of it, or on both."""
    skin, web = ([(GLASS, .002, 45), (GLASS, .003, 10), (GLASS, .001, -45)], [(GLASS, .002, 45), (GLASS, .004, -40)])
    stacks = {i: WallLaminate([make_ply(*p) for p in v]) for i, v in ((1, skin), (2, web))}
    turned = {i: WallLaminate([make_ply(m, t, -a) for m, t, a in v[::-1]]) for i, v in ((1, skin), (2, web))}
    g = _box().section
    back = MidlineGeometry(g.points, [MidlineWall(w.wall_id, w.end, w.start, w.laminate_id) for w in g.walls])
    a, b = (SaintVenantRecovery(ThinWalledSectionAnalysis(*q)) for q in ((g, stacks), (back, turned)))
    ra, rb = (rec.analysis.pressure(P, FOAM) for rec in (a, b))
    for k in (4, 5, 6, 7):
        L = g.length(g.wall(k))
        for s in (0.1 * L, 0.3 * L, 0.45 * L):              # not where two elements meet: each way takes its own
            p, q = a.at(k, s, np.zeros(6), pressure=ra).plies, b.at(k, L - s, np.zeros(6), pressure=rb).plies[::-1]
            assert [x.sigma_nn for x in p] == pytest.approx([x.sigma_nn for x in q], abs=1e-6 * P)
            assert [x.tau_sn for x in p] == pytest.approx([x.tau_sn for x in q], abs=1e-6 * P)


def test_stress_across_the_walls_against_the_2d_section():
    """code to code: ``sigma_nn`` on both faces of a web between two filled cells, and what the skin hands on to the foam."""
    t, t_web = 0.004, 0.024
    mesh = _filled_mesh(t=t, t_web=t_web)
    edge = lambda y, z: abs(abs(y) - 0.2) < 1e-9 or abs(abs(z) - 0.1) < 1e-9  # noqa: E731
    ref = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.pressure(mesh, P, where=edge))
    st = np.array([(y, z, *s) for _, y, z, s in ref.stresses])
    an = _box(t=t, t_web=t_web)
    rec, r = SaintVenantRecovery(an), an.pressure(P, FOAM)

    def near(y, z, dy, dz, column):
        return st[(np.abs(st[:, 0] - y) < dy) & (np.abs(st[:, 1] - z) < dz), column].mean()

    n = an.section.normal(an.section.wall(7))[0]
    for z in (-0.06, 0.0, 0.03):
        plies = rec.at(7, z + 0.098, np.zeros(6), pressure=r).plies
        for p in (plies[0], plies[-1]):
            assert p.sigma_nn == pytest.approx(near(0.05 + n * p.n, z, 0.0045, 0.006, 3), abs=0.03 * P)
    n = an.section.normal(an.section.wall(5))[1]
    for y in (-0.12, -0.07):
        plies = rec.at(5, 0.05 - y, np.zeros(6), pressure=r).plies
        inner = min((plies[0], plies[-1]), key=lambda p: n * p.n)
        assert max(plies, key=lambda p: n * p.n).sigma_nn == pytest.approx(-P)
        assert inner.sigma_nn == pytest.approx(near(y, 0.0948, 0.012, 0.0012, 4), abs=0.04 * P)      # in the foam beside it


def test_stresses_in_the_foam():
    """code to code: against the 2D section along the skins' and web's inner faces, half a wall thickness clear of the corners; and
    equations: the foam is in balance, and a free stretch of the beam alone puts only an axial stress in it."""
    t, t_web = 0.004, 0.024
    mesh = _filled_mesh(t=t, t_web=t_web)
    edge = lambda y, z: abs(abs(y) - 0.2) < 1e-9 or abs(abs(z) - 0.1) < 1e-9  # noqa: E731
    ref = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.pressure(mesh, P, where=edge))
    st = np.array([(y, z, *s) for _, y, z, s in ref.stresses])
    r = _box(t=t, t_web=t_web).pressure(P, FOAM)
    cells = r.fill_stresses()
    assert len(cells) == 2
    for c in cells:
        (y0, z0), (y1, z1) = c.position.min(axis=0), c.position.max(axis=0)
        inside = st[(st[:, 0] > y0) & (st[:, 0] < y1) & (st[:, 1] > z0) & (st[:, 1] < z1)]
        clear = np.hypot(np.minimum(inside[:, 0] - y0, y1 - inside[:, 0]), np.minimum(inside[:, 1] - z0, z1 - inside[:, 1])) > t / 2
        want, got = inside[clear, 2:], c.stress[c.to_corner > t / 2]
        assert got[:, :3].min() == pytest.approx(want[:, :3].min(), rel=0.02)
        assert 0.85 < np.abs(got[:, 3]).max() / np.abs(want[:, 3]).max() < 1.05
        for part in (0.3, 0.5):                                   # points on the top skin
            j = np.argmin(np.hypot(c.position[:, 0] - (y0 + part * (y1 - y0)), c.position[:, 1] - z1))
            k = np.argmin(np.hypot(inside[:, 0] - c.position[j, 0], inside[:, 1] - z1))
            np.testing.assert_allclose(c.stress[j], inside[k, 2:], atol=0.03 * P)
        normal, shear = c.traction()
        top = c.normal[:, 1] > 0.99
        np.testing.assert_allclose(normal[top], c.stress[top, 2], rtol=1e-9)
        np.testing.assert_allclose(shear[top], np.abs(c.stress[top, 3]), rtol=1e-9)
    # stretched along the beam with its free contraction
    an, c = r._solved, r._cells[0]
    A, B, _ = _pieces(c.corners, c.length)
    psi = np.array([1e-3, 2e-3, -3e-3, 0.0, 0.0, 0.0])
    free = _free_contraction(0.5 * (A + B), FOAM.nu12) @ psi
    w = np.linalg.lstsq(_edge_movement(an, c, 0.5 * (A + B), _pieces(c.corners, c.length)[2])[:, :-6], free, rcond=None)[0]
    s = edge_stress(an, c, w, psi)
    y, z = s.position.T
    axial = FOAM.E1 * (psi[0] + z * psi[1] - y * psi[2])
    clear = s.to_corner > t
    np.testing.assert_allclose(s.stress[clear, 0], axial[clear], rtol=0.02)
    assert np.abs(s.stress[clear, 1:]).max() < 0.02 * np.abs(axial).max()
    with pytest.raises(ValueError, match="foam"):
        _box().pressure(P).fill_stresses()


def test_the_answer_does_not_depend_on_the_elements():
    """numerics: walls drawn in one element are split round the foam."""
    a, b = (_box(n_sub=n).pressure(P, FOAM) for n in (1, 16))
    size = max(abs(a.law_strains_at(5, s)[4]) for s in np.linspace(0, 0.24, 13))
    for s in np.linspace(0.0, 0.24, 13):
        assert a.law_strains_at(5, s)[4] == pytest.approx(b.law_strains_at(5, s)[4], abs=0.03 * size)


def test_soft_foam_goes_to_the_hollow_section():
    """The skin then spans hollow cells between joints that hold it: the bending moment falls by the same ``p s^2 / 2`` between
    its faces, and is no more than on walls that bend up to the web's middle."""
    an = _box()
    soft, hollow = an.pressure(P, SolidMaterial.isotropic(E=1.0, nu=0.3, rho=1.0)), an.pressure(P)
    a, b = (np.array([r.law_strains_at(5, s)[4] for s in (0.02, 0.1, 0.18)]) for r in (soft, hollow))
    assert a @ [1, -2, 1] == pytest.approx(b @ [1, -2, 1], rel=1e-5)
    assert np.abs(a - b).max() < 0.1 * np.abs(b).max()
    # with no joint at the foam's edge it is the hollow section
    n, R = 24, 0.2
    points = {i: (R * np.cos(2 * np.pi * i / n), 0.6 * R * np.sin(2 * np.pi * i / n)) for i in range(n)}
    g = MidlineGeometry(points, [MidlineWall(i, i, (i + 1) % n, 1) for i in range(n)])
    an = ThinWalledSectionAnalysis(g, {1: WallLaminate([make_ply(ALU, 0.004, 0.0)])})
    soft, hollow = an.pressure(P, SolidMaterial.isotropic(E=1.0, nu=0.3, rho=1.0)), an.pressure(P)
    for k in (0, 5, 11):
        np.testing.assert_allclose(soft.law_strains_at(k, 0.01), hollow.law_strains_at(k, 0.01), rtol=1e-5, atol=1e-10)


def test_a_sharp_cell_takes_foam():
    an = _tail()
    cell = _cells(an.section)[0]
    walls, _ = _edge(an, cell)
    assert 13 not in walls and 12 in walls                          # the skins leave no room at the trailing edge
    filled, hollow = an.pressure(P, FOAM), an.pressure(P)
    size = [max(abs(r.law_strains_at(k, 0.02)[4]) for k in range(6)) for r in (filled, hollow)]
    assert size[0] < 0.5 * size[1]


def test_choice_of_cells_and_materials():
    an = _box()
    both, right = an.pressure(P, FOAM), an.pressure(P, {(0.12, 0.0): FOAM})
    also = an.pressure(P, {(-0.1, 0.0): FOAM, (0.12, 0.0): FOAM})
    at = lambda r, k: r.law_strains_at(k, 0.12)[4]  # noqa: E731
    assert at(also, 5) == pytest.approx(at(both, 5), rel=1e-9)
    assert abs(at(right, 5)) > 3.0 * abs(at(both, 5))
    with pytest.raises(ValueError, match="no closed cell"):
        an.pressure(P, {(5.0, 0.0): FOAM})
    with pytest.raises(ValueError, match="two fills"):
        an.pressure(P, {(-0.1, 0.0): FOAM, (-0.12, 0.0): FOAM})
    with pytest.raises(ValueError, match="isotropic"):
        an.pressure(P, SolidMaterial.from_ply(GLASS))
    with pytest.raises(TypeError, match="SolidMaterial"):
        an.pressure(P, 60e6)
    strip = MidlineGeometry({1: (0.0, 0.0), 2: (0.1, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    with pytest.raises(ValueError, match="no closed cell to fill"):
        ThinWalledSectionAnalysis(strip, an.laminates).pressure({1: P}, FOAM)


def test_public_section_and_strength_check():
    """In B, and through the ply check: the same section as the engine's, with less than half the exposure of a hollow one."""
    lam = Laminate([Ply(GLASS, 0.002, 0), Ply(GLASS, 0.002, 45), Ply(GLASS, 0.002, -45), Ply(GLASS, 0.002, 0)])
    s = ThinWalledSection([(-0.1, -0.2), (0.1, -0.2), (0.1, 0.05), (0.1, 0.2), (-0.1, 0.2), (-0.1, 0.05)],
                          [Wall(0, 1, lam), Wall(1, 2, lam), Wall(2, 3, lam), Wall(3, 4, lam), Wall(4, 5, lam), Wall(5, 0, lam),
                           Wall(2, 5, lam)])
    full, front = s.pressure(P, fill=FOAM), s.pressure(P, fill={(0.0, -0.1): FOAM, (0.0, 0.1): FOAM})
    np.testing.assert_allclose(full.strain_offset, front.strain_offset, rtol=1e-9, atol=1e-15)
    check = SectionStrength.from_thin_walled(s, loads={"foam": full, "hollow": s.pressure(P)})
    foam, hollow = (check.evaluate(None, loads={k: 1.0}).critical().exposure for k in ("foam", "hollow"))
    assert foam < 0.5 * hollow


def test_foam_drawn_as_strips_carries_its_shear_under_section_forces():
    """code to code (D6 TW-019): shear flows of a filled box under a shear force and a torque, and its stiffness in both. The
    foam's strips run from skin to skin, as thick as they are apart. Without them the walls take the foam's share."""
    m, G = 500e6, 500e6 / 2.6
    foam, t, w = SolidMaterial.isotropic(E=m, nu=0.3, rho=1.0), 0.008, 0.05
    y, z = 0.196, 0.096
    left, right = np.linspace(-y, w, 9), np.linspace(w, y, 7)
    x = np.concatenate([left, right[1:]])
    n = len(x)
    points = {i: (v, -z) for i, v in enumerate(x)} | {n + i: (v, z) for i, v in enumerate(x)}
    ends = [(i, i + 1, 1) for i in range(n - 1)] + [(n + i, n + i + 1, 1) for i in range(n - 1)] + [(0, n, 1), (n - 1, 2 * n - 1, 1), (8, n + 8, 1)]
    skin = {1: WallLaminate([make_ply(ALU, t, 0.0)])}
    # odd nodes are in the middle of strips that fill the cell
    strips = [(i, n + i, 10 + i) for i in range(1, n - 1, 2)]
    core = {10 + i: WallLaminate([make_ply(card_from_constants(m, m, G, 0.3, G, G, 1.0, "foam"), x[i + 1] - x[i - 1], 0.0)]) for i, _, _ in strips}
    make = lambda e: MidlineGeometry(points, [MidlineWall(k, *v) for k, v in enumerate(e)])  # noqa: E731
    walls = {"hollow": ThinWalledSectionAnalysis(make(ends), skin), "strips": ThinWalledSectionAnalysis(make(ends + strips), skin | core)}
    solid = SolidSectionAnalysis(_filled_mesh(foam=foam))
    a = walls["hollow"].section
    for i, hollow in ((4, 0.1), (5, 0.04)):                       # a shear force, a torque; what the walls are off by without the foam
        F = np.eye(6)[i] * 1e4
        off = {k: np.linalg.inv(b.stiffness)[i, i] / solid.flexibility[i, i] - 1.0 for k, b in walls.items()}
        assert abs(off["strips"]) < 0.03 < hollow < abs(off["hollow"])
        st = [(p, q.weight) for p, q in zip(solid.point_stresses(F), solid._points)]
        flows = []
        for k in (8, n - 3, 2 * n - 2, 2 * n):                    # the bottom wall by the web and far from it, the left wall, the web
            wall = a.wall(k)
            (y0, z0), L = a.points[wall.start], a.length(wall)
            if abs(a.tangent(wall)[1]) > 0.5:
                mine = [(p.stress[4], v) for p, v in st if abs(p.y - y0) < t / 2 and abs(p.z) < 0.05]
            else:
                mine = [(p.stress[5], v) for p, v in st if abs(p.z - z0) < t / 2 and y0 < p.y < y0 + L]
            two = t * sum(q * v for q, v in mine) / sum(v for _, v in mine)
            flows.append([two] + [np.mean([(b._full_laws[1] @ b.law_strains_at(k, u * L, F))[2] for u in (0.3, 0.5, 0.7)])
                                  for b in walls.values()])
        two, without, strips = np.array(flows).T / np.abs(flows).max(axis=0)[0]
        assert np.abs(strips - two).max() < 0.05
        assert np.abs(without - two).max() > hollow
