"""Foam in the cells of a thin-walled section under pressure (R2 section 3.22), against closed forms and the 2D section."""

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, Ply, create_default_library

from anisotropic_section_model import ThinWalledSection, Wall
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionLoads, SolidMaterial, SolidSectionAnalysis, structured_mesh
from anisotropic_section_model.solid.structured import Patch
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.foam_fill import _cells, _edge, _edge_stiffness, _pieces
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

E, NU, P = 70e9, 0.3, 1e5
ALU = card_from_constants(E, E, E / 2 / (1 + NU), NU, E / 2 / (1 + NU), E / 2 / (1 + NU), 2700.0)
GLASS = create_default_library().get("E-glass/epoxy")
FOAM = SolidMaterial.isotropic(E=60e6, nu=0.3, rho=100.0)


def _box(t=0.008, a=0.4, b=0.2, n_sub=1):
    """An aluminium box, ``a`` x ``b`` outside, with a web off its middle."""
    y, z, w = (a - t) / 2, (b - t) / 2, 0.05
    points = {1: (-y, -z), 2: (w, -z), 3: (y, -z), 4: (y, z), 5: (w, z), 6: (-y, z)}
    ends = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5)]
    g = MidlineGeometry(points, [MidlineWall(k, i, j, 1) for k, (i, j) in enumerate(ends, start=1)])
    return ThinWalledSectionAnalysis(g, {1: WallLaminate([make_ply(ALU, t, 0.0)])}, n_sub=n_sub)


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


def _filled_mesh(t=0.008, a=0.4, b=0.2, w=0.05):
    """The box of ``_box`` with its two cells full, in 2D."""
    ys = [np.linspace(-a / 2, -a / 2 + t, 3), None, np.linspace(w - t / 2, w + t / 2, 3), None, np.linspace(a / 2 - t, a / 2, 3)]
    grade = lambda p, q, n: p + (q - p) * 0.5 * (1 - np.cos(np.pi * np.arange(n + 1) / n))  # noqa: E731
    ys[1], ys[3] = grade(ys[0][-1], ys[2][0], 16), grade(ys[2][-1], ys[4][0], 12)
    zs = [np.linspace(-b / 2, -b / 2 + t, 3), grade(-b / 2 + t, b / 2 - t, 14), np.linspace(b / 2 - t, b / 2, 3)]
    patches = []
    for j, z in enumerate(zs):
        for i, y in enumerate(ys):
            m = 2 if j == 1 and i in (1, 3) else 1
            at = lambda u, v, y=y, z=z: (np.interp(u * (len(y) - 1), range(len(y)), y),  # noqa: E731
                                         np.interp(v * (len(z) - 1), range(len(z)), z))
            patches.append(Patch(at, len(y) - 1, len(z) - 1, lambda u, v, m=m: (m, 0.0, 0.0)))
    return structured_mesh(patches, {1: SolidMaterial.isotropic(E=E, nu=NU, rho=1.0), 2: FOAM}, kind="Q8")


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


def test_the_answer_does_not_depend_on_the_elements():
    """numerics: walls drawn in one element are split round the foam."""
    a, b = (_box(n_sub=n).pressure(P, FOAM) for n in (1, 16))
    size = max(abs(a.law_strains_at(5, s)[4]) for s in np.linspace(0, 0.24, 13))
    for s in np.linspace(0.0, 0.24, 13):
        assert a.law_strains_at(5, s)[4] == pytest.approx(b.law_strains_at(5, s)[4], abs=0.03 * size)


def test_soft_foam_goes_to_the_hollow_section():
    an = _box()
    soft, hollow = an.pressure(P, SolidMaterial.isotropic(E=1.0, nu=0.3, rho=1.0)), an.pressure(P)
    for s in (0.0, 0.1, 0.2):
        np.testing.assert_allclose(soft.law_strains_at(5, s), hollow.law_strains_at(5, s), rtol=1e-5, atol=1e-10)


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
