"""Wall strains of a thin-walled section on a tapered beam (R9 section 3.10): statics, the choice of lines, the 2D mesh."""

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, Ply, create_default_library

from anisotropic_section_model import ThinWalledSection, Wall, axes
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import (
    MidlineGeometry,
    MidlineWall,
    SaintVenantRecovery,
    TaperedWalls,
    ThinWalledSectionAnalysis,
    WallLaminate,
    wall_slopes,
)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

E, NU = 70e9, 0.3
ALU = card_from_constants(E, E, E / 2 / (1 + NU), NU, E / 2 / (1 + NU), E / 2 / (1 + NU), 2700.0)
GLASS = create_default_library().get("E-glass/epoxy")
FORCES = np.array([5e4, 30e3, 5e3, 2e3, 10e3, 1.5e3])
X, W = np.polynomial.legendre.leggauss(8)


def lam(*plies):
    return WallLaminate([make_ply(m, t, a) for m, t, a in plies])


def section(points, walls):
    """Walls ``(first point, second point, laminate id)``."""
    return MidlineGeometry(points, [MidlineWall(k, *w) for k, w in enumerate(walls, start=1)])


BOX = section({1: (-.2, -.12), 2: (.2, -.06), 3: (.2, .06), 4: (-.2, .12)}, [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2)])
METAL = {1: lam((ALU, .010, 0)), 2: lam((ALU, .003, 0))}
ANGLED = {1: lam((GLASS, .002, 45), (GLASS, .003, 0), (GLASS, .002, 20)), 2: lam((GLASS, .002, 45), (GLASS, .002, -45))}
CELLS = section({1: (-.22, -.1), 2: (.05, -.1), 3: (.2, -.08), 4: (.2, .08), 5: (.05, .1), 6: (-.22, .1)},
                [(1, 2, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 1), (6, 1, 2), (2, 5, 2)])
SKINS = {1: lam((ALU, .004, 0)), 2: lam((ALU, .006, 0))}


def moved(g, slopes, x):
    return MidlineGeometry({p: tuple(np.add(at, x * np.asarray(slopes[p]))) for p, at in g.points.items()}, g.walls)


def slopes_of(g, rate):
    return {p: rate(*at) for p, at in g.points.items()}


def depth(r):
    return lambda y, z: (0.0, -r * z)


def width(r):
    return lambda y, z: (-r * (y + 0.2), 0.0)


def one_side(r):
    return lambda y, z: (0.0, -1.5 * r * z if y < 0 else 0.0)


def along(an, wall):
    """Gauss points and weights along a wall."""
    length = an.section.length(wall)
    return [(0.5 * length * (1 + x), 0.5 * length * w) for x, w in zip(X, W)]


# ---------------------------------------------------------------------------------------------------- statics
def test_no_slope_changes_nothing():
    an = ThinWalledSectionAnalysis(BOX, ANGLED)
    still = {p: (0.0, 0.0) for p in BOX.points}
    a, b = SaintVenantRecovery(an).at(1, 0.13, FORCES), SaintVenantRecovery(an, still).at(1, 0.13, FORCES)
    assert [p.stress_ply for p in a.plies] == [pytest.approx(p.stress_ply, rel=1e-12) for p in b.plies]
    assert [p.tau_13 for p in a.plies] == pytest.approx([p.tau_13 for p in b.plies], rel=1e-9, abs=1e-6)


def test_webs_of_a_box_of_falling_depth_carry_v_less_m_dh_over_h():
    """Every point moves by ``z h'/h``, so the walls' axial forces carry ``M h'/h``, but for
    the share of ``M`` that bends the caps about their own mid-planes, ``(t/h)^2`` of it."""
    g = section({1: (-.2, -.1), 2: (.2, -.1), 3: (.2, .1), 4: (-.2, .1)}, [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2)])
    an, rate = ThinWalledSectionAnalysis(g, METAL), 0.08
    tapered = TaperedWalls(an, slopes_of(g, depth(rate)))
    for M, V in ((40e3, 0.0), (40e3, 10e3), (0.0, 10e3)):
        F = np.array([0.0, M, 0.0, 0.0, V, 0.0])
        webs = sum(w * g.tangent(g.wall(k))[1] * (an._full_laws[2] @ tapered.law_strains_at(k, s, F))[2]
                   for k in (2, 4) for s, w in along(an, g.wall(k)))
        assert webs == pytest.approx(V + M * rate, rel=(0.01 / 0.2)**2)          # h'/h = -rate


@pytest.mark.parametrize("g, lams", [(BOX, METAL), (BOX, ANGLED), (CELLS, SKINS)])
def test_the_walls_balance_the_section_forces(g, lams):
    """Under any slopes: each wall's force along its lines, and its shear flow, against the six section forces. What
    is left is the force across a wall as its bending along the beam changes, ``(t/h)^2`` of the rest."""
    rng = np.random.default_rng(3)
    slopes = {p: 1e-4 * rng.standard_normal(2) for p in g.points}
    an = ThinWalledSectionAnalysis(g, lams)
    tapered = TaperedWalls(an, slopes)
    total, plain = np.zeros((6, 6)), np.zeros((6, 6))
    for w in g.walls:
        a, b = (np.asarray(slopes[p]) for p in (w.start, w.end))
        for s, ds in along(an, w):
            (y, z), t, u = g.points[w.start] + s * g.tangent(w), g.tangent(w), s / g.length(w)
            K, v = an._full_laws[w.laminate_id], (1 - u) * a + u * b
            for out, e in ((total, tapered.strains_and_rates(w.wall_id, s)[0]),
                           (plain, np.column_stack([an.law_strains_at(w.wall_id, s, f) for f in np.eye(6)]))):
                S = K @ e
                force = np.outer(v, S[0]) + np.outer(t, S[2]) + np.outer(t, S[1]) * (v @ t)
                out[3:] += ds * np.vstack([force, y * force[1] - z * force[0] - 2.0 * S[5]])
    change = np.abs(plain[3:, :3]).max()
    assert change > 1e-6
    assert np.abs(total[3:, :3]).max() < 4e-3 * change


def test_axial_stress_that_a_shear_force_makes_on_a_taper():
    """Code to code, with the 2D section (D6 TW-017): a shear force alone makes no axial stress on the uniform beam, and
    a small one on a taper, as the field that the taper adds under the moment grows with it. Away from the
    corners; the 2D mesh is what is left (22 % with half the elements, and 62 % without that field)."""
    slopes, force, d = slopes_of(BOX, depth(0.005)), np.array([0.0, 0.0, 0.0, 2e3, 10e3, 0.0]), 1e-3
    an = ThinWalledSectionAnalysis(BOX, METAL)
    tapered = TaperedWalls(an, slopes)
    ends = [SectionMesh.from_thin_walled(moved(BOX, slopes, x), METAL, elements_along=16) for x in (-d, d)]
    solid = SolidSectionAnalysis.between(*ends, 2 * d)
    two, thin = [], []
    for wall in BOX.walls:
        (t, n), a, thick = (BOX.tangent(wall), BOX.normal(wall)), BOX.points[wall.start], METAL[wall.laminate_id].thickness
        for p, q in zip(solid.point_stresses(force), solid._points):
            s, off = (np.array([p.y, p.z]) - a) @ t, (np.array([p.y, p.z]) - a) @ n
            if abs(off) < 0.6 * thick and 0.03 < s < BOX.length(wall) - 0.03:
                e = tapered.law_strains_at(wall.wall_id, s, force)
                strain = [e[0] + off * e[3], e[1] + off * e[4]]
                u, xy, xz = s / BOX.length(wall), p.stress[5], p.stress[4]
                lean = ((1 - u) * np.asarray(slopes[wall.start]) + u * np.asarray(slopes[wall.end])) @ t
                two.append(p.stress[0] + 2 * lean * (t[0] * xy + t[1] * xz))          # along the lines of the walls
                thin.append(70e9 / (1 - 0.3**2) * (strain[0] + 0.3 * strain[1]))
    two, thin = np.array(two), np.array(thin)
    assert np.sqrt(np.mean((thin - two)**2)) < 0.1 * np.sqrt(np.mean(two**2))


def test_strips_of_a_wall_balance_along_the_beam():
    """``N_x' + N_x da/ds + dN_xs/ds = 0``: what the interlaminar stresses are integrated from."""
    an = ThinWalledSectionAnalysis(CELLS, SKINS)
    tapered = TaperedWalls(an, slopes_of(CELLS, one_side(0.05)))
    for k in (1, 7):
        w = CELLS.wall(k)
        K, ends = an._full_laws[w.laminate_id], an.element_ends(k)
        for a, b in zip(ends[:-1], ends[1:]):
            shear = [(K @ tapered.law_strains_at(k, s, FORCES))[2] for s in (a, b)]
            pull = sum(0.5 * (b - a) * w8 * (K @ tapered.law_strain_rates_at(k, a + 0.5 * (b - a) * (1 + x), FORCES))[0]
                       for x, w8 in zip(X, W))
            assert shear[1] - shear[0] == pytest.approx(-pull, abs=0.01 * np.abs(shear).max())


# --------------------------------------------------------------- the lines on a body are a choice, its stresses are not
def across(strain, a):
    """Membrane strains on lines that lean by ``a`` along the wall, turned back to the wall's own axes (first order)."""
    xx, ss, xs = strain[:3]
    return np.array([xx - a * xs, ss + a * xs, xs - 2 * a * (ss - xx)])


def test_lines_that_slide_along_the_walls_change_nothing():
    """A section point in the middle of a flat wall may follow any line in it: the box is uniform all the same."""
    g = section({**BOX.points, 5: (0.0, -.09)}, [(1, 5, 1), (5, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2)])
    an, k = ThinWalledSectionAnalysis(g, METAL), 0.02
    along_wall = g.tangent(g.wall(1))
    tapered = TaperedWalls(an, {p: k * along_wall if p == 5 else (0.0, 0.0) for p in g.points})
    for wall, s, lean in ((1, 0.05, k * 0.05 / g.length(g.wall(1))), (2, 0.05, k * (1 - 0.05 / g.length(g.wall(2)))),
                          (4, 0.2, 0.0), (5, 0.1, 0.0)):
        e, e0 = tapered.law_strains_at(wall, s, FORCES), an.law_strains_at(wall, s, FORCES)
        assert across(e, lean) == pytest.approx(e0[:3], abs=2 * k**2 * np.abs(e0[:3]).max())


def test_helical_lines_on_a_round_tube_change_nothing():
    n, radius, k = 48, 0.1, 1e-3
    points = {i: (radius * np.cos(2 * np.pi * i / n), radius * np.sin(2 * np.pi * i / n)) for i in range(n)}
    g = MidlineGeometry(points, [MidlineWall(i, i, (i + 1) % n, 1) for i in range(n)])
    an = ThinWalledSectionAnalysis(g, {1: lam((ALU, .002, 0))})
    tapered = TaperedWalls(an, {p: (-k * z, k * y) for p, (y, z) in points.items()})
    for wall in range(0, n, 5):
        s = 0.5 * g.length(g.wall(wall))
        e, e0 = tapered.law_strains_at(wall, s, FORCES), an.law_strains_at(wall, s, FORCES)
        a = k * radius * np.cos(np.pi / n)
        # 2.4 % with 24 flats, 0.6 % with 48, 0.16 % with 96: the tube's flats do not follow the lines quite
        assert across(e, a) == pytest.approx(e0[:3], abs=0.01 * a * np.abs(e0[:3]).max())


# ------------------------------------------------------------------------------------------------ against the 2D mesh
def shear_error(g, lams, slopes, mesh_along, twist=None):
    """Root mean square difference of the walls' mean shear stress from the 2D section's, on lines, over its size:
    of the tapered walls and of the prismatic section. With ``twist`` the 2D section is solved on a beam of that pretwist."""
    an, d = ThinWalledSectionAnalysis(g, lams), 1e-4
    tapered = TaperedWalls(an, slopes)
    a, b, c = (SectionMesh.from_thin_walled(moved(g, slopes, x), lams, elements_along=mesh_along) for x in (-d, 0.0, d))
    solid = (SolidSectionAnalysis(b, taper_rates=(c.nodes - a.nodes) / (2 * d)) if twist is None else
             SolidSectionAnalysis(b, initial_curvature=(0.0, 0.0, twist)))
    bins = {}
    for p, q in zip(solid.point_stresses(FORCES), solid._points):
        for w in g.walls:
            t, r, T = g.tangent(w), np.array([p.y, p.z]) - g.points[w.start], lams[w.laminate_id].thickness
            s = r @ t
            if abs(r @ g.normal(w)) < 0.6 * T and 2 * T < s < g.length(w) - 2 * T:
                u = s / g.length(w)
                lean = ((1 - u) * np.asarray(slopes[w.start]) + u * np.asarray(slopes[w.end])) @ t
                xx, yy, zz, yz, xz, xy = p.stress
                hoop = t[0]**2 * yy + t[1]**2 * zz + 2 * t[0] * t[1] * yz
                row = [1.0, s, t[0] * xy + t[1] * xz - (xx - hoop) * lean]
                bins[w.wall_id, round(6 * u)] = bins.get((w.wall_id, round(6 * u)), 0.0) + q.weight * np.array(row)
                break
    rows = []
    for (k, _), (size, s, tau) in bins.items():
        L = lams[g.wall(k).laminate_id]
        rows.append([tau / size] + [(L.ABD() @ e)[2] / L.thickness for e in
                                    (tapered.law_strains_at(k, s / size, FORCES), an.law_strains_at(k, s / size, FORCES))])
    two, thin, plain = np.array(rows).T
    return [float(np.sqrt(np.mean((v - two)**2) / np.mean(two**2))) for v in (thin, plain)]


@pytest.mark.parametrize("g, lams, rate, along, limit, without", [
    (BOX, METAL, depth(0.1), 12, 0.01, 0.2), (BOX, METAL, width(0.1), 12, 0.01, 0.1),
    (BOX, ANGLED, one_side(0.1), 12, 0.01, 0.2), (CELLS, SKINS, depth(0.1), 16, 0.01, 0.15),
    (CELLS, SKINS, width(0.1), 16, 0.03, 0.2), (CELLS, SKINS, one_side(0.02), 16, 0.01, 0.03)])
def test_wall_shear_against_the_2d_tapered_section(g, lams, rate, along, limit, without):
    """The 2D mesh's own error on the prismatic sections is 0.4 to 0.6 %; the rest is of second order in the taper."""
    error, plain = shear_error(g, lams, slopes_of(g, rate), along)
    assert error < limit
    assert plain > without


@pytest.mark.parametrize("g, lams, along, k, without", [
    (BOX, METAL, 12, 0.1, 0.06), (BOX, ANGLED, 12, 0.1, 0.07), (CELLS, SKINS, 16, 0.02, 0.04)])
def test_the_slopes_of_a_pretwisted_beam_are_its_helical_lines(g, lams, along, k, without):
    """A uniform beam that only turns, against the 2D section solved on its pretwisted beam: the slopes hold the pretwist,
    and the stresses under given section forces count it once. The engine's rate of turn ``k`` is ``-k_Z``."""
    error, plain = shear_error(g, lams, slopes_of(g, lambda y, z: (-k * z, k * y)), along, twist=-k)
    assert error < 0.015
    assert plain > without


# ------------------------------------------------------------------------------------------------ frame B, strength
def lcm_box(scale=1.0):
    skin = Laminate([Ply(GLASS, t, a) for t, a in ((.001, 45), (.002, 0), (.001, -45))])
    corners = [(-0.1 * scale, -0.2), (0.1 * scale, -0.2), (0.08 * scale, 0.2), (-0.1 * scale, 0.2)]          # (X, Y)
    return ThinWalledSection(corners, [Wall(i, (i + 1) % 4, skin) for i in range(4)])


def test_strength_check_in_frame_b():
    s = lcm_box()
    slopes = lcm_box(1.02).slopes_to(lcm_box(0.98), 0.5)
    assert slopes[0] == pytest.approx((0.008, 0.0)) and slopes[2] == pytest.approx((-0.0064, 0.0))
    check = SectionStrength.from_thin_walled(s, GLASS.strength, points_per_wall=5, points_per_ply=3, slopes=slopes)
    F = np.array([500.0, 200.0, 4e3, 300.0, 1000.0, 50.0])
    rec = SaintVenantRecovery(s.analysis, {p: (dY, dX) for p, (dX, dY) in slopes.items()})
    g = s.analysis.section
    want = np.concatenate([
        [[*p.stress_ply[:2], p.sigma_nn, p.tau_23, p.tau_13, p.stress_ply[2]] for p in rec.at(w, x, axes.to_engine(F)).plies]
        for w in range(4) for x in np.linspace(0.0, g.length(g.wall(w)), 5)])
    assert check.stresses(F) == pytest.approx(want, rel=1e-7, abs=1e-3)
    plain = SectionStrength.from_thin_walled(s, GLASS.strength, points_per_wall=5, points_per_ply=3)
    assert np.abs(check.stresses(F) - plain.stresses(F)).max() > 1e-2 * np.abs(plain.stresses(F)).max()
    with pytest.raises(NotImplementedError, match="slopes"):
        check.influence_derivative(None)


def test_taper_and_pressure_add_up():
    an = ThinWalledSectionAnalysis(CELLS, SKINS)
    rec, r = SaintVenantRecovery(an, slopes_of(CELLS, depth(0.05))), an.pressure(1e5)
    both, alone = rec.at(5, 0.1, FORCES, pressure=r), rec.at(5, 0.1, FORCES)
    pressed = SaintVenantRecovery(an).at(5, 0.1, np.zeros(6), pressure=r)
    for a, b, c in zip(both.plies, alone.plies, pressed.plies):
        assert a.stress_ply == pytest.approx(b.stress_ply + c.stress_ply, rel=1e-9)


def test_refusals():
    still = {p: (0.0, 0.0) for p in BOX.points}
    with pytest.raises(NotImplementedError, match="deformable"):
        TaperedWalls(ThinWalledSectionAnalysis(BOX, METAL, hoop="free"), still)
    with pytest.raises(ValueError, match="slopes are for points"):
        TaperedWalls(ThinWalledSectionAnalysis(BOX, METAL), {1: (0.0, 0.0)})
    with pytest.raises(ValueError, match="distance"):
        wall_slopes(BOX, BOX, 0.0)
    with pytest.raises(ValueError, match="same points"):
        wall_slopes(BOX, CELLS, 1.0)
