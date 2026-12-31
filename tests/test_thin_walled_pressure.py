"""Fluid pressure on the walls of a thin-walled section (R2 section 3.22), against closed forms and the 2D mesh."""

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, Ply, create_default_library

from anisotropic_section_model import ThinWalledSection, Wall, axes
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionLoads, SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import (
    MidlineGeometry,
    MidlineWall,
    SaintVenantRecovery,
    ThinWalledSectionAnalysis,
    WallLaminate,
    end_thrust,
    outside_walls,
)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

E, NU, P = 70e9, 0.3, 1e5
ALU = card_from_constants(E, E, E / 2 / (1 + NU), NU, E / 2 / (1 + NU), E / 2 / (1 + NU), 2700.0)
GLASS = create_default_library().get("E-glass/epoxy")


def lam(*plies):
    return WallLaminate([make_ply(m, t, a) for m, t, a in plies])


def section(points, walls):
    """Walls ``(first point, second point, laminate id)``."""
    return MidlineGeometry(points, [MidlineWall(k, *w) for k, w in enumerate(walls, start=1)])


def ring(n, radius):
    points = {i: (radius * np.cos(2 * np.pi * i / n), radius * np.sin(2 * np.pi * i / n)) for i in range(n)}
    return MidlineGeometry(points, [MidlineWall(i, i, (i + 1) % n, 1) for i in range(n)])


def box(a=0.4, b=0.2, at=(0.0, 0.0)):
    y, z = at
    return section({1: (y - a / 2, z - b / 2), 2: (y + a / 2, z - b / 2), 3: (y + a / 2, z + b / 2), 4: (y - a / 2, z + b / 2)},
                   [(1, 2, 1), (3, 2, 1), (3, 4, 1), (4, 1, 1)])


TWO_CELLS = (section({1: (-.22, -.1), 2: (.05, -.1), 3: (.2, -.08), 4: (.2, .08), 5: (.05, .1), 6: (-.22, .1)},
                     [(1, 2, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 1), (6, 1, 2), (2, 5, 2)]),
             {1: lam((ALU, .004, 0)), 2: lam((ALU, .006, 0))})


def _blade():
    """A made-up blade-like section: 1 m chord, two webs, off-axis glass skins."""
    y = np.array([0.0, 0.03, 0.10, 0.20, 0.32, 0.45, 0.60, 0.75, 0.88, 1.0])
    half = 0.6 * (0.2969 * np.sqrt(y) - 0.126 * y - 0.3516 * y**2 + 0.2843 * y**3 - 0.1036 * y**4) + 0.012 * y
    points = {0: (0.0, 0.0)}
    points.update({i: (y[i], half[i]) for i in range(1, 10)})
    points.update({10 + i: (y[i], -half[i]) for i in range(1, 10)})
    top, bottom = [0, *range(1, 10)], [0, *range(11, 20)]
    walls = [(a, b, 1) for a, b in zip(top, top[1:])] + [(b, a, 1) for a, b in zip(bottom, bottom[1:])]
    walls += [(19, 9, 2), (13, 3, 2), (15, 5, 2)]
    return section(points, walls)


BLADE = (_blade(), {1: lam((GLASS, .001, 45), (GLASS, .001, -45), (GLASS, .004, 0), (GLASS, .001, -45), (GLASS, .001, 45)),
                    2: lam((GLASS, .002, 45), (GLASS, .002, -45), (GLASS, .002, -45), (GLASS, .002, 45))})


# ---------------------------------------------------------------------------------------- closed forms
def test_ring_carries_hoop_force_p_r():
    t, R, n = 0.004, 0.5, 72
    r = ThinWalledSectionAnalysis(ring(n, R), {1: lam((ALU, t, 0))}).pressure(P)
    hoop = -P * R * np.cos(np.pi / n) / t                      # the pressure acts on the flat walls
    assert r.law_strains_at(3, 0.01)[1] == pytest.approx(hoop / E, rel=1e-9)
    assert r.strain_offset[0] == pytest.approx(-NU * hoop / E, rel=1e-9)
    assert np.abs(r.resultant).max() < 1e-9 * P * R


def test_box_bends_as_a_closed_frame():
    a, b, t = 0.4, 0.2, 0.004
    an = ThinWalledSectionAnalysis(box(a, b), {1: lam((ALU, t, 0))})
    r = an.pressure(P)
    K = an.laminates[1].ABD()
    corner = P * (a**3 + b**3) / 12 / (a + b)
    for wall, length, other in ((1, a, b), (2, b, a), (3, a, b), (4, b, a)):
        # the bending moment changes sign with the wall's own normal
        inward = outside_walls(an.section)[wall]
        for s in (0.0, 0.3 * length, 0.5 * length):
            force = K @ r.law_strains_at(wall, s)
            assert force[4] == pytest.approx(-inward * (corner - 0.5 * P * s * (length - s)), abs=1e-9 * corner)
            assert force[1] == pytest.approx(-0.5 * P * other, rel=1e-9)


def test_closed_end_thrust():
    a, b = 0.4, 0.2
    assert end_thrust(box(a, b, at=(0.1, 0.3)), P) == pytest.approx(P * a * b * np.array([-1, -0.3, 0.1, 0, 0, 0]), rel=1e-12)
    g = TWO_CELLS[0]
    assert end_thrust(g, P)[0] == pytest.approx(-P * (0.27 * 0.2 + 0.15 * 0.18))


def test_outside_of_sections_with_webs_and_fins():
    assert set(outside_walls(TWO_CELLS[0])) == {1, 2, 3, 4, 5, 6}
    g = section({1: (0, 0), 2: (1, 0), 3: (1, 1), 4: (0, 1), 5: (2, 0)}, [(1, 2, 1), (2, 3, 1), (3, 4, 1), (4, 1, 1), (2, 5, 1)])
    assert outside_walls(g) == {1: 1.0, 2: 1.0, 3: 1.0, 4: 1.0}
    channel = section({1: (0, 0), 2: (1, 0), 3: (1, 1)}, [(1, 2, 1), (2, 3, 1)])
    assert outside_walls(channel) == {}


def test_uneven_pressure_balances_its_resultant():
    g, lams = TWO_CELLS
    an = ThinWalledSectionAnalysis(g, lams)
    r = an.pressure({1: lambda y, z: P * (1 + 3 * y), 3: 0.5 * P})
    assert np.abs(r.resultant[3:]).min() > 100.0
    # the walls' forces have no section force here, and change along the beam at the rate -resultant
    F, rate = np.zeros(6), np.zeros(6)
    for gp in an._gauss_points:
        s = float((gp.position - g.endpoints(g.wall(gp.wall_id))[0]) @ g.tangent(g.wall(gp.wall_id)))
        F += gp.weight * gp.law.Z.T @ gp.law.K @ r.law_strains_at(gp.wall_id, s)
        rate += gp.weight * gp.law.Z.T @ gp.law.K @ r.law_strain_rates_at(gp.wall_id, s)
    assert rate == pytest.approx(-r.resultant, abs=2e-3 * np.abs(r.resultant).max())   # but for the walls' own bending
    parts = [an.pressure({1: lambda y, z: P * (1 + 3 * y)}), an.pressure({3: 0.5 * P})]
    assert sum(p.law_strains_at(7, 0.05) for p in parts) == pytest.approx(r.law_strains_at(7, 0.05), rel=1e-9)


def test_pressure_does_not_depend_on_the_origin():
    lams = {1: lam((GLASS, .002, 30), (GLASS, .002, -45))}
    here, there = (ThinWalledSectionAnalysis(box(at=at), lams).pressure({3: P}) for at in ((0, 0), (0.7, -0.4)))
    assert there.law_strains_at(2, 0.05) == pytest.approx(here.law_strains_at(2, 0.05), rel=1e-7, abs=1e-12)


# ---------------------------------------------------------------------------------------- the 2D section
def _against_solid(g, lams, pressures, along, clear):
    """Hoop stresses at the 2D mesh's quadrature points farther than ``clear`` wall thicknesses from any joint:
    the root mean square difference and the root mean square."""
    r = ThinWalledSectionAnalysis(g, lams).pressure(pressures)
    mesh = SectionMesh.from_thin_walled(g, lams, elements_along=along)
    side = outside_walls(g)

    def place(y, z, beyond=0.0):
        """The walls a point lies in, how far along them and off their mid-lines. The 2D mesh's walls lean by a
        fraction of their thickness where three of them meet."""
        for w in g.walls:
            d = np.array([y, z]) - g.points[w.start]
            s, n = float(d @ g.tangent(w)), float(d @ g.normal(w))
            if -beyond <= s <= g.length(w) + beyond and abs(n) <= 0.7 * lams[w.laminate_id].thickness:
                yield w, s, n

    def on_outside(k):
        t = lams[g.wall(k).laminate_id].thickness
        return lambda y, z: any(w.wall_id == k and n * side[k] < -0.35 * t for w, s, n in place(y, z, 0.5 * t))

    solid = SectionLoads(SolidSectionAnalysis(mesh))
    parts = [SectionLoad.pressure(mesh, abs(p), where=on_outside(k)) for k, p in pressures.items()]
    points = {}
    for _, y, z, sig in solid.response(sum(parts[1:], parts[0])).stresses:
        for w, s, n in place(y, z):
            if clear * lams[w.laminate_id].thickness < s < g.length(w) - clear * lams[w.laminate_id].thickness:
                t = g.tangent(w)
                points.setdefault(w.wall_id, []).append((s, n, t[0]**2 * sig[1] + t[1]**2 * sig[2] + 2 * t[0] * t[1] * sig[3]))
    pairs = []
    for k, rows in points.items():
        (s, n, two), lam_w = np.array(rows).T, lams[g.wall(k).laminate_id]
        n = n - np.polyval(np.polyfit(s, n, 1), s)                       # off the leaning wall's own mid-line
        for si, ni, sig in zip(s, n, two):
            e = r.law_strains_at(k, si)
            ply = int(np.clip(np.searchsorted(lam_w.interfaces, ni) - 1, 0, len(lam_w.plies) - 1))
            pairs.append((np.asarray(lam_w.lcm_plies[ply].Q_bar)[1] @ (e[:3] + ni * e[3:]), sig))
    thin, two = np.array(pairs).T
    return float(np.sqrt(np.mean((thin - two)**2))), float(np.sqrt(np.mean(two**2)))


@pytest.mark.parametrize("name, which, along, limit", [
    ("two cells", None, 48, 0.05), ("two cells", (6,), 48, 0.05), ("blade", None, 12, 0.05)])
def test_hoop_stresses_against_the_2d_section(name, which, along, limit):
    """The limit is about twice the walls' thickness against their length (0.02 to 0.03): the 2D pressure acts on
    the outer faces, which are that much longer than the mid-lines, and the bending grows with the length squared."""
    g, lams = {"two cells": TWO_CELLS, "blade": BLADE}[name]
    side = outside_walls(g)
    error, size = _against_solid(g, lams, {k: side[k] * P for k in (which or side)}, along, 3.0)
    assert error < limit * size


# ---------------------------------------------------------------------------------------- recovery, strength, frame B
def test_ply_stresses_add_up_and_the_pressed_face_carries_the_pressure():
    an = ThinWalledSectionAnalysis(*TWO_CELLS)
    r, rec = an.pressure(P), SaintVenantRecovery(an)
    F = np.array([1e4, 2e3, 0.0, 500.0, 800.0, 100.0])
    both = rec.at(5, 0.1, F, pressure=r)
    alone, pressed = rec.at(5, 0.1, F), rec.at(5, 0.1, np.zeros(6), pressure=r)
    for a, b, c in zip(both.plies, alone.plies, pressed.plies):
        assert a.stress_ply == pytest.approx(b.stress_ply + c.stress_ply, rel=1e-9)
    ends = sorted((pressed.plies[0].sigma_nn, pressed.plies[-1].sigma_nn))
    assert ends == pytest.approx([-P, 0.0], abs=1e-6 * P)


def _lcm_box():
    names = ("bottom", "right", "top", "left")
    skin = Laminate([Ply(GLASS, t, a) for t, a in ((.001, 45), (.002, 0), (.001, -45))])
    corners = [(-0.1, -0.2), (0.1, -0.2), (0.1, 0.2), (-0.1, 0.2)]           # (X, Y)
    return ThinWalledSection(corners, [Wall(i, (i + 1) % 4, skin, names[i]) for i in range(4)])


def test_public_section_in_frame_b():
    s = _lcm_box()
    even = s.pressure(P)
    assert np.abs(even.resultant).max() < 1e-9 * P
    k = next(k for k, w in enumerate(s.walls) if w.name == "right")
    one = s.pressure({"right": lambda X, Y: P * (1 + Y)})
    push = P * 0.4 * s.normal[k]
    assert one.resultant[:2] == pytest.approx(push, abs=1e-9 * P)
    # M_Z = X F_Y - Y F_X
    assert one.resultant[5] == pytest.approx(-P * s.normal[k][0] * 0.4**3 / 12, rel=1e-9)
    moved = s.pressure({"right": lambda X, Y: P * (1 + Y)}, reference=(0.0, 0.3))
    assert moved.resultant[5] == pytest.approx(one.resultant[5] + 0.3 * one.resultant[0], rel=1e-9)
    assert axes.from_engine(one.response.strain_offset) == pytest.approx(one.strain_offset)


def test_strength_check_with_pressure():
    s = _lcm_box()
    load = s.pressure(P)
    check = SectionStrength.from_thin_walled(s, GLASS.strength, points_per_wall=5, points_per_ply=3, loads={"suction": load})
    assert check.load_kinds == {"suction": "pressure"}
    F = np.array([500.0, 200.0, 4e3, 300.0, 100.0, 50.0])
    got = check.stresses(F, loads={"suction": 2.0})
    rec = SaintVenantRecovery(s.analysis)
    engine = axes.to_engine(F)
    want = np.concatenate([
        [[*p.stress_ply[:2], p.sigma_nn, p.tau_23, p.tau_13, p.stress_ply[2]] for p in
         rec.at(w, x, engine, pressure=s.pressure(2.0 * P).response).plies]
        for w in range(4) for x in np.linspace(0.0, s.analysis.section.length(s.analysis.section.wall(w)), 5)])
    plain = SectionStrength.from_thin_walled(s, GLASS.strength, points_per_wall=5, points_per_ply=3)
    assert got == pytest.approx(want, rel=1e-7, abs=1e-3)
    assert check.stresses(F) == pytest.approx(plain.stresses(F), rel=1e-12)
    with pytest.raises(NotImplementedError, match="layup derivative of a pressure"):
        check.load_influence_derivative(None)


def test_what_pressure_refuses():
    g, lams = TWO_CELLS
    with pytest.raises(NotImplementedError, match="deformable"):
        ThinWalledSectionAnalysis(g, lams, hoop="free").pressure(P)
    with pytest.raises(NotImplementedError, match="junctions"):
        ThinWalledSectionAnalysis(g, lams, junctions="faces").pressure(P)
    with pytest.raises(NotImplementedError, match="initial_curvature"):
        ThinWalledSectionAnalysis(g, lams, initial_curvature=(0.0, 0.0, 0.1)).pressure(P)
    with pytest.raises(ValueError, match="no walls"):
        ThinWalledSectionAnalysis(g, lams).pressure({12: P})
    other = ThinWalledSectionAnalysis(g, lams)
    with pytest.raises(ValueError, match="another section"):
        SaintVenantRecovery(ThinWalledSectionAnalysis(g, lams)).at(1, 0.1, np.zeros(6), pressure=other.pressure(P))
