"""The warping of a thin-walled section and what the walls strain where it lags behind the beam (R5 section 3.15).

Each case comes from a fault that an earlier form of the rule had (D6 GB-008, 010, 014, 015, 017, 018, 019, 021) or from
its reviews. Kinds of check, by their names here:

- equations: a uniform beam gives the 6 x 6 back, the energy is never negative, the axes and the section's lines do not
  matter, a taper that is none changes nothing. Bounds are round-off unless a reason is given.
- code to code: decay rates of the 2D section; a tapered channel against a 3D body (``CHANNELS``);
  the distortion of a clamped channel against folded plates (``DISTORTION``).
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.gbt_alignment import metric_turn
from anisotropic_section_model.solid import gbt_decay_rates
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, _engine_gbt_section_derivative,
                                                                    _engine_section_derivative)
from anisotropic_section_model.thin_walled.skin_contact import TouchingSkins
from anisotropic_section_model.thin_walled.warping_lag import WarpingLag, force_rates

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
ALUMINIUM = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
#: points and walls of each outline; the points are moved by up to 30 mm at random
SHAPES = {
    "box": ([(-0.5, -0.15), (0.5, -0.15), (0.5, 0.15), (-0.5, 0.15)], [(0, 1), (1, 2), (2, 3), (3, 0)]),
    "triangle": ([(-0.5, -0.15), (0.7, 0.0), (-0.5, 0.15)], [(0, 1), (1, 2), (2, 0)]),
    "L": ([(0.4, 0.0), (0.0, 0.0), (0.0, 0.4)], [(0, 1), (1, 2)]),
    "T": ([(0.0, 0.0), (0.3, 0.0), (-0.3, 0.0), (0.0, -0.4)], [(0, 1), (0, 2), (0, 3)]),
    "X": ([(0.0, 0.0), (0.3, 0.0), (-0.3, 0.0), (0.0, -0.4), (0.0, 0.3)], [(0, 1), (0, 2), (0, 3), (0, 4)]),
    "Z": ([(0.3, 0.2), (0.0, 0.2), (0.0, -0.2), (-0.3, -0.2)], [(0, 1), (1, 2), (2, 3)]),
    "I": ([(-0.2, 0.2), (0.0, 0.2), (0.2, 0.2), (-0.2, -0.2), (0.0, -0.2), (0.2, -0.2)], [(0, 1), (1, 2), (3, 4), (4, 5), (1, 4)]),
    "two cells": ([(-0.5, -0.15), (-0.1, -0.15), (0.5, -0.15), (0.5, 0.15), (-0.1, 0.15), (-0.5, 0.15)],
                  [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (1, 4)]),
    "box with a fin": ([(-0.5, -0.15), (0.5, -0.15), (0.5, 0.15), (-0.5, 0.15), (0.8, 0.15)], [(0, 1), (1, 2), (2, 3), (3, 0), (2, 4)]),
    "wedge, touching": ([(-0.5, -0.15), (0.7, 0.0), (-0.5, 0.15)], [(0, 2), (2, 1), (1, 0)]),     # at the sharp edge, the second point
}
PLIES = {"isotropic": lambda rng: [0.0], "off-axis": lambda rng: [rng.choice([10.0, 25.0, 45.0, -30.0])],
         "unsymmetric": lambda rng: list(rng.choice([0.0, 20.0, 45.0, -60.0, 90.0], 2)), "balanced": lambda rng: [30.0, -30.0, -30.0, 30.0]}


def _analysis(points, walls, stacks, offsets, junctions="points", n_sub=1, edges=()):
    """``walls`` as ``(start, end, laminate)`` and ``stacks`` as ``(card, thickness, angles)``, offsets in thicknesses. ``edges``: where skins
    touch, a point or a pair of them."""
    laminates = {k + 1: WallLaminate([make_ply(card, t / len(plies), a) for a in plies], offset=f * t)
                 for k, ((card, t, plies), f) in enumerate(zip(stacks, offsets))}
    section = MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(points)},
                              [MidlineWall(i + 1, a + 1, b + 1, k + 1) for i, (a, b, k) in enumerate(walls)],
                              touching=TouchingSkins(tuple((e[0] + 1, e[1] + 1) if isinstance(e, tuple) else e + 1 for e in edges)) if edges else None)
    return ThinWalledSectionAnalysis(section, laminates, junctions=junctions, hoop="restrained", n_sub=n_sub)


def _random(seed, shape, plies, junctions="points", offsets=(0.0, 0.0, 0.5, -0.5, 1.0)):
    """A section of ``shape`` with up to four laminates 2 to 30 mm thick, on its lines or off them. With ``"faces"`` all are
    off: a corner of a centred and an offset wall has a fault of its own there (D6 TW-012, issue 547), and the warping is
    then not in equilibrium."""
    if junctions == "faces":
        offsets = (0.5, -0.5, 1.0, 0.25)
    if "touching" in shape:                                       # laminates that reach into the wedge
        offsets = [f for f in offsets if f < 0.5]
    rng = np.random.default_rng([seed, sorted(SHAPES).index(shape), sorted(PLIES).index(plies)])
    points, walls = SHAPES[shape]
    points = [np.array(p) + rng.uniform(-0.03, 0.03, 2) for p in points]
    stacks = [(ALUMINIUM if plies == "isotropic" else (CARBON, GLASS)[int(rng.integers(2))], rng.uniform(0.002, 0.03), PLIES[plies](rng))
              for _ in range(4)]
    an = _analysis(points, [(a, b, i % 4) for i, (a, b) in enumerate(walls)], stacks, rng.choice(offsets, 4), junctions,
                   int(rng.integers(1, 3)), (1,) if "touching" in shape else ())
    assert bool(an._contacts) == ("touching" in shape)
    return an


def _scaled(K, ref=None):
    d = np.sqrt(np.diag(K if ref is None else ref))
    return K / np.outer(d, d)


def _fields(K, p):
    """Decay rates [1/m] of the warping fields with the beam strains held."""
    return np.sqrt(np.sort(np.linalg.eigvals(np.linalg.solve(K[6:6 + p, 6:6 + p], K[6 + p:6 + 2 * p, 6 + p:6 + 2 * p])).real))


def _cantilever(sections, length):
    """Tip compliance (6, 6) of a beam of GBT stiffnesses without modes, clamped with its warping and free to warp at the tip."""
    n, p, T = len(sections), (len(sections[0]) - 6) // 2, force_rates()
    h, one = length / n, np.eye(p)
    G, r, S = np.zeros(((n + 1) * p,) * 2), np.zeros(((n + 1) * p, 6)), np.zeros((6, 6))
    for e, K in enumerate(sections):
        i, C, s = np.arange(6, 6 + 2 * p), np.linalg.inv(K[:6, :6]), slice(e * p, (e + 2) * p)
        Kb = K[np.ix_(i, range(6))] @ C
        Kr = K[np.ix_(i, i)] - Kb @ K[np.ix_(range(6), i)]
        for x in (0.5 - 0.5 / 3**0.5, 0.5 + 0.5 / 3**0.5):
            F = np.eye(6) - (length - (e + x) * h) * T
            B = np.vstack([np.hstack([-one, one]) / h, np.hstack([(1 - x) * one, x * one])])
            G[s, s] += 0.5 * h * B.T @ Kr @ B
            r[s] += 0.5 * h * B.T @ Kb @ F
            S += 0.5 * h * F.T @ C @ F
    return S + r[p:].T @ np.linalg.solve(G[p:, p:], r[p:])


def _torque(K, m, length, held, n=24, grade=1.15):
    """Tip twist per unit torque and the amplitudes ``a`` a quarter from the clamp, of a beam of one GBT stiffness with ``m`` modes. The tip
    keeps its shape; ``held``: it does not warp either. Elements are short at the ends; cubic ``a``, linear ``b``."""
    p, C = (len(K) - 6 - 3 * m) // 2, np.linalg.inv(K[:6, :6])
    i, nd = np.arange(6, len(K)), p + 2 * m
    Kb = K[np.ix_(i, range(6))] @ C
    Kr = K[np.ix_(i, i)] - Kb @ K[np.ix_(range(6), i)]
    h = grade ** np.arange(n // 2)
    h = np.r_[h, h[::-1]] * length / (2 * h.sum())
    G, f = np.zeros(((n + 1) * nd,) * 2), np.zeros((n + 1) * nd)
    for e, le in enumerate(h):
        s = slice(e * nd, (e + 2) * nd)
        for x, w in zip(*np.polynomial.legendre.leggauss(4)):
            t = 0.5 * (1.0 + x)
            shape = np.array([[(12 * t - 6) / le**2, (6 * t - 4) / le, (6 - 12 * t) / le**2, (6 * t - 2) / le],
                              [(6 * t**2 - 6 * t) / le, 1 - 4 * t + 3 * t**2, (6 * t - 6 * t**2) / le, 3 * t**2 - 2 * t],
                              [1 - 3 * t**2 + 2 * t**3, le * (t - 2 * t**2 + t**3), 3 * t**2 - 2 * t**3, le * (t**3 - t**2)]])
            B, one = np.zeros((len(i), 2 * nd)), np.eye(p)
            B[:p, :p], B[:p, nd:nd + p], B[p:2 * p, :p], B[p:2 * p, nd:nd + p] = -one / le, one / le, 0.5 * one, 0.5 * one
            for k in range(m):
                B[2 * p + k::m, :][:3, [p + 2 * k, p + 2 * k + 1, nd + p + 2 * k, nd + p + 2 * k + 1]] = shape
            G[s, s] += 0.5 * le * w * B.T @ Kr @ B
            f[s] -= 0.5 * le * w * B.T @ Kb[:, 5]
    tip = n * nd + np.r_[np.arange(0 if held else p), p + 1 + 2 * np.arange(0 if held else m)].astype(int)
    free, u = np.r_[np.arange(nd, n * nd), tip], np.zeros(len(f))
    d = 1.0 / np.sqrt(np.diag(G)[free])
    u[free] = d * np.linalg.solve(G[np.ix_(free, free)] * np.outer(d, d), d * f[free])
    x, u_at = np.r_[0.0, np.cumsum(h)], u.reshape(n + 1, nd)
    return C[5, 5] * length + f @ u, np.array([np.interp(0.25 * length, x, u_at[:, p + 2 * k]) for k in range(m)])


every_section = pytest.mark.parametrize("junctions", ["points", "faces"])
every_ply = pytest.mark.parametrize("plies", PLIES)
every_shape = pytest.mark.parametrize("shape", SHAPES)


# ---------------------------------------------------------------------------- sections that do not change
@every_section
@every_ply
@every_shape
def test_a_uniform_beam_has_the_6x6_and_leaves_the_warping_alone(shape, plies, junctions):
    """Under any section force the amplitudes of a uniform beam follow the forces. The energy is then the 6 x 6's, and
    nothing pulls on the warping: the stress of a uniform beam does no work on a lag, by equilibrium."""
    modes = CrossSectionModes(_random(1, shape, plies, junctions))
    K6, K, p = modes.analysis.stiffness, modes.stiffness(0, 0), modes.n_warping(0)
    b, rate = modes._warping_lag.beam_amplitudes(p)
    follow = np.vstack([np.eye(6), rate, b])
    d = np.sqrt(np.diag(K))
    np.testing.assert_allclose(_scaled(follow.T @ K @ follow, K6), _scaled(K6), rtol=0, atol=1e-8)
    C = np.sqrt(np.diag(np.linalg.inv(K6)))                      # the beam strains of unit energy, by force
    pull = (K @ follow @ np.linalg.inv(K6))[6:] / np.outer(d[6:], C)
    np.testing.assert_allclose(pull, 0.0, atol=1e-7)


@every_section
@every_ply
@every_shape
def test_the_energy_is_never_negative(shape, plies, junctions):
    modes = CrossSectionModes(_random(2, shape, plies, junctions))
    m = min(3, modes.n_modes)
    for size in ((0, 0), (m, min(2, modes.n_shear_modes))):
        assert np.linalg.eigvalsh(_scaled(modes.stiffness(*size)))[0] > -1e-9


@every_section
@every_ply
@every_shape
def test_the_shear_lag_fields_fade_by_themselves(shape, plies, junctions):
    """They share no energy, and each fades at its eigenvalue: the modes and the section stiffness count the same points, those
    where skins touch and the buried ends that slip among them."""
    modes = CrossSectionModes(_random(1, shape, plies, junctions))
    n, q = min(3, modes.n_shear_modes), modes.n_warping(0)
    K, p = modes.stiffness(0, n), q + n
    growth, lag = (K[i:i + p, i:i + p][q:, q:] for i in (6, 6 + p))
    for block in (growth, lag):
        np.testing.assert_allclose(_scaled(block), np.eye(n), atol=1e-6)
    np.testing.assert_allclose(np.diag(lag), modes.warping_eigenvalues[q:p] * np.diag(growth), rtol=1e-6)


@every_ply
@every_shape
def test_the_axes_do_not_matter(shape, plies):
    """The same section moved and turned: as many fields, the same decay and the same held stiffness (D6 GB-018, GB-019)."""
    one = _random(3, shape, plies)
    R = np.array([[np.cos(1.1), -np.sin(1.1)], [np.sin(1.1), np.cos(1.1)]])
    moved = ThinWalledSectionAnalysis(MidlineGeometry({i: tuple(R @ np.array(p) + [2.0, -3.0]) for i, p in one.section.points.items()},
                                                      one.section.walls, touching=one.section.touching), one.laminates, hoop="restrained", n_sub=one.n_sub)
    here, there = (np.vstack([g.Z for g in an._gauss_points]) for an in (one, moved))
    turn = np.linalg.lstsq(there, here, rcond=None)[0]                                    # the beam strains about the other axes
    (K, p), (other, q) = ((m.stiffness(0, 0), m.n_warping(0)) for m in map(CrossSectionModes, (one, moved)))
    assert p == q
    np.testing.assert_allclose(_scaled(turn.T @ other[:6, :6] @ turn, K[:6, :6]), _scaled(K[:6, :6]), rtol=0, atol=1e-6)
    np.testing.assert_allclose(_fields(other, p), _fields(K, p), rtol=1e-5)


@every_section
@every_ply
@every_shape
def test_no_end_effect_is_much_longer_than_the_section(shape, plies, junctions):
    """They were 32 to 463 m long on an L of 0.4 m (D6 GB-019). The longest of 210 random sections was 1.1 sizes; the bound is
    three, far below the fault and above the scatter."""
    an = _random(4, shape, plies, junctions)
    modes = CrossSectionModes(an)
    size = np.linalg.norm(np.ptp(np.array(list(an.section.points.values())), axis=0))
    assert 1.0 / _fields(modes.stiffness(0, 0), modes.n_warping(0))[0] < 3.0 * size


@pytest.mark.parametrize("plies, solid", [((0.0, 45.0), 0.2625 + 0.2576j), ((0.0, 20.0), 0.2205 + 0.2229j)])
def test_unlike_unsymmetric_walls_fade_as_the_2d_section(plies, solid):
    """A box of 6 mm and 12 mm walls of one unsymmetric laminate. Its layers do not close at the corners; a rule that lets each
    wall's layers warp for themselves gives end effects 4 to 35 times too long. The reference is the slowest pair of the 2D section
    (``SectionSpectrum``, 20 elements along a wall, within 1 % of 10). Thin walls are 1.5 % and 3.5 % off it; the bound is 5 %,
    against the fault's 300 % and more. Two rates of zero (rigid motions) may come back as up to 0.02 per metre."""
    walls = [(0, 1, 0), (1, 2, 0), (2, 3, 1), (3, 0, 1)]
    modes = CrossSectionModes(_analysis(SHAPES["box"][0], walls, [(CARBON, t, plies) for t in (0.006, 0.012)], (0.0, 0.0)))
    rates = gbt_decay_rates(modes.stiffness(3, 0), 3, 0.3)
    slowest = rates[np.abs(rates) > 0.02][0]
    assert abs(complex(abs(slowest.real), abs(slowest.imag)) - solid) < 0.05 * abs(solid)


@pytest.mark.parametrize("plies", [(0.0, 0.0), (20.0, 10.0), (20.0, -10.0)])
@pytest.mark.parametrize("offset", [0.0, 0.5])
def test_a_small_bend_in_a_leg_changes_nothing(plies, offset):
    """A clamped L in torsion, a wall bent by a fraction ``q`` of its length. A warping field that fades to nothing must do nothing: the
    straight L keeps its free twist (a stated limit: what holds a real one is the walls' bending by the rate of the twist), a slightly bent one nearly
    so, and only a real bend holds it. The L with angled plies twisted 1.28 and 1.78 times as much as a free one (D6 GB-021)."""
    def held(q):
        an = _analysis([(0.4, 0.0), (0.2, 0.2 * q), (0.0, 0.0), (0.0, 0.4)], [(0, 1, 0), (1, 2, 0), (2, 3, 1)],
                       [(CARBON, 0.012, plies[:1]), (CARBON, 0.008, plies[1:])], (offset, offset), "faces" if offset else "points")
        return _cantilever([CrossSectionModes(an).stiffness(0, 0)] * 60, 2.0)[5, 5] / (2.0 * an.flexibility[5, 5])

    twist = [held(q) for q in (0.0, 1e-5, 1e-4, 1e-3, 1e-1)]
    np.testing.assert_allclose(twist[:4], 1.0, atol=2e-4)          # an off-axis laminate has an end effect of its own, 6e-5 here
    assert 0.5 < twist[4] < 0.9


@every_section
@pytest.mark.parametrize("plies", [(0.0,), (0.0, 45.0)])
def test_the_number_of_elements_does_not_matter(junctions, plies):
    """One, four and eight elements per wall of a box with thick caps inside their lines. On such a box the flapwise shear entry grew by 23 %
    from one to four with the walls ending at each other's faces (D6 GB-014). They settle: the bound is 1 % from one element and 0.1 % from four."""
    held = [np.diag(CrossSectionModes(_analysis(SHAPES["box"][0], [(0, 1, 0), (1, 2, 1), (2, 3, 2), (3, 0, 1)],
                                                [(CARBON, 0.03, plies), (CARBON, 0.01, plies), (CARBON, 0.03, plies)], (0.5, 0.25, 0.5), junctions, n)).stiffness(0, 0))[:6]
            for n in (1, 4, 8)]
    np.testing.assert_allclose(held[0], held[2], rtol=1e-2)
    np.testing.assert_allclose(held[1], held[2], rtol=1e-3)


def test_a_channel_does_not_feel_a_nanometre_of_offset():
    """Walls of +45/-45 degrees end at each other's faces, their laminates a little off the lines or not at all (D6 GB-014, GB-017)."""
    def held(offset):
        an = _analysis([(0.3, -0.2), (0.0, -0.2), (0.0, 0.2), (0.3, 0.2)], [(0, 1, 0), (1, 2, 0), (2, 3, 0)], [(CARBON, 0.01, (45.0, -45.0))],
                       (offset,), "faces")
        return _cantilever([CrossSectionModes(an).stiffness(0, 0)] * 60, 2.0)[5, 5] / (2.0 * an.flexibility[5, 5])

    np.testing.assert_allclose([held(f) for f in (1e-7, 1e-5, 1e-3)], held(0.0), rtol=2e-3)


@every_ply
@pytest.mark.parametrize("shape, exact", [("box", 1e-6), ("open", 1e-6), ("two cells", 2e-2)])
def test_the_lines_of_the_section_do_not_matter(shape, exact, plies):
    """One section on its walls' mid-planes and on lines off them (D6 GB-008, GB-015, GB-017). Two walls at a joint: round-off. Where a web meets a cap
    its flow enters the cap at the cap's line, which the two drawings have at two places: the size of the offset over the web's height."""
    rng = np.random.default_rng([7, sorted(PLIES).index(plies)])
    points, walls = SHAPES["two cells" if shape == "two cells" else "box"]
    walls = [(a, b, (0, 0, 1, 2, 2, 3, 4)[i] if shape == "two cells" else i) for i, (a, b) in enumerate(walls)][:3 if shape == "open" else None]
    stacks = [(CARBON, rng.uniform(0.004, 0.02), PLIES[plies](rng)) for _ in range(5)]
    shift = rng.uniform(-0.5, 0.5, 5)
    shift[4] = 0.0                                             # the web stays on its mid-plane
    ends = []
    for n, p in enumerate(points):                             # to where the lines of its walls meet
        rows, sides = [], []
        for a, b, k in walls:
            if n in (a, b):
                t = (np.array(points[b]) - points[a]) / np.linalg.norm(np.array(points[b]) - points[a])
                rows.append([-t[1], t[0]])
                sides.append(-shift[k] * stacks[k][1])
        ends.append(np.array(p) + (np.linalg.lstsq(np.array(rows), np.array(sides), rcond=1e-12)[0] if rows else 0.0))
    used = max(k for *_, k in walls) + 1
    mid = _analysis(points, walls, stacks[:used], (0.0,) * used, "faces" if shape == "two cells" else "points")
    off = _analysis(ends, walls, stacks[:used], shift[:used], "faces")
    if np.abs(_scaled(off.flexibility, mid.flexibility) - _scaled(mid.flexibility)).max() > exact:
        pytest.xfail("the 6 x 6 itself depends on the lines here (D6 TW-012, issue 547)")
    (K, p), (other, q) = ((m.stiffness(0, 0), m.n_warping(0)) for m in map(CrossSectionModes, (mid, off)))
    assert p == q
    # the plane that shears are measured from is the average of the walls' lines, so compare the flexibility of the held section
    held, ref = (_cantilever([k] * 20, 0.5) for k in (other, K))
    np.testing.assert_allclose(_scaled(held, ref), _scaled(ref), rtol=0, atol=exact)


@pytest.mark.parametrize("slit, count", [(True, 3), (False, 2)])
def test_a_tube_has_a_torsional_warping_only_when_it_is_slit(slit, count):
    at = 2.0 * np.pi * np.arange(17) / 16
    points = np.column_stack([0.5 * np.cos(at), 0.5 * np.sin(at)])
    points[-1, 1] -= 0.004
    walls = [(i, i + 1 if slit else (i + 1) % 16, 0) for i in range(16)]
    assert CrossSectionModes(_analysis(points if slit else points[:-1], walls, [(CARBON, 0.005, (0.0,))], (0.0,))).n_sv_warping == count


@every_section
@pytest.mark.parametrize("plies", [(0.0,), (20.0,), (20.0, -45.0), (30.0, -30.0, -30.0, 30.0)])
def test_a_strip_twists_alike_whichever_way_it_lies(plies, junctions):
    """It carries no shear force across itself, which is left out and not divided by. Round-off."""
    twist = []
    for turn in (0.0, 0.3, 0.7, 1.4):
        end = 0.5 * np.array([np.cos(turn), np.sin(turn)])
        K = CrossSectionModes(_analysis([-end, end], [(0, 1, 0)], [(CARBON, 0.00875, plies)], (0.0,), junctions)).stiffness(1, 0)
        assert np.isfinite(K).all()
        twist.append(K[5, 5])
    assert twist == pytest.approx([twist[0]] * 4, rel=1e-6)


#: Clamped channels, 1.2 m, web 0.12 m: wall, flange, Poisson's ratio and the turn of a flange's chord less the web's [rad] a quarter from the clamp
#: per 20 N m, with a rigid tip and with one that only keeps its shape. Folded plates, ``benchmarks/gbt_channel_distortion``
DISTORTION = [(0.002, 0.10, 0.3, 2.5223e-4, 7.2551e-4), (0.004, 0.14, 0.3, 7.1116e-5, 2.0407e-4),
              (0.002, 0.10, 0.0, 4.1341e-4, 1.1960e-3), (0.004, 0.14, 0.0, 1.1193e-4, 3.2239e-4)]


@pytest.mark.parametrize("wall, flange, nu, rigid, warps", DISTORTION)
def test_the_twist_that_changes_along_a_channel_bends_its_walls(wall, flange, nu, rigid, warps):
    """Where the warping lags the twist rate changes, which bends the walls along the beam and by Poisson's ratio in the section too (D6 GB-010).
    Without it the distortion is 24 to 28 % too large, and right where Poisson's ratio is zero. The bound of 2 % is for what GBT leaves out,
    the shear of a distortion's own membrane: at half the length, four flanges, that is up to 60 % of a much smaller turn."""
    points = [(flange, -0.06), (0.0, -0.06), (0.0, 0.06), (flange, 0.06)]
    shear = 70e9 / (2 + 2 * nu)
    an = _analysis(points, [(0, 1, 0), (1, 2, 0), (2, 3, 0)], [(card_from_constants(70e9, 70e9, shear, nu + 1e-9, shear, shear, 2700.0), wall, (0.0,))], (0.0,), n_sub=4)
    modes = CrossSectionModes(an)
    fields = [modes.mode(k) for k in range(8)]
    tip, foot, head = (int(np.argmin(np.linalg.norm(fields[0]["xy"] - np.array(p), axis=1))) for p in points[:3])
    turn = np.array([(f["dz"][tip] - f["dz"][foot]) / flange + (f["dy"][head] - f["dy"][foot]) / 0.12 for f in fields])
    K = modes.stiffness(8, 0)
    for held, ref in ((True, rigid), (False, warps)):
        assert 20.0 * abs(turn @ _torque(K, 8, 1.2, held)[1]) == pytest.approx(ref, rel=0.02)


@pytest.mark.parametrize("offset, depth", [(0.5, 0.35), (0.0, 0.315)])
def test_a_box_with_thick_caps_twists_less_when_it_is_clamped(offset, depth):
    """The box of D6 GB-010: 12 m, 70 mm caps drawn on their outer faces or through their middle. The first twisted 4 % more
    than its solid model once."""
    an = _analysis([(-0.7, -depth), (0.7, -depth), (0.7, depth), (-0.7, depth)], [(0, 1, 0), (1, 2, 1), (2, 3, 0), (3, 0, 1)],
                   [(ALUMINIUM, 0.07, (0.0,)), (ALUMINIUM, 0.02, (0.0,))], (offset, 0.0), "faces")
    twist = _torque(CrossSectionModes(an).stiffness(3, 0), 3, 12.0, True)[0] / (12.0 * an.flexibility[5, 5])
    assert 0.995 < twist < 1.0


@pytest.mark.parametrize("wall", [0.002, 0.01, 0.03])
def test_an_i_beam_twists_as_a_benscoter_beam(wall):
    """One warping field that a torque drives is Benscoter's (D6 GB-011). There the amplitude bends the walls, here the twist that follows it: 1e-4
    apart at a wall of a tenth of the depth, which falls with the square of the wall."""
    points = [(-0.1, 0.15), (0.0, 0.15), (0.1, 0.15), (-0.1, -0.15), (0.0, -0.15), (0.1, -0.15)]
    an = _analysis(points, [(0, 1, 0), (1, 2, 0), (3, 4, 0), (4, 5, 0), (1, 4, 0)], [(ALUMINIUM, wall, (0.0,))], (0.0,))
    turn = np.eye(8)[[0, 1, 2, 3, 4, 5, 7, 6]]                         # from [psi, b', b] to [psi, d, b'], d = b - phi
    turn[6, 5] = -1.0
    benscoter = _torque(turn.T @ an.benscoter_stiffness @ turn, 0, 2.0, False)[0]
    assert _torque(CrossSectionModes(an).stiffness(0, 0), 0, 2.0, False)[0] == pytest.approx(benscoter, rel=0.12 * wall**2 + 1e-8)


def _blunt_wedge(off, thickness, plies, size=1.0):
    """A wedge whose skins touch ahead of its short base. ``off``: the skins' offset in thicknesses, the lines moved so that the body stays."""
    walls, ends = [(0, 3, 1), (3, 2, 0), (2, 1, 1), (1, 0, 0)], []
    points = size * np.array([(-0.5, -0.15), (0.7, -0.005), (0.7, 0.005), (-0.5, 0.15)])
    for n, p in enumerate(points):                             # to where the lines of its walls meet
        there = [((points[b] - points[a]) / np.linalg.norm(points[b] - points[a]), k) for a, b, k in walls if n in (a, b)]
        ends.append(p + np.linalg.solve([[-t[1], t[0]] for t, _ in there], [-off * thickness if k == 0 else 0.0 for _, k in there]))
    an = _analysis(ends, walls, [(CARBON, thickness, plies), (CARBON, 0.004, plies)], (off, 0.0), "faces" if off else "points", edges=((1, 2),))
    assert an._contacts
    return CrossSectionModes(an)


@pytest.mark.parametrize("taper", [False, True])
@pytest.mark.parametrize("plies", [(0.0,), (45.0, -20.0)])
def test_skins_that_touch_lag_alike_on_any_lines(plies, taper):
    """The tip of a short clamped wedge, 12 mm skins drawn on their middle and on their outer faces, straight or smaller by a fifth per
    metre. Without the shear across the skins it moves 1 to 7 %. The line across runs between the skins' lines, not their faces: 3e-3."""
    def section(off, x=0.0):
        return _blunt_wedge(off, 0.012 * (1.0 - 0.5 * x), plies, 1.0 - 0.2 * x)

    ref, tip = (_cantilever([TaperedCrossSectionModes([section(off, k * 0.02) for k in range(-2, 3)], 0.02).stiffness(0) if taper
                             else section(off).stiffness(0)] * 40, 0.6) for off in (0.0, -0.5))
    np.testing.assert_allclose(_scaled(tip, ref), _scaled(ref), rtol=0, atol=3e-3)


@pytest.mark.parametrize("n_shear", [0, 2])
@pytest.mark.parametrize("kind, h", [("thickness", 1e-6), ("angle", 0.01)])
def test_the_layup_derivative_where_skins_touch(kind, h, n_shear):
    """Numerics: against rebuilt sections, of what does not hang on the fields' basis: the stiffness with the warping free, and with
    ``b'`` held at zero. A ply moves how far the skins touch, 7 mm here, which
    the derivative takes by a difference of its own: 1e-6."""
    parameter, base = LayupParameter(1, 1, kind), _blunt_wedge(0.0, 0.012, (45.0, -20.0))

    def values(modes, dK=None):
        K, p = modes.stiffness(0, n_shear), modes.n_warping(n_shear)
        for kept in (np.arange(len(K)), np.r_[:6, 6 + p:6 + 2 * p]):
            A = K[np.ix_(kept, kept)]
            T = np.vstack([np.eye(6), -np.linalg.solve(A[6:, 6:], A[6:, :6])])
            yield T.T @ (A if dK is None else dK[np.ix_(kept, kept)]) @ T

    def rebuilt(step):
        an = base.analysis
        return CrossSectionModes(ThinWalledSectionAnalysis(an.section, {**an.laminates, 1: an.laminates[1].with_ply_change(1, kind, step)},
                                                           junctions=an.junctions, hoop="restrained"))

    dK = _engine_gbt_section_derivative(base, _engine_section_derivative(base.analysis, parameter), 0, n_shear)[0]
    changed = [list(values(rebuilt(k * h))) for k in (-2, -1, 1, 2)]
    for i, (got, ref) in enumerate(zip(values(base, dK), values(base))):
        want = (changed[0][i] - 8.0 * changed[1][i] + 8.0 * changed[2][i] - changed[3][i]) / (12.0 * h)
        np.testing.assert_allclose(_scaled(got, ref), _scaled(want, ref), rtol=0, atol=1e-6 * np.abs(_scaled(want, ref)).max())


# ---------------------------------------------------------------------------- sections that change along the beam
def _stations(one, move, step=0.05):
    """Five stations about ``one``, whose points go to ``move(point, x)``."""
    return TaperedCrossSectionModes([CrossSectionModes(ThinWalledSectionAnalysis(
        MidlineGeometry({i: tuple(move(np.array(p), k * step)) for i, p in one.section.points.items()}, one.section.walls, touching=one.section.touching),
        one.laminates, junctions=one.junctions, hoop="restrained", n_sub=one.n_sub)) for k in (-2, -1, 0, 1, 2)], step)


def _shrink(p, x):
    return p * (1.0 + np.array([-0.2, -0.1]) * x) + x * np.array([0.05 * p[1], 0.03])


@every_section
@every_ply
@pytest.mark.parametrize("shape", ["box", "L", "Z", "two cells", "wedge, touching"])
def test_equal_stations_and_steady_tapers(shape, plies, junctions):
    """Five equal stations are a straight beam, to round-off. A section that shrinks 0.2 per metre has no negative energy."""
    one = _random(5, shape, plies, junctions)
    m = 0 if shape in "LZ" and junctions == "faces" else 1        # a mode of no stiffness comes first there (D6 GB-022, issue 595)
    K = CrossSectionModes(one).stiffness(m, 0)
    np.testing.assert_allclose(_scaled(_stations(one, lambda p, x: p).stiffness(m, 0), K), _scaled(K), rtol=0, atol=1e-9)
    assert np.linalg.eigvalsh(_scaled(_stations(one, _shrink).stiffness(m, 0)))[0] > -1e-9


@pytest.mark.parametrize("plies", ["off-axis", "unsymmetric"])
@pytest.mark.parametrize("shape", ["box", "L", "T", "I", "Z", "two cells", "wedge, touching"])
def test_a_tapered_section_does_not_hang_on_the_free_constant(monkeypatch, shape, plies):
    """What is left to the beam's shear strains is a field up to a constant. Where the change of its average is left out,
    the held stiffness moves by up to 1e-3 with that constant. The bound is the solves' round-off."""
    fit = WarpingLag._layer_fit
    held = []
    for constant in (0.0, 1.0):
        monkeypatch.setattr(WarpingLag, "_layer_fit", lambda self, c=constant: fit(self) - c * fit(self)[-1])
        held.append(_stations(_random(6, shape, plies), _shrink).stiffness(0)[:6, :6])
    np.testing.assert_allclose(_scaled(held[1], held[0]), _scaled(held[0]), rtol=0, atol=1e-7)


@pytest.mark.parametrize("shape, narrower, thinner", [("Z", 0.2, 0.0), ("Z", 0.0, 1.0), ("box", 0.2, 0.0), ("L", 0.0, 1.0)])
def test_the_lines_of_a_tapered_section_do_not_matter(shape, narrower, thinner):
    """One tapered body with its lines on the walls' mid-planes and on their faces, narrower or thinner by these shares per metre: the tip
    compliance of a short clamped beam. The bound is second order in the taper. With the changing average taken off without its
    warping the lines moved it by 0.3 %, 5 %, 0.01 % and 0.2 % in the four cases."""
    points, walls = SHAPES[shape]
    walls = [(a, b, 0) for a, b in walls]
    found = []
    for on in (0.0, 0.5):
        five = []
        for x in (-0.04, -0.02, 0.0, 0.02, 0.04):
            t, at, ends = 0.012 * (1.0 - thinner * x), [np.array(p) * (1.0 - narrower * x, 1.0 - 2.0 * narrower * x) for p in points], []
            for n, p in enumerate(at):                     # to where the lines of its walls meet
                along = [(at[b] - at[a]) / np.linalg.norm(at[b] - at[a]) for a, b, _ in walls if n in (a, b)]
                rows, sides = [[-u[1], u[0]] for u in along], [-on * t for _ in along]
                ends.append(p + np.linalg.lstsq(np.array(rows), np.array(sides), rcond=1e-12)[0])
            five.append(CrossSectionModes(_analysis(ends, walls, [(CARBON, t, (20.0,))], (on,), "faces")))
        found.append(_cantilever([TaperedCrossSectionModes(five, 0.02).stiffness(0)] * 20, 1.0))
    np.testing.assert_allclose(_scaled(found[1], found[0]), _scaled(found[0]), rtol=0, atol=5e-4)


@pytest.mark.parametrize("plies", ["isotropic", "off-axis", "balanced"])
def test_points_that_slide_along_a_wall_change_nothing(plies):
    """A straight box with a joint in the middle of each cap that slides along it: still the straight box. The amplitudes of a uniform beam give the
    6 x 6; what is left falls with the cube of the rate in a section with unlike walls, here at 0.1 per metre under 1e-4."""
    rng = np.random.default_rng(3)
    points = [(-0.5, -0.15), (0.0, -0.15), (0.5, -0.15), (0.5, 0.15), (0.0, 0.15), (-0.5, 0.15)]
    walls = [(0, 1, 0), (1, 2, 0), (2, 3, 1), (3, 4, 2), (4, 5, 2), (5, 0, 3)]
    one = _analysis(points, walls, [(ALUMINIUM if plies == "isotropic" else CARBON, rng.uniform(0.004, 0.02), PLIES[plies](rng)) for _ in range(4)], (0.0,) * 4)
    tapered = _stations(one, lambda p, x: p + np.array([0.1 * x if abs(p[0]) < 0.1 else 0.0, 0.0]))
    b, rate = tapered.modes._warping_lag.beam_amplitudes(tapered.modes.n_warping(0))
    follow = np.vstack([np.eye(6), rate, b])
    np.testing.assert_allclose(_scaled(follow.T @ tapered.stiffness(0) @ follow, one.stiffness), _scaled(one.stiffness), rtol=0, atol=1e-4)


#: Clamped channels, 6 mm, isotropic with ``nu`` = 0: flanges, half depth and place of the web at ``x``; tip deflections per unit ``V_y`` and ``V_z`` and
#: twist per unit torque of a 3D body (20-node bricks in one layer, 30 along the beam) whose sections keep their shape in their plane and warp freely
CHANNELS = {"straight": (lambda x: (0.15, 0.2, 0.0), (6.80610634e-07, 1.91995209e-06, 2.30806884e-05)),
            "both sides shrink": (lambda x: (0.15 * (1 - 0.25 * x), 0.2 * (1 - 0.25 * x), 0.0), (1.10643672e-06, 2.78315758e-06, 1.31667197e-04)),
            "flanges shrink": (lambda x: (0.15 * (1 - 0.3 * x), 0.2, -0.045 * x), (1.19363067e-06, 2.61179527e-06, 4.00650589e-05))}


@pytest.mark.parametrize("case", CHANNELS)
def test_a_tapered_channel_follows_a_solid_body(case):
    """Elements joined at the stations they share, as ``align_gbt_pair`` joins them. All of the straight channel's own 3 % are there without a taper; with one the
    bound is 4 %. Sections in steps are 52 % and 67 % off, and elements that share all six force amplitudes at a node 7 times."""
    dimensions, body = CHANNELS[case]
    n, length = 16, 2.0

    def cut(x):
        b, h, y = dimensions(x)
        return CrossSectionModes(_analysis([(y + b, -h), (y - b, -h), (y - b, h), (y + b, h)], [(0, 1, 0), (1, 2, 0), (2, 3, 0)],
                                           [(card_from_constants(70e9, 70e9, 35e9, 1e-9, 35e9, 35e9, 2700.0), 0.006, (0.0,))], (0.0,)))

    cuts, sections, last = [cut(k * length / n / 2) for k in range(2 * n + 1)], [], None
    for k in range(1, 2 * n, 2):
        tapered = TaperedCrossSectionModes([cuts[min(max(k + o, 0), 2 * n)] for o in (-2, -1, 0, 1, 2)], length / n / 2)
        first, second = (f.warping for f in tapered.ends(0))
        turn = np.eye(first.shape[1]) if last is None else metric_turn(last.T, first.T)[0]
        last = second @ turn.T
        p, Q = len(turn), np.eye(6 + 2 * len(turn))
        Q[6:6 + p, 6:6 + p] = Q[6 + p:, 6 + p:] = turn.T
        sections.append(Q.T @ tapered.stiffness(0) @ Q)
    np.testing.assert_allclose(np.diag(_cantilever(sections, length))[3:], body, rtol=0.04)


@pytest.mark.parametrize("turn", [0.1, 0.2, 1.0])
def test_a_field_that_hardly_lags_is_carried_to_round_off(turn):
    """D6 GB-031. The forces of the fields carry their own field and no other. The fourth field of this cross-ply channel comes with the
    turn of one ply and lags by next to nothing. Normal equations left up to 7e-5 there; the bound is the solves' round-off."""
    points = [(0.1, -0.06), (0.0, -0.06), (0.0, 0.06), (0.1, 0.06)]
    stacks = [(CARBON, 4e-3, [0.0, 90.0 + turn, 0.0]), (CARBON, 4e-3, [0.0, 90.0, 0.0])]
    lag = CrossSectionModes(_analysis(points, [(0, 1, 0), (1, 2, 1), (2, 3, 0)], stacks, (0.0, 0.0)))._warping_lag
    assert lag.forces.shape[1] == 4
    np.testing.assert_allclose(lag.carried @ lag.forces, np.eye(4), rtol=0, atol=1e-9)
