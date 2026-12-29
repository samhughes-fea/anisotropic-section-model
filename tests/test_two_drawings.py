"""One section drawn on two sets of lines: on its walls' mid-planes, and on lines off them with the laminates' offsets making up
the difference and ``junctions="faces"``. Numerics, on seeded random sections; the reference is the mid-plane drawing.

Straight walls 4 to 30 mm thick on a section 1 m wide and 0.2 to 0.5 m deep, or 4 to 6 mm on a curved outline of 12 pieces. Some have a piece of
wall ``short`` times as long as the wall it is cut from. The laminates are single plies, balanced, off-axis or unsymmetric."""
import numpy as np
import pytest

from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
PLIES = {"straight": lambda rng: [0.0], "balanced": lambda rng: [s * a for a in [rng.choice([10.0, 30.0, 45.0])] for s in (1, -1, -1, 1)],
         "off-axis": lambda rng: [rng.choice([10.0, 20.0, 45.0, -10.0, -30.0])],
         "unsymmetric": lambda rng: [rng.choice([0.0, 20.0, -45.0]), rng.choice([0.0, 45.0, -20.0])]}


def _outline(rng, shape):
    """Points, ``(start, end)`` of the walls and the laminate of each."""
    if shape == "curved":
        t = 2 * np.pi * (np.arange(12) + 0.5) / 12
        return [np.array([0.5 * np.cos(a), 0.15 * np.sin(a) * (1 + 0.2 * np.cos(a))]) for a in t], \
            [(i, (i + 1) % 12) for i in range(12)], [int(i > 5) for i in range(12)]
    depth = rng.uniform(0.2, 0.5)
    points = [np.array([x * rng.uniform(0.9, 1.1), y * depth * rng.uniform(0.7, 1.3)]) for x, y in ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5))]
    walls, laminate = [(0, 1), (1, 2), (2, 3), (3, 0)], [0, 1, 2, 3]
    if shape == "open":
        return points, walls[:3], laminate[:3]
    if shape == "two cells":
        points += [points[0] + 0.4 * (points[1] - points[0]), points[2] + 0.5 * (points[3] - points[2])]
        return points, [(0, 4), (4, 1), (1, 2), (2, 5), (5, 3), (3, 0), (4, 5)], [0, 0, 1, 2, 2, 3, 4]
    return points, walls, laminate


def _drawings(rng, shape, plies, short=0.0, centred=False):
    """The analyses of the mid-plane drawing and of the other."""
    points, walls, laminate = _outline(rng, shape)
    if short:                                   # in line, so that offset lines keep its length
        k = int(rng.integers(len(walls)))
        (i, j), n = walls[k], len(points)
        points += [points[i] + f * (points[j] - points[i]) for f in (0.4, 0.4 + short)]
        walls[k:k + 1], laminate[k:k + 1] = [(i, n), (n, n + 1), (n + 1, j)], [laminate[k]] * 3
    stacks, off = [], []
    for k in range(max(laminate) + 1):
        t, angles, card = rng.uniform(0.004, 0.006 if shape == "curved" else 0.03), PLIES[plies](rng), (CARBON, GLASS)[int(rng.integers(2))]
        stacks.append([make_ply(card, t / len(angles), a) for a in angles])
        off.append(0.0 if centred or k == 4 else t * rng.uniform(-0.5, 0.5))         # a web stays on its mid-plane

    def drawn(off, junctions):
        moved = []
        for n, p in enumerate(points):          # to where the lines of its walls meet, each `off` to the side of its mid-plane
            rows, sides = [], []
            for (i, j), k in zip(walls, laminate):
                if n in (i, j):
                    t = (points[j] - points[i]) / np.linalg.norm(points[j] - points[i])
                    rows.append([-t[1], t[0]])
                    sides.append(-off[k])
            moved.append(p + np.linalg.lstsq(np.array(rows), np.array(sides), rcond=1e-12)[0])
        section = MidlineGeometry({n + 1: tuple(p) for n, p in enumerate(moved)},
                                  [MidlineWall(n + 1, i + 1, j + 1, k + 1) for n, ((i, j), k) in enumerate(zip(walls, laminate))])
        return ThinWalledSectionAnalysis(section, {k + 1: WallLaminate(s, offset=off[k]) for k, s in enumerate(stacks)}, junctions=junctions)

    return drawn([0.0] * len(off), "faces" if shape == "two cells" else "points"), drawn(off, "faces")


def _scaled(K, ref):
    d = np.sqrt(np.diag(ref))
    return K / np.outer(d, d)


#: Largest difference of the 6x6 and of the Benscoter stiffness over the diagonal's scale, and why: round-off of the solve where two walls meet
#: at each joint; the polygon that a curve is drawn by, whose offset is not the curve's; where a web meets a cap, its own flow enters the cap
#: at the line of the cap that the drawing has.
EXACT = {"box": (1e-6, 1e-4), "open": (1e-6, 1e-4), "curved": (1e-3, 2e-2), "two cells": (1e-2, 5e-2)}


@pytest.mark.parametrize("plies", PLIES)
@pytest.mark.parametrize("shape", EXACT)
def test_a_section_does_not_depend_on_its_lines(shape, plies):
    """The GBT entries at held warping amplitudes: 0.1, the largest offset over the smallest depth (R5 section 3.15). They were up to 2.6 times
    too large in the first form of the lag's twist. The shortest piece is 1e-4 of the wall, below the ratio at which its curvature is not read."""
    six, eight = EXACT[shape]
    for seed, short in enumerate((0.0, 2e-3, 5e-4, 1e-4)):
        mid, off = _drawings(np.random.default_rng([seed, len(plies)]), shape, plies, short)
        np.testing.assert_allclose(_scaled(off.stiffness, mid.stiffness), _scaled(mid.stiffness, mid.stiffness), rtol=0, atol=six)
        np.testing.assert_allclose(_scaled(off.benscoter_stiffness, mid.benscoter_stiffness),
                                   _scaled(mid.benscoter_stiffness, mid.benscoter_stiffness), rtol=0, atol=eight)
        held, ref = (CrossSectionModes(an).stiffness(0, 0)[:6, :6] for an in (off, mid))
        np.testing.assert_allclose(_scaled(held, ref), _scaled(ref, ref), rtol=0, atol=0.1)


@pytest.mark.parametrize("plies", PLIES)
@pytest.mark.parametrize("shape", ["box", "open", "curved"])
def test_walls_on_their_mid_planes_meet_the_same_either_way(shape, plies):
    """Nothing to trim and no arms: ``"faces"`` is ``"points"``, to round-off."""
    a, b = _drawings(np.random.default_rng(11), shape, plies, centred=True)
    np.testing.assert_allclose(_scaled(b.benscoter_stiffness, a.benscoter_stiffness), _scaled(a.benscoter_stiffness, a.benscoter_stiffness), rtol=0, atol=1e-9)
    held, ref = (CrossSectionModes(an).stiffness(0, 0)[:6, :6] for an in (b, a))
    np.testing.assert_allclose(_scaled(held, ref), _scaled(ref, ref), rtol=0, atol=1e-8)


@pytest.mark.parametrize("plies", PLIES)
@pytest.mark.parametrize("shape", EXACT)
def test_the_gbt_stiffness_is_never_negative_on_either(shape, plies):
    """The bound is round-off. The modes and one shear-lag mode are in it, whose work on the lag is what could turn it."""
    for an in _drawings(np.random.default_rng(4), shape, plies, short=1e-2):
        modes = CrossSectionModes(an)
        for size in ((0, 1), (3, 1)):
            K = modes.stiffness(*size)
            assert np.linalg.eigvalsh(_scaled(K, K))[0] > -1e-9


@pytest.mark.parametrize("plies", PLIES)
@pytest.mark.parametrize("shape", ["box", "open"])
def test_the_gbt_stiffness_does_not_depend_on_the_axes(shape, plies):
    """The same section with its axes elsewhere: the same strain energy. To round-off."""
    for junctions, one in zip(("points", "faces"), _drawings(np.random.default_rng([3, len(plies)]), shape, plies, 0.0)):
        moved = ThinWalledSectionAnalysis(MidlineGeometry({k: (y + 0.4, z - 0.3) for k, (y, z) in one.section.points.items()}, one.section.walls),
                                          one.laminates, junctions=junctions)
        here, there = (np.vstack([g.Z for g in an._gauss_points]) for an in (one, moved))
        turn = np.linalg.lstsq(there, here, rcond=None)[0]                         # the beam strains about the other axes
        K, other = (CrossSectionModes(an).stiffness(0, 0)[:6, :6] for an in (one, moved))
        np.testing.assert_allclose(_scaled(turn.T @ other @ turn, K), _scaled(K, K), rtol=0, atol=1e-7)


@pytest.mark.parametrize("shape", ["angle", "triangle", "channel"])
def test_the_end_effects_do_not_depend_on_the_direction_of_the_axes(shape):
    """Off-axis plies, where the torque of an angle or a triangle warps it only as the shear forces do (D6 GB-019). They were 32 to 463 m long on
    the angle. Its 0.254 m is that of 0.22.0, before the fault. Round-off."""
    points = {1: (0.4, 0.0), 2: (0.0, 0.0), 3: (0.0, 0.4), 4: (0.4, 0.35)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2)]
    walls += {"angle": [], "triangle": [MidlineWall(3, 3, 1, 1)], "channel": [MidlineWall(3, 3, 4, 1)]}[shape]
    laminates = {1: WallLaminate([make_ply(CARBON, 0.01, 25.0)]), 2: WallLaminate([make_ply(CARBON, 0.006, 10.0)])}
    lengths = []
    for turn in (0.0, 0.6, 1.1):
        R = np.array([[np.cos(turn), -np.sin(turn)], [np.sin(turn), np.cos(turn)]])
        used = {i for w in walls for i in (w.start, w.end)}
        section = MidlineGeometry({i: tuple(R @ points[i]) for i in used}, walls)
        modes = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, hoop="restrained"))
        K, p = modes.stiffness(0, 0), modes.n_warping(0)
        rates = np.linalg.eigvals(np.linalg.solve(K[6:6 + p, 6:6 + p], K[6 + p:, 6 + p:])).real
        lengths.append(np.sort(rates)**-0.5)
    np.testing.assert_allclose(lengths, [lengths[0]] * 3, rtol=1e-6)
    if shape == "angle":
        assert lengths[0][0] == pytest.approx(0.254, abs=5e-4)


def test_a_slit_tube_has_three_warping_fields():
    """One for each shear force and one for the torque, whose warping is nearly that of the shear forces far from the shear centre (D6 GB-018)."""
    at = 2.0 * np.pi * np.arange(17) / 16
    points = np.column_stack([0.5 * np.cos(at), 0.3 * np.sin(at)])
    points[-1, 1] -= 0.004
    section = MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(points)}, [MidlineWall(i, i, i + 1, 1) for i in range(1, 17)])
    analysis = ThinWalledSectionAnalysis(section, {1: WallLaminate([make_ply(CARBON, 0.005, 0.0)])})
    assert CrossSectionModes(analysis).n_sv_warping == 3
