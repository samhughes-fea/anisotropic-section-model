"""The shear stiffness of the torsional warping of thin walls whose laminates lie off their lines (D6 GB-015), and its couplings with
the beam strains (D6 GB-017): R4 section 3.1.

Numerics: one section drawn on two sets of lines, definiteness, derivatives against rebuilt sections. Code to code: the 2D section."""
import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _engine_section_derivative
from anisotropic_section_model.thin_walled.stress_derivative import _with_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)


def _stack(card, thickness, angles, offset=0.0):
    return WallLaminate([make_ply(card, thickness / len(angles), a) for a in angles], offset=offset)


def _spar(lean=0.0):
    """Two caps 1.4 m wide, 0.66 m apart, and two webs."""
    points = {1: (-0.7, -0.33), 2: (-0.3 - lean, -0.33), 3: (0.3 - lean, -0.33), 4: (0.7, -0.33),
              5: (0.7, 0.33), 6: (0.3 + lean, 0.33), 7: (-0.3 + lean, 0.33), 8: (-0.7, 0.33)}
    pairs = [(1, 2, 1), (2, 3, 1), (3, 4, 1), (5, 6, 1), (6, 7, 1), (7, 8, 1), (2, 7, 2), (3, 6, 2)]
    return MidlineGeometry(points, [MidlineWall(i, *p) for i, p in enumerate(pairs, 1)])


def _uneven_box():
    """A box without symmetry of unbalanced plies, its laminates inside its lines."""
    points = {1: (-0.5106, -0.1145), 2: (0.5079, -0.1654), 3: (0.4532, 0.1301), 4: (-0.3983, 0.11)}
    stacks = {1: (CARBON, 0.03, [10]), 2: (GLASS, 0.01, [45, -20]), 3: (CARBON, 0.02, [25]), 4: (GLASS, 0.006, [30])}
    return (MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, i) for i in range(1, 5)]),
            {i: _stack(card, t, a, 0.5 * t) for i, (card, t, a) in stacks.items()})


def _solid(section, laminates):
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=6, rows_per_ply=1)).benscoter_stiffness


def _scaled(K, ref):
    d = np.sqrt(np.diag(ref))
    return K / np.outer(d, d)


@pytest.mark.parametrize("junctions, tol", [("points", 0.02), ("faces", 0.03)])
@pytest.mark.parametrize("cap, lean", [((0.07, [0], 0.035), 0.0), ((0.07, [0], 0.0), 0.0), ((0.07, [0], 0.035), 0.25),
                                       ((0.03, [20], 0.015), 0.0), ((0.01, [0], 0.005), 0.0)])
def test_the_warping_shear_of_caps_off_their_lines_is_the_2d_sections(cap, lean, junctions, tol):
    """It was 10 to 25 % too small with thick caps inside their lines. The tolerance is the largest difference with caps on their
    lines, 1.2 and 2.4 %, rounded up: what thin walls are off by without the fault."""
    section, laminates = _spar(lean), {1: _stack(CARBON, *cap), 2: _stack(GLASS, 0.02, [45, -45, -45, 45])}
    K = ThinWalledSectionAnalysis(section, laminates, junctions=junctions).benscoter_stiffness
    assert K[6, 6] == pytest.approx(_solid(section, laminates)[6, 6], rel=tol)


@pytest.mark.parametrize("junctions", ["points", "faces"])
def test_the_couplings_of_laminates_off_their_lines_are_the_2d_sections(junctions):
    """They were up to 0.12 of the diagonal's scale off with walls run to the section points, the default."""
    section, laminates = _uneven_box()
    K, solid = ThinWalledSectionAnalysis(section, laminates, junctions=junctions).benscoter_stiffness, _solid(section, laminates)
    np.testing.assert_allclose(_scaled(K, solid)[6, :6], _scaled(solid, solid)[6, :6], rtol=0, atol=0.015)
    assert K[6, 6] == pytest.approx(solid[6, 6], rel=0.04)


def _drawings(rng, closed, plies):
    """One section of walls 4 to 30 mm thick, drawn on its mid-planes and on lines beside them."""
    depth = rng.uniform(0.2, 0.5)
    P = np.array([(x, y * depth) for x, y in ((-0.5, -0.5), (0.5, -0.5), (0.5, 0.5), (-0.5, 0.5))]) * rng.uniform(0.8, 1.2, (4, 2))
    walls = [(0, 1), (1, 2), (2, 3), (3, 0)][:4 if closed else 3]
    stacks = [(CARBON if rng.integers(2) else GLASS, rng.uniform(0.004, 0.03), plies) for _ in walls]
    off = [t * rng.uniform(-0.5, 0.5) for _, t, _ in stacks]
    along = np.array([(P[j] - P[i]) / np.linalg.norm(P[j] - P[i]) for i, j in walls])
    normal = np.column_stack([-along[:, 1], along[:, 0]])

    def drawn(off, junctions):
        moved = {}
        for n, p in enumerate(P):                 # to where the lines of its walls meet
            at = [k for k, w in enumerate(walls) if n in w]
            moved[n + 1] = tuple(p + np.linalg.lstsq(normal[at], -np.array([off[k] for k in at]), rcond=None)[0])
        section = MidlineGeometry(moved, [MidlineWall(k + 1, i + 1, j + 1, k + 1) for k, (i, j) in enumerate(walls)])
        return ThinWalledSectionAnalysis(section, {k + 1: _stack(*s, off[k]) for k, s in enumerate(stacks)}, junctions=junctions)

    return drawn([0.0] * len(off), "points"), drawn(off, "faces")


@pytest.mark.parametrize("plies", [[0.0], [30.0, -30.0, -30.0, 30.0], [20.0], [0.0, 45.0]], ids=str)
@pytest.mark.parametrize("closed", [True, False], ids=["box", "channel"])
def test_a_section_does_not_depend_on_its_lines(closed, plies):
    """To round-off. The shear stiffness differed by up to 10 % between two drawings."""
    for seed in range(4):
        mid, off = _drawings(np.random.default_rng(seed), closed, plies)
        ref = mid.benscoter_stiffness
        np.testing.assert_allclose(_scaled(off.benscoter_stiffness, ref), _scaled(ref, ref), rtol=0, atol=1e-9)


@pytest.mark.parametrize("b", [0.95, 0.5])
@pytest.mark.parametrize("angle", [0.0, 20.0])
def test_a_curve_drawn_beside_its_laminate_warps_as_the_laminate(b, angle):
    """An ellipse of half axes 1 and ``b`` in 24 straight pieces of 20 mm. The nearly round one was 32 % too stiff with its line 10 mm off.
    0.1 %: the walls beside the laminate meet at the pieces' finite angle."""
    at = 2.0 * np.pi * (np.arange(24) + 0.5) / 24
    P = np.column_stack([np.cos(at), b * np.sin(at)])
    along = np.roll(P, -1, axis=0) - P
    normal = np.column_stack([-along[:, 1], along[:, 0]]) / np.linalg.norm(along, axis=1)[:, None]

    def stiffness(away, junctions):
        points = {i + 1: tuple(p + np.linalg.solve(normal[[i - 1, i]], [-away, -away])) for i, p in enumerate(P)}
        section = MidlineGeometry(points, [MidlineWall(i + 1, i + 1, (i + 1) % 24 + 1, 1) for i in range(24)])
        return ThinWalledSectionAnalysis(section, {1: _stack(CARBON, 0.02, [angle], away)}, junctions=junctions).benscoter_stiffness[6, 6]

    mid = stiffness(0.0, "points")
    assert [stiffness(away, "faces") for away in (-0.01, 0.01)] == pytest.approx([mid, mid], rel=1e-3)


@pytest.mark.parametrize("junctions, hoop", [("points", "free"), ("points", "restrained"), ("points", "deformable"),
                                             ("faces", "restrained"), ("faces", "deformable")])
@pytest.mark.parametrize("plies", [(0.0, 0.0), (5.0, -5.0), (20.0, 10.0), (45.0, 45.0)], ids=str)
@pytest.mark.parametrize("walls", [((1, 0), (0, 2)), ((1, 0), (0, 3), (0, 2)), ((1, 0), (0, 3), (0, 2), (4, 0))], ids=["L", "T", "X"])
def test_the_stiffness_is_never_negative(walls, plies, junctions, hoop):
    """Strips that meet in one point hardly warp, so their shear stiffness is small and a wrong coupling would show."""
    points = {0: (0.0, 0.0), 1: (0.4, 0.0), 2: (0.0, 0.4), 3: (-0.3, 0.0), 4: (0.0, -0.35)}
    section = MidlineGeometry({i: points[i] for i in sorted({i for w in walls for i in w})},
                              [MidlineWall(k, i, j, 2 if {i, j} & {2, 4} else 1) for k, (i, j) in enumerate(walls, 1)])
    for off in ((0.0, 0.0), (0.5, 0.5), (0.5, -0.3)):
        laminates = {1: _stack(CARBON, 0.012, plies[:1], 0.012 * off[0]), 2: _stack(CARBON, 0.008, plies[1:], 0.008 * off[1])}
        K = ThinWalledSectionAnalysis(section, laminates, junctions=junctions, hoop=hoop).benscoter_stiffness
        assert np.linalg.eigvalsh(_scaled(K, K))[0] > 0.0


def _limited_angle():
    """Two strips from one point, whose couplings stop short of equilibrium with a section rigid in its plane."""
    section = MidlineGeometry({1: (0.0, 0.0), 2: (0.4, 0.0), 3: (0.0, 0.4)}, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 1, 3, 2)])
    return section, {1: _stack(CARBON, 0.012, [20]), 2: _stack(CARBON, 0.008, [45, -45])}


def test_the_couplings_of_an_angle_stop_short_of_equilibrium():
    section, laminates = _limited_angle()
    analysis = ThinWalledSectionAnalysis(section, laminates, hoop="free")
    K, turn = analysis.benscoter_stiffness, np.zeros((6, 6))
    turn[1, 4], turn[2, 3] = 1.0, -1.0
    equilibrium = K[7, :6] @ np.linalg.solve(K[:6, :6], turn @ K[:6, :6])
    d = np.sqrt(np.diag(K)[:6])
    assert np.abs((equilibrium - K[6, :6]) / d).max() > 0.01 * np.sqrt(K[6, 6])


@pytest.mark.parametrize("drawing", [_uneven_box, _limited_angle])
@pytest.mark.parametrize("hoop", ["free", "restrained", "deformable"])
@pytest.mark.parametrize("kind, h, tol", [("angle", 0.02, 1e-8), ("thickness", 2e-7, 1e-7)])
def test_layup_derivatives_match_rebuilt_sections(drawing, hoop, kind, h, tol):
    section, laminates = drawing()

    def stiffness(step):
        return ThinWalledSectionAnalysis(section, {**laminates, 1: _with_ply(laminates[1], 0, kind, step)}, hoop=hoop).benscoter_stiffness

    d = _engine_section_derivative(ThinWalledSectionAnalysis(section, laminates, hoop=hoop), LayupParameter(1, 0, kind), benscoter=True)
    rate = (8.0 * (stiffness(h) - stiffness(-h)) - (stiffness(2 * h) - stiffness(-2 * h))) / (12.0 * h)
    ref = stiffness(0.0)
    rate = _scaled(rate, ref)
    np.testing.assert_allclose(_scaled(d.benscoter_stiffness, ref), rate, rtol=0, atol=tol * np.abs(rate).max())


@pytest.mark.parametrize("junctions, hoop", [("points", "free"), ("points", "restrained"), ("points", "deformable"),
                                             ("faces", "restrained"), ("faces", "deformable")])
def test_the_energy_of_a_deviation_is_never_negative_on_random_strips(junctions, hoop):
    """Two to four strips from one point, any plies, half of the laminates off their lines, with the beam strains free. The equilibrium
    couplings made 5 % of them negative with a section rigid in its plane, by up to half of ``GJ``. The bound is round-off."""
    rng, lowest = np.random.default_rng(5), []
    while len(lowest) < 60:
        angles = np.sort(rng.uniform(0.0, 2.0 * np.pi, int(rng.integers(2, 5))))
        points = {1: (0.0, 0.0), **{i: tuple(rng.uniform(0.1, 0.5) * np.array([np.cos(a), np.sin(a)])) for i, a in enumerate(angles, 2)}}
        laminates = {}
        for i in range(1, len(points)):
            t, plies = rng.choice([0.002, 0.01, 0.03]), rng.choice([0.0, 10.0, 20.0, 45.0, 90.0, -20.0, -45.0], int(rng.integers(1, 4)))
            laminates[i] = _stack(CARBON, t, plies, t * rng.uniform(-0.5, 0.5) * rng.integers(2))
        section = MidlineGeometry(points, [MidlineWall(i, 1, i + 1, i) for i in laminates])
        K = ThinWalledSectionAnalysis(section, laminates, junctions=junctions, hoop=hoop).benscoter_stiffness
        d = np.sqrt(np.diag(K)[:6])
        coupling = K[6, :6] / d
        lowest.append((K[6, 6] - coupling @ np.linalg.solve(K[:6, :6] / np.outer(d, d), coupling)) / K[5, 5])
    assert min(lowest) > -1e-9
