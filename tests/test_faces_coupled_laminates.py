"""Walls that end at each other's faces (``junctions="faces"``) with laminates that couple stretch with shear.

Numerics on seeded random closed sections, and code to code with the 2D section. The random sections have straight walls
of 0.2 to 1 m, 2 to 20 mm thick, some with a web, laminates at any offset, and walls in one to three elements."""
import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
PLIES = {"off-axis": lambda rng, k: [rng.choice([5.0, 10.0, 20.0])] if k < 4 else [45.0, -45.0, -45.0, 45.0],
         "single plies": lambda rng, k: [rng.choice([0.0, 10.0, 45.0])],
         "balanced": lambda rng, k: [s * a for a in [rng.choice([0.0, 10.0, 45.0])] for s in (1, -1, -1, 1)]}


def _random_section(rng, plies, offsets=(0.0, 0.0, 0.5, -0.5, 0.2)):
    """A closed section with a wall of its own laminate on each side, a sharp trailing edge on some, and webs."""
    m = int(rng.integers(2, 4))
    x = np.linspace(-0.5, 0.5, m) + rng.uniform(-0.05, 0.05, m)
    lower = np.column_stack([x, -0.12 + rng.uniform(-0.03, 0.03, m)])
    upper = np.column_stack([x + rng.uniform(-0.04, 0.04, m), 0.12 + rng.uniform(-0.03, 0.03, m)])[::-1]
    edge = [[[0.9, rng.uniform(-0.02, 0.02)]]] if rng.random() < 0.4 else []
    ring = np.vstack([lower, *edge, upper])
    n = len(ring)
    walls = [MidlineWall(i, i, i % n + 1, int(rng.integers(1, 4))) for i in range(1, n + 1)]
    walls += [MidlineWall(n + j, j + 1, n - j, 4) for j in range(1, m - 1)]
    laminates = {}
    for k in range(1, 5):
        t, angles = rng.uniform(0.002, 0.02), PLIES[plies](rng, k)
        laminates[k] = WallLaminate([make_ply((GLASS, CARBON)[k % 2], t / len(angles), a) for a in angles],
                                    offset=t * rng.choice(offsets))
    return MidlineGeometry({i: tuple(p) for i, p in enumerate(ring, 1)}, walls), laminates


def _lowest(K):
    """Smallest eigenvalue of a stiffness with a unit diagonal."""
    d = np.sqrt(np.diag(K))
    return float(np.linalg.eigvalsh(K / np.outer(d, d))[0])


@pytest.mark.parametrize("plies", PLIES)
@pytest.mark.parametrize("junctions", ["faces", "points"])
def test_the_gbt_stiffness_is_never_negative(plies, junctions):
    """The bound is round-off of matrices of 40 or so rows. It was -4 on some of the sections with off-axis plies."""
    rng = np.random.default_rng(3)
    for _ in range(16):
        section, laminates = _random_section(rng, plies)
        an = ThinWalledSectionAnalysis(section, laminates, junctions=junctions, n_sub=int(rng.integers(1, 4)))
        modes = CrossSectionModes(an)
        for size in ((0, 1), (3, 0), (3, 2)):
            assert _lowest(modes.stiffness(*size)) > -1e-9
        assert _lowest(an.benscoter_stiffness) > 0.0


@pytest.mark.parametrize("plies", PLIES)
@pytest.mark.parametrize("junctions", ["faces", "points"])
def test_a_beam_under_constant_moments_and_torque_has_the_6x6(plies, junctions):
    """Without a shear force the warping amplitudes are constant along a uniform beam and free of load: with them solved for,
    the stretch, curvatures and twist are the 6x6's. The shear strains are left out: they follow from what is called the deflection of
    a section that warps. Exact, so the bound is round-off."""
    rng = np.random.default_rng(5)
    for _ in range(6):
        section, laminates = _random_section(rng, plies, offsets=(0.5, -0.5, 0.2, 0.3))
        modes = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, junctions=junctions))
        K, ref = modes.stiffness(0, 1), np.linalg.inv(modes.analysis.stiffness)
        b = np.arange((len(K) + 6) // 2, len(K))
        free = K[:6, :6] - K[:6][:, b] @ np.linalg.solve(K[np.ix_(b, b)], K[b][:, :6])
        d, at = np.sqrt(np.diag(ref)), [0, 1, 2, 5]
        np.testing.assert_allclose((np.linalg.inv(free) / np.outer(d, d))[np.ix_(at, at)], (ref / np.outer(d, d))[np.ix_(at, at)], rtol=0, atol=1e-8)


@pytest.mark.parametrize("plies", PLIES)
def test_walls_on_their_lines_have_no_arms(plies):
    """Laminates on their lines need no arms at the corner of two walls, and the option changes nothing: a held warping amplitude included. Exact."""
    rng = np.random.default_rng(11)
    for _ in range(4):
        laminates = _random_section(rng, plies, offsets=(0.0,))[1]
        points = {i: (x + rng.uniform(-0.05, 0.05), y + rng.uniform(-0.05, 0.05))
                  for i, (x, y) in enumerate([(-0.5, -0.15), (0.5, -0.15), (0.5, 0.15), (-0.5, 0.15)], 1)}
        section = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, i) for i in range(1, 5)])
        for part in (section, MidlineGeometry(points, section.walls[:3])):
            faces, ref = (CrossSectionModes(ThinWalledSectionAnalysis(part, laminates, junctions=j)).stiffness(0, 0) for j in ("faces", "points"))
            d = np.sqrt(np.diag(ref)[:6])
            np.testing.assert_allclose(faces[:6, :6] / np.outer(d, d), ref[:6, :6] / np.outer(d, d), rtol=0, atol=1e-9)


@pytest.mark.parametrize("junctions", ["faces", "points"])
@pytest.mark.parametrize("angles", [[0.0], [20.0], [20.0, -45.0]])
def test_a_flat_strip(junctions, angles):
    """Its walls carry no shear force across it, and it has no plane field that way. At held warping its stretch is its walls'
    with no shear strain: the plies' stiffness times the width, free of hoop force, which is the reference (3 %: they shear and bend a little)."""
    laminate = WallLaminate([make_ply(CARBON, 0.004 / len(angles), a) for a in angles])
    section = MidlineGeometry({1: (-0.3, 0.0), 2: (0.1, 0.0), 3: (0.3, 0.0)}, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)])
    K = CrossSectionModes(ThinWalledSectionAnalysis(section, {1: laminate}, junctions=junctions)).stiffness(2, 0)
    assert np.isfinite(K).all()
    A = laminate.ABD()[:3, :3]
    assert K[0, 0] == pytest.approx(0.6 * float(A[0, 0] - A[0, 1]**2 / A[1, 1]), rel=0.03)


@pytest.mark.parametrize("angles", [[0.0], [30.0, -30.0, -30.0, 30.0], [0.0, 45.0]])
def test_a_strip_twists_alike_whichever_way_it_lies(angles):
    """What a strip does not carry across itself is left out, not divided by: that was round-off, and stopped some balanced strips with an error.
    The reference is the torsional entry of the strip that lies along ``y``. Round-off."""
    laminate = WallLaminate([make_ply(CARBON, 0.00875 / len(angles), a) for a in angles])
    twist = []
    for turn in (0.0, 0.3, 0.7, 1.4):
        end = 0.5 * np.array([np.cos(turn), np.sin(turn)])
        analysis = ThinWalledSectionAnalysis(MidlineGeometry({1: tuple(-end), 2: tuple(end)}, [MidlineWall(1, 1, 2, 1)]), {1: laminate})
        twist.append(CrossSectionModes(analysis).stiffness(1, 0)[5, 5])
    assert twist == pytest.approx([twist[0]] * 4, rel=1e-6)


def test_equal_stations_give_the_prismatic_stiffness():
    section, laminates = _random_section(np.random.default_rng(8), "off-axis")
    modes = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, junctions="faces"))
    K = modes.stiffness(2, 1)
    d = np.sqrt(np.diag(K))
    tapered = TaperedCrossSectionModes([modes] * 5, 0.1).stiffness(2, 1)
    np.testing.assert_allclose(tapered / np.outer(d, d), K / np.outer(d, d), atol=1e-9)


@pytest.mark.parametrize("junctions", ["faces", "points"])
@pytest.mark.parametrize("plies", PLIES)
def test_the_stiffness_of_a_tapered_section_is_never_negative(plies, junctions):
    """Boxes and angles whose walls move at 0.2 per metre. What the energy leaves out is taken on the tapered strains too. The bound is round-off."""
    rng = np.random.default_rng(12)
    for sides in (4, 2, 4, 2):
        section, laminates = _random_section(rng, plies)
        drift = {i: rng.uniform(-0.1, 0.1, 2) - 0.2 * np.array(p) for i, p in section.points.items()}
        walls = section.walls[:sides]
        used = {i for w in walls for i in (w.start, w.end)}
        stations = [CrossSectionModes(ThinWalledSectionAnalysis(
            MidlineGeometry({i: tuple(np.array(section.points[i]) + x * drift[i]) for i in used}, walls), laminates, junctions=junctions))
            for x in (-0.1, -0.05, 0.0, 0.05, 0.1)]
        K = TaperedCrossSectionModes(stations, 0.05).stiffness(2, 0)
        d = np.sqrt(np.diag(K))
        assert np.linalg.eigvalsh(K / np.outer(d, d))[0] > -1e-9


def test_the_benscoter_couplings_are_the_2d_sections():
    """The work of the beam strains' stress on the warping deviation, over the diagonal's scale. The 2D section has it from
    its own fields; 0.01 is twice the largest difference, a wall's thickness effect. It was up to 0.1 off."""
    points = {1: (-0.5106, -0.1145), 2: (0.5079, -0.1654), 3: (0.4532, 0.1301), 4: (-0.3983, 0.11)}
    section = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, i) for i in range(1, 5)])
    stacks = {1: (CARBON, 0.03, [10]), 2: (GLASS, 0.01, [45, -20]), 3: (CARBON, 0.02, [25]), 4: (GLASS, 0.006, [30])}
    laminates = {i: WallLaminate([make_ply(card, t / len(a), x) for x in a], offset=0.5 * t) for i, (card, t, a) in stacks.items()}
    thin = ThinWalledSectionAnalysis(section, laminates, junctions="faces").benscoter_stiffness
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=8, rows_per_ply=1)).benscoter_stiffness
    d = np.sqrt(np.diag(solid))
    np.testing.assert_allclose(thin[6, :6] / d[:6] / d[6], solid[6, :6] / d[:6] / d[6], rtol=0, atol=0.01)
