"""The Benscoter section of walls that end at each other's faces (``junctions="faces"``): the arms and buried ends of its warping (D6 GB-020).

Numerics (axes, elements along the walls, definiteness) to round-off, and code to code with the 2D section."""
import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
TWO_CELLS = ({1: (0.0, 0.0), 2: (0.3, 0.0), 3: (0.9, 0.0), 4: (0.9, 0.4), 5: (0.35, 0.3), 6: (0.0, 0.2)},
             [(1, 2, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 1), (6, 1, 2), (2, 5, 2)])
TEE = ({1: (-0.3, 0.0), 2: (0.02, 0.0), 3: (0.3, 0.0), 4: (0.05, 0.4)}, [(1, 2, 1), (2, 3, 1), (2, 4, 2)])
METAL = {1: WallLaminate.isotropic(70e9, 0.3, 0.012), 2: WallLaminate.isotropic(70e9, 0.3, 0.008)}
PLIES = {1: WallLaminate([make_ply(CARBON, 0.012, 20.0)], offset=0.004), 2: WallLaminate([make_ply(GLASS, 0.004, a) for a in (45.0, -20.0)], offset=0.001)}


def _section(shape, move=(0.0, 0.0), turn=0.0):
    points, walls = shape
    c, s = np.cos(turn), np.sin(turn)
    at = {i: (y + move[0], z + move[1]) for i, (y, z) in points.items()}
    return MidlineGeometry({i: (c * y - s * z, s * y + c * z) for i, (y, z) in at.items()},
                           [MidlineWall(i, *w) for i, w in enumerate(walls, 1)])


def _faces(section, laminates, **options):
    return ThinWalledSectionAnalysis(section, laminates, junctions="faces", **options)


@pytest.mark.parametrize("laminates", [METAL, PLIES], ids=["metal", "plies"])
@pytest.mark.parametrize("move, turn", [((-0.4, -0.2), 0.0), ((3.0, -2.0), 0.0), ((3.0, -2.0), 1.1)])
def test_the_warping_does_not_depend_on_the_axes(laminates, move, turn):
    """D6 GB-020: the shear stiffness was 27 times as large with the metal section 3 m and 2 m away."""
    here, there = (_faces(_section(TWO_CELLS, *at), laminates) for at in (((0.0, 0.0), 0.0), (move, turn)))
    np.testing.assert_allclose(there.benscoter_stiffness[6:, 6:], here.benscoter_stiffness[6:, 6:],
                               rtol=1e-7, atol=1e-7 * here.benscoter_stiffness[7, 7])
    assert there.warping_constant == pytest.approx(here.warping_constant, rel=1e-7)
    assert there.omega_at(1, 0.1) == pytest.approx(here.omega_at(1, 0.1), rel=1e-6)
    # what d and its rate do with all beam strains free: the stiffness without the axes in it
    free = [an.benscoter_stiffness for an in (here, there)]
    free = [K[6:, 6:] - K[6:, :6] @ np.linalg.solve(K[:6, :6], K[:6, 6:]) for K in free]
    np.testing.assert_allclose(free[1], free[0], rtol=1e-6, atol=1e-6 * free[0][1, 1])


def test_walls_centred_on_their_lines_give_what_the_joints_give():
    """Thin metal walls: the feet of 8 mm webs in 12 mm walls are 0.4 % of the shear stiffness and 0.1 % of the warping stiffness."""
    faces, points = _faces(_section(TWO_CELLS), METAL), ThinWalledSectionAnalysis(_section(TWO_CELLS), METAL)
    np.testing.assert_allclose(np.diag(faces.benscoter_stiffness)[6:], np.diag(points.benscoter_stiffness)[6:], rtol=0.005)
    d = np.sqrt(np.diag(faces.benscoter_stiffness))
    assert np.abs(faces.benscoter_stiffness[6, :6] / d[:6] / d[6]).max() < 1e-9


def test_a_section_that_does_not_warp_has_no_warping_shear():
    """The walls of a T run through one point. It had up to thousands of times the T's torsional stiffness, by the axes."""
    an = _faces(_section(TEE, (2.0, -2.0)), METAL)
    assert an.benscoter_stiffness[6, 6] < 1e-4 * an.stiffness[5, 5]


@pytest.mark.parametrize("laminates", [METAL, PLIES], ids=["metal", "plies"])
def test_more_elements_along_a_wall_do_not_stiffen_the_warping(laminates):
    """The shear stiffness grew by up to 31 % and the warping stiffness by 24 %. What is left of the second, 0.9 % with plies, is a
    step in the web's foot, which the section's own 6 x 6 has too: the foot's flow enters the wall over one element or over more."""
    one, many = (_faces(_section(TWO_CELLS), laminates, n_sub=n).benscoter_stiffness for n in (1, 16))
    assert many[6, 6] == pytest.approx(one[6, 6], rel=1e-3)
    assert many[7, 7] == pytest.approx(one[7, 7], rel=0.01)
    d = np.sqrt(np.diag(many))
    assert np.linalg.eigvalsh(many / np.outer(d, d))[0] > 0.0


def test_the_couplings_are_the_2d_sections():
    """The work of the beam strains' stress on the warping deviation, over the diagonal's scale, on a box of unbalanced plies.
    The 2D section has it from its own fields; 0.01 is twice the largest difference, a wall's thickness effect."""
    points = {1: (-0.5106, -0.1145), 2: (0.5079, -0.1654), 3: (0.4532, 0.1301), 4: (-0.3983, 0.11)}
    section = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, i) for i in range(1, 5)])
    stacks = {1: (CARBON, 0.03, [10]), 2: (GLASS, 0.01, [45, -20]), 3: (CARBON, 0.02, [25]), 4: (GLASS, 0.006, [30])}
    laminates = {i: WallLaminate([make_ply(card, t / len(a), x) for x in a], offset=0.5 * t) for i, (card, t, a) in stacks.items()}
    thin = _faces(section, laminates).benscoter_stiffness
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=8, rows_per_ply=1)).benscoter_stiffness
    d = np.sqrt(np.diag(solid))
    np.testing.assert_allclose(thin[6, :6] / d[:6] / d[6], solid[6, :6] / d[:6] / d[6], rtol=0, atol=0.01)


@pytest.mark.parametrize("hoop", ["restrained", "deformable"])
def test_the_stiffness_is_never_negative(hoop):
    """Strips from one point, laminates of any plies, half of them off their lines: such sections hardly warp, and couplings from
    equilibrium alone made the stiffness negative on some with ``hoop="restrained"``. The bound is round-off."""
    rng, lowest = np.random.default_rng(5), []
    while len(lowest) < 60:
        angles = np.sort(rng.uniform(0.0, 2.0 * np.pi, int(rng.integers(2, 5))))
        points = {1: (0.0, 0.0), **{i: tuple(rng.uniform(0.1, 0.5) * np.array([np.cos(a), np.sin(a)])) for i, a in enumerate(angles, 2)}}
        laminates = {}
        for i in range(1, len(points)):
            t, plies = rng.choice([0.002, 0.01, 0.03]), rng.choice([0.0, 10.0, 20.0, 45.0, 90.0, -20.0, -45.0], int(rng.integers(1, 4)))
            laminates[i] = WallLaminate([make_ply(CARBON, t / len(plies), a) for a in plies], offset=t * rng.uniform(-0.5, 0.5) * rng.integers(2))
        section = MidlineGeometry(points, [MidlineWall(i, 1, i + 1, i) for i in laminates])
        K = _faces(section, laminates, hoop=hoop).benscoter_stiffness
        d = np.sqrt(np.diag(K)[:6])
        coupling = K[6, :6] / d
        left = K[6, 6] - coupling @ np.linalg.solve(K[:6, :6] / np.outer(d, d), coupling)       # with the beam strains free
        lowest.append(left / K[5, 5])
    assert min(lowest) > -1e-9
