"""The full taper coupling (``SectionTaper.full``): how a taper couples extension and bending with twist (D6 SA-006, GB-030)."""

import warnings

import numpy as np
import pytest

from anisotropic_section_model import axes
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, solid_section_taper
from anisotropic_section_model.taper_stiffness import stiffness_change
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, SectionTaper, ThinWalledSectionAnalysis,
                                                   WallLaminate, section_derivative)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, section_analysis_derivative
from anisotropic_section_model.thin_walled.taper import section_taper, taper_derivative
from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls, wall_slopes

ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
METAL = {1: WallLaminate([make_ply(ALU, 0.010, 0.0)]), 2: WallLaminate([make_ply(ALU, 0.003, 0.0)])}
PLIES = {1: WallLaminate([make_ply(GLASS, 0.002, a) for a in (45, -45, 0, 0, -45, 45)]),
         2: WallLaminate([make_ply(GLASS, 0.001, a) for a in (45, -45, -45, 45)])}
D = 1e-3
N, MY, MZ, VY, VZ, T = range(6)                # engine frame
DEPTH, WIDTH = (lambda y, z: (0.0, -z)), (lambda y, z: (-(y + 0.2), 0.0))


def box(left, right, rate=None, x=0.0):
    """Depths ``left`` and ``right``; its corners have moved ``x rate(y, z)``."""
    corners = {1: (-0.2, -left / 2), 2: (0.2, -right / 2), 3: (0.2, right / 2), 4: (-0.2, left / 2)}
    if rate is not None:
        corners = {p: tuple(np.array(at) + x * np.array(rate(*at))) for p, at in corners.items()}
    return MidlineGeometry(corners, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 2)])


def scaled(rate, by):
    return lambda y, z: tuple(by * v for v in rate(y, z))


def taper_of(shape, rate, laminates=METAL, **options):
    return section_taper(box(*shape, rate, -D), box(*shape, rate, D), laminates, 2 * D, **options)


def flexibility(stiffness, taper):
    """Engine frame, of a stiffness in it."""
    return np.linalg.inv(stiffness + taper._engine_matrix())


@pytest.mark.parametrize("laminates, shape, rate, close", [(METAL, (0.24, 0.12), DEPTH, 0.03), (METAL, (0.24, 0.12), WIDTH, 0.08),
                                                           (PLIES, (0.24, 0.12), DEPTH, 0.05), (PLIES, (0.24, 0.12), WIDTH, 0.05)])
def test_a_moment_twists_the_thin_walls_as_it_does_the_2d_section(laminates, shape, rate, close):
    """Code to code: the twist per moment against the 2D section solved on the tapered beam at the same small slope. The
    limits are the thin walls' own differences at the corners; the rigid section's coupling is 3.6 times off or more."""
    rate = scaled(rate, 0.02)
    start, end = (SectionMesh.from_thin_walled(box(*shape, rate, x), laminates, elements_along=8) for x in (-D, D))
    ways = [SolidSectionAnalysis.between(*pair, 200 * D).flexibility for pair in ((start, end), (end, start))]
    reference = 50.0 * (ways[0] - ways[1])[T, MY]                               # the first order of the taper
    an = ThinWalledSectionAnalysis(box(*shape), laminates)
    taper = taper_of(shape, rate, laminates)
    assert flexibility(an.stiffness, taper)[T, MY] == pytest.approx(reference, rel=close)
    rigid = flexibility(an.stiffness, SectionTaper(taper.coupling, taper.shear))[T, MY]
    assert not 1 / 3.6 < rigid / reference < 3.6


@pytest.mark.parametrize("rate", [DEPTH, WIDTH, lambda y, z: (0.5 * z, -z if y > 0 else 0.3 * z)])
def test_every_coupling_of_the_thin_walls_against_the_2d_section(rate):
    """Code to code, the whole first order of the flexibility, over the root of its diagonal. What is left (4 % of the
    largest entry) is the thin walls' and the mesh's difference at the corners."""
    rate, shape = scaled(rate, 0.02), (0.24, 0.12)
    start, end = (SectionMesh.from_thin_walled(box(*shape, rate, x), METAL, elements_along=8) for x in (-D, D))
    ways = [SolidSectionAnalysis.between(*pair, 200 * D).flexibility for pair in ((start, end), (end, start))]
    an = ThinWalledSectionAnalysis(box(*shape), METAL)
    got = TaperedWalls(an, wall_slopes(box(*shape, rate, -D), box(*shape, rate, D), 2 * D)).flexibility_change()
    size = np.sqrt(np.outer(np.diag(an.flexibility), np.diag(an.flexibility)))
    reference = 50.0 * (ways[0] - ways[1]) / size
    assert np.abs(got / size - reference).max() < 0.06 * np.abs(reference).max()


def test_the_2d_taper_is_the_solved_sections_first_order():
    rate = scaled(DEPTH, 0.02)
    start, end = (SectionMesh.from_thin_walled(box(0.24, 0.12, rate, x), METAL, elements_along=4) for x in (-D, D))
    taper = solid_section_taper(start, end, 2 * D)
    small = [SolidSectionAnalysis.between(*pair, 200 * D) for pair in ((start, end), (end, start))]
    first = 50.0 * (small[0].stiffness - small[1].stiffness)
    size = np.sqrt(np.diag(small[0].stiffness))
    got = taper.full.copy()
    got[3:, 3:] -= got[:3, 3:].T @ np.linalg.solve(small[0].stiffness[:3, :3], got[:3, 3:])      # the completed square
    np.testing.assert_allclose(got / np.outer(size, size), first / np.outer(size, size), atol=2e-6)


def test_caps_carry_the_shear_that_they_should():
    """Closed form: with webs that carry no bending, the webs' shear strain is ``(V - M h'/h) / GA``."""
    laminates, shape = {1: METAL[1], 2: WallLaminate([make_ply(ALU, 2e-5, 0.0)])}, (0.2, 0.2)
    an = ThinWalledSectionAnalysis(box(*shape), laminates)
    F = flexibility(an.stiffness, taper_of(shape, scaled(DEPTH, 0.05), laminates))
    assert F[VZ, MY] / F[VZ, VZ] == pytest.approx(0.05, rel=0.01)


def test_points_that_slide_along_their_walls_change_nothing():
    def middle(x):
        return MidlineGeometry({1: (-0.2, -0.1), 2: (0.1 * x, -0.1), 3: (0.2, -0.1), 4: (0.2, 0.1), 5: (-0.2, 0.1)},
                               [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 2),
                                MidlineWall(4, 4, 5, 1), MidlineWall(5, 5, 1, 2)])

    K = ThinWalledSectionAnalysis(middle(0.0), METAL).stiffness
    size = np.sqrt(np.outer(np.diag(K), np.diag(K)))
    taper = section_taper(middle(-D), middle(D), METAL, 2 * D)
    assert np.abs(taper.full / size).max() < 1e-7
    assert np.abs(taper.coupling / size[:3, 3:5]).max() > 1e-3             # the rigid section's counts them as inclined


def test_a_section_that_only_turns_is_the_pretwisted_one():
    """The coupling of extension and bending with twist is that of ``initial_curvature``, for walls with no direction of
    their own (plies follow the helix here, and the beam axis there)."""
    k = 1e-3
    taper = taper_of((0.24, 0.12), lambda y, z: (-k * z, k * y))
    ends = [ThinWalledSectionAnalysis(box(0.24, 0.12), METAL, initial_curvature=(0.0, 0.0, s * k)).stiffness for s in (-1, 1)]
    turned = 0.5 * (ends[0] - ends[1])
    size = np.sqrt(np.diag(ends[0]))
    np.testing.assert_allclose((taper.full / np.outer(size, size))[:3, T], (turned / np.outer(size, size))[:3, T], atol=1e-3 * k)


@pytest.mark.parametrize("rate", [0.3, 1.0, 3.0])
def test_the_section_stays_stable_on_a_steep_taper(rate):
    for shape in ((0.24, 0.12), (0.2, 0.05)):
        K = ThinWalledSectionAnalysis(box(*shape), PLIES).stiffness
        for way in (DEPTH, WIDTH):
            assert np.linalg.eigvalsh(K + taper_of(shape, scaled(way, rate), PLIES).full).min() > 0.0


def test_shear_rigid_beams_twist_too():
    section = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(box(0.24, 0.12), METAL))
    got = section.with_taper(taper_of((0.24, 0.12), scaled(DEPTH, 0.02)))
    np.testing.assert_allclose(np.linalg.inv(got.classical_stiffness), np.linalg.inv(got.stiffness)[2:, 2:], rtol=1e-9, atol=1e-16)
    assert got.taper_parts is None


# ---------------------------------------------------------------------- pretwist, counted once
def test_pretwist_is_counted_once():
    k = 0.03
    section = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(box(0.24, 0.12), METAL))

    def rate(y, z):                                             # B's Z is opposite to the engine's x
        return 0.02 * -y + k * z, 0.02 * -z - k * y

    whole = section.with_taper(taper_of((0.24, 0.12), rate))
    taper = taper_of((0.24, 0.12), rate, pretwist=k)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")                         # with_pretwist's own limit (D6 SA-005)
        for both in (section.with_taper(taper).with_pretwist(k), section.with_pretwist(k).with_taper(taper)):
            for name in ("stiffness", "classical_stiffness", "benscoter_stiffness"):
                np.testing.assert_allclose(getattr(both, name), getattr(whole, name), rtol=1e-9, atol=1e-9 * np.abs(whole.stiffness).max())
        with pytest.raises(ValueError, match="holds a pretwist of 0.03"):
            section.with_taper(taper).with_pretwist(0.02)
        with pytest.raises(ValueError, match="does not say"):
            whole.with_pretwist(k)
        with pytest.raises(ValueError, match="does not say"):
            section.with_pretwist(k).with_taper(taper_of((0.24, 0.12), rate))
        section.with_taper(taper_of((0.24, 0.12), scaled(DEPTH, 0.02), pretwist=0.0)).with_pretwist(k)
    turned = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(box(0.24, 0.12), METAL, initial_curvature=(0.0, 0.0, -k)))
    with pytest.raises(ValueError, match="turn its two sections back"):
        turned.with_taper(taper)


# ---------------------------------------------------------------------- the row of section_taper.txt
@pytest.mark.parametrize("pretwist", [None, 0.0, 0.03])
def test_a_row_holds_it_all(pretwist):
    taper = taper_of((0.24, 0.12), scaled(DEPTH, 0.02), pretwist=pretwist)
    row = taper.as_row()
    back = SectionTaper.from_row([float(repr(float(v))) for v in row])
    assert row.shape == (22,) and back.pretwist == pretwist
    np.testing.assert_array_equal(back.full, taper.full)
    with pytest.raises(ValueError, match="numbers alone"):
        taper_derivative(back, None)


def test_a_row_of_nine_values_warns():
    taper = taper_of((0.24, 0.12), scaled(DEPTH, 0.02))
    row = SectionTaper(taper.coupling, taper.shear).as_row()
    with pytest.warns(UserWarning, match="SA-006") as seen:
        back = SectionTaper.from_row(row)
    assert row.shape == (9,) and back.full is None and seen[0].filename == __file__
    with pytest.raises(ValueError, match="22 values"):
        SectionTaper.from_row(np.zeros(10))


# ---------------------------------------------------------------------- GBT on neighbouring sections (GB-030)
@pytest.mark.parametrize("laminates", [METAL, PLIES], ids=["metal", "plies"])
@pytest.mark.parametrize("way", [DEPTH, WIDTH], ids=["depth", "width"])
@pytest.mark.parametrize("modes", [0, 2])
def test_gbt_twists_as_the_walls_do(laminates, way, modes):
    """A uniform moment on a section with GBT modes on its neighbours: before, half the twist or twice where the width changes.
    GBT measures ply angles from the beam axis, ``section_taper`` from the lines that the points follow."""
    step, rate = 0.05, scaled(way, 0.02)
    near = [ThinWalledSectionAnalysis(box(0.24, 0.12, rate, k * step), laminates) for k in (-2, -1, 0, 1, 2)]
    s = SectionAnalysis.from_thin_walled(near[2], gbt=True, gbt_modes=modes, gbt_neighbours=[*near[:2], *near[3:]], gbt_step=step)
    K, p = s.gbt_stiffness, s.gbt_sv_modes
    kept = np.r_[:6, 6 + p:6 + 2 * p, len(K) - modes:len(K)]                      # nothing changes along the beam
    F = np.linalg.inv(K[np.ix_(kept, kept)])[:6, :6]
    walls = TaperedWalls(near[2], wall_slopes(near[1].section, near[3].section, 2 * step))
    want = np.linalg.inv(near[2].stiffness + stiffness_change(near[2].stiffness, walls.flexibility_change(plies_along_axis=True)))
    assert axes.from_engine(want)[5, 4] == pytest.approx(F[5, 4], rel=0.01)
    with pytest.raises(ValueError, match="does not say"):
        s.with_pretwist(0.01)


def test_plies_along_the_axis_are_plies_turned_back_by_the_slope():
    """Equations: a wall that slides along itself at one slope is the same wall with its plies turned back by that angle, so
    the two readings of the ply angles differ by the straight section's derivative by those angles."""
    slope, turn = 0.02, 0.01
    slopes = {p: (slope if p in (3, 4) else 0.0, 0.0) for p in (1, 2, 3, 4)}                   # wall 3, its laminate its own
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 3), MidlineWall(4, 4, 1, 2)]
    section = MidlineGeometry(box(0.24, 0.24).points, walls)

    def solved(by=0.0):
        top = WallLaminate([make_ply(GLASS, t, a + by) for t, a in ((0.002, 45), (0.004, 0), (0.003, 20))])
        return ThinWalledSectionAnalysis(section, {**PLIES, 3: top})

    tapered = TaperedWalls(solved(), slopes)
    got = tapered.flexibility_change(plies_along_axis=True) - tapered.flexibility_change()
    along = slope * section.tangent(walls[2])[0]
    want = (solved(-np.degrees(turn)).flexibility - solved(np.degrees(turn)).flexibility) * along / (2 * turn)
    size = np.sqrt(np.outer(np.diag(solved().flexibility), np.diag(solved().flexibility)))
    kept = np.ix_([N, MY, MZ, T], [N, MY, MZ, T])
    np.testing.assert_allclose((got / size)[kept], (want / size)[kept], atol=1e-3 * np.abs((want / size)[kept]).max())
    assert np.abs((want / size)[kept]).max() > 1e-4


# ---------------------------------------------------------------------- layup derivatives
@pytest.mark.parametrize("param", [LayupParameter(1, 1, "angle"), LayupParameter(2, 0, "thickness", "top")], ids=lambda p: p.label)
@pytest.mark.parametrize("pretwist", [None, 0.03])
def test_the_section_derivative_has_the_taper(param, pretwist):
    def rate(y, z):
        return -0.02 * (y + 0.2) + 0.03 * z, -0.03 * y

    def element(step=0.0):
        lams = {**PLIES, param.laminate_id: PLIES[param.laminate_id].with_ply_change(param.ply, param.kind, step, param.fixed_surface)}
        an = ThinWalledSectionAnalysis(box(0.24, 0.12), lams)
        taper = taper_of((0.24, 0.12), rate, lams, pretwist=pretwist)
        return an, taper, SectionAnalysis.from_thin_walled(an).with_taper(taper)

    an, taper, section = element()
    d = section_analysis_derivative(section, section_derivative(an, param, benscoter=True, taper=taper))
    h = 0.05 if param.kind == "angle" else 2e-6
    a, b = element(h)[2], element(-h)[2]
    for name in ("stiffness", "classical_stiffness", "benscoter_stiffness"):
        fd = (getattr(a, name) - getattr(b, name)) / (2 * h)
        np.testing.assert_allclose(getattr(d, name), fd, atol=1e-5 * np.abs(fd).max(), err_msg=name)
