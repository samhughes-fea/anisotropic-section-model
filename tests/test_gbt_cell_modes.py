"""Cell shear-flow modes of thin-walled sections with more than one cell (R5 section 3.18).

- A section with ``c`` cells has ``c - 1`` of them; one cell or none has none, and its matrices are
  unchanged. Cells that brace each other (two triangles on one wall) have fewer.
- A cell mode keeps the walls' lengths and shears the walls by a shear flow that is in balance at
  every joint: one constant flow round each cell.
- A torque does no work on a cell mode: Saint-Venant's torsion of the section, with every mode at
  rest, leaves no force on any mode, so a torque twists a prismatic beam without racking its cells.
- With it the GBT section has the slowest end effect of the exact spectrum of a two-cell section,
  which the shear-free modes miss at any number.
- The stiffness with the cell modes holds the stiffness without them as a block, prismatic and
  tapered, so adding them can only soften a beam.
- Five equal stations give the prismatic stiffness.
- The section contract (v3.25) counts them, and ``align_gbt_pair`` turns them among themselves.
"""

from __future__ import annotations

import numpy as np
import pytest
from laminate_constitutive_model import Ply

from anisotropic_section_model.gbt_alignment import align_gbt_pair
from anisotropic_section_model.section_analysis import SECTION_API_VERSION, SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidSectionAnalysis, gbt_decay_rates
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants

CARD = card_from_constants(130e9, 9e9, 5e9, 0.3, 5e9, 3.5e9, 1600.0)
CAP = [20, 20, 0, 0, 0, 0, 20, 20]
LAMINATES = {1: WallLaminate([Ply(CARD, 1.25e-3, a) for a in CAP]),
             2: WallLaminate([Ply(CARD, 1.25e-3, -a) for a in CAP]),
             3: WallLaminate([Ply(CARD, 1.25e-3, a) for a in (45, -45, -45, 45)])}
OUTLINE = ((1, 1, 2, 2), (2, 2, 3, 2), (3, 3, 4, 3), (4, 4, 5, 1), (5, 5, 6, 1), (6, 6, 1, 3))


def _two_cell(scale=1.0, web=True, n_sub=2):
    """A laminated box of six points, with a web between points 2 and 5: two cells."""
    pts = {1: (-0.6, -0.15), 2: (-0.12, -0.3), 3: (0.6, -0.24), 4: (0.6, 0.24), 5: (-0.12, 0.3), 6: (-0.6, 0.15)}
    pts = {k: (y, scale * z) for k, (y, z) in pts.items()}
    walls = [MidlineWall(*w) for w in OUTLINE + (((7, 2, 5, 3),) if web else ())]
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), LAMINATES, hoop="restrained", n_sub=n_sub)


def _three_cell():
    wall = {1: WallLaminate.isotropic(70e9, 0.3, 4e-3)}
    pts = {1: (0.0, 0.0), 2: (0.3, 0.0), 3: (0.7, 0.0), 4: (1.0, 0.0),
           5: (1.0, 0.25), 6: (0.7, 0.3), 7: (0.3, 0.3), 8: (0.0, 0.2)}
    ring = [(i, i, i % 8 + 1, 1) for i in range(1, 9)]
    walls = [MidlineWall(*w) for w in ring + [(9, 2, 7, 1), (10, 3, 6, 1)]]
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), wall, hoop="restrained", n_sub=2)


def test_one_fewer_than_the_cells():
    assert CrossSectionModes(_two_cell(), cell_modes=True).n_cell_modes == 1
    assert CrossSectionModes(_three_cell(), cell_modes=True).n_cell_modes == 2
    assert CrossSectionModes(_two_cell()).n_cell_modes == 0          # not asked for


@pytest.mark.parametrize("n_sub", [1, 2, 4])
@pytest.mark.parametrize("points, walls, count", [
    ({1: (-0.6, 0.0), 2: (0.0, -0.3), 3: (0.6, 0.0), 4: (0.0, 0.3)}, ((1, 2), (2, 3), (3, 4), (4, 1), (2, 4)), 0),
    ({1: (-0.6, -0.3), 2: (0.1, -0.3), 3: (0.6, -0.3), 4: (0.6, 0.3), 5: (0.1, 0.3), 6: (-0.6, 0.3)},
     ((1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5), (2, 4)), 1)])
def test_cells_that_brace_each_other_have_fewer(points, walls, count, n_sub):
    """Two triangles on one wall cannot rack against each other with the walls' lengths kept: no cell
    mode at any mesh. A box beside two such triangles racks against the pair: one mode on three cells."""
    wall = {1: WallLaminate.isotropic(70e9, 0.3, 4e-3)}
    geometry = MidlineGeometry(points, [MidlineWall(k + 1, a, b, 1) for k, (a, b) in enumerate(walls)])
    modes = CrossSectionModes(ThinWalledSectionAnalysis(geometry, wall, hoop="restrained", n_sub=n_sub), cell_modes=True)
    assert modes.n_cell_modes == count


def test_one_cell_is_unchanged():
    plain, asked = CrossSectionModes(_two_cell(web=False)), CrossSectionModes(_two_cell(web=False), cell_modes=True)
    assert asked.n_cell_modes == 0 and asked.n_modes == plain.n_modes
    np.testing.assert_array_equal(asked.stiffness(4), plain.stiffness(4))
    np.testing.assert_array_equal(asked.mass(4), plain.mass(4))


@pytest.mark.parametrize("build", [_two_cell, _three_cell])
def test_a_cell_mode_is_a_shear_flow_round_each_cell(build):
    cm = CrossSectionModes(build(), cell_modes=True)
    c = cm.n_cell_modes
    X = cm._check(c)
    flow = np.zeros((cm.n_nodes, c))            # what the walls' shear flows leave at each joint
    largest = 0.0
    for e in cm._elements:
        q = X[cm._element_dofs(e)]
        f0, f1 = cm._fields(e, 0.0), cm._fields(e, 1.0)
        np.testing.assert_allclose(f1["v"] @ q, f0["v"] @ q, atol=1e-9)          # the wall keeps its length
        n_xs = cm._laws[e["wall"].laminate_id][1, 1] * ((f0["u_s"] + f0["v"]) @ q)
        flow[e["i"]] -= n_xs
        flow[e["j"]] += n_xs
        largest = max(largest, float(np.abs(n_xs).max()))
    assert largest > 0.0
    np.testing.assert_allclose(flow, 0.0, atol=1e-8 * largest)
    peak = np.zeros(c)
    for e, f, _, _ in cm._gauss():
        q = X[cm._element_dofs(e)]
        peak = np.maximum(peak, np.maximum(np.abs(f["v"] @ q), np.abs(f["w"] @ q)))
    np.testing.assert_allclose(peak, 1.0, rtol=1e-12)


@pytest.mark.parametrize("build", [_two_cell, _three_cell])
def test_a_torque_does_no_work_on_a_cell_mode(build):
    cm = CrossSectionModes(build(), cell_modes=True)
    m = cm.n_cell_modes + 2
    K = cm.stiffness(m)
    p = cm.n_warping(0)
    own = np.r_[0:6, 6 + p:6 + 2 * p]
    load = np.zeros(6 + p)
    load[5] = 1.0
    state = np.zeros(K.shape[0])
    state[own] = np.linalg.solve(K[np.ix_(own, own)], load)
    force = K @ state
    scale = np.sqrt(np.diag(K) * (state @ K @ state))
    slope = 6 + 2 * p + m + np.arange(cm.n_cell_modes)          # the cell modes' a'
    np.testing.assert_allclose(force[slope] / scale[slope], 0.0, atol=1e-10)
    # and its twist is Saint-Venant's
    assert state[5] == pytest.approx(cm.analysis.flexibility[5, 5], rel=1e-6)


def test_the_slowest_end_effect_of_a_two_cell_section():
    thin = _two_cell(n_sub=4)
    spectrum = SectionSpectrum(SolidSectionAnalysis(SectionMesh.from_thin_walled(
        thin.section, thin.laminates, elements_along=8, rows_per_ply=1)), n_modes=3)
    exact = spectrum.modes[0].lam
    assert abs(exact.imag) < 1e-9 and exact.real == pytest.approx(-0.113, abs=2e-3)      # the cells racking
    missed = gbt_decay_rates(CrossSectionModes(thin).stiffness(6), 6, spectrum.length)
    assert np.min(np.abs(missed - exact)) > 0.9 * abs(exact)
    cells = CrossSectionModes(thin, cell_modes=True)
    rates = gbt_decay_rates(cells.stiffness(2), 2, spectrum.length)
    assert np.min(np.abs(rates - exact)) < 0.02 * abs(exact)
    # the distortion of the section as a whole, the pair that follows, is kept
    pair = spectrum.modes[1].lam
    assert np.min(np.abs(rates - pair)) < 0.03 * abs(pair)


def test_the_stiffness_without_them_is_a_block_of_the_stiffness_with_them():
    m = 4
    plain, cells = CrossSectionModes(_two_cell()), CrossSectionModes(_two_cell(), cell_modes=True)
    K0, K1 = plain.stiffness(m), cells.stiffness(m + 1)
    p = plain.n_warping(0)
    o = 6 + 2 * p
    keep = list(range(o)) + [o + j * (m + 1) + k for j in range(3) for k in range(1, m + 1)]
    np.testing.assert_allclose(K1[np.ix_(keep, keep)], K0, rtol=0, atol=1e-9 * np.abs(K0).max())
    assert np.linalg.eigvalsh(K1).min() > 0.0
    # a mode that shears the walls: its a' energy is of the walls' membrane shear, far above their twisting
    assert K1[o + m + 1, o + m + 1] > 1e2 * K0[o + m, o + m]


def _stations(cell_modes, taper=0.05):
    return [CrossSectionModes(_two_cell(scale=1.0 - taper * k), cell_modes=cell_modes) for k in (-2, -1, 0, 1, 2)]


def test_five_equal_stations_give_the_prismatic_stiffness():
    tapered = TaperedCrossSectionModes(_stations(True, taper=0.0), 0.1)
    K0 = tapered.modes.stiffness(3)
    np.testing.assert_allclose(tapered.stiffness(3), K0, rtol=0, atol=1e-9 * np.abs(K0).max())


def test_tapered_stiffness_without_them_is_a_block_of_the_stiffness_with_them():
    m = 3
    K0 = TaperedCrossSectionModes(_stations(False), 0.1).stiffness(m)
    K1 = TaperedCrossSectionModes(_stations(True), 0.1).stiffness(m + 1)
    o = K0.shape[0] - 3 * m
    keep = list(range(o)) + [o + j * (m + 1) + k for j in range(3) for k in range(1, m + 1)]
    np.testing.assert_allclose(K1[np.ix_(keep, keep)], K0, rtol=0, atol=1e-9 * np.abs(K0).max())
    assert np.linalg.eigvalsh(K1).min() > 0.0


def test_a_step_in_the_laminates_between_stations_is_not_a_rate():
    """A wall that is another stack at a neighbour takes the middle station's; one that only thickens keeps its own."""
    def stations(cell_modes, web):
        out = []
        for k in (-2, -1, 0, 1, 2):
            a = _two_cell(scale=1.0 - 0.05 * k)
            if web is not None and k > 0:
                other = {**LAMINATES, 3: WallLaminate([Ply(CARD, t, ang) for t, ang in web])}
                a = ThinWalledSectionAnalysis(a.section, other, hoop="restrained", n_sub=2)
            out.append(CrossSectionModes(a, cell_modes=cell_modes))
        return out

    dropped = [(1.25e-3, 45), (1.25e-3, -45)]                       # the web and edges lose half their plies
    thinner = [(1.0e-3, ang) for ang in (45, -45, -45, 45)]         # the same stack, each ply thinner
    even = TaperedCrossSectionModes(stations(True, None), 0.1).stiffness(4)
    scale = np.abs(even).max()
    stepped = TaperedCrossSectionModes(stations(True, dropped), 0.1).stiffness(4)
    np.testing.assert_allclose(stepped, even, rtol=0, atol=1e-9 * scale)
    thinned = TaperedCrossSectionModes(stations(True, thinner), 0.1).stiffness(4)
    assert not np.allclose(thinned, even, rtol=0, atol=1e-6 * scale)
    # without cell modes the stations are taken as they are given, as before
    plain = [TaperedCrossSectionModes(stations(False, web), 0.1).stiffness(4) for web in (None, dropped)]
    assert not np.allclose(plain[0], plain[1], rtol=0, atol=1e-6 * np.abs(plain[0]).max())


def test_the_span_of_the_cell_modes_continues_between_stations():
    """Two cell modes of near equal shear energy mix from station to station: their span is what continues."""
    def station(k):
        a = _three_cell()
        pts = {i: (y, (1.0 - 0.04 * k) * z) for i, (y, z) in a.section.points.items()}
        sec = MidlineGeometry(pts, list(a.section.walls))
        return CrossSectionModes(ThinWalledSectionAnalysis(sec, a.laminates, hoop="restrained", n_sub=2), cell_modes=True)

    tapered = TaperedCrossSectionModes([station(k) for k in (-2, -1, 0, 1, 2)], 0.1)
    aligned = tapered._aligned(4, 0)
    X0 = aligned[2].X[:, :2]
    for st in aligned:
        own, Xc = st.modes._check(4)[:, :2], st.X[:, :2]
        np.testing.assert_allclose(own @ np.linalg.lstsq(own, Xc, rcond=None)[0], Xc, atol=1e-10)   # in the span
        np.testing.assert_allclose(st.modes._peak(Xc), 1.0, rtol=1e-12)                              # scaled as a mode
        assert np.all(np.sum(Xc * X0, axis=0) > 0.0)                                                 # the same sense
        assert np.abs(Xc[0::4] - X0[0::4]).max() < 0.2                                               # and near it


def test_contract_counts_the_cell_modes():
    assert SECTION_API_VERSION >= (3, 25)
    plain = SectionAnalysis.from_thin_walled(_two_cell(), gbt_modes=3)
    cells = SectionAnalysis.from_thin_walled(_two_cell(), gbt_modes=3, gbt_cell_modes=True)
    assert (plain.gbt_cell_modes, cells.gbt_cell_modes) == (0, 1)
    assert cells.gbt_modes == 3 and cells.gbt_stiffness.shape == plain.gbt_stiffness.shape
    assert not np.allclose(cells.gbt_stiffness, plain.gbt_stiffness)
    one_cell = SectionAnalysis.from_thin_walled(_two_cell(web=False), gbt_modes=3, gbt_cell_modes=True)
    assert one_cell.gbt_cell_modes == 0
    with pytest.raises(ValueError, match="not both"):
        SectionAnalysis.from_thin_walled(_two_cell(), gbt_cell_modes=True, mode_basis="beam")


def test_neighbouring_sections_turn_cell_modes_among_themselves():
    a = SectionAnalysis.from_thin_walled(_two_cell(), gbt_modes=4, gbt_cell_modes=True)
    b = SectionAnalysis.from_thin_walled(_two_cell(scale=0.9), gbt_modes=4, gbt_cell_modes=True)
    _, pair = align_gbt_pair(a, b)
    Rm = pair["Rm"]
    # the turn re-scales (a mode has unit peak on each section), so the cell mode keeps its sense and
    # nearly its size, and takes no share of a shear-free mode nor gives one
    assert 0.9 < Rm[0, 0] < 1.1
    np.testing.assert_array_equal(Rm[0, 1:], 0.0)
    np.testing.assert_array_equal(Rm[1:, 0], 0.0)
    assert pair["match"] > 0.9
