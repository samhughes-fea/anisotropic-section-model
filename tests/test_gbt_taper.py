"""GBT stiffness of thin-walled sections that change shape along the beam (R5 section 3.12).

- Five equal stations give the prismatic stiffness.
- A box that tapers in depth gives the caps' Resal coupling in closed form; points that only slide
  along their walls give none.
- Through the section contract: every stiffness carries the same beam coupling, and a second taper is
  refused.
- A tube that turns from a circle into an ellipse, clamped, on a small beam (``benchmarks/gbt_changing_tube``)
  against its shell model.
- With walls that end at each other's faces: the same limits, and one beam described two ways.
"""

from __future__ import annotations

import importlib.util
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

from anisotropic_section_model.axes import from_engine
from anisotropic_section_model.gbt_alignment import align_gbt_pair
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.taper import SectionTaper

WALL = WallLaminate.isotropic(70e9, 0.3, 4e-3)
B, H = 0.4, 0.2


def _box(depth=H, slide=0.0, wall=WALL):
    """Box ``B`` wide in y and ``depth`` in z, a point at the middle of each cap moved ``slide`` along it."""
    h = 0.5 * depth
    points = {1: (-B / 2, -h), 2: (slide, -h), 3: (B / 2, -h), 4: (B / 2, h), 5: (slide, h), 6: (-B / 2, h)}
    walls = [MidlineWall(i, i, i % 6 + 1, 1) for i in range(1, 7)]
    return ThinWalledSectionAnalysis(MidlineGeometry(points, walls), {1: wall}, hoop="restrained")


def _stations(make, step, **options):
    return TaperedCrossSectionModes([CrossSectionModes(make(k * step), **options) for k in (-2, -1, 0, 1, 2)], step)


@pytest.mark.parametrize("theory", ["kirchhoff", "mindlin"])
def test_equal_stations_give_the_prismatic_stiffness(theory):
    tapered = _stations(lambda x: _box(), 0.1, wall_theory=theory)
    K = CrossSectionModes(_box(), wall_theory=theory).stiffness(2, 1)
    d = np.sqrt(np.diag(K))
    np.testing.assert_allclose(tapered.stiffness(2, 1) / np.outer(d, d), K / np.outer(d, d), atol=1e-9)
    assert not np.any(tapered.beam_coupling())


def test_tapered_box_couples_bending_and_shear_through_its_caps():
    rate = -0.05
    tapered = _stations(lambda x: _box(H + rate * x), 0.1)
    A = tapered.modes._laws[1][0, 0]
    caps = 2.0 * A * B * (H / 2) ** 2
    K = tapered.beam_coupling()
    expected = np.zeros((6, 6))
    expected[1, 4] = expected[4, 1] = rate / H * caps
    expected[4, 4] = (rate / H) ** 2 * caps
    expected[5, 5] = 2.0 * A * (rate / 2) ** 2 * B**3 / 12.0        # twisting lifts the tilted caps' edges
    np.testing.assert_allclose(K, expected, atol=1e-9 * caps)
    assert np.linalg.eigvalsh(tapered.stiffness(2)).min() > -1e-6 * caps


def test_the_held_stiffness_of_a_tapered_box_adds_the_walls_own_bending_only():
    """With the warping held, the GBT block of a tapered box has the caps' coupling and the bending of the walls
    themselves, whose twist and shear change with the depth. That part falls with the square of the thickness."""
    def rest(thickness):
        wall = WallLaminate.isotropic(70e9, 0.3, thickness)
        tapered = _stations(lambda x: _box(H - 0.05 * x, wall=wall), 0.1)
        caps = 2.0 * tapered.modes._laws[1][0, 0] * B * (H / 2) ** 2
        change = tapered.stiffness(2)[:6, :6] - tapered.modes.stiffness(2)[:6, :6]
        return np.abs(change - tapered.beam_coupling()).max() / caps

    assert rest(4e-3) < 5.0 * (4e-3 / H) ** 2 / 12.0
    assert rest(2e-3) == pytest.approx(rest(4e-3) / 4.0, rel=0.05)


def test_points_that_slide_along_their_walls_do_not_couple():
    tapered = _stations(lambda x: _box(slide=0.1 * x), 0.1)
    assert np.abs(tapered.beam_coupling()).max() < 1e-9 * tapered.modes.stiffness(0)[0, 0]


def test_a_torque_loads_the_distortion_of_a_tapered_box():
    """The shear flow grows as the box shrinks: twist and the first mode are coupled, with the taper's sign."""
    def coupling(rate):
        K = _stations(lambda x: _box(H + rate * x), 0.1).stiffness(1)
        return K[5, -1] / np.sqrt(K[5, 5] * K[-1, -1])

    assert abs(CrossSectionModes(_box()).stiffness(1)[5, -1]) < 1e-9 * CrossSectionModes(_box()).stiffness(1)[5, 5]
    assert abs(coupling(-0.05)) > 0.05
    assert coupling(-0.05) == pytest.approx(-coupling(0.05), rel=0.05)


def test_contract_carries_one_taper_in_every_stiffness():
    step, rate = 0.1, -0.05
    near = [_box(H + rate * k * step) for k in (-2, -1, 1, 2)]
    plain = SectionAnalysis.from_thin_walled(_box(), gbt_modes=2)
    s = SectionAnalysis.from_thin_walled(_box(), gbt_modes=2, gbt_neighbours=near, gbt_step=step)
    dK = from_engine(_stations(lambda x: _box(H + rate * x), step).beam_coupling())
    tol = 1e-9 * np.abs(plain.stiffness).max()
    for name in ("stiffness", "benscoter_stiffness", "third_order_stiffness"):
        got = getattr(s, name)[:6, :6] - getattr(plain, name)[:6, :6]
        np.testing.assert_allclose(got, dK, atol=tol, err_msg=name)
    held = from_engine(_stations(lambda x: _box(H + rate * x), step).stiffness(0)[:6, :6])
    np.testing.assert_allclose(s.gbt_stiffness[:6, :6], held, atol=tol)
    np.testing.assert_array_equal(s.gbt_mass, plain.gbt_mass)
    assert s.tapered and not plain.tapered
    with pytest.raises(ValueError, match="already applied"):
        s.with_taper(SectionTaper(np.ones((3, 2)), np.eye(2)))


def test_refusals():
    m = CrossSectionModes(_box())
    with pytest.raises(ValueError, match="five stations"):
        TaperedCrossSectionModes([m] * 3, 0.1)
    with pytest.raises(ValueError, match="positive"):
        TaperedCrossSectionModes([m] * 5, 0.0)
    five = {i: p for i, p in enumerate([(0.0, 0.0), (0.2, 0.0), (0.2, 0.1), (0.0, 0.1)], 1)}
    other = CrossSectionModes(ThinWalledSectionAnalysis(
        MidlineGeometry(five, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]), {1: WALL}, hoop="restrained"))
    with pytest.raises(ValueError, match="same points, walls"):
        TaperedCrossSectionModes([m, m, m, m, other], 0.1)
    with pytest.raises(ValueError, match="go together"):
        SectionAnalysis.from_thin_walled(_box(), gbt_modes=2, gbt_step=0.1)
    with pytest.raises(ValueError, match="four analyses"):
        SectionAnalysis.from_thin_walled(_box(), gbt_modes=2, gbt_neighbours=[_box()], gbt_step=0.1)
    with pytest.raises(ValueError, match="gbt=True"):
        SectionAnalysis.from_thin_walled(_box(), gbt_neighbours=[_box()] * 4, gbt_step=0.1)


def test_the_stations_own_bases_do_not_matter():
    """The modes of a neighbouring station come out in any order, sign and size (D6 GB-012). With each
    station's kept modes replaced by an arbitrary mixture of them the stiffness is the same: the
    turn finds the fields again. An orthogonal turn does not."""
    def stations(seed):
        out = [CrossSectionModes(_box(H * (1.0 - 0.1 * x), 0.03 * x)) for x in (-0.4, -0.2, 0.0, 0.2, 0.4)]
        for i, s in enumerate(out):
            if seed is not None and i != 2:
                lam, X = s._modes
                mix = np.random.default_rng(seed + i).normal(size=(3, 3)) + 2.0 * np.eye(3)
                s.__dict__["_modes"] = (lam, np.hstack([X[:, :3] @ mix, X[:, 3:]]))
        return TaperedCrossSectionModes(out, 0.2)

    K = stations(None).stiffness(3)
    d = np.sqrt(np.diag(K))
    np.testing.assert_allclose(stations(7).stiffness(3) / np.outer(d, d), K / np.outer(d, d), atol=1e-7)


def _benchmark():
    path = Path(__file__).resolve().parents[1] / "benchmarks" / "gbt_changing_tube" / "run.py"
    spec = importlib.util.spec_from_file_location("gbt_changing_tube_run", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_changing_tube_follows_its_shell():
    """Tip flap, edge and twist of a circle that turns into an ellipse: within 4 % of the shell on a
    coarse beam, where the modes on prismatic sections leave the beam 9 %, 11 % and 63 % short. Six modes on 24
    elements: with four the twist is 4.8 % short, and 3.1 % with these. Shorter elements do the same: with four modes it is 2.7 % on 48 and 1.7 % on 96."""
    run = _benchmark()
    changing = run.beam_over_shell("transition", 24, 20, 6)
    prismatic = run.beam_over_shell("transition", 24, 20, 6, tapered=False)
    for load, ratio in changing.items():
        assert ratio == pytest.approx(1.0, abs=0.04), load
    assert prismatic["flap"] < 0.92 and prismatic["edge"] < 0.90 and prismatic["torque"] < 0.40


# ---------------------------------------------------------------- walls that end at each other's faces
CAP, WEB = 0.07, 0.02


def _capped_box(depth, lean, width=1.0, where="outer"):
    """Box of outer half depth ``depth`` with 70 mm caps and two webs that lean ``lean`` to a side. The caps'
    lines are on their outer faces, or through their middle (``where="middle"``): the same material."""
    h = depth if where == "outer" else depth - 0.5 * CAP
    a, w, k = 0.7 * width, 0.3 * width, lean * h / depth
    points = {1: (-a, -h), 2: (-w - k, -h), 3: (w - k, -h), 4: (a, -h), 5: (a, h), 6: (w + k, h), 7: (-w + k, h), 8: (-a, h)}
    pairs = [(1, 2, 1), (2, 3, 1), (3, 4, 1), (5, 6, 1), (6, 7, 1), (7, 8, 1), (2, 7, 2), (3, 6, 2)]
    carbon = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
    glass = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
    laminates = {1: WallLaminate([make_ply(carbon, CAP, 0)], offset=0.5 * CAP if where == "outer" else 0.0),
                 2: WallLaminate([make_ply(glass, WEB / 4, t) for t in (45, -45, -45, 45)])}
    return ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(i + 1, *p) for i, p in enumerate(pairs)]),
                                     laminates, hoop="restrained", junctions="faces")


@pytest.mark.parametrize("lean", [0.0, 0.15])
def test_equal_stations_give_the_prismatic_stiffness_with_faces(lean):
    tapered = _stations(lambda x: _capped_box(0.33, lean), 0.1)
    K = tapered.modes.stiffness(3, 1)
    d = np.sqrt(np.diag(K))
    np.testing.assert_allclose(tapered.stiffness(3, 1) / np.outer(d, d), K / np.outer(d, d), atol=1e-9)
    assert not np.any(tapered.beam_coupling())


def test_stations_take_the_joints_of_the_middle_one():
    """Webs that turn from one lean to the other: their feet have a node under them at some stations and
    not at others, and on the other wall past upright. The stations still compare unknown by unknown."""
    sections = [_capped_box(0.33, 0.1 + 0.5 * x) for x in (-0.4, -0.2, 0.0, 0.2, 0.4)]
    assert len({len(a._stands) for a in sections}) > 1
    tapered = TaperedCrossSectionModes([CrossSectionModes(a) for a in sections], 0.2)
    mid = tapered.modes.analysis
    for s, given in zip(tapered.stations, sections):
        assert s.analysis._stands == mid._stands and s.analysis.n_dof == mid.n_dof
        for w in given.section.walls:                         # each keeps its own faces
            np.testing.assert_allclose(s.analysis.wall_span(w.wall_id), given.wall_span(w.wall_id), rtol=1e-12)
    assert np.linalg.eigvalsh(tapered.stiffness(3)).min() > -1e-6 * tapered.stiffness(3).max()


@pytest.mark.parametrize("shape, close", [(lambda s: (0.45 - 0.2 * s, 0.05, 1.3 - 0.6 * s), 6e-3),
                                          (lambda s: (0.45 - 0.2 * s, 0.2 - 0.4 * s, 1.0), 1.3e-2)],
                         ids=["tapered in depth and width", "webs turn past upright"])
def test_the_taper_of_a_beam_does_not_depend_on_where_the_caps_have_their_lines(shape, close):
    """One clamped beam described twice, the caps' lines on their outer faces or through their middle. What the
    change of shape does to its tip deflections and twist is the same; so are the deflections themselves.
    Where webs pass upright the modes of two elements do not match, and the twist agrees less well."""
    run, n, modes = _benchmark(), 8, 3
    half = 0.5 * run.LENGTH / n

    def tip(where, tapered):
        cuts = [_capped_box(*shape(k / (2 * n)), where=where) for k in range(2 * n + 1)]
        sections = []
        for k in range(1, 2 * n, 2):
            near = dict(gbt_neighbours=[cuts[min(max(k + o, 0), 2 * n)] for o in (-2, -1, 1, 2)],
                        gbt_step=half) if tapered else {}
            s = SectionAnalysis.from_thin_walled(cuts[k], gbt=True, gbt_modes=modes, **near)
            sections.append(s if not sections else run.align_gbt_pair(sections[-1], s)[0])
        return np.array(list(run.solve_cantilever(sections, modes).values()))

    outer, middle = tip("outer", True), tip("middle", True)
    np.testing.assert_allclose(outer[:2], middle[:2], rtol=2e-3)                       # flap and edge
    effect = outer / tip("outer", False)
    assert effect[0] < 0.92                                                            # the taper matters
    np.testing.assert_allclose(effect, middle / tip("middle", False), rtol=close)


def _flanged_box(gap):
    """Box with a web that stands ``gap`` from a corner. The cap between them is cut back by half the side
    wall's thickness at the corner (10 mm), where it is long enough for that."""
    h = 0.3
    points = {1: (-0.5, -h), 2: (0.5 - gap, -h), 3: (0.5, -h), 4: (0.5, h), 5: (0.5 - gap, h), 6: (-0.5, h)}
    pairs = [(1, 2, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 1), (6, 1, 2), (2, 5, 2)]
    carbon = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
    glass = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
    laminates = {1: WallLaminate([make_ply(carbon, 0.06, 0)], offset=0.03),
                 2: WallLaminate([make_ply(glass, 0.01, t) for t in (45, -45)], offset=0.01)}
    return ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(i + 1, *p) for i, p in enumerate(pairs)]),
                                     laminates, hoop="restrained", junctions="faces")


@pytest.mark.parametrize("sign", [1.0, -1.0])
def test_a_wall_that_is_a_sliver_at_one_station_keeps_its_length_there(sign):
    """D6 GB-009: the middle station has room to cut the cap back at the corner, an outer one has 3 mm of
    cap in all. The joint is then left as it is at all five; cut back anyway, the cap had a negative length."""
    sections = [_flanged_box(0.05 + sign * k * 0.0235) for k in (-2, -1, 0, 1, 2)]
    assert sections[2]._ends[2][1].clear > 0.009 and any(a._ends[2][1].clear == 0.0 for a in sections)
    tapered = TaperedCrossSectionModes([CrossSectionModes(a) for a in sections], 0.2)
    for s in tapered.stations:
        assert s.analysis._ends[2][1].clear == 0.0 and s.analysis.n_dof == tapered.modes.analysis.n_dof
        assert min(g.weight for g in s.analysis._gauss_points) > 0.0
    K = tapered.stiffness(3)
    assert np.linalg.eigvalsh(K).min() > -1e-6 * K.max()
    contract = SectionAnalysis.from_thin_walled(sections[2], gbt_modes=3, gbt_step=0.2,
                                                gbt_neighbours=[sections[k] for k in (0, 1, 3, 4)])
    np.testing.assert_allclose(np.diag(contract.gbt_mass)[6:], np.diag(tapered.modes.mass(3))[6:])   # on the same basis


def _crowned_box(x, crown):
    """Box that loses 50 mm of half depth per metre, its caps in two pieces that bend by ``crown`` where they meet."""
    h = 0.35 - 0.05 * x
    points = {1: (-0.7, -h), 2: (0.0, -h - crown), 3: (0.7, -h), 4: (0.7, h), 5: (0.0, h + crown), 6: (-0.7, h)}
    pairs = [(1, 2, 1), (2, 3, 1), (3, 4, 2), (4, 5, 1), (5, 6, 1), (6, 1, 2)]
    carbon = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
    glass = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
    laminates = {1: WallLaminate([make_ply(carbon, CAP, 0)], offset=0.5 * CAP),
                 2: WallLaminate([make_ply(glass, WEB / 4, t) for t in (45, -45, -45, 45)], offset=0.5 * WEB)}
    return ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(i + 1, *p) for i, p in enumerate(pairs)]),
                                     laminates, hoop="restrained", junctions="faces")


@pytest.mark.parametrize("flat", [-1, 0, 1], ids=["before", "at", "after"])
def test_an_arm_that_vanishes_at_one_station_keeps_its_wall(flat):
    """D6 GB-016: pieces of a cap in line have no arm where they meet, bent ones have. With flat caps at one station only,
    the section is that with caps bent there by 0.1 micrometre, where every arm is there. The two differ in
    proportion to that bend, by a few 1e-6 of the diagonal at most; paired by their place in a list, by 3e-3 to 0.2.
    The modes' signs are free, so the stiffness is compared by magnitude."""
    step = 0.1

    def tapered(bend):
        return _stations(lambda x: _crowned_box(x, 0.05 * (x - flat * step) + bend), step)

    vanishing, bent = tapered(0.0), tapered(1e-7)
    counts = [sum(bool(np.any(s.analysis._arm(w, e))) for w in s.section.walls for e in (0, 1)) for s in vanishing.stations]
    assert counts[2 + flat] == 8 and counts.count(12) == 4
    K, C = bent.stiffness(3), bent.beam_coupling()
    d = np.sqrt(np.diag(K))
    np.testing.assert_allclose(np.abs(vanishing.stiffness(3)) / np.outer(d, d), np.abs(K) / np.outer(d, d), atol=1e-5)
    np.testing.assert_allclose(vanishing.beam_coupling() / np.outer(d, d)[:6, :6], C / np.outer(d, d)[:6, :6], atol=1e-5)


# ------------------------------------------------------------------------------- open sections that keep their shape
#: Clamped 2 m channels, 6 mm, isotropic with ``nu`` = 0: flanges, half depth and place of the web at ``x``; tip deflections per unit force along the flanges and along the web and
#: twist per unit torque of a 3D body (20-node bricks in one layer, 30 along the beam) whose sections keep their shape in their plane and warp freely
CHANNELS = {"both sides shrink": (lambda x: (0.15 * (1 - 0.25 * x), 0.2 * (1 - 0.25 * x), 0.0), (1.10643672e-06, 2.78315758e-06, 1.31667197e-04)),
            "flanges shrink": (lambda x: (0.15 * (1 - 0.3 * x), 0.2, -0.045 * x), (1.19363067e-06, 2.61179527e-06, 4.00650589e-05))}


def _channel(dimensions, x, junctions="points"):
    b, h, y = dimensions(x)
    return ThinWalledSectionAnalysis(MidlineGeometry({1: (y + b, -h), 2: (y - b, -h), 3: (y - b, h), 4: (y + b, h)}, [MidlineWall(i, i, i + 1, 1) for i in (1, 2, 3)]),
                                     {1: WallLaminate.isotropic(70e9, 0.0, 0.006)}, hoop="restrained", junctions=junctions)


def _beam_of_channels(dimensions, n, changing):
    """Sections of ``n`` elements over 2 m, joined by ``align_gbt_pair``; ``changing``: they know how they change."""
    cuts, out = [_channel(dimensions, k / n) for k in range(2 * n + 1)], []
    for k in range(1, 2 * n, 2):
        near = dict(gbt_neighbours=[cuts[min(max(k + o, 0), 2 * n)] for o in (-2, -1, 1, 2)], gbt_step=1.0 / n) if changing else {}
        s = SectionAnalysis.from_thin_walled(cuts[k], gbt=True, **near)
        out.append(align_gbt_pair(out[-1], s)[0] if out else s)
    return out


def _tip(sections, length=2.0):
    """Tip deflections per unit ``V_Y``, ``V_X`` and twist per unit torque; the clamp holds the warping, the tip is free to warp."""
    p, n = sections[0].gbt_sv_modes, len(sections)
    h, i, one = length / n, np.arange(6, 6 + 2 * p), np.eye(p)
    G, r, S = np.zeros(((n + 1) * p,) * 2), np.zeros(((n + 1) * p, 6)), np.zeros((6, 6))
    for e, sa in enumerate(sections):
        K, s = sa.gbt_stiffness, slice(e * p, (e + 2) * p)
        C = np.linalg.inv(K[:6, :6])
        Kb = K[np.ix_(i, range(6))] @ C
        Kr = K[np.ix_(i, i)] - Kb @ K[np.ix_(range(6), i)]
        for x in (0.5 - 0.5 / 3**0.5, 0.5 + 0.5 / 3**0.5):
            F = np.eye(6)
            F[3, 1], F[4, 0] = -(length - (e + x) * h), length - (e + x) * h
            B = np.vstack([np.hstack([-one, one]) / h, np.hstack([(1 - x) * one, x * one])])
            G[s, s] += 0.5 * h * B.T @ Kr @ B
            r[s] += 0.5 * h * B.T @ Kb @ F
            S += 0.5 * h * F.T @ C @ F
    return np.diag(S + r[p:].T @ np.linalg.solve(G[p:, p:], r[p:]))[[1, 0, 5]]


@pytest.mark.parametrize("case", CHANNELS)
def test_an_open_section_that_keeps_its_shape_takes_its_neighbours(case):
    """D6 GB-023, code to code. The straight channel is 3 % below its 3D body and the bound is 4 %. Sections in steps are 52 % and
    85 % above, and warn."""
    dimensions, body = CHANNELS[case]
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        sections = _beam_of_channels(dimensions, 16, True)
    assert all(s.tapered and s.gbt_modes == 0 for s in sections)
    np.testing.assert_allclose(_tip(sections), body, rtol=0.04)
    with pytest.warns(UserWarning, match="GB-023"):
        steps = _beam_of_channels(dimensions, 16, False)
    assert (_tip(steps) / body).max() > 1.3


def test_only_open_sections_that_change_warn():
    taper = SectionTaper(np.ones((3, 2)), np.eye(2))
    dimensions = CHANNELS["both sides shrink"][0]
    with pytest.warns(UserWarning, match="GB-023"):
        SectionAnalysis.from_thin_walled(_channel(dimensions, 0.0), gbt=True).with_taper(taper)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        same = [SectionAnalysis.from_thin_walled(_channel(dimensions, 0.0), gbt=True) for _ in range(2)]
        align_gbt_pair(*same)                                                      # a straight beam
        align_gbt_pair(*(SectionAnalysis.from_thin_walled(_box(h), gbt=True) for h in (0.1, 0.12)))    # a closed one
        SectionAnalysis.from_thin_walled(_channel(dimensions, 0.0)).with_taper(taper)                  # no GBT matrices
