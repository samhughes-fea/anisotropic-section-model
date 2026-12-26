"""GBT stiffness of thin-walled sections that change shape along the beam (R5 section 3.12).

- Five equal stations give the prismatic stiffness.
- A box that tapers in depth gives the caps' Resal coupling in closed form; points that only slide
  along their walls give none.
- Through the section contract: every stiffness carries the same beam coupling, and a second taper is
  refused.
- A tube that turns from a circle into an ellipse, clamped, on a small beam (``benchmarks/gbt_changing_tube``)
  against its shell model.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest

from anisotropic_section_model.axes import from_engine
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.taper import SectionTaper

WALL = WallLaminate.isotropic(70e9, 0.3, 4e-3)
B, H = 0.4, 0.2


def _box(depth=H, slide=0.0):
    """Box ``B`` wide in y and ``depth`` in z, a point at the middle of each cap moved ``slide`` along it."""
    h = 0.5 * depth
    points = {1: (-B / 2, -h), 2: (slide, -h), 3: (B / 2, -h), 4: (B / 2, h), 5: (slide, h), 6: (-B / 2, h)}
    walls = [MidlineWall(i, i, i % 6 + 1, 1) for i in range(1, 7)]
    return ThinWalledSectionAnalysis(MidlineGeometry(points, walls), {1: WALL}, hoop="restrained")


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
    np.testing.assert_allclose(tapered.stiffness(2)[:6, :6] - tapered.modes.stiffness(2)[:6, :6], K, atol=1e-9 * caps)
    assert np.linalg.eigvalsh(tapered.stiffness(2)).min() > -1e-6 * caps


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
    for name in ("stiffness", "benscoter_stiffness", "third_order_stiffness", "gbt_stiffness"):
        got = getattr(s, name)[:6, :6] - getattr(plain, name)[:6, :6]
        np.testing.assert_allclose(got, dK, atol=tol, err_msg=name)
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
    with pytest.raises(ValueError, match="distortional modes"):
        SectionAnalysis.from_thin_walled(_box(), gbt=True, gbt_neighbours=[_box()] * 4, gbt_step=0.1)


def _benchmark():
    path = Path(__file__).resolve().parents[1] / "benchmarks" / "gbt_changing_tube" / "run.py"
    spec = importlib.util.spec_from_file_location("gbt_changing_tube_run", path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def test_changing_tube_follows_its_shell():
    """Tip flap, edge and twist of a circle that turns into an ellipse: within 4 % of the shell on a
    coarse beam, where the modes on prismatic sections leave the beam 9 %, 11 % and 63 % short."""
    run = _benchmark()
    changing = run.beam_over_shell("transition", 16, 20, 4)
    prismatic = run.beam_over_shell("transition", 16, 20, 4, tapered=False)
    for load, ratio in changing.items():
        assert ratio == pytest.approx(1.0, abs=0.04), load
    assert prismatic["flap"] < 0.92 and prismatic["edge"] < 0.90 and prismatic["torque"] < 0.40
