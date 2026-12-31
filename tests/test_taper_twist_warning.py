"""``with_taper`` warns where it leaves out how a taper couples bending with twist (D6 SA-006)."""

import warnings

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, solid_section_taper
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.taper import section_taper

ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
LAMS = {1: WallLaminate([make_ply(ALU, 0.010, 0.0)]), 2: WallLaminate([make_ply(ALU, 0.003, 0.0)])}
D = 1e-3


def box(x, left, right, depth=0.0, width=0.0):
    """Depths ``left`` and ``right``, falling at the rate ``depth``; the width falls about its middle or,
    given as ``(rate, side)``, from one side."""
    rate, side = width if isinstance(width, tuple) else (width, 0.0)
    c = [y - rate * (y - side) * x for y in (-0.2, 0.2)]
    a, b = 0.5 * left * (1 - depth * x), 0.5 * right * (1 - depth * x)
    return MidlineGeometry({1: (c[0], -a), 2: (c[1], -b), 3: (c[1], b), 4: (c[0], a)},
                           [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 2)])


def tapered(kind, *shape, **rates):
    ends = [box(x, *shape, **rates) for x in (-D, D)]
    if kind == "thin":
        return SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(box(0, *shape), LAMS)), section_taper(*ends, LAMS, 2 * D)
    a, m, b = (SectionMesh.from_thin_walled(g, LAMS, elements_along=4) for g in (ends[0], box(0, *shape), ends[1]))
    return SectionAnalysis.from_solid(SolidSectionAnalysis(m)), solid_section_taper(a, b, 2 * D)


@pytest.mark.parametrize("kind", ["thin", "solid"])
@pytest.mark.parametrize("shape, rates", [((0.24, 0.12), {"depth": 0.02}), ((0.2, 0.2), {"width": (0.02, -0.2)})])
def test_warns_where_bending_should_twist(kind, shape, rates):
    section, taper = tapered(kind, *shape, **rates)
    with pytest.warns(UserWarning, match="SA-006") as seen:
        section.with_taper(taper)
    assert seen[0].filename == __file__


@pytest.mark.parametrize("kind", ["thin", "solid"])
@pytest.mark.parametrize("rates", [{"depth": 0.1}, {"width": 0.1}, {"depth": 0.1, "width": 0.1}])
def test_silent_on_a_symmetric_section_and_taper(kind, rates):
    section, taper = tapered(kind, 0.2, 0.2, **rates)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        section.with_taper(taper)


def test_no_result_moves():
    section, taper = tapered("thin", 0.24, 0.12, depth=0.02)
    with pytest.warns(UserWarning, match="SA-006"):
        got = section.with_taper(taper)
    assert np.array_equal(got.stiffness, section.stiffness + taper.matrix())
