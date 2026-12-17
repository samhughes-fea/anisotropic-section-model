"""``section_analysis_derivative`` of a 2D section with its mode basis and named thermal loads
(contract v3.17, B3.4). The values against differences of rebuilt sections, on every
geometry, are in ``test_coverage_grid.py`` (row "section contract (frame B)")."""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent))

import test_coverage_grid as grid  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis, _FIELD_MAPS  # noqa: E402
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative  # noqa: E402
from anisotropic_section_model.solid.mode_basis_derivative import mode_basis_derivative  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter,  # noqa: E402
                                                                     section_analysis_derivative)

PARAM = LayupParameter(1, 1, "angle")
LOADS = {"hot": grid._FIELD}


@pytest.fixture(scope="module")
def heated():
    return grid._twin(grid._box("tapered, curved and twisted"), hygrothermal=grid._EXPANSION)


def test_fields_are_the_engine_derivatives_in_b(heated):
    sa = SectionAnalysis.from_solid(heated, mode_basis="beam", hygrothermal=LOADS)
    d = section_analysis_derivative(sa, solid_section_derivative(heated, PARAM, mode_basis="beam",
                                                                 hygrothermal=LOADS))
    assert d.frame == "B" and d.mode_basis.frame == "B"
    raw = mode_basis_derivative(heated, PARAM, "beam", loads=LOADS)
    back = _FIELD_MAPS["mode_basis"](d.mode_basis, False)
    assert back.frame == "engine"
    for k in ("stiffness", "mass", "stiffness_rate", "mass_rate", "mass_blocks", "fields"):
        np.testing.assert_allclose(getattr(back, k), getattr(raw, k), rtol=0, atol=1e-12 * np.abs(getattr(raw, k)).max())
    np.testing.assert_allclose(back.loads["hot"], raw.loads["hot"], rtol=1e-12, atol=0)
    # the free beam is mapped as SectionAnalysis.hygrothermal is
    h = d.hygrothermal["hot"]
    assert h.free_strains.shape == (6,) and h.forces.shape == (6,)


def test_without_the_arguments_the_fields_stay_none(heated):
    sa = SectionAnalysis.from_solid(heated, mode_basis="beam", hygrothermal=LOADS)
    d = section_analysis_derivative(sa, solid_section_derivative(heated, PARAM))
    assert d.mode_basis is None and d.hygrothermal is None


def test_a_derivative_of_other_loads_or_basis_is_refused(heated):
    sa = SectionAnalysis.from_solid(heated, mode_basis="beam", hygrothermal=LOADS)
    other = solid_section_derivative(heated, PARAM, hygrothermal={"cold": grid._FIELD})
    with pytest.raises(ValueError, match="hygrothermal loads"):
        section_analysis_derivative(sa, other)
    plain = SectionAnalysis.from_solid(heated)
    with pytest.raises(ValueError, match="mode basis"):
        section_analysis_derivative(plain, solid_section_derivative(heated, PARAM, mode_basis="beam"))
    with pytest.raises(ValueError, match="need a mode_basis"):
        solid_section_derivative(heated, PARAM, mode_basis_geometric=True)
