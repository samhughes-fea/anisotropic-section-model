"""How a two-cell box's webs share a shear force (``benchmarks/two_cell_web_shear``): the thin-walled
section gives textbook shear flow, and what separates it from the solid section is the assumption
that the section is rigid in its own plane (R2, A1), not the thin walls and not the code."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "two_cell_web_shear"
_spec = importlib.util.spec_from_file_location("two_cell_web_shear", BENCH / "run.py")
run = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run)


@pytest.fixture(scope="module")
def rows():
    return {(nu, t): run.case(nu, t) for nu in (0.0, 0.3) for t in run.THICKNESSES}


def _gap(row, a, b="solid"):
    return float(np.abs(run.difference(row, a, b)).max())


def test_the_thin_walled_section_gives_textbook_shear_flow(rows):
    thick, thin = run.THICKNESSES
    for nu in (0.0, 0.3):
        assert _gap(rows[nu, thick], "rigid", "textbook") < 2e-4
        assert _gap(rows[nu, thin], "rigid", "textbook") < 0.3 * _gap(rows[nu, thick], "rigid", "textbook")


def test_without_poisson_it_agrees_with_the_solid_section(rows):
    """And the small rest, about 0.1 %, falls with the walls' thickness."""
    thick, thin = run.THICKNESSES
    assert _gap(rows[0.0, thick], "rigid") < 2e-3
    assert _gap(rows[0.0, thin], "rigid") < 0.7 * _gap(rows[0.0, thick], "rigid")


def test_with_poisson_the_gap_is_the_rigid_sections(rows):
    """At 0.3 the rigid section's gap does not fall with the thickness, and thin walls free to move in
    the section plane close it."""
    for t in run.THICKNESSES:
        assert 0.09 < _gap(rows[0.3, t], "rigid") < 0.10
        assert _gap(rows[0.3, t], "deformable") < 8e-3
