"""ASM's layup derivatives against ANBA4's finite differences (``benchmarks/anba4_layup_derivatives``).

- The stored ANBA4 numbers belong to the inputs the writer writes today, one per changed section.
- For each ply angle, tilt and thickness the exact derivatives of the 6 x 6, the mass matrix and
  the cell-mean ply stresses match ANBA4's seven-point differences within ``TOLERANCE``.
- ``without_tilt`` gives ANBA4 the same section by two angles, and refuses plies it cannot.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from anisotropic_section_model.solid import SolidSectionAnalysis

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "anba4_layup_derivatives"


def _bench():
    spec = importlib.util.spec_from_file_location("anba4_layup_derivatives_run", BENCH / "run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


bench = _bench()
STORED = json.loads((BENCH / "anba4_reference.json").read_text())


@pytest.mark.parametrize("section", bench.SECTIONS)
def test_stored_runs_belong_to_todays_inputs(section):
    now, then = bench.fingerprints(section), STORED[section]["fingerprints"]
    assert now.keys() == then.keys()
    for name in now:
        assert bench.fingerprints_match(now[name], then[name]), f"{section} {name}: rerun --anba4"


@pytest.mark.parametrize("section", bench.SECTIONS)
def test_layup_derivatives_match_anba4_differences(section):
    rows = bench.compare(section, STORED[section])
    assert len(rows) == len(bench.PARAMETERS[section])
    for name, row in rows.items():
        for quantity in ("K", "M", "stress"):
            assert row[quantity] < bench.TOLERANCE, (name, quantity)


def test_tilted_plies_reach_anba4_as_the_same_section():
    mesh = bench.SECTIONS["strip"].mesh()
    a, b = SolidSectionAnalysis(mesh).stiffness, SolidSectionAnalysis(bench.without_tilt(mesh)).stiffness
    assert (np.abs(a - b) / bench.scale(a)).max() < 1e-11
    glass = replace(mesh, material_ids=[2] * len(mesh.elements))
    with pytest.raises(ValueError, match="isotropic across its fibre"):
        bench.without_tilt(glass)
