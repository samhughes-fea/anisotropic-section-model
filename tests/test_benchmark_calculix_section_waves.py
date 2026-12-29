"""ASM's section dynamics against CalculiX on a slab of the same mesh (``benchmarks/calculix_section_waves``).

- The stored CalculiX numbers belong to the inputs the benchmark writes today.
- Waves and cut-on frequencies agree, at rest, under a steady stress and spinning, and would not
  if ASM left the stress and the spin out.
- ASM's steady stresses are in equilibrium in CalculiX.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "calculix_section_waves"


def _bench():
    spec = importlib.util.spec_from_file_location("calculix_section_waves_run", BENCH / "run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


bench = _bench()
STORED = json.loads((BENCH / "calculix_reference.json").read_text())


@pytest.mark.parametrize("name", bench.CASES)
def test_stored_runs_belong_to_todays_inputs(name):
    case = bench.CASES[name]
    now, then = bench.inputs(bench.SECTIONS[case.section](), case), STORED[name]["inputs"]
    assert now["ints_sha256"] == then["ints_sha256"], "rerun --calculix"
    np.testing.assert_allclose(now["sums"], then["sums"], rtol=1e-10, err_msg="rerun --calculix")


@pytest.mark.parametrize("name", bench.CASES)
def test_frequencies_match_calculix(name):
    case = bench.CASES[name]
    got = bench.compare(name, STORED[name])
    assert got["modes"] == case.keep
    assert got["error"] < case.tolerance
    if any(case.force) or case.spin:
        assert got["left_out"] > 1e-2
        assert STORED[name]["steady_displacement"] < 1e-6
