"""ASM's section damping matrix against ANBA4's solution of the section (``benchmarks/anba4_damping``).

- The stored ANBA4 numbers belong to the inputs the writer writes today.
- ANBA4's strain energies, summed over the plies, give its own flexibility, so the stored stresses are whole.
- Damping one ply at a time, ASM's loss is that ply's energy loss in ANBA4's solution (axial
  force, bending and torque), and the whole 6 x 6 is ANBA4's stiffness continued to ``C + i C''``.
- With shear forces the energies fall short, as R16 section 3.3 says.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pytest

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "anba4_damping"


def _bench():
    spec = importlib.util.spec_from_file_location("anba4_damping_run", BENCH / "run.py")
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
    assert [list(p) for p in bench.ply_numbers(bench.base_mesh(section))[0]] == STORED[section]["plies"]


@pytest.mark.parametrize("section", bench.SECTIONS)
def test_damping_matches_anba4(section):
    got = bench.compare(section, STORED[section])
    assert got["energy_balance"] < bench.TOLERANCE
    for ply, err in got["plies"].items():
        assert err < bench.TOLERANCE, ply
    assert got["damping"] < bench.TOLERANCE
    assert got["energy_missing_in_shear"] > 1e-3
