# tests/test_benchmark_wall_buckling_ribs.py
"""A half-wave capped at the rib spacing against a shell model with ribs (benchmarks/wall_buckling_ribs)."""

import importlib.util
from pathlib import Path

import pytest

PATH = Path(__file__).resolve().parents[1] / "benchmarks" / "wall_buckling_ribs" / "run.py"
spec = importlib.util.spec_from_file_location("wall_buckling_ribs", PATH)
run = importlib.util.module_from_spec(spec)
spec.loader.exec_module(run)


def test_foam_cored_box_with_ribs():
    an, bay = run.section((45, -45), 0.01), 0.2
    # compression: the ribs are where the wave is zero, so the strips are exact but for the mesh (1 %)
    load = run.LOADS["compression"]
    assert run.strips(an, load, bay) == pytest.approx(run.shell(an, load, bay), rel=0.01)
    # shear: the skewed wave does not meet the ribs, and the strips are 20 % low, on the safe side
    load = run.LOADS["torque"]
    assert 0.75 < run.strips(an, load, bay) / run.shell(an, load, bay) < 0.85
