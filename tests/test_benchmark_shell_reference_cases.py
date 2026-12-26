"""ASM's sections against shell-fem's reference cases R1 to R7 (``benchmarks/shell_reference_cases``).

- Always: the stored results agree with the shell within the bounds of the V manual (V14), the
  report is the stored results', and the quickest case is run again.
- Slow: one part of every other case is run again.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "shell_reference_cases"
_spec = importlib.util.spec_from_file_location("shell_reference_cases_run", BENCH / "run.py")
bench = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = bench
sys.path.insert(0, str(BENCH))
try:
    _spec.loader.exec_module(bench)
finally:
    sys.path.remove(str(BENCH))
REF = json.loads(bench.REFERENCE.read_text(encoding="utf-8"))
STORED = json.loads(bench.RESULTS.read_text(encoding="utf-8"))


def _direct(errors):
    return max(abs(errors[k]) for k in bench.LOADS)


def _leaves(tree):
    if isinstance(tree, dict):
        return [x for v in tree.values() for x in _leaves(v)]
    return [x for v in tree for x in _leaves(v)] if isinstance(tree, list) else [float(tree)]


def test_the_report_is_the_stored_results():
    assert set(REF["_provenance"]) == {"repository", "commit", "date", "command"}
    assert bench.report(STORED, REF) == bench.REPORT.read_text(encoding="utf-8")


def test_tip_motions_agree_on_the_mode_basis():
    for v in STORED["R1"].values():
        assert v["modes"] == pytest.approx(v["shell"], rel=4e-3)
    for tube, models in {**STORED["R2"], **STORED["R3"]}.items():
        assert _direct(models["modes"]) < 1.3e-2 and models["modes"]["coupling"] < 1.6e-2, tube


def test_the_6x6_leaves_out_end_effects_and_needs_the_taper():
    assert all(_direct(STORED["R2"][f"{w}/straight"]["6x6"]) < 0.04 for w in ("aluminium", *bench.WALL_ANGLES))
    assert STORED["R2"]["off_axis/pretwisted"]["6x6"]["mz"] > 0.25
    taper = STORED["R3"]["sandwich/tapered"]
    assert _direct(taper["6x6"]) < 0.012
    assert taper["6x6, prismatic stations"]["fy"] > 0.1
    assert taper["6x6, 0 degrees along the generators"]["fx"] < -0.02      # another layup, not an error


def test_heated_and_moist_tubes_extend_and_twist_alike():
    for state, v in STORED["R4"].items():
        shell, modes = v["shell"], v["modes"]
        if state.endswith("gradient"):          # against the heated tube: both hardly extend
            heated = STORED["R4"][state.replace("gradient", "heated")]["shell"]["extension"]
            assert abs(modes["extension"] - shell["extension"]) < 0.025 * abs(heated), state
        else:
            assert modes["extension"] == pytest.approx(shell["extension"], rel=0.013), state
            if state.startswith("aluminium"):   # a curved laminate also bends as it thickens, which a shell leaves out
                assert modes["growth"] == pytest.approx(shell["growth"], rel=5e-3), state
    for state in ("heated", "moist"):
        v = STORED["R4"][f"off_axis/{state}"]
        assert v["modes"]["twist"] == pytest.approx(v["shell"]["twist"], rel=1.2e-2)


def test_stresses_near_a_clamp_and_through_a_ply_drop():
    for part, group in STORED["R5"].items():
        for name, v in group.items():
            if name != "shear_centre_root":     # the clamp's own section: not converged in the modes
                assert np.allclose(v["modes"], v["shell"], rtol=0.014), (part, name)


def test_the_tape_carries_the_rules_angle():
    r = STORED["R6"]
    for k, bound in (("axial_extension", 5e-3), ("axial_twist", 5e-3), ("torque_twist", 1e-3)):
        assert r["cylinder"]["modes"][k] == pytest.approx(r["cylinder"]["shell"][k], rel=bound)
    ratio = {m: r["cone"][m]["axial_twist"] / r["cone, constant angle"][m]["axial_twist"] for m in ("shell", "6x6")}
    assert ratio["6x6"] == pytest.approx(ratio["shell"], abs=4e-3) and max(ratio.values()) < 0.995


def test_a_general_material_is_the_turned_ply():
    assert max(v["difference"] for v in STORED["R7"].values()) < 1e-10


def _runs_as_stored(case, part=None):
    got = json.loads(json.dumps(bench._run((case, part, REF[case]))))
    want = {k: STORED[case][k] for k in got}
    a, b = np.array(_leaves(got)), np.array(_leaves(want))
    # relative for the numbers themselves, absolute for errors and round-off
    assert np.all(np.abs(a - b) < 1e-3 * np.abs(b) + (2e-4 if case in ("R2", "R3", "R5") else 1e-7))


def test_the_boxes_run_as_stored():
    _runs_as_stored("R1")


@pytest.mark.slow
@pytest.mark.parametrize("case, part", [("R2", "off_axis/curved_pretwisted"), ("R3", "sandwich/tapered"), ("R4", "cross_ply"),
                                        ("R5", None), ("R6", None), ("R7", None)])
def test_the_cases_run_as_stored(case, part):
    _runs_as_stored(case, part)
