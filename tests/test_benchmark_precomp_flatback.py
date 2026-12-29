"""PreComp at a flatback trailing edge against the once-counted section (``benchmarks/precomp_flatback``).

- Always: the solid section of each case matches the area integrals of its material; PreComp's
  recorded EA, EI and tension centre match their closed-form prediction from that section; the
  recorded inputs are the ones the benchmark builds today; PreComp's edge stiffness is within
  2 % where both face stacks fit in the face height and grows past 7 % where they do not.
- When WISDEM is installed: PreComp rerun through the adapter reproduces the recorded numbers.
"""

from __future__ import annotations

import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks" / "precomp_flatback"


def _load():
    spec = importlib.util.spec_from_file_location("precomp_flatback_run", BENCH / "run.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


run = _load()
REFERENCE = json.loads((BENCH / "precomp_reference.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def compared():
    return run.compare()["cases"]


@pytest.mark.parametrize("case", list(run.CASES))
def test_solid_section_counts_the_material_once(compared, case):
    tol = run.COMPOSITE_TOLERANCE if run.CASES[case][0] == "composite" else run.SOLID_TOLERANCE
    for q in run.QUANTITIES:
        assert abs(compared[case]["solid_difference"][q]) < tol, (case, q, compared[case])


@pytest.mark.parametrize("case", list(run.CASES))
def test_recorded_precomp_is_the_predicted_double_count(compared, case):
    r = compared[case]
    for q in run.QUANTITIES:
        assert abs(r["precomp_difference"][q]) < run.PRECOMP_TOLERANCE, (case, q, r)
    assert r["precomp"]["y_tc"] == pytest.approx(r["predicted"]["y_tc"], abs=run.PRECOMP_TOLERANCE)
    assert sum(r["breakdown"].values()) == pytest.approx(
        r["predicted"]["EI_edge"] / r["once"]["EI_edge"] - 1.0, abs=1e-12)


def test_edge_stiffness_is_close_only_where_both_stacks_fit(compared):
    for case, r in compared.items():
        error = r["precomp_over_solid"]["EI_edge"]
        if r["height"] >= 2 * run.STACK:
            assert 0.01 < error < 0.02, (case, error)
        else:
            assert error > 0.07, (case, error)


def test_recorded_inputs_are_the_built_ones():
    prov = REFERENCE["_provenance"]
    assert prov["program"] == "PreComp" and prov["version"].startswith("WISDEM ")
    assert set(prov["input_sha256"]) == set(run.CASES)
    for case in run.CASES:
        assert run.input_sha256(case) == prov["input_sha256"][case], case


@pytest.mark.external
def test_precomp_rerun_reproduces_the_record():
    from anisotropic_section_model.external.precomp import precomp_available, run_precomp

    if not precomp_available():
        pytest.skip("WISDEM is not installed")
    for case in run.CASES:
        r = run_precomp(run.precomp_section(case))
        for q in (*run.QUANTITIES, "y_tc"):
            assert getattr(r, q) == pytest.approx(REFERENCE[case][q], rel=1e-9), (case, q)
