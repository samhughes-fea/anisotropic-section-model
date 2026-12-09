"""ASM's thin-walled section against PreComp on the same tubes (``benchmarks/precomp_same_section``).

- Always: ASM's EA, EI and GJ of each tube match PreComp's recorded numbers once PreComp's
  outer-perimeter factor and its per-ply hoop condensation are taken out; the recorded inputs
  are the ones the benchmark builds today; the per-ply condensation is 1 where no ply has
  shear-hoop coupling; nothing in the package imports the adapter.
- When WISDEM is installed: PreComp rerun through the adapter reproduces the recorded numbers.
"""

from __future__ import annotations

import ast
import importlib.util
import json
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks" / "precomp_same_section"


def _load():
    spec = importlib.util.spec_from_file_location("precomp_same_section_run", BENCH / "run.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


run = _load()
REFERENCE = json.loads((BENCH / "precomp_reference.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module")
def compared():
    return run.compare()["cases"]


@pytest.mark.parametrize("case", list(run.CASES))
def test_asm_against_recorded_precomp(compared, case):
    for q in run.QUANTITIES:
        assert abs(compared[case][q]["difference"]) < run.TOLERANCE, (case, q, compared[case][q])


def test_recorded_inputs_are_the_built_ones():
    prov = REFERENCE["_provenance"]
    assert prov["program"] == "PreComp" and prov["version"].startswith("WISDEM ")
    assert set(prov["input_sha256"]) == set(run.CASES)
    for case in run.CASES:
        assert run.input_sha256(case) == prov["input_sha256"][case], case


def test_shear_ratio_is_one_without_shear_hoop_coupling():
    assert run.precomp_shear_ratio("iso_tube") == pytest.approx(1.0, rel=1e-12)
    assert run.precomp_shear_ratio("ud_tube") == pytest.approx(1.0, rel=1e-12)
    # +-45 plies: PreComp keeps a third of a balanced wall's shear stiffness, two thirds of
    # the unsymmetric one's
    assert run.precomp_shear_ratio("pm45_tube") == pytest.approx(0.3327, abs=1e-4)
    assert run.precomp_shear_ratio("pm45_unsym_tube") == pytest.approx(0.6660, abs=1e-4)


def test_package_does_not_import_the_adapter():
    src = ROOT / "src" / "anisotropic_section_model"
    for path in src.rglob("*.py"):
        if path.parent.name == "external":
            continue
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            names = []
            if isinstance(node, ast.Import):
                names = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module]
            assert not any("external.precomp" in n or n.startswith("wisdem") for n in names), path


@pytest.mark.external
def test_precomp_rerun_reproduces_the_record():
    from anisotropic_section_model.external.precomp import precomp_available, run_precomp

    if not precomp_available():
        pytest.skip("WISDEM is not installed")
    for case in run.CASES:
        r = run_precomp(run.precomp_section(case))
        for q in run.QUANTITIES:
            assert getattr(r, q) == pytest.approx(REFERENCE[case][q], rel=1e-9), (case, q)
