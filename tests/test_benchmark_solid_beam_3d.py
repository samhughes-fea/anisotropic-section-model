"""ASM's sections against 3D solid beams in CalculiX and Abaqus (``benchmarks/solid_beam_3d``).

- Always: the energy algebra, the deck and the reader; and the recorded energies belong to the
  deck written today and match ASM's stations within the bounds of ``RESULTS.md``.
- With ``ccx`` installed: a small live run.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from anisotropic_section_model.external import solid_beam as sb
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "solid_beam_3d"
_spec = importlib.util.spec_from_file_location("solid_beam_3d_run", BENCH / "run.py")
bench = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = bench
_spec.loader.exec_module(bench)
REF = json.loads(bench.REFERENCE.read_text())
RUNS = [(p, c) for p in REF for c in bench.CASES]
CARBON = bench.CARBON


def _small(n: int = 20, m: int = 2) -> sb.SolidBeam:
    mesh = SectionMesh.rectangle(0.1, 0.05, m, m, CARBON, theta=30.0)
    return sb.SolidBeam(lambda x: mesh, np.linspace(0.0, 1.0, n + 1), (0.5, 0.6))


def test_energies_give_a_uniform_beams_flexibility_back():
    beam = _small()
    S = SolidSectionAnalysis(beam.section(0.0)).flexibility
    W = sb.beam_energies(beam, lambda x: S)
    assert np.allclose(sb.flexibility_from_energies(beam, W), S, rtol=1e-9, atol=1e-12 * np.abs(S).max())


def test_tip_loads_are_the_unit_section_forces():
    beam = _small()
    y, z = beam.section(1.0).nodes.T
    P = beam.tip_loads()
    F = np.array([P[:, :, 0].sum(1), P[:, :, 0] @ z, -P[:, :, 0] @ y, P[:, :, 1].sum(1), P[:, :, 2].sum(1),
                  P[:, :, 2] @ y - P[:, :, 1] @ z])
    assert np.allclose(F, np.eye(6), atol=1e-12)


def test_body_is_the_extruded_section():
    beam = _small()
    X, cells = beam.body()
    assert len(cells) == 20 * 4 and len(np.unique(cells)) == len(X)
    v = sb._point_volumes(beam)
    assert v.min() > 0.0 and v.sum() == pytest.approx(0.1 * 0.05 * 0.1, rel=1e-12)


def test_reader_takes_both_programs_tables(tmp_path):
    """CalculiX prints tensor shear strains and the orientation's name, Abaqus engineering
    ones and a footnote; the energies are the same."""
    beam = _small()
    n_e, layers = 4, beam.slab_layers()
    elements = [k * n_e + e + 1 for k in layers for e in range(n_e)]
    rng = np.random.default_rng(1)
    S, E = rng.normal(size=(2, 6, len(elements), 8, 6))
    w = sb._point_volumes(beam)
    want = np.einsum("iepk,ep,jepk->ij", S, w, E)
    for shear, foot, tail in (("tensor", "", " OR1"), ("engineering", " OR", "")):
        half = np.array([1, 1, 1] + [0.5 if shear == "tensor" else 1.0] * 3)
        lines = []
        for i in range(6):
            for A in (S[i], E[i] * half):
                lines.append(" some heading with 1 number")
                lines += [f" {e} {p + 1}{foot} " + " ".join(f"{v:.12E}" for v in A[a, p]) + tail
                          for a, e in enumerate(elements) for p in range(8)]
        dat = tmp_path / f"{shear}.dat"
        dat.write_text("\n".join(lines))
        assert np.allclose(sb.read_energies(beam, dat, shear), 0.5 * (want + want.T), rtol=1e-9)
    dat.write_text("\n".join(lines[:-1]))
    with pytest.raises(RuntimeError, match="expected"):
        sb.read_energies(beam, dat, "engineering")


def test_refusals():
    mesh = SectionMesh.rectangle(0.1, 0.05, 2, 2, CARBON)
    with pytest.raises(ValueError, match="stations"):
        sb.SolidBeam(lambda x: mesh, np.linspace(0, 1, 11), (0.5, 0.65)).slab_layers()


@pytest.mark.parametrize("program", list(REF))
def test_recorded_numbers_belong_to_the_deck_written_today(program, tmp_path):
    prov = REF[program]["_provenance"]
    assert prov["program"] and prov["version"] and prov["recorded"]
    for name in ("layered_rectangle", "strip_twist"):
        assert bench.input_sha256(name, tmp_path) == REF[program][name]["input_sha256"], "rerun run.py (golden-change)"


@pytest.fixture(scope="module")
def compared():
    return {}


@pytest.mark.slow
@pytest.mark.parametrize("program, name", RUNS)
def test_sections_match_the_solid_beams(program, name, compared):
    if name not in compared:
        compared[name] = bench.compare_case(name, REF)
    r = compared[name][program]
    bound = 5e-3
    if name == "composite_box_taper":       # first order in a taper that is fast for its end zones
        bound = 3.5e-2
        assert abs(r["prismatic"][5]) > 0.2                 # the taper's own effect on the torsion
    if name == "alu_box_taper":
        assert abs(r["prismatic"][5]) > 0.1
    assert np.abs(r["solved"]).max() < bound
    assert r["solved_coupling"] < bound


@pytest.mark.slow
@pytest.mark.skipif(sb.find_calculix() is None, reason="CalculiX (ccx) not installed")
def test_live_calculix(tmp_path):
    beam = _small(m=4)                      # two elements each way are 3 % soft in GA_z (reduced integration)
    r = sb.run_calculix(beam, tmp_path)
    S, S3 = SolidSectionAnalysis(beam.section(0.0)).flexibility, sb.flexibility_from_energies(beam, r["energies"])
    d = np.sqrt(np.diag(S))
    assert np.abs((S3 - S) / np.outer(d, d)).max() < 1e-2
    assert r["version"] != "unknown"
