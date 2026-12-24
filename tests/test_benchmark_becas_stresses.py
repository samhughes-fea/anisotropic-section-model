"""ASM's element-centre stresses and Tsai-Wu exposures against BECAS's on the same meshes
(``benchmarks/becas_same_mesh/stresses.py``), and the adapter pieces they use: ``FAILMAT.in``,
the loads file and the stress output reader."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("laminate_constitutive_model")

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "becas_same_mesh"
sys.path.append(str(BENCH))

import stresses as S  # noqa: E402

from anisotropic_section_model.external.becas import (  # noqa: E402
    FAILMAT_AXES,
    read_becas_stresses,
    write_failmat,
    write_loads,
)

STORED = json.loads(S.REFERENCE.read_text()) if S.REFERENCE.exists() else {}
STORED_CASES = [c for c in S.CASES if c in STORED]


def test_tsai_wu_terms_match_lcm():
    rng = np.random.default_rng(3)
    st = S.STRENGTHS[39.0e9][1]
    s = rng.normal(size=(20, 6)) * np.array([400e6, 30e6, 30e6, 20e6, 20e6, 30e6])
    a, b = S.tsai_wu_terms(s, st)
    f = np.array([float(np.ravel(S.tsai_wu(row, st))[0]) for row in s])
    assert np.allclose(S.exposure_from_terms(a, b), f, rtol=1e-13)


def test_two_loads_recover_the_terms():
    a, b = np.array([0.2, 1.5, 0.01]), np.array([-0.3, 0.4, 0.05])
    f1, f2 = a + b, 4 * a + 2 * b
    ra, rb = S.terms_from_indices(f1, f2)
    assert np.allclose(ra, a) and np.allclose(rb, b)
    # at the exposure's reciprocal load the Tsai-Wu function is one
    f = S.exposure_from_terms(a, b)
    assert np.allclose(a / f**2 + b / f, 1.0)


def test_failmat_columns_follow_becas_axes(tmp_path):
    mesh = S.mesh_for("mh104")
    st = S.strengths_for(mesh)
    write_failmat(mesh, tmp_path, st)
    rows = np.loadtxt(tmp_path / "FAILMAT.in", ndmin=2)
    assert rows.shape == (len(mesh.materials), 10)
    glass = st[1]
    t = {"1": glass.Xt, "2": glass.Yt, "3": glass.Zt}
    c = {"1": glass.Xc, "2": glass.Yc, "3": glass.Zc}
    a, b, cc = FAILMAT_AXES
    assert rows[0, 0] == 3
    assert list(rows[0, 1:4]) == [t[a], t[b], t[cc]]
    assert list(rows[0, 7:10]) == [c[a], c[b], c[cc]]


def test_strengths_refuse_an_unknown_material():
    mesh = S.mesh_for("box_cus")
    mesh.materials[1] = type(mesh.materials[1])(1.0, 1.0, 1.0, 0.4, 0.4, 0.4, 0.25, 0.25, 0.25, 1.0)
    with pytest.raises(KeyError):
        S.strengths_for(mesh)


def test_stress_output_reader(tmp_path):
    path = write_loads(tmp_path / "loads.txt", [[1, 2, 3, 4, 5, 6]])
    assert np.loadtxt(path).tolist() == [1, 2, 3, 4, 5, 6]
    text = ("K=\n" + "\n".join(" 1 0 0 0 0 0" for _ in range(6)) + "\n\nLOAD=1\n 1 2 3 4 5 6\n"
            "StressGlobalElement=2 6\n 1 2 3 4 5 6\n 7 8 9 10 11 12\n"
            "StressMaterialElement=2 6\n 6 5 4 3 2 1\n 0 0 0 0 0 1\nFailureElement=2 1\n 0.25\n 0.5\n")
    (tmp_path / "out.txt").write_text(text)
    (r,) = read_becas_stresses(tmp_path / "out.txt")
    assert r["load"] == [1, 2, 3, 4, 5, 6]
    assert r["global"].shape == (2, 6) and r["material"][1, 5] == 1
    assert r["failure"].tolist() == [0.25, 0.5]


@pytest.mark.skipif(not STORED_CASES, reason="no BECAS stress reference stored")
def test_reference_records_provenance():
    prov = STORED["_provenance"]
    assert prov["program"] == "BECAS" and prov["recorded"] and prov["runtime"]


@pytest.mark.parametrize("case", STORED_CASES)
def test_same_mesh_stresses_and_exposures(case):
    info = S.run_one(case, {}, can_run=False)
    r = S.compare(case, info, STORED[case])
    assert r["same_input"], "the stored BECAS numbers were made on other input"
    tol = S.TOLERANCE[case]
    assert r["stress_global"] < tol["stress"]
    assert r["stress_material"] < tol["stress"]
    assert r["index"] < tol["exposure"]
    assert r["exposure"] < tol["exposure"]
    at = S.TOLERANCE_AS_BECAS[case]              # with ASM's strains where BECAS puts the point
    assert r["stress_as_becas"] < at["stress"]
    assert r["exposure_as_becas"] < at["exposure"]
    w = r["worst"]
    assert w["asm_exposure"] == pytest.approx(w["becas_exposure"], rel=tol["exposure"])


def test_straight_walls_agree_to_round_off():
    """The boxes' walls are straight: the gate there is round-off, so the curved cases' looser
    bounds cannot hide a defect common to every element."""
    assert S.TOLERANCE["box_cus"]["stress"] <= 1e-9 and S.TOLERANCE["box_cas"]["exposure"] <= 1e-9


def test_curved_gap_shrinks_with_the_mesh():
    f = S.FINDINGS["mh104_refined"]
    assert all(b < a for a, b in zip(f["stress"], f["stress"][1:]))
    assert max(f["K"]) < 1e-10 and max(f["strain_in_plane"]) < 1e-8


@pytest.mark.parametrize("line, expected", [
    ("GNU Octave (x86_64-w64-mingw32) version 11.3.0", "GNU Octave 11.3.0"),
    ("GNU Octave, version 9.2.0", "GNU Octave 9.2.0"),
    ("GNU Octave 11.3.0", "GNU Octave 11.3.0"),
    ("MATLAB 24.1.0.2537033 (R2024a)", "MATLAB 24.1.0.2537033 (R2024a)"),
])
def test_runtime_version_skips_the_platform_triple(monkeypatch, line, expected):
    import subprocess

    from anisotropic_section_model.external import becas

    monkeypatch.setattr(subprocess, "run", lambda *a, **k: subprocess.CompletedProcess(a, 0, line + "\n", ""))
    assert becas.runtime_version("octave-cli") == expected
