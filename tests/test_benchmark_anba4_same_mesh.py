"""ASM's solid section against ANBA4 on the same meshes (``benchmarks/anba4_same_mesh``).

- Always: ``external.anba4`` cuts any mesh into the straight ``T6`` mesh ANBA4 solves, writes
  it, refuses what ANBA4 cannot take, and maps loads and stresses between the two codes' axes.
- Against ``anba4_reference.json`` (ANBA4's numbers, stored by ``run.py --anba4``): on every
  case ASM's 6 x 6, mass matrix, centres and cell-mean stresses (section and material axes)
  match ANBA4's on the same mesh, and the stored input is the one the writer writes today.
- The angle conventions of ``external.anba4`` are the only ones that reproduce ANBA4: the
  composite pipe's couplings change by percent if either sign is flipped.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
BENCH = ROOT / "benchmarks" / "anba4_same_mesh"

from anisotropic_section_model.external import anba4  # noqa: E402
from anisotropic_section_model.solid import GeneralSolidMaterial, SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402


def _bench():
    spec = importlib.util.spec_from_file_location("anba4_same_mesh_run", BENCH / "run.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


@pytest.fixture(scope="module")
def bench():
    return _bench()


@pytest.fixture(scope="module")
def stored():
    return json.loads((BENCH / "anba4_reference.json").read_text())


CASES = ["S1", "S2", "S3_22.5", "C2", "tube", "pipe", "layered_cylinder", "box_cus", "box_cas", "mh104"]


def test_straight_t6_keeps_the_section():
    """Cutting a Q8 mesh into straight T6 keeps area, materials and angles; on straight-sided
    cells the stiffness is the Q8 mesh's to discretisation error only."""
    mat = SolidMaterial(480.0, 120.0, 120.0, 60.0, 50.0, 60.0, 0.19, 0.26, 0.19, 1.0)
    mesh = SectionMesh.rectangle(0.1, 0.05, 8, 4, mat)
    tri = anba4.straight_t6(mesh)
    assert set(tri.kinds) == {"T6"} and len(tri.elements) == 2 * len(mesh.elements)
    for e, conn in enumerate(tri.elements):
        X = tri.nodes[conn]
        assert np.allclose(X[3], 0.5 * (X[0] + X[1])) and np.allclose(X[4], 0.5 * (X[1] + X[2]))
    a, b = SolidSectionAnalysis(mesh), SolidSectionAnalysis(tri)
    assert b.mass_properties["m"] == pytest.approx(a.mass_properties["m"], rel=1e-12)
    assert np.allclose(np.diag(b.stiffness), np.diag(a.stiffness), rtol=2e-2)


def test_writer_refuses_what_anba4_cannot_take(tmp_path):
    mat = SolidMaterial.isotropic(70e9, 0.3, 2700.0)
    with pytest.raises(ValueError, match="straight_t6"):
        anba4.write_anba4(SectionMesh.rectangle(0.1, 0.05, 4, 2, mat), tmp_path / "q.json")
    tri = anba4.straight_t6(SectionMesh.rectangle(0.1, 0.05, 4, 2, mat))
    tri.nodes[tri.elements[0][3]] += [0.0, 1e-3]                # bend one edge
    with pytest.raises(ValueError, match="curved edge"):
        anba4.write_anba4(tri, tmp_path / "c.json")


def test_load_order_round_trip():
    f = np.arange(1.0, 7.0)
    assert np.array_equal(anba4.from_anba4(anba4.to_anba4(f)), f)
    assert anba4.to_anba4(f)[2] == 1.0                           # N is ANBA4's Fz


def test_material_constants_in_anba4_axes(tmp_path):
    """ASM 1 (fibre) is ANBA4's z, 2 (s) its x, 3 (n) its y."""
    mat = SolidMaterial(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 0.1, 0.2, 0.3, 7.0)
    tri = anba4.straight_t6(SectionMesh.rectangle(0.1, 0.05, 2, 1, mat))
    d = json.loads(anba4.write_anba4(tri, tmp_path / "m.json").read_text())
    assert d["materials"][0]["props"] == [2.0, 3.0, 1.0, 5.0, 4.0, 6.0, 0.2, 0.1, 0.3]
    assert d["materials"][0]["rho"] == 7.0


def test_recorded_numbers_carry_their_provenance(stored):
    prov = stored["_provenance"]
    assert prov["program"] == "ANBA4" and prov["version"] and prov["runtime"] and prov["recorded"]
    assert prov["command"].startswith("python benchmarks/anba4_same_mesh/run.py")
    assert set(CASES) <= set(stored)


@pytest.mark.parametrize("case", CASES)
def test_asm_matches_anba4_on_the_same_mesh(bench, stored, case):
    ref = stored[case]
    mesh = bench.mesh_for(case)
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        fp = bench.fingerprint(anba4.write_anba4(mesh, Path(tmp) / "x.json"))
    assert bench.fingerprints_match(fp, ref["fingerprint"]), "the writer now writes another input: rerun --anba4"
    A = bench.asm(mesh, ref["load"], ref["stress_cells"])
    assert bench.scaled(A["K"], ref["K"]) < 1e-8
    assert bench.scaled(A["M"], ref["M"]) < 1e-10
    c = bench.centres_from_K(ref["K"])
    size = bench.size_of(mesh)
    for key in ("shear_centre", "tension_centre"):
        assert np.hypot(*np.subtract(A[key], c[key])) / size < 1e-8
    assert bench.stress_error(A["global"], ref["global"]) < 1e-8
    assert bench.stress_error(A["local"], ref["local"]) < 1e-8


def test_angle_signs_are_fixed_by_anba4(bench, stored):
    """Flipping the fibre or the plane angle moves the pipe's 6 x 6 off ANBA4's by percent."""
    mesh = bench.mesh_for("pipe")
    ref = np.asarray(stored["pipe"]["K"])
    p = list(anba4.ANBA4_FROM_ASM)
    for flip in ("theta", "alpha"):
        m = anba4.straight_t6(bench.CASES["pipe"][0](1, "Q8"))
        if flip == "theta":
            m.theta = [-t for t in m.theta]
        else:
            m.alpha = [-a for a in m.alpha]
        K = SolidSectionAnalysis(m).stiffness[np.ix_(p, p)]
        assert bench.scaled(K, ref) > 1e-2
    assert bench.scaled(SolidSectionAnalysis(mesh).stiffness[np.ix_(p, p)], ref) < 1e-8


def test_converged_meshes_close_on_asm(stored, bench):
    """On every refined case ANBA4's 6 x 6 approaches ASM's converged one as the mesh halves."""
    out = json.loads((BENCH / "results.json").read_text())["converged"]
    for case, c in out.items():
        errs = [r["anba4_vs_asm_converged"] for r in c["rows"]]
        assert all(b < a for a, b in zip(errs, errs[1:])), case
        assert errs[-1] < 1e-3, case


def test_the_writer_refuses_tilted_and_general_plies(tmp_path):
    """ANBA4 takes two angles and orthotropic constants: SM-041 dropped the third angle in silence."""
    nodes = np.array([[0.0, 0.0], [0.02, 0.0], [0.02, 0.01], [0.0, 0.01]])
    carbon = SolidMaterial.transversely_isotropic(131e9, 8.7e9, 4.6e9, 0.31, 3.1e9)

    def mesh(material, tilt):
        return anba4.straight_t6(SectionMesh(nodes, [np.arange(4)], ["Q4"], [1], [0.0], [0.0], {1: material}, tilt=tilt))

    assert mesh(carbon, [10.0]).tilt == [10.0, 10.0]
    with pytest.raises(ValueError, match="tilt"):
        anba4.write_anba4(mesh(carbon, [10.0]), tmp_path / "x.json")
    with pytest.raises(ValueError, match="general anisotropic"):
        anba4.write_anba4(mesh(GeneralSolidMaterial(carbon.stiffness()), None), tmp_path / "x.json")
    assert not (tmp_path / "x.json").exists()
    anba4.write_anba4(mesh(carbon, [0.0]), tmp_path / "x.json")
