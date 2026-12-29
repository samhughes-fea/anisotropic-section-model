"""ASM's solid section against OpenSG (``benchmarks/opensg_same_mesh``).

- Always: the writer's input and the stored OpenSG numbers belong together (input hashes),
  and on the same ``Q4`` mesh ASM's 6 x 6 and mass properties match OpenSG's to round-off.
- Slow: the tapered and pretwisted segments. ASM's stations folded into a segment law
  match OpenSG's 3D segment within the measured bounds of ``RESULTS.md``. On the thin boxes
  only the prismatic stations are gated: their solved taper differs from OpenSG's segment
  law, which misses a tapered box's torsional compliance (#283).
- Stresses, thermal loads and failure on ANBA4's straight ``T6`` meshes (``recovery.py``), and the
  thin-walled section against OpenSG's shell walls (``benchmarks/opensg_same_walls``).
- When ``OPENSG_PYTHON`` names a Python with OpenSG: a live run on one section.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "opensg_same_mesh"
sys.path.insert(0, str(BENCH))

from opensg_cases import SECTIONS, SEGMENTS, q4_rectangle, CARBON  # noqa: E402

from anisotropic_section_model.external import opensg as osg  # noqa: E402
from anisotropic_section_model.solid import SectionMesh  # noqa: E402


def _load_run(name="opensg_same_mesh_run", path=BENCH / "run.py"):
    """The benchmark's run.py under a name of its own (other benchmarks have a run.py too)."""
    import importlib.util
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


bench = _load_run()
recovery = _load_run("opensg_recovery", BENCH / "recovery.py")
walls = _load_run("opensg_same_walls_run", BENCH.parent / "opensg_same_walls" / "run.py")

REF = json.loads((BENCH / "opensg_reference.json").read_text())
STRIPS = ["strip_taper_05", "strip_taper_10"]
TWISTS = ["strip_twist_02", "strip_twist_04"]
BOXES = ["alu_box_taper", "composite_box_taper"]


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    folder = tmp_path_factory.mktemp("opensg")
    paths = {}
    for name, build in SECTIONS.items():
        paths[name] = osg.write_opensg_section(build(), folder / f"{name}.yaml", refined=1)
    for name, make in SEGMENTS.items():
        seg = make()
        xs = seg.positions()
        paths[name] = osg.write_opensg_segment([seg.section(x) for x in xs], xs, folder / f"{name}.yaml",
                                               refined=seg.refined, aperiodic=seg.aperiodic)
    return paths


def test_stored_numbers_belong_to_the_written_input(inputs):
    stored = REF["_provenance"]["input_sha256"]
    assert set(stored) == set(inputs)
    for name, path in inputs.items():
        assert osg.input_sha256(path) == stored[name], f"{name}: rerun `run.py --opensg` (golden-change)"


@pytest.mark.parametrize("name", list(SECTIONS))
def test_same_mesh_matches_opensg_to_round_off(name):
    mesh = SECTIONS[name]()
    R = osg.to_engine(REF[name]["const_law"])
    assert bench.scaled(bench.section_stiffness(mesh), R) < 1e-12
    size = float(np.ptp(mesh.nodes, axis=0).max())
    ref = bench.mass_from_opensg(REF[name]["mass"])
    assert bench.mass_error(bench.section_mass(mesh), ref, size) < 1e-12


def test_box_has_its_couplings():
    """The composite box carries extension-twist and bending-shear couplings (engine order)."""
    K = bench.section_stiffness(SECTIONS["composite_box"]())

    def c(i, j):
        return abs(K[i, j]) / np.sqrt(K[i, i] * K[j, j])
    assert c(0, 5) > 0.3 and c(1, 3) > 0.3


def test_orders():
    K = np.arange(36.0).reshape(6, 6)
    E = osg.to_engine(K)
    assert E[5, 5] == K[3, 3] and E[1, 1] == K[4, 4] and E[3, 4] == K[1, 2]
    C = osg.to_engine_classical(np.arange(16.0).reshape(4, 4))
    assert C[3, 3] == 5.0 and C[1, 2] == 11.0


def test_writer_refuses_what_opensg_cannot_take(tmp_path):
    q8 = SectionMesh.rectangle(1.0, 1.0, 1, 1, CARBON)
    with pytest.raises(ValueError, match="8-node"):
        osg.write_opensg_section(q8, tmp_path / "q8.yaml")
    m = q4_rectangle(1.0, 1.0, 2, 2, {1: CARBON})
    tied = SectionMesh(m.nodes, m.elements, m.kinds, m.material_ids, m.theta, m.alpha, m.materials,
                       ties={0: [(1, 1.0)]})
    with pytest.raises(ValueError, match="ties"):
        osg.write_opensg_section(tied, tmp_path / "tied.yaml")
    with pytest.raises(ValueError, match="increase"):
        osg.write_opensg_segment([m, m], [1.0, 0.0], tmp_path / "seg.yaml")


def test_writer_lists_every_element(tmp_path):
    m = SECTIONS["layered_rectangle"]()
    text = osg.write_opensg_section(m, tmp_path / "s.yaml").read_text()
    cells = text.split("cells:\n")[1].split("mat_id:")[0].strip().splitlines()
    assert len(cells) == len(m.elements)
    seg = osg.write_opensg_segment([m, m, m], [0.0, 0.1, 0.2], tmp_path / "g.yaml").read_text()
    assert len(seg.split("cells:\n")[1].split("mat_id:")[0].strip().splitlines()) == 2 * len(m.elements)


# ------------------------------------------------------------------ segments
def _classical(name):
    seg = SEGMENTS[name]()
    return seg, bench.asm_segment(seg), osg.to_engine_classical(REF[name]["const_law"])


@pytest.mark.slow
def test_prismatic_segment_is_the_section():
    seg = SEGMENTS["prismatic_layered"]()
    K = bench.asm_segment(seg)["law"]
    assert bench.scaled(K, osg.to_engine(REF["prismatic_layered"]["const_law"])) < 1e-12


@pytest.mark.slow
@pytest.mark.parametrize("name", STRIPS)
def test_tapered_strip_matches_opensg(name):
    _, a, R = _classical(name)
    assert np.all(np.abs(np.diag(a["law"]) / np.diag(R) - 1) < 5e-3)


@pytest.mark.slow
@pytest.mark.parametrize("name", TWISTS)
def test_pretwisted_strip_matches_opensg(name):
    """Extension-twist coupling, EA and GJ. Flatwise bending is left out: OpenSG's 8-node
    hexahedra converge slowly on it along a strongly twisted strip (``RESULTS.md``)."""
    _, a, R = _classical(name)
    A = a["law"]
    assert abs(A[0, 3] / R[0, 3] - 1) < 1e-3
    assert abs(A[0, 0] / R[0, 0] - 1) < 2e-3
    assert abs(A[3, 3] / R[3, 3] - 1) < 5e-3


@pytest.mark.slow
@pytest.mark.parametrize("name", BOXES + ["sandwich_taper_10"])
def test_prismatic_stations_of_tapered_sections_match_opensg(name):
    _, a, R = _classical(name)
    assert np.all(np.abs(np.diag(a["untapered"]) / np.diag(R) - 1) < 6e-2)
    assert abs(a["untapered"][3, 3] / R[3, 3] - 1) < 1e-2


# ------------------------------------------------------------------ stresses, thermal, failure
RECOVERY = json.loads(recovery.REFERENCE.read_text())


@pytest.mark.parametrize("name", recovery.CASES)
def test_recovery_matches_opensg(name, tmp_path):
    """Stresses under each section force, free thermal strains and residual stresses, and the
    exposures of three criteria; OpenSG and ANBA4 agree with each other too."""
    anba = json.loads((recovery.ANBA4 / "anba4_reference.json").read_text())
    r = recovery.compare_case(name, RECOVERY[name], anba[name])
    assert r["stiffness"] < 1e-9
    assert max(r["stress"].values()) < 1e-8 and r["anba4_opensg"] < 1e-9
    assert r["thermal_strain"] < 1e-9 and r["thermal_stress"] < 1e-8
    assert max(r["exposure"].values()) < 1e-9


# ------------------------------------------------------------------ thin-walled sections
WALLS = json.loads(walls.REFERENCE.read_text())


@pytest.mark.parametrize("name", list(walls.CASES))
def test_thin_walled_section_matches_opensg_shell_walls(name, tmp_path):
    assert osg.input_sha256(walls.write_input(name, tmp_path)) == WALLS[name]["input_sha256"], "rerun run.py --opensg"
    r = walls.compare_case(name, WALLS[name], solid=False)
    EA, EIy, EIz, GAy, GAz, GJ = np.abs(r["thin_opensg"])
    # a Kirchhoff wall leaves out the sandwich core's shear (V10)
    sandwich = name == "box_sandwich"
    assert max(EA, EIy, EIz) < (4.5e-3 if sandwich else 4e-4)
    assert max(GAy, GAz) < (2.3e-2 if sandwich else 1e-3)
    assert GJ < (5e-2 if sandwich else 4e-4)
    assert r["thin_opensg_coupling"] < (1e-2 if sandwich else 2e-4)


@pytest.mark.parametrize("name", list(walls.CASES))
def test_shear_deformable_walls_match_opensg_shell_walls(name):
    """The same model in both codes, sandwich walls included (``solid.WallMesh``, R2 section 3.12)."""
    r = walls.compare_case(name, WALLS[name], solid=False)
    sandwich = name == "box_sandwich"
    assert np.abs(r["walls_opensg"]).max() < (3e-3 if sandwich else 6e-4)
    assert r["walls_opensg_coupling"] < (1.5e-3 if sandwich else 2e-4)
    # an open section's torsion about its shear centre: the same loss of twisting moment at wall ends
    assert abs(r["torsion"]["walls"]) < 8e-3


def test_wall_writer_refuses_an_offset_laminate(tmp_path):
    geo, lam = walls.CASES["box"][0]()
    moved = {k: walls.WallLaminate(v.plies, offset=1e-3) for k, v in lam.items()}
    with pytest.raises(ValueError, match="offset"):
        osg.write_opensg_walls(geo, moved, tmp_path / "w.yaml")


# ------------------------------------------------------------------ live OpenSG
@pytest.mark.skipif(osg.opensg_python() is None, reason="OpenSG not installed (OPENSG_PYTHON)")
def test_live_opensg_run(tmp_path):
    mesh = SECTIONS["layered_rectangle"]()
    out = osg.run_opensg(osg.write_opensg_section(mesh, tmp_path / "s.yaml"))
    assert bench.scaled(bench.section_stiffness(mesh), osg.to_engine(out["const_law"])) < 1e-12
    assert out["version"]


@pytest.mark.parametrize("material_axes", [False, True])
def test_the_writer_refuses_tilted_plies(tmp_path, material_axes):
    """The writer turns a material by two angles only: SM-041 dropped the third in silence."""
    from dataclasses import replace

    mesh = SECTIONS[next(iter(SECTIONS))]()
    tilted = replace(mesh, tilt=[10.0] * len(mesh.elements))
    with pytest.raises(ValueError, match="tilt"):
        osg.write_opensg_section(tilted, tmp_path / "x.yaml", material_axes=material_axes)
    with pytest.raises(ValueError, match="tilt"):
        osg.write_opensg_segment([tilted, tilted], [0.0, 0.1], tmp_path / "x.yaml")
    assert not (tmp_path / "x.yaml").exists()
