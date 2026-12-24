"""ASM's solid section against VABS (``benchmarks/vabs_same_mesh``, parity check C2).

- Always: the published VABS 4.1 run of a rectangle (6 x 6 and stresses of six unit loads),
  which fixes the adapter's orders and signs, and the writer and readers on made-up files.
- When ``vabs_reference.json`` holds a licensed run's numbers: the same meshes.
"""

from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pytest

from anisotropic_section_model.external import vabs
from anisotropic_section_model.solid import SectionMesh, SolidMaterial

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "vabs_same_mesh"
_spec = importlib.util.spec_from_file_location("vabs_same_mesh_run", BENCH / "run.py")
bench = importlib.util.module_from_spec(_spec)
sys.modules[_spec.name] = bench
_spec.loader.exec_module(bench)
CARBON = SolidMaterial(140e9, 10e9, 9e9, 5e9, 4e9, 3.5e9, 0.3, 0.28, 0.45, 1600.0)


def test_published_vabs_run():
    r = bench.published()
    exact = {k: v for k, v in r.items() if k not in ("GA_z", "stress V_z")}
    assert max(map(abs, exact.values())) < 1e-9
    # VABS's 9-node quads carry a term ASM's 8-node quads do not
    assert abs(r["GA_z"]) < 1e-4 and abs(r["stress V_z"]) < 1e-2


def test_writer(tmp_path):
    mesh = SectionMesh.rectangle(1.0, 2.0, 1, 2, CARBON, theta=100.0, alpha=-90.0)
    rows = [r.split() for r in vabs.write_vabs(mesh, tmp_path / "s.sg", (0.1, 0.2, 0.3)).read_text().splitlines() if r]
    assert rows[:3] == [["1", "1"], ["1", "0", "0"], ["1", "0", "0", "0"]]
    assert [float(v) for v in rows[3]] == [-0.3, -0.2, -0.1]        # k1 k2 k3 from (k_X, k_Y, k_Z)
    assert rows[4] == ["13", "2", "1"]
    element = rows[5 + 13]
    assert len(element) == 10 and element[9] == "0" and "0" not in element[1:9]
    assert rows[5 + 13 + 2] == ["1", "1", "270"]                     # theta_1 = alpha
    assert rows[5 + 13 + 4] == ["1", "1", "-80"]                     # theta_3 in -90 to 90
    assert [float(v) for r in rows[-4:] for v in r] == [140e9, 10e9, 9e9, 5e9, 4e9, 3.5e9, 0.3, 0.28, 0.45, 1600.0]
    straight = vabs.write_vabs(mesh, tmp_path / "t.sg").read_text().splitlines()
    assert straight[2] == "0 0 0 0" and straight[3] == "13 2 1"


def test_triangles_leave_the_fourth_slot_empty():
    assert vabs._slots([0, 1, 2, 3, 4, 5], "T6") == [1, 2, 3, 0, 4, 5, 6, 0, 0]


def test_loads_and_readers(tmp_path):
    glb = vabs.write_vabs_loads(tmp_path / "s.sg.glb", [1, 2, 3, 4, 5, 6]).read_text().split("\n\n")[2].splitlines()
    assert [v.split() for v in glb[:2]] == [["1", "6", "2", "3"], ["4", "5"]]       # F1 M1 M2 M3 / F2 F3
    K = np.arange(36.0).reshape(6, 6)
    text = " Classical Stiffness Matrix\n ====\n\n 1 2 3 4\n\n Timoshenko Stiffness Matrix (1-extension)\n ====\n\n"
    (tmp_path / "s.sg.K").write_text(text + "\n".join(" ".join(f"{v:.3E}" for v in row) for row in K) + "\n\n")
    assert np.array_equal(vabs.read_vabs_matrix(tmp_path / "s.sg.K", vabs.STIFFNESS), K)
    assert vabs.to_engine(K)[1, 5] == K[4, 3]                       # M_y is VABS's M2, T its M1
    with pytest.raises(ValueError, match="Mass"):
        vabs.read_vabs_matrix(tmp_path / "s.sg.K", vabs.MASS)
    (tmp_path / "s.sg.S").write_text("0.5 -0.5 11 12 13 22 23 33\n")
    P, S = vabs.read_vabs_stresses(tmp_path / "s.sg.S")
    assert P.tolist() == [[0.5, -0.5]] and S.tolist() == [[11, 22, 33, 23, 13, 12]]


def test_runner_drives_the_program(tmp_path, monkeypatch):
    """The files ``run_vabs`` hands over and reads, with a stand-in program."""
    if sys.platform == "win32":
        pytest.skip("the stand-in is a POSIX script")
    fake = tmp_path / "fakevabs"
    fake.write_text(f"""#!{sys.executable}
import sys, pathlib
name = sys.argv[1]
eye = "\\n".join(" ".join("1.0" if i == j else "0.0" for j in range(6)) for i in range(6))
if len(sys.argv) == 2:
    pathlib.Path(name + ".K").write_text("The 6X6 Mass Matrix\\n" + eye + "\\n\\nTimoshenko Stiffness Matrix\\n" + eye + "\\n")
else:
    assert sys.argv[2] == "20" and pathlib.Path(name + ".glb").exists()
    for s in ("S", "SM"):
        pathlib.Path(name + "." + s).write_text("0 0 1 2 3 4 5 6\\n")
""")
    fake.chmod(0o755)
    monkeypatch.setenv("VABS_PATH", str(fake))
    r = vabs.run_vabs(SectionMesh.rectangle(1.0, 1.0, 1, 1, CARBON), tmp_path / "w", loads=[np.eye(6)[0]])
    assert np.array_equal(r["stiffness"], np.eye(6)) and np.array_equal(r["mass"], np.eye(6))
    assert r["stresses"][0]["section"].tolist() == [[1, 4, 6, 5, 3, 2]]


def test_no_vabs_is_an_error(tmp_path, monkeypatch):
    monkeypatch.delenv("VABS_PATH", raising=False)
    monkeypatch.setattr(vabs.shutil, "which", lambda name: None)
    with pytest.raises(RuntimeError, match="VABS not found"):
        vabs.run_vabs(SectionMesh.rectangle(1.0, 1.0, 1, 1, CARBON), tmp_path)


@pytest.mark.parametrize("case", [*bench.SECTIONS, *bench.CURVED])
def test_same_mesh(case, tmp_path):
    ref = json.loads(bench.REFERENCE.read_text()) if bench.REFERENCE.exists() else {}
    if case not in ref:
        pytest.skip("VABS has not been run (licensed): benchmarks/vabs_same_mesh/run.py --vabs")
    assert bench.input_sha256(case, tmp_path) == ref[case]["input_sha256"], "rerun run.py --vabs (golden-change)"
    r = bench.compare_case(case, ref[case])
    # VABS keeps the initial curvature to second order, ASM solves it exactly
    assert r["stiffness"] < (1e-3 if case in bench.CURVED else 1e-6) and r["mass"] < 1e-8
    assert max(r.get("stress", [0.0])) < 1e-5


def test_writer_refusals(tmp_path):
    mesh = SectionMesh.rectangle(1.0, 1.0, 1, 1, CARBON)
    mesh.ties[0] = [(1, 1.0)]
    with pytest.raises(ValueError, match="tied"):
        vabs.write_vabs(mesh, tmp_path / "s.sg")
