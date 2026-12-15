"""Run ANBA4 on a section written by ``anisotropic_section_model.external.anba4.write_anba4``.

    python run_anba4.py section.json results.json

This driver is ours; it only calls ANBA4's public API (``anba4.anbax``, ``material``) and
DOLFIN's mesh editor. ANBA4 (GPL-3.0) and DOLFIN are never part of ASM: run this script with
an interpreter that has them (``ANBA4_PYTHON``).
"""
import json
import os
import sys
import time

# this folder holds ASM's own ``anba4.py`` adapter; keep it from shadowing the ANBA4 package
_HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:] = [p for p in sys.path if os.path.abspath(p or os.curdir) != _HERE]

import numpy as np  # noqa: E402


def main(inp, out):
    """Solve the section in ``inp`` with ANBA4 and write its 6 x 6, mass matrix and cell-mean
    stresses for each load to ``out`` (JSON)."""
    import platform

    import dolfin
    from dolfin import Mesh, MeshEditor, MeshFunction, Point, parameters
    from anba4 import anbax, material

    with open(inp) as f:
        data = json.load(f)
    parameters["form_compiler"]["optimize"] = True
    parameters["form_compiler"]["quadrature_degree"] = int(data.get("quadrature_degree", 4))
    nodes = np.asarray(data["nodes"], dtype=float)
    cells = np.asarray(data["cells"], dtype=np.int64)
    mesh = Mesh()
    ed = MeshEditor()
    ed.open(mesh, "triangle", 2, 2)
    ed.init_vertices(len(nodes))
    for i, (x, y) in enumerate(nodes):
        ed.add_vertex(i, Point(float(x), float(y)))
    ed.init_cells(len(cells))
    for i, c in enumerate(cells):
        ed.add_cell(i, np.asarray(c, dtype=np.uintp))
    ed.close()
    lib = []
    for m in data["materials"]:
        if m["kind"] == "isotropic":
            lib.append(material.IsotropicMaterial(np.array([m["E"], m["nu"]], dtype=float), float(m["rho"])))
        else:
            p = np.array(m["props"], dtype=float).reshape(3, 3)
            lib.append(material.OrthotropicMaterial(p, float(m["rho"])))
    mats = MeshFunction("size_t", mesh, 2, 0)
    fibre = MeshFunction("double", mesh, 2, 0.0)
    plane = MeshFunction("double", mesh, 2, 0.0)
    for i in range(len(cells)):
        mats.set_value(i, int(data["material"][i]))
        fibre.set_value(i, float(data["fibre"][i]))
        plane.set_value(i, float(data["plane"][i]))
    t0 = time.perf_counter()
    solver = anbax(mesh, int(data.get("degree", 2)), lib, mats, plane, fibre)
    K = solver.compute()
    K = np.array(K.getValues(range(6), range(6)))
    M = solver.inertia()
    M = np.array(M.getValues(range(6), range(6)))
    res = dict(K=K.tolist(), M=M.tolist(), seconds=time.perf_counter() - t0, cells=len(cells),
               vertices=len(nodes), program="ANBA4",
               runtime=f"Python {platform.python_version()}, DOLFIN {dolfin.__version__}, {platform.system()} {platform.machine()}",
               loads=[])
    dm = solver.STRESS_FS.dofmap()
    order = [dm.cell_dofs(i) for i in range(len(cells))]
    for load in data.get("loads", []):
        entry = {"load": load}
        for ref in ("global", "local"):
            solver.stress_field(load[:3], load[3:], ref, "anba")
            v = solver.STRESS.vector().get_local()
            entry[ref] = [v[d].tolist() for d in order]
        res["loads"].append(entry)
    with open(out, "w") as f:
        json.dump(res, f)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
