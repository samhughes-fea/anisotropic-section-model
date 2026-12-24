"""VABS on ASM's section meshes: input writer, runner and readers (parity check C2).

VABS (Yu, Hodges and co-workers; sold by AnalySwift) is licensed: it is found on the machine
(``VABS_PATH``, or ``VABS`` on ``PATH``), run as a program and never bundled, and neither its
files nor its examples belong in this repository. The formats are those of its public
documentation (https://github.com/wenbinyugroup/vabs-doc).

- ``write_vabs``: a ``SectionMesh`` (``T6``, ``Q8``, ``Q4``) as VABS homogenization input in the
  new format, Timoshenko model, straight or with an initial twist and curvatures.
- ``write_vabs_loads``: the ``.glb`` file of one set of section forces.
- ``read_vabs_matrix``, ``read_vabs_stresses``: the matrices of the ``.K`` file and the Gauss
  points' stresses (``.S`` in beam axes, ``.SM`` in material axes).
- ``run_vabs``: write, run and read, with one recovery run per load.

Conventions. VABS's ``x1, x2, x3`` are the engine's ``x, y, z``; its section forces are
``[F1 F2 F3 M1 M2 M3]`` (axial, shears, torque, bending) and its stresses ``[11 12 13 22 23
33]``. ``theta_1`` turns the ply plane about ``x1`` (ASM's ``alpha``) and ``theta_3`` the fibre
about the ply's normal (ASM's ``theta``), both right-handed as in ASM. The orders and signs of
forces and stresses are checked against a published VABS 4.1 run
(``benchmarks/vabs_same_mesh``).
"""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.external.becas import _fortran_float
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh

__all__ = ["VABS_FROM_ENGINE", "STRESS_FROM_ASM", "find_vabs", "read_vabs_matrix", "read_vabs_stresses",
           "run_vabs", "to_engine", "write_vabs", "write_vabs_loads"]

Array = npt.NDArray[np.float64]
#: engine ``[N, M_y, M_z, V_y, V_z, T]`` -> VABS ``[F1, F2, F3, M1, M2, M3]``
VABS_FROM_ENGINE = (0, 3, 4, 5, 1, 2)
#: ASM Voigt ``[xx, yy, zz, yz, xz, xy]`` (or material ``[11, 22, 33, 23, 13, 12]``) -> VABS
#: ``[11, 12, 13, 22, 23, 33]``
STRESS_FROM_ASM = (0, 5, 4, 1, 3, 2)
#: headings of the ``.K`` file
STIFFNESS, MASS = "Timoshenko Stiffness Matrix", "Mass Matrix"


def to_engine(A: npt.ArrayLike) -> Array:
    """A 6 x 6 in VABS's order in the engine's."""
    inv = np.argsort(VABS_FROM_ENGINE)
    return np.asarray(A, dtype=float)[np.ix_(inv, inv)]


def _num(v: float) -> str:
    return f"{float(v) + 0.0:.15g}"


def _slots(conn: Sequence[int], kind: str) -> List[int]:
    """VABS's nine node slots (from 1; 0 where the element has no node)."""
    ids = [int(c) + 1 for c in conn]
    if kind == "T6":                        # corners 1-3, slot 4 empty, mid-sides 5-7
        return ids[:3] + [0] + ids[3:] + [0, 0]
    return ids + [0] * (9 - len(ids))


def write_vabs(mesh: SectionMesh, path, initial_curvature: Optional[Sequence[float]] = None) -> Path:
    """Write ``mesh`` as VABS homogenization input (``.sg``).

    ``initial_curvature`` is ``(k_X, k_Y, k_Z)`` in frame B, as ``SolidSectionAnalysis`` takes
    it; VABS's ``k1, k2, k3`` are the engine's rates ``(-k_Z, -k_Y, -k_X)``."""
    if mesh.ties:
        raise ValueError("write_vabs does not write tied meshes")
    if mesh.tilt is not None and np.any(np.asarray(mesh.tilt) != 0.0):
        raise NotImplementedError("write_vabs does not write fibre tilts: VABS's ply has two angles")
    layers: Dict[Tuple[int, float], int] = {}
    materials = {m: i for i, m in enumerate(mesh.materials, 1)}
    layer_of = []
    for m, theta in zip(mesh.material_ids, mesh.theta):
        turned = (float(theta) + 90.0) % 180.0 - 90.0        # VABS takes -90 to 90 degrees
        layer_of.append(layers.setdefault((materials[m], turned), len(layers) + 1))
    curved = initial_curvature is not None and any(float(k) != 0.0 for k in initial_curvature)
    lines = [f"1 {len(layers)}", "1 0 0", f"{int(curved)} 0 0 0"]
    if curved and initial_curvature is not None:
        kX, kY, kZ = (float(k) for k in initial_curvature)
        lines.append(" ".join(map(_num, (-kZ, -kY, -kX))))
    lines += [f"{len(mesh.nodes)} {len(mesh.elements)} {len(materials)}", ""]
    lines += [f"{i} {_num(y)} {_num(z)}" for i, (y, z) in enumerate(mesh.nodes, 1)] + [""]
    for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds), 1):
        lines.append(f"{e} " + " ".join(map(str, _slots(list(conn), kind))))
    lines.append("")
    lines += [f"{e} {layer} {_num(float(a) % 360.0)}" for e, (layer, a) in enumerate(zip(layer_of, mesh.alpha), 1)]
    lines += [""] + [f"{i} {m} {_num(t)}" for (m, t), i in layers.items()] + [""]
    for m, i in materials.items():
        mat = mesh.materials[m]
        if not isinstance(mat, SolidMaterial):
            raise NotImplementedError("write_vabs writes SolidMaterial (engineering constants) only")
        rows = ((mat.E1, mat.E2, mat.E3), (mat.G12, mat.G13, mat.G23), (mat.nu12, mat.nu13, mat.nu23), (mat.rho,))
        lines += [f"{i} 1"] + [" ".join(map(_num, row)) for row in rows]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def write_vabs_loads(path, forces: npt.ArrayLike) -> Path:
    """The ``.glb`` file of the section forces ``[N, M_y, M_z, V_y, V_z, T]``: no beam
    displacement or rotation and no distributed load."""
    F1, F2, F3, M1, M2, M3 = np.asarray(forces, dtype=float)[list(VABS_FROM_ENGINE)]
    lines = ["0 0 0", "", "1 0 0", "0 1 0", "0 0 1", "", " ".join(map(_num, (F1, M1, M2, M3))),
             " ".join(map(_num, (F2, F3)))] + ["0 0 0 0 0 0"] * 4
    path = Path(path)
    path.write_text("\n".join(lines) + "\n")
    return path


def read_vabs_matrix(path, title: str, n: int = 6) -> Array:
    """The first ``n x n`` matrix under the first heading of the ``.K`` file ``path`` that
    contains ``title``, any case (``STIFFNESS``, ``MASS``), in VABS's order."""
    rows: List[List[float]] = []
    found = False
    for line in Path(path).read_text().splitlines():
        if not found:
            found = title.lower() in line.lower()
            continue
        try:
            row = [_fortran_float(v) for v in line.split()]
        except ValueError:
            row = []
        if len(row) == n:
            rows.append(row)
            if len(rows) == n:
                return np.array(rows)
        elif rows:
            break
    raise ValueError(f"{path}: no {n} x {n} matrix under a heading with {title!r}")


def read_vabs_stresses(path) -> Tuple[Array, Array]:
    """``(points (n, 2), stresses (n, 6))`` of a ``.S`` or ``.SM`` file, in ASM's Voigt order."""
    rows = []
    for line in Path(path).read_text().splitlines():
        try:
            row = [_fortran_float(v) for v in line.split()]
        except ValueError:
            continue
        if len(row) == 8:
            rows.append(row)
    if not rows:
        raise ValueError(f"{path}: no rows of two coordinates and six stresses")
    data = np.array(rows)
    return data[:, :2], data[:, 2:][:, np.argsort(STRESS_FROM_ASM)]


def find_vabs() -> Optional[str]:
    """``VABS_PATH``, else ``VABS`` or ``vabs`` on ``PATH``, else None."""
    return os.environ.get("VABS_PATH") or shutil.which("VABS") or shutil.which("vabs")


def _call(args: List[str], folder: Path, timeout: float) -> None:
    p = subprocess.run(args, cwd=folder, capture_output=True, text=True, timeout=timeout)
    if p.returncode:
        raise RuntimeError(f"VABS failed ({' '.join(args[1:])}):\n{p.stdout[-3000:]}{p.stderr[-1000:]}")


def run_vabs(mesh: SectionMesh, folder, name: str = "section", loads: Sequence[npt.ArrayLike] = (),
             initial_curvature: Optional[Sequence[float]] = None, timeout: float = 600.0) -> Dict:
    """Run a local, licensed VABS on ``mesh``: ``stiffness`` and ``mass`` (6 x 6, engine order)
    and, per section force vector of ``loads``, ``stresses``: ``points``, ``section`` and
    ``material`` stresses at VABS's Gauss points (linear recovery)."""
    exe = find_vabs()
    if exe is None:
        raise RuntimeError("VABS not found: set VABS_PATH (VABS is licensed and not part of this package)")
    folder = Path(folder).resolve()
    sg = write_vabs(mesh, folder / f"{name}.sg", initial_curvature)
    _call([exe, sg.name], folder, timeout)

    def out(suffix: str) -> Path:
        return folder / f"{sg.name}.{suffix}"
    result: Dict = dict(stiffness=to_engine(read_vabs_matrix(out("K"), STIFFNESS)),
                        mass=to_engine(read_vabs_matrix(out("K"), MASS)), stresses=[])
    for forces in loads:
        write_vabs_loads(out("glb"), forces)
        _call([exe, sg.name, "20"], folder, timeout)
        points, section = read_vabs_stresses(out("S"))
        result["stresses"].append(dict(points=points, section=section, material=read_vabs_stresses(out("SM"))[1]))
    return result
