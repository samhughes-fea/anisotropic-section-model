"""Write ASM ``SectionMesh`` objects as ANBA4 input, read ANBA4's results, and run a local ANBA4.

ANBA4 (Morandini et al.; GPL-3.0, https://github.com/ANBA4/anba4) solves the same prismatic
cross-section problem as ASM's solid section, with DOLFIN Lagrange elements on triangles. This
module is ASM's adapter for checking against it on the same mesh, under the shared standard's
external-codes rule: optional (nothing in the solver imports it), ANBA4 found and never bundled,
its version returned with every result, and a run that times out killed with every process it
started. ANBA4 and DOLFIN are never imported here: ``run_anba4`` runs our driver
``run_anba4.py`` with an interpreter that has them (env ``ANBA4_PYTHON``).

ANBA4 on the same mesh
----------------------
ANBA4 meshes are straight-sided triangles; with ``degree = 2`` its displacement is the
quadratic Lagrange field on each, which is ASM's ``T6`` element with its mid-side nodes at the
edge midpoints. ``straight_t6`` gives that mesh from any ASM mesh (a ``Q4`` or ``Q8`` cell is
cut into two triangles along its first diagonal; curved edges are straightened), and both codes
then solve it. ASM's 7-point ``T6`` rule and ANBA4's quadrature (degree 4 here) both integrate
every term exactly on straight triangles, so the two agree to round-off.

ANBA4 axes and angles
---------------------
ANBA4's beam axis is ``z`` and its section axes ``(x, y)``: ASM ``(y, z)`` unchanged, and its
6 x 6 is in BECAS's order ``[Fx, Fy, Fz, Mx, My, Mz]`` (``BECAS_FROM_ASM``). With both angles
zero ANBA4's material axes are ``x``, ``y`` (in the section) and ``z`` (the beam), and its
orthotropic constants are given in those axes: ASM's ``1`` (fibre) is ANBA4's ``z``, ``2``
(wall direction ``s``) its ``x`` and ``3`` (normal ``n``) its ``y``. ANBA4's plane orientation
turns the material about the beam axis (ASM's ``alpha``) and its fibre orientation turns the
fibre out of the beam axis in that plane (ASM's ``theta``); ``THETA_SIGN`` and ``ALPHA_SIGN``
hold the signs, checked by ``tests/test_anba4_adapter.py``.

ANBA4 stresses
--------------
ANBA4 returns each stress component as its mean over a cell (an L2 projection onto piecewise
constants). ``cell_mean_stresses`` gives ASM's on the same cells, by the 3-point edge-midpoint
rule, which is exact for the quadratic stress of a ``T6`` cell. Components are in ANBA4's
order ``[11, 22, 33, 23, 13, 12]``: section axes ``(x, y, z)`` for ``"global"``, ANBA4's
material axes (``z`` the fibre) for ``"local"``.
"""

from __future__ import annotations


import json
import os
import subprocess
import time
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid import SectionMesh, SolidMaterial

THETA_SIGN = 1.0
ALPHA_SIGN = 1.0

#: ASM engine forces ``[N, M_y, M_z, V_y, V_z, T]`` -> ANBA4 ``[Fx, Fy, Fz, Mx, My, Mz]``
ANBA4_FROM_ASM = (3, 4, 0, 1, 2, 5)
#: ASM Voigt ``[xx, yy, zz, yz, xz, xy]`` (and material ``[11, 22, 33, 23, 13, 12]``) -> ANBA4's
STRESS_FROM_ASM = (1, 2, 0, 4, 5, 3)

DRIVER = Path(__file__).resolve().parent / "run_anba4.py"
"""The Python driver shipped with ASM. It runs ANBA4 on one ``write_anba4`` file and writes ``read_anba4_results`` JSON."""


def straight_t6(mesh: SectionMesh) -> SectionMesh:
    """The mesh as straight-sided ``T6`` triangles on its corner nodes (ANBA4's mesh).

    A ``Q4`` or ``Q8`` cell becomes two triangles, split along the diagonal from its first
    corner; a ``T6`` keeps its corners. Every mid-side node is put at its edge midpoint, so
    curved edges are straightened. Materials, angles, tilts and ply tags are copied to both
    triangles, and a mid-side node moves at the mean of its corners' ``velocities``, so a layup
    derivative on the new mesh is that of the straightened section.
    """
    if mesh.ties:
        raise ValueError("straight_t6: the mesh ties nodes; ANBA4 takes conforming meshes only")
    ends: List[Tuple[int, int]] = []         # the old corner nodes each new node is the mean of
    corners: Dict[int, int] = {}
    nodes: List[npt.NDArray[np.float64]] = []
    mids: Dict[tuple, int] = {}

    def corner(n: int) -> int:
        if n not in corners:
            corners[n] = len(nodes)
            ends.append((n, n))
            nodes.append(np.asarray(mesh.nodes[n], dtype=np.float64))
        return corners[n]

    def mid(a: int, b: int) -> int:
        key = (min(a, b), max(a, b))
        if key not in mids:
            mids[key] = len(nodes)
            ends.append((ends[a][0], ends[b][0]))
            nodes.append(0.5 * (nodes[a] + nodes[b]))
        return mids[key]

    elements, kinds, mats, theta, alpha, parent = [], [], [], [], [], []
    for e, conn in enumerate(mesh.elements):
        c = [corner(int(n)) for n in conn[:3 if mesh.kinds[e] == "T6" else 4]]
        tris = [c] if len(c) == 3 else [[c[0], c[1], c[2]], [c[0], c[2], c[3]]]
        for a, b, d in tris:
            elements.append(np.array([a, b, d, mid(a, b), mid(b, d), mid(d, a)], dtype=np.int64))
            kinds.append("T6")
            mats.append(mesh.material_ids[e])
            theta.append(mesh.theta[e])
            alpha.append(mesh.alpha[e])
            parent.append(e)
    of = np.array(ends)
    return SectionMesh(np.array(nodes), elements, kinds, mats, theta, alpha, dict(mesh.materials),
                       plies=None if mesh.plies is None else [mesh.plies[e] for e in parent],
                       velocities=(None if mesh.velocities is None else
                                   {k: 0.5 * (v[of[:, 0]] + v[of[:, 1]]) for k, v in mesh.velocities.items()}),
                       tilt=None if mesh.tilt is None else [mesh.tilt[e] for e in parent])


def _material(p) -> Dict[str, object]:
    rho = float(p.rho) if p.rho > 0 else 1.0
    # ANBA4 orthotropic constants, its axes: x = ASM 2 (s), y = ASM 3 (n), z = ASM 1 (fibre)
    props = [[p.E2, p.E3, p.E1], [p.G13, p.G12, p.G23], [p.nu13, p.nu12, p.nu23]]
    return dict(kind="orthotropic", props=[float(v) for row in props for v in row], rho=rho)


def write_anba4(mesh: SectionMesh, path, loads: Sequence[Sequence[float]] = (),
                theta_sign: Optional[float] = None, alpha_sign: Optional[float] = None,
                tol: float = 1e-9, groups: Optional[Sequence[int]] = None) -> Path:
    """Write ``mesh`` (straight ``T6``, as ``straight_t6`` gives) as a ``run_anba4.py`` input file.

    ``loads`` are ANBA4 load vectors ``[Fx, Fy, Fz, Mx, My, Mz]`` (BECAS's order) at which the
    driver also recovers the cell-mean stresses. Raises ``ValueError`` on any element that is
    not a straight-sided ``T6``, on a tilted ply (``SectionMesh.tilt``: ANBA4 takes two angles)
    and on a general anisotropic material.

    ``groups`` numbers each element's group from 0 (its ply, say). The driver then also returns
    ``stress_products``, ``int s_ia s_jb dA`` over each group, shape ``(groups, 6, 6, 6, 6)`` on
    ``[i, a, j, b]``, with ``s_ia`` the stress ``a`` in ANBA4's material axes under the unit load
    ``i``: with a ply's compliance they give its strain energy, with its loss law its loss.
    """
    ts = THETA_SIGN if theta_sign is None else theta_sign
    as_ = ALPHA_SIGN if alpha_sign is None else alpha_sign
    if mesh.ties:
        raise ValueError("write_anba4: the mesh ties nodes; ANBA4 takes conforming meshes only")
    if mesh.tilt is not None and any(mesh.tilt):
        raise ValueError("write_anba4: the mesh tilts its plies out of the wall plane (SectionMesh.tilt), "
                         "and ANBA4 takes two angles per element")
    general = sorted(m for m, mat in mesh.materials.items() if not isinstance(mat, SolidMaterial))
    if general:
        raise ValueError(f"write_anba4: materials {general} are general anisotropic (GeneralSolidMaterial), "
                         "and the adapter writes orthotropic constants only")
    X = np.asarray(mesh.nodes, dtype=np.float64)
    size = float(np.ptp(X, axis=0).max())
    vertex: Dict[int, int] = {}
    cells = []
    for e, conn in enumerate(mesh.elements):
        if mesh.kinds[e] != "T6":
            raise ValueError(f"write_anba4: element {e} is {mesh.kinds[e]}; use straight_t6(mesh)")
        c = [int(n) for n in conn]
        for k, (a, b) in enumerate(((0, 1), (1, 2), (2, 0))):
            if np.linalg.norm(X[c[3 + k]] - 0.5 * (X[c[a]] + X[c[b]])) > tol * size:
                raise ValueError(f"write_anba4: element {e} has a curved edge; use straight_t6(mesh)")
        cells.append([vertex.setdefault(n, len(vertex)) for n in c[:3]])
    verts = np.zeros((len(vertex), 2))
    for n, i in vertex.items():
        verts[i] = X[n]
    ids = sorted(mesh.materials)
    number = {m: i for i, m in enumerate(ids)}
    data = dict(
        format="asm-anba4 1", degree=2, quadrature_degree=4,
        nodes=verts.tolist(), cells=cells,
        materials=[_material(mesh.materials[m]) for m in ids],
        material=[number[m] for m in mesh.material_ids],
        fibre=[float(ts * t) for t in mesh.theta], plane=[float(as_ * a) for a in mesh.alpha],
        loads=[[float(v) for v in load] for load in loads])
    if groups is not None:
        if sorted(set(groups)) != list(range(max(groups) + 1)) or len(groups) != len(cells):
            raise ValueError("write_anba4: groups needs one number per element, counted from 0 without gaps")
        data["groups"] = [int(g) for g in groups]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data))
    return path


def read_anba4_results(path) -> Dict[str, object]:
    """``K`` and ``M`` (6 x 6, ANBA4's order) and the recovered stresses of a driver run."""
    return json.loads(Path(path).read_text())


def anba4_python() -> Optional[str]:
    """The interpreter that has ANBA4 and DOLFIN: env ``ANBA4_PYTHON``, or ``None``."""
    p = os.environ.get("ANBA4_PYTHON", "").strip()
    return p or None


def anba4_version() -> str:
    """ANBA4's version: env ``ANBA4_VERSION`` (its git commit, set by whoever runs it)."""
    return os.environ.get("ANBA4_VERSION", "").strip()


def run_anba4(inp, out, timeout: float = 3600.0) -> Dict[str, object]:
    """Run ANBA4 (``ANBA4_PYTHON``) on a ``write_anba4`` file and read its results.

    Returns ``read_anba4_results``'s dict plus ``wall_seconds`` and ``program_version``.
    Raises ``RuntimeError`` without ``ANBA4_PYTHON``, ``CalledProcessError`` if the run fails.
    """
    from anisotropic_section_model.external.becas import _run_process_group

    exe = anba4_python()
    if exe is None:
        raise RuntimeError("ANBA4 needs ANBA4_PYTHON: an interpreter with anba4 and dolfin")
    inp, out = Path(inp).resolve(), Path(out).resolve()
    cmd = [exe, "-I", str(DRIVER), str(inp), str(out)]
    start = time.perf_counter()
    done = _run_process_group(cmd, out.parent, timeout)
    if done.returncode != 0:
        raise subprocess.CalledProcessError(done.returncode, cmd, done.stdout, done.stderr)
    res = read_anba4_results(out)
    res.update(wall_seconds=time.perf_counter() - start, program="ANBA4", program_version=anba4_version())
    return res


def to_anba4(load: Sequence[float]) -> npt.NDArray[np.float64]:
    """ASM engine forces -> ANBA4 load ``[Fx, Fy, Fz, Mx, My, Mz]``."""
    return np.asarray(load, dtype=np.float64)[list(ANBA4_FROM_ASM)]


def from_anba4(load: Sequence[float]) -> npt.NDArray[np.float64]:
    """ANBA4 load ``[Fx, Fy, Fz, Mx, My, Mz]`` -> ASM engine forces."""
    f = np.zeros(6)
    f[list(ANBA4_FROM_ASM)] = np.asarray(load, dtype=np.float64)
    return f


_EDGE_MIDPOINTS = ((0.5, 0.0), (0.5, 0.5), (0.0, 0.5))


def cell_mean_stresses(analysis, load: Sequence[float], reference: str = "global") -> npt.NDArray[np.float64]:
    """ASM's mean stress over every ``T6`` cell for the ANBA4 load ``load``, in ANBA4's order
    and axes (``"global"``: section axes; ``"local"``: material axes), as ANBA4 reports it."""
    f = from_anba4(load)
    perm = list(STRESS_FROM_ASM)
    out = np.zeros((len(analysis.mesh.elements), 6))
    for e in range(len(analysis.mesh.elements)):
        acc = np.zeros(6)
        for xi, eta in _EDGE_MIDPOINTS:
            s = analysis.stress_at(e, xi, eta, forces=f)
            acc += (s.stress if reference == "global" else s.stress_material)[perm]
        out[e] = acc / 3.0
    return out


__all__: Sequence[str] = ("THETA_SIGN", "ALPHA_SIGN", "ANBA4_FROM_ASM", "STRESS_FROM_ASM", "DRIVER",
                          "straight_t6", "write_anba4", "read_anba4_results", "anba4_python",
                          "anba4_version", "run_anba4", "to_anba4", "from_anba4", "cell_mean_stresses")
