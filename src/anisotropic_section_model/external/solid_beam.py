"""3D solid models of a beam in CalculiX and Abaqus, from ASM's section meshes.

A beam is one topology of ``Q8`` section elements carried through ``stations`` along ``x`` and
extruded into 20-node bricks (``C3D20R``), so the section may taper, twist or change its fibre
directions from station to station. The end ``x = x0`` is clamped and the tip takes the six
section forces one at a time. In a slab away from both ends the body is in its Saint-Venant
state, so the strain energy there is the section flexibility's, whatever the ends do::

    W_ij = int_slab eps_i . sigma_j dV = int_slab F_i(x)^T S(x) F_j(x) dx

- ``SolidBeam``: the model; ``beam_energies`` gives the right-hand side from any ``S(x)`` and
  ``flexibility_from_energies`` inverts it for a uniform beam.
- ``write_solid_beam``: one input deck that CalculiX (``ccx``) and Abaqus/Standard both read.
- ``run_calculix`` (``ccx`` on ``PATH``, or ``CCX_PATH``; GPL-2.0, run as a program) and
  ``run_abaqus`` (licensed; a local installation, ``ABAQUS_COMMAND`` or ``abaqus`` on
  ``PATH``): run it and return the program's version and the slab's energies.
- ``read_energies``: the energies from the printed stresses and strains of either program.

Axes and units are the engine's: ``x`` along the beam, nodes ``(y, z)``, section forces
``[N, M_y, M_z, V_y, V_z, T]``.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.material import material_axes as material_axes_of
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import T_RATE

__all__ = ["SolidBeam", "beam_energies", "find_abaqus", "find_calculix", "flexibility_from_energies",
           "read_energies", "run_abaqus", "run_calculix", "write_solid_beam"]

Array = npt.NDArray[np.float64]
_G2 = 1.0 / np.sqrt(3.0)
#: natural coordinates of C3D20's nodes, both programs' order (ends, then mid-edges)
_NODES20 = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1), (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1),
                     (0, -1, -1), (1, 0, -1), (0, 1, -1), (-1, 0, -1), (0, -1, 1), (1, 0, 1), (0, 1, 1), (-1, 0, 1),
                     (-1, -1, 0), (1, -1, 0), (1, 1, 0), (-1, 1, 0)], dtype=float)
#: C3D20R's integration points, both programs' order (first direction fastest); unit weights
_POINTS8 = np.array([(a, b, c) for c in (-_G2, _G2) for b in (-_G2, _G2) for a in (-_G2, _G2)])


@dataclass(frozen=True)
class SolidBeam:
    """``section(x)`` is the ``Q8`` mesh at ``x``, of one topology everywhere; ``stations`` are
    the element ends along ``x``. ``slab = (a, b)`` must be two of them. ``axes(x, e)`` gives
    the material axes of section element ``e`` (columns 1, 2, 3 in ``x, y, z``) where they
    follow a tapered or twisted wall; by default they are the mesh's own at ``x``."""

    section: Callable[[float], SectionMesh]
    stations: Array
    slab: Tuple[float, float]
    axes: Optional[Callable[[float, int], Array]] = None

    def slab_layers(self) -> range:
        x = np.asarray(self.stations, dtype=float)
        ends = [int(np.argmin(np.abs(x - s))) for s in self.slab]
        if any(abs(x[i] - s) > 1e-9 * (x[-1] - x[0]) for i, s in zip(ends, self.slab)) or ends[0] >= ends[1]:
            raise ValueError(f"SolidBeam: the slab {self.slab} does not start and end on stations")
        return range(ends[0], ends[1])

    def body(self) -> Tuple[Array, npt.NDArray[np.int64]]:
        """``(nodes (n, 3), elements (m, 20))``, numbered from 0, layer by layer along ``x``."""
        x = np.asarray(self.stations, dtype=float)
        base = self.section(float(x[0]))
        if set(base.kinds) != {"Q8"}:
            raise ValueError("SolidBeam needs Q8 section elements")
        if base.ties:
            raise ValueError("SolidBeam does not write tied meshes")
        q8 = np.array([np.asarray(c) for c in base.elements])
        n2 = len(base.nodes)
        corner = np.full(n2, -1)
        corners = np.unique(q8[:, :4])
        corner[corners] = np.arange(len(corners))
        step = n2 + len(corners)            # a full layer, then the corners half-way to the next
        blocks: List[Array] = []
        for k, xk in enumerate(x):
            blocks.append(np.column_stack([np.full(n2, xk), self.section(float(xk)).nodes]))
            if k + 1 < len(x):
                xm = 0.5 * (xk + x[k + 1])
                blocks.append(np.column_stack([np.full(len(corners), xm), self.section(float(xm)).nodes[corners]]))
        cells = [np.hstack([q8[:, :4] + k * step, q8[:, :4] + (k + 1) * step, q8[:, 4:] + k * step,
                            q8[:, 4:] + (k + 1) * step, corner[q8[:, :4]] + n2 + k * step]) for k in range(len(x) - 1)]
        return np.vstack(blocks), np.vstack(cells)

    def tip_loads(self) -> Array:
        """Nodal forces ``(6, n2, 3)`` of the six unit section forces on the tip section's nodes:
        a traction linear in ``y, z`` integrated with the section's shape functions."""
        mesh = self.section(float(self.stations[-1]))
        n2 = len(mesh.nodes)
        P = np.zeros((n2, 3, 6))            # nodal force per traction parameter
        for q in mesh.quadrature_points():
            t = np.zeros((3, 6))
            t[0, 0], t[0, 1], t[0, 2] = 1.0, q.z, -q.y
            t[1, 3], t[2, 4], t[1, 5], t[2, 5] = 1.0, 1.0, -q.z, q.y
            P[np.asarray(q.nodes)] += q.weight * np.asarray(q.N)[:, None, None] * t
        y, z = mesh.nodes.T
        R = np.array([P[:, 0].sum(0), z @ P[:, 0], -y @ P[:, 0], P[:, 1].sum(0), P[:, 2].sum(0),
                      y @ P[:, 2] - z @ P[:, 1]])
        return np.einsum("nda,ai->ind", P, np.linalg.inv(R))


def _forces(x: float, tip: float) -> Array:
    """The section forces at ``x`` (columns) of the unit tip forces: ``F' = T_RATE F``."""
    return np.eye(6) + T_RATE * (x - tip)


def beam_energies(beam: SolidBeam, flexibility: Callable[[float], Array], n: int = 8) -> Array:
    """``W`` (6, 6) of the slab from the section flexibility ``S(x)`` in the fixed axes."""
    g, w = np.polynomial.legendre.leggauss(n)
    (a, b), tip = beam.slab, float(beam.stations[-1])
    W = np.zeros((6, 6))
    for gi, wi in zip(g, w):
        x = 0.5 * (a + b) + 0.5 * (b - a) * gi
        G = _forces(x, tip)
        W += 0.5 * (b - a) * wi * G.T @ flexibility(x) @ G
    return W


def flexibility_from_energies(beam: SolidBeam, W: npt.ArrayLike) -> Array:
    """The flexibility ``S`` (6, 6) of a uniform beam whose slab has the energies ``W``."""
    pairs = [(i, j) for i in range(6) for j in range(i, 6)]
    columns = []
    for i, j in pairs:
        E = np.zeros((6, 6))
        E[i, j] = E[j, i] = 1.0
        columns.append([beam_energies(beam, lambda x: E, n=3)[p] for p in pairs])
    s = np.linalg.solve(np.array(columns).T, [np.asarray(W)[p] for p in pairs])
    S = np.zeros((6, 6))
    for (i, j), v in zip(pairs, s):
        S[i, j] = S[j, i] = v
    return S


# ------------------------------------------------------------------ the deck
def _rows(values: Sequence, per_line: int = 8) -> List[str]:
    return [", ".join(map(str, values[i:i + per_line])) for i in range(0, len(values), per_line)]


def _num(v: float) -> str:
    return f"{float(v):.12g}"


def write_solid_beam(beam: SolidBeam, path) -> Path:
    """Write the deck ``path`` (``.inp``) for ``ccx`` or Abaqus/Standard.

    One linear static step per section force. The slab's stresses and strains at the
    integration points are printed to the ``.dat`` file in the elements' material axes; their
    product is the energy and does not depend on the axes."""
    X, cells = beam.body()
    base = beam.section(float(beam.stations[0]))
    n_e, stations = len(base.elements), np.asarray(beam.stations, dtype=float)
    out = ["*HEADING", "ASM solid beam", "*NODE, NSET=NALL"]
    out += [f"{i + 1}, " + ", ".join(map(_num, p)) for i, p in enumerate(X)]
    out.append("*ELEMENT, TYPE=C3D20R, ELSET=EALL")
    for i, c in enumerate(cells):
        ids = [i + 1] + [int(v) + 1 for v in c]
        out += [", ".join(map(str, ids[:16])) + ",", ", ".join(map(str, ids[16:]))]
    for m, mat in base.materials.items():
        if not isinstance(mat, SolidMaterial):
            raise NotImplementedError("write_solid_beam writes SolidMaterial (engineering constants) only")
        out += [f"*MATERIAL, NAME=MAT{m}", "*ELASTIC, TYPE=ENGINEERING CONSTANTS",
                ", ".join(map(_num, (mat.E1, mat.E2, mat.E3, mat.nu12, mat.nu13, mat.nu23, mat.G12, mat.G13))),
                _num(mat.G23)]
    # one solid section per material and direction of the material axes
    groups: Dict[Tuple, List[int]] = {}
    for k in range(len(stations) - 1):
        xm = 0.5 * (stations[k] + stations[k + 1])
        mesh = beam.section(float(xm)) if beam.axes is None else base
        for e in range(n_e):
            A = (material_axes_of(mesh.theta[e], mesh.alpha[e], mesh.tilt_of(e)) if beam.axes is None
                 else np.asarray(beam.axes(float(xm), e)))
            key = (base.material_ids[e], tuple(np.round(A[:, :2].T.ravel(), 12) + 0.0))
            groups.setdefault(key, []).append(k * n_e + e + 1)
    for g, ((m, axes), members) in enumerate(groups.items(), 1):
        out += [f"*ELSET, ELSET=E{g}"] + _rows(members, 12)
        out += [f"*ORIENTATION, NAME=OR{g}, SYSTEM=RECTANGULAR", ", ".join(map(_num, axes)), "3, 0."]
        out += [f"*SOLID SECTION, ELSET=E{g}, MATERIAL=MAT{m}, ORIENTATION=OR{g}", ","]
    layers = beam.slab_layers()
    n2 = len(base.nodes)
    out += ["*ELSET, ELSET=SLAB, GENERATE", f"{layers.start * n_e + 1}, {layers.stop * n_e}, 1"]
    out += ["*NSET, NSET=ROOT, GENERATE", f"1, {n2}, 1", "*BOUNDARY", "ROOT, 1, 3"]
    tip = len(X) - n2
    for load in beam.tip_loads():
        out += ["*STEP", "*STATIC", "*CLOAD, OP=NEW"]
        peak = np.abs(load).max()
        out += [f"{tip + i + 1}, {d + 1}, {_num(load[i, d])}" for i in range(n2) for d in range(3)
                if abs(load[i, d]) > 1e-14 * peak]
        out += ["*EL PRINT, ELSET=SLAB", "S", "*EL PRINT, ELSET=SLAB", "E", "*END STEP"]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n")
    return path


# ------------------------------------------------------------------ results
def _point_volumes(beam: SolidBeam) -> Array:
    """Volumes (elements of the slab, 8) of C3D20R's integration points."""
    X, cells = beam.body()
    n_e, layers = len(cells) // (len(beam.stations) - 1), beam.slab_layers()
    XE = X[cells[layers.start * n_e:layers.stop * n_e]]
    out = np.zeros((len(XE), 8))
    for p, (r, s, t) in enumerate(_POINTS8):
        dN = np.zeros((20, 3))
        for a, node in enumerate(_NODES20):
            c = np.array([r, s, t]) * node
            if a < 8:
                total = c.sum() - 2.0
                f = 1.0 + c
                for d in range(3):
                    o = [i for i in range(3) if i != d]
                    dN[a, d] = 0.125 * node[d] * f[o[0]] * f[o[1]] * (total + f[d])
            else:
                m = int(np.flatnonzero(node == 0.0)[0])
                o = [i for i in range(3) if i != m]
                xi = (r, s, t)
                f = 1.0 + c
                dN[a, m] = -0.5 * xi[m] * f[o[0]] * f[o[1]]
                dN[a, o[0]] = 0.25 * (1.0 - xi[m] ** 2) * node[o[0]] * f[o[1]]
                dN[a, o[1]] = 0.25 * (1.0 - xi[m] ** 2) * node[o[1]] * f[o[0]]
        out[:, p] = np.linalg.det(np.einsum("ad,eaj->edj", dN, XE))
    return out


#: element, point, Abaqus's footnote (``OR``: local axes), six values, CalculiX's orientation name
_ROW = re.compile(r"^\s*(\d+)\s+(\d+)(?:\s+[A-Z]+)?((?:\s+[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?){6})(?:\s+\S+)?\s*$")


def read_energies(beam: SolidBeam, dat, shear: str) -> Array:
    """``W`` (6, 6) from the ``.dat`` file of either program: in each step the slab's stress
    table, then its strain table, eight points per element. ``shear`` is how the program
    prints shear strains: ``"tensor"`` (CalculiX) or ``"engineering"`` (Abaqus)."""
    if shear not in ("tensor", "engineering"):
        raise ValueError(f"shear must be 'tensor' or 'engineering', got {shear!r}")
    rows = [_ROW.match(line) for line in Path(dat).read_text(errors="replace").splitlines()]
    keys = np.array([(int(m.group(1)), int(m.group(2))) for m in rows if m])
    data = np.array([[float(v.replace("D", "E")) for v in m.group(3).split()] for m in rows if m])
    w = _point_volumes(beam)
    size = w.size
    if len(data) != 12 * size:
        raise RuntimeError(f"{dat}: expected {12 * size} rows of six stresses or strains, found {len(data)}")
    first = beam.slab_layers().start * (len(beam.body()[1]) // (len(beam.stations) - 1)) + 1
    slot = (keys[:, 0] - first) * 8 + keys[:, 1] - 1
    tables = np.zeros((12, size, 6))
    for t in range(12):
        tables[t, slot[t * size:(t + 1) * size]] = data[t * size:(t + 1) * size]
    factor = np.array([1.0, 1.0, 1.0] + [2.0 if shear == "tensor" else 1.0] * 3)
    W = np.einsum("ipk,p,jpk,k->ij", tables[0::2], w.ravel(), tables[1::2], factor)
    return 0.5 * (W + W.T)


def find_calculix() -> Optional[str]:
    """``CCX_PATH``, else ``ccx`` on ``PATH``, else None."""
    return os.environ.get("CCX_PATH") or shutil.which("ccx")


def find_abaqus() -> Optional[str]:
    """``ABAQUS_COMMAND``, else ``abaqus`` on ``PATH``, else None."""
    return os.environ.get("ABAQUS_COMMAND") or shutil.which("abaqus")


def run_calculix(beam: SolidBeam, folder, name: str = "beam", threads: int = 1, timeout: float = 3600.0) -> Dict:
    """Write, run and read ``beam`` in CalculiX: ``version`` and ``energies``."""
    exe = find_calculix()
    if exe is None:
        raise RuntimeError("CalculiX not found: install ccx or set CCX_PATH")
    inp = write_solid_beam(beam, Path(folder) / f"{name}.inp")
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    p = subprocess.run([exe, "-i", name], cwd=folder, env=env, capture_output=True, text=True, timeout=timeout)
    if p.returncode or "*ERROR" in p.stdout or "Job finished" not in p.stdout:
        raise RuntimeError(f"CalculiX failed on {inp.name}:\n{p.stdout[-3000:]}{p.stderr[-1000:]}")
    v = re.search(r"CalculiX Version ([\d.]+)", p.stdout)
    return dict(version=v.group(1) if v else "unknown",
                energies=read_energies(beam, inp.with_suffix(".dat"), "tensor"))


def run_abaqus(beam: SolidBeam, folder, name: str = "beam", cpus: int = 1, timeout: float = 7200.0) -> Dict:
    """Write, run and read ``beam`` in Abaqus/Standard: ``version`` and ``energies``."""
    exe = find_abaqus()
    if exe is None:
        raise RuntimeError("Abaqus not found: put abaqus on PATH or set ABAQUS_COMMAND")
    inp = write_solid_beam(beam, Path(folder) / f"{name}.inp")
    p = subprocess.run([exe, f"job={name}", f"cpus={cpus}", "interactive", "ask_delete=OFF"], cwd=folder,
                       capture_output=True, text=True, timeout=timeout)
    if p.returncode or "COMPLETED" not in p.stdout:
        raise RuntimeError(f"Abaqus failed on {inp.name}:\n{p.stdout[-3000:]}{p.stderr[-1000:]}")
    dat = inp.with_suffix(".dat")
    v = re.search(r"Abaqus (?:\S+ )?(\d{4}\S*|\d\.\d+\S*)", dat.read_text(errors="replace"))
    return dict(version=v.group(1) if v else "unknown", energies=read_energies(beam, dat, "engineering"))
