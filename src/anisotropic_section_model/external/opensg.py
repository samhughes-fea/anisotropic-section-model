"""Write ASM ``SectionMesh`` objects as OpenSG input, run OpenSG, and read its beam laws.

OpenSG (Bagla, Camarena and Yu; Purdue University, Apache-2.0) computes the constitutive law
of a beam from a structure genome (SG) by the mechanics of structure genome: a 2D
cross-section (the Saint-Venant problem, as VABS) or a 3D segment along the beam axis. This
is ASM's adapter for verification against it, under the shared standard's external-codes
rule: optional (nothing in the solver imports it), OpenSG found and never bundled, its
version returned with every result. OpenSG runs in its own Python environment
(``pip install opensg``), named by ``OPENSG_PYTHON``; our driver ``run_opensg.py`` is the
only code that imports it, and it hands the numbers back as JSON at full precision.

Input written
-------------
One yaml per SG, ``n_model: 1`` (beam), ``msg: solid`` unless said otherwise:

- ``write_opensg_section``: the section as a 2D SG, nodes ``(y, z)``.
- ``write_opensg_walls``: a thin-walled section (``thin_walled.MidlineGeometry`` and its wall
  laminates) as an SG of shell walls, ``msg: shell``.
- ``write_opensg_segment``: a 3D segment extruded through a list of sections of the same
  topology at positions ``x`` along the beam, nodes ``(y, z, x)`` (OpenSG's beam axis is the
  third column), each ``Q4`` becoming an 8-node hexahedron between two neighbouring
  sections. ``aperiodic=True`` asks for OpenSG's aperiodic route even where the end faces
  match (a prismatic segment then gives the 2D law, a check on the writer).

Each distinct ``(material, theta, alpha)`` of the mesh becomes one OpenSG material of
``type: 2`` holding its full 6 x 6 stiffness already turned into section axes
(``SolidMaterial.stiffness_in_section``), so no angle convention of OpenSG's is involved.
OpenSG's Voigt order ``11 22 33 23 13 12`` with ``1`` the beam axis is ASM's ``xx yy zz yz
xz xy``. Elements: ``Q4`` (both codes integrate 2 x 2) and ``T6`` (ASM's node order is
gmsh's; the quadratures differ, so a ``T6`` mesh agrees to discretisation, not round-off).
``Q8`` has no OpenSG counterpart and is refused, and so are tied meshes and tilted plies
(``SectionMesh.tilt``).

``write_opensg_section(material_axes=True)`` writes the material constants themselves
(``type: 1``) and each element's material axes (``orientation``) instead, so OpenSG turns
them; thermal expansion (``cte``) and strengths, which OpenSG reads in material axes, need
this form. Load cases (``loads``, ``delta_temperature``) go in a ``dehom`` block and
strengths in each material's block, and ``run_opensg`` then returns OpenSG's local stresses,
failure indices and strength ratios too.

Laws read
---------
OpenSG's Timoshenko order is ``[e11, 2e12, 2e13, k1, k2, k3]``, ASM's engine order
``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``, with the same signs
(``Gamma_11 = e11 + x3 k2 - x2 k3``, ``2 Gamma_12 = -x3 k1``, ``2 Gamma_13 = x2 k1``):
``to_engine`` reorders. The classical law (``refined: 0``) is ``[e11, k1, k2, k3]``
(``to_engine_classical``, ASM order ``[eps, kappa_y, kappa_z, phi]``). The mass matrix of a
beam SG is in the Timoshenko order too.

A 3D segment that is not periodic is solved with its two end faces held at their own 2D
solutions and the interior free (OpenSG's aperiodic route). Its law is that of the whole
segment, not of a station: a tapered segment's axial stiffness is the series average of
its sections', for example. Compare it with a segment law, not with one station's.
"""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid import SectionMesh, SolidMaterial
from anisotropic_section_model.solid import material_axes as material_axes_of
from anisotropic_section_model.thin_walled.laminate import ply_angle_rad

#: OpenSG Timoshenko index ``i`` is ASM engine index ``TIMOSHENKO_TO_ENGINE[i]``.
TIMOSHENKO_TO_ENGINE = (0, 3, 4, 5, 1, 2)
#: OpenSG classical index ``i`` is index ``CLASSICAL_TO_ENGINE[i]`` of ASM's classical order
#: ``[eps, kappa_y, kappa_z, phi]``.
CLASSICAL_TO_ENGINE = (0, 3, 1, 2)
#: ASM engine indices of the classical strains ``[eps, kappa_y, kappa_z, phi]``.
CLASSICAL_STRAINS = (0, 1, 2, 5)

#: the strengths OpenSG's orthotropic criteria read (LCM's ``StrengthProperties3D`` names)
STRENGTHS = ("Xt", "Yt", "Zt", "Xc", "Yc", "Zc", "S23", "S13", "S12")

DRIVER = Path(__file__).with_name("run_opensg.py")


def _groups(mesh: SectionMesh) -> Tuple[Dict[Tuple[int, float, float], int], List[int]]:
    """One OpenSG material per distinct ``(material id, theta, alpha)``, numbered from 1."""
    key: Dict[Tuple[int, float, float], int] = {}
    gid = []
    for e in range(len(mesh.elements)):
        k = (int(mesh.material_ids[e]), float(mesh.theta[e]), float(mesh.alpha[e]))
        key.setdefault(k, len(key) + 1)
        gid.append(key[k])
    return key, gid


def _check(mesh: SectionMesh) -> None:
    if mesh.ties:
        raise ValueError("write_opensg: the mesh ties nodes to others and OpenSG's input has no ties; "
                         "write a conforming mesh (no SectionMesh.ties)")
    bad = sorted(set(mesh.kinds) - {"Q4", "T6"})
    if bad:
        raise ValueError(f"write_opensg: OpenSG takes Q4 and T6 sections here, not {bad} "
                         "(it has no 8-node quadrilateral)")
    if mesh.tilt is not None and any(mesh.tilt):
        raise ValueError("write_opensg: the mesh tilts its plies out of the wall plane (SectionMesh.tilt), "
                         "and this writer turns each material by theta and alpha only")


def _num(v: float) -> str:
    return f"{float(v):.17g}"


def _materials(mesh: SectionMesh, key: Dict[Tuple[int, float, float], int]) -> List[str]:
    lines = ["materials:"]
    for (m, t, a), g in key.items():
        mat = mesh.materials[m]
        C = np.array(mat.stiffness_in_section(t, a), dtype=float)
        # A rotated tensor's zero terms come out as round-off (1e-17 of its largest term), whose
        # last bits differ between CPUs; write them as zero so the input is the same everywhere.
        C[np.abs(C) < 1e-12 * np.abs(C).max()] = 0.0
        rows = ", ".join("[" + ", ".join(_num(v) for v in row) + "]" for row in C)
        lines += [f"  {g}:", "    type: 2", f"    C: [{rows}]", f"    density: {_num(max(mat.rho, 0.0))}"]
    return lines


def _materials_own_axes(mesh: SectionMesh, thermal: bool, strengths: Optional[Mapping]) -> Tuple[List[str], List[int]]:
    """Each material once, in its own axes, and each element's OpenSG material number."""
    number = {m: i + 1 for i, m in enumerate(dict.fromkeys(mesh.material_ids))}
    lines = ["materials:"]
    for m, g in number.items():
        mat = mesh.materials[m]
        if not isinstance(mat, SolidMaterial):
            raise ValueError(f"write_opensg_section: material {m} is not orthotropic; material_axes=True "
                             "writes engineering constants")
        eng = (mat.E1, mat.E2, mat.E3, mat.G12, mat.G13, mat.G23, mat.nu12, mat.nu13, mat.nu23)
        lines += [f"  {g}:", "    type: 1", "    engineering: [" + ", ".join(map(_num, eng)) + "]",
                  f"    density: {_num(max(mat.rho, 0.0))}"]
        if thermal:
            free = mat.free_strain_in_section(1.0)          # theta = alpha = 0: material axes
            if np.any(np.abs(free[3:]) > 0.0):
                raise ValueError(f"write_opensg_section: material {m} has shear expansion")
            lines.append("    cte: [" + ", ".join(_num(v) for v in free[:3]) + "]")
        if strengths is not None:
            st = strengths[m]
            lines.append("    strength: {" + ", ".join(f"{k}: {_num(getattr(st, k))}" for k in STRENGTHS) + "}")
    return lines, [number[m] for m in mesh.material_ids]


def _orientation(mesh: SectionMesh) -> List[str]:
    """Each element's material axes 1, 2, 3 as OpenSG reads them, components ``(y, z, x)``."""
    lines = ["orientation:"]
    for t, a in zip(mesh.theta, mesh.alpha):
        R = np.array(material_axes_of(float(t), float(a)), dtype=float).T      # rows: the axes 1, 2, 3
        R[np.abs(R) < 1e-15] = 0.0
        lines.append(" - [" + ", ".join(_num(R[i, j]) for i in range(3) for j in (1, 2, 0)) + "]")
    return lines


def write_opensg_section(mesh: SectionMesh, path, refined: int = 1, *, material_axes: bool = False,
                         loads: Sequence[npt.ArrayLike] = (), delta_temperature: Optional[Sequence[float]] = None,
                         strengths: Optional[Mapping] = None, criterion: str = "tsai_wu") -> Path:
    """Write ``mesh`` as an OpenSG 2D beam SG (``refined`` 1: Timoshenko, 0: classical).

    Parameters
    ----------
    material_axes
        Write engineering constants and each element's material axes rather than stiffnesses
        already turned to section axes. ``delta_temperature`` and ``strengths`` need it.
    loads
        Section forces in ASM's engine order ``[N, M_y, M_z, V_y, V_z, T]``, one per load case;
        ``run_opensg`` then returns the stresses under each (``refined=1``).
    delta_temperature
        A uniform temperature change per load case; the materials' expansion coefficients are
        written with it.
    strengths
        Per material id, an object with ``Xt Yt Zt Xc Yc Zc S23 S13 S12``
        (laminate-constitutive-model's ``StrengthProperties3D``); ``run_opensg`` then returns
        ``criterion`` (one of OpenSG's names) for each load case.
    """
    _check(mesh)
    if (delta_temperature is not None or strengths is not None) and not material_axes:
        raise ValueError("write_opensg_section: temperature changes and strengths need material_axes=True")
    if len(loads) and not refined:
        raise ValueError("write_opensg_section: loads are the six section forces, which need refined=1")
    if delta_temperature is not None and len(delta_temperature) != len(loads):
        raise ValueError("write_opensg_section: one temperature change per load case")
    if material_axes:
        materials, gid = _materials_own_axes(mesh, delta_temperature is not None, strengths)
        materials = _orientation(mesh) + materials
    else:
        key, gid = _groups(mesh)
        materials = _materials(mesh, key)
    lines = ["msg: solid", "n_model: 1", f"refined: {int(refined)}", "nodes:"]
    lines += [f" - [{_num(y)} {_num(z)}]" for y, z in mesh.nodes]
    lines += ["cells:"] + [" - [" + " ".join(str(int(n)) for n in c) + "]" for c in mesh.elements]
    lines += ["mat_id: [" + ", ".join(map(str, gid)) + "]"]
    lines += materials
    if len(loads):
        lines += ["dehom:", "  cases:"]
        for k, f in enumerate(loads):
            f = np.asarray(f, dtype=float)[list(TIMOSHENKO_TO_ENGINE)]
            dT = "" if delta_temperature is None else f", dT: {_num(delta_temperature[k])}"
            lines.append(f"  - {{case: {k + 1}, kind: force, values: [" + ", ".join(map(_num, f)) + f"]{dT}}}")
        if strengths is not None:
            lines += ["failure:", f"  criterion: {criterion}"]
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def write_opensg_walls(section, laminates: Mapping, path, refined: int = 1, *, elements_along: int = 4,
                       loads: Sequence[npt.ArrayLike] = ()) -> Path:
    """Write a thin-walled section as an OpenSG shell SG (``msg: shell``).

    Each wall of the ``thin_walled.MidlineGeometry`` becomes ``elements_along`` three-node line
    elements on its mid-surface (``reference: 0.5``), with the ``WallLaminate`` of its
    ``laminate_id`` stacked along the wall's normal ``x cross s`` as ASM stacks it. OpenSG's
    walls are Reissner-Mindlin shells, ASM's Kirchhoff. ``loads`` are as in
    ``write_opensg_section``. A laminate with an ``offset`` is refused: OpenSG places every
    wall at one ``reference``.
    """
    used = sorted({w.laminate_id for w in section.walls})
    for lid in used:
        if abs(float(getattr(laminates[lid], "offset", 0.0))) > 0.0:
            raise ValueError(f"write_opensg_walls: laminate {lid} has an offset from its mid-line")
    if len(loads) and not refined:
        raise ValueError("write_opensg_walls: loads are the six section forces, which need refined=1")
    n_node = {pid: i for i, pid in enumerate(sorted(section.points))}
    nodes = [np.asarray(section.points[pid], dtype=float) for pid in sorted(section.points)]
    cells, frames = [], []
    sets: Dict[int, List[int]] = {lid: [] for lid in used}
    for w in section.walls:
        a, b = (np.asarray(p, dtype=float) for p in section.endpoints(w))
        line = [n_node[w.start]]
        for k in range(1, 2 * elements_along):
            line.append(len(nodes))
            nodes.append(a + (b - a) * k / (2 * elements_along))
        line.append(n_node[w.end])
        t, n = section.tangent(w), section.normal(w)
        for k in range(elements_along):
            cells.append((line[2 * k], line[2 * k + 2], line[2 * k + 1]))
            frames.append((0.0, 0.0, 1.0, t[0], t[1], 0.0, n[0], n[1], 0.0))
            sets[w.laminate_id].append(len(cells))
    names: Dict[object, str] = {}
    layups = {}
    for lid in used:
        layups[lid] = [(names.setdefault(p.material, f"m{len(names) + 1}"), p.thickness, float(np.degrees(ply_angle_rad(p))))
                       for p in laminates[lid].lcm_plies]
    lines = ["msg: shell", "n_model: 1", f"refined: {int(refined)}", "reference: 0.5", "nodes:"]
    lines += [f"- [{_num(y)}, {_num(z)}, 0.0]" for y, z in nodes]
    # numbered from 1 under ``elements``: OpenSG reads a file with ``cells`` as a solid mesh
    lines += ["elements:"] + [f"- [{i + 1}, {j + 1}, {k + 1}]" for i, j, k in cells]
    lines += ["orientation:"] + ["- [" + ", ".join(map(_num, f)) + "]" for f in frames]
    lines += ["sets:", "  element:"]
    for lid in used:
        lines += [f"  - name: wall{lid}", f"    labels: [{', '.join(map(str, sets[lid]))}]"]
    lines += ["sections:"]
    for lid in used:
        lines += ["- type: shell", f"  elementSet: wall{lid}", "  layup:"]
        lines += [f"  - [{name}, {_num(t)}, {_num(angle)}]" for name, t, angle in layups[lid]]
    lines += ["materials:"]
    for ply_material, name in names.items():
        m = SolidMaterial.from_ply(ply_material)
        lines += [f"- name: {name}", f"  density: {_num(max(m.rho, 0.0))}", "  elastic:",
                  f"    E: [{_num(m.E1)}, {_num(m.E2)}, {_num(m.E3)}]",
                  f"    G: [{_num(m.G12)}, {_num(m.G13)}, {_num(m.G23)}]",
                  f"    nu: [{_num(m.nu12)}, {_num(m.nu13)}, {_num(m.nu23)}]"]
    if len(loads):
        lines += ["dehom:", "  cases:"]
        for k, f in enumerate(loads):
            f = np.asarray(f, dtype=float)[list(TIMOSHENKO_TO_ENGINE)]
            lines.append(f"  - {{case: {k + 1}, kind: force, values: [" + ", ".join(map(_num, f)) + "]}")
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def write_opensg_segment(sections: Sequence[SectionMesh], x: Sequence[float], path, refined: int = 0,
                         aperiodic: bool = False) -> Path:
    """Write a 3D segment through ``sections`` (same topology, ``Q4``) at positions ``x``.

    Element ``e`` of slab ``k`` is the hexahedron between element ``e`` of ``sections[k]``
    and of ``sections[k + 1]``, with the material, ``theta`` and ``alpha`` of ``sections[0]``.
    """
    if len(sections) != len(x) or len(x) < 2:
        raise ValueError("write_opensg_segment needs one section per position, two at least")
    first = sections[0]
    _check(first)
    if set(first.kinds) != {"Q4"}:
        raise ValueError("write_opensg_segment extrudes Q4 sections into 8-node hexahedra")
    n = first.nodes.shape[0]
    for s in sections[1:]:
        if s.nodes.shape[0] != n or any(np.any(a != b) for a, b in zip(s.elements, first.elements)):
            raise ValueError("write_opensg_segment: every section needs the topology of the first")
    if np.any(np.diff(np.asarray(x, dtype=float)) <= 0):
        raise ValueError("write_opensg_segment: the positions must increase")
    key, gid = _groups(first)
    lines = ["msg: solid", "n_model: 1", f"refined: {int(refined)}"]
    lines += ["aperiodic: 1"] if aperiodic else []
    lines += ["nodes:"]
    for xk, s in zip(x, sections):
        lines += [f" - [{_num(y)} {_num(z)} {_num(xk)}]" for y, z in s.nodes]
    lines += ["cells:"]
    mids = []
    for k in range(len(x) - 1):
        for e, c in enumerate(first.elements):
            cell = [int(v) + k * n for v in c] + [int(v) + (k + 1) * n for v in c]
            lines.append(" - [" + " ".join(map(str, cell)) + "]")
            mids.append(gid[e])
    lines += ["mat_id: [" + ", ".join(map(str, mids)) + "]"]
    lines += _materials(first, key)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n")
    return path


def input_sha256(path, digits: int = 9, zero_below: float = 1e-12) -> str:
    """SHA-256 of an SG yaml with every number rounded to ``digits`` significant digits and
    every number smaller than ``zero_below`` in magnitude taken as zero, so CPUs whose
    trigonometry differs in the last bits hash the same input alike (a rotated tensor's zero
    terms come out as round-off of either sign, near 1e-22)."""
    out = []
    for tok in Path(path).read_text().replace("[", " [ ").replace("]", " ] ").replace(",", " , ").split():
        try:
            v = float(tok)
        except ValueError:
            out.append(tok)
        else:
            out.append(f"{v:.{digits}g}" if abs(v) >= zero_below else "0")
    return hashlib.sha256(" ".join(out).encode()).hexdigest()


def opensg_python() -> Optional[str]:
    """The Python that has OpenSG installed: ``OPENSG_PYTHON``, else this one if it imports
    ``opensg``; ``None`` if neither."""
    exe = os.environ.get("OPENSG_PYTHON")
    if exe:
        return exe if (Path(exe).exists() or shutil.which(exe)) else None
    import importlib.util
    try:
        found = importlib.util.find_spec("opensg") is not None
    except (ImportError, ValueError):   # a broken or half-installed package counts as absent
        found = False
    return sys.executable if found else None


def run_opensg(yaml_path, out=None, python: Optional[str] = None, timeout: float = 3600.0) -> Dict[str, object]:
    """Run OpenSG on ``yaml_path`` through ``run_opensg.py`` and return what it wrote:
    ``version``, ``const_law`` (OpenSG's order), and for a beam SG ``mass``. The JSON goes to
    ``out`` (default: the yaml's path with ``.json``).

    With thermal expansion written, ``thermal`` holds the section forces of the restrained beam
    and the free beam strains per unit temperature (OpenSG's order). With load cases written,
    ``cases`` holds per case the integration points (``points``, ``element``, ``weight``),
    their ``strain`` and ``stress`` in section axes (ASM's Voigt order ``[xx, yy, zz, yz, xz,
    xy]``), and with strengths the per-point failure index ``fi`` and strength ratio ``sr``
    (the load factor to failure). For a thin-walled section (``write_opensg_walls``) a case is
    given on the walls instead: ``strain`` ``[e11, e22, 2e12, k11, k22, 2k12, 2g13, 2g23]`` and
    ``resultant`` in the wall axes ``frame`` (rows ``x``, ``s``, ``n``)."""
    exe = python or opensg_python()
    if exe is None:
        raise RuntimeError("OpenSG not found: set OPENSG_PYTHON to a Python with `pip install opensg`")
    yaml_path = Path(yaml_path)
    out = Path(out) if out is not None else yaml_path.with_suffix(".json")
    p = subprocess.run([exe, "-I", str(DRIVER), str(yaml_path), str(out)], capture_output=True, text=True,
                       timeout=timeout)
    if p.returncode != 0:
        raise RuntimeError(f"OpenSG failed on {yaml_path.name}:\n{p.stderr[-4000:]}")
    return read_opensg(out)


def read_opensg(path) -> Dict[str, object]:
    """The JSON ``run_opensg.py`` wrote: lists become arrays."""
    data = json.loads(Path(path).read_text())
    for k in ("const_law", "mass"):
        if data.get(k) is not None:
            data[k] = np.asarray(data[k], dtype=float)
    for k in ("resultants", "strains"):
        if data.get("thermal"):
            data["thermal"][k] = np.asarray(data["thermal"][k], dtype=float)
    for case in data.get("cases", ()):
        for k in case:
            case[k] = np.asarray(case[k])
    return data


def to_engine(K: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """An OpenSG Timoshenko-order 6 x 6 (stiffness or mass) in ASM's engine order."""
    K = np.asarray(K, dtype=float)
    out = np.zeros((6, 6))
    p = TIMOSHENKO_TO_ENGINE
    for i in range(6):
        for j in range(6):
            out[p[i], p[j]] = K[i, j]
    return out


def to_engine_classical(K: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """An OpenSG classical 4 x 4 in ASM's classical order ``[eps, kappa_y, kappa_z, phi]``."""
    K = np.asarray(K, dtype=float)
    out = np.zeros((4, 4))
    p = CLASSICAL_TO_ENGINE
    for i in range(4):
        for j in range(4):
            out[p[i], p[j]] = K[i, j]
    return out


def to_engine_vector(v: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """An OpenSG Timoshenko-order vector (section forces or beam strains) in ASM's engine order."""
    out = np.zeros(6)
    out[list(TIMOSHENKO_TO_ENGINE)] = np.asarray(v, dtype=float)
    return out
