"""ASM against shell-fem's reference cases R1 to R7.

    python benchmarks/shell_reference_cases/run.py                        # every case (about two minutes on four cores)
    python benchmarks/shell_reference_cases/run.py R2 R5                  # some of them
    python benchmarks/shell_reference_cases/run.py --read ../shell-fem    # copy the shell's numbers again

shell-fem solves clamped boxes and tubes as shells and publishes the answers for this package to
compare with (its V12 page). ``shell_reference.json`` holds a copy of those numbers with the commit
they came from; nothing here runs shell-fem or takes a section property from it.

Two models are compared, both built from ASM's sections alone:

- ``6x6``: section forces from equilibrium, strains from the 6 x 6 flexibility of the stations,
  integrated along the span. The clamp and the free end are not in it.
- ``modes``: a cantilever on the section's ``"spectral"`` mode basis (the slowest decaying modes),
  every amplitude held at the root, as the shell's clamp holds every degree of freedom.

Sections are ``solid.WallMesh`` (shear-deformable walls, the shell's own idealisation) for the boxes and
the straight tubes of R4 and R6, and the 2D mesh (``solid.SectionMesh``) for the tubes of R2 and R3.
Everything is in the engine frame, whose ``(x, y, z)`` are shell-fem's ``(z, x, y)``.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

os.environ.setdefault("OMP_NUM_THREADS", "1")            # one process per case, one thread each

import numpy as np  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from laminate_constitutive_model import (AnisotropicProperties3D, ElasticProperties3D, HygrothermalProperties,  # noqa: E402
                                         HygrothermalState, Laminate, MaterialCard, Ply, StrengthProperties3D,
                                         ThroughThicknessProfile, create_default_library, rotate_stiffness_to_axes)
from mode_beam import ModeBeam, line_load, wall_strain  # noqa: E402

from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh  # noqa: E402
from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402

REFERENCE, RESULTS, REPORT = HERE / "shell_reference.json", HERE / "results.json", HERE / "RESULTS.md"
E, NU, RHO, ALPHA = 70.0e9, 0.3, 2700.0, 23.6e-6
#: walls round a tube and decaying modes kept
WALLS, MODES = 64, 24
#: decaying modes for the stresses next to a clamp and a ply drop (R5)
END_MODES = 48
BOX = dict(width=0.4, height=0.2, thickness=0.008, length=1.2)
TUBE = dict(chord=0.4, ratio=0.5, wall=0.008, length=2.0)
#: tube loads per unit span -> the tip motion they are read by, in the shell's [u, v, w, twist]
LOADS = {"fx": 0, "fy": 1, "fz": 2, "mz": 3}
LOAD = 1000.0
WALL_ANGLES = {"cross_ply": (0.0, 90.0, 90.0, 0.0), "angle_ply": (45.0, -45.0, -45.0, 45.0), "off_axis": (20.0,) * 4}
#: (twist of the tip in degrees, offset of the tip along y in m)
SHAPES = {"straight": (0.0, 0.0), "pretwisted": (30.0, 0.0), "curved": (0.0, 0.2), "curved_pretwisted": (30.0, 0.2)}


# ------------------------------------------------------------------ walls and sections
def aluminium(thickness: float) -> Laminate:
    G = E / (2.0 * (1.0 + NU))
    card = MaterialCard("aluminium", ElasticProperties3D(E1=E, E2=E, E3=E, v12=NU, v13=NU, v23=NU, G12=G, G13=G, G23=G),
                        StrengthProperties3D(1e30, 1e30, 1e30, 1e30, 1e30), HygrothermalProperties(ALPHA, ALPHA, ALPHA),
                        density=RHO)
    return Laminate.from_angles(card, [0], thickness)


def tube_wall(name: str) -> Laminate:
    """The tubes' 8 mm walls, plies from the inside out."""
    t = TUBE["wall"]
    carbon = create_default_library().get("T300/5208")
    if name == "aluminium":
        return aluminium(t)
    if name == "sandwich":
        foam = MaterialCard(name="PVC foam H100", elastic=ElasticProperties3D.isotropic(105.0e6, 0.3),
                            strength=StrengthProperties3D(3.1e6, 1.9e6, 3.1e6, 1.9e6, 1.6e6), density=100.0)
        return Laminate([Ply(carbon, 0.5e-3, 0.0), Ply(carbon, 0.5e-3, 90.0), Ply(foam, 6.0e-3, 0.0),
                         Ply(carbon, 0.5e-3, 90.0), Ply(carbon, 0.5e-3, 0.0)])
    if name == "general":           # the off-axis wall as a material: the stiffness turned, the plies at 0
        a = math.radians(20.0)
        axes = np.array([[math.cos(a), -math.sin(a), 0.0], [math.sin(a), math.cos(a), 0.0], [0.0, 0.0, 1.0]])
        C = rotate_stiffness_to_axes(np.asarray(carbon.elastic.stiffness_matrix()), axes)
        card = MaterialCard(name="T300/5208 turned", elastic=AnisotropicProperties3D(C), strength=carbon.strength,
                            density=carbon.density)
        return Laminate([Ply(card, t / 4.0, 0.0)] * 4)
    return Laminate.from_angles(carbon, list(WALL_ANGLES[name]), t / 4.0)


def loop(points: np.ndarray, laminate_ids: Optional[Sequence[int]] = None) -> MidlineGeometry:
    """One closed cell through ``points`` (n, 2), given counter-clockwise. The walls run clockwise, so that their
    normals point out of the cell, as the shell's do."""
    n = len(points)
    ids = [1] * n if laminate_ids is None else list(laminate_ids)
    walls = [MidlineWall(i + 1, (i + 1) % n + 1, i + 1, ids[i]) for i in range(n)]
    return MidlineGeometry({i + 1: points[i] for i in range(n)}, walls)


def ellipse(chord: float = TUBE["chord"], n: int = WALLS, squash: float = 1.0) -> np.ndarray:
    """The mid-line of the elliptical tube, ``n`` points at equal arc lengths: the outer ellipse moved in by half
    the wall. ``squash`` scales it along the shell's ``y`` (the cut normal to a curved axis)."""
    a, b = 0.5 * chord, 0.5 * chord * TUBE["ratio"]
    q = np.linspace(0.0, 2.0 * np.pi, 20001)
    s = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(a * np.cos(q)), np.diff(b * np.sin(q))))])
    p = np.interp(np.arange(n) / n * s[-1], s, q)
    normal = np.column_stack([b * np.cos(p), a * np.sin(p)])
    normal /= np.linalg.norm(normal, axis=1)[:, None]
    return (np.column_stack([a * np.cos(p), b * np.sin(p)]) - 0.5 * TUBE["wall"] * normal) * [1.0, squash]


def rectangle() -> np.ndarray:
    b, h = 0.5 * BOX["width"], 0.5 * BOX["height"]
    return np.array([[b, -h], [b, h], [-b, h], [-b, -h]])


def wall_section(points: np.ndarray, laminates: Dict[int, Laminate], ids=None, along: int = 1, order: int = 2,
                 curvature: Optional[Sequence[float]] = None) -> SolidSectionAnalysis:
    """A section of shear-deformable walls. ``curvature`` ``(k1, k2, k3)`` in the engine frame."""
    mesh = WallMesh.from_thin_walled(loop(points, ids), {i: WallLaminate.from_laminate(lam) for i, lam in laminates.items()},
                                     elements_along=along, order=order)
    if curvature is None or not np.any(curvature):
        return SolidSectionAnalysis(mesh)
    k1, k2, k3 = curvature
    return SolidSectionAnalysis(mesh, initial_curvature=(-k3, -k2, -k1))        # frame B


def meshed_section(points: np.ndarray, laminates: Dict[int, Laminate], ids=None, curvature: Optional[Sequence[float]] = None,
                   zero: Sequence[float] = (1.0, 0.0, 0.0)) -> SolidSectionAnalysis:
    """The same walls as a 2D mesh, one row of elements a ply. ``curvature`` as ``wall_section``. ``zero`` is the
    direction whose projection on each wall is the plies' 0 degrees, in the section's own axes."""
    mesh = SectionMesh.from_thin_walled(loop(points, ids), {i: WallLaminate.from_laminate(lam) for i, lam in laminates.items()},
                                        elements_along=1)
    if zero[1] or zero[2]:
        turn = [math.degrees(math.atan2(zero[1] * math.cos(a) + zero[2] * math.sin(a), zero[0])) for a in np.radians(mesh.alpha)]
        mesh = dataclasses.replace(mesh, theta=[a + b for a, b in zip(mesh.theta, turn)])
    if curvature is None or not np.any(curvature):
        return SolidSectionAnalysis(mesh)
    k1, k2, k3 = curvature
    return SolidSectionAnalysis(mesh, initial_curvature=(-k3, -k2, -k1))        # frame B


def skin_loads(mesh, points: np.ndarray, fields: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """Work of the shell's loads per unit span on the ``fields`` of a 2D-meshed tube: 1000 N/m spread evenly over
    the skin along each engine axis (3, n), and 1000 N m/m as a Bredt flow (n,)."""
    centre = 0.5 * (points + np.roll(points, -1, axis=0))
    along = np.roll(points, -1, axis=0) - points
    along /= np.linalg.norm(along, axis=1)[:, None]

    def tangent(y: float, z: float) -> np.ndarray:
        return np.array([0.0, *along[int(np.argmin(np.sum((centre - [y, z]) ** 2, axis=1)))]])

    even = [SectionLoad.body_force(mesh, np.eye(3)[d]) for d in range(3)]
    flow = SectionLoad.body_force(mesh, tangent)
    area, torque = even[0].resultant(mesh)[0], flow.resultant(mesh)[5]
    return (np.array([LOAD / area * f.force.ravel() @ fields for f in even]),
            LOAD / torque * flow.force.ravel() @ fields)


def enclosed(points: np.ndarray) -> float:
    x, y = points.T
    return 0.5 * float(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))


def perimeter(points: np.ndarray) -> float:
    return float(np.linalg.norm(points - np.roll(points, -1, axis=0), axis=1).sum())


def circulation(point, tangent) -> np.ndarray:
    """The wall's tangent turned to run counter-clockwise, as an engine vector."""
    s = np.sign(point[0] * tangent[1] - point[1] * tangent[0])
    return np.array([0.0, s * tangent[0], s * tangent[1]])


# ------------------------------------------------------------------ the two beams
def frame(z: float, twist: float, curve: float, length: float) -> Tuple[np.ndarray, float]:
    """The section's axes at span ``z`` (columns, in the root's engine axes) and ``ds/dz``. The kernel's positive
    twist is nose up, a turn of ``-twist`` about the beam axis."""
    slope = 2.0 * curve * z / length ** 2
    c, s = np.array([1.0, slope]) / math.hypot(1.0, slope)
    a = -math.radians(twist) * z / length
    bend = np.array([[c, 0.0, -s], [0.0, 1.0, 0.0], [s, 0.0, c]])
    turn = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(a), -math.sin(a)], [0.0, math.sin(a), math.cos(a)]])
    return bend @ turn, math.hypot(1.0, slope)


def rates(z: float, twist: float, curve: float, length: float) -> Tuple[float, float, float]:
    """Twist and curvatures ``(k1, k2, k3)`` of ``frame`` per unit length of the curved axis."""
    g = frame(z, twist, curve, length)[1]
    kappa, a = 2.0 * curve / length ** 2 / g ** 3, -math.radians(twist) * z / length
    return -math.radians(twist) / length / g, -kappa * math.cos(a), kappa * math.sin(a)


def beam_response(flexibility: Callable[[float], np.ndarray], length: float, shape=(0.0, 0.0),
                  breaks: Sequence[float] = (), load: float = LOAD, loads: Sequence[str] = tuple(LOADS)) -> Dict[str, np.ndarray]:
    """``6x6``: tip ``[u, v, w, twist]`` (shell axes) under each uniform load, from the stations' flexibility by
    virtual work. The loads act at the section's origin."""
    ends = [0.0, *breaks, length]
    x, w = np.polynomial.legendre.leggauss(6)
    out = {name: np.zeros(4) for name in loads}
    axis = lambda z: np.array([z, 0.0, shape[1] * (z / length) ** 2])           # noqa: E731
    vector = {"fx": 1, "fy": 2, "fz": 0}
    for a, b in zip(ends[:-1], ends[1:]):
        for z, wz in zip(a + 0.5 * (b - a) * (1.0 + x), 0.5 * (b - a) * w):
            R, g = frame(z, *shape, length)
            S = flexibility(z)

            def local(force, moment):       # engine order [N, M_y, M_z, V_y, V_z, T]
                f, m = R.T @ force, R.T @ moment
                return np.array([f[0], m[1], m[2], f[1], f[2], m[0]])

            unit = [local(np.eye(3)[i], np.cross(axis(length) - axis(z), np.eye(3)[i])) for i in (1, 2, 0)]
            unit.append(local(np.zeros(3), np.array([1.0, 0.0, 0.0])))
            far, wf = z + 0.5 * (length - z) * (1.0 + x), 0.5 * (length - z) * w
            for name in loads:
                if name == "mz":
                    F = local(np.zeros(3), np.array([load * (length - z), 0.0, 0.0]))
                else:
                    p = load * np.eye(3)[vector[name]]
                    F = local(p * (length - z), sum(v * np.cross(axis(t) - axis(z), p) for t, v in zip(far, wf)))
                out[name] += wz * g * np.array([e @ S @ F for e in unit])
    return out


def mode_response(name: str, shape=(0.0, 0.0), n_modes: int = MODES) -> Dict[str, np.ndarray]:
    """``modes``: the same tip motions of a tube of constant section on its spectral mode basis. On a curved axis the
    cut normal to it and the metric are those of mid-span; twist and curvature vary as they do on the tube."""
    L = TUBE["length"]
    g = frame(0.5 * L, *shape, L)[1]
    points, lam = ellipse(squash=1.0 / g), {1: tube_wall(name)}

    def station(z: float) -> SolidSectionAnalysis:
        return meshed_section(points, lam, curvature=rates(z, *shape, L), zero=frame(z, *shape, L)[0][0])

    middle = station(0.5 * L)
    basis = solid_mode_basis(middle, "spectral", n_modes)
    n = basis.n
    metric = np.concatenate([np.full(n, 1.0 / g), np.ones(n)])                 # d/ds from d/dz
    metric = g * np.outer(metric, metric)
    stiffness: Any = metric * basis.stiffness
    if shape[1] != 0.0:                         # the same fields on the stations' own twist and curvature
        x = np.cos(np.pi * np.arange(6) / 5)
        table = [metric * projected(station(0.5 * L * (1.0 + v)), basis.fields)
                 for v in x]
        fit = np.polynomial.chebyshev.chebfit(x, np.array(table).reshape(6, -1), 5)
        stiffness = lambda z: np.polynomial.chebyshev.chebval(2.0 * z / L - 1.0, fit).reshape(2 * n, 2 * n)  # noqa: E731
    beam = ModeBeam(stiffness, [0.0, L])
    even, flow = skin_loads(middle.mesh, points, basis.fields)
    out = {}
    for load, d in (("fx", 1), ("fy", 2), ("fz", 0), ("mz", None)):
        def along(z, d=d):
            axes = frame(z, *shape, L)[0]
            if d is not None:
                return axes[d] @ even
            # a couple about the root's axis: the flow gives the one about the section's own, and what a sloping
            # axis leaves is put on the section's rotation
            f = flow.copy()
            f[3:6] += LOAD * (axes[0] - np.array([1.0, 0.0, 0.0]))
            return f
        tip = beam.solve(along)[-1]
        R = frame(L, *shape, L)[0]
        u, turn = R @ tip[:3], R @ tip[3:6]
        out[load] = np.array([u[1], u[2], u[0], turn[0]])
    return out


def projected(analysis: SolidSectionAnalysis, fields: np.ndarray) -> np.ndarray:
    """The section's stiffness ``(2n, 2n)`` on ``[q'; q]`` of any nodal ``fields``."""
    ops = _Operators(analysis).full
    A, B, C = (fields.T @ (ops[k] @ fields) for k in ("xx", "xs", "ss"))
    return np.block([[A, B], [B.T, C]])


def compare(model: Dict[str, np.ndarray], shell: Dict[str, Sequence[float]]) -> Dict[str, float]:
    """The motion along each load, model over shell less one; and ``coupling``, the largest error of the other
    motions, each over the size ``sqrt(direct_i direct_j)`` of the two loads it couples."""
    d = {k: model[k][i] / shell[k][i] - 1.0 for k, i in LOADS.items()}
    direct = np.array([abs(shell[k][i]) for k, i in LOADS.items()])
    d["coupling"] = max(abs(model[k][j] - shell[k][j]) / math.sqrt(direct[i] * direct[j])
                        for k, i in LOADS.items() for j in range(4) if j != i)
    return {k: float(v) for k, v in d.items()}


# ------------------------------------------------------------------ the cases
def _nodal(mesh, field: Callable[[np.ndarray], np.ndarray]) -> np.ndarray:
    """A field linear in the section's coordinates as a nodal vector of a ``WallMesh`` (positions, directors)."""
    zero = field(np.zeros(2))
    return np.array([field(x) - (0.0 if i % 2 == 0 else zero) for i, x in enumerate(mesh.nodes)]).ravel()


def _box(along: int = 2, order: int = 4, laminate: Optional[Laminate] = None) -> SolidSectionAnalysis:
    return wall_section(rectangle(), {1: laminate or aluminium(BOX["thickness"])}, along=along, order=order)


def _row(mesh, x: float, y: float) -> int:
    """The position row of the wall node at ``(x, y)``."""
    at = np.linalg.norm(mesh.nodes[0::2] - [x, y], axis=1)
    if at.min() > 1e-9:
        raise ValueError(f"no wall node at ({x}, {y})")
    return 2 * int(at.argmin())


def case_r1(ref: Dict[str, Any]) -> Dict[str, Any]:
    """Boxes under gravity, rotation and pressure, and the pressurised circular tube."""
    b, h, L = 0.5 * BOX["width"], 0.5 * BOX["height"], BOX["length"]
    box = _box()
    basis = solid_mode_basis(box, "spectral", MODES)
    mesh, Phi, M = box.mesh, basis.fields, _Operators(box).full["M"]
    beam = ModeBeam(basis.stiffness, [0.0, L])
    w2 = 20.0 ** 2
    gravity = Phi.T @ (M @ _nodal(mesh, lambda X: np.array([0.0, 0.0, -9.81])))
    along = Phi.T @ (M @ _nodal(mesh, lambda X: np.array([w2, 0.0, 0.0])))      # about the shell's y axis
    across = Phi.T @ (M @ _nodal(mesh, lambda X: np.array([0.0, w2 * X[0], 0.0])))
    pressure = Phi.T @ line_load(mesh, lambda X, t, n: 1.0e4 * np.array([0.0, *n])).ravel()

    def motion(q, z, x, y):
        return (Phi @ beam.at(q, z)[1]).reshape(-1, 3)[_row(mesh, x, y)]

    def corners(q, z):
        return np.mean([motion(q, z, s * b, t * h) for s in (-1, 1) for t in (-1, 1)], axis=0)

    qg, qc, qp = beam.solve(lambda z: gravity), beam.solve(lambda z: z * along + across), beam.solve(lambda z: pressure)
    modes = dict(gravity=-corners(qg, L)[2], centrifugal=corners(qc, L)[0],
                 pressure=motion(qp, 0.5 * L, 0.0, h)[2] - corners(qp, 0.5 * L)[2])
    S, m = box.flexibility, 2.0 * RHO * BOX["thickness"] * (BOX["width"] + BOX["height"])
    six = dict(gravity=m * 9.81 * (S[1, 1] * L ** 4 / 8.0 + S[4, 4] * L ** 2 / 2.0), centrifugal=m * w2 * S[0, 0] * L ** 3 / 3.0)

    t = 2.0 * np.pi * np.arange(WALLS) / WALLS
    circle = 0.5 * np.column_stack([np.cos(t), np.sin(t)])
    tube = wall_section(circle, {1: aluminium(0.01)})
    tb = solid_mode_basis(tube, "spectral", MODES)
    f = tb.fields.T @ line_load(tube.mesh, lambda X, t_, n: 1.0e5 * np.array([0.0, *n])).ravel()
    tip = (tb.fields @ ModeBeam(tb.stiffness, [0.0, 10.0]).solve(lambda z: f)[-1]).reshape(-1, 3)[0::2, 1:]
    modes["tube_pressure"] = float(np.mean(np.sum(tip * tube.mesh.nodes[0::2], axis=1) / 0.5))
    return {k: dict(shell=ref[k], modes=float(v), **({"6x6": float(six[k])} if k in six else {})) for k, v in modes.items()}


def case_r2(ref: Dict[str, Any], tube: str) -> Dict[str, Any]:
    """A straight, pretwisted or curved ``tube`` (wall/shape), sixteen tip motions."""
    name, shape = tube.split("/")
    return {tube: _tube(name, SHAPES[shape], ref[tube])}


def _tube(name: str, shape, shell) -> Dict[str, Any]:
    L = TUBE["length"]
    lam = {1: tube_wall(name)}

    @lru_cache(maxsize=None)
    def at(z: float) -> np.ndarray:
        return meshed_section(ellipse(squash=1.0 / frame(z, *shape, L)[1]), lam, curvature=rates(z, *shape, L),
                              zero=frame(z, *shape, L)[0][0]).flexibility

    return {"6x6": compare(beam_response(at if shape[1] else lambda z: at(0.5 * L), L, shape), shell),
            "modes": compare(mode_response(name, shape), shell)}


def tapered_station(name: str, z: float, tip: float = 0.5, generators: bool = False):
    """The tapered tube's mesh at ``z`` and its nodes' drift along the span. ASM lays 0 degrees along the lines the
    nodes follow (the generators); shell-fem along the beam's axis projected on the wall, so the plies turn back by
    the angle between the two unless ``generators``."""
    lam = {1: WallLaminate.from_laminate(tube_wall(name))}

    def mesh(at: float) -> SectionMesh:
        chord = TUBE["chord"] * (1.0 + (tip - 1.0) * at / TUBE["length"])
        return SectionMesh.from_thin_walled(loop(ellipse(chord)), lam, elements_along=1)

    here, drift = mesh(z), (mesh(z + 1e-4).nodes - mesh(z - 1e-4).nodes) / 2e-4
    if not generators:
        a = np.radians(here.alpha)
        along = np.array([drift[e].mean(axis=0) for e in here.elements])
        turn = np.degrees(np.arctan(along[:, 0] * np.cos(a) + along[:, 1] * np.sin(a)))
        here = dataclasses.replace(here, theta=[float(t - d) for t, d in zip(here.theta, turn)])
    return here, drift


def case_r3(ref: Dict[str, Any], tube: str) -> Dict[str, Any]:
    """The straight sandwich, or a tapered tube: its stations' own taper, prismatic stations, and the mode basis."""
    name, shape = tube.split("/")
    if shape == "straight":
        return {tube: _tube(name, SHAPES[shape], ref[tube])}
    models = {"6x6": dict(), "6x6, prismatic stations": dict(prismatic=True)}
    if name != "aluminium":
        models["6x6, 0 degrees along the generators"] = dict(generators=True)
    out = {}
    for label, how in models.items():
        @lru_cache(maxsize=None)
        def station(z: float, how=tuple(how)) -> np.ndarray:
            mesh, drift = tapered_station(name, z, generators="generators" in how)
            return SolidSectionAnalysis(mesh, taper_rates=None if "prismatic" in how else drift).flexibility
        out[label] = compare(beam_response(station, TUBE["length"]), ref[tube])
    out["modes"] = compare(tapered_modes(name), ref[tube])
    return {tube: out}


def tapered_modes(name: str, tip: float = 0.5, n_modes: int = 12) -> Dict[str, np.ndarray]:
    """``modes`` on a tapered tube. The fields are fixed on the walls' material points and span the rigid motions and
    the slowest decaying modes of the root's, the middle's and the tip's section; each station's stiffness on them is
    its tapered operator's."""
    L = TUBE["length"]
    points = lambda z: ellipse(TUBE["chord"] * (1.0 + (tip - 1.0) * z / L))     # noqa: E731
    ends = [solid_mode_basis(SolidSectionAnalysis(tapered_station(name, z, tip)[0]), "spectral", n_modes).fields for z in (0.0, 0.5 * L, L)]
    G = _Operators(SolidSectionAnalysis(tapered_station(name, 0.5 * L, tip)[0])).full["A"]
    Phi = independent(np.hstack(ends), G)
    n = Phi.shape[1]
    x = np.cos(np.pi * np.arange(7) / 6)
    table = []
    for z in 0.5 * L * (1.0 + x):
        mesh, drift = tapered_station(name, z, tip)
        here = SolidSectionAnalysis(mesh, taper_rates=drift)
        even, flow = skin_loads(here.mesh, points(z), Phi)
        table.append(np.concatenate([projected(here, Phi).ravel(), even.ravel(), flow]))
    fit = np.polynomial.chebyshev.chebfit(x, np.array(table), 6)
    at = lambda z: np.polynomial.chebyshev.chebval(2.0 * z / L - 1.0, fit)      # noqa: E731
    beam = ModeBeam(lambda z: at(z)[:4 * n * n].reshape(2 * n, 2 * n), [0.0, L])
    r = tapered_station(name, L, tip)[0].nodes
    rigid = np.zeros((3 * len(r), 4))
    for k in range(3):
        rigid[k::3, k] = 1.0
    rigid[1::3, 3], rigid[2::3, 3] = -r[:, 1], r[:, 0]
    out = {}
    for load, d in (("fx", 1), ("fy", 2), ("fz", 0), ("mz", 3)):
        q = beam.solve(lambda z, d=d: at(z)[4 * n * n:].reshape(4, n)[d])
        out[load] = np.linalg.lstsq(rigid[:, [1, 2, 0, 3]], Phi @ q[-1], rcond=None)[0]
    return out


def independent(fields: np.ndarray, G) -> np.ndarray:
    """The rigid motions (the first six columns) and what the other fields add to them, orthonormal in ``G``."""
    plane, rest = fields[:, :6], fields[:, 6:]
    rest = rest / np.sqrt(np.einsum("ij,ij->j", rest, G @ rest))
    for _ in range(2):
        rest = rest - plane @ np.linalg.solve(plane.T @ (G @ plane), plane.T @ (G @ rest))
    w, V = np.linalg.eigh(rest.T @ (G @ rest))
    keep = w > 1e-10 * w[-1]
    return np.hstack([plane, rest @ (V[:, keep] / np.sqrt(w[keep]))])


STATES = {"heated": HygrothermalState(delta_temperature=50.0), "moist": HygrothermalState(delta_moisture=0.005),
          "gradient": HygrothermalState(temperature_gradient=50.0 / TUBE["wall"])}


def case_r4(ref: Dict[str, Any], name: str) -> Dict[str, Any]:
    """Heated, moist and through-wall-heated tubes, on walls and on the 2D mesh: the free beam's strains and the
    clamped tube's motion."""
    L, lam = TUBE["length"], tube_wall(name)
    states = {s: ThroughThicknessProfile.from_state(v, lam) for s, v in STATES.items() if f"{name}/{s}" in ref}
    out: Dict[str, Any] = {f"{name}/{s}": dict(shell=ref[f"{name}/{s}"]) for s in states}
    for label, build in (("modes", wall_section), ("modes, 2D mesh", meshed_section)):
        an = build(ellipse(), {1: lam})
        basis = solid_mode_basis(an, "spectral", MODES, loads=states)
        beam = ModeBeam(basis.stiffness, [0.0, L])
        rows = np.flatnonzero(an.mesh.translation)               # a wall mesh's positions, without its normals
        X = an.mesh.nodes[rows]
        for state, load in states.items():
            q = beam.solve(lambda z: basis.loads[state])
            tip, mid = q[-1], (basis.fields @ beam.at(q, 0.5 * L)[1]).reshape(-1, 3)[rows, 1:]
            r, d = X - X.mean(axis=0), mid - mid.mean(axis=0)
            along = np.sum(r * d, axis=0) / np.sum(r * r, axis=0)
            out[f"{name}/{state}"][label] = dict(
                extension=float(tip[0]), twist=float(tip[3]), growth=float(np.sum(r * d) / np.sum(r * r)),
                distortion=float(along[1] - along[0]))
            if build is wall_section:
                free = an.hygrothermal(load).free_strains
                out[f"{name}/{state}"]["6x6"] = dict(extension=float(free[0] * L), twist=float(free[5] * L))
    return out


CLAMP, TIP = (0.1, 0.2, 0.4, 0.6), 0.1
DROP_AT, DROP_STATIONS = 0.6, (0.3, 0.5, 0.55, 0.6, 0.65, 0.7, 0.9)


def _top_station(mesh, x: float) -> Tuple[int, float]:
    """The wall station and its natural coordinate at ``x`` on the box's top wall."""
    for e, s in enumerate(mesh.stations):
        X = mesh.nodes[mesh.elements[e][0::2]]
        if np.all(np.abs(X[:, 1] - 0.5 * BOX["height"]) < 1e-9) and X[:, 0].min() - 1e-9 <= x <= X[:, 0].max() + 1e-9:
            return int(s), float((x - 0.5 * (X[0, 0] + X[-1, 0])) / (0.5 * (X[-1, 0] - X[0, 0])))
    raise ValueError(f"the top wall has no point at x = {x}")


def case_r5(ref: Dict[str, Any]) -> Dict[str, Any]:
    """Wall stress near the clamp, and through a ply drop."""
    b, h, t, L = (BOX[k] for k in ("width", "height", "thickness", "length"))
    box = _box()
    basis = solid_mode_basis(box, "spectral", END_MODES)
    Phi, mesh = basis.fields, box.mesh
    beam = ModeBeam(basis.stiffness, [0.0, L - TIP, L])
    web = lambda X: abs(abs(X[0]) - 0.5 * b) < 1e-9                             # noqa: E731
    shear = Phi.T @ line_load(mesh, lambda X, s, n: [0.0, 0.0, 1000.0 / (2.0 * h * TIP) * web(X)]).ravel()
    flow = 1000.0 / (2.0 * b * h)
    twist = Phi.T @ line_load(mesh, lambda X, s, n: flow / TIP * circulation(X, s)).ravel()
    at_tip = lambda f: beam.solve(lambda z: f * (z > L - TIP))                  # noqa: E731
    qs, qt = at_tip(shear), at_tip(twist)
    inertia = 2.0 * b * t * (0.5 * h) ** 2 + 2.0 * t * h ** 3 / 12.0

    def read(q, x, z):
        dq, v = beam.at(q, z)
        return wall_strain(box, *_top_station(mesh, x), Phi @ dq, Phi @ v)["force"]

    def bending(z):
        return -1000.0 * (L - 0.5 * TIP - z) * 0.5 * h / inertia * t

    got = dict(shear_corner=[read(qs, 0.5 * b, z) / bending(z) for z in CLAMP],
               shear_centre=[read(qs, 0.0, z) / bending(z) for z in CLAMP],
               shear_centre_root=[read(qs, 0.0, 0.0) / bending(0.0)],
               torque_corner=[read(qt, 0.5 * b, z) / flow for z in CLAMP],
               torque_quarter=[read(qt, 0.25 * b, z) / flow for z in CLAMP])
    out = {"clamp": {k: dict(shell=ref["clamp"][k], modes=[float(x) for x in v]) for k, v in got.items()}}
    out["drop"] = {k: dict(shell=ref["drop"][k], modes=v) for k, v in _ply_drop().items()}
    return out


def drop_walls() -> Tuple[Laminate, Laminate]:
    """The full wall, plies from the inside out, and the wall without its two inner plies, whose outer face stays."""
    card, angles, t = create_default_library().get("T300/5208"), (0.0, 0.0, 0.0, 90.0, 0.0, 0.0, 90.0, 0.0), 1.0e-3
    return Laminate([Ply(card, t, a) for a in angles]), Laminate([Ply(card, t, a) for a in angles[2:]], offset=t)


def _ply_drop() -> Dict[str, List[float]]:
    """One beam on both sections: their two mode bases together span the fields, continuous through the drop."""
    b, h, L, pull = BOX["width"], BOX["height"], BOX["length"], 1.0e5
    sides = [_box(laminate=lam) for lam in drop_walls()]
    Phi, K = joined(sides, END_MODES)
    mesh = sides[0].mesh
    beam = ModeBeam(lambda z: K[int(z > DROP_AT)], [0.0, DROP_AT, L - TIP, L])
    f = Phi.T @ line_load(mesh, lambda X, s, n: [pull / (2.0 * (b + h) * TIP), 0.0, 0.0]).ravel()
    q = beam.solve(lambda z: f * (z > L - TIP))
    far = [pull * s.flexibility[0, 0] for s in sides]

    def outer(z, side):
        dq, v = beam.at(q, z, side)
        part = int(z > DROP_AT or (z == DROP_AT and side > 0))
        r = wall_strain(sides[part], *_top_station(mesh, 0.0), Phi @ dq, Phi @ v)
        return float((r["strain"] + 0.004 * r["curvature"]) / far[part])

    return dict(outer=[outer(z, -1) for z in DROP_STATIONS], outer_thin_side=[outer(DROP_AT, 1)],
                extension=[float(q[-1][0])])


def joined(sides: Sequence[SolidSectionAnalysis], n_modes: int) -> Tuple[np.ndarray, List[np.ndarray]]:
    """Fields that hold every section's own spectral basis (the sections share their nodes), and each section's
    stiffness on them."""
    parts = [solid_mode_basis(s, "spectral", n_modes).fields for s in sides]
    Phi = independent(np.hstack([parts[0], *(p[:, 6:] for p in parts[1:])]), _Operators(sides[0]).full["A"])
    return Phi, [projected(s, Phi) for s in sides]


#: the R6 tube: glass wall [0/90]s, and a carbon tape over 54 to 126 degrees of the section and part of the span
TAPE = dict(chord=1.0, length=4.0, wall=0.004, tape=0.002, angle=15.0, z0=2.0, span=(0.8, 3.2), walls=80, covered=range(12, 28))
TAPE_LOADS = {"axial": ("fz", 1.0e4), "torque": ("mz", 1.0e3)}


def tape_section(radius: float, angle: Optional[float], glass: bool = True) -> SolidSectionAnalysis:
    """The R6 tube's section at a mid-line ``radius``. The outer surface is smooth, so under the tape (at ``angle``
    degrees to the axis) the wall sits a tape's thickness further in. ``glass=False`` leaves the tape alone there."""
    lib, n = create_default_library(), TAPE["walls"]
    t = 2.0 * np.pi * np.arange(n) / n
    wall = [Ply(lib.get("E-glass/epoxy"), TAPE["wall"] / 4.0, a) for a in (0.0, 90.0, 90.0, 0.0)]
    laminates, ids = {1: Laminate(wall)}, [1] * n
    if angle is not None:
        plies = (wall if glass else []) + [Ply(lib.get("T300/5208"), TAPE["tape"], angle)]
        total = sum(p.thickness for p in plies)
        laminates[2] = Laminate(plies, offset=0.5 * (TAPE["wall"] - total))
        ids = [2 if i in TAPE["covered"] else 1 for i in range(n)]
    return wall_section(radius * np.column_stack([np.cos(t), np.sin(t)]), laminates, ids)


def tape_tube(tip_chord: float, rule: bool = True, glass: bool = True) -> Dict[str, float]:
    """``6x6``: the tube's tip motions, its tape at each station's own angle (Clairaut's, or the start angle)."""
    L, taper = TAPE["length"], (tip_chord - TAPE["chord"]) / TAPE["length"]
    outer = lambda z: 0.5 * (TAPE["chord"] + taper * z)                         # noqa: E731

    section = lru_cache(maxsize=None)(lambda r, angle: tape_section(r, angle, glass).flexibility)

    def at(z: float) -> np.ndarray:
        angle = None
        if TAPE["span"][0] < z < TAPE["span"][1]:
            start = math.sin(math.radians(TAPE["angle"])) * (outer(TAPE["z0"]) / outer(z) if rule else 1.0)
            angle = math.degrees(math.asin(start))
        return section(outer(z) - 0.5 * TAPE["wall"], angle)

    out = {}
    for name, (load, size) in TAPE_LOADS.items():
        tip = beam_response(at, L, breaks=TAPE["span"], load=size, loads=(load,))[load]
        out[f"{name}_extension"], out[f"{name}_twist"] = float(tip[2]), float(tip[3])
    return out


def tape_modes() -> Dict[str, float]:
    """``modes``: the same for the cylinder, one beam on the bare and the taped section's fields together."""
    r, L = 0.5 * TAPE["chord"] - 0.5 * TAPE["wall"], TAPE["length"]
    sides = [tape_section(r, None), tape_section(r, TAPE["angle"])]
    Phi, K = joined(sides, MODES)
    a, b = TAPE["span"]
    beam = ModeBeam(lambda z: K[int(a < z < b)], [0.0, a, b, L])
    out, around = {}, 2.0 * np.pi * r
    for name, traction in (("axial", lambda X, t, n: np.array([1.0e4 / around, 0.0, 0.0])),
                           ("torque", lambda X, t, n: 1.0e3 / (around * r) * circulation(X, t))):
        f = Phi.T @ line_load(sides[0].mesh, traction).ravel()
        tip = beam.solve(lambda z: f)[-1]
        out[f"{name}_extension"], out[f"{name}_twist"] = float(tip[0]), float(tip[3])
    return out


def case_r6(ref: Dict[str, Any]) -> Dict[str, Any]:
    """Tubes with a tape at the angle a rule gives it: constant on the cylinder, Clairaut's on the cone."""
    return {"cylinder": {"shell": ref["cylinder"], "6x6": tape_tube(1.0), "modes": tape_modes()},
            "cone": {"shell": ref["cone"], "6x6": tape_tube(0.6)},
            "cone, constant angle": {"shell": ref["cone, constant angle"], "6x6": tape_tube(0.6, rule=False)}}


def case_r7(ref: Dict[str, Any]) -> Dict[str, Any]:
    """The off-axis wall given as a general anisotropic material: the turned plies' section to round-off."""
    out = {}
    for kind, build in (("walls", wall_section), ("2D mesh", meshed_section)):
        turned, general = (build(ellipse(), {1: tube_wall(k)}).flexibility for k in ("off_axis", "general"))
        out[kind] = dict(difference=float(np.abs(general - turned).max() / np.abs(turned).max()),
                         **{"6x6": compare(beam_response(lambda z: general, TUBE["length"]), ref["straight"])})
    return out


CASES: Dict[str, Callable[..., Dict[str, Any]]] = {
    "R1": case_r1, "R2": case_r2, "R3": case_r3, "R4": case_r4, "R5": case_r5, "R6": case_r6, "R7": case_r7}
#: the parts of a case that run on their own
PARTS: Dict[str, Tuple[str, ...]] = {
    "R2": tuple(f"{w}/{s}" for w in ("aluminium", *WALL_ANGLES) for s in SHAPES),
    "R3": ("sandwich/straight", "aluminium/tapered", "sandwich/tapered"),
    "R4": ("aluminium", *WALL_ANGLES, "sandwich")}


# ------------------------------------------------------------------ the shell's numbers and the report
def read_shell(checkout: Path) -> Dict[str, Any]:
    """The reference numbers of a shell-fem checkout's stored examples, with its commit."""
    def example(name: str) -> Dict[str, Any]:
        return json.loads((checkout / "examples" / name / "results.json").read_text(encoding="utf-8"))

    git = ["git", "-C", str(checkout)]
    if subprocess.run([*git, "status", "--porcelain", "examples"], capture_output=True, text=True, check=True).stdout:
        raise SystemExit(f"{checkout}: its examples have uncommitted changes")
    commit = subprocess.run([*git, "log", "-1", "--format=%H %cs", "--", "examples"], capture_output=True, text=True,
                            check=True).stdout.split()
    boxes, ends, tape = (example(n) for n in ("40_section_reference_boxes", "44_section_reference_end_effects",
                                              "45_fibre_rule_tube"))
    tubes = example("41_section_reference_tubes")["response"]
    names = dict(gravity="box_gravity", centrifugal="box_centrifugal", pressure="box_pressure", tube_pressure="tube_pressure")
    fine = max(ends["clamp"], key=int)
    cone = {k: v["values"][-1] for k, v in tape["cone"]["quantities"].items()}
    return {
        "_provenance": dict(repository="shell-fem", commit=commit[0], date=commit[1],
                            command="python benchmarks/shell_reference_cases/run.py --read <checkout>"),
        "R1": {k: boxes["cases"][v]["values"][-1] for k, v in names.items()},
        "R2": tubes, "R3": example("42_section_reference_taper_core")["response"],
        "R4": example("43_section_reference_hygrothermal")["response"],
        "R5": dict(clamp=ends["clamp"][fine], drop=ends["drop"][fine]),
        "R6": {"cylinder": tape["cylinder"]["rule"], "cone": cone,
               "cone, constant angle": {k: tape["cone"]["constant_fine"][k] for k in cone}},
        "R7": dict(straight=tubes["off_axis/straight"])}


def _run(job: Tuple[str, Optional[str], Dict[str, Any]]) -> Dict[str, Any]:
    case, part, ref = job
    return CASES[case](ref) if part is None else CASES[case](ref, part)


def run_cases(names: Sequence[str], ref: Dict[str, Any], workers: Optional[int] = None) -> Dict[str, Any]:
    jobs = [(c, part, ref[c]) for c in names for part in PARTS.get(c, (None,))]
    out: Dict[str, Any] = {c: {} for c in names}
    with ProcessPoolExecutor(workers or os.cpu_count()) as pool:
        for (case, _, _), got in zip(jobs, pool.map(_run, jobs)):
            out[case].update(got)
    return out


def _table(head: Sequence[str], rows: Sequence[Sequence[str]]) -> List[str]:
    return ["| " + " | ".join(r) + " |" for r in (head, ["---"] * len(head), *rows)] + [""]


def _over(model: float, shell: float) -> str:
    return f"{100.0 * (model / shell - 1.0):+.1f} %"


def report(results: Dict[str, Any], ref: Dict[str, Any]) -> str:
    """``RESULTS.md`` from the stored results."""
    p = ref["_provenance"]
    out = ["# ASM against shell-fem's reference cases", "",
           f"Written by `run.py` from `results.json`; the shell's numbers are shell-fem's at `{p['commit'][:7]}` ({p['date']}).",
           "Percentages are ASM over the shell, less one. `6x6` and `modes` are the two beams of [README.md](README.md).", ""]
    if "R1" in results:
        out += ["## R1 · Boxes and a pressurised tube", ""]
        out += _table(["Quantity (m)", "shell", "modes", "6x6"],
                      [[k.replace("_", " "), f"{v['shell']:.4e}", _over(v["modes"], v["shell"]),
                        _over(v["6x6"], v["shell"]) if "6x6" in v else "–"] for k, v in results["R1"].items()])
    motions = ["u under fx", "v under fy", "w under fz", "twist under mz", "couplings"]
    for case, title in (("R2", "Straight, pretwisted and curved tubes"), ("R3", "Tapered and sandwich tubes")):
        if case in results:
            out += [f"## {case} · {title}", "", ("`couplings` is the largest error of the other motions over the geometric mean "
                    "of the two direct ones."), ""]
            out += _table(["Tube", "model", *motions],
                          [[tube.replace("_", " "), m, *(f"{100.0 * x:+.1f} %" for x in e.values())]
                           for tube, models in results[case].items() for m, e in models.items()])
    if "R4" in results:
        out += ["## R4 · Heated and moist tubes", "", ("Extension and twist at the tip (µm, µrad); growth and distortion of the "
                "section at mid-span (1e-6)."), ""]
        rows = []
        for state, models in results["R4"].items():
            for m, v in models.items():
                rows.append([state.replace("_", " "), m, *(f"{1e6 * v[k]:.1f}" if k in v else "–" for k in
                                                           ("extension", "twist", "growth", "distortion"))])
        out += _table(["Tube / state", "model", "extension", "twist", "growth", "distortion"], rows)
    if "R5" in results:
        out += ["## R5 · Clamp and ply drop", "", ("Wall forces and strains over the far-field value (`shear` over beam bending, "
                "`torque` over the shear flow)."), ""]
        rows = [[f"{part}: {k.replace('_', ' ')}", *(", ".join(f"{x:.3f}" if abs(x) > 1e-2 else f"{x:.4e}" for x in v[m])
                                                     for m in ("shell", "modes"))]
                for part, group in results["R5"].items() for k, v in group.items()]
        out += _table(["Quantity", "shell", "modes"], rows)
    if "R6" in results:
        out += ["## R6 · A tape at a rule's angle", "", ("Tip extension (µm) and twist (µrad) under the axial load and the "
                "torque."), ""]
        rows = [[tube, m, *(f"{1e6 * v[k]:.2f}" if k in v else "–" for k in
                            ("axial_extension", "axial_twist", "torque_extension", "torque_twist"))]
                for tube, models in results["R6"].items() for m, v in models.items()]
        out += _table(["Tube", "model", "axial: extension", "axial: twist", "torque: extension", "torque: twist"], rows)
    if "R7" in results:
        out += ["## R7 · A general anisotropic material", ""]
        out += _table(["Section", "general over turned plies", *motions],
                      [[k, f"{v['difference']:.0e}", *(f"{100.0 * x:+.1f} %" for x in v["6x6"].values())]
                       for k, v in results["R7"].items()])
    return "\n".join(out).rstrip() + "\n"


def main() -> None:
    ap = argparse.ArgumentParser(description=(__doc__ or "").split("\n")[0])
    ap.add_argument("cases", nargs="*", help="R1 to R7 (default: all, and store the results)")
    ap.add_argument("--read", type=Path, metavar="CHECKOUT", help="copy the shell's numbers from a shell-fem checkout first")
    ap.add_argument("--workers", type=int, default=None)
    a = ap.parse_args()
    if set(a.cases) - set(CASES):
        ap.error(f"cases are {', '.join(CASES)}")
    if a.read:
        REFERENCE.write_text(json.dumps(read_shell(a.read), indent=1) + "\n", encoding="utf-8")
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    results = run_cases(a.cases or list(CASES), ref, a.workers)
    text = report(results, ref)
    print(text)
    if not a.cases:
        RESULTS.write_text(json.dumps(results, indent=1) + "\n", encoding="utf-8")
        REPORT.write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
