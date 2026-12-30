# anisotropic_section_model/thin_walled/foam_fill.py
"""Foam in the cells of a thin-walled section, as an elastic bed for its walls under pressure.

A foam fill holds the walls of a cell apart, so a fluid pressure goes through it from one side to the other and
hardly bends them. Here each filled cell is an isotropic body in the section plane, bonded to the inner faces of
the walls round it. Its boundary integral equation gives the forces ``t`` that hold its edge in a movement ``u``
(R2 section 3.22)::

    G t = H u,      S = int u^T t ds = u^T L G^-1 H u

with one constant value on each short piece of the edge, integrated exactly, so the foam needs no mesh. The edge
moves with the walls, ``u = T w``, less the foam's own free contraction under the beam's axial strain, and
``T^T S T`` joins the section's matrix.

A wall on foam bends over a length of about ``(2 D / E)^(1/3)``, with ``D`` its hoop bending stiffness and ``E`` the
foam's modulus, which one element for each wall cannot follow: ``finer_walls`` splits the walls round the foam.
The section forces' own solution, the stiffness and the mass stay those of the walls.

Public API
----------
FilledCell, filled_cells, finer_walls, fill_matrix.
"""

from __future__ import annotations

from typing import Any, Dict, List, Mapping, NamedTuple, Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["FilledCell", "fill_matrix", "filled_cells", "finer_walls"]

Array = npt.NDArray[np.float64]
#: pieces round the edge of a cell, at least and at most about
PIECES = (160, 600)
#: two sides that turn less than this [rad] are one smooth wall, whose faces may step
SMOOTH = 0.2


class FilledCell(NamedTuple):
    """A closed cell with foam in it: the walls the foam touches, the corners of its edge (corner ``i`` starts wall
    ``i``), its ``E`` and ``nu`` and the length over which the most flexible of those walls bends on it."""

    walls: List[int]
    corners: Array
    E: float
    nu: float
    length: float


def _isotropic(material: Any) -> Tuple[float, float]:
    """``(E, nu)`` of an isotropic material (``solid.SolidMaterial`` or a laminate-constitutive-model card)."""
    m = getattr(material, "elastic", material)
    try:
        E, G, nu = [m.E1, m.E2, m.E3], [m.G12, m.G13, m.G23], [m.v12, m.v13, m.v23]
    except AttributeError:
        raise TypeError(f"the fill must be a solid.SolidMaterial or a material card, got {type(material).__name__}") from None
    if not (np.allclose(E, E[0], rtol=1e-6) and np.allclose(nu, nu[0], rtol=1e-6)
            and np.allclose(G, E[0] / 2.0 / (1.0 + nu[0]), rtol=1e-6)):
        raise ValueError("the fill of a cell under pressure must be isotropic")
    return float(E[0]), float(nu[0])


def _cells(section: Any) -> List[List[Tuple[int, int]]]:
    """The walls round each closed cell, ``(wall id, direction)`` with the cell on the left."""
    out: dict = {p: [] for p in section.points}
    for w in section.walls:
        t = section.tangent(w)
        out[w.start].append((float(np.arctan2(t[1], t[0])), w.wall_id, 1, w.end))
        out[w.end].append((float(np.arctan2(-t[1], -t[0])), w.wall_id, -1, w.start))
    after = {}
    for legs in out.values():
        legs.sort()
        for i, leg in enumerate(legs):
            after[(leg[1], -leg[2])] = (legs[i - 1][1], legs[i - 1][2], legs[i - 1][3])
    cells, seen = [], set()
    for start in list(after):
        loop, at = [], start
        while at not in seen:
            seen.add(at)
            loop.append(at)
            at = after[at][:2]
        if loop:
            P = np.array([section.endpoints(section.wall(k))[0 if way > 0 else 1] for k, way in loop])
            if _area(P) > 0.0:
                cells.append(loop)
    return cells


def _area(P: Array) -> float:
    Q = np.roll(P, -1, axis=0)
    return 0.5 * float(np.sum(P[:, 0] * Q[:, 1] - Q[:, 0] * P[:, 1]))


def _inside(P: Array, at: Array) -> bool:
    a, b = P - at, np.roll(P, -1, axis=0) - at
    turn = np.arctan2(a[:, 0] * b[:, 1] - a[:, 1] * b[:, 0], np.sum(a * b, axis=1))
    return bool(abs(np.sum(turn)) > np.pi)


def _edge(analysis: Any, loop: List[Tuple[int, int]]) -> Tuple[List[int], Array]:
    """The walls that touch the fill of a cell and the corners of its edge, on the walls' inner faces.

    ``corners[i]`` starts wall ``i``. A wall whose piece of the edge would turn back, as in a sharp trailing edge
    that the skins fill on their own, does not touch it."""
    sec = analysis.section
    sides = []
    for k, way in loop:
        w = sec.wall(k)
        a, b = sec.endpoints(w)
        n = sec.normal(w) * way                                   # into the cell
        z = analysis.laminates[w.laminate_id].interfaces
        d = float(z[-1]) if way > 0 else -float(z[0])
        a, b = (a, b) if way > 0 else (b, a)
        sides.append((k, a + d * n, b + d * n))
    while len(sides) > 2:
        corners = []
        for (_, a0, b0), (_, a1, b1) in zip(sides[-1:] + sides[:-1], sides):
            t0, t1 = (b0 - a0) / np.linalg.norm(b0 - a0), (b1 - a1) / np.linalg.norm(b1 - a1)
            cross = float(t0[0] * t1[1] - t0[1] * t1[0])
            if abs(cross) < np.sin(SMOOTH) and t0 @ t1 > 0.0:     # one smooth wall: half a step each
                corners.append(0.5 * (b0 + a1))
            else:
                r = a1 - a0
                corners.append(a0 + t0 * float(r[0] * t1[1] - r[1] * t1[0]) / (cross or 1e-300))
        C = np.array(corners)
        length = [float((C[(i + 1) % len(C)] - C[i]) @ (b - a)) / float(np.linalg.norm(b - a))
                  for i, (_, a, b) in enumerate(sides)]
        worst = int(np.argmin(length))
        if length[worst] > 0.0:
            return [s[0] for s in sides], C
        sides.pop(worst)
    return [], np.empty((0, 2))


def _pieces(corners: Array, length: float = np.inf) -> Tuple[Array, Array, Array]:
    """Ends of the edge's pieces and the side each is on: shorter towards the ends of each side
    and well within the walls' bending ``length``."""
    after = np.roll(corners, -1, axis=0)
    lengths = np.linalg.norm(after - corners, axis=1)
    total = float(lengths.sum())
    pieces = min(max(float(PIECES[0]), 3.0 * total / length), float(PIECES[1]))
    A, B, side = [], [], []
    for i, (a, b) in enumerate(zip(corners, after)):
        n = int(np.ceil(pieces * lengths[i] / total))
        n = max(n, 2)
        x = 0.5 * (1.0 - np.cos(np.pi * np.arange(n + 1) / n))
        A.append(a + np.outer(x[:-1], b - a))
        B.append(a + np.outer(x[1:], b - a))
        side += [i] * n
    return np.vstack(A), np.vstack(B), np.array(side)


def _edge_stiffness(A: Array, B: Array, E: float, nu: float) -> Array:
    """``S`` (2m, 2m) of a body in plane strain, on the movements ``(u_y, u_z)`` of its edge's pieces."""
    m = len(A)
    size = 4.0 * float(np.max(np.ptp(A, axis=0)))                 # G has no inverse at one size of the body: stay below it
    A, B = A / size, B / size
    L = np.linalg.norm(B - A, axis=1)
    t = (B - A) / L[:, None]
    n = np.column_stack([t[:, 1], -t[:, 0]])                      # out of the body, which is on the left
    x = 0.5 * (A + B)
    mu = E / 2.0 / (1.0 + nu)
    # each piece j seen from the middle of piece i, in the axes (t, n) of j
    r = A[None] - x[:, None]
    e = np.einsum("ijk,jk->ij", r, n)
    np.fill_diagonal(e, 0.0)
    x0 = np.einsum("ijk,jk->ij", r, t)
    x1 = x0 + L[None]
    tiny = 1e-300
    ln0, ln1 = 0.5 * np.log(x0**2 + e**2 + tiny), 0.5 * np.log(x1**2 + e**2 + tiny)
    angle = np.arctan2(e * L[None], x0 * x1 + e**2)               # int e / r^2
    np.fill_diagonal(angle, 0.0)
    log = x1 * ln1 - x0 * ln0 - L[None] + e * angle               # int ln r
    tn = e * (ln1 - ln0)                                          # int r_t r_n / r^2
    g = 1.0 / (8.0 * np.pi * mu * (1.0 - nu))
    Gl = np.zeros((m, m, 2, 2))
    Gl[..., 0, 0] = g * (-(3.0 - 4.0 * nu) * log + L[None] - e * angle)
    Gl[..., 1, 1] = g * (-(3.0 - 4.0 * nu) * log + e * angle)
    Gl[..., 0, 1] = Gl[..., 1, 0] = g * tn
    q0, q1 = x0**2 + e**2 + tiny, x1**2 + e**2 + tiny
    half = 0.5 * e * (x1 / q1 - x0 / q0)
    h = -1.0 / (4.0 * np.pi * (1.0 - nu))
    k = 1.0 - 2.0 * nu
    cross = -(e**2) * (1.0 / q1 - 1.0 / q0)                       # 2 int r_t e^2 / r^4
    Hl = np.zeros((m, m, 2, 2))
    Hl[..., 0, 0] = h * (k * angle + angle - 2.0 * half)
    Hl[..., 1, 1] = h * (k * angle + angle + 2.0 * half)
    Hl[..., 0, 1] = h * (cross - k * (ln1 - ln0))
    Hl[..., 1, 0] = h * (cross + k * (ln1 - ln0))
    V = np.stack([t, n], axis=2)                                  # columns t and n
    G = np.einsum("jab,ijbc,jdc->iajd", V, Gl, V).reshape(2 * m, 2 * m)
    H4 = np.einsum("jab,ijbc,jdc->iajd", V, Hl, V)
    H4[np.arange(m), :, np.arange(m), :] = 0.0
    H4[np.arange(m), :, np.arange(m), :] = -H4.sum(axis=2)        # the body moved as a whole needs no force
    S = np.repeat(L, 2)[:, None] * np.linalg.solve(G, H4.reshape(2 * m, 2 * m))
    # nor does a small turn, which constant pieces only meet nearly
    R = np.zeros((2 * m, 3))
    R[::2, 0] = R[1::2, 1] = 1.0
    c = x - x.mean(axis=0)
    R[::2, 2], R[1::2, 2] = -c[:, 1], c[:, 0]
    free = np.eye(2 * m) - R @ np.linalg.solve(R.T @ (np.repeat(L, 2)[:, None] * R), R.T * np.repeat(L, 2)[None])
    return np.asarray(free.T @ (0.5 * (S + S.T)) @ free, dtype=np.float64)


def _free_contraction(x: Array, nu: float) -> Array:
    """(2m, 6) the movement of foam points ``x`` in the section plane when it stretches freely with the beam
    strains (order ``STRAINS``)."""
    y, z = x.T
    out = np.zeros((2 * len(x), 6))
    out[::2, 0], out[1::2, 0] = -nu * y, -nu * z
    out[::2, 1], out[1::2, 1] = -nu * y * z, 0.5 * nu * (y**2 - z**2)
    out[::2, 2], out[1::2, 2] = 0.5 * nu * (y**2 - z**2), nu * y * z
    return out


def filled_cells(analysis: Any, fill: Any) -> List[FilledCell]:
    """The cells that ``fill`` puts foam in: one isotropic material for every closed cell, or
    ``{(y, z): material}`` with a point inside each filled cell."""
    section = analysis.section
    cells = _cells(section)
    if not cells:
        raise ValueError(f"section {section.section_id} has no closed cell to fill")
    filled: Dict[int, Any] = {}
    if isinstance(fill, Mapping):
        outlines = [np.array([section.endpoints(section.wall(k))[0 if way > 0 else 1] for k, way in c]) for c in cells]
        for at, material in fill.items():
            hit = [i for i, P in enumerate(outlines) if _inside(P, np.asarray(at, dtype=np.float64))]
            if not hit:
                raise ValueError(f"the fill's point {at} is in no closed cell")
            if hit[0] in filled:
                raise ValueError(f"the cell round {at} is given two fills")
            filled[hit[0]] = material
    else:
        filled = {i: fill for i in range(len(cells))}
    out = []
    for i, material in filled.items():
        E, nu = _isotropic(material)
        walls, corners = _edge(analysis, cells[i])
        if walls:                                                 # else the walls leave no room for foam
            D = min(1.0 / float(np.linalg.inv(analysis.laminates[section.wall(k).laminate_id].ABD())[4, 4]) for k in walls)
            out.append(FilledCell(walls, corners, E, nu, float((2.0 * D / E) ** (1.0 / 3.0))))
    return out


def finer_walls(analysis: Any, cells: List[FilledCell]) -> Any:
    """``analysis`` with the walls round the foam in elements no longer than they bend over on it."""
    section = analysis.section
    breaks = {k: np.asarray(v) for k, v in analysis._breaks.items()}
    for cell in cells:
        for k in cell.walls:
            size = section.length(section.wall(k))
            n = int(np.ceil(size / (1.25 * cell.length)))
            if n > len(breaks[k]) - 1:
                breaks[k] = np.linspace(0.0, size, n + 1)
    c = type(analysis)(section, analysis.laminates, hoop=analysis.hoop, n_sub=analysis.n_sub)
    c._joints_of = (breaks, {}, {})
    c._build_dofs()
    return c


def fill_matrix(analysis: Any, cells: List[FilledCell]) -> Array:
    """What the foam adds to the section's matrix, on its unknowns and beam strains ``(n + 6, n + 6)``."""
    section, nd = analysis.section, analysis.n_law_dof
    out = np.zeros((nd + 6, nd + 6))
    for cell in cells:
        A, B, side = _pieces(cell.corners, cell.length)
        x = 0.5 * (A + B)
        T = np.zeros((2 * len(x), nd + 6))
        for j, p in enumerate(x):
            w = section.wall(cell.walls[side[j]])
            s = float((p - section.endpoints(w)[0]) @ section.tangent(w))
            g = analysis.point_at(w.wall_id, float(np.clip(s, 0.0, section.length(w)))).law
            r = p - g.position
            turn = -0.5 * g.Nx_local[5]                           # the wall's own turn, du_n/ds
            np.add.at(T[2 * j:2 * j + 2].T, g.dofs, (g.U_local[1:] + np.outer([-r[1], r[0]], turn)).T)
        T[:, nd:] = -_free_contraction(x, cell.nu)
        used = np.flatnonzero(np.any(T, axis=0))
        out[np.ix_(used, used)] += T[:, used].T @ _edge_stiffness(A, B, cell.E, cell.nu) @ T[:, used]
    return out
