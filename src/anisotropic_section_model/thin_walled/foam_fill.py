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
The foam ends at the face of a web, not at its middle: over the web's thickness the skin stands on the web, which
is far stiffer, and it bends most where it leaves it. So the part of a wall inside a joint does not bend round the
section (``buried_ends``), and it reads the strains of the wall at the joint's face.
The section forces' own solution, the stiffness and the mass stay those of the walls.

Public API
----------
FillStress (``PressureResponse.fill_stresses``), FilledCell, filled_cells, buried_ends, finer_walls, fill_matrix, edge_stress.
"""

from __future__ import annotations

from typing import Any, Dict, List, Mapping, NamedTuple, Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["FillStress", "FilledCell", "buried_ends", "edge_stress", "fill_matrix", "filled_cells", "finer_walls"]

Array = npt.NDArray[np.float64]
#: pieces round the edge of a cell, at least and at most about
PIECES = (160, 600)
#: two sides that turn less than this [rad] are one smooth wall, whose faces may step
SMOOTH = 0.2
#: two walls that turn by an angle of this sine or more [-], up or down from a right angle, are a joint with a body of its own
#: (45 to 135 degrees); skins that close on each other at a sharper edge are not
JOINT = float(np.sqrt(0.5))
#: a wall that ends in a much larger body turns there by what this many of its thicknesses more of it would bend:
#: that of a plate on a half plane of one isotropic material (R2.41)
ROOT = 3.0 / (2.0 * np.pi)
#: hoop bending stiffness of a wall inside a joint, over its own
STIFF = 1e4


class FilledCell(NamedTuple):
    """A closed cell with foam in it: the walls the foam touches, the corners of its edge (corner ``i`` starts wall
    ``i``), its ``E`` and ``nu`` and the length over which the most flexible of those walls bends on it."""

    walls: List[int]
    corners: Array
    E: float
    nu: float
    length: float


class FillStress(NamedTuple):
    """Stresses in the foam of one cell, at points along its edge on the walls' inner faces (``PressureResponse.fill_stresses``).

    ``position`` (n, 2) in the section plane; ``stress`` (n, 6) in the order xx, yy, zz, yz, xz, xy with ``x`` along the beam [Pa];
    ``normal`` (n, 2) out of the foam, into the wall; ``wall`` (n,) the ``wall_id`` it touches there; ``to_corner`` (n,) the distance to the
    nearer end of that side of the foam [m]."""

    position: Array
    stress: Array
    normal: Array
    wall: npt.NDArray[np.int64]
    to_corner: Array

    def traction(self) -> Tuple[Array, Array]:
        """Normal stress on the bond between foam and wall, tension positive, and the size of the shear stress in it."""
        (ny, nz), s = self.normal.T, self.stress
        ty, tz = s[:, 1] * ny + s[:, 3] * nz, s[:, 3] * ny + s[:, 2] * nz
        return ty * ny + tz * nz, np.abs(tz * ny - ty * nz)


class Buried(NamedTuple):
    """How much of a wall lies inside a joint from its start and from its end, both the whole length where all of it does, and
    how much of that does not bend round the section."""

    start: float
    end: float
    stiff_start: float
    stiff_end: float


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


def buried_ends(analysis: Any, cells: List[FilledCell]) -> Dict[int, Buried]:
    """The parts of walls that lie inside a joint at an edge of the foam, ``{wall id: Buried}``.

    A joint is a point where two walls round a filled cell turn by 45 to 135 degrees, as at the foot of a web or the corner of a box."""
    section = analysis.section
    size = {w.wall_id: section.length(w) for w in section.walls}
    meet = {p: sum(p in (w.start, w.end) for w in section.walls) for p in section.points}
    found: Dict[Tuple[int, int], List[Tuple[float, float]]] = {}    # (wall, end): what is inside from that end, and stiff
    loops = _cells(section)
    for cell in cells:
        loop = next(c for c in loops if set(cell.walls) <= {k for k, _ in c})
        way = dict(loop)
        ids = [k for k, _ in loop]
        for i, last in enumerate(cell.walls):
            run = [cell.walls[i - 1]]                             # from the wall before the corner to the one after it
            while run[-1] != last:
                run.append(ids[(ids.index(run[-1]) + 1) % len(ids)])
            t = [section.tangent(section.wall(k)) * way[k] for k in run]
            turns = [j for j in range(len(run) - 1) if abs(float(t[j] @ t[j + 1])) <= JOINT]
            if len(turns) != 1:
                continue
            j = turns[0]
            for path, side in ((run[j::-1], 1), (run[j + 1:], -1)):   # away from the joint on both sides
                near = [int(way[k] * side > 0) for k in path]         # the end of each wall towards the joint
                first = section.wall(path[0])
                z = analysis.laminates[first.laminate_id].interfaces
                bends = ROOT * float(z[-1] - z[0]) if meet[first.end if near[0] else first.start] > 2 else 0.0
                w = section.wall(path[-1])
                s = float((cell.corners[i] - section.endpoints(w)[0]) @ section.tangent(w))
                inside = [size[k] for k in path[:-1]] + [max(size[path[-1]] - s if near[-1] else s, 0.0)]
                stiff = max(sum(inside) - bends, 0.0)
                for k, end, d in zip(path, near, inside):
                    found.setdefault((k, end), []).append((d, min(stiff, d)))
                    stiff = max(stiff - d, 0.0)
                    if k != path[-1]:                             # no room for foam beside it: all inside
                        found.setdefault((k, 1 - end), []).append((d, 0.0))
    # a web has a cell on either side: where it leans they end at different heights, and it is free from the first
    least = {at: (min(d for d, _ in v), min(r for _, r in v)) for at, v in found.items()}
    out = {}
    for k in size:
        (d0, r0), (d1, r1) = least.get((k, 0), (0.0, 0.0)), least.get((k, 1), (0.0, 0.0))
        if max(d0, d1) > 1e-9 * size[k]:
            out[k] = Buried(d0, d1, r0, r1)
    return out


def finer_walls(analysis: Any, cells: List[FilledCell], buried: Mapping[int, Buried]) -> Any:
    """``analysis`` with the walls round the foam in elements no longer than they bend over on it, and with
    ends of elements at the faces of the joints (``buried_ends``)."""
    section = analysis.section
    size: Dict[int, float] = {}
    for cell in cells:
        for k in cell.walls:
            size[k] = min(size.get(k, np.inf), 1.25 * cell.length)
    breaks = {}
    for k, old in analysis._breaks.items():
        old = np.asarray(old, dtype=np.float64)
        if k not in size and k not in buried:
            breaks[k] = old
            continue
        b, full = buried.get(k, Buried(0.0, 0.0, 0.0, 0.0)), float(old[-1])
        stiff = [s for s, r in ((b.stiff_start, b.stiff_start), (full - b.stiff_end, b.stiff_end)) if r > 0.0]
        lo, hi = b.start, full - b.end
        parts = []
        if hi > lo:
            near = 1e-2 * (hi - lo)                               # the elements there were keep their ends, but for a sliver
            ends = [lo, *old[(old > lo + near) & (old < hi - near)], hi]
            parts = [np.linspace(p, q, max(int(np.ceil((q - p) / size.get(k, np.inf))), 1) + 1) for p, q in zip(ends, ends[1:])]
        at = np.unique(np.concatenate([[0.0], stiff, *parts, [full]]))
        breaks[k] = at[np.concatenate([[True], np.diff(at) > 1e-9 * full])]
        breaks[k][-1] = full
    c = type(analysis)(section, analysis.laminates, hoop=analysis.hoop, n_sub=analysis.n_sub)
    c._joints_of = (breaks, {}, {})
    c._build_dofs()
    return c


def _edge_movement(analysis: Any, cell: FilledCell, x: Array, side: Array) -> Array:
    """(2m, n + 6) the movement of the foam's edge at ``x`` less its free contraction, on the section's unknowns and beam strains."""
    section, nd = analysis.section, analysis.n_law_dof
    T = np.zeros((2 * len(x), nd + 6))
    for j, p in enumerate(x):
        w = section.wall(cell.walls[side[j]])
        s = float((p - section.endpoints(w)[0]) @ section.tangent(w))
        g = analysis.point_at(w.wall_id, float(np.clip(s, 0.0, section.length(w)))).law
        r = p - g.position
        turn = -0.5 * g.Nx_local[5]                               # the wall's own turn, du_n/ds
        np.add.at(T[2 * j:2 * j + 2].T, g.dofs, (g.U_local[1:] + np.outer([-r[1], r[0]], turn)).T)
    T[:, nd:] = -_free_contraction(x, cell.nu)
    return T


def edge_stress(analysis: Any, cell: FilledCell, w: Array, psi: Array) -> FillStress:
    """The foam's stresses along its edge for the unknowns ``w`` and beam strains ``psi`` of the section: the forces that hold the edge
    give the stress on it, and the stretch along it the stress beside that (R2.42)."""
    A, B, side = _pieces(cell.corners, cell.length)
    x, L = 0.5 * (A + B), np.linalg.norm(B - A, axis=1)
    t = (B - A) / L[:, None]
    n = np.column_stack([t[:, 1], -t[:, 0]])
    u = _edge_movement(analysis, cell, x, side) @ np.concatenate([w, psi])
    f = (_edge_stiffness(A, B, cell.E, cell.nu) @ u).reshape(-1, 2) / L[:, None]
    nn, nt = np.sum(f * n, axis=1), np.sum(f * t, axis=1)
    stretch, corner = np.zeros(len(x)), np.zeros(len(x))
    for k in np.unique(side):
        i = np.flatnonzero(side == k)
        at = (x[i] - A[i[0]]) @ t[i[0]]
        stretch[i] = np.gradient(u.reshape(-1, 2)[i] @ t[i[0]], at)
        corner[i] = np.minimum(at, float((B[i[-1]] - A[i[0]]) @ t[i[0]]) - at)
    nu = cell.nu
    tt = cell.E / (1.0 - nu**2) * stretch + nu / (1.0 - nu) * nn
    s = np.zeros((len(x), 6))
    s[:, 0] = nu * (nn + tt) + cell.E * (psi[0] + x[:, 1] * psi[1] - x[:, 0] * psi[2])
    s[:, 1] = nn * n[:, 0]**2 + tt * t[:, 0]**2 + 2.0 * nt * n[:, 0] * t[:, 0]
    s[:, 2] = nn * n[:, 1]**2 + tt * t[:, 1]**2 + 2.0 * nt * n[:, 1] * t[:, 1]
    s[:, 3] = nn * n[:, 0] * n[:, 1] + tt * t[:, 0] * t[:, 1] + nt * (n[:, 0] * t[:, 1] + n[:, 1] * t[:, 0])
    return FillStress(x, s, n, np.array([cell.walls[k] for k in side], dtype=np.int64), corner)


def fill_matrix(analysis: Any, cells: List[FilledCell], buried: Mapping[int, Buried]) -> Array:
    """What the foam, and the joints at its edge, add to the section's matrix, on its unknowns and beam strains ``(n + 6, n + 6)``."""
    section, nd = analysis.section, analysis.n_law_dof
    out = np.zeros((nd + 6, nd + 6))
    for g in (p.law for p in analysis._law_points):
        if g.wall_id in buried:
            w = section.wall(g.wall_id)
            s = float((g.position - section.endpoints(w)[0]) @ section.tangent(w))
            if s < buried[g.wall_id].stiff_start or s > section.length(w) - buried[g.wall_id].stiff_end:
                bend = g.B_local[4]
                np.add.at(out, np.ix_(g.dofs, g.dofs), g.weight * STIFF * g.K[4, 4] * np.outer(bend, bend))
    for cell in cells:
        A, B, side = _pieces(cell.corners, cell.length)
        T = _edge_movement(analysis, cell, 0.5 * (A + B), side)
        used = np.flatnonzero(np.any(T, axis=0))
        out[np.ix_(used, used)] += T[:, used].T @ _edge_stiffness(A, B, cell.E, cell.nu) @ T[:, used]
    return out
