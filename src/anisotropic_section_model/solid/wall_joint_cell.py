# anisotropic_section_model/solid/wall_joint_cell.py
"""The law of a sharp corner or a joint of three walls, from a small section solved twice.

A wall's normals turn along the beam near its ends, over the length ``sqrt(D_66 / S_x)`` with ``S_x``
its transverse shear stiffness. In a solid laminate that is within a thickness, but a sandwich's core is soft and
the length is several thicknesses. The walls hold that turning themselves, so a law that has it too counts it
twice. So the joint is solved under the same forces as a 2D section and as shear-deformable walls
that keep their angles, and the law is the difference of the two compliances (R2 section 3.13). It does not
depend on how long the walls of the small section are.

See Also
--------
docs/r/R2_coupled_thin_walled.md, section 3.13
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.solid.wall_corner import FREE, Array, CellWall, JointLaw, WallPly, _abd, _to_wall
from anisotropic_section_model.solid.wall_mesh import WallMesh

__all__ = ["bonds_only", "matched_law", "wall_cell"]

#: a fine cell's walls are first cut this many thicknesses of the thickest from the joint, outside the foot of a
#: wall that stands on another, and in so many places in all. The number does not depend on the walls'
#: lengths, so that the law changes smoothly with them along a tapered beam
_FIRST_CUT, _N_CUTS = 1.5, 7
#: how often a joint's solution is corrected by what is left of its equations
_REFINED = 2
_GAUSS = np.polynomial.legendre.leggauss(3)


def bonds_only(plies: Sequence[Sequence[WallPly]], through: Optional[Tuple[int, int, float]] = None) -> JointLaw:
    """The law of a joint of walls of ``plies`` that keeps its angles and does not slip: its walls' normals are bonded, and no more."""
    n = len(plies)
    none, zero = np.zeros((n - 1, n - 1)), np.zeros(n - 1)
    free = tuple(np.zeros((n - 1, len(p), 4)) for p in plies)
    return JointLaw(zero, none, none, np.zeros((n - 1, n)), free, none, through, zero, zero, zero, free, False)


@dataclass
class _HeldWalls(WallMesh):
    """Walls whose joints keep their angles while each normal follows the walls it is bonded to: what is
    there without any law."""

    _bonds_only = True

    def _joint_law(self, ends) -> JointLaw:
        return bonds_only([()] * len(ends), self._runs_through(self._angles(ends)))

    _corner_law = _joint_law


def wall_cell(walls: Sequence[CellWall], laminates, inward: Sequence[bool], cuts: Sequence[Sequence[float]],
              faces: bool, elements_along: int, order: int = 4) -> WallMesh:
    """The joint of ``walls`` that leave the origin as shear-deformable walls: wall ``k`` is cut at the distances ``cuts[k]``
    from it and ends at the last. The joint keeps its angles. The plies have the stiffness of those of ``walls``."""
    from anisotropic_section_model.solid.wall_joints import _ply_materials
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall

    points = {1: (0.0, 0.0)}
    drawn: List[MidlineWall] = []
    for k, (wall, into, at) in enumerate(zip(walls, inward, cuts)):
        ids = [1]
        for x in at:
            points[len(points) + 1] = (x * float(np.cos(wall.out)), x * float(np.sin(wall.out)))
            ids.append(len(points))
        drawn += [MidlineWall(len(drawn) + i + 1, *((b, a) if into else (a, b)), k + 1) for i, (a, b) in enumerate(zip(ids, ids[1:]))]
    mesh = _HeldWalls.from_thin_walled(MidlineGeometry(points, drawn), {k + 1: lam for k, lam in enumerate(laminates)},
                                       elements_along=elements_along, order=order, corners="straining",
                                       junctions="faces" if faces else "points")
    return mesh._with(tilt=None, **_ply_materials(mesh, walls, inward))


def _states(walls: Sequence[CellWall], ends: Sequence[float]) -> List[List[Tuple[Array, float, Optional[Tuple[int, int]]]]]:
    """Per load, for each wall the strains ``(xx, ss, xs, kappa_xx, kappa_ss, kappa_xs)`` of its mid-plane at its far end, the
    force ``Q_s`` there and the ply (with the place of its ``FREE`` strain) that strains freely. No normal turns along the
    beam there (``kappa_xs = 0``), so the forces on the ends are those of a long wall.

    The loads: a strain along the beam; a shear flow in through the first wall and out through each of the
    others; a moment that turns each of the others against the first; a force along either axis out of each of the
    others and back through the first, with no moment about the joint; and each free strain of each ply; and a twist rate of
    the beam about the joint."""
    n = len(walls)
    plan: List[List[Tuple[Array, float, Optional[Tuple[int, int]]]]] = []
    held, free = [0, 3, 5], [1, 2, 4]
    ABD, middle = [], []
    for w in walls:
        mid = 0.5 * sum(w.faces)
        middle.append(mid)
        ABD.append(_abd([WallPly(p.stiffness, p.low - mid, p.high - mid) for p in w.plies]))

    def state(k: int, exx: float = 0.0, forces: Sequence[float] = (0.0, 0.0, 0.0), extra: Optional[Array] = None,
              twist: float = 0.0) -> Array:
        e = np.zeros(6)
        e[0], e[5] = exx, -2.0 * twist
        load = np.asarray(forces, dtype=np.float64) - ABD[k][np.ix_(free, held)] @ e[held]
        e[free] = np.linalg.solve(ABD[k][np.ix_(free, free)], load if extra is None else load + extra[free])
        return e

    plan.append([(state(k, 1.0), 0.0, None) for k in range(n)])
    share = np.vstack([-np.ones(n - 1), np.eye(n - 1)])
    for i in range(n - 1):
        plan.append([(state(k, forces=(0.0, share[k, i], 0.0)), 0.0, None) for k in range(n)])
    for i in range(n - 1):
        plan.append([(state(k, forces=(0.0, 0.0, -share[k, i])), 0.0, None) for k in range(n)])
    for i in range(n - 1):
        for axis in np.eye(2):
            load: List[Tuple[Array, float, Optional[Tuple[int, int]]]] = []
            for k, w in enumerate(walls):
                t = np.array([np.cos(w.out), np.sin(w.out)])
                normal, force = np.array([-t[1], t[0]]), share[k, i] * axis
                at = ends[k] * t + middle[k] * normal
                load.append((state(k, forces=(float(force @ t), 0.0, float(at[0] * force[1] - at[1] * force[0]))), float(force @ normal), None))
            plan.append(load)
    for j, w in enumerate(walls):
        for i, p in enumerate(w.plies):
            Q = p.plane[0]
            lo, hi = p.low - middle[j], p.high - middle[j]
            pull = np.vstack([(hi - lo) * Q, 0.5 * (hi * hi - lo * lo) * Q])
            for c, column in enumerate((pull[:, 0], pull[:, 1], np.zeros(6), pull[:, 2])):
                plan.append([(state(k, extra=column) if k == j else np.zeros(6), 0.0, (i, c) if k == j else None) for k in range(n)])
    plan.append([(state(k, twist=1.0), 0.0, None) for k in range(n)])
    return plan


def _strain_maps(an) -> Tuple[sp.csr_matrix, sp.csr_matrix]:
    """``(S, F)`` with the strains ``S x`` at the points of the strain energy, and ``F`` such that ``F^T S`` is the stiffness."""
    points = an._energy_points
    rows = np.concatenate([np.repeat(6 * i + np.arange(6), p.dofs.size) for i, p in enumerate(points)])
    columns = np.concatenate([np.tile(p.dofs, 6) for p in points])
    strains, stresses = (sp.csr_matrix((np.concatenate(values), (rows, columns)), shape=(6 * len(points), an.n_full)) @ an.T
                         for values in ([p.B.ravel() for p in points], [(p.weight * p.C @ p.B).ravel() for p in points]))
    return strains, stresses


def _compliance(mesh, walls: Sequence[CellWall], ends: Sequence[float]) -> Array:
    """``(n_loads, n_loads)``: the work of the end forces of each load of ``_states`` on the displacements of each
    other. ``mesh`` is the joint as a 2D section or as walls; its walls are numbered from 1 and wall ``k``
    ends ``ends[k]`` from the joint."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    an = SolidSectionAnalysis(mesh)
    X, plan, on_walls = mesh.nodes, _states(walls, ends), isinstance(mesh, WallMesh)
    work = np.zeros((an.n_full, len(plan)))
    for k, (wall, leg) in enumerate(zip(walls, ends)):
        t = np.array([np.cos(wall.out), np.sin(wall.out)])
        normal = np.array([-t[1], t[0]])
        s, z = X @ t, X @ normal
        lo, hi = wall.faces
        middle, small = 0.5 * (lo + hi), 1e-7 * leg

        def traction(p: WallPly, i: int, height: float) -> Array:
            """The end's stresses along ``x``, ``s`` and ``n`` under each load, (3, n_loads)."""
            out = np.zeros((3, len(plan)))
            for c, load in enumerate(plan):
                e, force, own = load[k]
                strain = e[:3] + (height - middle) * e[3:]
                if own is not None and own[0] == i and own[1] != 2:
                    strain = strain - np.eye(3)[(0, 1, 2, 2)[own[1]]]
                stress = p.plane[0] @ strain
                out[:, c] = stress[2], stress[1], force / (hi - lo)
            return out

        axes = np.array([[1.0, 0.0, 0.0], [0.0, *t], [0.0, *normal]])
        if on_walls:
            at = np.flatnonzero((np.abs(s[0::2] - leg) < small) & (np.abs(z[0::2]) < small))
            row = 2 * int(at[0])
            up = float(np.sign(X[row + 1] @ normal))
            for i, p in enumerate(wall.plies):
                for x, w in zip(*_GAUSS):
                    height = 0.5 * (p.low + p.high) + 0.5 * (p.high - p.low) * x
                    force = 0.5 * (p.high - p.low) * w * axes.T @ traction(p, i, height)
                    work[3 * row:3 * row + 3] += force
                    work[3 * row + 3:3 * row + 6] += up * height * force
            continue
        idx = np.flatnonzero((np.abs(s - leg) < small) & (z > lo - small) & (z < hi + small))
        idx = idx[np.argsort(z[idx])]
        for first in range(0, idx.size - 2, 2):               # the 3-node edges of the elements at the end
            edge = idx[first:first + 3]
            a, b = z[edge[0]], z[edge[2]]
            i, p = next((i, p) for i, p in enumerate(wall.plies) if p.low - small <= 0.5 * (a + b) <= p.high + small)
            for x, w in zip(*_GAUSS):
                N = np.array([0.5 * x * (x - 1.0), 1.0 - x * x, 0.5 * x * (x + 1.0)])
                force = 0.5 * (b - a) * w * axes.T @ traction(p, i, 0.5 * (a + b) + 0.5 * (b - a) * x)
                for node, share in zip(edge, N):
                    work[3 * node:3 * node + 3] += share * force

    K, R = an._matrices["E"], an._matrices["R"]
    inside = work.copy()                                      # and what the free strains do inside the walls
    at_wall = 1 + 4 * (len(walls) - 1) + 4 * np.concatenate([[0], np.cumsum([len(w.plies) for w in walls])])
    for point in an._points:
        k, ply = mesh.plies[point.element][0] - 1, mesh.plies[point.element][1]
        strain = np.linalg.inv(_to_wall(float(np.degrees(walls[k].out))))[:, FREE]
        at_ply = int(at_wall[k]) + 4 * ply
        inside[point.dofs, at_ply:at_ply + 4] += point.weight * (point.B.T @ (point.C @ strain))
    rhs = an.T.T @ inside
    rhs[:, 0] -= np.asarray(R[:, 0]).ravel()
    rhs[:, -1] -= np.asarray(R[:, 5]).ravel()
    rigid = np.zeros((an.n_full, 4))
    moves = np.asarray(mesh.translation) if on_walls else np.ones(X.shape[0])
    for c in range(3):
        rigid[c::3, c] = moves
    rigid[1::3, 3], rigid[2::3, 3] = -X[:, 1], X[:, 0]
    N = an.node_map.restrict(rigid)
    N = N / np.linalg.norm(N, axis=0)
    size = float(np.abs(K).max())
    A = sp.bmat([[K / size, sp.csr_matrix(N)], [sp.csr_matrix(N.T), None]], format="csc")
    lu, forces, (strains, stresses) = spla.splu(A), rhs / size, _strain_maps(an)
    found = np.zeros((A.shape[0], rhs.shape[1]))
    n = K.shape[0]
    # Laws are small differences of these. The entries of K are up to 1e13 times what bends a long wall, and round-off in them would
    # stay however often the solution is corrected by K, so what is left of the equations is taken from the strains (D6 SM-051)
    for _ in range(1 + _REFINED):
        found += lu.solve(np.vstack([forces - stresses.T @ (strains @ found[:n]) / size - N @ found[n:], -N.T @ found[:n]]))
    g = an.T @ found[:n]
    return np.asarray(work.T @ g, dtype=np.float64)


def matched_law(leg: float, walls: Sequence[CellWall], laminates, inward: Sequence[bool], pieces: Sequence[Sequence[float]],
                faces: bool, order: int, through: Optional[Tuple[int, int, float]], known: Dict[Any, Any]) -> JointLaw:
    """The law of the joint of ``walls``: what it gives more as a 2D section than as walls that keep their angles there
    (R2 (R2.24e)), both with walls ``leg`` long. Where the 2D section does not mesh without ties the joint keeps its angles and
    the law has only what a coarse mesh of walls misses (``JointLaw.solid``).

    The section's own elements may be too long to follow the normals near the joint. ``pieces`` are the lengths of
    those along each wall, from the joint on, and the law gets what they miss: the compliance of the walls
    on a fine mesh less that on these elements. ``known`` keeps the part that is the same for joints that differ in
    ``pieces`` only."""
    from anisotropic_section_model.solid.wall_joints import _joint_mesh

    n, tall = len(walls), max(w.faces[1] - w.faces[0] for w in walls)

    def on_walls(ends: Sequence[float], cuts: Sequence[Sequence[float]], along: int, degree: int) -> Array:
        return _compliance(wall_cell(walls, laminates, inward, cuts, faces, along, degree), walls, ends)

    def fine(ends: Sequence[float]) -> Array:
        near = _FIRST_CUT * tall
        cuts = [[*(near * (end / near) ** np.linspace(0.0, 1.0, _N_CUTS)[:-1] if end > 1.3 * near else ()), end] for end in ends]
        return on_walls(ends, cuts, 2, 4)

    own = [np.cumsum(p) for p in pieces]
    # a wall that starts away from the joint has its first element from there on
    own = [cuts + w.start for cuts, w in zip(own, walls)]
    ends = [float(cuts[-1]) for cuts in own]
    key = ("cell", leg, faces, tuple(inward), *((w.out, w.start, *(p.key() for p in w.plies)) for w in walls))
    if key not in known:
        mesh = _joint_mesh(walls, inward, leg, laminates)
        known[key] = None if mesh is None else _compliance(mesh, walls, [leg] * n) - fine([leg] * n)
    solid = known[key]
    more = (0.0 if solid is None else solid) + fine(ends) - on_walls(ends, [[float(x) for x in cuts] for cuts in own], 1, order)
    flows, moments, pulls = slice(1, n), slice(n, 2 * n - 1), slice(2 * n - 1, 4 * n - 3)
    if solid is None:                                         # the walls keep their angles
        more[moments], more[:, moments] = 0.0, 0.0
    share = np.vstack([-np.ones(n - 1), np.eye(n - 1)])
    along = np.array([[np.cos(w.out), np.sin(w.out)] for w in walls])
    hoop = (share[:, :, None] * along[:, None, :]).reshape(n, -1)
    # every wall counts alike in the fit, whichever is the first
    length, Q = np.linalg.eigh(np.eye(n - 1) + 1.0)
    even = np.kron(Q / np.sqrt(length), np.eye(2))
    slips = more[flows, pulls] @ even @ np.linalg.pinv(hoop @ even)
    cuts = np.cumsum([4 * len(w.plies) for w in walls])[:-1]
    free, free_slips = (tuple(part.reshape(n - 1, -1, 4) for part in np.split(more[rows, 4 * n - 3:-1], cuts, axis=1))
                        for rows in (moments, flows))
    return JointLaw(more[moments, 0], more[moments, flows], more[moments, moments], slips, free, more[flows, flows], through,
                    more[flows, 0], more[moments, -1], more[flows, -1], free_slips, solid is not None)
