# anisotropic_section_model/solid/wall_corner.py
"""How the corner between two thin walls changes its angle as the walls strain.

A wall that turns by an angle ``a`` is ``zeta a`` shorter on the inside of the turn than on
the outside. When its plies strain by ``eps_ss`` along the wall and ``eps_nn`` through it, the
turn changes with them: by ``a (eps_ss - eps_nn)`` when both are uniform. The kink
``phi`` of the walls at the corner, and the kink ``beta`` of their normals along the beam, are
linear in the mid-line strains ``e = (eps_xx, eps_ss, gamma_xs)``. Neither falls with
the wall thickness, so a corner that is a rigid point misses a part of the section's response
of leading order (R2 section 3.13).

``turn_map`` gives the kinks per unit angle of a gradual turn from laminate theory.
``sharp_corner`` gives them for a mitred corner, whose own stress field a small 2D problem
of the corner supplies.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

from anisotropic_section_model.solid.material import material_axes

__all__ = ["CornerLaw", "WallPly", "corner_law", "sharp_corner", "turn_free", "turn_map"]

Array = npt.NDArray[np.float64]

#: the in-plane strains ``(xx, ss, xs)`` in the order of ``VOIGT``
_PLANE = [0, 1, 5]
#: the free strains a corner takes of a ply, ``(xx, ss, nn, xs)``
FREE = [0, 1, 2, 5]
#: a wall seen from the other end, ``(x, -s, -n)``: the sign of each strain
_REVERSED = np.array([1.0, 1.0, 1.0, 1.0, -1.0, -1.0])
#: corners that turn by less than this are part of a gradual turn [rad]
SHALLOW = np.radians(30.0)


@dataclass(frozen=True)
class WallPly:
    """A ply of a wall: its 3D stiffness in wall axes ``(x, s, n)`` and its faces' heights."""

    stiffness: Array
    low: float
    high: float

    def reversed(self) -> "WallPly":
        """The same ply for a path that runs along the wall the other way."""
        return WallPly(self.stiffness * np.outer(_REVERSED, _REVERSED), -self.high, -self.low)

    @property
    def plane(self) -> Tuple[Array, Array]:
        """``(Q, d)``: the stiffness with ``sigma_nn = 0`` and ``eps_nn = d . (xx, ss, xs)``."""
        C = self.stiffness
        d = -C[2, _PLANE] / C[2, 2]
        return C[np.ix_(_PLANE, _PLANE)] + np.outer(C[_PLANE, 2], d), d


@dataclass(frozen=True)
class CornerLaw:
    """The kinks of a corner from wall A to wall B, ``(phi, beta) = 1/2 (A e_A + B e_B)`` plus the
    free strains' own (``free_A``, ``free_B``: ``(2, n_plies, 4)`` on each ply's ``FREE``
    strains), with the strains of each wall in the path's direction.

    ``normals`` is True where the walls' normals stay continuous along the beam (a gradual
    turn). In a sharp corner they are free, and what that leaves out is in the kink ``phi``.
    """

    angle: float
    A: Array
    B: Array
    normals: bool
    free_A: Array
    free_B: Array


def _abd(plies: Sequence[WallPly]) -> Array:
    out = np.zeros((6, 6))
    for p in plies:
        Q, _ = p.plane
        t, m = p.high - p.low, 0.5 * (p.high ** 2 - p.low ** 2)
        out += np.block([[t * Q, m * Q], [m * Q, (p.high ** 3 - p.low ** 3) / 3.0 * Q]])
    return out


def turn_map(plies: Sequence[WallPly]) -> Array:
    """``(2, 3)``: ``(phi, beta)`` per unit angle of a gradual turn, from ``(xx, ss, xs)``.

    At height ``zeta`` a turn ``k`` per unit length adds ``k (zeta eps_ss - w)`` to the strain
    along the wall, with ``w`` the wall's thickening up to there. The kinks are the curvatures
    that leave the laminate free of moments and of hoop force under it. ``w`` depends on the
    curvature too, so the hoop stresses of the plies do work through it: the second term.
    """
    return _turn(plies)[0]


def turn_free(plies: Sequence[WallPly]) -> Array:
    """``(2, n_plies, 4)``: ``(phi, beta)`` per unit angle of a gradual turn from the ``FREE``
    strains of each ply, the wall's mid-line strains held. A ply's free strain thickens the wall
    and changes its hoop stress, the two parts of ``turn_map``."""
    return _turn(plies)[1]


def _turn(plies: Sequence[WallPly]) -> Tuple[Array, Array]:
    x, wx = np.polynomial.legendre.leggauss(4)

    def thickening(z: float) -> Tuple[Array, Array, Array]:
        """``w(z)`` per unit mid-line strain, per unit curvature and per unit free strain."""
        w, wk, wT = np.zeros(3), np.zeros(3), np.zeros((len(plies), 4))
        for i, p in enumerate(plies):
            a, b = (max(p.low, 0.0), min(z, p.high)) if z >= 0.0 else (max(p.low, z), min(p.high, 0.0))
            if b > a:
                d = p.plane[1] * np.sign(z)
                w += d * (b - a)
                wk += d * 0.5 * (b * b - a * a)
                wT[i] += (b - a) * (np.sign(z) * np.array([0.0, 0.0, 1.0, 0.0]) - np.insert(d, 2, 0.0))
        return w, wk, wT.ravel()

    F, FT = np.zeros((6, 3)), np.zeros((6, 4 * len(plies)))
    for i, p in enumerate(plies):
        Q, _ = p.plane
        # the thickening has a kink at the reference line
        cuts = [p.low, 0.0, p.high] if p.low < 0.0 < p.high else [p.low, p.high]
        for lo, hi in zip(cuts[:-1], cuts[1:]):
            for a, g in zip(x, wx):
                z, dz = 0.5 * (lo + hi) + 0.5 * (hi - lo) * a, 0.5 * (hi - lo) * g
                w, wk, wT = thickening(z)
                stress = np.outer(Q[:, 1], z * np.array([0.0, 1.0, 0.0]) - w)
                F += dz * np.vstack([stress, z * stress])
                F -= dz * np.outer(np.concatenate([w, wk]), Q[1])
                stress = -np.outer(Q[:, 1], wT)
                FT += dz * np.vstack([stress, z * stress])
                FT[:, 4 * i:4 * i + 4] += dz * np.outer(np.concatenate([w, wk]), np.insert(Q[1], 2, 0.0))
    free = [1, 2, 4, 5]                                      # the beam holds eps_xx and kappa_xx
    s = np.linalg.solve(_abd(plies)[np.ix_(free, free)], np.hstack([F, FT])[free])
    kinks = np.vstack([s[2], -s[3]])
    return kinks[:, :3], kinks[:, 3:].reshape(2, len(plies), 4)


def _leg(plies: Sequence[WallPly]) -> Tuple[Array, Array]:
    """A long wall under a unit shear flow, under a unit strain along the beam, and under a unit
    hoop force along its mid-plane, with no other force or bending moment; then under each ``FREE`` strain of each ply,
    held along the beam: ``(mid-plane strains (3, 3 + 4 n), curvature kappa_ss (3 + 4 n,))``. Away from its ends the
    normals do not turn along the beam, so the wall does not twist."""
    middle = 0.5 * (min(p.low for p in plies) + max(p.high for p in plies))
    plies = [WallPly(p.stiffness, p.low - middle, p.high - middle) for p in plies]
    K, free = _abd(plies), [1, 2, 4]
    rhs = [np.array([0.0, 1.0, 0.0]), -K[free, 0], np.array([1.0, 0.0, 0.0])]
    for p in plies:
        Q, _ = p.plane
        load = np.vstack([(p.high - p.low) * Q, 0.5 * (p.high ** 2 - p.low ** 2) * Q])[free]
        rhs += [load[:, 0], load[:, 1], np.zeros(3), load[:, 2]]
    s = np.linalg.solve(K[np.ix_(free, free)], np.column_stack(rhs))
    held = np.zeros(s.shape[1])
    held[1] = 1.0
    return np.vstack([held, s[:2]]), s[2]


@dataclass(frozen=True)
class CellWall:
    """A wall of a 2D joint: its direction out of the joint [rad], and its plies in the mesh's
    order, as seen going out. It starts at the distance ``start`` from the joint."""

    out: float
    plies: Sequence[WallPly]
    start: float = 0.0

    @property
    def faces(self) -> Tuple[float, float]:
        return min(p.low for p in self.plies), max(p.high for p in self.plies)


def _cell(mesh, leg: float, walls: Sequence[CellWall], pull: Optional[Tuple[int, int]] = None) -> Array:
    """The turns ``(n_walls, 1 + (n_walls - 1) + 4 n_plies)`` of the walls of a 2D joint ``mesh`` at the
    joint, their own bending taken off: under a unit strain along the beam, under a unit shear
    flow in through the first wall and out through each of the others, and under each ``FREE``
    strain of each ply of each wall, with no other force. ``pull``, two walls in one line, adds a unit
    hoop force through both after the flows. The joint is at the origin and the
    walls, numbered from 1 in the mesh, are ``leg`` long."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    an = SolidSectionAnalysis(mesh)
    X, nf = mesh.nodes, an.n_full
    flow, turn, hoop = np.zeros((nf, len(walls))), np.zeros((nf, len(walls))), np.zeros((nf, 1 if pull else 0))
    for k, wall in enumerate(walls):
        t = np.array([np.cos(wall.out), np.sin(wall.out)])
        n = np.array([-t[1], t[0]])
        s, z = X @ t, X @ n
        lo, hi = wall.faces
        within = (z > lo - 1e-7 * leg) & (z < hi + 1e-7 * leg)
        # the shear flow, uniform over the end face (3-node edges)
        idx = np.flatnonzero((np.abs(s - leg) < 1e-7 * leg) & within)
        idx = idx[np.argsort(z[idx])]
        share = np.zeros(idx.size)
        for i in range(0, idx.size - 2, 2):
            share[i:i + 3] += (z[idx[i + 2]] - z[idx[i]]) * np.array([1.0, 4.0, 1.0]) / 6.0
        flow[3 * idx, k] = share / share.sum()
        if pull and k in pull:
            hoop[3 * idx + 1, 0], hoop[3 * idx + 2, 0] = t[0] * share / share.sum(), t[1] * share / share.sum()
        # the turn of the leg at its middle: the slope of u_n along it
        near = np.flatnonzero((np.abs(s - 0.5 * leg) < 0.1501 * leg) & within)  # clear of the elements' edges
        h = hi - lo
        a, q = (s[near] - 0.5 * leg) / h, (z[near] - 0.5 * (lo + hi)) / h
        fit = np.linalg.pinv(np.column_stack([a, a * a, a * q, np.ones(a.size), q, q ** 2, q ** 3, q ** 4]))[0] / h
        for c in (0, 1):
            turn[3 * near + 1 + c, k] = fit * n[c]
    K, R = an._matrices["E"], an._matrices["R"]
    rigid = np.zeros((nf, 4))
    for c in range(3):
        rigid[c::3, c] = 1.0
    rigid[1::3, 3], rigid[2::3, 3] = -X[:, 1], X[:, 0]
    N = an.node_map.restrict(rigid)
    N = N / np.linalg.norm(N, axis=0)
    size = float(np.abs(K).max())
    # one ply's free strain at a time: the work of its eigenstress on the nodes
    first = 4 * np.concatenate([[0], np.cumsum([len(w.plies) for w in walls])])
    free = np.zeros((nf, first[-1]))
    for p in an._points:
        k, ply = mesh.plies[p.element][0] - 1, mesh.plies[p.element][1]
        strain = np.linalg.inv(bond_matrix_3d(material_axes(0.0, float(np.degrees(walls[k].out)), 0.0)).T)[:, FREE]
        at = first[k] + 4 * ply
        free[p.dofs, at:at + 4] += p.weight * (p.B.T @ (p.C @ strain))
    rhs = np.column_stack([-R[:, 0], an.T.T @ (flow[:, 1:] - flow[:, :1]), an.T.T @ hoop, an.T.T @ free]) / size
    A = sp.bmat([[K / size, sp.csr_matrix(N)], [sp.csr_matrix(N.T), None]], format="csc")
    g = an.T @ spla.splu(A).solve(np.vstack([rhs, np.zeros((4, rhs.shape[1]))]))[:K.shape[0]]
    out = np.asarray(turn.T @ g, dtype=np.float64)
    for row, wall, bend in zip(out, walls, _leg_cases(walls, pull)[1]):
        row += (0.5 * leg - wall.start) * bend                # the legs' own bending (b_s = -turn)
    return out


def _leg_cases(walls: Sequence[CellWall], pull: Optional[Tuple[int, int]] = None) -> Tuple[Array, Array]:
    """Strains ``(n_walls, 3, cases)`` and curvatures ``(n_walls, cases)`` of the walls far from the
    joint, each going out, under the loads of ``_cell``."""
    flows = len(walls) - 1
    held = 1 + flows + (1 if pull else 0)
    first = held + 4 * np.concatenate([[0], np.cumsum([len(w.plies) for w in walls])])
    e, bend = np.zeros((len(walls), 3, first[-1])), np.zeros((len(walls), first[-1]))
    for k, w in enumerate(walls):
        strains, kappa = _leg(w.plies)
        share = -np.ones(flows) if k == 0 else np.eye(flows)[k - 1]
        for to, own in ((e[k], strains), (bend[k:k + 1], kappa[None, :])):
            to[:, 0] = own[:, 1]
            to[:, 1:1 + flows] = np.outer(own[:, 0], share)
            if pull and k in pull:
                to[:, 1 + flows] = own[:, 2]
            to[:, first[k]:first[k + 1]] = own[:, 3:]
    return e, bend


def sharp_corner(mesh, angle: float, leg: float, A: Sequence[WallPly], B: Sequence[WallPly]) -> CornerLaw:
    """The law of a sharp corner from the 2D ``mesh`` of the corner with legs of length ``leg``
    (``_cell``): ``sin(angle)`` times the gradual turn's map in ``eps_ss``, and the 2D
    corner's own kink under a shear flow, a strain along the beam and the plies' free strains.
    Walls 1 and 2 of the mesh are ``A`` and ``B``, whose plies are as seen along the path."""
    walls = [CellWall(np.pi, [p.reversed() for p in A]), CellWall(angle, B)]
    turns = _cell(mesh, leg, walls)
    n = 4 * len(A)
    kink = turns[1] - turns[0]
    # the path runs into the corner along wall A: its shear strains change sign
    sign = np.ones(kink.size)
    sign[2 + 3:2 + n:4] = -1.0
    strains = _leg_cases(walls)[0] * sign
    strains[0, 2] *= -1.0
    kink = kink * sign
    maps = []
    for plies in (A, B):
        G = np.vstack([np.sin(angle) * turn_map(plies)[0], np.zeros(3)])
        G[0, 2] = 0.0
        maps.append(G)
    mean = 0.5 * (strains[0] + strains[1])
    e, left = mean[:, :2], kink - 0.5 * (maps[0][0] @ strains[0] + maps[1][0] @ strains[1])
    r = np.linalg.solve(e[[0, 2]].T, left[:2])                # left = r_xx e_xx + r_xs e_xs, both loads
    for G in maps:
        G[0, [0, 2]] += r
    own = np.zeros((2, left.size - 2))
    own[0] = left[2:] - r @ mean[[0, 2], 2:]
    return CornerLaw(angle, maps[0], maps[1], False, own[:, :n].reshape(2, -1, 4), own[:, n:].reshape(2, -1, 4))


@dataclass(frozen=True)
class JointLaw:
    """The turns of the walls of a joint against its first wall: wall ``k + 1`` turns by
    ``sum_j maps[k, j] e_j`` with ``e_j`` the strains ``(xx, ss, xs)`` of wall ``j`` going out of
    the joint, plus ``sum_j free[j][k]`` on the ``FREE`` strains of its plies.

    ``through`` is the pair of walls that run on through the joint, whose normals stay
    continuous along the beam, and the angle they turn by; None if no two do."""

    maps: Array
    free: Tuple[Array, ...]
    through: Optional[Tuple[int, int, float]] = None


def joint_law(mesh, leg: float, walls: Sequence[CellWall], through: Optional[Tuple[int, int, float]]) -> JointLaw:
    """The law of a joint of three or more walls from its 2D ``mesh`` with legs of length ``leg``
    (``_cell``): the smallest numbers on ``eps_xx``, on each wall's ``gamma_xs`` and on the mean
    ``eps_ss`` of the two walls that run through that give the turns under a strain along the beam,
    under every split of a shear flow and under a pull through those two."""
    pull = through[:2] if through is not None else None
    turns = _cell(mesh, leg, walls, pull)
    strains = _leg_cases(walls, pull)[0]
    n = len(walls)
    kinks = turns[1:] - turns[:1]
    # rows: the strain along the beam, each wall's shear strain, the hoop strain; columns: the loads
    hoop = np.zeros((0, strains.shape[2])) if pull is None else 0.5 * strains[list(pull), 1].sum(axis=0, keepdims=True)
    seen, loads = np.vstack([np.eye(1, strains.shape[2]), strains[:, 2], hoop]), n + hoop.shape[0]
    # each load scaled to the size of its strains
    size = np.abs(seen[:, :loads]).max(axis=0)
    r = (kinks[:, :loads] / size) @ np.linalg.pinv(seen[:, :loads] / size, rcond=1e-9)
    maps = np.zeros((n - 1, n, 3))
    maps[:, :, 0] = r[:, :1] / n
    maps[:, :, 2] = r[:, 1:n + 1]
    if pull is not None:
        maps[:, list(pull), 1] = 0.5 * r[:, n + 1:]
    left = kinks[:, loads:] - r @ seen[:, loads:]
    cuts = np.cumsum([4 * len(w.plies) for w in walls])[:-1]
    return JointLaw(maps, tuple(part.reshape(n - 1, -1, 4) for part in np.split(left, cuts, axis=1)), through)


def corner_law(angle: float, A: Sequence[WallPly], B: Sequence[WallPly]) -> CornerLaw:
    """The law of a shallow corner, a step of a gradual turn (``turn_map``)."""
    return CornerLaw(angle, angle * turn_map(A), angle * turn_map(B), True,
                     0.5 * angle * turn_free(A), 0.5 * angle * turn_free(B))
