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
``joint_law`` gives them for a mitred corner and for a joint of more walls, whose own stress field a
small 2D problem supplies, from the strain along the beam, the walls' shear flows and the moments
they carry into the joint.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
from typing import Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from laminate_constitutive_model import bond_matrix_3d

from anisotropic_section_model.solid.material import material_axes

__all__ = ["CellWall", "CornerLaw", "JointLaw", "WallPly", "corner_law", "joint_law", "turn_free", "turn_map"]

Array = npt.NDArray[np.float64]

#: the in-plane strains ``(xx, ss, xs)`` in the order of ``VOIGT``
_PLANE = [0, 1, 5]
#: the free strains a corner takes of a ply, ``(xx, ss, nn, xs)``
FREE = [0, 1, 2, 5]
#: a wall seen from the other end, ``(x, -s, -n)``: the sign of each strain
_REVERSED = np.array([1.0, 1.0, 1.0, 1.0, -1.0, -1.0])
#: corners that turn by less than this are part of a gradual turn [rad]
SHALLOW = np.radians(30.0)


@lru_cache(maxsize=4096)
def _to_wall(alpha_deg: float) -> Array:
    """Strains in section axes -> in the axes of a wall at ``alpha_deg`` (read only: the points of a wall share it)."""
    turn = bond_matrix_3d(material_axes(0.0, alpha_deg, 0.0)).T
    turn.flags.writeable = False
    return np.asarray(turn)


@dataclass(frozen=True)
class WallPly:
    """A ply of a wall: its 3D stiffness in wall axes ``(x, s, n)`` and its faces' heights."""

    stiffness: Array
    low: float
    high: float

    def reversed(self) -> "WallPly":
        """The same ply for a path that runs along the wall the other way."""
        return WallPly(self.stiffness * np.outer(_REVERSED, _REVERSED), -self.high, -self.low)

    def key(self) -> Tuple[bytes, float, float]:
        """What tells this ply from another."""
        return self.stiffness.tobytes(), self.low, self.high

    @property
    def plane(self) -> Tuple[Array, Array]:
        """``(Q, d)``: the stiffness with no stress on the wall's plane and ``eps_nn = d . (xx, ss, xs)``."""
        C, out = self.stiffness, [2, 3, 4]
        d = -np.linalg.solve(C[np.ix_(out, out)], C[np.ix_(out, _PLANE)])
        return C[np.ix_(_PLANE, _PLANE)] + C[np.ix_(_PLANE, out)] @ d, d[0]


@dataclass(frozen=True)
class CornerLaw:
    """The kinks of a corner from wall A to wall B, ``(phi, beta) = 1/2 (A e_A + B e_B)`` plus the
    free strains' own (``free_A``, ``free_B``: ``(2, n_plies, 4)`` on each ply's ``FREE``
    strains), with the strains of each wall in the path's direction.

    ``normals`` is True where the walls' normals stay continuous along the beam (a gradual
    turn). A sharp corner has a ``JointLaw``.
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
    """A long wall under a unit shear flow, under a unit strain along the beam, under a unit hoop
    moment and under a unit hoop force along its mid-plane, with no other force or bending moment; then under
    each ``FREE`` strain of each ply, held along the beam: ``(gamma_xs of the mid-plane, curvature kappa_ss)``,
    each ``(4 + 4 n,)``. Away from its ends the normals do not turn along the beam, so the wall does not
    twist."""
    middle = 0.5 * (min(p.low for p in plies) + max(p.high for p in plies))
    plies = [WallPly(p.stiffness, p.low - middle, p.high - middle) for p in plies]
    K, free = _abd(plies), [1, 2, 4]
    rhs = [np.array([0.0, 1.0, 0.0]), -K[free, 0], np.array([0.0, 0.0, 1.0]), np.array([1.0, 0.0, 0.0])]
    for p in plies:
        Q, _ = p.plane
        load = np.vstack([(p.high - p.low) * Q, 0.5 * (p.high ** 2 - p.low ** 2) * Q])[free]
        rhs += [load[:, 0], load[:, 1], np.zeros(3), load[:, 2]]
    s = np.linalg.solve(K[np.ix_(free, free)], np.column_stack(rhs))
    return s[1], s[2]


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


def _cell(mesh, leg: float, walls: Sequence[CellWall]) -> Tuple[Array, Array]:
    """What a 2D joint ``mesh`` adds to the walls that meet there, their own strains and bending
    taken off: ``(turns, slips)``.

    The turns ``(n_walls, 1 + 2 (n_walls - 1) + 4 n_plies)`` of the walls are those under a unit strain
    along the beam, under a unit shear flow in through the first wall and out through each of the
    others, under a unit moment that turns each of the others against the first, and under each
    ``FREE`` strain of each ply of each wall, with no other force. The slips ``(n_walls, n_walls)``
    along the beam are those under a unit hoop force in each wall. The joint is at the origin and the walls,
    numbered from 1 in the mesh, are ``leg`` long."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    an = SolidSectionAnalysis(mesh)
    X, nf, n_walls = mesh.nodes, an.n_full, len(walls)
    flow, turn, bend, slip = (np.zeros((nf, n_walls)) for _ in range(4))
    pull = np.zeros((nf, n_walls, 2))
    along = np.array([[np.cos(w.out), np.sin(w.out)] for w in walls])
    for k, (wall, t) in enumerate(zip(walls, along)):
        n = np.array([-t[1], t[0]])
        s, z = X @ t, X @ n
        lo, hi = wall.faces
        h, middle = hi - lo, 0.5 * (lo + hi)
        within = (z > lo - 1e-7 * leg) & (z < hi + 1e-7 * leg)
        # the shear flow, uniform over the end face (3-node edges), and the moment, linear over it
        idx = np.flatnonzero((np.abs(s - leg) < 1e-7 * leg) & within)
        idx = idx[np.argsort(z[idx])]
        share = np.zeros(idx.size)
        for i in range(0, idx.size - 2, 2):
            share[i:i + 3] += (z[idx[i + 2]] - z[idx[i]]) * np.array([1.0, 4.0, 1.0]) / 6.0
        share /= share.sum()
        flow[3 * idx, k] = share
        linear = -share * (z[idx] - middle) / (share @ (z[idx] - middle) ** 2)
        for c in (0, 1):
            bend[3 * idx + 1 + c, k] = t[c] * linear
        # a force in the plane, with the moment that leaves none about the joint
        arm = leg * t + middle * n
        for c, moment in enumerate((arm[1], -arm[0])):
            pull[3 * idx + 1 + c, k, c] = share
            pull[:, k, c] += moment * bend[:, k]
        # the turn of the leg at its middle, the slope of u_n along it, and its u_x there
        near = np.flatnonzero((np.abs(s - 0.5 * leg) < 0.1501 * leg) & within)  # clear of the elements' edges
        a, q = (s[near] - 0.5 * leg) / h, (z[near] - middle) / h
        fit = np.linalg.pinv(np.column_stack([a, a * a, a * q, np.ones(a.size), q, q ** 2, q ** 3, q ** 4]))[0] / h
        for c in (0, 1):
            turn[3 * near + 1 + c, k] = fit * n[c]
        slip[3 * near, k] = np.linalg.pinv(np.column_stack(
            [np.ones(a.size), a, a * a, a ** 3, a * q, a * a * q, q, q ** 2 - 1.0 / 12.0, q ** 3, q ** 4 - 1.0 / 80.0]))[0]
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
        strain = np.linalg.inv(_to_wall(float(np.degrees(walls[k].out))))[:, FREE]
        at = first[k] + 4 * ply
        free[p.dofs, at:at + 4] += p.weight * (p.B.T @ (p.C @ strain))
    pairs = (pull[:, 1:] - pull[:, :1]).reshape(nf, -1)      # out of each of the others, back through the first
    loads = np.column_stack([flow[:, 1:] - flow[:, :1], bend[:, 1:] - bend[:, :1], free, pairs])
    rhs = np.column_stack([-R[:, 0], an.T.T @ loads]) / size
    A = sp.bmat([[K / size, sp.csr_matrix(N)], [sp.csr_matrix(N.T), None]], format="csc")
    g = an.T @ spla.splu(A).solve(np.vstack([rhs, np.zeros((4, rhs.shape[1]))]))[:K.shape[0]]

    others, n_pairs = n_walls - 1, pairs.shape[1]
    first = first + 1 + 2 * others
    turns = np.asarray(turn.T @ g[:, :-n_pairs], dtype=np.float64)
    slips = np.asarray(slip.T @ g[:, -n_pairs:], dtype=np.float64)
    hoop = np.zeros((n_walls, n_pairs))
    for k, (w, t) in enumerate(zip(walls, along)):
        shear, kappa = _leg(w.plies)
        share = -np.ones(others) if k == 0 else np.eye(others)[k - 1]
        own = np.zeros(turns.shape[1])
        own[0], own[1:1 + others], own[1 + others:first[0]] = kappa[1], kappa[0] * share, -kappa[2] * share
        own[first[k]:first[k + 1]] = kappa[4:]
        turns[k] += (0.5 * leg - w.start) * own               # the leg's own bending (b_s = -turn)
        N_ss, Q = np.outer(share, t).ravel(), np.outer(share, [-t[1], t[0]]).ravel()
        hoop[k] = N_ss
        # a moment that grows from the joint as Q s, about the mid-plane the force acts in
        l1, l2 = 0.5 * leg - w.start, 0.5 * (0.25 * leg ** 2 - w.start ** 2)
        slips[k] -= shear[3] * N_ss * l1 + shear[2] * (Q * l2 - 0.5 * sum(w.faces) * N_ss * l1)
    # every wall counts alike in the fit, whichever is the first
    length, Q = np.linalg.eigh(np.eye(others) + 1.0)
    even = np.kron(Q / np.sqrt(length), np.eye(2))
    return turns, slips @ even @ np.linalg.pinv(hoop @ even)


@dataclass(frozen=True)
class JointLaw:
    """What a sharp corner or a joint of three walls adds to the walls that meet there (R2 (R2.24a)). With
    ``q`` the shear flow in through the first wall and out through each of the others, ``M`` the moments
    that turn the others against the first and ``N`` the hoop force of each wall, the others turn
    against the first by ``axial eps_xx + flow @ q + compliance @ M``, plus ``sum_j free[j][k]`` on the
    ``FREE`` strains of the plies of wall ``j``, and slip along the beam by ``slips @ N``.

    ``through`` is the pair of walls that run on through the joint, whose normals stay
    continuous along the beam, and the angle they turn by; None if no two do."""

    axial: Array
    flow: Array
    compliance: Array
    slips: Array
    free: Tuple[Array, ...]
    through: Optional[Tuple[int, int, float]] = None


def shares(n: int) -> Array:
    """``(n, n - 1)``: the shear flow of each of ``n`` walls going out of a joint, for a unit flow in through
    the first and out through each of the others."""
    return np.vstack([-np.ones(n - 1), np.eye(n - 1)])


def joint_law(mesh, leg: float, walls: Sequence[CellWall], through: Optional[Tuple[int, int, float]] = None) -> JointLaw:
    """The law of a sharp corner or of a joint of three walls from its 2D ``mesh`` with legs of length
    ``leg`` (``_cell``), with the smallest numbers on the walls' hoop forces that give the mesh's slips."""
    turns, slips = _cell(mesh, leg, walls)
    n = len(walls)
    kinks = turns[1:] - turns[:1]
    compliance = kinks[:, n:2 * n - 1]
    cuts = np.cumsum([4 * len(w.plies) for w in walls])[:-1]
    free = tuple(part.reshape(n - 1, -1, 4) for part in np.split(kinks[:, 2 * n - 1:], cuts, axis=1))
    return JointLaw(kinks[:, 0], kinks[:, 1:n], 0.5 * (compliance + compliance.T), slips[1:] - slips[:1], free, through)


def corner_law(angle: float, A: Sequence[WallPly], B: Sequence[WallPly]) -> CornerLaw:
    """The law of a shallow corner, a step of a gradual turn (``turn_map``)."""
    return CornerLaw(angle, angle * turn_map(A), angle * turn_map(B), True,
                     0.5 * angle * turn_free(A), 0.5 * angle * turn_free(B))
