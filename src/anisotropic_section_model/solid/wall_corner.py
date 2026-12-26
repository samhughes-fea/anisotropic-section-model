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
from typing import Sequence, Tuple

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
    """A long wall under a unit shear flow, and under a unit strain along the beam, with no
    other force or bending moment; then under each ``FREE`` strain of each ply, held along the
    beam: ``(strains (3, 2 + 4 n), curvature kappa_ss (2 + 4 n,))``. Away from its ends the
    normals do not turn along the beam, so the wall does not twist."""
    K, free = _abd(plies), [1, 2, 4]
    rhs = [np.array([0.0, 1.0, 0.0]), -K[free, 0]]
    for p in plies:
        Q, _ = p.plane
        load = np.vstack([(p.high - p.low) * Q, 0.5 * (p.high ** 2 - p.low ** 2) * Q])[free]
        rhs += [load[:, 0], load[:, 1], np.zeros(3), load[:, 2]]
    s = np.linalg.solve(K[np.ix_(free, free)], np.column_stack(rhs))
    held = np.zeros(s.shape[1])
    held[1] = 1.0
    return np.vstack([held, s[:2]]), s[2]


def _cell(mesh, angle: float, leg: float, faces: Sequence[Tuple[float, float]],
          n_plies: Tuple[int, int]) -> Tuple[Array, float]:
    """The turn between the middles of the legs of a 2D corner ``mesh`` under a unit shear
    flow, under a unit strain along the beam and under each ``FREE`` strain of each ply of the
    two legs, with no other force; and the distance of the middles from the corner. The corner is at the origin and the first leg on ``-y``."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    an = SolidSectionAnalysis(mesh)
    X, nf, at = mesh.nodes, an.n_full, 0.5 * leg
    t2 = np.array([np.cos(angle), np.sin(angle)])
    flow, turn = np.zeros(nf), np.zeros(nf)
    for t, n, end, sign, (lo, hi) in ((np.array([1.0, 0.0]), np.array([0.0, 1.0]), -leg, -1.0, faces[0]),
                                      (t2, np.array([-t2[1], t2[0]]), leg, 1.0, faces[1])):
        s, z = X @ t, X @ n
        # the shear flow, uniform over the end face (3-node edges)
        idx = np.flatnonzero((np.abs(s - end) < 1e-7 * leg) & (z > lo - 1e-7 * leg) & (z < hi + 1e-7 * leg))
        idx = idx[np.argsort(z[idx])]
        share = np.zeros(idx.size)
        for i in range(0, idx.size - 2, 2):
            share[i:i + 3] += (z[idx[i + 2]] - z[idx[i]]) * np.array([1.0, 4.0, 1.0]) / 6.0
        flow[3 * idx] += sign * share / share.sum()
        # the turn of the leg at its middle: the slope of u_n along it
        near = np.flatnonzero((np.abs(s - 0.5 * end) < 0.15 * leg) & (z > lo - 1e-7 * leg) & (z < hi + 1e-7 * leg))
        h = hi - lo
        a, q = (s[near] - 0.5 * end) / h, (z[near] - 0.5 * (lo + hi)) / h
        fit = np.linalg.pinv(np.column_stack([a, a * a, a * q, np.ones(a.size), q, q ** 2, q ** 3, q ** 4]))[0] / h
        for c in (0, 1):
            turn[3 * near + 1 + c] += sign * fit * n[c]
    K, R = an._matrices["E"], an._matrices["R"]
    rigid = np.zeros((nf, 4))
    for c in range(3):
        rigid[c::3, c] = 1.0
    rigid[1::3, 3], rigid[2::3, 3] = -X[:, 1], X[:, 0]
    N = an.node_map.restrict(rigid)
    N = N / np.linalg.norm(N, axis=0)
    size = float(np.abs(K).max())
    # one ply's free strain at a time: the work of its eigenstress on the nodes
    free = np.zeros((nf, 4 * sum(n_plies)))
    for p in an._points:
        wall, k = mesh.plies[p.element]
        a = angle if wall == 2 else 0.0
        strain = np.linalg.inv(bond_matrix_3d(material_axes(0.0, float(np.degrees(a)), 0.0)).T)[:, FREE]
        first = 4 * (k + (n_plies[0] if wall == 2 else 0))
        free[p.dofs, first:first + 4] += p.weight * (p.B.T @ (p.C @ strain))
    rhs = np.column_stack([an.T.T @ flow, -R[:, 0], an.T.T @ free]) / size
    A = sp.bmat([[K / size, sp.csr_matrix(N)], [sp.csr_matrix(N.T), None]], format="csc")
    g = an.T @ spla.splu(A).solve(np.vstack([rhs, np.zeros((4, rhs.shape[1]))]))[:K.shape[0]]
    return np.asarray(turn @ g, dtype=np.float64), at


def sharp_corner(mesh, angle: float, leg: float, A: Sequence[WallPly], B: Sequence[WallPly]) -> CornerLaw:
    """The law of a sharp corner from the 2D ``mesh`` of the corner with legs of length ``leg``
    (``_cell``): ``sin(angle)`` times the gradual turn's map in ``eps_ss``, and the 2D
    corner's own kink under a shear flow, a strain along the beam and the plies' free strains.
    The plies of each wall are in the order of ``mesh.plies`` (walls 1 and 2)."""
    faces = [(min(p.low for p in w), max(p.high for p in w)) for w in (A, B)]
    kink, at = _cell(mesh, angle, leg, faces, (len(A), len(B)))
    maps, strains, start = [], [], 2
    for plies in (A, B):
        G = np.vstack([np.sin(angle) * turn_map(plies)[0], np.zeros(3)])
        G[0, 2] = 0.0
        e, kappa = _leg(plies)
        # the legs' own bending (b_s = -turn)
        kink[:2] += at * kappa[:2]
        kink[start:start + kappa.size - 2] += at * kappa[2:]
        start += kappa.size - 2
        maps.append(G)
        strains.append(e)
    n = 4 * len(A)
    # the strains of each wall under every load: the other wall's plies do not strain it
    zero = [np.zeros((3, n)), np.zeros((3, 4 * len(B)))]
    strains = [np.hstack([strains[0], zero[1]]), np.hstack([strains[1][:, :2], zero[0], strains[1][:, 2:]])]
    mean = 0.5 * (strains[0] + strains[1])
    e, left = mean[:, :2], kink - 0.5 * (maps[0][0] @ strains[0] + maps[1][0] @ strains[1])
    r = np.linalg.solve(e[[0, 2]].T, left[:2])                # left = r_xx e_xx + r_xs e_xs, both loads
    for G in maps:
        G[0, [0, 2]] += r
    own = np.zeros((2, left.size - 2))
    own[0] = left[2:] - r @ mean[[0, 2], 2:]
    return CornerLaw(angle, maps[0], maps[1], False, own[:, :n].reshape(2, -1, 4), own[:, n:].reshape(2, -1, 4))


def corner_law(angle: float, A: Sequence[WallPly], B: Sequence[WallPly]) -> CornerLaw:
    """The law of a shallow corner, a step of a gradual turn (``turn_map``)."""
    return CornerLaw(angle, angle * turn_map(A), angle * turn_map(B), True,
                     0.5 * angle * turn_free(A), 0.5 * angle * turn_free(B))
