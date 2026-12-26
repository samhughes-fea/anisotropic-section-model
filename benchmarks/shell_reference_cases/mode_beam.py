"""A cantilever on a section's mode basis: only what ``shell_reference_cases`` needs.

The beam's displacement is ``U(z) = Phi q(z)`` with ``Phi`` the fields of a ``solid.ModeBasis`` and
``q`` interpolated along the span by high-order elements graded towards the ends. Every amplitude is
held at the root (a shell with all its degrees of freedom held) and free at the tip. The project's
beam elements are 1d-fem's.
"""

from __future__ import annotations

from typing import Callable, Dict, Sequence, Tuple, Union

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.solid.section_analysis import _NaturalPoint, _Point

ORDER = 4
_X = np.cos(np.pi * np.arange(ORDER, -1, -1) / ORDER)
_V = np.linalg.inv(np.vander(_X, ORDER + 1, increasing=True))


def _shape(a: float) -> Tuple[np.ndarray, np.ndarray]:
    k = np.arange(ORDER + 1)
    return a ** k @ _V, (k * a ** np.maximum(k - 1, 0)) @ _V


def graded(breaks: Sequence[float], cells: int = 20, growth: float = 1.35) -> np.ndarray:
    """Element ends: each interval between ``breaks`` in ``cells`` elements, small at both its ends."""
    j = np.arange(cells)
    h = growth ** np.minimum(j, j[::-1])
    ends = [np.array([breaks[0]])]
    for a, b in zip(breaks[:-1], breaks[1:]):
        ends.append(a + (b - a) * np.cumsum(h) / h.sum())
    return np.concatenate(ends)


class ModeBeam:
    """The cantilever. ``stiffness`` is ``(2n, 2n)`` on ``[q'; q]``, or a function of ``z``; ``breaks`` are the
    root, the stations where the section or the load jumps, and the tip."""

    def __init__(self, stiffness: Union[np.ndarray, Callable[[float], np.ndarray]], breaks: Sequence[float],
                 cells: int = 20) -> None:
        at = stiffness if callable(stiffness) else (lambda z: stiffness)
        self.ends = graded(breaks, cells)
        self.n = n = at(0.5 * (self.ends[0] + self.ends[1])).shape[0] // 2
        self.nodes = (self.ends.size - 1) * ORDER + 1
        self._points = []
        rows, cols, vals = [], [], []
        for e in range(self.ends.size - 1):
            half = 0.5 * (self.ends[e + 1] - self.ends[e])
            ids = e * ORDER + np.arange(ORDER + 1)
            K = np.zeros(((ORDER + 1) * n,) * 2)
            for a, w in zip(*np.polynomial.legendre.leggauss(ORDER + 1)):
                N, dN = _shape(a)
                z = self.ends[e] + half * (1.0 + a)
                S = np.vstack([np.kron(dN / half, np.eye(n)), np.kron(N, np.eye(n))])
                K += w * half * S.T @ at(z) @ S
                self._points.append((z, w * half, S, ids))
            dofs = (ids[:, None] * n + np.arange(n)).ravel()
            rows.append(np.repeat(dofs, dofs.size))
            cols.append(np.tile(dofs, dofs.size))
            vals.append(K.ravel())
        size = self.nodes * n
        K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(size, size))
        A = K[n:][:, n:]
        self._scale = sp.diags(1.0 / np.sqrt(A.diagonal()))
        self._lu = spla.splu((self._scale @ A @ self._scale).tocsc())

    def solve(self, load: Callable[[float], np.ndarray]) -> np.ndarray:
        """Amplitudes (nodes, n) under ``load(z)``, (2n,) on ``[q'; q]`` or (n,) on ``q``, per unit length."""
        n = self.n
        f = np.zeros((self.nodes, n))
        for z, w, S, ids in self._points:
            v = np.asarray(load(z), dtype=float)
            v = np.concatenate([np.zeros(n), v]) if v.size == n else v
            f[ids] += w * (S.T @ v).reshape(-1, n)
        q = np.zeros(self.nodes * n)
        q[n:] = self._scale @ self._lu.solve(self._scale @ f.ravel()[n:])
        return q.reshape(self.nodes, n)

    def at(self, q: np.ndarray, z: float, side: int = -1) -> Tuple[np.ndarray, np.ndarray]:
        """``(q', q)`` at ``z``; at an element's end, ``side`` picks the element before (-1) or after (+1)."""
        e = int(np.searchsorted(self.ends, z + side * 1e-9 * self.ends[-1])) - 1
        e = min(max(e, 0), self.ends.size - 2)
        half = 0.5 * (self.ends[e + 1] - self.ends[e])
        N, dN = _shape((z - self.ends[e]) / half - 1.0)
        local = q[e * ORDER:(e + 1) * ORDER + 1]
        return dN / half @ local, N @ local


def line_load(mesh, traction: Callable[[np.ndarray, np.ndarray, np.ndarray], Sequence[float]]) -> np.ndarray:
    """Nodal forces per unit span (n_nodes, 3) of a ``traction(point, tangent, normal)`` on the walls' reference
    lines of a ``solid.WallMesh``: components along the beam, then along the mesh's own axes."""
    out = np.zeros((mesh.nodes.shape[0], 3))
    for e in _one_ply(mesh).values():
        conn = mesh.elements[e]
        order = conn.size // 2 - 1
        for a, w in zip(*np.polynomial.legendre.leggauss(order + 2)):
            N, dN = mesh.element_shape(e, a, 0.0)     # the positions' shapes, the same through the wall
            t = dN[0, 0::2] @ mesh.nodes[conn[0::2]]
            ds = float(np.hypot(*t))
            out[conn[0::2]] += w * ds * np.outer(N[0::2], traction(N[0::2] @ mesh.nodes[conn[0::2]], t / ds,
                                                                   mesh.nodes[conn[1]]))
    return out


def _one_ply(mesh) -> Dict[int, int]:
    """One element per wall station: the walls' reference lines, each once."""
    first: Dict[int, int] = {}
    for e, station in enumerate(mesh.stations):
        first.setdefault(int(station), e)
    return first


def wall_strain(analysis, station: int, xi: float, rate: np.ndarray, value: np.ndarray) -> Dict[str, float]:
    """At ``xi`` along a wall station of a ``solid.WallMesh``: the membrane force along the beam per unit length of
    wall, and the axial strain of the reference line and its slope through the wall. ``rate`` and ``value`` are the
    nodal displacement's derivative along the beam and the displacement itself."""
    mesh = analysis.mesh
    force, heights, strains = 0.0, [], []
    for e, s in enumerate(mesh.stations):
        if s != station:
            continue
        dofs = (3 * mesh.elements[e][:, None] + np.arange(3)).ravel()
        lo, hi = mesh.heights[e]
        for eta in (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)):
            C = mesh.element_stiffness(e)
            p = _Point(_NaturalPoint(mesh, e, xi, eta), dofs, C)
            eps = p.B @ value[dofs] + p.Nx @ rate[dofs]
            force += 0.5 * (hi - lo) * float((C @ eps)[0])
            heights.append(0.5 * (lo + hi) + 0.5 * eta * (hi - lo))
            strains.append(float(eps[0]))
    slope, strain = np.polyfit(heights, strains, 1)
    return dict(force=force, strain=float(strain), curvature=float(slope))
