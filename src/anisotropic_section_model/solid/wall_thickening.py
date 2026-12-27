# anisotropic_section_model/solid/wall_thickening.py
"""How walls that shear thicken as they strain, and what that does where they are curved.

See Also
--------
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.14
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Sequence, Tuple

import numpy as np

from anisotropic_section_model.solid.wall_corner import _to_wall
from anisotropic_section_model.solid.wall_joints import _TWO, WallJoints
from anisotropic_section_model.solid.wall_shape import Array

__all__ = ["WallThickening"]


def _between(heights: Tuple[float, float], zeta: float) -> Tuple[float, float]:
    """The part of a ply between the reference line and height ``zeta``, as limits of an integral
    from 0 to ``zeta``."""
    lo, hi = heights
    return (min(max(lo, 0.0), zeta), min(hi, zeta)) if zeta > 0.0 and hi > 0.0 else (
        (max(min(hi, 0.0), zeta), max(lo, zeta)) if zeta < 0.0 and lo < 0.0 else (0.0, 0.0))


@dataclass
class WallThickening(WallJoints):
    """The thickness changes of a ``WallMesh``."""

    def free_stretch(self, free_strains: Array, points: Sequence[Any]):
        """The walls' free thickening: ``g = w(zeta) d`` with ``dw/dzeta`` the free strain along
        the normal, zero on the reference line, and ``d`` the director. The walls' unknowns keep
        the director's length, so this field is added as known. It strains the wall on a curved or
        twisted beam, and round the contour where the director turns along the wall (R2 section
        3.12)."""
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)
        # the free normal strain of each ply at each Gauss station along its wall element
        normal: Dict[int, Array] = {}
        for e in first:
            values = []
            for k in range(first[e], first[e] + self._own(e) // 2 * 2):
                T = _to_wall(self.alpha_at(e, points[k].N))
                values.append(self._thickness_law(e) @ T @ free_strains[k])
            normal[e] = np.array(values).reshape(-1, 2).mean(axis=1)
        stacks = self._stacks()
        assert self.stations is not None
        g = np.zeros((len(points), 3))
        grad = np.zeros((len(points), 2, 3))
        known: Dict[Tuple[int, float], Array] = {}
        for e, start in first.items():
            stack = stacks[int(self.stations[e])]  # type: ignore[arg-type]
            for k in range(start, start + self._own(e) // 2 * 2):
                i = (k - start) // 2
                xi, zeta = self._place(e, points[k].N)
                key = (stack[0], i)
                if key not in known:
                    own = np.repeat([normal[ply][i] for ply in stack], 2)
                    known[key] = np.linalg.solve(self._feedback(stack, xi, points[k].k), own) if self._bent(e) else own
                w = float(self._heights_moved(stack, xi, zeta) @ known[key])
                d, round_, across = self._stretching(e, xi, points[k].N)
                g[k, 1:] = w * d
                grad[k, :, 1:] = w * round_ + self._here(stack, e, xi, zeta) @ known[key] * across
        return g, grad

    def _thickness_law(self, e: int) -> Array:
        """``a`` (6,) such that the normal strain is ``a . eps_T`` in a ply whose own free strain
        is ``eps_T`` (wall axes), and ``eps_nn = -a . eps`` with ``sigma_nn = 0`` for the rest of
        ``eps``. Where the thickening does not follow the strains, only its own part."""
        a = np.zeros(6)
        a[2] = 1.0
        if self._bent(e):
            C = np.asarray(self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], 0.0))
            a = C[2] / C[2, 2]
        return a

    def _stretching(self, e: int, xi: float, N: Array) -> Tuple[Array, Array, Array]:
        """The director, and the gradients (2, 2) by ``(y, z)`` of the field ``w d`` per unit ``w``
        (round the contour) and per unit ``dw/dzeta``."""
        own = self._own(e)
        X = self.nodes[self.elements[e][:own]]
        along, zeta = self._along(e, xi), float(N[1:own:2].sum())
        d, d_xi = N[0:own:2] @ X[1::2], along @ X[1::2]
        J = np.linalg.inv(np.array([along @ X[0::2] + zeta * d_xi, d]))
        return d, np.outer(J[:, 0], d_xi), np.outer(J[:, 1], d)

    def thicken(self, points: Sequence[Any], rates=None, taper=None, turns=None) -> None:
        """Add to the points' operators what the walls' thickness does where they are curved: a
        layer at height ``zeta`` moves out by ``w = int eps_nn``, which stretches it round the
        contour (R2 section 3.14)."""
        if not self.thickens:
            return
        bent = {e for e in {p.element for p in points} if self._bent(e)}
        if not bent:
            return
        at = [p for p in points if p.element in bent]
        added = self._thickening(at, rates, taper)
        if taper is None:
            for p, (Z, B, Nx) in zip(at, added):
                p.Z, p.B, p.Nx = p.Z + Z, p.B + B, p.Nx + Nx
                p.B0 = p.B
            return
        from anisotropic_section_model.solid.section_analysis import _taper_rates

        step = 1e-3 / max(float(np.abs(taper).max()), 1e-300)
        station = self._thickening(at, rates)
        ahead, behind = (self._moved(taper, s * step)._thickening(at, rates) for s in (1.0, -1.0))
        for p, (Z, B, Nx), (_, B0, _), q, r in zip(at, added, station, ahead, behind):
            Z_x, B_x, N_x, w_x = _taper_rates(p)
            dZ, dB, dN = ((a - b) / (2.0 * step) for a, b in zip(q, r))
            if p.S is not None:
                B, dB, dN = B + Nx @ p.S, dB + B0 @ p.S, dN + Nx @ p.S
            p.own_rates = (Z_x + dZ, B_x + dB, N_x + dN, w_x)
            p.Z, p.B, p.B0, p.Nx = p.Z + Z, p.B + B, p.B0 + B0, p.Nx + Nx

    def _thickening(self, points: Sequence[Any], rates, taper=None) -> List[Tuple[Array, Array, Array]]:
        """``(Z, B, N_x)`` of ``thicken`` at each point, in section axes."""
        stacks = self._stacks()
        known: Dict[Tuple[int, float], Array] = {}
        out = []
        assert self.stations is not None
        for p in points:
            e = p.element
            xi, zeta = self._place(e, p.N)
            stack = stacks[int(self.stations[e])]
            key = (stack[0], round(xi, 12))
            if key not in known:
                known[key] = self._normal_strains(stack, xi, rates, taper)
            round_, across = self._moving_strains(e, xi, p.N, rates)
            row = np.outer(round_, self._heights_moved(stack, xi, zeta) @ known[key]) + np.outer(across, self._here(stack, e, xi, zeta) @ known[key])
            n = p.dofs.size
            out.append((row[:, :6], row[:, 6:6 + n], row[:, 6 + n:]))
        return out

    def _normal_strains(self, stack: Sequence[int], xi: float, rates, taper) -> Array:
        """``eps_nn`` at the two Gauss points through each ply of a wall at ``xi``, as rows on
        ``(psi, g, g')``: what the strains of the unknowns give, and in turn what the
        layer's own moving out adds to them (``_feedback``)."""
        rows = []
        for ply in stack:
            law = -self._thickness_law(ply)
            rows += [law @ np.hstack(self._ply_strains(ply, xi, eta, rates, taper)) for eta in _TWO]
        return np.linalg.solve(self._feedback(stack, xi, rates), np.array(rows))

    def _feedback(self, stack: Sequence[int], xi: float, rates) -> Array:
        """``I`` less what the moving out of the layers adds to ``eps_nn`` at the plies' Gauss points."""
        back: List[Array] = []
        size = 2 * len(stack)
        for ply in stack:
            law = -self._thickness_law(ply)
            to_wall = _to_wall(self._angle(ply, xi))
            for eta in _TWO:
                N = self.element_shape(ply, xi, eta)[0]
                round_, across = (float(law @ to_wall @ e) for e in self._moving_strains(ply, xi, N, rates))
                # ``across`` has the unit normal strain that is being sought
                back.append(round_ * self._heights_moved(stack, xi, self._place(ply, N)[1])
                            + (across + 1.0) * np.eye(size)[len(back)])
        return np.eye(len(back)) - np.array(back)

    def _heights_moved(self, stack: Sequence[int], xi: float, zeta: float) -> Array:
        """``w(zeta) = int eps_nn`` from the reference line, as a row on ``eps_nn`` at the plies'
        Gauss points."""
        out = []
        for ply in stack:
            lo, hi = self._faces(ply, xi)
            a, b = _between((lo, hi), zeta)
            x = np.sqrt(3.0) * (a + b - lo - hi) / (hi - lo)  # the middle of the part, in the ply
            out += [0.5 * (b - a) * (1.0 - x), 0.5 * (b - a) * (1.0 + x)]
        return np.array(out)

    def _here(self, stack: Sequence[int], e: int, xi: float, zeta: float) -> Array:
        """``eps_nn`` at height ``zeta`` in ply ``e``, as a row on its values at the plies' Gauss points."""
        lo, hi = self._faces(e, xi)
        x, k, row = np.sqrt(3.0) * (2.0 * zeta - lo - hi) / (hi - lo), 2 * stack.index(e), np.zeros(2 * len(stack))
        row[k:k + 2] = 0.5 * (1.0 - x), 0.5 * (1.0 + x)
        return row

    def _moving_strains(self, e: int, xi: float, N: Array, rates) -> Tuple[Array, Array]:
        """The strains (6,), in section axes, at a point of element ``e`` whose layer moves out: per unit
        of ``w`` and per unit of ``dw/dzeta``."""
        from anisotropic_section_model.solid.section_analysis import field_strain

        y, z = N @ self.nodes[self.elements[e]]
        d, round_, across = self._stretching(e, xi, N)
        zero = np.zeros((2, 1))
        return (field_strain(y, z, np.array([0.0, *d]), np.hstack([zero, round_]), rates),
                field_strain(y, z, np.zeros(3), np.hstack([zero, across]), rates))
