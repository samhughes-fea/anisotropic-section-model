# anisotropic_section_model/solid/wall_thickening.py
"""How walls that shear thicken as they strain, and what that does where they are curved.

See Also
--------
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.14
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from anisotropic_section_model.solid.wall_corner import _PLANE, WallPly, _to_wall
from anisotropic_section_model.solid.wall_joints import _TWO, WallJoints
from anisotropic_section_model.solid.wall_shape import _SHEAR, Array

__all__ = ["WallThickening"]

#: the strains (6, ...) in wall axes at a point ``(element, xi, eta)`` of a ply, as rows on some unknowns
_Strains = Callable[[int, float, float], Array]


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
            a[_PLANE] = -WallPly(self._ply_stiffness(e), *self.heights[e]).plane[1]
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

    def thicken(self, points: Sequence[Any], rates=None, taper=None, turns=None, angles=None) -> None:
        """Add to the points' operators what the plies do on their own. Where a wall is curved, a
        layer at height ``zeta`` moves out by ``w = int eps_nn``, which stretches it round the
        contour (R2 section 3.14). Plies whose fibres are tilted shear under the strains in the wall's plane
        (R2 section 3.19)."""
        more = {e for e in {p.element for p in points} if self._bent(e) or self._leans(e)}
        if not more:
            return
        at = [p for p in points if p.element in more]
        for p in at:
            p.plain = (p.B, p.Nx)
        added = self._added(at, rates, taper)
        if taper is None:
            for p, (Z, B, Nx) in zip(at, added):
                p.Z, p.B, p.Nx = p.Z + Z, p.B + B, p.Nx + Nx
                p.B0 = p.B
            return
        from anisotropic_section_model.solid.section_analysis import _taper_rates

        step = self._step(taper, angles)
        station = self._added(at, rates)
        ahead, behind = (self._moved(taper, s * step, angles)._added(at, rates) for s in (1.0, -1.0))
        for p, (Z, B, Nx), (_, B0, _), q, r in zip(at, added, station, ahead, behind):
            Z_x, B_x, N_x, w_x = _taper_rates(p)
            dZ, dB, dN = ((a - b) / (2.0 * step) for a, b in zip(q, r))
            if p.S is not None:
                B, dB, dN = B + Nx @ p.S, dB + B0 @ p.S, dN + Nx @ p.S
            p.own_rates = (Z_x + dZ, B_x + dB, N_x + dN, w_x)
            p.Z, p.B, p.B0, p.Nx = p.Z + Z, p.B + B, p.B0 + B0, p.Nx + Nx

    def _added(self, points: Sequence[Any], rates, taper=None) -> List[Tuple[Array, Array, Array]]:
        """``(Z, B, N_x)`` of ``thicken`` at each point, in section axes."""
        rows = self._added_rows(points, rates, lambda e, xi, eta: np.hstack(self._ply_strains(e, xi, eta, rates, taper)))
        n = [6 + p.dofs.size for p in points]
        return [(row[:, :6], row[:, 6:k], row[:, k:]) for row, k in zip(rows, n)]

    def with_thickening(self, points: Sequence[Any], stresses: Array, rates=None) -> Array:
        """The forces ``stresses`` (m, 6, s) on the strains at ``points`` (weights in), with those of the strains
        that ``thicken`` adds: it takes them from the strains at the points of the same station, so
        what works through them works through those."""
        at = [k for k, p in enumerate(points) if self._bent(p.element) or self._leans(p.element)]
        if not at:
            return stresses
        out = stresses.copy()
        assert self.stations is not None
        stations: Dict[Tuple[int, float], List[int]] = {}
        place = {}
        for k in at:
            e = points[k].element
            xi, zeta = self._place(e, points[k].N)
            lo, hi = self._faces(e, xi)
            place[k] = (e, round((2.0 * zeta - lo - hi) / (hi - lo), 9))
            stations.setdefault((int(self.stations[e]), round(xi, 9)), []).append(k)
        for ks in stations.values():
            where = {place[k]: 6 * i for i, k in enumerate(ks)}

            def strains(e: int, xi: float, eta: float) -> Array:
                row = np.zeros((6, 6 * len(where)))
                row[:, where[e, round(eta, 9)]:][:, :6] = _to_wall(self._angle(e, xi))
                return row

            for k, row in zip(ks, self._added_rows([points[k] for k in ks], rates, strains)):
                out[ks] += (row.T @ stresses[k]).reshape(len(ks), 6, -1)
        return out

    def _added_rows(self, points: Sequence[Any], rates, strains: _Strains) -> List[Array]:
        """What ``thicken`` adds to the strains (6, ...) at each point, section axes, from the plies' ``strains``
        at a point ``(element, xi, eta)``, wall axes."""
        stacks = self._stacks()
        known: Dict[Tuple[int, float], Array] = {}
        out = []
        assert self.stations is not None
        for p in points:
            e = p.element
            xi, zeta = self._place(e, p.N)
            stack = stacks[int(self.stations[e])]
            key = (stack[0], round(xi, 12))
            row = np.zeros((6, 1))
            if self._bent(e):
                if key not in known:
                    known[key] = self._normal_strains(stack, xi, rates, strains)
                row = self._moved_out(stack, e, xi, zeta, p.N, known[key], rates)
            if self._leans(e):
                lean = self._lean(stack, e, xi, zeta, rates, strains, known.get(key))
                row = row + self._sliding_strains(e, xi, p.N, rates) @ lean
            out.append(row)
        return out

    def _moved_out(self, stack: Sequence[int], e: int, xi: float, zeta: float, N: Array, normal: Array, rates) -> Array:
        """The strains (6, ...) in section axes of a layer that moves out with the plies' ``normal`` strains."""
        round_, across = self._moving_strains(e, xi, N, rates)
        return np.asarray(np.outer(round_, self._heights_moved(stack, xi, zeta) @ normal)
                          + np.outer(across, self._here(stack, e, xi, zeta) @ normal))

    def _shear_law(self, e: int) -> Tuple[Array, Array]:
        """``(G, F)``: the transverse shear stiffness of a ply with ``sigma_nn = 0`` (2, 2), and the shear
        strains ``-F e`` (2, 3) that the strains ``e`` in the wall's plane make in it alone."""
        C = self._ply_stiffness(e)
        C = C - np.outer(C[:, 2], C[2]) / C[2, 2]
        G = C[np.ix_(_SHEAR, _SHEAR)]
        return G, np.linalg.solve(G, C[np.ix_(_SHEAR, _PLANE)])

    def _shared(self, stack: Sequence[int]) -> List[Array]:
        """Each ply's share (2, 2) of the wall's transverse shear."""
        assert self.stations is not None
        scale = self._station_scale[int(self.stations[stack[0]])]  # type: ignore[arg-type]
        parts = [float(np.ptp(self.heights[e])) * scale.T @ self._shear_law(e)[0] @ scale for e in stack]
        return [np.linalg.solve(np.sum(parts, axis=0), part) for part in parts]

    def _lean(self, stack: Sequence[int], e: int, xi: float, zeta: float, rates, plies: _Strains,
              normal: Optional[Array]) -> Array:
        """What the transverse shear strains (2, ...) of a ply at height ``zeta`` are more than the wall's: the
        wall's shear is the mean of what its plies do under the strains in its plane, and what each does
        beyond that is its own."""
        def strains(ply: int, eta: float) -> Array:
            out = plies(ply, xi, eta)
            if normal is not None:
                N = self.element_shape(ply, xi, eta)[0]
                to_wall = _to_wall(self._angle(ply, xi))
                out = out + to_wall @ self._moved_out(stack, ply, xi, self._place(ply, N)[1], N, normal, rates)
            return np.asarray(out)

        assert self.stations is not None
        mean = sum((0.5 * share @ self._shear_law(ply)[1] @ strains(ply, eta)[_PLANE]
                    for ply, share in zip(stack, self._shared(stack)) for eta in _TWO), np.zeros(1))
        lo, hi = self._faces(e, xi)
        here = strains(e, (2.0 * zeta - lo - hi) / (hi - lo))
        scale = self._station_scale[int(self.stations[e])]  # type: ignore[arg-type]
        return np.asarray(scale @ (here[_SHEAR] + mean) - self._shear_law(e)[1] @ here[_PLANE] - here[_SHEAR])

    def free_shear(self, free_strains: Array, points: Sequence[Any]) -> Array:
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)
        out = free_strains.copy()
        for stack in self._stacks().values():
            if not self._leans(stack[0]):
                continue
            shares, laws = self._shared(stack), [self._shear_law(e)[1] for e in stack]
            scale = self._station_scale[int(self.stations[stack[0]])]  # type: ignore[index, arg-type]
            for i in range(self._own(stack[0]) // 2):
                T = _to_wall(self.alpha_at(stack[0], points[first[stack[0]] + 2 * i].N))
                own = [[T @ free_strains[first[e] + 2 * i + j] for j in (0, 1)] for e in stack]
                mean = np.sum([0.5 * share @ (F @ e[_PLANE] + e[_SHEAR]) for share, F, both in zip(shares, laws, own) for e in both], axis=0)
                for ply, F, both in zip(stack, laws, own):
                    for j, e in enumerate(both):
                        e[_SHEAR] = scale @ mean - F @ e[_PLANE]
                        out[first[ply] + 2 * i + j] = np.linalg.solve(T, e)
        return out

    def _normal_strains(self, stack: Sequence[int], xi: float, rates, plies: _Strains) -> Array:
        """``eps_nn`` at the two Gauss points through each ply of a wall at ``xi``, as rows on
        ``(psi, g, g')``: what the strains of the unknowns give, and in turn what the
        layer's own moving out adds to them (``_feedback``)."""
        rows = []
        for ply in stack:
            law = -self._thickness_law(ply)
            rows += [law @ plies(ply, xi, eta) for eta in _TWO]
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

    def _sliding_strains(self, e: int, xi: float, N: Array, rates) -> Array:
        """The strains (6, 2), in section axes, at a point of element ``e`` whose layers slide over each other
        round the contour and along the beam, per unit of slide over height. Down a twisted beam a layer
        that moves across a fixed point brings its slide with it, as strain in the wall's plane."""
        from anisotropic_section_model.solid.section_analysis import field_strain

        y, z = N @ self.nodes[self.elements[e]]
        angle = np.radians(self._angle(e, xi))
        s, n = np.array([np.cos(angle), np.sin(angle)]), np.array([-np.sin(angle), np.cos(angle)])
        none = np.zeros((2, 1))
        return np.column_stack([field_strain(y, z, np.zeros(3), np.hstack([none, np.outer(n, s)]), rates),
                                field_strain(y, z, np.zeros(3), np.outer(n, [1.0, 0.0, 0.0]), rates)])
