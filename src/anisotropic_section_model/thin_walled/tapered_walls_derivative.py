# anisotropic_section_model/thin_walled/tapered_walls_derivative.py
"""How a tapered section's flexibility and its change with the taper follow the walls' stiffness.

``TaperedWalls`` and the section it stands on, differentiated line by line for a change ``dK`` of one laminate's wall
stiffness with the mid-lines held (R9 section 3.11). Every solve keeps its matrix, so one factorisation at each of
the three sections serves all plies.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, List, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.thin_walled.tapered_walls import _TURN

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
    from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls

Array = npt.NDArray[np.float64]

__all__: List[str] = []


def _t(A: Array) -> Array:
    return np.swapaxes(A, -1, -2)


class _Stack:
    """The wall points of one section as arrays, first axis the points, and its solve."""

    def __init__(self, an: "ThinWalledSectionAnalysis") -> None:
        from anisotropic_section_model.thin_walled.section_analysis import RIGID_ROWS

        points = [p.law for p in an._law_points]
        walls = {w.wall_id: w for w in an.section.walls}
        self.Z, self.Y, self.K = (np.array([getattr(p, name) for p in points]) for name in ("Z", "Y", "K"))
        # a short wall's points may have more unknowns than the others: columns of zeros make them equal
        most = max(len(p.dofs) for p in points)

        def equal(A: Any) -> Any:
            return np.concatenate([A, np.zeros((A.shape[0], most - A.shape[1]), dtype=A.dtype)], axis=1)

        self.B, self.N, self.U = (np.array([equal(getattr(p, name)) for p in points]) for name in ("B_local", "Nx_local", "U_local"))
        self.dofs = np.array([equal(p.dofs[None])[0] for p in points])
        self.weight = np.array([p.weight for p in points])[:, None, None]
        self.position = np.array([p.position for p in points])
        self.normal = np.array([p.normal for p in points])
        self.tangent = np.array([an.section.tangent(walls[p.wall_id]) for p in points])
        self.laminate = np.array([walls[p.wall_id].laminate_id for p in points])
        self.rigid, self.rows = np.array([equal(np.asarray(p.rigid).T).T for p in points]), RIGID_ROWS
        self.n = an.n_law_dof
        self.solve = _factorised(an._system)
        # the third part: what holds the section's mean movement, nothing on a uniform beam
        rest = np.zeros((self.solve.size - self.n - 6, 6))
        self.X0 = np.vstack([an._solution["W0"], an._solution["P0"], rest])
        self.X1 = np.vstack([an._solution["W1"], an._solution["P1"], rest])
        self.modes = an._matrices["T"].T @ an._law_rigid_modes.T
        self.e0 = self.strains(self.X0) + self.rates(self.X1)

        rows = self.dofs.ravel()
        self._onto = sp.csr_matrix((np.ones(rows.size), (rows, np.arange(rows.size))), shape=(self.solve.size, rows.size))

    def scattered(self, local: Array) -> Array:
        """The sum over the points of loads ``(points, unknowns, columns)`` on their own unknowns."""
        return np.asarray(self._onto @ local.reshape(-1, local.shape[-1]))

    def warping(self, X: Array) -> Array:
        """The wall strains of the unknowns' warping, their rigid movement taken off (``_GaussPoint.warping_strains``)."""
        W = X[self.dofs]
        return np.asarray(self.B @ (W - self.rigid @ W[:, self.rows]))

    def strains(self, X: Array) -> Array:
        return np.asarray(self.warping(X) + self.Z @ X[self.n:self.n + 6])

    def rates(self, X: Array) -> Array:
        """The wall strains of unknowns and beam strains that grow along the beam as ``X``."""
        return np.asarray(self.N @ X[self.dofs] + self.Y @ X[self.n:self.n + 6])

    def loads(self, s: Array, r: Array, dt: Array, X: Array) -> Array:
        """What wall forces ``s`` on the strains and ``r`` on the rates do on the unknowns (the adjoint of the two).

        The unknowns ``X`` have no mean movement, weighted by the thickness: a thickness that changes by ``dt`` moves
        that mean, and so the point that the section's displacement is measured from."""
        out = self.scattered(self.weight * (_t(self.B) @ s + _t(self.N) @ r))
        out[self.n:self.n + 6] = np.sum(self.weight * (_t(self.Z) @ s + _t(self.Y) @ r), axis=0)
        if np.any(dt):
            mass = self.weight * dt * (_t(self.U) @ self.U)
            out -= self.scattered(mass @ (self.modes.T @ X[self.n + 6:])[self.dofs])
            out[self.n + 6:] = -self.modes @ self.scattered(mass @ X[self.dofs])[:self.n]
        return out

    def derivative(self, dK: Array, dt: Array) -> Tuple[Array, Array, Array]:
        """``dX0``, ``dX1`` and ``de0`` of the uniform section."""
        none = np.zeros_like(self.e0)
        dX1 = self.solve(self.loads(-dK @ self.strains(self.X1), none, dt, self.X1))
        dX0 = self.solve(self.loads(-dK @ self.e0 - self.K @ self.rates(dX1),
                                    dK @ self.strains(self.X1) + self.K @ self.strains(dX1), dt, self.X0))
        return dX0, dX1, self.strains(dX0) + self.rates(dX1)

    def forces(self, S: Array) -> Tuple[Array, Array, Array]:
        """``TaperedWalls._forces`` of wall forces ``S``."""
        S = self.weight * S
        return np.concatenate([S[:, :1], self.tangent[:, :, None] * S[:, 2:3]], axis=1), S[:, 5:6], np.sum(_t(self.Y) @ S, axis=0)


class _factorised:
    def __init__(self, S) -> None:
        self.size = S.shape[0]
        try:
            self._solve: Callable[[Array], Array] = spla.splu(S.tocsc()).solve
        except RuntimeError:                      # a direction without wall strain
            from anisotropic_section_model.thin_walled.section_analysis import _solve

            self._solve = lambda rhs: _solve(S, rhs)

    def __call__(self, rhs: Array) -> Array:
        return np.asarray(self._solve(rhs))


class FlexibilityDerivative:
    """``dF_0`` and ``dF_1`` of a ``TaperedWalls`` for a change of one laminate's wall stiffness."""

    def __init__(self, walls: "TaperedWalls") -> None:
        self._zero = walls._zero
        self._at = at = _Stack(walls.analysis)
        if self._zero:
            return
        self._step = walls._step
        self._sides = tuple(_Stack(an) for an in walls._sides)
        before, after = self._sides
        slope = (after.position - before.position) / (2.0 * self._step)
        self._a = np.sum(slope * at.tangent, axis=1)[:, None, None]
        self._b = np.sum(slope * at.normal, axis=1)[:, None, None]
        r, n = at.position, at.normal
        self._Zt = np.zeros_like(at.Z)
        self._Zt[:, 0, 3:] = self._b[:, 0] * np.column_stack([n, r[:, 0] * n[:, 1] - r[:, 1] * n[:, 0]])
        self._turn = -0.5 * at.N[:, 5:6]
        B = at.B - at.B @ at.rigid @ np.eye(at.B.shape[2])[at.rows]
        drift = np.zeros_like(B)
        drift[:, 0], drift[:, 2] = -self._a[:, 0] * B[:, 2], -self._a[:, 0] * B[:, 1] + self._b[:, 0] * self._turn[:, 0]
        drift[:, 5] = -2.0 * self._a[:, 0] * B[:, 4]
        self._B, self._drift = B, drift
        self._x, self._first = walls._whole, walls._first
        self._lift = self._b * (n[:, None] @ at.U[:, 1:])
        self._known = np.array([known for _, _, known in walls._known])

    def _more(self, X0: Array, X1: Array, sides: Tuple[Array, Array]) -> Array:
        """What the known fields add to the strains (``TaperedWalls._explicit``), linear in them."""
        at, n, d2 = self._at, self._at.n, 2.0 * self._step
        W = [X[s.dofs] for s, X in zip(self._sides, sides)]
        du, turn = ((getattr(self._sides[1], name) @ W[1] - getattr(self._sides[0], name) @ W[0]) / d2 for name in "UN")
        warping, own = at.warping(X0), at.N[:, 5:6] @ X0[at.dofs]
        more = at.Y @ ((sides[1][n:n + 6] - sides[0][n:n + 6]) / d2) + self._Zt @ X0[n:n + 6]
        more[:, :1] += du[:, :1] - self._a * warping[:, 2:3] + self._lift @ X1[at.dofs]
        more[:, 2:3] += at.tangent[:, None] @ du[:, 1:] - self._a * warping[:, 1:2] - 0.5 * self._b * own
        more[:, 5:6] += turn[:, 5:6] - 2.0 * self._a * warping[:, 4:5]
        return np.asarray(more)

    def __call__(self, laminate_id: int, dK: Array, dt: float) -> Tuple[Array, Array]:
        """For the change ``dK`` of the laminate's ``ABD`` and ``dt`` of its thickness, per unit of the parameter."""
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        at = self._at
        # the three sections have the same walls, point by point
        own = (at.laminate == laminate_id)[:, None, None]
        d, thicker = np.where(own, dK, 0.0), np.where(own, dt, 0.0)
        dX0, dX1, de0 = at.derivative(d, thicker)
        w, K, e0 = at.weight, at.K, at.e0
        half = np.sum(w * (_t(de0) @ K @ e0 + 0.5 * _t(e0) @ d @ e0), axis=0)
        dF0 = half + half.T
        if self._zero:
            return dF0, np.zeros((6, 6))
        a = self._a
        others = [s.derivative(d, thicker) for s in self._sides]
        pull, couple, ends = ((q - p) / (2.0 * self._step) for p, q in zip(*(
            s.forces(d @ s.e0 + s.K @ de) for s, (_, _, de) in zip(self._sides, others))))
        dmore = self._more(dX0, dX1, (others[0][0], others[1][0]))
        dknown = dmore + a * _TURN @ de0
        S0, dS0 = K @ e0, d @ e0 + K @ de0
        dS = d @ self._known + K @ dknown + a * (_TURN.T @ dS0)
        rhs = at.scattered(_t(at.U) @ pull - 2.0 * _t(self._turn) @ couple - w * (_t(self._B) @ dS + _t(self._drift) @ dS0))
        rhs[at.n:at.n + 6] = ends - np.sum(w * (_t(at.Z) @ dS + _t(self._Zt) @ dS0), axis=0)
        none, first = np.zeros_like(e0), at.strains(self._first)
        dfirst = at.solve(rhs + at.loads(-d @ first, none, thicker, self._first))
        # the growth of the first solve's field with the moment, and what it adds
        grown, dgrown = at.rates(self._first @ T_RATE), at.rates(dfirst[:at.n + 6] @ T_RATE)
        dS1 = (dS + d @ first + K @ at.strains(dfirst)) @ T_RATE
        rest, across = self._x - self._first, at.scattered(w * (_t(self._lift) @ dS0[:, :1] @ T_RATE))
        dx = dfirst + at.solve(at.loads(-d @ (grown + at.strains(rest)) - K @ dgrown, dS1, thicker, rest) + across)
        added, dadded = at.strains(self._x) + grown, at.strains(dx) + dgrown
        half = np.sum(w * (_t(dS0) @ (self._known + added) + _t(S0) @ (dknown + dadded)), axis=0)
        return dF0, half + half.T
