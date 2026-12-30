# anisotropic_section_model/thin_walled/tapered_walls.py
"""Wall strains of a thin-walled section whose points move sideways along the beam.

A taper changes the strains under given section forces in two ways. The axial forces run along the sloping walls,
so they carry a part of the shear forces and of the torque, and the walls' shear flows carry the rest. And the section's own answer to a bending moment changes along the beam: its warping, its beam strains and
the axial force in each wall, whose rate along the beam the shear flows balance wall by wall.

Both are of first order in the slopes. With ``e0(x)`` the prismatic strains of the section at ``x`` under the forces
that act at ``x = 0``, and ``r' = a t + b n`` the slope of a wall point along and across its wall, the strains
in the wall's own axes gain (R9 section 3.10)::

    eps_xx    du_x/dx - a du_x/ds + b (n . gamma + (r x n) phi)
    gamma_xs  t . du/dx - a eps_ss + b theta
    kappa_xs  -2 dtheta/dx - 2 a kappa_ss

with ``u`` the section's warping and movement in its plane, ``theta = du_n/ds`` and the rates those of a point that
moves with the section. The section's own matrix gives the rest, from the change of the walls' forces along
the beam. The rates are central differences between the sections a small step to either side.

The same solve gives the section's stiffness on the tapered beam (``stiffness_change``, ``thin_walled.taper``).

Public API
----------
wall_slopes, TaperedWalls (``SaintVenantRecovery(slopes=)``, ``SectionStrength.from_thin_walled(slopes=)``).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, List, Mapping, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineGeometry

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

Array = npt.NDArray[np.float64]

__all__ = ["TaperedWalls", "wall_slopes"]

#: how far the fastest section point moves between the station and the sections either side, over the section's size
_STEP = 1e-4
#: change of ``[eps_xx, eps_ss, gamma_xs]`` per radian that the axes turn from ``x`` towards ``s``
_TURN = np.kron(np.eye(2), np.array([[0.0, 0.0, 1.0], [0.0, 0.0, -1.0], [-2.0, 2.0, 0.0]]))


def wall_slopes(start: MidlineGeometry, end: MidlineGeometry, distance: float) -> Dict[int, Tuple[float, float]]:
    """How far each section point moves sideways per metre along the beam: ``{point id: (dy/dx, dz/dx)}``.

    ``start`` and ``end`` are the section at two positions ``distance`` apart, ``end`` further along ``x``, with the
    same point ids and walls, in the same fixed axes (as ``section_taper`` takes them).
    """
    if distance <= 0.0:
        raise ValueError("distance must be positive")
    if set(start.points) != set(end.points) or ([(w.wall_id, w.start, w.end) for w in start.walls]
                                                != [(w.wall_id, w.start, w.end) for w in end.walls]):
        raise ValueError("the two sections must have the same points and walls")
    return {p: (float((end.points[p][0] - a[0]) / distance), float((end.points[p][1] - a[1]) / distance))
            for p, a in start.points.items()}


class TaperedWalls:
    """Wall strains of a ``ThinWalledSectionAnalysis`` on a tapered beam, to first order in the slopes.

    The strains and the laminates are in axes along the lines that the section points follow, so a ply angle is
    measured from the line through its wall point, not from the beam axis.

    Slopes between cuts of a pretwisted beam, both in the same fixed axes, hold the pretwist too: its lines are
    helices. That is right here, where the section forces are given and nothing else counts the pretwist. A stiffness is
    another matter: a section solved with ``taper_rates`` that hold the pretwist must not get ``with_pretwist`` as well.

    Parameters
    ----------
    analysis : ThinWalledSectionAnalysis
        A straight section with ``hoop="deformable"`` and walls that end at the section points.
    slopes : mapping int -> (float, float)
        ``(dy/dx, dz/dx)`` of every section point, from ``wall_slopes`` or by hand. They are linear along a wall.
    """

    def __init__(self, analysis: "ThinWalledSectionAnalysis", slopes: Mapping[int, Sequence[float]]) -> None:
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE, ThinWalledSectionAnalysis, _solve

        analysis._require_straight("the taper of the walls")
        if not analysis.deformable or getattr(analysis, "junctions", "points") != "points":
            raise NotImplementedError('the taper of the walls needs hoop="deformable" and junctions="points"')
        sec = analysis.section
        if set(slopes) != set(sec.points):
            raise ValueError(f"slopes are for points {sorted(slopes)}, the section has {sorted(sec.points)}")
        self.analysis = analysis
        self.slopes = {p: np.asarray(v, dtype=np.float64) for p, v in slopes.items()}
        fastest = max(float(np.abs(v).max()) for v in self.slopes.values())
        self._zero = fastest == 0.0
        self._cache: Dict[Tuple[int, float], Tuple[Array, Array]] = {}
        if self._zero:
            return
        size = float(np.ptp(np.array(list(sec.points.values())), axis=0).max())
        self._step = d = _STEP * size / fastest

        def beside(x: float) -> "ThinWalledSectionAnalysis":
            points = {p: (float(at[0] + x * self.slopes[p][0]), float(at[1] + x * self.slopes[p][1]))
                      for p, at in sec.points.items()}
            return ThinWalledSectionAnalysis(MidlineGeometry(points, sec.walls), analysis.laminates,
                                             n_sub=analysis.n_sub, hoop=analysis.hoop)

        self._sides = (beside(-d), beside(d))
        self._beam_rate = (self._sides[1]._solution["P0"] - self._sides[0]._solution["P0"]) / (2.0 * d)
        nd = analysis.n_law_dof
        rhs = np.zeros((analysis._system.shape[0], 6))
        points = [[p.law for p in an._law_points] for an in (analysis, *self._sides)]
        self._known: List[Tuple[Any, Array, Array]] = []
        self._along: List[float] = []                # the slope of each point along its wall
        pushed: List[Tuple[Array, Array]] = []
        for g, before, after in zip(*points):
            e0, more, a, b, Zt = self._explicit(g, before, after)
            self._known.append((g, e0, more + a * _TURN @ e0))
            self._along.append(a)
            S0 = g.K @ e0
            S = g.K @ more + a * (_TURN.T @ S0 + g.K @ _TURN @ e0)
            pushed.append((S, b * np.outer(g.normal @ g.U_local[1:], S0[0])))
            # the change along the beam of the point's axial force and shear flow, as vectors, and of its twisting couple
            pull, couple, ends = ((q - p) / (2.0 * d) for p, q in zip(*(self._forces(an, q) for an, q in
                                                                       zip(self._sides, (before, after)))))
            B = g.warping_strains(np.eye(len(g.dofs)))
            turn = -0.5 * g.Nx_local[5]
            drift = np.zeros_like(B)
            drift[0], drift[2], drift[5] = -a * B[2], -a * B[1] + b * turn, -2.0 * a * B[4]
            np.add.at(rhs, g.dofs, g.U_local.T @ pull - 2.0 * np.outer(turn, couple)
                      - g.weight * (B.T @ S + drift.T @ S0))
            rhs[nd:nd + 6] -= g.weight * (g.Z.T @ S + Zt.T @ S0) - ends
        x = _solve(analysis._system, rhs)
        # a shear force makes the moment grow along the beam, and with it all that the taper adds under that moment
        self._first = x
        self._growth = x[:nd + 6] @ T_RATE
        rhs[:] = 0.0
        for (g, _, _), (S, across) in zip(self._known, pushed):
            S = (S + g.K @ (g.Z @ x[nd:nd + 6] + g.warping_strains(x[g.dofs]))) @ T_RATE
            grown = g.K @ self._grown(g)
            np.add.at(rhs, g.dofs, g.weight * (across @ T_RATE + g.Nx_local.T @ S - g.warping_strains(np.eye(len(g.dofs))).T @ grown))
            rhs[nd:nd + 6] += g.weight * (g.Y.T @ S - g.Z.T @ grown)
        self._whole = x = x + _solve(analysis._system, rhs)
        self._w, self._psi = x[:nd], x[nd:nd + 6]

    def _grown(self, g) -> Array:
        """The strains at a point of the taper's own field where it grows along the beam."""
        return np.asarray(g.Nx_local @ self._growth[g.dofs] + g.Y @ self._growth[-6:])

    def _added(self, g) -> Array:
        """The strains that the solved part of the taper's field makes at a point."""
        return np.asarray(g.Z @ self._psi + g.warping_strains(self._w[g.dofs]) + self._grown(g))

    @staticmethod
    def _prismatic(an: "ThinWalledSectionAnalysis", g) -> Array:
        sol = an._solution
        return np.asarray(g.strains(sol["P0"], sol["P1"], sol["W0"], sol["W1"]), dtype=np.float64)

    def _forces(self, an: "ThinWalledSectionAnalysis", g) -> Tuple[Array, Array, Array]:
        S = g.weight * g.K @ self._prismatic(an, g)
        t = an.section.tangent(an.section.wall(g.wall_id))
        return np.vstack([S[0], np.outer(t, S[2])]), S[5], g.Y.T @ S

    def _explicit(self, g, before, after) -> Tuple[Array, Array, float, float, Array]:
        """At a point: the prismatic strains, what the known fields add to them, the slope along and across the
        wall, and the axial strain that the sloping wall takes from the beam strains."""
        d, an = self._step, self.analysis
        t, n = an.section.tangent(an.section.wall(g.wall_id)), g.normal
        slope = (after.position - before.position) / (2.0 * d)
        a, b = float(slope @ t), float(slope @ n)
        y, z = g.position
        Zt = np.zeros((6, 6))
        Zt[0, 3:] = b * np.array([n[0], n[1], y * n[1] - z * n[0]])
        W = an._solution["W0"][g.dofs]
        sides = [side._solution["W0"][q.dofs] for side, q in zip(self._sides, (before, after))]
        du = (after.U_local @ sides[1] - before.U_local @ sides[0]) / (2.0 * d)
        turn = (after.Nx_local[5] @ sides[1] - before.Nx_local[5] @ sides[0]) / (2.0 * d)
        warping = g.warping_strains(W)
        more = g.Y @ self._beam_rate + Zt @ an._solution["P0"]
        more[0] += du[0] - a * warping[2] + b * n @ g.U_local[1:] @ an._solution["W1"][g.dofs]
        more[2] += t @ du[1:] - a * warping[1] - 0.5 * b * (g.Nx_local[5] @ W)
        more[5] += turn - 2.0 * a * warping[4]
        return self._prismatic(an, g), more, a, b, Zt

    def flexibility_change(self, plies_along_axis: bool = False) -> Array:
        """How the taper changes the section's strains per unit section force, ``(6, 6)``, engine frame: the first
        order of the walls' strain energy ``int e^T K e ds`` in the slopes, and no more (R9.18).

        With ``plies_along_axis`` the ply angles are measured from the beam axis in the plane of each wall, as the GBT
        section on neighbouring sections takes them: a wall that slides along itself is then the same wall. It is right
        for the terms between extension, bending and twist only.
        """
        F = np.zeros((6, 6))
        if not self._zero:
            for (g, e0, known), a in zip(self._known, self._along):
                F += g.weight * e0.T @ g.K @ (known + self._added(g))
                if plies_along_axis:
                    F += g.weight * a * e0.T @ g.K @ _TURN @ e0
        return F + F.T

    def strains_and_rates(self, wall_id: int, s: float) -> Tuple[Array, Array]:
        """The six wall strains (order ``FULL_WALL_STRAINS``) at distance ``s`` along a wall per unit section force,
        ``(6, 6)``, and their rates along the beam as the balance of the plies' stresses needs them.

        The rates count that the wall widens or narrows: ``N_x' + N_x da/ds + dN_xs/ds = 0``.
        """
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        key = (wall_id, float(s))
        if key in self._cache:
            return self._cache[key]
        an = self.analysis
        g = an.point_at(wall_id, s).law
        if self._zero:
            e0 = self._prismatic(an, g)
            self._cache[key] = (e0, e0 @ T_RATE)
            return self._cache[key]
        w = an.section.wall(wall_id)
        length = an.section.length(w)
        before, after = (side.point_at(wall_id, s / length * side.section.length(w)).law for side in self._sides)
        e0, more, a, _, _ = self._explicit(g, before, after)
        e1 = more + self._added(g) + a * _TURN @ e0
        e = e0 + e1
        widening = float((self.slopes[w.end] - self.slopes[w.start]) @ an.section.tangent(w)) / length
        rate = (self._prismatic(self._sides[1], after) - self._prismatic(self._sides[0], before)) / (2.0 * self._step)
        self._cache[key] = (e, (e0 + e1) @ T_RATE + rate + widening * e0)
        return self._cache[key]

    def unit_field(self, wall_id: int, force: int) -> Callable[[float], Tuple[Array, Array]]:
        """The strains along a wall under one unit section force, and their rates, as functions of ``s``."""
        def field(s: float) -> Tuple[Array, Array]:
            e, rate = self.strains_and_rates(wall_id, s)
            return e[:, force], rate[:, force]

        return field

    def law_strains_at(self, wall_id: int, s: float, forces: npt.ArrayLike) -> Array:
        """The six wall strains at distance ``s`` along a wall under section forces (6,), order ``FORCES``."""
        return np.asarray(self.strains_and_rates(wall_id, s)[0] @ np.asarray(forces, dtype=np.float64))

    def law_strain_rates_at(self, wall_id: int, s: float, forces: npt.ArrayLike) -> Array:
        """Their rates along the beam (``strains_and_rates``)."""
        return np.asarray(self.strains_and_rates(wall_id, s)[1] @ np.asarray(forces, dtype=np.float64))
