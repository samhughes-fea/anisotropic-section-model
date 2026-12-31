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

Public API
----------
wall_slopes, TaperedWalls (``SaintVenantRecovery(slopes=)``, ``SectionStrength.from_thin_walled(slopes=)``).
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Any, Callable, Dict, Iterator, Mapping, Sequence, Tuple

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
        A straight section with ``hoop="deformable"``. With ``junctions="faces"`` the slopes are still those of the section
        points as given; the walls' faces follow them.
    slopes : mapping int -> (float, float)
        ``(dy/dx, dz/dx)`` of every section point, from ``wall_slopes`` or by hand. They are linear along a wall.
    """

    def __init__(self, analysis: "ThinWalledSectionAnalysis", slopes: Mapping[int, Sequence[float]]) -> None:
        from anisotropic_section_model.thin_walled.junctions import shared_joints
        from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis, _solve

        analysis._require_straight("the taper of the walls")
        if not analysis.deformable:
            raise NotImplementedError('the taper of the walls needs hoop="deformable"')
        sec = analysis._drawn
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

        joints = None
        if analysis.junctions == "faces":                      # both sides keep this section's joints
            joints = analysis._shared or shared_joints([(sec, analysis.laminates)], 0)

        def beside(x: float) -> "ThinWalledSectionAnalysis":
            points = {p: (float(at[0] + x * self.slopes[p][0]), float(at[1] + x * self.slopes[p][1]))
                      for p, at in sec.points.items()}
            side = ThinWalledSectionAnalysis(MidlineGeometry(points, sec.walls, touching=sec.touching), analysis.laminates,
                                             n_sub=analysis.n_sub, hoop=analysis.hoop, junctions=analysis.junctions)
            return side if joints is None else side._joined_as(joints, analysis)

        self._sides = (beside(-d), beside(d))
        self._beam_rate = (self._sides[1]._solution["P0"] - self._sides[0]._solution["P0"]) / (2.0 * d)
        nd = analysis.n_law_dof
        rhs = np.zeros((analysis._system.shape[0], 6))
        points = [[p.law for p in an._gauss_points + an._foot_points] for an in (analysis, *self._sides)]
        for g, before, after in zip(*points):
            e0, more, a, b, Zt = self._explicit(g, before, after)
            S0 = g.K @ e0
            S = g.K @ more + a * (_TURN.T @ S0 + g.K @ _TURN @ e0)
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
        for g, more, sheared in self._across():
            S0, S = (g.K @ self._prismatic(analysis, g))[2], g.K[2, 2] * more
            np.add.at(rhs, g.dofs, -g.weight * (np.outer(g.B_local[2], S) + np.outer(sheared[6:], S0)))
            rhs[nd:nd + 6] -= g.weight * (np.outer(g.Z[2], S) + np.outer(sheared[:6], S0))
        for side, sign in zip(self._sides, (-1.0, 1.0)):       # what the skins carry across, where they touch on that side
            for g in (p.law for p in side._contact_points):
                np.add.at(rhs, g.dofs, sign * g.weight / (2.0 * d) * (g.Nx_local.T @ g.K @ self._prismatic(side, g)))
        x = _solve(analysis._system, rhs)
        self._w, self._psi = x[:nd], x[nd:nd + 6]

    def _across(self) -> Iterator[Tuple[Any, Array, Array]]:
        """The lines across skins that touch (``skin_contact``): each with what the known fields add to its shear, and
        the shear ``(6 + e,)`` that the slopes make of the beam strains and of the line's unknowns. A line whose ends
        follow the slope ``r`` shears by ``r . (u_b - u_a) / l`` more, and by ``-2 (r . t) eps_xx`` as it is not square to them."""
        an, sol = self.analysis, self.analysis._solution
        lines = [q._lines_across(an._contacts) for q in (self._sides[0], an, self._sides[1])]
        for before, line, after in zip(*lines):
            p, q, r = (an_._across(*at).law for an_, at in zip((self._sides[0], an, self._sides[1]), (before, line, after)))
            a, b = line[0].law, line[1].law
            slope = (r.position - p.position) / (2.0 * self._step)
            across = b.position - a.position
            length = float(np.linalg.norm(across))
            t = across / length
            sheared = np.zeros(6 + len(q.dofs))
            sheared[:6] = -(slope @ t) * (a.Z[0] + b.Z[0])
            for end, sign in ((a, -1.0), (b, 1.0)):
                np.add.at(sheared, 6 + np.searchsorted(q.dofs, end.dofs), sign / length * slope @ end.U_local[1:])
            # of the skins' axial strain, what their warping's growth along the beam adds to ``Z``
            stretch = sum(self._prismatic(an, end)[0] - end.Z[0] @ sol["P0"] for end in (a, b))
            u, v = (g.U_local[1:] @ side._solution["W0"][g.dofs] for g, side in zip((p, r), self._sides))
            more = (t @ (v - u) / (2.0 * self._step) + sheared[:6] @ sol["P0"] + sheared[6:] @ sol["W0"][q.dofs]
                    - (slope @ t) * stretch)
            yield q, more, sheared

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
        more[0] += du[0] - a * warping[2]
        more[2] += t @ du[1:] - a * warping[1] - 0.5 * b * (g.Nx_local[5] @ W)
        more[5] += turn - 2.0 * a * warping[4]
        return self._prismatic(an, g), more, a, b, Zt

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
        # the lines beside the section run through the same place in the same element: a wall that ends at a face
        # does not grow in proportion to the distance between its section points
        ends = [np.asarray(q.element_ends(wall_id)) for q in (self._sides[0], an, self._sides[1])]
        before, after = (side.point_at(wall_id, float(np.interp(s, ends[1], at))).law
                         for side, at in zip(self._sides, (ends[0], ends[2])))
        e0, more, a, _, _ = self._explicit(g, before, after)
        e = e0 + more + g.Z @ self._psi + g.warping_strains(self._w[g.dofs]) + a * _TURN @ e0
        k = int(np.clip(np.searchsorted(ends[1], s, side="right"), 1, len(ends[1]) - 1))
        sizes = [at[k] - at[k - 1] for at in ends]
        widening = float((sizes[2] - sizes[0]) / (2.0 * self._step * sizes[1]))
        rate = (self._prismatic(self._sides[1], after) - self._prismatic(self._sides[0], before)) / (2.0 * self._step)
        self._cache[key] = (e, e0 @ T_RATE + rate + widening * e0)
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
