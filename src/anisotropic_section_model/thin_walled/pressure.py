# anisotropic_section_model/thin_walled/pressure.py
"""Fluid pressure on the walls of a thin-walled section.

A pressure on a wall is a load ``p n`` per unit area on its mid-line, with ``n`` the wall's normal
(``MidlineGeometry.normal``). A section that deforms in its own plane (``hoop="deformable"``) carries it as
a frame of its walls: they stretch round the section, bend between their joints and hold each other there.
The strains are those of the six section forces' wall law, all six of ``stress_recovery.FULL_WALL_STRAINS``,
so the two add up point by point.

The load per unit length has a resultant ``q`` (order ``FORCES``). None is left where an even pressure acts
all round the section; an uneven one is carried away by shear forces that grow along the beam, and by the
bending they make. With ``F' = T_RATE F - q`` and no section force at ``x = 0`` the section forces are
``F(x) = -x q - x^2 / 2 T_RATE q``, so the solution is a polynomial of degree two along the beam (R2 section
3.22)::

    e_k = Z psi_k + Y psi_k+1 + B w_k + N_x w_k+1 + H w_k+2                     (wall strains)
    int B^T K e_k - int N_x^T K e_k+1 + int H^T K e_k+2 = f_k                   (each unknown)
    int Z^T K e_k - int Y^T K e_k+1                     = F_k                   (beam strains)

with ``k`` the order of the derivative at ``x = 0``, solved from ``k = 2`` down on the section's own matrix.
``H`` is the wall's bending along the beam as its movement in the section plane curves there,
``kappa_xx = -d2 u_n / dx2``, which the section forces alone never call on.

Foam in the cells (``fill``) holds the walls against the pressure: ``thin_walled.foam_fill`` adds it to the matrix.

Pressure on a closed end pushes the section along the beam too. That thrust is part of the axial force and
bending moments which the beam carries, so it is never added here: ``end_thrust`` gives it.

Public API
----------
outside_walls, end_thrust, PressureResponse (``ThinWalledSectionAnalysis.pressure``), BeamPressure
(``ThinWalledSection.pressure``).
"""

from __future__ import annotations

import functools
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Mapping, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineGeometry

if TYPE_CHECKING:
    from anisotropic_section_model.thin_walled.foam_fill import FillStress

Array = npt.NDArray[np.float64]
#: a pressure [Pa]: a number, or a function of the position ``(y, z)`` on the wall's mid-line
WallPressure = Union[float, Callable[[float, float], float]]

__all__ = ["BeamPressure", "PressureResponse", "end_thrust", "outside_walls"]


def _outer_loop(section: MidlineGeometry) -> List[Tuple[int, int]]:
    """The walls met on a walk round the outside of the section, ``(wall id, direction)``, with the outside
    on the left: ``direction`` is 1 along the wall and -1 against it. A wall with the outside on both its
    sides, as a fin or the walls of an open section, is met twice."""
    if section.n_components > 1:
        raise ValueError(f"section {section.section_id}: its walls are not joined into one piece")
    out: Dict[int, List[Tuple[float, int, int, int]]] = {p: [] for p in section.points}
    for w in section.walls:
        t = section.tangent(w)
        out[w.start].append((float(np.arctan2(t[1], t[0])), w.wall_id, 1, w.end))
        out[w.end].append((float(np.arctan2(-t[1], -t[0])), w.wall_id, -1, w.start))
    for legs in out.values():
        legs.sort()
    # the lowest point (of these the first in y) is on the outside, and a walk that leaves it along the leg with
    # the largest angle, in [0, pi), has the outside on its left
    first = min(section.points, key=lambda p: (float(section.points[p][1]), float(section.points[p][0])))
    _, wall, way, at = out[first][-1]
    begin, loop = (wall, way), [(wall, way)]
    while True:
        # the leg next to the one it came in on, clockwise, keeps the same region on the left
        legs = out[at]
        i = next(k for k, leg in enumerate(legs) if leg[1] == wall)
        _, wall, way, at = legs[i - 1]
        if (wall, way) == begin:
            return loop
        loop.append((wall, way))


def outside_walls(section: MidlineGeometry) -> Dict[int, float]:
    """The walls with the outside of the section on one side: ``{wall id: 1.0 or -1.0}``, the sign that turns
    each wall's normal inward.

    A pressure ``p`` round the outside of the section is ``{k: s * p for k, s in outside_walls(section).items()}``.
    Webs between two cells are left out, and so are walls with the outside on both sides (fins, and every wall of
    an open section), which an even pressure does not load.
    """
    side: Dict[int, float] = {}
    for wall, way in _outer_loop(section):
        side[wall] = side.get(wall, 0.0) - way            # the left is the normal's side
    return {w.wall_id: side[w.wall_id] for w in section.walls if side.get(w.wall_id)}


def end_thrust(section: MidlineGeometry, p: float) -> Array:
    """Section forces (6,), order ``FORCES``, that a pressure ``p`` round the outside puts on a closed end:
    ``[-p A, -p int z dA, p int y dA, 0, 0, 0]`` over the area ``A`` inside the section's outer mid-lines.

    Part of the axial force and moments of the beam. Add it to them where the end is closed and the pressure
    acts on it, and leave it out where the axial force given has it already. For pressure inside, give ``-p``.
    """
    A = Sy = Sz = 0.0
    for wall, way in _outer_loop(section):
        a, b = section.endpoints(section.wall(wall))
        if way < 0:
            a, b = b, a
        cross = float(b[0] * a[1] - a[0] * b[1])          # the walk is clockwise: the outside is on its left
        A += 0.5 * cross
        Sy += cross * float(a[0] + b[0]) / 6.0
        Sz += cross * float(a[1] + b[1]) / 6.0
    return np.array([-p * A, -p * Sz, p * Sy, 0.0, 0.0, 0.0])


@dataclass(frozen=True)
class PressureResponse:
    """A section under pressure, with no section force at ``x = 0`` (``ThinWalledSectionAnalysis.pressure``).

    Attributes
    ----------
    resultant : ndarray (6,)
        Load per unit length about the section's origin, order ``FORCES`` (as
        ``solid.LoadResponse.resultant``): the beam's equilibrium is ``F' = T_RATE F - resultant``.
    strain_offset : ndarray (6,)
        Beam strains with no section force, order ``STRAINS``: ``psi = flexibility @ F + strain_offset``.
    """

    analysis: Any = field(repr=False)
    pressures: Dict[int, Union[float, Callable[[float, float], float]]] = field(repr=False)
    resultant: Array
    strain_offset: Array
    #: derivatives of the beam strains and of the section's unknowns along the beam at ``x = 0``
    _psi: List[Array] = field(repr=False)
    _w: List[Array] = field(repr=False)
    #: the analysis that the unknowns are of: ``analysis``, or one with finer walls round a foam fill
    _solved: Any = field(init=False, repr=False)
    #: lengths at the start and end of a wall inside a joint at the edge of a foam fill (``foam_fill.buried_ends``)
    _buried: Dict[int, Any] = field(init=False, repr=False)
    #: the cells with foam in them (``foam_fill.FilledCell``)
    _cells: List[Any] = field(init=False, repr=False)

    def __post_init__(self) -> None:
        object.__setattr__(self, "_solved", self.analysis)
        object.__setattr__(self, "_buried", {})
        object.__setattr__(self, "_cells", [])

    def _clear(self, wall_id: int, s: float) -> float:
        """``s``, or inside a joint beside foam the distance of the joint's face, where the wall bends most."""
        d0, d1 = self._buried.get(wall_id, (0.0, 0.0))[:2]
        size = self.analysis.section.length(self.analysis.section.wall(wall_id))
        if d0 + d1 < size and 0.0 <= s <= size:
            # just clear of the face, for the element outside the joint
            s = min(max(s, d0 + 1e-9 * size if d0 else 0.0), size - d1 - 1e-9 * size if d1 else size)
        return s

    def _field_about(self, wall_id: int, s: float) -> Tuple[Callable[[float], Tuple[Array, Array]], Tuple[float, float]]:
        """The strains and their rates along the beam as one polynomial along the wall, and the interval round ``s``
        where it holds: the element that they were solved on, moved on to ``s`` where that is inside a joint."""
        on = self._clear(wall_id, s)
        ends = self._solved._breaks[wall_id]
        k, _ = self._solved._element_at(wall_id, on)

        def field(at: float) -> Tuple[Array, Array]:
            g = self._solved.point_at(wall_id, min(max(at + on - s, float(ends[k])), float(ends[k + 1]))).law
            return _strains(g, self._psi, self._w, 0), _strains(g, self._psi, self._w, 1)

        return field, (float(ends[k]) - on + s, float(ends[k + 1]) - on + s)

    def law_strains_at(self, wall_id: int, s: float) -> Array:
        """All six wall strains ``[eps_xx, eps_ss, gamma_xs, kappa_xx, kappa_ss, kappa_xs]`` (order
        ``stress_recovery.FULL_WALL_STRAINS``) at distance ``s`` along a wall. Add
        ``ThinWalledSectionAnalysis.law_strains_at`` for the section forces. Inside a joint beside a foam fill they are
        those at the joint's face."""
        return _strains(self._solved.point_at(wall_id, self._clear(wall_id, s)).law, self._psi, self._w, 0)

    def law_strain_rates_at(self, wall_id: int, s: float) -> Array:
        """Rate of ``law_strains_at`` along the beam: zero where the pressure has no resultant."""
        return _strains(self._solved.point_at(wall_id, self._clear(wall_id, s)).law, self._psi, self._w, 1)

    def pressure_at(self, wall_id: int, s: float) -> float:
        """Pressure along the wall's normal at distance ``s`` along it."""
        a, _ = self.analysis.section.endpoints(self.analysis.section.wall(wall_id))
        p = a + s * self.analysis.section.tangent(self.analysis.section.wall(wall_id))
        return _value(self.pressures.get(wall_id, 0.0), p)

    def faces_at(self, wall_id: int, s: float) -> Tuple[Any, Any]:
        """What is known of the stress on a wall's bottom and top face at distance ``s`` along it, ``(tau_sn, sigma_nn, d tau_sn/ds)``
        or ``None`` each, for the plies' interlaminar stresses (``stress_recovery.through_thickness``).

        A pressure acts on the face it pushes on. A wall with foam on one side starts at its other face, and one with foam on both sides
        takes the foam's stress on each, no nearer to a corner of the foam than the wall is thick."""
        p = self.pressure_at(wall_id, s)
        free = (0.0, -max(p, 0.0), 0.0), (0.0, -max(-p, 0.0), 0.0)
        foam = self._foam.get(wall_id, {})
        if len(foam) < 2:
            return (None, free[1]) if 0 in foam else (free[0], None)
        at = self._clear(wall_id, s)
        return tuple((float(np.interp(at, f[0], f[1])), float(np.interp(at, f[0], f[2])) + q[1], float(np.interp(at, f[0], f[3])))
                     for f, q in zip((foam[0], foam[1]), free))  # type: ignore[return-value]

    @functools.cached_property
    def _foam(self) -> Dict[int, Dict[int, Tuple[Array, Array, Array, Array]]]:
        """``{wall id: {0 for the bottom face, 1 for the top: (s, tau_sn, sigma_nn, d tau_sn/ds)}}`` of the walls beside foam."""
        out: Dict[int, Dict[int, Tuple[Array, Array, Array, Array]]] = {}
        section = self.analysis.section
        for f in self.fill_stresses() if self._cells else []:
            for k in np.unique(f.wall):
                w = section.wall(int(k))
                t, n = section.tangent(w), section.normal(w)
                z = self.analysis.laminates[w.laminate_id].interfaces
                on = np.flatnonzero(f.wall == k)
                clear = on[f.to_corner[on] >= min(float(z[-1] - z[0]), 0.5 * float(f.to_corner[on].max()))]
                s = (f.position[clear] - section.endpoints(w)[0]) @ t
                clear, s = clear[np.argsort(s)], np.sort(s)
                yy, zz, yz = f.stress[clear][:, 1:4].T
                tau = t[0] * n[0] * yy + t[1] * n[1] * zz + (t[0] * n[1] + t[1] * n[0]) * yz
                normal = n[0]**2 * yy + n[1]**2 * zz + 2.0 * n[0] * n[1] * yz
                rate = np.gradient(tau, s) if len(s) > 1 else np.zeros(1)
                out.setdefault(int(k), {})[0 if f.normal[on[0]] @ n > 0.0 else 1] = (s, tau, normal, rate)
        return out

    def fill_stresses(self) -> List[FillStress]:
        """Stresses in the foam (``fill``) from the pressure, one ``foam_fill.FillStress`` for each filled cell, on the foam's edge.

        They are those of the pressure alone at ``x = 0``. Section forces stretch the foam along the beam as well: add ``E_foam`` times
        their axial strain to ``xx``. Within about half a wall thickness of a corner (``to_corner``) the stress grows
        without limit as the points get closer, as in any sharp notch: leave those points out."""
        from anisotropic_section_model.thin_walled.foam_fill import edge_stress

        if not self._cells:
            raise ValueError("no cell of this section has foam in it: give pressure(fill=)")
        return [edge_stress(self._solved, cell, self._w[0], self._psi[0]) for cell in self._cells]

    def beam(self, reference: Sequence[float] = (0.0, 0.0)) -> "BeamPressure":
        """This response as the beam sees it, in the public frame B about ``reference`` (X, Y)."""
        from anisotropic_section_model import axes
        from anisotropic_section_model.thin_walled.section_analysis import translation_matrix

        X, Y = float(reference[0]), float(reference[1])
        P = translation_matrix(Y, X)                      # engine (y, z) = B's (Y, X)
        return BeamPressure(np.asarray(axes.from_engine(np.linalg.solve(P.T, self.resultant)), dtype=np.float64),
                            np.asarray(axes.from_engine(P @ self.strain_offset), dtype=np.float64), (X, Y), self)


def _value(p: WallPressure, at: Array) -> float:
    return float(p(float(at[0]), float(at[1]))) if callable(p) else float(p)


def _strains(g, psi: List[Array], w: List[Array], k: int) -> Array:
    """``e_k`` at a point: see the module docstring."""
    e = g.Z @ psi[k] + g.Y @ psi[k + 1] + g.warping_strains(w[k][g.dofs]) + g.Nx_local @ w[k + 1][g.dofs]
    e[3] -= g.normal @ (g.U_local[1:] @ w[k + 2][g.dofs])
    return np.asarray(e, dtype=np.float64)


def solve(analysis: Any, pressures: Mapping[int, WallPressure], fill: Any = None) -> PressureResponse:
    """The response of ``analysis`` to ``pressures``, with foam in its cells or hollow (``ThinWalledSectionAnalysis.pressure``)."""
    from anisotropic_section_model.thin_walled.foam_fill import buried_ends, fill_matrix, filled_cells, finer_walls
    from anisotropic_section_model.thin_walled.section_analysis import T_RATE, _solve

    asked, sec = analysis, analysis.section
    unknown = sorted(set(pressures) - {w.wall_id for w in sec.walls})
    if unknown:
        raise ValueError(f"no walls {unknown} in section {sec.section_id}")
    cells = [] if fill is None else filled_cells(analysis, fill)
    buried = buried_ends(analysis, cells) if cells else {}
    if cells:
        analysis = finer_walls(analysis, cells, buried)
    nd = analysis.n_law_dof
    load, q = np.zeros(nd), np.zeros(6)
    for g in (p.law for p in analysis._gauss_points):
        if g.wall_id not in pressures:
            continue
        force = g.weight * _value(pressures[g.wall_id], g.position) * g.normal
        np.add.at(load, g.dofs, g.U_local[1:].T @ force)
        q += np.array([0.0, 0.0, 0.0, force[0], force[1], g.position[0] * force[1] - g.position[1] * force[0]])

    points = [p.law for p in analysis._law_points]
    psi, w = [np.zeros(6) for _ in range(6)], [np.zeros(nd) for _ in range(6)]
    forces = [np.zeros(6), -q, -T_RATE @ q]
    system = analysis._system
    if cells:
        bed = np.zeros(system.shape)
        bed[:nd + 6, :nd + 6] = fill_matrix(analysis, cells, buried)
        system = system + bed if isinstance(system, np.ndarray) else (system + sp.csr_matrix(bed)).tocsr()
    for k in (2, 1, 0) if np.any(np.abs(q) > 1e-13 * np.abs(load).sum()) else (0,):
        rhs = np.zeros(system.shape[0])
        if k == 0:
            rhs[:nd] = load
        rhs[nd:nd + 6] = forces[k]
        for g in points:
            # what the higher derivatives, known by now, put into the strains of this one, and their own share
            higher = _strains(g, psi, w, k)
            next1, next2 = _strains(g, psi, w, k + 1), _strains(g, psi, w, k + 2) if k == 0 else None
            stress, stress1 = g.K @ higher, g.K @ next1
            row = g.B_local.T @ stress - g.Nx_local.T @ stress1
            if next2 is not None:
                row -= g.U_local[1:].T @ g.normal * float((g.K @ next2)[3])
            np.add.at(rhs, g.dofs, -g.weight * row)
            rhs[nd:nd + 6] -= g.weight * (g.Z.T @ stress - g.Y.T @ stress1)
        x = _solve(system, rhs[:, None])[:, 0]
        w[k], psi[k] = x[:nd], x[nd:nd + 6]

    # beam strains work-conjugate to the section forces, as the flexibility's
    sol = analysis._solution
    offset = np.zeros(6)
    for g in points:
        unit = g.strains(sol["P0"], sol["P1"], sol["W0"], sol["W1"])
        offset += g.weight * unit.T @ g.K @ _strains(g, psi, w, 0)
    out = PressureResponse(asked, dict(pressures), q, offset, psi, w)
    object.__setattr__(out, "_solved", analysis)
    object.__setattr__(out, "_buried", buried)
    object.__setattr__(out, "_cells", cells)
    return out


@dataclass(frozen=True)
class BeamPressure:
    """A section under pressure as the beam sees it, in the public frame B (``ThinWalledSection.pressure``).

    Attributes
    ----------
    resultant : ndarray (6,)
        Load per unit length ``[F_X, F_Y, N, M_X, M_Y, M_Z]`` about ``reference`` (``axes.FORCES``). Give it to
        the beam as its distributed load.
    strain_offset : ndarray (6,)
        Beam strains with no section force (``axes.STRAINS``): ``psi = K^-1 F + strain_offset`` with ``K`` the
        section's ``timoshenko_stiffness`` about ``reference``.
    reference : tuple of float
        ``(X, Y)`` of the reference point.
    response : PressureResponse
        The engine's solution, for ``SaintVenantRecovery`` and ``SectionStrength.from_thin_walled(loads=)``.
    """

    resultant: Array
    strain_offset: Array
    reference: Tuple[float, float]
    response: PressureResponse = field(repr=False)
