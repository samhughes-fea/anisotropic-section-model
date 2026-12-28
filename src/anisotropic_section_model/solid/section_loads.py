# anisotropic_section_model/solid/section_loads.py
"""Loads on the lateral surface and through the volume of a 2D section: ``SectionLoad``
and ``SectionLoads`` (Giavotto's load-dependent solutions).

The central solutions of ``SolidSectionAnalysis`` carry section forces that are constant
along the beam, or (for the shears) linear. A beam loaded along its length (pressure on a
skin, its own weight, centrifugal force) has forces that vary along it, and stresses and
strains the central solutions do not hold: the transverse stress a pressure puts through a
wall, the Poisson strain it gives along the beam, the extension of a tube under internal
pressure. These are the load-dependent solutions, the third solution set of Giavotto et al.
(1983).

Formulation
-----------
With the section's whole displacement ``g(y, z, x)`` and a load ``f(x)`` per unit length
(consistent nodal forces), equilibrium along the beam reads (``solid.spectrum``)::

    E g + G g' - M g'' = f(x)

For a load uniform or linear in ``x`` the solution is a polynomial in ``x``. On the
linearised pencil ``B_ z' = A z + c``, ``z = (g, L g')``, ``c = (0, -f)``, it splits along
the central space at ``lambda = 0`` (``SectionSpectrum.central_basis`` ``V`` with its left
space ``Y``):

- the complement, where ``A`` is invertible, has the polynomial solution ``p0 + x p1``, by
  two solves with the bordered matrix ``[[A, B_ V], [Y^T B_, 0]]``;
- the central part is a 12-dimensional nilpotent system, ``a' = N a + h(x)``, solved by its
  finite power series. Its free constant is fixed by setting the section forces to zero at
  ``x = 0`` (the remaining freedom is a rigid motion of the whole beam).

At ``x = 0`` the load then gives, with no section force:

- ``strain_offset``: the beam strains ``psi_f``, so that ``psi = S F + psi_f``. Beam strains
  are defined by work: ``psi_i`` is the mutual strain energy per unit length with the
  central state of unit force ``F = e_i``, so ``F^T psi`` is the work of the section
  forces and the 6 x 6 holds unchanged. For extension, bending and twist this equals the
  rigid fit of the axial displacement and twist; for the shears it is the
  energy-consistent strain of the Timoshenko 6 x 6, which a kinematic fit is not;
- the 3D stresses and the section's displacement;
- ``force_rate``: ``F'(0)``, which equals ``-resultant`` (beam equilibrium,
  ``F' = T F - r``), a built-in check of both the load vector and the solve.

Load components are in the mesh's axes: ``x`` along the beam, ``(y, z)`` the mesh
coordinates, as ``SolidSectionAnalysis.nodal_warping``.

Scope
-----
Straight, curved and twisted sections. With ``initial_curvature`` the solve runs on the
curved operators and the curved spectrum's central space (its central part is not
nilpotent, but the response at ``x = 0`` needs only ``a_0`` and ``a_1``); give
``SectionLoad`` the same ``initial_curvature`` so the loads are per unit length of the
reference axis (R15 section 6a). With ``taper_rates`` (curved or not) the station's
solution is corrected to first order in the taper: the prismatic station's solution, then
the correction the operators' rates, the fibre tilt and the drift put on it, on the same
first-order equation as the tapered spectrum (``SectionSpectrum``, R13 section 6d), with
the tapered station's forces zero at ``x = 0``; give ``SectionLoad`` the same
``taper_rates`` so a pressure follows the leaning surface and the load's rate the moving
outline (R15 section 6b). Loads uniform or linear along the beam, in the section frame.

Public API
----------
SectionLoad, SectionLoads, LoadResponse, boundary_edges.

References
----------
Giavotto, V., Borri, M., Mantegazza, P., Ghiringhelli, G., Carmaschi, V., Maffioli, G. C.
and Mussi, F. (1983) Anisotropic beam theory and applications. Computers & Structures
16(1-4), 403-413.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import factorial
from functools import cached_property
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.solid.mesh import OutlineEdge, SectionMesh
from anisotropic_section_model.solid.section_analysis import _SLIGHT
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.stage_log import stage

__all__ = ["SectionLoad", "SectionLoads", "LoadResponse", "boundary_edges"]

Field = Union[npt.ArrayLike, Callable[[float, float], npt.ArrayLike]]

#: corners of each edge and its mid-side node, per element type (Gmsh order)
_EDGES: Dict[str, List[Tuple[int, int, Optional[int]]]] = {
    "Q8": [(0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)],
    "T6": [(0, 1, 3), (1, 2, 4), (2, 0, 5)],
    "Q4": [(0, 1, None), (1, 2, None), (2, 3, None), (3, 0, None)],
}
_GAUSS_S, _GAUSS_W = np.polynomial.legendre.leggauss(4)


def boundary_edges(mesh: SectionMesh) -> List[Tuple[int, Tuple[int, ...]]]:
    """Edges on the section's outline: ``(element, nodes)`` with ``nodes`` ``(a, b)`` or
    ``(a, b, mid)``, ``a -> b`` counter-clockwise round the element (so the outward normal
    is the edge direction turned clockwise). An edge whose nodes are all tied (a wall end
    joined to another wall) is inside the section and left out."""
    count: dict = {}
    edges = []
    for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        for a, b, m in _EDGES[kind]:
            nodes = (int(conn[a]), int(conn[b])) + (() if m is None else (int(conn[m]),))
            key = tuple(sorted(nodes[:2]))
            count[key] = count.get(key, 0) + 1
            edges.append((e, nodes, key))
    tied = set(mesh.ties)
    return [(e, nodes) for e, nodes, key in edges if count[key] == 1 and not set(nodes) <= tied]


def _outline(mesh: SectionMesh) -> List[OutlineEdge]:
    """The outline as edges to integrate over: ``(nodes, mid-point, [(w, N, dN), ...])`` with
    ``N`` the shape functions of ``nodes`` at a Gauss point and ``dN`` their derivatives
    counter-clockwise round the material (``boundary_edges``; ``WallMesh.outline``)."""
    own = mesh.outline()
    if own is not None:
        return own
    out: List[OutlineEdge] = []
    for _, nodes in boundary_edges(mesh):
        X = mesh.nodes[list(nodes)]
        points: List[Tuple[float, npt.NDArray[np.float64], npt.NDArray[np.float64]]] = []
        for s, w in zip(_GAUSS_S, _GAUSS_W):
            if len(nodes) == 3:
                N = np.array([0.5 * s * (s - 1.0), 0.5 * s * (s + 1.0), 1.0 - s * s])
                dN = np.array([s - 0.5, s + 0.5, -2.0 * s])
            else:
                N = np.array([0.5 * (1.0 - s), 0.5 * (1.0 + s)])
                dN = np.array([-0.5, 0.5])
            points.append((float(w), N, dN))
        out.append((np.array(nodes, dtype=np.int64), X[2] if len(nodes) == 3 else 0.5 * (X[0] + X[1]), points))
    return out


def _engine_rates(initial_curvature: Optional[Sequence[float]]) -> Tuple[float, float, float]:
    """The engine-frame rates ``(k1, k2, k3)`` of ``initial_curvature`` ``(k_X, k_Y, k_Z)``
    (frame B), as ``SolidSectionAnalysis`` takes them; zero when ``None``."""
    if initial_curvature is None:
        return 0.0, 0.0, 0.0
    kX, kY, kZ = (float(v) for v in initial_curvature)
    return -kZ, -kY, -kX


def _value(v: Field, y: float, z: float) -> npt.NDArray[np.float64]:
    return np.asarray(v(y, z) if callable(v) else v, dtype=np.float64)


def _tapered(mesh: SectionMesh, taper_rates: npt.ArrayLike,
             build: Callable[[SectionMesh, npt.NDArray[np.float64]], "SectionLoad"]) -> "SectionLoad":
    """The load at a tapered beam's station: ``build`` on the station's mesh (given the
    rates, for the terms the lean of the surface adds), with ``rate`` plus the change of the
    nodal forces as the nodes move at ``taper_rates`` (a central difference on moved meshes,
    exact for loads quadratic in the moved coordinates)."""
    import dataclasses

    V = np.asarray(taper_rates, dtype=np.float64)
    if V.shape != mesh.nodes.shape:
        raise ValueError(f"taper_rates must be {mesh.nodes.shape}, got {V.shape}")
    span = mesh.size
    h = 1e-3 * span / max(float(np.abs(V).max()), 1e-300)
    here = build(mesh, V)
    up = build(dataclasses.replace(mesh, nodes=mesh.nodes + h * V), V)
    down = build(dataclasses.replace(mesh, nodes=mesh.nodes - h * V), V)
    change = (up.force - down.force) / (2.0 * h)
    return SectionLoad(here.force, here.rate + change, (here.force - build(mesh, 0.0 * V).force, change))


@dataclass
class SectionLoad:
    """A load per unit length of the beam, as consistent nodal forces on the section mesh.

    Attributes
    ----------
    force : array (n_nodes, 3)
        Nodal forces per unit length [N/m] at ``x = 0``, components ``(x, y, z)`` in the
        mesh's axes (``x`` along the beam).
    rate : array (n_nodes, 3)
        Their change per unit length along the beam [N/m^2] (zero for a uniform load).
    from_taper : pair of arrays (n_nodes, 3), optional
        The parts of ``force`` and ``rate`` that the beam's taper gives (the lean of a loaded
        surface, the growth of the section), as the constructors find them with ``taper_rates``.
        They are taken with the first order of the taper (R15 section 6b). ``None`` for no such part.
    """

    force: npt.NDArray[np.float64]
    rate: Any = None
    from_taper: Any = None

    def __post_init__(self) -> None:
        self.force = np.array(self.force, dtype=np.float64).reshape(-1, 3)
        self.rate = (np.zeros_like(self.force) if self.rate is None
                     else np.array(self.rate, dtype=np.float64).reshape(self.force.shape))
        if self.from_taper is not None:
            self.from_taper = tuple(np.array(f, dtype=np.float64).reshape(self.force.shape) for f in self.from_taper)

    def _parts(self) -> Tuple["SectionLoad", Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]]:
        """The load without what the taper gives it, and that part ``(force, rate)``."""
        f, r = (0.0 * self.force, 0.0 * self.rate) if self.from_taper is None else self.from_taper
        return SectionLoad(self.force - f, self.rate - r), (f, r)

    def __add__(self, other: "SectionLoad") -> "SectionLoad":
        taper = None
        if self.from_taper is not None or other.from_taper is not None:
            taper = tuple(a + b for a, b in zip(self._parts()[1], other._parts()[1]))
        return SectionLoad(self.force + other.force, self.rate + other.rate, taper)

    def __mul__(self, s: float) -> "SectionLoad":
        taper = None if self.from_taper is None else tuple(s * f for f in self.from_taper)
        return SectionLoad(s * self.force, s * self.rate, taper)

    __rmul__ = __mul__

    @classmethod
    def pressure(cls, mesh: SectionMesh, p: Union[float, Callable[[float, float], float]],
                 where: Optional[Callable[[float, float], bool]] = None,
                 initial_curvature: Optional[Sequence[float]] = None,
                 taper_rates: Optional[npt.ArrayLike] = None) -> "SectionLoad":
        """Pressure ``p`` [Pa] on the section's outline, pushing into the material (along
        the inward normal). ``where(y, z)`` picks the edges by their mid-point (default: the
        whole outline; for a hollow section, select the inner or outer surface).

        On a beam with ``initial_curvature`` (frame B, as ``SolidSectionAnalysis``) the
        lateral surface per unit length of the reference axis is ``t x X_x ds`` with
        ``X_x = (sqrt(g), -k1 z, k1 y)``: its in-plane part grows by the metric
        ``sqrt(g) = 1 - y k3 + z k2`` and a twist inclines it, which gives the pressure the
        axial part ``k1 (y t_y + z t_z)``.

        On a tapered beam (``taper_rates``, the nodes' ``dr/dx`` as ``SolidSectionAnalysis``)
        the surface leans by its nodes' rates, ``X_x`` gains ``(0, y', z')``, which gives the
        pressure the axial part ``t_y z' - t_z y'`` (a widening section is pushed toward its
        wide end), and the load's ``rate`` is its change as the outline moves (R15 section
        6b)."""
        picked = []
        for i, (_, mid, _) in enumerate(_outline(mesh)):
            if where is None or where(float(mid[0]), float(mid[1])):
                picked.append(i)
        if taper_rates is not None:
            # the same edges (material surface) on the moved meshes; p is read where they are
            return _tapered(mesh, taper_rates, lambda m, V: cls._pressure(m, p, picked, initial_curvature, V))
        return cls._pressure(mesh, p, picked, initial_curvature, None)

    @classmethod
    def _pressure(cls, mesh: SectionMesh, p, picked, initial_curvature, rates) -> "SectionLoad":
        k1, k2, k3 = _engine_rates(initial_curvature)
        f = np.zeros((mesh.nodes.shape[0], 3))
        chosen = set(picked)
        for i, (nodes, _, points) in enumerate(_outline(mesh)):
            if i not in chosen:
                continue
            X = mesh.nodes[nodes]
            Vn = None if rates is None else rates[nodes]
            for w, N, dN in points:
                y, z = N @ X
                ty, tz = dN @ X
                # outward normal times the surface's Jacobian: t x X_x, the tangent turned
                # clockwise in the plane, scaled by the metric, plus the twist's axial part
                sg = 1.0 - y * k3 + z * k2
                axial = k1 * (y * ty + z * tz)
                if Vn is not None:
                    vy, vz = N @ Vn
                    axial += ty * vz - tz * vy
                traction = -float(_value(p, y, z)) * np.array([axial, sg * tz, -sg * ty])
                f[nodes] += w * np.outer(N, traction)
        return cls(f)

    @classmethod
    def _volume(cls, mesh: SectionMesh, density: Callable[[int, float, float], npt.NDArray[np.float64]],
                rate: Optional[Callable[[int, float, float], npt.NDArray[np.float64]]] = None,
                initial_curvature: Optional[Sequence[float]] = None) -> "SectionLoad":
        _, k2, k3 = _engine_rates(initial_curvature)
        f = np.zeros((mesh.nodes.shape[0], 3))
        r = np.zeros_like(f)
        for e, conn in enumerate(mesh.elements):
            X = mesh.nodes[conn]
            for pt, w in zip(*mesh.element_quadrature(e)):
                N, dN = mesh.element_shape(e, *pt)
                y, z = N @ X
                wj = w * np.linalg.det(dN @ X) * (1.0 - y * k3 + z * k2)      # dA sqrt(g)
                f[conn] += wj * np.outer(N, density(e, y, z))
                if rate is not None:
                    r[conn] += wj * np.outer(N, rate(e, y, z))
        return cls(f, r)

    @classmethod
    def body_force(cls, mesh: SectionMesh, b: Field, rate: Optional[Field] = None,
                   initial_curvature: Optional[Sequence[float]] = None,
                   taper_rates: Optional[npt.ArrayLike] = None) -> "SectionLoad":
        """A body force ``b`` [N/m^3] (a 3-vector, or a function of ``(y, z)``), with its
        change per unit length ``rate`` [N/m^4] along the beam. On a curved or twisted beam
        (``initial_curvature``, frame B) the components are in the turning section frame
        and the volume per unit length of the reference axis carries the metric ``sqrt(g)``;
        a load fixed in space turns in that frame, so give its local rate. On a tapered beam
        (``taper_rates``) the ``rate`` gains the change of the volume as the mesh moves, ``b``
        read at the moved points (R15 section 6b); the same holds for ``gravity`` and
        ``centrifugal``."""
        if taper_rates is not None:
            return _tapered(mesh, taper_rates, lambda m, V: cls.body_force(m, b, rate, initial_curvature))
        return cls._volume(mesh, lambda e, y, z: _value(b, y, z),
                           None if rate is None else (lambda e, y, z: _value(rate, y, z)),
                           initial_curvature)

    @classmethod
    def gravity(cls, mesh: SectionMesh, g: Sequence[float],
                initial_curvature: Optional[Sequence[float]] = None,
                taper_rates: Optional[npt.ArrayLike] = None) -> "SectionLoad":
        """Self-weight: the acceleration ``g`` [m/s^2] (a 3-vector in the mesh's axes) times
        each element's density ``rho`` (with the metric on a curved beam, ``body_force``)."""
        if taper_rates is not None:
            return _tapered(mesh, taper_rates, lambda m, V: cls.gravity(m, g, initial_curvature))
        gv = np.asarray(g, dtype=np.float64)
        rho = [mesh.density(e) for e in range(len(mesh.elements))]
        return cls._volume(mesh, lambda e, y, z: rho[e] * gv, initial_curvature=initial_curvature)

    @classmethod
    def centrifugal(cls, mesh: SectionMesh, omega: float, axis: Sequence[float],
                    radius: float = 0.0, initial_curvature: Optional[Sequence[float]] = None,
                    taper_rates: Optional[npt.ArrayLike] = None) -> "SectionLoad":
        """Centrifugal force of a rotation at ``omega`` [rad/s] about an axis of direction
        ``axis`` through the point ``x = -radius`` of the beam axis (``y = z = 0``): the
        body force ``rho omega^2 (r - (r . a) a)``, ``r = (x + radius, y, z)``. Its axial
        part grows along the beam (``rate``); a blade's is ``axis`` normal to ``x``."""
        if taper_rates is not None:
            return _tapered(mesh, taper_rates,
                            lambda m, V: cls.centrifugal(m, omega, axis, radius, initial_curvature))
        a = np.asarray(axis, dtype=np.float64)
        a = a / np.linalg.norm(a)
        rho = [mesh.density(e) for e in range(len(mesh.elements))]
        w2 = float(omega) ** 2
        ex = np.array([1.0, 0.0, 0.0])

        def at(e: int, y: float, z: float) -> npt.NDArray[np.float64]:
            r = np.array([radius, y, z])
            return rho[e] * w2 * (r - (r @ a) * a)

        return cls._volume(mesh, at, lambda e, y, z: rho[e] * w2 * (ex - a[0] * a), initial_curvature)

    def resultant(self, mesh: SectionMesh) -> npt.NDArray[np.float64]:
        """Load per unit length at ``x = 0`` in the order ``FORCES`` (``N, M_y, M_z, V_y,
        V_z, T``): the axial and transverse forces and the moments about the origin, signed
        so that beam equilibrium reads ``F' = T_RATE F - resultant``."""
        y, z = mesh.nodes[:, 0], mesh.nodes[:, 1]
        fx, fy, fz = self.force.T
        one = mesh.translation
        return np.array([(one * fx).sum(), (z * fx).sum(), -(y * fx).sum(), (one * fy).sum(), (one * fz).sum(),
                         (y * fz - z * fy).sum()])


def _extrapolate(station, near):
    """What the station's value ``station`` becomes with the whole taper, from its value ``near`` with
    ``_SLIGHT`` of it: the first order in the taper."""
    return station + (near - station) / _SLIGHT


@dataclass
class LoadResponse:
    """The section's response to a ``SectionLoad`` at ``x = 0``, with no section force.

    Attributes
    ----------
    resultant : (6,)
        Load per unit length, order ``FORCES`` (``SectionLoad.resultant``).
    force_rate : (6,)
        ``F'(0)`` of the solution: ``-resultant`` (beam equilibrium), to round-off.
    strain_offset : (6,)
        Beam strains ``psi_f`` (order ``STRAINS``) with no section force: ``psi = S F + psi_f``.
    displacement : (n_nodes, 3)
        The section's displacement ``(g_x, g_y, g_z)``, less its mass-weighted rigid fit.
    stresses : list of (element, y, z, stress (6,))
        3D stresses at the quadrature points, Voigt ``[xx, yy, zz, yz, xz, xy]``.
    """

    resultant: npt.NDArray[np.float64]
    force_rate: npt.NDArray[np.float64]
    strain_offset: npt.NDArray[np.float64]
    displacement: npt.NDArray[np.float64]
    stresses: List[Tuple[int, float, float, npt.NDArray[np.float64]]]


class SectionLoads:
    """Load-dependent solutions of a section (module docstring).

    Parameters
    ----------
    analysis : SolidSectionAnalysis
        The section: straight, or solved with ``initial_curvature`` and/or ``taper_rates``
        (a tapered one to first order in the taper, R15 section 6b).
    """

    def __init__(self, analysis) -> None:
        self.analysis = analysis
        self._spectrum = SectionSpectrum(analysis, n_modes=1)
        #: the prismatic station the pencil is built on (``analysis`` unless tapered)
        self._station = self._spectrum.analysis
        self.tapered = self._spectrum.tapered is not None

    # ------------------------------------------------------------------ #
    # Operators
    # ------------------------------------------------------------------ #
    @cached_property
    def _pencil(self):
        s = self._spectrum
        E, G, M = s._ops
        n = s.n
        I = sp.identity(n, format="csr")
        A = sp.bmat([[None, I], [E, G]], format="csr")
        V, Y = s.central_basis, s._left_central
        BV, BY = s._B(V), s._B(Y)
        YBV = BY.T @ V
        K = sp.bmat([[A, sp.csr_matrix(BV)], [sp.csr_matrix(BY.T), None]], format="csc")
        # A's two block rows differ in scale by |E| (an identity over a stiffness): scale the
        # stiffness rows (and the border rows, of the same size) to order one before LU
        scale = 1.0 / max(abs(E).sum(axis=1).max(), 1e-300)
        d = np.concatenate([np.ones(n), np.full(n + V.shape[1], scale)])
        lu = spla.splu((sp.diags(d) @ K).tocsc())
        Ginv = np.linalg.inv(YBV)
        Nc = Ginv @ (Y.T @ (A @ V))
        return A, V, BV, BY, Ginv, Nc, (K.tocsr(), d, lu)

    def _bordered(self, r: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """The complement solution of ``A p = r`` (``Y^T r = 0``): the bordered solve, with
        two steps of iterative refinement on the unscaled matrix."""
        K, d, lu = self._pencil[-1]
        n2 = 2 * self._spectrum.n
        rhs = np.zeros(K.shape[0])
        rhs[:n2] = r
        x = lu.solve(d * rhs)
        for _ in range(2):
            x += lu.solve(d * (rhs - K @ x))
        return x[:n2]

    def _left_project(self, c: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """``c`` less its central part (along ``B_ V``): the right-hand side the complement sees."""
        _, _, BV, _, Ginv, _, _ = self._pencil
        Y = self._spectrum._left_central
        return c - BV @ (Ginv @ (Y.T @ c))

    def _state_map(self, rows, an=None) -> npt.NDArray[np.float64]:
        """``sum_p rows(k, p) @ eps_p`` as a matrix on states ``z = (g, L g')`` (free
        coordinates), with ``eps = B g + N_x g'`` at quadrature point ``k`` of ``an``
        (default the analysis: the tapered station, tilt and drift included)."""
        an = self.analysis if an is None else an
        L = self._spectrum.length
        Fg = np.zeros((6, an.n_full))
        Fd = np.zeros((6, an.n_full))
        for k, p in enumerate(an._energy_points):
            R = rows(k, p)
            Fg[:, p.dofs] += R @ p.B
            Fd[:, p.dofs] += R @ p.Nx / L
        return np.hstack([(an.T.T @ Fg.T).T, (an.T.T @ Fd.T).T])

    def _strains(self, z: npt.NDArray[np.float64]) -> List[npt.NDArray[np.float64]]:
        an = self.analysis
        n, L = self._spectrum.n, self._spectrum.length
        g = an.T @ z[:n]
        gd = an.T @ z[n:] / L
        return [p.B @ g[p.dofs] + p.Nx @ gd[p.dofs] for p in an._energy_points]

    @cached_property
    def _force_map(self) -> npt.NDArray[np.float64]:
        """``F = force_map @ z``: the section forces of a state ``z = (g, L g')``."""
        return self._state_map(lambda k, p: p.weight * p.Z.T @ p.C)

    @cached_property
    def _force_map_station(self) -> npt.NDArray[np.float64]:
        """The force map of the prismatic station (``_force_map`` unless tapered)."""
        if not self.tapered:
            return self._force_map
        return self._state_map(lambda k, p: p.weight * p.Z.T @ p.C, self._station)

    @cached_property
    def _force_map_rate(self) -> npt.NDArray[np.float64]:
        """``d/dx`` of the force map along a tapered beam at fixed material point (per unit
        ``x``, on states ``z``): the area, ``Z`` and the strain operators follow the points
        (``_taper_rates``), and the material changes by its own rate (``C_x``)."""
        from anisotropic_section_model.solid.section_analysis import _taper_rates

        an = self.analysis
        L = self._spectrum.length
        Fg = np.zeros((6, an.n_full))
        Fd = np.zeros((6, an.n_full))
        for p in an._energy_points:
            Z_x, B_x, Nx_x, w_x = _taper_rates(p)
            R = w_x * p.Z.T @ p.C + p.weight * Z_x.T @ p.C
            Fg[:, p.dofs] += R @ p.B + p.weight * p.Z.T @ p.C @ B_x
            Fd[:, p.dofs] += (R @ p.Nx + p.weight * p.Z.T @ p.C @ Nx_x) / L
            if p.C_x is not None:                        # the material's own change
                Rc = p.weight * p.Z.T @ p.C_x
                Fg[:, p.dofs] += Rc @ p.B
                Fd[:, p.dofs] += Rc @ p.Nx / L
        return np.hstack([(an.T.T @ Fg.T).T, (an.T.T @ Fd.T).T])

    @cached_property
    def _strain_map(self) -> npt.NDArray[np.float64]:
        """``psi = strain_map @ z``: the beam strains of a state, work-conjugate to the
        section forces. Row ``i`` is the mutual strain energy with the central state of unit
        force ``F = e_i``, so on central states ``psi = S F`` exactly (the 6 x 6 is the same
        energy), shear terms included. On a tapered section the unit-force states are the
        tapered section's own (``SolidSectionAnalysis.point_strains``, first order)."""
        if self.tapered:
            an = self.analysis
            sol = an._solution
            unit = [an._phi(p, sol["P0"], sol["W0"], sol["W1"]) for p in an._energy_points]
            return self._state_map(lambda k, p: p.weight * unit[k].T @ p.C)
        V = self._spectrum.central_basis
        X = np.linalg.pinv(self._force_map @ V, rcond=1e-10)          # (12, 6): states of unit force
        per_force = [self._strains(V @ X[:, i]) for i in range(6)]
        unit = [np.column_stack(cols) for cols in zip(*per_force)]
        return self._state_map(lambda k, p: p.weight * unit[k].T @ p.C)

    @cached_property
    def _rigid_fit(self) -> npt.NDArray[np.float64]:
        """``(6, n)``: the beam's rigid motion ``c`` of a free warping vector ``g``, the
        mass-weighted fit ``SolidSectionAnalysis`` uses (unit density)."""
        return np.asarray(self.analysis._rigid_fit)

    # ------------------------------------------------------------------ #
    # Solution
    # ------------------------------------------------------------------ #
    def _solve(self, load: SectionLoad):
        an, s = self.analysis, self._spectrum
        if load.force.shape != (an.mesh.nodes.shape[0], 3):
            raise ValueError(f"the load has {load.force.shape[0]} nodes, the mesh {an.mesh.nodes.shape[0]}")
        n, L = s.n, s.length
        _, V, _, _, Ginv, Nc, _ = self._pencil
        f0 = an.T.T @ load.force.ravel()
        f1 = an.T.T @ load.rate.ravel() * L
        c0 = np.concatenate([np.zeros(n), -f0])
        c1 = np.concatenate([np.zeros(n), -f1])
        p1 = self._bordered(-self._left_project(c1))
        p0 = self._bordered(s._B(p1) - self._left_project(c0))
        Y = s._left_central
        h = [Ginv @ (Y.T @ c0), Ginv @ (Y.T @ c1)]
        Fz = self._force_map
        a0 = -np.linalg.lstsq(Fz @ V, Fz @ p0, rcond=1e-10)[0]
        coeffs = [a0]
        for k in range(10):
            nxt = Nc @ coeffs[-1] + (h[k] if k < 2 else 0.0)
            if k >= 2 and np.abs(nxt).max() <= 1e-14 * max(np.abs(np.concatenate(coeffs)).max(), 1e-300):
                break
            coeffs.append(nxt)
        return V, coeffs, p0, p1

    def _series(self, c: List[npt.NDArray[np.float64]], n_terms: int):
        """Taylor coefficients ``z_k = d^k z / d xi^k (0)`` of the solution of
        ``B_ z' = A z + c(xi)`` with ``c_k`` the coefficients of ``c``: the complement by
        top-down bordered solves, the central part ``a' = N a + h`` by its recursion.
        Returns ``(P, Phi, Q)``: ``z_k = V (Phi_k a_0 + Q_k) + P_k`` for the free central
        constant ``a_0``. Exact for a straight section (the series ends); on a curved one the
        central part is truncated at ``n_terms``, an error of order ``(|k| / |lambda|)^n``."""
        s = self._spectrum
        _, V, _, _, Ginv, Nc, _ = self._pencil
        Y = s._left_central
        K = len(c)
        P: List[npt.NDArray[np.float64]] = [np.zeros(2 * s.n) for _ in range(max(K, n_terms) + 1)]
        for k in range(K - 1, -1, -1):
            P[k] = self._bordered(s._B(P[k + 1]) - self._left_project(c[k]))
        h = [Ginv @ (Y.T @ ck) for ck in c]
        m = V.shape[1]
        Phi, Q = [np.eye(m)], [np.zeros(m)]
        for k in range(len(P) - 1):
            Phi.append(Nc @ Phi[-1])
            Q.append(Nc @ Q[-1] + (h[k] if k < K else 0.0))
        return P, Phi, Q

    def _tapered_solve(self, load: SectionLoad, targets=None, first=None, n_out: int = 2):
        """Taylor coefficients of the state at the station of a tapered beam, to first order
        in the taper: ``z = z_0 + z_1`` (module notes, R15 section 6b). ``targets``
        ``(t_0, t)`` set the force map's value at the station, ``F_0 z_0 = t_0`` on the
        prismatic station and ``F (z_0 + z_1) = t`` on the tapered section (default zero):
        an eigenstress ``tau`` adds ``int Z^T tau`` to the stiffness's forces. ``first``
        is the part of the load that is of first order in the taper, ``(f_0, f_1, f_2)`` for
        ``f_0 + x f_1 + x^2 f_2`` (nodal forces, as ``load.force``). It enters the equation of
        ``z_1`` beside the operators' rates: the two may have large resultants that cancel, and
        in ``z_0`` such a part would be carried on to second order alone. Returns ``(z_0, z_1)``, each
        the first ``n_out`` coefficients ``d^k z / d xi^k`` at the station. ``_first_order`` uses it."""
        s = self._spectrum
        n, L = s.n, s.length
        V = s.central_basis
        st = self._station
        E_x, G_x, M_x = s._taper_ops
        dE, dG, dM, Cx_x, Mx_x, _, _ = s._taper_terms
        f0 = st.T.T @ load.force.ravel()
        f1 = st.T.T @ load.rate.ravel() * L
        c0 = [np.concatenate([np.zeros(n), -f0]), np.concatenate([np.zeros(n), -f1])]
        extra = () if first is None else tuple(
            st.T.T @ np.asarray(f, dtype=np.float64).ravel() * w for f, w in zip(first, (1.0, L, 2.0 * L ** 2)))
        nt = 16
        P, Phi, Q = self._series(c0, nt)
        F0 = self._force_map_station
        t0, tt = (np.zeros(6), np.zeros(6)) if targets is None else targets
        a0 = np.linalg.lstsq(F0 @ V, t0 - F0 @ P[0], rcond=1e-10)[0]
        z0 = [V @ (Ph @ a0 + q) + p for p, Ph, q in zip(P, Phi, Q)]
        # the zeroth-order state in the first-order equation (R13 section 6d):
        # E g + G g' - M g'' = f - [x (E_x g + G_x g' - M_x g'') + dE g + dG g' - dM g''
        #                           - Cx_x^T g - Mx_x g']
        CxT = Cx_x.T.tocsr()

        def part(k):
            g, gd, gdd = z0[k][:n], z0[k][n:] / L, z0[k + 1][n:] / L ** 2
            return g, gd, gdd

        c1 = []
        for k in range(len(z0) - 1):
            g, gd, gdd = part(k)
            r = dE @ g + dG @ gd - dM @ gdd - CxT @ g - Mx_x @ gd
            if k >= 1:
                g, gd, gdd = part(k - 1)
                r = r + k * L * (E_x @ g + G_x @ gd - M_x @ gdd)
            if k < len(extra):
                r = r - extra[k]
            c1.append(np.concatenate([np.zeros(n), r]))
        while len(c1) > 1 and not np.any(c1[-1]):
            c1.pop()
        P1, Phi1, Q1 = self._series(c1, nt)
        Ft = self._force_map
        b0 = np.linalg.lstsq(Ft @ V, (tt - t0) - Ft @ P1[0] - (Ft - F0) @ z0[0], rcond=1e-10)[0]
        z1 = [V @ (Ph @ b0 + q) + p for p, Ph, q in zip(P1, Phi1, Q1)]
        return z0[:n_out], z1[:n_out]

    @cached_property
    def _prismatic(self) -> "SectionLoads":
        """The solver of the prismatic station of a tapered section."""
        return SectionLoads(self._station)

    @cached_property
    def _slight(self) -> "SectionLoads":
        """The solver of the section with a small part of its taper (``SolidSectionAnalysis._slight``)."""
        return SectionLoads(self.analysis._slight)

    def _first_order(self, load: SectionLoad, targets=None, first=None, n_out: int = 2):
        """The solution of ``_tapered_solve`` with strictly the first order of the taper: ``(z, z_0, z_s)``, each
        ``n_out`` coefficients: the state, the prismatic station's and that of the slightly tapered section
        ``_slight``, whose rates ``targets`` and ``first`` belong to. A product of two first-order terms
        is left out, as other terms of its size are: on a section stiff along its fibres and soft in
        torsion, some of them without the rest are a large false torque."""
        z0, z1 = self._slight._tapered_solve(load, targets, first, n_out)
        return ([a + b / _SLIGHT for a, b in zip(z0, z1)], z0, [a + b for a, b in zip(z0, z1)])

    def _state(self, sol, xi: float, derivative: bool = False) -> npt.NDArray[np.float64]:
        """State ``z = (g, L g')`` at ``x = xi L`` (or its ``xi``-derivative)."""
        V, coeffs, p0, p1 = sol
        if derivative:
            a = sum(xi ** k / factorial(k) * c for k, c in enumerate(coeffs[1:]))
            return V @ a + p1
        a = sum(xi ** k / factorial(k) * c for k, c in enumerate(coeffs))
        return V @ a + p0 + xi * p1

    def response(self, load: SectionLoad) -> LoadResponse:
        """The response to ``load`` at ``x = 0`` with no section force (``LoadResponse``)."""
        with stage("anisotropic_section_model", "section_loads"):
            an, s = self.analysis, self._spectrum
            n, L = s.n, s.length
            if self.tapered:
                if load.force.shape != (an.mesh.nodes.shape[0], 3):
                    raise ValueError(f"the load has {load.force.shape[0]} nodes, the mesh {an.mesh.nodes.shape[0]}")
                still, part = load._parts()
                small, station = self._slight, self._prismatic
                first = [_SLIGHT * f.ravel() for f in part]
                if small.analysis._map_rate is not None:  # forces on unknowns whose map changes along the beam
                    first[1] = first[1] + small.analysis._map_rate.T @ still.force.ravel()
                (z0, dz0), base, near = self._first_order(still, first=first)
                force_rate = _extrapolate(station._force_map @ base[1] / L,
                                          small._force_map @ near[1] / L + small._force_map_rate @ near[0])
                offset = _extrapolate(station._strain_map @ base[0], small._strain_map @ near[0])
            else:
                sol = self._solve(load)
                z0 = self._state(sol, 0.0)
                dz0 = self._state(sol, 0.0, derivative=True)
                force_rate = self._force_map @ dz0 / L
                offset = self._strain_map @ z0
            g = an.T @ z0[:n]
            stresses = [(p.element, p.y, p.z, p.C @ eps) for p, eps in zip(an._points, self._strains(z0))]
            c = self._rigid_fit @ z0[:n]
            disp = g - an._full_modes @ c
            return LoadResponse(resultant=load.resultant(an.mesh), force_rate=force_rate,
                                strain_offset=offset, displacement=disp.reshape(-1, 3),
                                stresses=stresses)
