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
reference axis (R15 section 6a). ``taper_rates`` is refused (P6). Loads uniform or linear
along the beam, in the section frame.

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

from anisotropic_section_model.solid.elements import quadrature, shape
from anisotropic_section_model.solid.mesh import SectionMesh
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


def _engine_rates(initial_curvature: Optional[Sequence[float]]) -> Tuple[float, float, float]:
    """The engine-frame rates ``(k1, k2, k3)`` of ``initial_curvature`` ``(k_X, k_Y, k_Z)``
    (frame B), as ``SolidSectionAnalysis`` takes them; zero when ``None``."""
    if initial_curvature is None:
        return 0.0, 0.0, 0.0
    kX, kY, kZ = (float(v) for v in initial_curvature)
    return -kZ, -kY, -kX


def _value(v: Field, y: float, z: float) -> npt.NDArray[np.float64]:
    return np.asarray(v(y, z) if callable(v) else v, dtype=np.float64)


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
    """

    force: npt.NDArray[np.float64]
    rate: Any = None

    def __post_init__(self) -> None:
        self.force = np.array(self.force, dtype=np.float64).reshape(-1, 3)
        self.rate = (np.zeros_like(self.force) if self.rate is None
                     else np.array(self.rate, dtype=np.float64).reshape(self.force.shape))

    def __add__(self, other: "SectionLoad") -> "SectionLoad":
        return SectionLoad(self.force + other.force, self.rate + other.rate)

    def __mul__(self, s: float) -> "SectionLoad":
        return SectionLoad(s * self.force, s * self.rate)

    __rmul__ = __mul__

    @classmethod
    def pressure(cls, mesh: SectionMesh, p: Union[float, Callable[[float, float], float]],
                 where: Optional[Callable[[float, float], bool]] = None,
                 initial_curvature: Optional[Sequence[float]] = None) -> "SectionLoad":
        """Pressure ``p`` [Pa] on the section's outline, pushing into the material (along
        the inward normal). ``where(y, z)`` picks the edges by their mid-point (default: the
        whole outline; for a hollow section, select the inner or outer surface).

        On a beam with ``initial_curvature`` (frame B, as ``SolidSectionAnalysis``) the
        lateral surface per unit length of the reference axis is ``t x X_x ds`` with
        ``X_x = (sqrt(g), -k1 z, k1 y)``: its in-plane part grows by the metric
        ``sqrt(g) = 1 - y k3 + z k2`` and a twist inclines it, which gives the pressure the
        axial part ``k1 (y t_y + z t_z)``."""
        k1, k2, k3 = _engine_rates(initial_curvature)
        f = np.zeros((mesh.nodes.shape[0], 3))
        for _, nodes in boundary_edges(mesh):
            X = mesh.nodes[list(nodes)]
            mid = X[2] if len(nodes) == 3 else 0.5 * (X[0] + X[1])
            if where is not None and not where(float(mid[0]), float(mid[1])):
                continue
            for s, w in zip(_GAUSS_S, _GAUSS_W):
                if len(nodes) == 3:
                    N = np.array([0.5 * s * (s - 1.0), 0.5 * s * (s + 1.0), 1.0 - s * s])
                    dN = np.array([s - 0.5, s + 0.5, -2.0 * s])
                else:
                    N = np.array([0.5 * (1.0 - s), 0.5 * (1.0 + s)])
                    dN = np.array([-0.5, 0.5])
                y, z = N @ X
                ty, tz = dN @ X
                # outward normal times the surface's Jacobian: t x X_x, the tangent turned
                # clockwise in the plane, scaled by the metric, plus the twist's axial part
                sg = 1.0 - y * k3 + z * k2
                traction = -float(_value(p, y, z)) * np.array([k1 * (y * ty + z * tz), sg * tz, -sg * ty])
                f[list(nodes)] += w * np.outer(N, traction)
        return cls(f)

    @classmethod
    def _volume(cls, mesh: SectionMesh, density: Callable[[int, float, float], npt.NDArray[np.float64]],
                rate: Optional[Callable[[int, float, float], npt.NDArray[np.float64]]] = None,
                initial_curvature: Optional[Sequence[float]] = None) -> "SectionLoad":
        _, k2, k3 = _engine_rates(initial_curvature)
        f = np.zeros((mesh.nodes.shape[0], 3))
        r = np.zeros_like(f)
        for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
            X = mesh.nodes[conn]
            pts, wts = quadrature(kind)
            for pt, w in zip(pts, wts):
                N, dN = shape(kind, *pt)
                y, z = N @ X
                wj = w * np.linalg.det(dN @ X) * (1.0 - y * k3 + z * k2)      # dA sqrt(g)
                f[conn] += wj * np.outer(N, density(e, y, z))
                if rate is not None:
                    r[conn] += wj * np.outer(N, rate(e, y, z))
        return cls(f, r)

    @classmethod
    def body_force(cls, mesh: SectionMesh, b: Field, rate: Optional[Field] = None,
                   initial_curvature: Optional[Sequence[float]] = None) -> "SectionLoad":
        """A body force ``b`` [N/m^3] (a 3-vector, or a function of ``(y, z)``), with its
        change per unit length ``rate`` [N/m^4] along the beam. On a curved or twisted beam
        (``initial_curvature``, frame B) the components are in the turning section frame
        and the volume per unit length of the reference axis carries the metric ``sqrt(g)``;
        a load fixed in space turns in that frame, so give its local rate."""
        return cls._volume(mesh, lambda e, y, z: _value(b, y, z),
                           None if rate is None else (lambda e, y, z: _value(rate, y, z)),
                           initial_curvature)

    @classmethod
    def gravity(cls, mesh: SectionMesh, g: Sequence[float],
                initial_curvature: Optional[Sequence[float]] = None) -> "SectionLoad":
        """Self-weight: the acceleration ``g`` [m/s^2] (a 3-vector in the mesh's axes) times
        each element's density ``rho`` (with the metric on a curved beam, ``body_force``)."""
        gv = np.asarray(g, dtype=np.float64)
        rho = [mesh.materials[m].rho for m in mesh.material_ids]
        return cls._volume(mesh, lambda e, y, z: rho[e] * gv, initial_curvature=initial_curvature)

    @classmethod
    def centrifugal(cls, mesh: SectionMesh, omega: float, axis: Sequence[float],
                    radius: float = 0.0, initial_curvature: Optional[Sequence[float]] = None) -> "SectionLoad":
        """Centrifugal force of a rotation at ``omega`` [rad/s] about an axis of direction
        ``axis`` through the point ``x = -radius`` of the beam axis (``y = z = 0``): the
        body force ``rho omega^2 (r - (r . a) a)``, ``r = (x + radius, y, z)``. Its axial
        part grows along the beam (``rate``); a blade's is ``axis`` normal to ``x``."""
        a = np.asarray(axis, dtype=np.float64)
        a = a / np.linalg.norm(a)
        rho = [mesh.materials[m].rho for m in mesh.material_ids]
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
        return np.array([fx.sum(), (z * fx).sum(), -(y * fx).sum(), fy.sum(), fz.sum(), (y * fz - z * fy).sum()])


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
    """Load-dependent solutions of a straight prismatic section (module docstring).

    Parameters
    ----------
    analysis : SolidSectionAnalysis
        The section (no ``initial_curvature``, no ``taper_rates``).
    """

    def __init__(self, analysis) -> None:
        if getattr(analysis, "taper_rates", None) is not None:
            raise NotImplementedError("loads on a tapered section are not available yet "
                                      "(P6 of the generalised section model): solve the straight section")
        self.analysis = analysis
        self._spectrum = SectionSpectrum(analysis, n_modes=1)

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

    def _state_map(self, rows) -> npt.NDArray[np.float64]:
        """``sum_p rows(k, p) @ eps_p`` as a matrix on states ``z = (g, L g')`` (free
        coordinates), with ``eps = B g + N_x g'`` at quadrature point ``k``."""
        an = self.analysis
        L = self._spectrum.length
        Fg = np.zeros((6, an.n_full))
        Fd = np.zeros((6, an.n_full))
        for k, p in enumerate(an._points):
            R = rows(k, p)
            Fg[:, p.dofs] += R @ p.B
            Fd[:, p.dofs] += R @ p.Nx / L
        return np.hstack([(an.T.T @ Fg.T).T, (an.T.T @ Fd.T).T])

    def _strains(self, z: npt.NDArray[np.float64]) -> List[npt.NDArray[np.float64]]:
        an = self.analysis
        n, L = self._spectrum.n, self._spectrum.length
        g = an.T @ z[:n]
        gd = an.T @ z[n:] / L
        return [p.B @ g[p.dofs] + p.Nx @ gd[p.dofs] for p in an._points]

    @cached_property
    def _force_map(self) -> npt.NDArray[np.float64]:
        """``F = force_map @ z``: the section forces of a state ``z = (g, L g')``."""
        return self._state_map(lambda k, p: p.weight * p.Z.T @ p.C)

    @cached_property
    def _strain_map(self) -> npt.NDArray[np.float64]:
        """``psi = strain_map @ z``: the beam strains of a state, work-conjugate to the
        section forces. Row ``i`` is the mutual strain energy with the central state of unit
        force ``F = e_i``, so on central states ``psi = S F`` exactly (the 6 x 6 is the same
        energy), shear terms included."""
        V = self._spectrum.central_basis
        X = np.linalg.pinv(self._force_map @ V, rcond=1e-10)          # (12, 6): states of unit force
        per_force = [self._strains(V @ X[:, i]) for i in range(6)]
        unit = [np.column_stack(cols) for cols in zip(*per_force)]
        return self._state_map(lambda k, p: p.weight * unit[k].T @ p.C)

    @cached_property
    def _rigid_fit(self) -> npt.NDArray[np.float64]:
        """``(6, n)``: the beam's rigid motion ``c`` of a free warping vector ``g``, the
        mass-weighted fit ``SolidSectionAnalysis`` uses (unit density)."""
        an = self.analysis
        D = an._matrices["D_modes"]
        free = an._free_nodes
        R = an._full_modes[(3 * free[:, None] + np.arange(3)[None, :]).ravel()]
        return np.linalg.pinv(D.T @ R, rcond=1e-12) @ D.T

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
            sol = self._solve(load)
            z0 = self._state(sol, 0.0)
            dz0 = self._state(sol, 0.0, derivative=True)
            g = an.T @ z0[:n]
            stresses = [(p.element, p.y, p.z, p.C @ eps) for p, eps in zip(an._points, self._strains(z0))]
            c = self._rigid_fit @ z0[:n]
            disp = g - an._full_modes @ c
            return LoadResponse(resultant=load.resultant(an.mesh), force_rate=self._force_map @ dz0 / L,
                                strain_offset=self._strain_map @ z0, displacement=disp.reshape(-1, 3),
                                stresses=stresses)
