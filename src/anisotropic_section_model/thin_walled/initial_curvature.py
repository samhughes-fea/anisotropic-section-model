# anisotropic_section_model/thin_walled/initial_curvature.py
"""Initial twist and curvature of a thin-walled section.

``ThinWalledSectionAnalysis(initial_curvature=)`` solves the section of a beam whose frame
turns along the span at the rates ``k = (k1, k2, k3)`` (engine frame: pretwist ``k1`` about
``x``, curvatures ``k2``, ``k3``). This module builds that solution. The derivation and the
checks against the 2D solid section are in ``docs/r/R12_initial_curvature.md`` (section 8).

Ring
----
On a straight beam the walls' hoop strains are free (``N_ss = M_ss = 0``, the wall law of
``wall_law``). On a twisted or curved beam they are not: the shear flow on a twisted wall and
the axial stress on a curved one push the walls across their plane, and the section
distorts against the walls' hoop bending (Karman's ovalisation of a curved tube; the
torsional softening of a twisted closed cell). So here the walls' mid-lines also move in the
section plane, as a ring of frame elements (``RING_ELEMENTS`` per wall element; axial ``u_s``
linear, normal ``u_n`` cubic, nodes ``(u_y, u_z, theta)``), and each wall takes its full
6 x 6 ``ABD`` with ``eps_ss = du_s/ds`` and ``kappa_ss = -d2u_n/ds2``. The ring's rigid
motions are the beam's own, so its mean translation and rotation over the wall area are
held at zero, as the rigid modes of the warping.

Wall strains
------------
A wall point at ``rho = (y, z)`` with tangent ``t``, normal ``n = e_x x t = (-t_z, t_y)``,
``r_t = rho . t`` and ``r_n = rho . n`` lies on a helix of the pretwisted beam. Its strains,
along the wall surface (``e_1 = e_x + k1 r_t n``, ``t``), are those of the straight section
plus, to first order in the rates times the section size::

    eps_xx   += k1 (r_t^2 phi + r_t (n . gamma) + r_n dw/ds) + k2 u_z - k3 u_y
    gamma_xs += k1 (r_n eps_ss + r_t beta - u_n) + (k3 t_y - k2 t_z) w
    kappa_xx += k1 (dw/ds + r_n phi + r_n kappa_xs) - (k2 t_z - k3 t_y) beta
    kappa_xs += k1 (eps_ss + r_n kappa_ss)

with ``gamma = (gamma_xy, gamma_xz)``, ``u = (u_y, u_z)`` the ring displacement and
``beta = du_n/ds``; the ring's own rates add ``gamma_xs += du_s/dx`` and
``kappa_xs -= 2 dbeta/dx``. The metric ``sqrt(g) = 1 - y k3 + z k2`` divides the strains that
carry ``d/dx`` and weights the area. They are the solid section's strains (Hodges 2006;
``solid.section_analysis._curved``) taken through a Kirchhoff wall.

Saint-Venant solution
---------------------
With the forces turning with the frame, ``F' = T_k F`` (``solid.section_analysis._rate_map``),
the warping, ring and strains of unit forces solve the solid section's Sylvester system::

    S X - N1 X T_k - N2 X T_k^2 = J,   N1 = -(N - N^T)

with ``S`` the saddle matrix of ``[w, u, psi]`` for the operators ``Op0 = [B, R, Z]``,
``N = int Op0^T K Op1`` and ``N2 = int Op1^T K Op1`` for ``Op1 = [N_x, R_x, Y]``. The
flexibility is ``int (Op0 X + Op1 X T_k)^T K (Op0 X + Op1 X T_k)``.

The ring also changes the straight section a little (its hoop strains are no longer free
where the walls' Poisson contractions do not fit together, and ``du_s/dx`` acts through
``M' = V``). So that zero rates give the straight section bit for bit, the stiffness is the
straight one plus the change of this model from zero rates to ``k`` (``curved_stiffness``).

Not modelled: the transverse shear of the ring walls (sandwich walls distort more than the
Kirchhoff ring lets them) and ply-level terms of laminated walls that the wall law (``ABD``)
does not see. R12 section 8 measures both.

Public API
----------
RING_ELEMENTS, curved_stiffness, curved_stiffness_derivative.
"""

from __future__ import annotations

from typing import TYPE_CHECKING, Dict, List, Optional, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from anisotropic_section_model.solid.section_analysis import T_RATE, _rate_map, _solve_rate_system

if TYPE_CHECKING:  # pragma: no cover
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

__all__ = ["RING_ELEMENTS", "curved_stiffness", "curved_stiffness_derivative"]

#: ring frame elements per wall element of the warping mesh
RING_ELEMENTS = 2
_GAUSS = np.polynomial.legendre.leggauss(4)
_KEPT = [0, 2, 3, 5]      # the straight section's wall strains in the 6-strain order


def _hermite(xi: float, le: float) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Cubic Hermite values, first and second derivatives on ``[0, le]`` at ``s = xi le``."""
    H = np.array([1 - 3 * xi**2 + 2 * xi**3, le * (xi - 2 * xi**2 + xi**3), 3 * xi**2 - 2 * xi**3,
                  le * (-xi**2 + xi**3)])
    dH = np.array([(-6 * xi + 6 * xi**2) / le, 1 - 4 * xi + 3 * xi**2, (6 * xi - 6 * xi**2) / le,
                   -2 * xi + 3 * xi**2])
    d2H = np.array([(-6 + 12 * xi) / le**2, (-4 + 6 * xi) / le, (6 - 12 * xi) / le**2, (-2 + 6 * xi) / le])
    return H, dH, d2H


_Point = Tuple[npt.NDArray[np.int64], npt.NDArray[np.float64], npt.NDArray[np.float64], float, npt.NDArray[np.float64]]


def _shape_matrix(rows, cols, vals, n: int) -> sp.csr_matrix:
    if not rows:
        return sp.csr_matrix((n, n))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


class _Model:
    """Quadrature points of the ring model: ``(index, Op0, Op1, weight, K)`` per point."""

    def __init__(self, analysis: "ThinWalledSectionAnalysis", rates: Tuple[float, float, float]) -> None:
        k1, k2, k3 = rates
        sec = analysis.section
        nd = analysis.n_dof
        nodes: Dict[object, int] = {}
        coords: List[npt.NDArray[np.float64]] = []

        def node(key: object, p: npt.NDArray[np.float64]) -> int:
            if key not in nodes:
                nodes[key] = len(coords)
                coords.append(np.asarray(p, dtype=np.float64))
            return nodes[key]

        n_el = RING_ELEMENTS * analysis.n_sub
        elements = []
        for w in sec.walls:
            a, b = sec.endpoints(w)
            ids = [node(("p", w.start), a)]
            ids += [node(("w", w.wall_id, i), a + (i / n_el) * (b - a)) for i in range(1, n_el)]
            ids.append(node(("p", w.end), b))
            le = sec.length(w) / n_el
            for i in range(n_el):
                elements.append((w, ids[i], ids[i + 1], i * le, le))
        self.nd = nd
        self.nr = nr = 3 * len(coords)
        self.m = m = nd + nr + 6
        G = np.zeros((nr, 3))
        #: per laminate, its walls' share of ``G`` per unit wall thickness (``G`` is linear in it)
        self.G_unit: Dict[int, npt.NDArray[np.float64]] = {}
        #: the laminate id of each point
        self.laminate_of: List[int] = []
        abd = {lid: analysis.laminates[lid].ABD() for lid in {w.laminate_id for w in sec.walls}}
        self.points: List[_Point] = []
        for w, i0, i1, s0, le in elements:
            t = sec.tangent(w)
            n = np.array([-t[1], t[0]])
            K6 = abd[w.laminate_id]
            thick = analysis.laminates[w.laminate_id].thickness
            Rg = np.zeros((6, 6))          # local [u_s, u_n, theta] x 2 from global [u_y, u_z, theta] x 2
            for j in range(2):
                Rg[3 * j, 3 * j:3 * j + 2] = t
                Rg[3 * j + 1, 3 * j:3 * j + 2] = n
                Rg[3 * j + 2, 3 * j + 2] = 1.0
            ring = np.r_[3 * i0:3 * i0 + 3, 3 * i1:3 * i1 + 3]
            Gu = self.G_unit.setdefault(w.laminate_id, np.zeros((nr, 3)))
            for i in (i0, i1):
                p = coords[i]
                wt = 0.5 * le
                for Gm, f in ((G, thick), (Gu, 1.0)):
                    Gm[3 * i, 0] += f * wt
                    Gm[3 * i + 1, 1] += f * wt
                    Gm[3 * i, 2] -= f * wt * p[1]
                    Gm[3 * i + 1, 2] += f * wt * p[0]
            for xg, wg in zip(*_GAUSS):
                xi = 0.5 * (xg + 1.0)
                g = analysis.point_at(w.wall_id, s0 + xi * le)
                y, z = g.position
                rt, rn = y * t[0] + z * t[1], y * n[0] + z * n[1]
                sg = 1.0 - y * k3 + z * k2
                if sg <= 0.0:
                    raise ValueError(
                        f"the wall point ({y:.4g}, {z:.4g}) is past the centre of curvature "
                        f"(1 - y k3 + z k2 = {sg:.3g}): the initial curvature is too large for the section")
                H, dH, d2H = _hermite(xi, le)
                us = np.array([1.0 - xi, 0.0, 0.0, xi, 0.0, 0.0])
                un = np.zeros(6)
                un[[1, 2, 4, 5]] = H
                beta = np.zeros(6)
                beta[[1, 2, 4, 5]] = dH
                ess = np.array([-1.0, 0.0, 0.0, 1.0, 0.0, 0.0]) / le
                kss = np.zeros(6)
                kss[[1, 2, 4, 5]] = -d2H
                cy, cn = k2 * t[1] - k3 * t[0], k2 * n[1] - k3 * n[0]   # k2 (.)_z - k3 (.)_y
                R0 = np.zeros((6, 6))
                R0[0] = cy * us + cn * un
                R0[1] = ess
                R0[2] = k1 * (rn * ess + rt * beta - un)
                R0[3] = -cy * beta
                R0[4] = kss
                R0[5] = k1 * (ess + rn * kss)
                R1 = np.zeros((6, 6))
                R1[2] = us
                R1[5] = -2.0 * beta
                Z = np.zeros((6, 6))
                Y = np.zeros((6, 6))
                B = np.zeros((6, 4))
                Nx = np.zeros((6, 4))
                Z[_KEPT] = g.Z
                Y[_KEPT] = g.Y
                B[_KEPT] = g.B_local
                Nx[_KEPT] = g.Nx_local
                Z[0, 5] += k1 * rt * rt
                Z[0, 3] += k1 * rt * n[0]
                Z[0, 4] += k1 * rt * n[1]
                Z[3] += k1 * rn * Z[5]
                Z[3, 5] += k1 * rn
                B[0] += k1 * rn * g.B_local[1]
                B[3] += k1 * g.B_local[1]
                B[2] += (k3 * t[0] - k2 * t[1]) * g.Nx_local[0]
                idx = np.r_[g.dofs, nd + ring, nd + nr:m]
                op0 = np.hstack([B, R0 @ Rg, Z / sg])
                op1 = np.hstack([Nx, R1 @ Rg, Y]) / sg
                self.points.append((idx, op0, op1, 0.5 * wg * le * sg, K6))
                self.laminate_of.append(w.laminate_id)
        self.G = G
        # The warping constraint: the rigid warping modes against ``int t N_x^T N_x``, as the
        # section's own ``D`` (same span, so the same solution) but not orthonormalised, so
        # that it is linear in the wall thickness: on a curved or twisted beam the rigid
        # warping is not free of energy and the constraint's gauge reaches the stiffness.
        lid_of = {w.wall_id: w.laminate_id for w in sec.walls}
        M2: Dict[int, npt.NDArray[np.float64]] = {}
        for g in analysis._gauss_points:
            Mg = M2.setdefault(lid_of[g.wall_id], np.zeros((nd, nd)))
            np.add.at(Mg, np.ix_(g.dofs, g.dofs), g.weight * np.outer(g.Nx_local[0], g.Nx_local[0]))
        modes = analysis._rigid_modes
        thick_of = {lid: analysis.laminates[lid].thickness for lid in M2}
        D = sum(thick_of[lid] * Mg for lid, Mg in M2.items()) @ modes
        _, sv, Vt = np.linalg.svd(D, full_matrices=False)
        V = Vt[sv > 1e-12 * sv[0]].T / sv[0]
        self.D = D @ V
        #: per laminate, its walls' share of ``D`` per unit wall thickness
        self.D_unit = {lid: Mg @ modes @ V for lid, Mg in M2.items()}

    @property
    def size(self) -> int:
        """Rows of the saddle system: ``[w, u, psi]``, the warping and ring constraints."""
        return self.m + self.D.shape[1] + 3

    def _operators(self, laws: Optional[Dict[int, npt.NDArray[np.float64]]] = None
                   ) -> Tuple[sp.csr_matrix, sp.csr_matrix, sp.csr_matrix]:
        """``(S0, N, N2)`` of the points, each with its own ``K`` or, with ``laws``, the
        laminate's law in ``laws`` (points of other laminates left out): all are linear in ``K``."""
        n = self.size
        rows: List[npt.NDArray[np.int64]] = []
        cols: List[npt.NDArray[np.int64]] = []
        v0: List[npt.NDArray[np.float64]] = []
        v1: List[npt.NDArray[np.float64]] = []
        v2: List[npt.NDArray[np.float64]] = []
        for (idx, a, b, wt, K), lid in zip(self.points, self.laminate_of):
            if laws is not None:
                if lid not in laws:
                    continue
                K = laws[lid]
            r, c = np.meshgrid(idx, idx, indexing="ij")
            rows.append(r.ravel())
            cols.append(c.ravel())
            Ka, Kb = K @ a, K @ b
            v0.append((wt * a.T @ Ka).ravel())
            v1.append((wt * a.T @ Kb).ravel())
            v2.append((wt * b.T @ Kb).ravel())
        return _shape_matrix(rows, cols, v0, n), _shape_matrix(rows, cols, v1, n), _shape_matrix(rows, cols, v2, n)

    def _constraints(self, G: npt.NDArray[np.float64], D: Optional[npt.NDArray[np.float64]]) -> sp.csr_matrix:
        nd, nr, m, n = self.nd, self.nr, self.m, self.size
        nc = self.D.shape[1]
        Cd = np.zeros((n, n))
        if D is not None:
            Cd[:nd, m:m + nc] = D
        Cd[nd:nd + nr, m + nc:] = G
        C = sp.csr_matrix(Cd)
        return (C + C.T).tocsr()

    def _solution(self, Tk: npt.NDArray[np.float64]):
        S0, N, N2 = self._operators()
        S = (S0 + self._constraints(self.G, self.D)).tocsc()
        N1 = (N.T - N).tocsr()
        J = np.zeros((self.size, 6))
        J[self.nd + self.nr:self.m] = np.eye(6)
        return S, N1, N2, _solve_rate_system(S, N1, N2, Tk, J)

    def _flex(self, X: npt.NDArray[np.float64], Tk: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        flex = np.zeros((6, 6))
        for idx, a, b, wt, K in self.points:
            Xg = X[idx]
            Phi = a @ Xg + b @ Xg @ Tk
            flex += wt * Phi.T @ K @ Phi
        return 0.5 * (flex + flex.T)

    def flexibility(self, Tk: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """Flexibility (6, 6) for the force-rate map ``Tk``."""
        return self._flex(self._solution(Tk)[3], Tk)

    def flexibility_derivative(self, Tk: npt.NDArray[np.float64], laminate_id: int,
                               dK: npt.NDArray[np.float64], dthick: float
                               ) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """The flexibility and its derivative for a change ``dK`` of laminate ``laminate_id``'s
        ``ABD`` and ``dthick`` of its thickness (the ring constraint's weight).

        The solution's tangent solves the same system, ``S dX - N1 dX Tk - N2 dX Tk^2 =
        -(dS X - dN1 X Tk - dN2 X Tk^2)``, every operator linear in the laws and ``dS``
        carrying the constraint's ``dG`` against the solution's multipliers; then
        ``dF = int (dPhi^T K Phi + Phi^T K dPhi + Phi^T dK Phi)``.
        """
        S, N1, N2, X = self._solution(Tk)
        dS0, dN, dN2 = self._operators({laminate_id: dK})
        dG = dthick * self.G_unit.get(laminate_id, np.zeros_like(self.G))
        dD = dthick * self.D_unit.get(laminate_id, np.zeros_like(self.D))
        dS = dS0 + self._constraints(dG, dD)
        dN1 = (dN.T - dN).tocsr()
        rhs = -(dS @ X - dN1 @ X @ Tk - dN2 @ X @ (Tk @ Tk))
        dX = _solve_rate_system(S, N1, N2, Tk, rhs)
        F = self._flex(X, Tk)
        dF = np.zeros((6, 6))
        for (idx, a, b, wt, K), lid in zip(self.points, self.laminate_of):
            Xg, dXg = X[idx], dX[idx]
            Phi = a @ Xg + b @ Xg @ Tk
            dPhi = a @ dXg + b @ dXg @ Tk
            KPhi = K @ Phi
            dF += wt * (dPhi.T @ KPhi + KPhi.T @ dPhi)
            if lid == laminate_id:
                dF += wt * Phi.T @ dK @ Phi
        return F, 0.5 * (dF + dF.T)


def curved_stiffness(analysis: "ThinWalledSectionAnalysis", rates: Tuple[float, float, float],
                     straight: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Stiffness (6, 6) at the engine rates ``rates``: ``straight`` plus the change of the
    ring model from zero rates to ``rates`` (module docstring)."""
    K1 = np.linalg.inv(_Model(analysis, rates).flexibility(_rate_map(rates)))
    K0 = np.linalg.inv(_Model(analysis, (0.0, 0.0, 0.0)).flexibility(T_RATE))
    K = straight + (K1 - K0)
    return 0.5 * (K + K.T)


def curved_stiffness_derivative(analysis: "ThinWalledSectionAnalysis", rates: Tuple[float, float, float],
                                laminate_id: int, dK: npt.NDArray[np.float64], dthick: float
                                ) -> npt.NDArray[np.float64]:
    """``d curved_stiffness - d straight`` for a change ``dK`` of laminate ``laminate_id``'s
    ``ABD`` and ``dthick`` of its thickness: ``d inv(F) = -inv(F) dF inv(F)`` of the ring
    model at ``rates`` less that at zero rates."""
    out = np.zeros((6, 6))
    for r, Tk, sign in ((rates, _rate_map(rates), 1.0), ((0.0, 0.0, 0.0), T_RATE, -1.0)):
        F, dF = _Model(analysis, r).flexibility_derivative(Tk, laminate_id, dK, dthick)
        K = np.linalg.inv(F)
        out -= sign * K @ dF @ K
    return 0.5 * (out + out.T)
