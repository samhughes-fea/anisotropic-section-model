# anisotropic_section_model/thin_walled/initial_curvature.py
"""Initial twist and curvature of a thin-walled section.

``ThinWalledSectionAnalysis(initial_curvature=)`` solves the section of a beam whose frame
turns along the span at the rates ``k = (k1, k2, k3)`` (engine frame: pretwist ``k1`` about
``x``, curvatures ``k2``, ``k3``). This module builds that solution. The derivation and the
checks against the 2D solid section are in ``docs/r/R12_initial_curvature.md`` (section 8).

Ring
----
On a twisted or curved beam the shear flow on a twisted wall and the axial stress on a curved
one push the walls across their plane, and the section distorts against the walls' hoop
bending (Karman's ovalisation of a curved tube; the torsional softening of a twisted closed
cell). So the walls' mid-lines move in the section plane, as a ring of the straight section's
frame elements (``thin_walled.in_plane``; axial ``u_s`` cubic, normal ``u_n`` quartic,
``RING_ELEMENTS`` per wall element), and each wall takes its full 6 x 6 ``ABD`` with
``eps_ss = du_s/ds`` and ``kappa_ss = -d2u_n/ds2``. The ring's rigid motions are the beam's
own, so its mean translation and rotation over the wall area are held at zero, as the rigid
modes of the warping.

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

At zero rates this model is the straight section of ``hoop="deformable"``, so there the
stiffness is this model's own. The rigid options have no ring on a straight beam; for them the
stiffness is the straight one plus the change of this model from zero rates to ``k``
(``curved_stiffness``), so zero rates give the straight section bit for bit.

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
from anisotropic_section_model.thin_walled.in_plane import RING_DOFS, FrameNodes, ring_rotation, ring_shapes

if TYPE_CHECKING:  # pragma: no cover
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

__all__ = ["RING_ELEMENTS", "curved_stiffness", "curved_stiffness_derivative"]

#: ring frame elements per wall element of the warping mesh
RING_ELEMENTS = 2
_GAUSS = np.polynomial.legendre.leggauss(5)
_KEPT = [0, 2, 3, 5]      # the straight section's wall strains in the 6-strain order


_Point = Tuple[npt.NDArray[np.int64], npt.NDArray[np.float64], npt.NDArray[np.float64], float, npt.NDArray[np.float64]]


def _shape_matrix(rows, cols, vals, n: int) -> sp.csr_matrix:
    if not rows:
        return sp.csr_matrix((n, n))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))


def _solve_scaled(S, N1, N2, Tk: npt.NDArray[np.float64], rhs: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``_solve_rate_system`` with rows and columns scaled alike to entries of one size: the unknowns
    of a very short wall have a stiffness many orders above the others'."""
    size = abs(S).max(axis=1).toarray().ravel()
    d = 1.0 / np.sqrt(np.where(size > 0.0, size, 1.0))
    D = sp.diags(d)
    return d[:, None] * _solve_rate_system((D @ S @ D).tocsc(), (D @ N1 @ D).tocsr(), (D @ N2 @ D).tocsr(), Tk,
                                           d[:, None] * rhs)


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

        breaks, stands = analysis._breaks, analysis._stands

        def joint(w, e: int) -> int:
            """The node that end ``e`` of wall ``w`` hangs from: its section point, or the node under
            it on the wall it stands on (``thin_walled.junctions``)."""
            p = analysis._frame_node(w, len(breaks[w.wall_id]) - 1 if e else 0)
            if (w.wall_id, e) in stands:
                host, k = stands[(w.wall_id, e)]
                under = sec.wall(host)
                points = {0: under.start, len(breaks[host]) - 1: under.end}
                return node(("p", points[k]) if k in points else ("b", host, k), p)
            return node(("p", w.end if e else w.start), p)

        # per ring element: its wall, nodes, start and length, the wall element it lies in and
        # which of its ends (0, 3 or neither) is an end of the wall
        elements = []
        for w in sec.walls:
            a, _ = sec.endpoints(w)
            t = sec.tangent(w)
            ends = breaks[w.wall_id]
            last = len(ends) - 2
            first = joint(w, 0)
            for k in range(last + 1):
                le = (ends[k + 1] - ends[k]) / RING_ELEMENTS
                ids = [first]
                ids += [node(("w", w.wall_id, k, i), a + (ends[k] + i * le) * t) for i in range(1, RING_ELEMENTS)]
                ids.append(joint(w, 1) if k == last else node(("b", w.wall_id, k + 1), a + ends[k + 1] * t))
                for i in range(RING_ELEMENTS):
                    hangs = [h for h, at in ((0, k == 0 and i == 0), (3, k == last and i == RING_ELEMENTS - 1)) if at]
                    elements.append((w, ids[i], ids[i + 1], ends[k] + i * le, le, k, hangs))
                first = ids[-1]
        self.nd = nd
        n_nodes = len(coords)
        frame = FrameNodes(dict(enumerate(coords)), [(i0, i1, le, sec.tangent(w)) for w, i0, i1, _, le, _, _ in elements])
        slips = {key: 3 * n_nodes + 3 * len(elements) + i for i, key in enumerate(analysis._slip_dofs)}
        #: the frame's unknowns: ``(u_y, u_z, theta)`` per node (``FrameNodes``), three bubbles per element, then the
        #: slips of the walls' buried ends
        self.nr = nr = 3 * n_nodes + 3 * len(elements) + len(slips)
        self.m = m = nd + nr + 6
        G = np.zeros((nr, 3))
        #: per laminate, its walls' share of ``G`` per unit wall thickness (``G`` is linear in it)
        self.G_unit: Dict[int, npt.NDArray[np.float64]] = {}
        #: the laminate id of each point
        self.laminate_of: List[int] = []
        abd = {lid: analysis.laminates[lid].ABD() for lid in {w.laminate_id for w in sec.walls}}
        self.points: List[_Point] = []
        for e, (w, i0, i1, s0, le, k, hangs) in enumerate(elements):
            t = sec.tangent(w)
            n = np.array([-t[1], t[0]])
            a, _ = sec.endpoints(w)
            K6 = abd[w.laminate_id]
            thick = analysis.laminates[w.laminate_id].thickness
            Rg, V = ring_rotation(t, n)
            b0 = 3 * n_nodes + 3 * e
            ends_of = frame.between(i0, i1)
            ring = np.r_[tuple(np.arange(3 * i, 3 * i + 3) for i, *_ in ends_of) + (np.arange(b0, b0 + 3),)]
            # the element's own unknowns from the frame's; what carries both its ends does not stretch or bend it
            T = np.zeros((RING_DOFS, ring.size))
            for c, (_, Ti, Tj, _) in enumerate(ends_of):
                T[:3, 3 * c:3 * c + 3], T[3:6, 3 * c:3 * c + 3] = Ti, Tj
            T[6:, -3:] = np.eye(3)
            carried = np.repeat([both for *_, both in ends_of], 3).nonzero()[0]
            Gu = self.G_unit.setdefault(w.laminate_id, np.zeros((nr, 3)))
            # the ends of this wall element that hang off a joint (thin_walled.junctions): the local
            # warping node, the arm from the joint to it, the joint's node and the end's slip
            span = breaks[w.wall_id]
            offs = []
            for jw, end, at in ((0, 0, k == 0), (3, 1, k == len(span) - 2)):
                v = analysis._arm(w, end)
                if at and (np.any(v) or (w.wall_id, end) in slips):
                    offs.append((jw, v, a + span[-end] * t, joint(w, end), slips.get((w.wall_id, end))))
            for h in hangs:                       # the end moves with its joint: u + theta x v
                v = analysis._arm(w, 1 if h else 0)
                turn = Rg[h + 2].copy()
                Rg[h] += (t[1] * v[0] - t[0] * v[1]) * turn
                Rg[h + 1] += (n[1] * v[0] - n[0] * v[1]) * turn
            Rg = Rg @ T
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
                us, un, beta, ess, kss = (row @ Rg for row in ring_shapes(xi, le))
                ess[carried] = kss[carried] = 0.0
                disp = V @ np.vstack([us, un])          # (u_y, u_z)
                rigid = 0.5 * wg * le * np.vstack([disp, y * disp[1] - z * disp[0]]).T
                np.add.at(G, ring, thick * rigid)
                np.add.at(Gu, ring, rigid)
                cy, cn = k2 * t[1] - k3 * t[0], k2 * n[1] - k3 * n[0]   # k2 (.)_z - k3 (.)_y
                R0 = np.zeros((6, ring.size))
                R0[0] = cy * us + cn * un
                R0[1] = ess
                R0[2] = k1 * (rn * ess + rt * beta - un)
                R0[3] = -cy * beta
                R0[4] = kss
                R0[5] = k1 * (ess + rn * kss)
                R1 = np.zeros((6, ring.size))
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
                Nw, dNw = g.Nx_local[0], g.B_local[1]

                def warping(value: float, rate: float) -> npt.NDArray[np.float64]:
                    """The wall strains of a warping ``value`` with the rate ``rate`` along the wall."""
                    return np.array([k1 * rn * rate, 0.0, rate + (k3 * t[0] - k2 * t[1]) * value, k1 * rate, 0.0, 0.0])

                # a hanging end's warping is its joint's, less what the rigid arm takes of the beam's
                # shear and twist and of the joint's movement along the beam, plus its slip: these
                # are warpings like the nodes' own, so they take the same terms and no metric
                link0, link1 = np.zeros((6, 6)), np.zeros((6, 6))
                extra: List[int] = []
                cols0: List[npt.NDArray[np.float64]] = []
                cols1: List[npt.NDArray[np.float64]] = []
                for jw, v, at, joint_node, slip in offs:
                    link = -np.array([0.0, 0.0, 0.0, v[0], v[1], at[0] * v[1] - at[1] * v[0]])
                    Z[2] -= dNw[jw] * link
                    Y[0] -= Nw[jw] * link
                    link0 += np.outer(warping(Nw[jw], dNw[jw]), link)
                    link1[0] += Nw[jw] * link
                    for node_m, Tm in frame.carriers(joint_node):     # the joint's (u_y, u_z)
                        for c in range(3):
                            extra.append(nd + 3 * node_m + c)
                            cols0.append(np.zeros(6))
                            cols1.append(-float(v @ Tm[:2, c]) * warping(Nw[jw], dNw[jw]))
                    if slip is not None:
                        extra.append(nd + slip)
                        cols0.append(warping(Nw[jw], dNw[jw]))
                        cols1.append(np.array([Nw[jw], 0.0, 0.0, 0.0, 0.0, 0.0]))
                Z[0, 5] += k1 * rt * rt
                Z[0, 3] += k1 * rt * n[0]
                Z[0, 4] += k1 * rt * n[1]
                Z[3] += k1 * rn * Z[5]
                Z[3, 5] += k1 * rn
                B[0] += k1 * rn * g.B_local[1]
                B[3] += k1 * g.B_local[1]
                B[2] += (k3 * t[0] - k2 * t[1]) * g.Nx_local[0]
                idx = np.r_[g.dofs, nd + ring, nd + nr:m]
                op0 = np.hstack([B, R0, Z / sg + link0])
                op1 = np.hstack([Nx, R1, Y + link1]) / sg
                if extra:
                    idx = np.r_[idx, np.array(extra, dtype=np.int64)]
                    op0 = np.hstack([op0, np.array(cols0).T])
                    op1 = np.hstack([op1, np.array(cols1).T / sg])
                self.points.append((idx, op0, op1, 0.5 * wg * le * sg, K6))
                self.laminate_of.append(w.laminate_id)
        # the buried ends that slip: the shear of the wall they stand on, as the straight section's
        no_laminate = min(abd) - 1
        for foot in analysis._foot_points:
            full = foot.deformable
            assert full is not None
            y, z = foot.position
            op0 = full.B_local[:, 4:5]
            key = next(key for key, d in analysis._slip_dofs.items() if d == full.dofs[4])
            self.points.append((np.array([nd + slips[key]], dtype=np.int64), op0, np.zeros((6, 1)),
                                foot.weight * (1.0 - y * k3 + z * k2), full.K))
            self.laminate_of.append(no_laminate)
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
        return S, N1, N2, _solve_scaled(S, N1, N2, Tk, J)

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
        dX = _solve_scaled(S, N1, N2, Tk, rhs)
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
    ring model from zero rates to ``rates`` (module docstring), or the ring model itself when
    the section is deformable, whose straight stiffness it gives at zero rates."""
    K1 = np.linalg.inv(_Model(analysis, rates).flexibility(_rate_map(rates)))
    if analysis.deformable and not analysis._contacts:
        return 0.5 * (K1 + K1.T)
    # the ring model has no contacts between skins: they are in the straight stiffness
    K0 = np.linalg.inv(_Model(analysis, (0.0, 0.0, 0.0)).flexibility(T_RATE))
    K = straight + (K1 - K0)
    return 0.5 * (K + K.T)


def curved_stiffness_derivative(analysis: "ThinWalledSectionAnalysis", rates: Tuple[float, float, float],
                                laminate_id: int, dK: npt.NDArray[np.float64], dthick: float
                                ) -> npt.NDArray[np.float64]:
    """``d curved_stiffness - d straight`` for a change ``dK`` of laminate ``laminate_id``'s
    ``ABD`` and ``dthick`` of its thickness: ``d inv(F) = -inv(F) dF inv(F)`` of the ring
    model at ``rates`` less that at zero rates (``d curved_stiffness`` itself for a deformable
    section, which has no straight part)."""
    out = np.zeros((6, 6))
    parts = [(rates, _rate_map(rates), 1.0)]
    if not analysis.deformable or analysis._contacts:
        parts.append(((0.0, 0.0, 0.0), T_RATE, -1.0))
    for r, Tk, sign in parts:
        F, dF = _Model(analysis, r).flexibility_derivative(Tk, laminate_id, dK, dthick)
        K = np.linalg.inv(F)
        out -= sign * K @ dF @ K
    return 0.5 * (out + out.T)
