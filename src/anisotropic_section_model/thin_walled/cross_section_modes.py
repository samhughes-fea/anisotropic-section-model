# anisotropic_section_model/thin_walled/cross_section_modes.py
"""Cross-section deformation modes of thin-walled sections (conventional GBT modes).

The section is treated as a plane frame of its walls, split into ``n_sub``
elements per wall (the same subdivision as the ``ThinWalledSectionAnalysis``).
Each frame node carries an in-plane displacement ``(dy, dz)``, an in-plane
rotation ``beta`` (right-handed about ``x``) and an axial warping ``u``. On an
element with tangent ``t`` and normal ``n = (-t_z, t_y)``:

- tangential displacement ``v`` is linear in ``s``, normal displacement ``w`` is a
  cubic Hermite in ``(n . d, beta)`` (``dw/ds = beta``), warping ``u`` is linear;
- the Vlasov hypotheses hold: no hoop membrane strain (``dv/ds = 0``) and no
  membrane shear (``du/ds + v = 0``).

A mode is a nodal vector satisfying these constraints. Along the beam a mode
``k`` with amplitude ``a_k(x)`` displaces the walls by

    u_x = u_k(s) a_k',   (u_y, u_z) = (v_k t + w_k n) a_k,

so its wall strains, in the order of the 5 x 5 GBT wall law
``[eps_xx, gamma_xs, kappa_xx, kappa_ss, kappa_xs]``, are

    a_k'':  [u_k, 0, -w_k, 0, 0]
    a_k' :  [0, u_k,s + v_k (= 0), 0, 0, -2 w_k,s]
    a_k  :  [0, 0, 0, -w_k,ss, 0]

Mindlin walls (opt-in)
----------------------
``wall_theory="mindlin"`` lets the ring bending shear: the node DOF ``beta`` is then the
rotation ``theta`` of the wall normal, ``w`` and ``theta`` follow the exact Timoshenko
interpolation of each frame element (``_cubic``) with the wall's ring-bending stiffness
``D`` (``kappa_ss`` of the GBT law) and transverse shear stiffness ``S`` on ``gamma_sn``
(``ring_shear_stiffness``: laminate-constitutive-model's energy-consistent shear of
cylindrical bending by default, which is what a soft core needs; a fixed factor of 5/6
adds the plies in parallel and lets the faces hide the core), and

    a_k' :  kappa_xs = -(w_k,s + theta_k)
    a_k  :  kappa_ss = -theta_k,s,   plus the shear energy S (w_k,s - theta_k)^2.

The longitudinal plate shear ``gamma_xn`` stays zero (the wall normal follows ``w_,x``),
and the beam (Saint-Venant) stiffness is unchanged: only the cross-section modes and
their GBT matrices change. Sandwich walls with soft cores are what this is for; for
monolithic walls the two theories agree to ``(t / l)^2``. Corners where two sandwich
walls meet stay rigid joints of the frame: the core there is not modelled.

The admissible space contains the rigid-section modes (axial, two translations
with their plane-section warping and, for open sections, the rotation with its
sectorial warping). Those are carried by the beam DOFs, so the distortional
modes are the admissible vectors orthogonal to them in the warping stiffness
``C``, ordered by the generalised eigenproblem ``B x = lambda C x`` (``B`` the
transverse wall-bending stiffness), lowest first.

Warping modes (shear-deformable warping)
----------------------------------------
In the GBT element all out-of-plane warping is carried by warping modes
``Omega_j(s)`` with their own amplitudes ``b_j(x)``: ``u_x += Omega_j b_j``, so
``eps_xx += Omega_j b_j'`` and ``gamma_xs += Omega_j,s b_j``. The first modes span
the Saint-Venant warping of the six beam strains (shear warping and torsional
warping), so the Saint-Venant solution is recovered away from the ends; further
shear-lag modes come from ``E x = mu A x`` (membrane shear vs axial stiffness) in
the complement. A support with ``b = 0`` keeps the section plane there, which is
what produces shear lag and the warping-restraint end effects. The modes use the
warping discretisation of the ``ThinWalledSectionAnalysis`` (``n_sub`` cubic
elements per wall).

Wall loads
----------
A surface load ``p = p_x e_x + p_s t + p_n n`` on a wall does work
``int p . u ds`` per unit length, which gives the generalised load on
``[u, v, w, theta_x, theta_y, theta_z, b, a, a']``.

Public API
----------
CrossSectionModes.
"""

from __future__ import annotations

from functools import cached_property
from typing import Dict, List, Tuple

import numpy as np
import numpy.typing as npt
from scipy.linalg import eigh, null_space, qr, solve_triangular, svd

from laminate_constitutive_model import FSDTModel

from anisotropic_section_model.gbt_alignment import GBTFields
from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
from anisotropic_section_model.thin_walled.wall_stiffness import gbt_wall_stiffness

#: GBT wall strains (5 x 5 law, ``N_ss`` released)
GBT_WALL_STRAINS = ("eps_xx", "gamma_xs", "kappa_xx", "kappa_ss", "kappa_xs")
#: wall theories of the ring (in-plane) bending: thin plates, or plates with transverse shear
WALL_THEORIES = ("kirchhoff", "mindlin")
_BEAM_ROWS = [0, 1, 2, 4]  # the 4 beam wall strains inside the 5 GBT ones
_NODE_DOF = 4               # dy, dz, beta, u
#: A Saint-Venant warping field whose shear energy is below this fraction of its
#: force's complementary energy is round-off, not a field of the section.
#: Added to the energy of a uniform beam's strains in walls without torsion of their own, over that with it: a twist of an open section has none.
_TWIST_ONLY = 1e-12
#: Singular values below this are warping fields that no section force of a uniform beam brings.
_SAME_WARPING = 1e-8
_SV_FIELD_TOL = 1e-10
#: The shortest wall element, as a fraction of the section's size, that the distortional
#: modes resolve: the round-off of a wall's curvature grows as ``1 / le^2``.
_MIN_ELEMENT = 1e-6


def ring_shear_stiffness(laminate, model=None) -> float:
    """Transverse shear stiffness ``S`` (N/m) of a wall's ring bending, on ``gamma_sn``.

    ``model`` is a laminate-constitutive-model ``SectionModel``; its ``transverse_shear_matrix``
    (order ``[Q_yz, Q_xz]`` with the laminate's ``x`` along the beam, so ``y`` is the wall's
    ``s``) gives ``S`` as its first entry. The default, ``FSDTModel("equilibrium")``, takes the
    energy-consistent shear of cylindrical bending (LCM R4.13): ``5/6 G h`` for a homogeneous
    wall and about ``G_c d^2 / t_c`` for a sandwich. ``FSDTModel()`` with ``k = 5/6`` (what
    ``WallLaminate.H`` uses) adds the plies in parallel and lets stiff faces hide a soft core.
    """
    model = FSDTModel("equilibrium") if model is None else model
    return float(np.asarray(model.transverse_shear_matrix(laminate.laminate))[0, 0])


def _hermite(xi: float, le: float) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cubic Hermite on ``s = xi le`` (xi in [0, 1]) for ``(w_i, w_i', w_j, w_j')``: values, d/ds, d2/ds2."""
    x = xi
    H = np.array([1 - 3 * x**2 + 2 * x**3, le * (x - 2 * x**2 + x**3), 3 * x**2 - 2 * x**3, le * (-x**2 + x**3)])
    dH = np.array([-6 * x + 6 * x**2, le * (1 - 4 * x + 3 * x**2), 6 * x - 6 * x**2, le * (-2 * x + 3 * x**2)]) / le
    d2H = np.array([-6 + 12 * x, le * (-4 + 6 * x), 6 - 12 * x, le * (-2 + 6 * x)]) / le**2
    return H, dH, d2H


def _without_torsion(law: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The wall law without the moment that twists a wall free of shear flow. It is not ``M_xs``, which holds the flow times the
    offset of the material from the line, but the same for every line."""
    flow = law[4] - law[4, 1] / law[1, 1] * law[1]
    return law - np.outer(flow, flow) / flow[4]


class CrossSectionModes:
    """Conventional (Vlasov) cross-section modes and the GBT section matrices.

    Parameters
    ----------
    analysis : ThinWalledSectionAnalysis
        Saint-Venant analysis of the section. Its ``n_sub`` sets the frame
        subdivision (``n_sub > 1`` adds local plate-bending modes). The modes
        carry the hoop bending, so an analysis with ``hoop="free"`` (the default)
        is rebuilt with ``hoop="restrained"`` first; ``self.analysis`` is that one. Its
        ``junctions`` are kept: with ``"faces"`` the walls of the frame end at each other's
        faces as the section's do (``_build_frame``).
    wall_theory : {"kirchhoff", "mindlin"}
        Ring bending of the walls: thin plates (default) or with transverse shear, for
        sandwich walls.
    shear_model : optional
        laminate-constitutive-model ``SectionModel``: the theory that gives the walls' transverse shear stiffness for ``"mindlin"``
        (``ring_shear_stiffness``). Default ``FSDTModel("equilibrium")``.

    Attributes
    ----------
    n_rigid : int
        Rigid-section modes in the admissible space (4 open, 3 closed).
    n_modes : int
        Distortional modes available.
    eigenvalues : ndarray (n_modes,)
        ``B_kk / C_kk`` of each distortional mode, ascending.
    """

    def __init__(self, analysis: ThinWalledSectionAnalysis, wall_theory: str = "kirchhoff",
                 shear_model=None) -> None:
        if wall_theory not in WALL_THEORIES:
            raise ValueError(f"wall_theory must be one of {WALL_THEORIES}, got {wall_theory!r}")
        self.wall_theory = wall_theory
        if any(getattr(analysis, "initial_curvature", (0.0, 0.0, 0.0))):
            raise NotImplementedError("cross-section modes of a section solved with initial_curvature are "
                                      "not available yet; build them on the straight section")
        if analysis.hoop != "restrained":
            analysis = ThinWalledSectionAnalysis(analysis._drawn, analysis.laminates, hoop="restrained",
                                                 n_sub=analysis.n_sub, junctions=analysis.junctions)
        self.analysis = analysis
        self.section = analysis.section
        self.n_sub = analysis.n_sub
        self._laws = {lid: gbt_wall_stiffness(lam).matrix for lid, lam in analysis.laminates.items()}
        # transverse shear stiffness of the ring bending (gamma_sn), from an LCM section model
        self._shear_model = None
        if wall_theory == "mindlin":
            model = FSDTModel("equilibrium") if shear_model is None else shear_model
            self._shear_model = model
            self._shear = {lid: ring_shear_stiffness(lam, model) for lid, lam in analysis.laminates.items()}
        else:
            self._shear = {lid: 0.0 for lid in analysis.laminates}
        self._build_frame()

    # ------------------------------------------------------------------ #
    # Frame discretisation
    # ------------------------------------------------------------------ #
    def _build_frame(self) -> None:
        """The frame's nodes and elements. The elements of a wall are the analysis's own, on the
        wall's own material (``wall_span``). With ``junctions="faces"`` a wall may end short of the
        joint it hangs from (its section point, or the node under it on the wall it stands on,
        ``thin_walled.junctions``): the part in between is rigid and free of shear, as the Vlasov
        hypotheses have every wall, so the end moves with the joint,

            d_end = d + beta e_x x v,   beta_end = beta,   u_end = u - v . d,

        with ``v`` the arm from the joint to the end (``e["T"]``, the end's unknowns per the
        joint's)."""
        sec, an = self.section, self.analysis
        node_of_point = {pid: i for i, pid in enumerate(sorted(sec.points))}
        xy = [np.asarray(sec.points[pid], dtype=float) for pid in sorted(sec.points)]
        between: Dict[Tuple[int, int], int] = {}      # the nodes between a wall's elements
        for w in sec.walls:
            a, _ = sec.endpoints(w)
            for k in range(1, len(an._breaks[w.wall_id]) - 1):
                xy.append(a + an._breaks[w.wall_id][k] * sec.tangent(w))
                between[(w.wall_id, k)] = len(xy) - 1

        def under(host: int, k: int) -> int:
            """The node of wall ``host`` that another wall's end stands on."""
            wall = sec.wall(host)
            ends = {0: wall.start, len(an._breaks[host]) - 1: wall.end}
            return node_of_point[ends[k]] if k in ends else between[(host, k)]

        self._elements: List[Dict] = []
        self._wall_elements: Dict[int, List[int]] = {}
        for w in sec.walls:
            a, _ = sec.endpoints(w)
            t, n = sec.tangent(w), sec.normal(w)
            ends = an._breaks[w.wall_id]
            last = len(ends) - 2
            joints = [under(*an._stands[(w.wall_id, e)]) if (w.wall_id, e) in an._stands
                      else node_of_point[w.end if e else w.start] for e in (0, 1)]
            nodes = [joints[0]] + [between[(w.wall_id, k)] for k in range(1, last + 1)] + [joints[1]]
            self._wall_elements[w.wall_id] = []
            for k in range(last + 1):
                le = float(ends[k + 1] - ends[k])
                T = None
                for base, e, at in ((0, 0, k == 0), (_NODE_DOF, 1, k == last)):
                    v = an._arm(w, e)
                    if at and np.any(v):
                        T = np.eye(2 * _NODE_DOF) if T is None else T
                        T[base, base + 2], T[base + 1, base + 2] = -v[1], v[0]
                        T[base + 3, base:base + 2] = -v
                self._wall_elements[w.wall_id].append(len(self._elements))
                self._elements.append(dict(wall=w, i=nodes[k], j=nodes[k + 1], t=t, n=n, le=le, a=a + ends[k] * t,
                                           cubic=self._cubic(w.laminate_id, le), T=T))
        self.node_xy = np.array(xy)
        self.n_nodes = len(xy)
        self.n_frame_dof = _NODE_DOF * self.n_nodes

    def _cubic(self, laminate_id: int, le: float) -> np.ndarray:
        """``A`` (4, 4): cubic coefficients of ``w(s) = sum a_k s^k`` per ``(w_i, theta_i, w_j, theta_j)``.

        Exact Timoshenko interpolation: with the ring-bending stiffness ``D`` (``kappa_ss`` of the
        GBT law) and the transverse shear stiffness ``S``, a load-free wall has ``theta = w_s -
        gamma`` with the constant shear strain ``gamma = -D theta_ss / S = -phi a_3``,
        ``phi = 6 D / S`` (moment ``D theta_s``, shear ``S gamma``, ``(D theta_s)_s + S gamma = 0``). Kirchhoff
        walls (``S`` infinite) give the cubic Hermite element.
        """
        S = self._shear[laminate_id]
        phi = 6.0 * self._laws[laminate_id][3, 3] / S if S > 0.0 else 0.0
        M = np.array([[1.0, 0.0, 0.0, 0.0],
                      [0.0, 1.0, 0.0, phi],
                      [1.0, le, le**2, le**3],
                      [0.0, 1.0, 2 * le, 3 * le**2 + phi]])
        return np.linalg.inv(M)

    def _element_dofs(self, e: Dict) -> np.ndarray:
        i, j = e["i"], e["j"]
        return np.r_[_NODE_DOF * i:_NODE_DOF * i + 4, _NODE_DOF * j:_NODE_DOF * j + 4]

    def _fields(self, e: Dict, xi: float) -> Dict[str, np.ndarray]:
        """Rows (8,) mapping the element's nodal vector to ``u, u_s, v, w, w_s, w_ss, th, th_s, gam``
        at ``xi`` in [0, 1].

        ``th`` is the rotation of the wall normal in the section plane (the node DOF ``beta``) and
        ``gam = w_s - th`` the transverse shear strain ``gamma_sn``; Kirchhoff walls have
        ``th = w_s``, ``th_s = w_ss`` and ``gam = 0``.
        """
        t, n, le = e["t"], e["n"], e["le"]
        s = xi * le
        if self.wall_theory == "kirchhoff":
            H, dH, d2H = _hermite(xi, le)
            gam = np.zeros(4)
        else:
            A = e["cubic"]
            H = np.array([1.0, s, s**2, s**3]) @ A
            dH = np.array([0.0, 1.0, 2 * s, 3 * s**2]) @ A
            d2H = np.array([0.0, 0.0, 2.0, 6 * s]) @ A
            # constant shear strain gamma = -phi a_3; theta' = w'' since gamma is constant
            gam = -(6.0 * self._laws[e["wall"].laminate_id][3, 3] / self._shear[e["wall"].laminate_id]) * A[3]
        th, th_s = dH - gam, d2H
        out = {k: np.zeros(8) for k in ("u", "u_s", "v", "w", "w_s", "w_ss", "th", "th_s", "gam")}
        for side, base, Lv in ((0, 0, 1.0 - xi), (1, 4, xi)):
            out["v"][base:base + 2] = Lv * t
            out["u"][base + 3] = Lv
            out["u_s"][base + 3] = (-1.0 if side == 0 else 1.0) / le
            for key, sh in (("w", H), ("w_s", dH), ("w_ss", d2H), ("th", th), ("th_s", th_s), ("gam", gam)):
                out[key][base:base + 2] += sh[2 * side] * n
                out[key][base + 2] += sh[2 * side + 1]
        return out if e["T"] is None else {key: row @ e["T"] for key, row in out.items()}

    def _field_rates(self, e: Dict, xi: float, dphi: float) -> Dict[str, np.ndarray]:
        """Rates of the rows of ``_fields`` for a change ``dphi`` of the element's ``phi = 6 D / S``
        (Mindlin walls; the rows of ``u``, ``u_s`` and ``v`` do not depend on it).

        ``A = M(phi)^-1`` gives ``A' = -A M' A`` with ``M'`` the ``phi`` entries of ``M``, and
        ``gamma = -phi a_3`` gives ``gamma' = -(phi' A_3 + phi A_3')``."""
        out = {k: np.zeros(8) for k in ("u", "u_s", "v", "w", "w_s", "w_ss", "th", "th_s", "gam")}
        if self.wall_theory == "kirchhoff" or dphi == 0.0:
            return out
        n, le = e["n"], e["le"]
        s = xi * le
        A = e["cubic"]
        dMm = np.zeros((4, 4))
        dMm[1, 3] = dMm[3, 3] = dphi
        dA = -A @ dMm @ A
        lid = e["wall"].laminate_id
        phi = 6.0 * self._laws[lid][3, 3] / self._shear[lid]
        H = np.array([1.0, s, s**2, s**3]) @ dA
        dH = np.array([0.0, 1.0, 2 * s, 3 * s**2]) @ dA
        d2H = np.array([0.0, 0.0, 2.0, 6 * s]) @ dA
        gam = -(dphi * A[3] + phi * dA[3])
        th, th_s = dH - gam, d2H
        for side, base in ((0, 0), (1, 4)):
            for key, sh in (("w", H), ("w_s", dH), ("w_ss", d2H), ("th", th), ("th_s", th_s), ("gam", gam)):
                out[key][base:base + 2] += sh[2 * side] * n
                out[key][base + 2] += sh[2 * side + 1]
        return out if e["T"] is None else {key: row @ e["T"] for key, row in out.items()}

    # ------------------------------------------------------------------ #
    # Admissible space and modes
    # ------------------------------------------------------------------ #
    @cached_property
    def _constraints(self) -> npt.NDArray[np.float64]:
        G = np.zeros((2 * len(self._elements), self.n_frame_dof))
        for r, e in enumerate(self._elements):
            d = self._element_dofs(e)
            f0, f1 = self._fields(e, 0.0), self._fields(e, 1.0)
            G[2 * r, d] = f1["v"] - f0["v"]           # inextensible in s
            G[2 * r + 1, d] = f0["u_s"] + f0["v"]     # no membrane shear (v constant)
        # rows of unit length: the no-shear rows carry 1 / le, and a tolerance set by the
        # shortest wall would admit vectors that violate the others (GB-005)
        return G / np.linalg.norm(G, axis=1)[:, None]

    @cached_property
    def _admissible(self) -> npt.NDArray[np.float64]:
        return null_space(self._constraints, rcond=1e-10)

    def _gauss(self):
        """Yield ``(element, fields, weight, laminate_id)`` on 5 Gauss points per frame element."""
        xg, wg = np.polynomial.legendre.leggauss(5)
        for e in self._elements:
            for x, w in zip(xg, wg):
                xi = 0.5 * (1.0 + x)
                yield e, self._fields(e, xi), 0.5 * w * e["le"], e["wall"].laminate_id

    @cached_property
    def _frame_matrices(self) -> Dict[str, npt.NDArray[np.float64]]:
        """``C`` (a'' energy), ``B`` (a energy) on the frame DOFs."""
        nf = self.n_frame_dof
        C = np.zeros((nf, nf))
        B = np.zeros((nf, nf))
        for e, f, wt, lid in self._gauss():
            K = self._laws[lid]
            d = self._element_dofs(e)
            E2 = np.vstack([f["u"], np.zeros(8), -f["w"], np.zeros(8), np.zeros(8)])
            E0 = np.vstack([np.zeros(8), np.zeros(8), np.zeros(8), -f["th_s"], np.zeros(8)])
            C[np.ix_(d, d)] += wt * E2.T @ K @ E2
            B[np.ix_(d, d)] += wt * (E0.T @ K @ E0 + self._shear[lid] * np.outer(f["gam"], f["gam"]))
        return {"C": 0.5 * (C + C.T), "B": 0.5 * (B + B.T)}

    @cached_property
    def _strain_factors(self) -> List[Tuple[npt.NDArray[np.int64], npt.NDArray[np.float64], npt.NDArray[np.float64]]]:
        """``(dofs, Fc, Fb)`` of each frame element, with ``C_e = Fc^T Fc`` and ``B_e = Fb^T Fb``:
        the weighted strains themselves, not their energies."""
        rows: Dict[int, Tuple[Dict, List, List]] = {}
        for e, f, wt, lid in self._gauss():
            K = self._laws[lid]
            _, c, b = rows.setdefault(id(e), (e, [], []))
            H = np.linalg.cholesky(K[np.ix_([0, 2], [0, 2])]).T
            c.append(np.sqrt(wt) * H @ np.vstack([f["u"], -f["w"]]))
            b.append(np.sqrt(wt) * np.vstack([np.sqrt(K[3, 3]) * f["th_s"], np.sqrt(self._shear[lid]) * f["gam"]]))
        return [(self._element_dofs(e), qr(np.vstack(c), mode="r")[0][:8], qr(np.vstack(b), mode="r")[0][:8])
                for e, c, b in rows.values()]

    def _strains(self, X: npt.NDArray[np.float64]) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """``(Fc X, Fb X)`` over the whole frame, for nodal vectors ``X`` (columns)."""
        return (np.vstack([Fc @ X[d] for d, Fc, _ in self._strain_factors]),
                np.vstack([Fb @ X[d] for d, _, Fb in self._strain_factors]))

    @cached_property
    def _rigid(self) -> npt.NDArray[np.float64]:
        """Admissible rigid-section modes (columns, frame DOFs): axial, y, z and, if admissible, rotation.

        A shift bends no wall, so one that the frame does not admit means that its walls do not meet
        (D6 TW-012). It is refused: left out here, it would come back as a mode without stiffness."""
        G = self._constraints
        u_cols = np.arange(3, self.n_frame_dof, _NODE_DOF)
        modes = []
        ax = np.zeros(self.n_frame_dof)
        ax[u_cols] = 1.0
        modes.append(ax)
        y, z = self.node_xy[:, 0], self.node_xy[:, 1]
        for dy, dz, beta in ((np.ones_like(y), 0 * y, 0 * y), (0 * y, np.ones_like(y), 0 * y), (-z, y, np.ones_like(y))):
            q = np.zeros(self.n_frame_dof)
            q[0::_NODE_DOF], q[1::_NODE_DOF], q[2::_NODE_DOF] = dy, dz, beta
            Gu = G[:, u_cols]
            u, *_ = np.linalg.lstsq(Gu, -G @ q, rcond=None)
            q[u_cols] = u
            if np.linalg.norm(G @ q) <= 1e-9 * max(1.0, np.linalg.norm(q)):
                modes.append(q)
            elif not beta.any():
                raise ValueError("the walls of the section do not meet at their joints: it cannot move sideways "
                                 "without straining them, so its cross-section modes would be wrong")
        return np.column_stack(modes)

    @property
    def n_rigid(self) -> int:
        return self._rigid.shape[1]

    @cached_property
    def _modes(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        # ``B x = lam C x`` as the singular values of the strains ``Fb X`` over ``Fc X``. A wall's
        # ring-bending energy goes as 1 / le^3, so in ``B`` itself a wall far shorter than its
        # neighbours leaves nothing of the lowest modes' energy but round-off (GB-005); its
        # strains go as the square root of that.
        xy = self.node_xy
        size = float(np.ptp(xy, axis=0).max())
        shortest = min(self._elements, key=lambda e: e["le"])
        if shortest["le"] < _MIN_ELEMENT * size:
            raise ValueError(f"wall {shortest['wall'].wall_id} has an element of {shortest['le']:.3g} m on a section of "
                             f"{size:.3g} m, too short for the cross-section modes (at least {_MIN_ELEMENT:g} of the "
                             "section): merge it with a neighbouring wall")
        N = self._admissible
        FcN, FcR = self._strains(N)[0], self._strains(self._rigid)[0]
        # distortional space: C-orthogonal to the rigid modes
        P = null_space(FcR.T @ FcN)
        if P.shape[1] == 0:
            return np.zeros(0), np.zeros((self.n_frame_dof, 0))
        X = N @ P
        for _ in range(2):                    # the second pass sharpens the orthogonality
            Rc = qr(self._strains(X)[0], mode="r")[0][:X.shape[1]]
            X = solve_triangular(Rc, X.T, trans="T").T
            Vh = svd(self._strains(X)[1], full_matrices=False)[2]
            X = X @ Vh[::-1].T                # the lowest first
        X = self._normalise(X)
        Yc, Yb = self._strains(X)
        lam = np.einsum("ik,ik->k", Yb, Yb) / np.einsum("ik,ik->k", Yc, Yc)
        return lam, X

    def _normalise(self, X: np.ndarray) -> np.ndarray:
        """Scale each column to unit largest in-plane displacement; its largest frame component positive."""
        peak = np.zeros(X.shape[1])
        for e, f, _, _ in self._gauss():
            q = X[self._element_dofs(e)]
            peak = np.maximum(peak, np.maximum(np.abs(f["v"] @ q), np.abs(f["w"] @ q)))
        X = X / peak
        return X * np.sign(X[np.argmax(np.abs(X), axis=0), np.arange(X.shape[1])])

    @property
    def eigenvalues(self) -> npt.NDArray[np.float64]:
        return self._modes[0].copy()

    @property
    def n_modes(self) -> int:
        return self._modes[1].shape[1]

    def mode(self, k: int) -> Dict[str, npt.NDArray[np.float64]]:
        """Mode ``k`` (0-based) at the frame nodes: ``dy, dz, beta, u`` (each (n_nodes,)) and ``xy``."""
        q = self._modes[1][:, k]
        return {"dy": q[0::4].copy(), "dz": q[1::4].copy(), "beta": q[2::4].copy(), "u": q[3::4].copy(),
                "xy": self.node_xy.copy()}

    def frame_matrices(self, n_modes: int) -> Dict[str, npt.NDArray[np.float64]]:
        """Classical GBT matrices of the first ``n_modes`` distortional modes: ``C`` (a''), ``D`` (a'), ``B`` (a)."""
        X = self._check(n_modes)
        m = X.shape[1]
        C = np.zeros((m, m))
        D = np.zeros((m, m))
        B = np.zeros((m, m))
        for e, f, wt, lid in self._gauss():
            K = self._laws[lid]
            q = X[self._element_dofs(e)]
            E2 = np.vstack([f["u"] @ q, 0 * f["u"] @ q, -f["w"] @ q, 0 * f["u"] @ q, 0 * f["u"] @ q])
            E1 = np.vstack([0 * f["u"] @ q, (f["u_s"] + f["v"]) @ q, 0 * f["u"] @ q, 0 * f["u"] @ q,
                            -(f["w_s"] + f["th"]) @ q])
            E0 = np.vstack([0 * f["u"] @ q, 0 * f["u"] @ q, 0 * f["u"] @ q, -f["th_s"] @ q, 0 * f["u"] @ q])
            g = f["gam"] @ q
            C += wt * E2.T @ K @ E2
            D += wt * E1.T @ K @ E1
            B += wt * (E0.T @ K @ E0 + self._shear[lid] * np.outer(g, g))
        return {"C": C, "D": D, "B": B}

    def _check(self, n_modes: int) -> npt.NDArray[np.float64]:
        if n_modes < 0 or n_modes > self.n_modes:
            raise ValueError(f"asked for {n_modes} cross-section modes; the section has {self.n_modes}")
        return self._modes[1][:, :n_modes]

    # ------------------------------------------------------------------ #
    # Warping modes (shear-deformable warping)
    # ------------------------------------------------------------------ #
    @cached_property
    def _axial_warping_stiffness(self) -> npt.NDArray[np.float64]:
        """``A = int Nx_0^T K_00 Nx_0 ds`` on the warping fields' rows (``_warping_basis``)."""
        an = self.analysis
        A = np.zeros((self._n_field, self._n_field))
        for g in an._gauss_points:
            d, row = self._field_row(g, g.Nx_local[0], g.Y[0, 3:6])
            np.add.at(A, np.ix_(d, d), g.weight * g.K[0, 0] * np.outer(row, row))
        return 0.5 * (A + A.T)

    @property
    def _n_field(self) -> int:
        """Rows of a warping field: the warping unknowns and, with ``junctions="faces"``, the shear strains
        ``[gamma_xy, gamma_xz, phi]`` that the rigid arms of the walls' ends follow in it. An arm ``v`` free
        of shear warps by ``link . (gamma_xy, gamma_xz, phi)`` from the joint to the wall's end
        (``ThinWalledSectionAnalysis._point``), a jump that the unknowns, all at the joints, do not hold."""
        return self.analysis.n_dof + (0 if self.analysis.junctions == "points" else 3)

    def _field_row(self, g, row: np.ndarray, arm: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """``(rows, values)`` of a wall point's operator on a warping field: ``row`` on the element's
        unknowns, ``arm`` on the shear strains of the arms."""
        n = self.analysis.n_dof
        if self._n_field == n:
            return g.dofs, row
        return np.append(g.dofs, [n, n + 1, n + 2]), np.append(row, arm)

    def _field_axial(self, g, Om: np.ndarray) -> npt.NDArray[np.float64]:
        """Warping of the fields ``Om`` at a wall point."""
        d, row = self._field_row(g, g.Nx_local[0], g.Y[0, 3:6])
        return row @ Om[d]

    @cached_property
    def _shear_warping_stiffness(self) -> npt.NDArray[np.float64]:
        """``E = int B_1^T K_11 B_1 ds`` on the warping fields' rows, the walls' own shear with the jump of the arms."""
        an = self.analysis
        if self._n_field == an.n_dof:
            return an._matrices["E"].toarray()
        E = np.zeros((self._n_field, self._n_field))
        for g in an._law_points:
            d, row = self._field_row(g, g.B_local[1], np.zeros(3) if g.arm_shear is None else g.arm_shear)
            np.add.at(E, np.ix_(d, d), g.weight * g.K[1, 1] * np.outer(row, row))
        return 0.5 * (E + E.T)

    @cached_property
    def _uniform_amplitudes(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """``(M0, rho)`` (n_sv, 6) and (3, 6), per unit section force: the Saint-Venant warping in the warping fields, whose
        columns are ``A``-orthogonal, and its plane part in ``1, y, z``."""
        sol, A = self.analysis._solution, self._axial_warping_stiffness
        Om, plane = self._warping_basis[0][:, :self._warping_basis[1]], self.analysis._rigid_warping[:self._n_field]
        W = np.vstack([sol["W0"], sol["P0"][3:6]])[:self._n_field]
        M0, rho = (np.linalg.solve(Q.T @ A @ Q, Q.T @ A @ W) for Q in (Om, plane))
        return M0, rho

    @cached_property
    def _uniform_warping(self) -> npt.NDArray[np.float64]:
        """``M`` (n_sv, 6): the amplitudes of the warping fields in a uniform beam per unit ``psi6``.

        The Saint-Venant warping has a plane part ``y`` or ``z`` beside them, which shears the walls as ``gamma_xy`` and
        ``gamma_xz`` do. So the walls are at the strains ``P0`` of the Saint-Venant solution plus that shear, where the
        beam is at ``psi6``. Laminates with coupled stretch and shear make the two differ under an axial force and
        moments too (R5 section 3.13)."""
        an, (M0, rho) = self.analysis, self._uniform_amplitudes
        walls, reach = an._solution["P0"].copy(), np.eye(6)
        walls[3:5] += rho[1:]
        reach[3:, 3:] = self._shear_reach
        return M0 @ np.linalg.solve(walls, reach)

    def _warping_lag(self, p: int) -> npt.NDArray[np.float64]:
        """``(p, 6 + p)``: the lag ``b - M psi`` of the first ``p`` warping amplitudes behind a uniform beam's
        (``_uniform_warping``), per ``[psi6, b]``."""
        lag = np.hstack([np.zeros((p, 6)), np.eye(p)])
        lag[:len(self._uniform_warping), :6] = -self._uniform_warping
        return lag

    @cached_property
    def _twist_of_modes(self) -> npt.NDArray[np.float64]:
        """The twist rate that each warping mode stands for in the walls' own twist (``_twist_lag``): that of ``_twist_carried``.

        Laminates that couple stretch with shear warp under an axial force and moments too, and the warping of a twist may then
        be a combination of others. No choice gives every uniform beam its own twist, and this is the nearest
        one: least squares over the six section forces, each at unit strain energy."""
        twist = self._twist_carried[0] @ self._warping_basis[0]
        k = self.n_sv_warping
        if k > len(self._twist_warping[3]) > 0:
            S = np.linalg.inv(self.analysis.stiffness)
            scale = 1.0 / np.sqrt(np.diag(S))
            twist[:k] = (S[5] * scale) @ np.linalg.pinv(self._uniform_amplitudes[0] * scale, rcond=_SAME_WARPING)
        return twist

    def _twist_lag(self, p: int) -> npt.NDArray[np.float64]:
        """``kappa_xs`` (6 + p,), the same in every straight wall, of the warping amplitudes' lag per ``[psi6, b]``.
        On a curve drawn in straight pieces ``ThinWalledSectionAnalysis._warping_twist_at`` times it.

        The warping varies through a wall by ``-n r_n`` times the twist rate that the amplitudes stand for
        (``_twist_of_modes``), and ``r_n`` changes along the wall by one per unit length. Where the
        amplitudes lag behind the beam's twist that strain ``-2 phi`` lacks as much (R5 section 3.15)."""
        return -self._twist_of_modes[:p] @ self._warping_lag(p)

    def _arm_shear(self, p: int) -> npt.NDArray[np.float64]:
        """``(3, 6 + p)``: the shear strains by which the arms of walls that end at faces leave the beam's, per ``[psi6, b]``.

        The beam strains ``psi`` alone put the arms at the beam's shear strains, and the amplitudes
        ``M psi`` of the Saint-Venant warping are what goes with them. The amplitudes are free of
        ``psi`` in a beam (zero at a clamped end), and there the arms follow the warping, by
        ``Gamma (b - M psi)`` (R5 section 3.13)."""
        return self._warping_basis[0][self.analysis.n_dof:, :p] @ self._warping_lag(p)

    def _lag_work(self, X: np.ndarray, Om: np.ndarray) -> npt.NDArray[np.float64]:
        """What ``_wall_energy`` counts too much: stress that does no work on the lag ``b - M psi`` of the warping, per strain
        of ``stiffness`` (R5 sections 3.13 and 3.15).

        Along a wall the flow of a uniform beam does none over the section, with the rigid arms of walls that end at faces,
        through which it runs on. Through a wall the lag's twist (``_twist_lag``) is half of its strain and
        ``gamma_xn``, which the wall law does not have, the other half, and the walls' twisting moment does none over both.

        With ``s``, ``v`` and ``c`` the wall strains of the uniform beam, of ``b'`` and the modes, and of the lag, the
        work is that of the part of ``s + v`` in the span of the uniform beam's strains and of any twist
        of the walls. What stays is a sum of squares, so the stiffness is never negative."""
        m, p = X.shape[1], Om.shape[1]
        n = 6 + 2 * p + 3 * m
        if not p:
            return np.zeros((n, n))
        lag, rest, b = self._warping_lag(p), np.r_[6:6 + p, 6 + 2 * p:n], np.arange(6 + p, 6 + 2 * p)
        beam = np.zeros((n, 6))                                            # the uniform beam's psi and b
        beam[:6], beam[b] = np.eye(6), -lag[:, :6]
        energy, free = self._wall_energy(X, Om), self._wall_energy(X, Om, twist_free=True)
        on = np.zeros((n, p))
        on[:6] = beam.T @ energy[:, b]
        on[rest] = energy[np.ix_(rest, b)] - free[np.ix_(rest, b)]
        # a uniform beam that only twists its walls has no energy in ``free``, and does no work there
        ss = beam.T @ free @ beam + _TWIST_ONLY * np.diag(np.diag(beam.T @ energy @ beam))
        on[rest] += free[rest] @ beam @ np.linalg.solve(ss, beam.T @ free[:, b])
        work = np.zeros((n, n))
        work[:, np.r_[:6, b]] = on @ lag
        return work + work.T

    @cached_property
    def _warping_basis(self) -> Tuple[npt.NDArray[np.float64], int, npt.NDArray[np.float64]]:
        """Warping modes on the Saint-Venant warping DOFs: ``(Omega, n_sv, mu)``. With
        ``junctions="faces"`` three more rows hold the shear strains that the walls' rigid arms follow
        (``_n_field``): those of the beam strains for the Saint-Venant fields, none for the others.

        The first ``n_sv`` columns span the Saint-Venant warping of the six beam
        strains and their rates (``W0``, ``W1``), so uniform and linearly varying
        section forces are reproduced exactly. The rest are shear-lag modes from
        ``E x = mu A x`` in the complement, lowest first. All columns are
        ``A``-orthogonal to the rigid axial fields ``1, y, z`` and to each other.
        """
        an = self.analysis
        A = self._axial_warping_stiffness
        E = self._shear_warping_stiffness
        n = an.n_dof
        sol = an._solution
        arms = self._n_field > n
        R = an._rigid_warping if arms else an._rigid_modes
        sv0, sv1 = ((np.vstack([sol[w], sol[p][3:6]]) for w, p in (("W0", "P0"), ("W1", "P1"))) if arms
                    else (sol["W0"], sol["W1"]))

        def deflate(W, Q):
            if Q.shape[1] == 0:
                return W
            return W - Q @ np.linalg.solve(Q.T @ A @ Q, Q.T @ A @ W)

        def orthonormal(W):
            # scale columns first: the force and rate fields differ by many orders
            nrm = np.sqrt(np.maximum(np.einsum("ik,ij,jk->k", W, A, W), 0.0))
            big = nrm > 1e-12 * max(nrm.max(), 1e-300)
            W = W[:, big] / nrm[big]
            G = W.T @ A @ W
            lam, V = np.linalg.eigh(0.5 * (G + G.T))
            keep = lam > 1e-10 * max(lam.max(), 1e-300)
            return W @ V[:, keep] / np.sqrt(lam[keep])

        Rr = orthonormal(R)
        W0, W1 = deflate(sv0, Rr), deflate(sv1, Rr)
        # A Saint-Venant field the section does not have (the torsional warping of a
        # tube, say) comes out of the solve as round-off. Measure each field by its
        # shear energy against its force's compliance, a section-independent ratio,
        # not against the largest field: on a tube that is itself a small
        # discretisation residue, and the round-off would be kept as a mode.
        flex = np.diag(sol["flexibility"])
        pts = np.array([g.position for g in an._gauss_points])
        size = float(np.ptp(pts, axis=0).max())
        r0 = np.einsum("ik,ij,jk->k", W0, E, W0) / flex
        r1 = np.einsum("ik,ij,jk->k", W1, E, W1) / (flex * size**2)
        Wsv = orthonormal(np.hstack([W0[:, r0 > _SV_FIELD_TOL], W1[:, r1 > _SV_FIELD_TOL]]))
        # order the Saint-Venant modes by their shear stiffness too
        mu_sv, Y = eigh(Wsv.T @ E @ Wsv, Wsv.T @ A @ Wsv)
        Wsv = Wsv @ Y
        Q = np.hstack([Rr, Wsv])
        held = (A @ Q).T
        P = null_space(held[:, :n])
        if P.shape[1]:
            X = np.vstack([P, np.zeros((3, P.shape[1]))]) if arms else P
            for _ in range(3):
                mu_x, Yx = eigh(X.T @ E @ X, X.T @ A @ X)
                X = X @ Yx
        else:
            X = np.zeros((self._n_field, 0))
        Om = np.hstack([Wsv, X])
        Om = Om / np.abs(Om[:n]).max(axis=0)
        Om = Om * np.sign(Om[np.argmax(np.abs(Om[:n]), axis=0), np.arange(Om.shape[1])])
        mu = np.einsum("ik,ij,jk->k", Om, E, Om) / np.einsum("ik,ij,jk->k", Om, A, Om)
        return Om, Wsv.shape[1], mu

    @property
    def n_sv_warping(self) -> int:
        """Warping modes that are always carried, the span of the Saint-Venant warping."""
        return self._warping_basis[1]

    @property
    def n_shear_modes(self) -> int:
        """Extra (shear-lag) warping modes available beyond the Saint-Venant ones."""
        return self._warping_basis[0].shape[1] - self._warping_basis[1]

    @property
    def warping_eigenvalues(self) -> npt.NDArray[np.float64]:
        """``E_jj / A_jj`` of each warping mode (1 / length^2): Saint-Venant ones, then shear-lag ones."""
        return self._warping_basis[2].copy()

    def warping_mode(self, j: int) -> npt.NDArray[np.float64]:
        """Warping mode ``j`` on the Saint-Venant warping DOFs (``analysis.point_dof`` for section points)."""
        return self._warping_basis[0][:self.analysis.n_dof, j].copy()

    def _check_warping(self, n_shear: int) -> npt.NDArray[np.float64]:
        if n_shear < 0 or n_shear > self.n_shear_modes:
            raise ValueError(f"asked for {n_shear} shear-lag modes; the section has {self.n_shear_modes}")
        return self._warping_basis[0][:, :self.n_sv_warping + n_shear]

    def n_warping(self, n_shear: int = 0) -> int:
        """Warping amplitudes per node for ``n_shear`` extra shear-lag modes."""
        return self.n_sv_warping + n_shear

    # ------------------------------------------------------------------ #
    # GBT section stiffness, mass and wall loads
    # ------------------------------------------------------------------ #
    def _locate(self, wall_id: int, position: np.ndarray) -> Tuple[Dict, float]:
        els = self._wall_elements[wall_id]
        e0 = self._elements[els[0]]
        s = float((position - e0["a"]) @ e0["t"])
        starts = np.cumsum([0.0] + [self._elements[i]["le"] for i in els[:-1]])
        k = int(np.clip(np.searchsorted(starts, s, side="right") - 1, 0, len(els) - 1))
        e = self._elements[els[k]]
        return e, (s - starts[k]) / e["le"]

    def stiffness(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Right-handed GBT section stiffness, square of size ``6 + 2p + 3m``.

        Strains ``[psi6, b'(p), b(p), a''(m), a'(m), a(m)]`` with ``p = n_warping(n_shear)``.
        The beam strains act with plane-section kinematics; all warping is carried by
        the amplitudes ``b`` of the warping modes, so a restrained end (``b = 0``) gives
        shear lag and warping-restraint effects. Wall strains::

            eps_xx   = Z_0 psi6 + Omega b' + u_k a_k''
            gamma_xs = Z_1 psi6 + Omega_s b
            kappa_xx = Z_2 psi6 - r_n q.Omega b' - w_k a_k''   (r_n about the axis of twist)
            kappa_ss = -theta_k,s a_k
            kappa_xs = -2 phi - q.Omega (b - b_SV) - (w_k,s + theta_k) a_k'

        with ``q.Omega b`` the twist rate that the warping amplitudes stand for
        (``_twist_carried``), ``b_SV`` the amplitudes that go with ``psi6`` in a uniform beam and ``theta_k = w_k,s`` for Kirchhoff walls. Mindlin walls (``wall_theory="mindlin"``)
        add the ring shear energy ``S gamma_sn^2`` with ``gamma_sn = (w_k,s - theta_k) a_k``.
        """
        X = self._check(n_modes)
        Om = self._check_warping(n_shear)
        return self._wall_energy(X, Om) - self._lag_work(X, Om)

    def _wall_energy(self, X: np.ndarray, Om: np.ndarray, twist_free: bool = False) -> npt.NDArray[np.float64]:
        """The strain energy of the walls and of the slips under them, per strain of ``stiffness``; ``twist_free``
        that of walls without torsion of their own (``_without_torsion``)."""
        m, p = X.shape[1], Om.shape[1]
        n = 6 + 2 * p + 3 * m
        K = np.zeros((n, n))
        o_a = 6 + 2 * p + 2 * m
        for g in self.analysis._gauss_points:
            H, e = self._strain_map(g, X, Om)
            lid = e["wall"].laminate_id
            law = self._laws[lid]
            K += g.weight * H.T @ (_without_torsion(law) if twist_free else law) @ H
            if self._shear[lid] > 0.0:
                ex, xi = self._locate(g.wall_id, g.position)
                gam = self._fields(ex, xi)["gam"] @ X[self._element_dofs(ex)]
                K[o_a:, o_a:] += g.weight * self._shear[lid] * np.outer(gam, gam)
        for g in self.analysis._foot_points:      # the buried ends that slip (thin_walled.junctions)
            slip = g.B_local[1] @ Om[g.dofs]
            K[6 + p:6 + 2 * p, 6 + p:6 + 2 * p] += g.weight * g.K[1, 1] * np.outer(slip, slip)
        return 0.5 * (K + K.T)

    @cached_property
    def _shear_reach(self) -> npt.NDArray[np.float64]:
        """``S`` (3, 3): the wall shear state per beam strain ``[gamma_xy, gamma_xz, phi]``.

        The shear force of a section is carried by the walls' shear flow and by the slope of
        their own bending moment, ``V = int N_xs t ds + int M_xx' n ds``. The second part is
        ``-G V`` with ``G = Q^T P1 + L_y^T W1`` of the Saint-Venant solution (a curvature that
        grows at the rate ``V`` sets). It is small for thin walls, but a wall whose material
        sits off its reference line (a spar cap inside the skin) has ``M_xx = N_xx e``: the
        webs then reach between the caps, not between the lines, and carry more shear flow
        than ``V`` over the lines' distance. The GBT strains hold no rate of the shear strain,
        so the work ``V gamma`` is kept instead: the shear flow answers ``(I + G) V`` and,
        conjugate to it, the shear strains ``S = (I + G)^-T``.
        """
        an = self.analysis
        m, sol = an._matrices, an._solution
        G = np.zeros((3, 3))
        G[:, :2] = (m["Q"].T @ sol["P1"] + m["Ly"].T @ sol["W1"])[3:6, 3:5]
        return np.linalg.inv(np.eye(3) + G).T

    @cached_property
    def _twist_carried(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """``(q, t)``: a warping field ``w`` stands for the twist rate ``q @ w``, about the axis on
        which a torque turns the section, ``[gamma_xy, gamma_xz, phi] = t (q @ w)`` with ``t[2] = 1``.

        A twisted Kirchhoff wall warps through its thickness too, by ``-n u_n'``, so a twist rate that
        changes along the beam bends it, ``kappa_xx = -(n . gamma' + r_n phi')``. The GBT strains
        hold no rate of the beam strains. The warping amplitudes follow a twist and vanish with it
        at a clamped end, and carry it. ``q`` is 1 on the warping of the torque and 0 on those of
        the shear forces through the shear centre, whose wall moments ``_shear_reach`` counts.
        Zero for a section that does not warp in torsion."""
        W, Psi, A, _ = self._twist_warping
        E, S = self.analysis._matrices["E"], np.linalg.inv(self.analysis.stiffness)
        q = np.zeros(self._n_field)
        n = self.analysis.n_dof
        if W.shape[1]:
            q[:n] = E @ (W[:n] @ np.linalg.solve(A, np.eye(len(A))[0]))
        if W.shape[1] and self._n_field > n:         # the fields hold the twist that their arms follow
            arms, torque = self._warping_basis[0][-1, :self.n_sv_warping] @ self._uniform_amplitudes[0][:, 5], S[5, 5]
            if abs(arms - torque) < 1e-3 * torque:   # unless two of them warp the walls alike, and only one is kept
                q = np.eye(self._n_field)[-1]
        return q, Psi[:, 0]

    @cached_property
    def _twist_warping(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64], List[int]]:
        """``(W, Psi, A, kept)``: the shear strains ``Psi`` (3, 3) of a torque, per unit twist, and of the two shear forces
        that do not twist the section; the warpings (``_n_field``, k) of the ``kept`` of them, and their shear
        energies ``A`` (k, k)."""
        an = self.analysis
        E, R, S = an._matrices["E"], an._matrices["R"][:, 3:6], np.asarray(an._solution["flexibility"])[3:6, 3:6]
        Om = self._check_warping(0)
        Psi = np.column_stack([S[:, 2] / S[2, 2], S[:, :2] - np.outer(S[:, 2], S[2, :2]) / S[2, 2]])
        if not Om.shape[1]:
            return np.zeros((self._n_field, 0)), Psi, np.zeros((0, 0)), []
        on = Om[:an.n_dof]
        W = -Om @ np.linalg.solve(on.T @ (E @ on), on.T @ (R @ self._shear_reach @ Psi))
        A = W.T @ ((self._shear_warping_stiffness if self._n_field > an.n_dof else E) @ W)
        size = np.einsum("ik,ij,jk->k", Psi, an._matrices["A"][3:6, 3:6], Psi)
        kept: List[int] = []
        for k in range(3):                      # the torque's first, then what is not among those before it
            rest = A[k, k] - (A[k, kept] @ np.linalg.solve(A[np.ix_(kept, kept)], A[kept, k]) if kept else 0.0)
            if rest > max(_SV_FIELD_TOL * size[k], 1e-8 * A[k, k]):
                kept.append(k)
            elif k == 0:
                break
        return W[:, kept], Psi, A[np.ix_(kept, kept)], kept

    def _strain_map(self, g, X, Om) -> Tuple[npt.NDArray[np.float64], Dict]:
        """``H`` (5, 6 + 2p + 3m): GBT wall strains per strain of ``stiffness`` at a section point."""
        m, p = X.shape[1], Om.shape[1]
        n = 6 + 2 * p + 3 * m
        o_a = 6 + 2 * p
        H = np.zeros((5, n))
        H[_BEAM_ROWS, :6] = g.Z
        H[0, 6:6 + p] = self._field_axial(g, Om)
        H[1, 6 + p:o_a] = g.B_local[1] @ Om[g.dofs]
        twist, turn = self._twist_carried
        H[2, 6:6 + p] = (g.Y[2, 3:6] @ turn) * (twist @ Om)
        e, xi = self._locate(g.wall_id, g.position)
        f = self._fields(e, xi)
        q = X[self._element_dofs(e)]
        H[0, o_a:o_a + m] = f["u"] @ q
        H[2, o_a:o_a + m] = -(f["w"] @ q)
        H[1, o_a + m:o_a + 2 * m] = (f["u_s"] + f["v"]) @ q
        H[4, o_a + m:o_a + 2 * m] = -((f["w_s"] + f["th"]) @ q)
        H[3, o_a + 2 * m:] = -(f["th_s"] @ q)
        H[:, 3:6] = H[:, 3:6] @ self._shear_reach
        if p:
            H[4, np.r_[:6, 6 + p:o_a]] += self.analysis._warping_twist_at(g) * self._twist_lag(p)
            if g.arm_shear is not None:
                H[1, np.r_[:6, 6 + p:o_a]] += g.arm_shear @ self._arm_shear(p)
        return H, e

    def wall_strain_map(self, wall_id: int, s: float, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Right-handed GBT wall strains (5, ...) per strain of ``stiffness(n_modes, n_shear)`` at ``s`` on a wall.

        Rows ``[eps_xx, gamma_xs, kappa_xx, kappa_ss, kappa_xs]``.
        """
        g = self.analysis.point_at(wall_id, s)
        return self._strain_map(g, self._check(n_modes), self._check_warping(n_shear))[0]

    def _displacement_map(self, g, X, Om) -> Tuple[npt.NDArray[np.float64], Dict]:
        """``Pi`` (3, 6 + p + 2m): wall displacement per ``[u, v, w, theta, b(p), a(m), a'(m)]``."""
        m, p = X.shape[1], Om.shape[1]
        n = 6 + p + 2 * m
        y, z = g.position
        e, xi = self._locate(g.wall_id, g.position)
        f = self._fields(e, xi)
        q = X[self._element_dofs(e)]
        t, nn = e["t"], e["n"]
        v_k, w_k, u_k = f["v"] @ q, f["w"] @ q, f["u"] @ q
        Pi = np.zeros((3, n))
        Pi[0, [0, 4, 5]] = [1.0, z, -y]
        Pi[1, [1, 3]] = [1.0, -z]
        Pi[2, [2, 3]] = [1.0, y]
        Pi[0, 6:6 + p] = self._field_axial(g, Om)
        o = 6 + p
        Pi[1, o:o + m] = v_k * t[0] + w_k * nn[0]
        Pi[2, o:o + m] = v_k * t[1] + w_k * nn[1]
        Pi[0, o + m:] = u_k
        return Pi, e

    def mass(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Section mass for ``[u, v, w, theta_x, theta_y, theta_z, b(p), a(m), a'(m)]``.

        Kinetic energy ``1/2 int rho_A |u_dot|^2 ds`` with the wall displacement
        ``u_x = u - y theta_z + z theta_y + Omega_j b_j + u_k a_k'`` and
        ``(u_y, u_z) = (v - z theta_x, w + y theta_x) + d_k a_k``.
        """
        X, Om = self._check(n_modes), self._check_warping(n_shear)
        n = 6 + Om.shape[1] + 2 * X.shape[1]
        M = np.zeros((n, n))
        for g in self.analysis._gauss_points:
            Pi, e = self._displacement_map(g, X, Om)
            rho = self.analysis.laminates[e["wall"].laminate_id].mass_per_area
            M += g.weight * rho * Pi.T @ Pi
        return 0.5 * (M + M.T)

    def shape_moments(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Moments of each field of the mass order over the section, ``(n, 3 N_MOMENTS)``: the
        integrals of its three displacement components against ``_monomials`` of the section
        coordinates scaled to its bounding box (``gbt_alignment``)."""
        return self._moments(self._check(n_modes), self._check_warping(n_shear))

    def _moments(self, X: np.ndarray, Om: np.ndarray) -> npt.NDArray[np.float64]:
        """``shape_moments`` of the modes ``X`` (frame DOFs) and the warping fields ``Om``."""
        n = 6 + Om.shape[1] + 2 * X.shape[1]
        pts = [g.position for g in self.analysis._gauss_points]
        c, h = _box(np.array(pts))
        out = np.zeros((n, 3 * N_MOMENTS))
        for g in self.analysis._gauss_points:
            Pi, _ = self._displacement_map(g, X, Om)
            out += g.weight * np.kron(Pi.T, _monomials((np.asarray(g.position) - c) / h)[None, :]).reshape(n, 3 * N_MOMENTS)
        return out

    @cached_property
    def _motion_map(self) -> npt.NDArray[np.float64]:
        """The frame DOFs' in-plane displacement ``(y, z)`` at three points of each frame element, weighted
        so that its sum of squares is the mean square over the walls. The points are material
        ones, so sections with the same walls compare point by point (``gbt_alignment.metric_turn``)."""
        xg, wg = np.polynomial.legendre.leggauss(3)
        out = np.zeros((6 * len(self._elements), self.n_frame_dof))
        for k, e in enumerate(self._elements):
            d = self._element_dofs(e)
            for i, (x, w) in enumerate(zip(xg, wg)):
                f = self._fields(e, 0.5 * (1.0 + x))
                out[np.ix_([6 * k + 2 * i, 6 * k + 2 * i + 1], d)] += np.sqrt(0.5 * w * e["le"]) * (
                    np.outer(e["t"], f["v"]) + np.outer(e["n"], f["w"]))
        return out / np.sqrt(sum(e["le"] for e in self._elements))

    def alignment_fields(self, X: np.ndarray, Om: np.ndarray, match: float = 1.0) -> "GBTFields":
        """The modes ``X`` (frame DOFs) and warping fields ``Om`` as ``gbt_alignment.align_gbt_pair`` compares them."""
        return GBTFields(self.node_xy - self.node_xy.mean(axis=0), self._motion_map @ X,
                         np.array(Om[:self.analysis.n_dof]), self._moments(X, Om), match)

    def geometric_tensor(self, n_modes: int, n_shear: int = 0) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """Second-order (geometric) terms of the in-plane motion, linear in the GBT strains.

        The in-plane wall displacement is ``d = Pi q`` with ``q = [v, w, theta_x, a(m)]``
        (``Pi`` the rows ``u_y, u_z`` of ``_displacement_map``). Its quadratic strains
        against the prebuckling membrane resultants ``N_xx``, ``N_xs`` of a GBT strain
        state ``E`` (the strains of ``stiffness``) do the work

            1/2 q'^T X(E) q' + q'^T Y(E) q,   X = int N_xx Pi^T Pi ds,   Y = int N_xs Pi^T Pi_s ds,

        from ``eps_xx^(2) = 1/2 |d'|^2`` and ``gamma_xs^(2) = d' . d_,s``. Returns ``X`` and
        ``Y`` (each ``(3 + m, 3 + m, 6 + 2p + 3m)``) per unit ``E``, right-handed. For the
        rigid rows these are the terms of ``geometric_terms`` (``docs/element_library/
        second_order.md``) evaluated on the GBT stresses; the mode rows give local and
        distortional buckling.
        """
        X, Om = self._check(n_modes), self._check_warping(n_shear)
        m, p = X.shape[1], Om.shape[1]
        nq, nE = 3 + m, 6 + 2 * p + 3 * m
        TX = np.zeros((nq, nq, nE))
        TY = np.zeros((nq, nq, nE))
        for g in self.analysis._gauss_points:
            H, e = self._strain_map(g, X, Om)
            R = self._laws[e["wall"].laminate_id][:2] @ H          # [N_xx, N_xs] per unit E
            Pi, _ = self._displacement_map(g, X, Om)
            Pi = Pi[1:, np.r_[1, 2, 3, 6 + p:6 + p + m]]           # (2, nq) on [v, w, theta, a]
            ex, xi = self._locate(g.wall_id, g.position)
            w_s = self._fields(ex, xi)["w_s"] @ X[self._element_dofs(ex)]
            t, nn = ex["t"], ex["n"]
            Ps = np.zeros((2, nq))
            Ps[:, 2] = [-t[1], t[0]]
            Ps[:, 3:] = np.outer(nn, w_s)
            TX += g.weight * np.einsum("ia,ib,e->abe", Pi, Pi, R[0])
            TY += g.weight * np.einsum("ia,ib,e->abe", Pi, Ps, R[1])
        return TX, TY

    def brazier_tensor(self, n_modes: int, n_shear: int = 0) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """Terms of the beam curvature acting on the modes' in-plane motion (Brazier), right-handed.

        A mode ``k`` moves a wall point by ``d_k a_k`` in the section plane, so under the beam
        curvatures the fibre there is strained by ``e_B = sum_k a_k g_k . kappa`` with
        ``g_k = (d_z, -d_y)`` and ``kappa = (kappa_y, kappa_z)`` (the fibre strain
        ``eps + z kappa_y - y kappa_z`` at the moved point). With the wall's axial resultant
        ``N_xx`` of the GBT strains ``E`` and its axial stiffness ``A_11`` that does the work

            sum_k a_k kappa^T T_k E + 1/2 sum_kl a_k a_l kappa^T Q_kl kappa,

        ``T = int g N_xx ds`` (``(m, 2, 6 + 2p + 3m)``) and ``Q = int A_11 g g ds``
        (``(m, m, 2, 2)``). Compressed walls bow towards the neutral axis: the flattening of
        a bent box or tube.
        """
        X, Om = self._check(n_modes), self._check_warping(n_shear)
        m, p = X.shape[1], Om.shape[1]
        nE = 6 + 2 * p + 3 * m
        T = np.zeros((m, 2, nE))
        Q = np.zeros((m, m, 2, 2))
        o = 6 + p
        for g in self.analysis._gauss_points:
            H, e = self._strain_map(g, X, Om)
            K = self._laws[e["wall"].laminate_id]
            Pi, _ = self._displacement_map(g, X, Om)
            d = Pi[1:, o:o + m]                                  # (2, m): d_y, d_z per mode
            gk = np.stack([d[1], -d[0]], axis=1)                 # (m, 2)
            T += g.weight * np.einsum("kc,e->kce", gk, K[0] @ H)
            Q += g.weight * K[0, 0] * np.einsum("kc,ld->klcd", gk, gk)
        return T, Q

    def wall_load(self, loads: Dict[int, Tuple[float, float, float]], n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Generalised load per length from uniform wall surface loads, in the order of ``mass``.

        ``loads`` maps ``wall_id`` to ``(p_x, p_s, p_n)`` (force per area along ``x``,
        the wall tangent and the wall normal).
        """
        unknown = sorted(set(loads) - {w.wall_id for w in self.section.walls})
        if unknown:
            raise ValueError(f"wall loads name unknown walls {unknown}")
        X, Om = self._check(n_modes), self._check_warping(n_shear)
        f = np.zeros(6 + Om.shape[1] + 2 * X.shape[1])
        for g in self.analysis._gauss_points:
            if g.wall_id not in loads:
                continue
            Pi, e = self._displacement_map(g, X, Om)
            px, ps, pn = loads[g.wall_id]
            f += g.weight * Pi.T @ np.array([px, ps * e["t"][0] + pn * e["n"][0], ps * e["t"][1] + pn * e["n"][1]])
        return f


def _box(points: np.ndarray):
    """Centre and half-sizes of the bounding box of ``points`` (n, 2)."""
    lo, hi = points.min(axis=0), points.max(axis=0)
    return 0.5 * (lo + hi), np.maximum(0.5 * (hi - lo), 1e-12)


#: harmonics of the angle round the section's centre in a field's signature
_HARMONICS = 16
#: functions a field's displacement components are integrated against (``_monomials``)
N_MOMENTS = 10 + 2 * (_HARMONICS - 1)


def _monomials(q: np.ndarray) -> np.ndarray:
    """The ten monomials of degree up to 3 in ``q = (y, z)``, then ``cos`` and ``sin`` of 2 to
    ``_HARMONICS`` times the angle of ``q`` about the origin. The monomials tell the fields that
    move the whole section apart, the harmonics those with several waves round its outline, which
    have next to no low moments."""
    y, z = q
    n = np.arange(2, _HARMONICS + 1) * np.arctan2(z, y)
    return np.concatenate([[1.0, y, z, y * y, y * z, z * z, y**3, y * y * z, y * z * z, z**3], np.cos(n), np.sin(n)])
