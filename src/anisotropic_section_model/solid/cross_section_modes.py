# anisotropic_section_model/solid/cross_section_modes.py
"""Cross-section deformation modes of sections meshed in 2D: GBT on a continuum section.

The same generalised beam as ``thin_walled.cross_section_modes`` (and the same strain and
mass orders, so ``LinearGBTBeamElement3D`` takes either), with the walls replaced by the
2D mesh of ``SolidSectionAnalysis``. Each section point moves as::

    u_x       = u - y theta_z + z theta_y + Omega_j b_j + u_k a_k'
    (u_y, u_z) = (v - z theta_x, w + y theta_x) + S psi6 + d_k a_k

- ``Omega_j`` (axial warping, amplitudes ``b_j``) span the axial part of the Saint-Venant
  warping of the six beam strains and their rates (``W0``, ``W1``), less the rigid axial
  fields ``1, y, z``. With ``b`` free a uniform or linearly varying force state is the
  Saint-Venant one; ``b = 0`` at a support keeps the section plane there.
- ``S psi6`` is the in-plane (Poisson) part of the Saint-Venant warping per unit beam
  strain, slaved to the beam strains. Without it the plane section would be held in
  plane strain and EA would be up to 35 % stiff.
- ``d_k`` (amplitudes ``a_k``) are distortional modes: the lowest in-plane modes of the
  section's own plane-strain stiffness against its area (``K d = lambda M d``), the three
  rigid in-plane motions removed. ``u_k`` is the axial warping that goes with them, the
  field that minimises the out-of-plane shear energy of ``a_k'`` (the continuum form of the
  Vlasov hypothesis of no membrane shear), with zero mean.
- The axial strain of ``a_k''`` (``N_x u_k``) comes with a slaved through-thickness strain
  that makes the stress across the wall zero (``sigma_nn = 0``, ``n`` normal to the wall
  direction ``alpha`` of each element), as in plate theory. Without it the wall's
  longitudinal bending is held in plane strain: ``C`` is ``(1 - nu) / ((1 + nu)(1 - 2 nu))``
  times the plate value instead of ``1 / (1 - nu^2)``, 22 % stiff for ``nu = 0.3``, and
  local buckling 6 to 10 % high.
- The axial strains of ``b'`` and ``a''`` (``N_x Omega``, ``N_x u_k``) also come with a hoop
  strain ``eps_ss``, uniform across the wall and linear along it over each wall station (``SectionMesh.stations``),
  that makes the station's hoop force zero (``int sigma_ss dn = 0``), with ``sigma_nn = 0``
  kept: the thin-walled ``N_ss = 0``. Being uniform across the wall it leaves the wall's hoop
  bending restrained, as ``kappa_ss`` is in the thin-walled wall law. Without it the
  warping and distortion stiffnesses of a membrane-dominated mode are up to
  ``1 / (1 - nu^2)`` stiff: the torsion-distortion frequency of a box was 2.4 % above a
  C3D20R model of the same mesh, 0.5 % with it. A mesh without stations (``stations``
  ``None``) keeps the hoop strain restrained and ``b'`` in plane strain, as before.

3D strains, Voigt ``[xx, yy, zz, yz, xz, xy]``, per generalised strain
``[psi6, b'(p), b(p), a''(m), a'(m), a(m)]``, with ``B`` and ``N_x`` the section's
in-plane-gradient and x-derivative operators::

    psi6: Z + B S          b': N_x Omega      b: B Omega
    a'':  N_x u_k          a': B u_k + N_x d_k          a: B d_k

The stiffness is ``int H^T C H dA``, so material coupling (Poisson, anisotropy) between
distortion and the beam strains is kept. Extra shear-lag modes are not offered for 2D
sections (``n_shear_modes = 0``), and wall loads need a thin-walled section.

Public API
----------
SolidCrossSectionModes.
"""

from __future__ import annotations

from functools import cached_property
from typing import Dict, List, Tuple

import numpy as np
import numpy.typing as npt
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

__all__ = ["SolidCrossSectionModes"]

#: distortional modes computed at most
MAX_MODES = 12
#: a Saint-Venant warping field whose shear energy is below this fraction of its force's
#: complementary energy is round-off (it reaches 1e-24 on tubes with walls 1e-3 of the radius), not a
#: field of the section (plies 0.1 degrees off the axis give 1e-15)
_SV_FIELD_TOL = 1e-20


class SolidCrossSectionModes:
    """GBT modes, stiffness and mass of a ``SolidSectionAnalysis`` (right-handed).

    On a section solved with ``taper_rates`` the fields are its prismatic station's, which
    follow the material points; the matrices are the tapered station's and
    ``stiffness_rate`` and ``mass_rate`` their rates along the beam (R5 section 3.9).
    """

    def __init__(self, analysis, max_modes: int = MAX_MODES) -> None:
        analysis.mesh.require("solid GBT")
        self.analysis = analysis
        self.max_modes = int(max_modes)
        #: a section solved with ``taper_rates``: the fields are its prismatic station's
        self.tapered = getattr(analysis, "taper_rates", None) is not None
        self._station: "SolidCrossSectionModes" = (SolidCrossSectionModes(analysis._straight, max_modes)
                                                   if self.tapered else self)

    # ------------------------------------------------------------------ #
    # Assembled section operators (full nodal vectors, 3 per node: g_x, g_y, g_z)
    # ------------------------------------------------------------------ #
    @cached_property
    def _operators(self):
        an = self.analysis
        nf = an.n_full
        rows, cols = [], []
        vals: Dict[str, list] = {k: [] for k in ("Exx", "Exd", "Kd", "Ax", "Md")}
        by_el: Dict[int, List] = {}
        for p in an._points:
            by_el.setdefault(p.element, []).append(p)
        for pts in by_el.values():
            d = pts[0].dofs
            nd = d.size
            blocks = {k: np.zeros((nd, nd)) for k in vals}
            xs, ys = np.arange(0, nd, 3), np.r_[np.arange(1, nd, 3), np.arange(2, nd, 3)]
            for p in pts:
                w = p.weight
                Bx = p.B[:, xs]                     # gradient of g_x: the out-of-plane shears
                Nd = p.Nx[:, ys]                    # d_k into the out-of-plane shears
                Bd = p.B[:, ys]                     # in-plane strains of d_k
                b = blocks
                b["Exx"][np.ix_(xs, xs)] += w * Bx.T @ p.C @ Bx
                b["Exd"][np.ix_(xs, ys)] += w * Bx.T @ p.C @ Nd
                b["Kd"][np.ix_(ys, ys)] += w * Bd.T @ p.C @ Bd
                b["Ax"][np.ix_(xs, xs)] += w * p.C[0, 0] * np.outer(p.N, p.N)
                b["Md"][np.ix_(ys, ys)] += w * np.kron(np.eye(2), np.outer(p.N, p.N))
            r, c = np.meshgrid(d, d, indexing="ij")
            rows.append(r.ravel())
            cols.append(c.ravel())
            for k in vals:
                vals[k].append(blocks[k].ravel())
        r, c = np.concatenate(rows), np.concatenate(cols)
        T = an.T
        return {k: (T.T @ sp.csr_matrix((np.concatenate(v), (r, c)), shape=(nf, nf)) @ T).tocsr()
                for k, v in vals.items()}

    def _components(self, which: str) -> np.ndarray:
        """Free DOFs of the ``x`` or the in-plane (``yz``) components (free DOF ``3 k + c``)."""
        j = np.arange(self.analysis.n_dof)
        return j[j % 3 == 0] if which == "x" else j[j % 3 != 0]

    def _free(self, Wf: np.ndarray) -> np.ndarray:
        """Free-DOF values of full nodal fields (the free nodes' own rows)."""
        nodes = self.analysis._free_nodes
        return Wf[(3 * nodes[:, None] + np.arange(3)[None, :]).ravel()]

    # ------------------------------------------------------------------ #
    # Warping modes
    # ------------------------------------------------------------------ #
    @cached_property
    def _sv_axial(self) -> Tuple[np.ndarray, np.ndarray]:
        """The axial Saint-Venant warping (``W0``, ``W1``) less ``1, y, z``, one column (n_dof)
        per force and force rate, and which of the columns the section has.

        A field the section does not have (the torsional warping of a tube) comes out of the
        solve as round-off. Its shear energy is measured against its force's compliance, as in
        the thin-walled engine: not against the largest field, which it need not be small
        next to (D6 SM-034)."""
        an = self.analysis
        A = self._operators["Ax"]
        sol = an._solution
        x = self._components("x")
        free = self._free
        W = free(np.hstack([sol["W0"], sol["W1"]]))
        Wx = np.zeros_like(W)
        Wx[x] = W[x]
        y, z = an.mesh.nodes[:, 0], an.mesh.nodes[:, 1]
        R = np.zeros((an.n_full, 3))
        R[0::3, 0], R[0::3, 1], R[0::3, 2] = 1.0, y, z
        R = free(R)
        Q = _orthonormal(R, A)
        Wx = Wx - Q @ (Q.T @ (A @ Wx))
        flex = np.diag(sol["flexibility"])
        size = float(np.ptp(an.mesh.nodes, axis=0).max())
        energy = np.einsum("ik,ik->k", Wx, self._operators["Exx"] @ Wx)
        return Wx, energy > _SV_FIELD_TOL * np.concatenate([flex, flex * size ** 2])

    @cached_property
    def _warping(self) -> np.ndarray:
        """``Omega`` (n_dof, p): the axial Saint-Venant warping less ``1, y, z``, ``A``-orthonormal."""
        Wx, has = self._sv_axial
        return _orthonormal(Wx[:, has], self._operators["Ax"])

    @property
    def n_sv_warping(self) -> int:
        return self._station._warping.shape[1]

    @property
    def n_shear_modes(self) -> int:
        return 0

    # ------------------------------------------------------------------ #
    # Poisson (in-plane Saint-Venant) warping per unit beam strain
    # ------------------------------------------------------------------ #
    @cached_property
    def _poisson(self) -> np.ndarray:
        an = self.analysis
        sol = an._solution
        S = (sol["W0"] @ an.stiffness).copy()          # full nodal warping per unit strain
        S[0::3] = 0.0
        return S

    # ------------------------------------------------------------------ #
    # Distortional modes
    # ------------------------------------------------------------------ #
    @cached_property
    def _modes(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(lambda, D, U)``: eigenvalues, in-plane fields and their axial warping (free DOFs)."""
        an = self.analysis
        ops = self._operators
        yz = self._components("yz")
        x = self._components("x")
        K = ops["Kd"][yz][:, yz]
        M = ops["Md"][yz][:, yz]
        y, z = an.mesh.nodes[:, 0], an.mesh.nodes[:, 1]
        Rf = np.zeros((an.n_full, 3))
        Rf[1::3, 0] = 1.0
        Rf[2::3, 1] = 1.0
        Rf[1::3, 2], Rf[2::3, 2] = -z, y
        Rr = self._free(Rf)[yz]
        k = min(self.max_modes + 8, K.shape[0] - 2)
        scale = float(abs(K.diagonal()).max()) / float(abs(M.diagonal()).max())
        # a seeded start: the modes' signs (fixed by their largest entry, which a symmetric
        # section may hold twice) then repeat from run to run
        v0 = np.random.default_rng(0).standard_normal(K.shape[0])
        lam, X = spla.eigsh(K.tocsc(), k=k, M=M.tocsc(), sigma=-1e-6 * scale, which="LM", v0=v0)
        # remove the rigid in-plane motions (M-orthogonal complement), then re-solve in the span
        Q = _orthonormal(Rr, M)
        X = X - Q @ (Q.T @ (M @ X))
        X = _orthonormal(X, M)
        lam, Y = sla.eigh(X.T @ (K @ X), X.T @ (M @ X))
        keep = lam > 1e-8 * max(lam.max(), 1e-300)
        lam, X = lam[keep], X @ Y[:, keep]
        lam, X = lam[:self.max_modes], X[:, :self.max_modes]
        lam, X = _refined(K, M, Rr, lam, X)
        D = np.zeros((an.n_dof, X.shape[1]))
        D[yz] = X
        D = D / np.abs(D).max(axis=0)
        D = D * np.sign(D[np.argmax(np.abs(D), axis=0), np.arange(D.shape[1])])
        # axial warping of each mode: min int (grad u + d)^T C (grad u + d), with int u = 0
        Exx = ops["Exx"][x][:, x]
        Exd = ops["Exd"][x][:, yz]
        ones = np.ones(x.size)
        a = ops["Ax"][x][:, x] @ ones
        S = sp.bmat([[Exx, sp.csr_matrix(a[:, None])], [sp.csr_matrix(a[None, :]), None]], format="csc")
        rhs = np.vstack([-(Exd @ D[yz]), np.zeros((1, D.shape[1]))])
        sol = spla.splu(S).solve(rhs)
        U = np.zeros_like(D)
        U[x] = sol[:x.size]
        # take out the axial and bending content of u_k with the rigid-section modes it
        # belongs to (axial: u = 1; translations: u = -y with d = e_y, u = -z with d = e_z),
        # so the pair stays free of extra shear and does not couple with eps or kappa (the
        # thin-walled modes are orthogonal to the rigid-section modes in the same way)
        Ax = ops["Ax"]
        R = np.zeros((an.n_full, 3))
        R[0::3, 0], R[0::3, 1], R[0::3, 2] = 1.0, an.mesh.nodes[:, 0], an.mesh.nodes[:, 1]
        Q = self._free(R)
        c = np.linalg.solve(Q.T @ (Ax @ Q), Q.T @ (Ax @ U))       # U ~ Q c
        U = U - Q @ c
        ey = np.zeros(an.n_dof)
        ez = np.zeros(an.n_dof)
        ey[1::3], ez[2::3] = 1.0, 1.0
        D = D + np.outer(ey, c[1]) + np.outer(ez, c[2])
        # and the torsion that goes with the rigid rotation (d = (-z, y), u = the Saint-Venant
        # torsion warping): no coupling with the Saint-Venant torsion shear
        yv, zv = an.mesh.nodes[:, 0], an.mesh.nodes[:, 1]
        rot = np.zeros(an.n_full)
        rot[1::3], rot[2::3] = -zv, yv
        om = np.zeros(an.n_full)
        om[0::3] = (an._solution["W0"] @ an.stiffness)[0::3, 5]
        rot, om = self._free(rot), self._free(om)
        T = an.T
        of, Df, Uf = T @ om, T @ D, T @ U
        num = np.zeros(D.shape[1])
        den = 0.0
        for p in an._points:
            dd = p.dofs
            sT = p.Z[:, 5] + p.B @ of[dd]
            Cs = p.weight * (p.C @ sT)
            den += Cs @ sT
            num += Cs @ (p.B @ Uf[dd] + p.Nx @ Df[dd])
        beta = num / den
        D = D - np.outer(rot, beta)
        U = U - np.outer(om, beta)
        return lam, D, U

    @property
    def n_modes(self) -> int:
        return self._station._modes[1].shape[1]

    @property
    def eigenvalues(self) -> npt.NDArray[np.float64]:
        return self._station._modes[0].copy()

    def mode(self, k: int) -> Tuple[np.ndarray, np.ndarray]:
        """Full nodal in-plane field ``d_k`` and axial warping ``u_k`` (n_full each)."""
        T = self.analysis.T
        modes = self._station._modes
        return T @ modes[1][:, k], T @ modes[2][:, k]

    def _check(self, n_modes: int, n_shear: int) -> None:
        k = getattr(self.analysis, "initial_curvature", None)
        if k is not None and any(k):
            raise NotImplementedError(
                "GBT matrices of a section solved with initial_curvature are refused: GBT's kinematics "
                "over-stiffen a curved beam's distortion (R5 section 3.10); use the spectral mode basis")
        if n_shear:
            raise ValueError("2D sections offer no extra shear-lag modes (gbt_shear_modes must be 0)")
        if not 0 <= n_modes <= self.n_modes:
            raise ValueError(f"asked for {n_modes} cross-section modes; the section has {self.n_modes}")

    # ------------------------------------------------------------------ #
    # GBT section stiffness and mass
    # ------------------------------------------------------------------ #
    def _fields(self, n_modes: int):
        T = self.analysis.T
        st = self._station
        Om = T @ st._warping
        D = T @ st._modes[1][:, :n_modes]
        U = T @ st._modes[2][:, :n_modes]
        return Om, D, U, st._poisson

    def strain_map(self, p, n_modes: int) -> npt.NDArray[np.float64]:
        """``H`` (6, 6 + 2p + 3m): 3D strains at section point ``p`` per GBT strain."""
        Om, D, U, S = self._fields(n_modes)
        return self._H(p, Om, D, U, S)

    def _wall_strains(self, element: int) -> Tuple[np.ndarray, np.ndarray]:
        """Voigt strains of a unit ``eps_nn`` across and a unit ``eps_ss`` along the wall of
        ``element`` (``s`` at ``alpha``, ``n`` at ``alpha + 90``)."""
        a = np.radians(self.analysis.mesh.alpha[element])
        sy, sz = np.cos(a), np.sin(a)
        ny, nz = -sz, sy
        return (np.array([0.0, ny * ny, nz * nz, 2.0 * ny * nz, 0.0, 0.0]),
                np.array([0.0, sy * sy, sz * sz, 2.0 * sy * sz, 0.0, 0.0]))

    @staticmethod
    def _free_across(h: np.ndarray, C: np.ndarray, n: np.ndarray) -> np.ndarray:
        """Strain columns ``h`` (6, k) with ``eps_nn`` slaved so that ``sigma_nn = 0``."""
        Cn = C @ n
        return h - np.outer(n, (h.T @ Cn) / (n @ Cn))

    @cached_property
    def _hoop(self) -> Dict[int, Tuple[np.ndarray, np.ndarray]]:
        """Hoop membrane strain per station that frees the axial strains of the warping.

        ``{station: (c_b, c_a)}``, each ``(2, n_fields)``: the ``eps_ss = c[0] + c[1] s`` that, added to
        the ``b'`` (``N_x Omega``) and ``a''`` (``N_x u_k``) strains with ``sigma_nn = 0``
        kept, makes the station's hoop force zero (``int sigma_ss dn = 0``, the thin-walled
        ``N_ss = 0``). ``s`` runs along the wall, so the strain is uniform across it and the wall's hoop
        bending stays restrained, as ``kappa_ss`` is in the thin-walled wall law. The part in ``s`` matters where a
        station leans, as beside a mitred corner: a membrane strain that varies along the wall varies
        across such a station too, and freed by its mean alone it would bend the wall (D6 GB-024). Elements of
        no station (a mesh without ``stations``) keep the hoop strain restrained.
        """
        return self._hoop_of(self.analysis._points)

    @cached_property
    def _station_axes(self) -> Dict[int, np.ndarray]:
        """``{station: rows}`` that give a point's place along and across its wall station from
        ``[1, y, z]``, from the station's centre and its elements' mean wall direction."""
        mesh = self.analysis.mesh
        assert mesh.stations is not None
        members: Dict[int, List[int]] = {}
        for e, st in enumerate(mesh.stations):
            if st is not None:
                members.setdefault(st, []).append(e)
        out = {}
        for st, elements in members.items():
            a = np.radians(np.asarray(mesh.alpha, dtype=float)[elements])
            d = np.array([np.cos(a).sum(), np.sin(a).sum()])
            sy, sz = d / np.linalg.norm(d)
            y, z = np.mean([np.mean(mesh.nodes[mesh.elements[e]], axis=0) for e in elements], axis=0)
            out[st] = np.array([[-sy * y - sz * z, sy, sz], [sz * y - sy * z, -sz, sy]])
        return out

    def _hoop_of(self, points) -> Dict[int, Tuple[np.ndarray, np.ndarray]]:
        an = self.analysis
        stations = an.mesh.stations
        if stations is None:
            return {}
        T = an.T
        Om, U = T @ self._station._warping, T @ self._station._modes[2]
        axes = self._station_axes
        rows: Dict[int, List[Tuple]] = {}
        for p in points:
            st = stations[p.element]
            if st is None:
                continue
            d = p.dofs
            n, t = self._wall_strains(p.element)
            h = self._free_across(p.Nx @ np.hstack([Om[d], U[d]]), p.C, n)
            g = self._free_across(t[:, None], p.C, n)[:, 0]
            Ct = p.C @ t
            rows.setdefault(st, []).append((p.weight * (h.T @ Ct), p.weight * (g @ Ct), *(axes[st] @ np.array([1.0, p.y, p.z]))))
        P = Om.shape[1]
        out = {}
        for st, of in rows.items():
            force, k, s, r = (np.array(x) for x in zip(*of))
            # least energy over 1, s and n: the strain's slope along the wall apart from that across it
            F = np.column_stack([np.ones(len(s)), s, r])
            slope = np.zeros(force.shape[1], dtype=force.dtype)
            if np.linalg.matrix_rank(F.real / np.abs(F.real).max(axis=0)) == 3:
                slope = -np.linalg.solve(F.T @ (k[:, None] * F), F.T @ force)[1]
            mean = -(force.sum(axis=0) + (k @ s) * slope) / k.sum()
            c = np.array([mean, slope])
            out[st] = (c[:, :P], c[:, P:])
        return out

    def _H(self, p, Om, D, U, S, hoops=None):
        P, m = Om.shape[1], D.shape[1]
        oa = 6 + 2 * P
        d = p.dofs
        H = np.zeros((6, oa + 3 * m), dtype=np.result_type(p.B, p.C))
        H[:, :6] = p.Z + p.B @ S[d]
        Hb = p.Nx @ Om[d]
        Ha = p.Nx @ U[d]
        st = None if self.analysis.mesh.stations is None else self.analysis.mesh.stations[p.element]
        hoop = (self._hoop if hoops is None else hoops).get(st) if st is not None else None
        n, t = self._wall_strains(p.element)
        if hoop is not None and st is not None:  # N_ss = 0: the wall is free to stretch round
            along = np.array([1.0, self._station_axes[st][0] @ np.array([1.0, p.y, p.z])])
            Hb = self._free_across(Hb + np.outer(t, along @ hoop[0]), p.C, n)
        if m:                                   # sigma_nn = 0: the wall is free to thin
            if hoop is not None:
                Ha = Ha + np.outer(t, along @ hoop[1][:, :m])
            Ha = self._free_across(Ha, p.C, n)
        H[:, 6:6 + P] = Hb
        H[:, 6 + P:oa] = p.B @ Om[d]
        H[:, oa:oa + m] = Ha
        H[:, oa + m:oa + 2 * m] = p.B @ U[d] + p.Nx @ D[d]
        H[:, oa + 2 * m:] = p.B @ D[d]
        return H

    def stiffness(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Right-handed GBT section stiffness, square of size ``6 + 2p + 3m``."""
        self._check(n_modes, n_shear)
        return self._stiffness(self.analysis._points, n_modes, None)

    def _stiffness(self, points, n_modes: int, hoops) -> np.ndarray:
        Om, D, U, S = self._fields(n_modes)
        n = 6 + 2 * Om.shape[1] + 3 * n_modes
        K: np.ndarray = np.zeros((n, n))
        for p in points:
            H = self._H(p, Om, D, U, S, hoops)
            K = K + p.weight * H.T @ p.C @ H
        return 0.5 * (K + K.T)

    def mass(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Section mass for ``[u, v, w, theta_x, theta_y, theta_z, b(p), a(m), a'(m)]``."""
        self._check(n_modes, n_shear)
        return self._mass(self.analysis._points, n_modes)

    def _mass(self, points, n_modes: int) -> np.ndarray:
        an = self.analysis
        Om, D, U, _ = self._fields(n_modes)
        P, m = Om.shape[1], n_modes
        n = 6 + P + 2 * m
        M: np.ndarray = np.zeros((n, n))
        mesh = an.mesh
        for p in points:
            rho = mesh.materials[mesh.material_ids[p.element]].rho
            N, d = p.N, p.dofs
            y, z = p.y, p.z
            Pi = np.zeros((3, n), dtype=np.result_type(y, z))
            Pi[0, [0, 4, 5]] = [1.0, z, -y]
            Pi[1, [1, 3]] = [1.0, -z]
            Pi[2, [2, 3]] = [1.0, y]
            Pi[0, 6:6 + P] = N @ Om[d[0::3]]
            Pi[1, 6 + P:6 + P + m] = N @ D[d[1::3]]
            Pi[2, 6 + P:6 + P + m] = N @ D[d[2::3]]
            Pi[0, 6 + P + m:] = N @ U[d[0::3]]
            M = M + p.weight * rho * Pi.T @ Pi
        return 0.5 * (M + M.T)

    # ------------------------------------------------------------------ #
    # Rates along a tapered beam
    # ------------------------------------------------------------------ #
    @cached_property
    def _rate_points(self) -> List["_RatePoint"]:
        """The tapered section's points moved by ``i h`` along the beam (complex step): the
        material stiffness before the tilt, ``B`` before the drift (as ``ModeBasis``' rates)."""
        from anisotropic_section_model.solid.section_analysis import _taper_rates

        if not self.tapered:
            raise ValueError("rates along the beam need a section solved with taper_rates")
        out = []
        for p in self.analysis._points:
            Z_x, B_x, Nx_x, w_x = _taper_rates(p)
            out.append(_RatePoint(p, Z_x, B_x, Nx_x, w_x))
        return out

    def stiffness_rate(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """``d/dx`` of ``stiffness`` along a tapered beam at fixed material point (the
        station's fields carried by the points), so that a beam on ``K + (x - x_s) K_x``
        meets the first-order tapered equation (R5 section 3.9). The slaved strains
        (``sigma_nn = 0``, the hoop force of each wall station) move with the section."""
        self._check(n_modes, n_shear)
        pts = self._rate_points
        K = self._stiffness(pts, n_modes, self._hoop_of(pts))
        return np.ascontiguousarray(K.imag / _STEP)

    def mass_rate(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """``d/dx`` of ``mass`` along a tapered beam at fixed material point."""
        self._check(n_modes, n_shear)
        return np.ascontiguousarray(self._mass(self._rate_points, n_modes).imag / _STEP)

    def shape_moments(self, n_modes: int, n_shear: int = 0) -> npt.NDArray[np.float64]:
        """Moments of each field of the mass order, as ``CrossSectionModes.shape_moments``."""
        from anisotropic_section_model.thin_walled.cross_section_modes import N_MOMENTS, _box, _monomials

        self._check(n_modes, n_shear)
        an = self.analysis
        Om, D, U, _ = self._fields(n_modes)
        P, m = Om.shape[1], n_modes
        n = 6 + P + 2 * m
        c, h = _box(np.array([[p.y, p.z] for p in an._points]))
        out = np.zeros((n, 3 * N_MOMENTS))
        for p in an._points:
            N, d = p.N, p.dofs
            y, z = p.y, p.z
            Pi = np.zeros((3, n))
            Pi[0, [0, 4, 5]] = [1.0, z, -y]
            Pi[1, [1, 3]] = [1.0, -z]
            Pi[2, [2, 3]] = [1.0, y]
            Pi[0, 6:6 + P] = N @ Om[d[0::3]]
            Pi[1, 6 + P:6 + P + m] = N @ D[d[1::3]]
            Pi[2, 6 + P:6 + P + m] = N @ D[d[2::3]]
            Pi[0, 6 + P + m:] = N @ U[d[0::3]]
            out += p.weight * np.kron(Pi.T, _monomials((np.array([y, z]) - c) / h)[None, :]).reshape(n, 3 * N_MOMENTS)
        return out

    def geometric_tensor(self, n_modes: int, n_shear: int = 0) -> Tuple[np.ndarray, np.ndarray]:
        """Second-order terms of the in-plane motion ``q = [v, w, theta_x, a(m)]``, as
        ``CrossSectionModes.geometric_tensor``: ``X = int sigma_xx Pi^T Pi dA`` and
        ``Y = int (tau_xy Pi^T Pi_,y + tau_xz Pi^T Pi_,z) dA`` per unit GBT strain (each
        ``(3 + m, 3 + m, 6 + 2p + 3m)``, right-handed). The Poisson part ``S psi6`` of the
        in-plane motion is left out of ``Pi``, as in the beam's own second-order terms.
        """
        self._check(n_modes, n_shear)
        Om, D, U, S = self._fields(n_modes)
        m = n_modes
        nq, nE = 3 + m, 6 + 2 * Om.shape[1] + 3 * m
        TX = np.zeros((nq, nq, nE))
        TY = np.zeros((nq, nq, nE))
        for p in self.analysis._points:
            sig = p.C @ self._H(p, Om, D, U, S)                    # 3D stresses per unit E
            d = p.dofs
            dNy, dNz = p.B[1, 1::3], p.B[2, 2::3]                   # dN/dy, dN/dz
            Pi = np.zeros((2, nq))
            Pi[0, [0, 2]] = [1.0, -p.z]
            Pi[1, [1, 2]] = [1.0, p.y]
            Pi[0, 3:] = p.N @ D[d[1::3]]
            Pi[1, 3:] = p.N @ D[d[2::3]]
            Py = np.zeros((2, nq))
            Pz = np.zeros((2, nq))
            Py[1, 2], Pz[0, 2] = 1.0, -1.0
            Py[0, 3:], Py[1, 3:] = dNy @ D[d[1::3]], dNy @ D[d[2::3]]
            Pz[0, 3:], Pz[1, 3:] = dNz @ D[d[1::3]], dNz @ D[d[2::3]]
            TX += p.weight * np.einsum("ia,ib,e->abe", Pi, Pi, sig[0])
            TY += p.weight * (np.einsum("ia,ib,e->abe", Pi, Py, sig[5]) + np.einsum("ia,ib,e->abe", Pi, Pz, sig[4]))
        return TX, TY

    def brazier_tensor(self, n_modes: int, n_shear: int = 0) -> Tuple[np.ndarray, np.ndarray]:
        """Brazier terms ``(T, Q)`` as ``CrossSectionModes.brazier_tensor``: ``T = int g sigma_xx dA``
        and ``Q = int E_x g g dA`` with ``g_k = (d_z, -d_y)`` the mode's in-plane motion and
        ``E_x`` the axial modulus (in-plane stresses free), right-handed."""
        self._check(n_modes, n_shear)
        Om, D, U, S = self._fields(n_modes)
        m = n_modes
        nE = 6 + 2 * Om.shape[1] + 3 * m
        T = np.zeros((m, 2, nE))
        Q = np.zeros((m, m, 2, 2))
        Ex = self.analysis._axial_modulus
        for p in self.analysis._points:
            sig = p.C @ self._H(p, Om, D, U, S)
            d = p.dofs
            gk = np.stack([p.N @ D[d[2::3]], -(p.N @ D[d[1::3]])], axis=1)      # (m, 2)
            T += p.weight * np.einsum("kc,e->kce", gk, sig[0])
            Q += p.weight * Ex[p.element] * np.einsum("kc,ld->klcd", gk, gk)
        return T, Q


#: complex step of the rates along the beam (exact derivative, no cancellation)
_STEP = 1e-30


class _RatePoint:
    """A tapered section's point moved by ``i _STEP`` along the beam at fixed material point."""

    __slots__ = ("element", "dofs", "N", "y", "z", "weight", "Z", "B", "Nx", "C")

    def __init__(self, p, Z_x, B_x, Nx_x, w_x) -> None:
        h = 1j * _STEP
        self.element, self.dofs, self.N = p.element, p.dofs, p.N
        self.y = p.y + h * float(p.rate[0])
        self.z = p.z + h * float(p.rate[1])
        self.weight = p.weight + h * w_x
        self.Z = p.Z + h * Z_x
        self.B = p.B0 + h * B_x
        self.Nx = p.Nx + h * Nx_x
        self.C = p.C0 if p.C0_x is None else p.C0 + h * p.C0_x


def _refined(K, M, R, lam: np.ndarray, X: np.ndarray, steps: int = 2) -> Tuple[np.ndarray, np.ndarray]:
    """The Ritz pairs ``(lam, X)`` of ``K x = lam M x`` on the ``M``-orthogonal complement of
    ``R`` made exact by Newton on the bordered system ``K x - M R mu = lam M x``,
    ``R^T M x = 0``, ``x^T M x = 1``. On a straight section ``R`` (the rigid in-plane motions)
    is in the null space of ``K`` and the Ritz pairs are exact already; on a curved one it is
    not, and the Ritz vectors of the unconstrained eigenvectors' span miss by 1e-5 (GB-007)."""
    MR = np.asarray(M @ R)
    RMR = R.T @ MR
    lam, X = lam.copy(), X.copy()
    n = X.shape[0]
    for k in range(X.shape[1]):
        x = X[:, k] - R @ np.linalg.solve(RMR, MR.T @ X[:, k])
        x = x / np.sqrt(x @ (M @ x))
        lk = float(lam[k])
        mu = np.linalg.solve(RMR, R.T @ (K @ x))
        for _ in range(steps):
            Mx = np.asarray(M @ x)
            r = np.concatenate([K @ x - lk * Mx - MR @ mu, MR.T @ x, [0.5 * (x @ Mx - 1.0)]])
            J = sp.bmat([[K - lk * M, sp.csr_matrix(np.hstack([-Mx[:, None], -MR]))],
                         [sp.csr_matrix(np.vstack([MR.T, Mx[None, :]])), None]], format="csc")
            d = spla.spsolve(J, -np.concatenate([r[:n], r[n:]]))
            x, lk, mu = x + d[:n], lk + float(d[n]), mu + d[n + 1:]
        X[:, k], lam[k] = x, lk
    return lam, X


def _orthonormal(W: np.ndarray, A) -> np.ndarray:
    """Columns spanning ``W``, orthonormal in ``A`` (dependent columns dropped)."""
    AW = A @ W
    nrm = np.sqrt(np.maximum(np.einsum("ik,ik->k", W, AW), 0.0))
    big = nrm > 1e-12 * max(nrm.max(), 1e-300)
    W = W[:, big] / nrm[big]
    G = W.T @ (A @ W)
    lam, V = np.linalg.eigh(0.5 * (G + G.T))
    keep = lam > 1e-10 * max(lam.max(), 1e-300)
    return W @ V[:, keep] / np.sqrt(lam[keep])
