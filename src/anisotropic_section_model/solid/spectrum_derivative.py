# anisotropic_section_model/solid/spectrum_derivative.py
"""Layup derivatives of a solid section's decaying spectrum (B3, R8 section 3.13).

``SectionSpectrum`` solves the quadratic eigenproblem of the prismatic section (of the
frozen station when tapered) in its free warping coordinates,

    Q(lambda) phi = (E + lambda Gh - lambda^2 Mh) phi = 0,   Gh = C_x - C_x^T,  Mh = sym(M_x),

with ``E`` and ``Mh`` symmetric and ``Gh`` skew, so ``Q(lambda)^T = Q(-lambda)``: the left
vectors of ``lambda`` are the right vectors of its partner ``-lambda``. For a ply angle, tilt
or thickness the operators change by ``dE``, ``dGh``, ``dMh`` (``operator_derivative.
matrices_rate``, with the tie matrix's rate), and differentiating ``Q(lambda) phi = 0``,

    Q(lambda) dphi + Q'(lambda) phi dlambda = -dQ phi,   Q' = Gh - 2 lambda Mh,
    dQ = dE + lambda dGh - lambda^2 dMh,

bordered by ``Phi^H dphi = 0`` (``Phi`` the eigenspace, so a repeated eigenvalue is solved
as a cluster), gives the eigenvalue's and the eigenvector's rates in one sparse solve; the
eigenvalue's rate is also ``-psi^T dQ phi / psi^T Q' phi``. Each mode's ``phi`` is
``int |g|^2 dA = 1`` with an arbitrary phase; its derivative keeps the norm (with the area's
rate) and does not turn the phase (``Im phi^H A dphi = 0``), so a rebuilt section's mode,
turned to the base mode's phase, differences to it.

On a tapered section each mode's first-order terms (``lam_rate``, ``lam_shift``,
``transport``, R13 sections 6c and 6d) are ratios against the left vector at ``-lambda`` of
terms in ``phi`` and in ``phi'``, the bordered solve along the beam. Their derivatives follow
by the product rule with the operators' and their taper rates' derivatives (the tapered
section's ``matrices_rate``), the eigenpair at ``phi^T A phi = 1``, the left vector at any
scale (it cancels) and the tangent of the bordered solve. Simple eigenvalues only.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, List, Optional, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

CArray = npt.NDArray[np.complex128]

#: eigenvalues closer than this (relative) form one cluster
_SAME = 1e-6


@dataclass(frozen=True)
class SpectrumDerivative:
    """Derivatives of ``SectionSpectrum.modes`` for one layup parameter, mode by mode:
    ``lam`` (n_modes,) [1/m per unit parameter] and ``phi`` (n_modes, n_nodes, 3), the rate of
    each mode's ``phi`` at its unit norm and held phase (module docstring)."""

    lam: CArray
    phi: CArray
    lam_rate: Optional[CArray] = None
    lam_shift: Optional[CArray] = None
    transport: Optional[CArray] = None


def _area(an, rates=None) -> sp.csr_matrix:
    """``A = sum w N N^T (x) I_3`` (``phi^H A phi = int |g|^2 dA``) or its derivative."""
    nf = an.n_full
    rows, cols, vals = [], [], []
    for i, p in enumerate(an._points):
        w = p.weight
        if rates is not None:
            w = rates[i].dw or 0.0
            if w == 0.0:
                continue
        r, c = np.meshgrid(p.dofs, p.dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        vals.append((w * np.kron(np.outer(p.N, p.N), np.eye(3))).ravel())
    if not vals:
        return sp.csr_matrix((nf, nf))
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nf, nf))


def _clusters(lams: List[complex]) -> List[List[int]]:
    out: List[List[int]] = []
    for i, lam in enumerate(lams):
        for c in out:
            if abs(lams[c[0]] - lam) <= _SAME * abs(lam):
                c.append(i)
                break
        else:
            out.append([i])
    return out


def _operators_rate(an, param) -> Tuple[Any, Any, Any, Any]:
    """``(rates, V, dT, (dE, dGh, dMh))`` of the station ``an`` for ``param`` (None: no change)."""
    from anisotropic_section_model.solid.layup_sensitivity import _parameter_rates
    from anisotropic_section_model.solid.operator_derivative import matrices_rate

    got = _parameter_rates(an, param)
    if got is None:
        return None, None, None, None
    _, V, rates, dT = got
    dm = matrices_rate(an, rates, dT)
    dE = sp.csr_matrix(dm["E"])
    dCx = sp.csr_matrix(dm["Cx"])
    dMx = sp.csr_matrix(dm["Mx"])
    return rates, V, dT, (0.5 * (dE + dE.T), (dCx - dCx.T).tocsr(), (0.5 * (dMx + dMx.T)).tocsr())


def spectrum_derivative(spectrum, param) -> SpectrumDerivative:
    """Exact derivative of ``spectrum.modes``' eigenvalues and vectors for a ply angle, tilt or
    thickness ``param`` (``LayupParameter``, ``TiltParameter``), engine frame (module
    docstring). A tapered section's spectrum is its station's."""
    from anisotropic_section_model.solid.mode_basis import _eigenspace

    from anisotropic_section_model.solid import wall_layup_derivative as walls

    if walls.on_walls(spectrum.analysis, param):
        return walls.spectrum(spectrum, param)
    an = spectrum.analysis
    modes = spectrum.modes
    nm = len(modes)
    nn = an.mesh.nodes.shape[0]
    rates, _, dT, dops = _operators_rate(an, param)
    tapered = spectrum.tapered is not None
    if rates is None:
        z = np.zeros(nm, dtype=np.complex128)
        return SpectrumDerivative(z, np.zeros((nm, nn, 3), dtype=np.complex128),
                                  *((z.copy(), z.copy(), z.copy()) if tapered else ()))
    dE, dGh, dMh = dops
    E, G, M = spectrum._ops
    L = spectrum.length
    Gh, Mh = (G * L).tocsr(), (M * L ** 2).tocsr()
    T = sp.csr_matrix(an.T)
    A = _area(an)
    dA = _area(an, rates)
    n = spectrum.n
    dlam = np.zeros(nm, dtype=np.complex128)
    dphi = np.zeros((nm, nn, 3), dtype=np.complex128)
    for cl in _clusters([m.lam for m in modes]):
        lam = complex(modes[cl[0]].lam)
        k = len(cl)
        Phi = _eigenspace(spectrum, lam, k)                      # free coordinates, (n, k)
        TPhi = np.asarray(T @ Phi)
        Q = (E + lam * Gh - lam ** 2 * Mh).astype(np.complex128)
        dQ = (dE + lam * dGh - lam ** 2 * dMh).astype(np.complex128)
        Qp = (Gh - 2.0 * lam * Mh).astype(np.complex128)
        QpPhi = np.asarray(Qp @ Phi)
        K = sp.bmat([[Q, sp.csr_matrix(QpPhi)], [sp.csr_matrix(Phi.conj().T), None]], format="csc")
        lu = spla.splu(K)
        for i in cl:
            phi_full = modes[i].phi.reshape(-1)
            c = np.linalg.lstsq(TPhi, phi_full, rcond=None)[0]
            phi = Phi @ c                                       # T phi = the mode's phi (unit norm)
            sol = lu.solve(np.concatenate([-(dQ @ phi), np.zeros(k, dtype=np.complex128)]))
            dfree, y = sol[:n], sol[n:]
            dlam[i] = complex(np.vdot(c, y) / np.vdot(c, c))
            df = np.asarray(T @ dfree)
            if dT is not None:
                df = df + np.asarray(dT @ phi)
            # unit norm int |g|^2 dA with the area's rate, and no turn of the phase
            dN = 2.0 * np.real(np.vdot(phi_full, A @ df)) + np.real(np.vdot(phi_full, dA @ phi_full))
            df = df - 0.5 * dN * phi_full
            df = df - 1j * np.imag(np.vdot(phi_full, A @ df)) * phi_full
            dphi[i] = df.reshape(-1, 3)
    if not tapered:
        return SpectrumDerivative(dlam, dphi)
    firsts = _first_order_rates(spectrum, param, (dE, dGh, dMh), A, dA, dlam)
    return SpectrumDerivative(dlam, dphi, *(np.array(v, dtype=np.complex128) for v in zip(*firsts)))


def _first_order_rates(spectrum, param, dops, A_full, dA_full, dlam) -> List[Tuple[complex, complex, complex]]:
    """``d (lam_rate, lam_shift, transport)`` of each mode of a tapered section's spectrum
    (``SectionSpectrum._first_order``), by the product rule through its three solves: the
    eigenpair (bordered, ``phi^T A phi = 1`` held), the left eigenvector at ``-lambda`` (its
    scale cancels) and the bordered solve for ``phi'`` along the beam. Simple eigenvalues only."""
    from anisotropic_section_model.solid.layup_sensitivity import _parameter_rates
    from anisotropic_section_model.solid.mode_basis import _eigenvector, _eigenspace
    from anisotropic_section_model.solid.operator_derivative import matrices_rate

    st, tp = spectrum.analysis, spectrum.tapered
    modes = spectrum.modes
    for cl in _clusters([m.lam for m in modes]):
        if len(cl) > 1:
            raise NotImplementedError("the layup derivative of a tapered spectrum's first-order terms at a "
                                      "repeated eigenvalue is not available")
    T = sp.csr_matrix(st.T)
    E, G, M = spectrum._ops
    L = spectrum.length
    G0, M0 = (G * L).tocsr(), (M * L ** 2).tocsr()
    dE, dG0, dM0 = dops
    E_x, G_x, M_x = spectrum._taper_ops
    tE, tG, tM, Cx_x, Mx_x, A, A_x = spectrum._taper_terms
    _, _, rt, dTt = _parameter_rates(tp, param)
    dm = matrices_rate(tp, rt, dTt, untilted=True)
    dCx_x = sp.csr_matrix(dm["Cx_x"])
    dE_x, dG_x, dM_x = sp.csr_matrix(dm["E_x"]), (dCx_x - dCx_x.T).tocsr(), sp.csr_matrix(dm["Mx_x"])
    dCx = sp.csr_matrix(dm["Cx"])
    dtE = (sp.csr_matrix(dm["E"]) - dE).tocsr()
    dtG = ((dCx - dCx.T) - dG0).tocsr()
    dtM = (sp.csr_matrix(dm["Mx"]) - dM0).tocsr()
    dMx_x = sp.csr_matrix(dm["Mx_x"])
    dA = (T.T @ dA_full @ T).tocsr()
    rows, cols, vals = [], [], []
    for p, q in zip(tp._points, rt):
        if q.taper is None or not q.taper[3]:
            continue
        r, c = np.meshgrid(p.dofs, p.dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        vals.append((q.taper[3] * np.kron(np.outer(p.N, p.N), np.eye(3))).ravel())
    nf = tp.n_full
    dM_xf = (sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nf, nf))
             if vals else sp.csr_matrix((nf, nf)))
    dA_x = (T.T @ dM_xf @ T).tocsr()
    if dTt is not None:
        dTs = sp.csr_matrix(dTt)
        dA = dA + (dTs.T @ A_full @ T + T.T @ A_full @ dTs).tocsr()
        Ax_full = _area_x_full(tp)
        dA_x = dA_x + (dTs.T @ Ax_full @ T + T.T @ Ax_full @ dTs).tocsr()
    n = spectrum.n
    out: List[Tuple[complex, complex, complex]] = []

    def bsolve(K, rhs):
        return spla.spsolve(K.tocsc().astype(np.complex128), rhs.astype(np.complex128))

    for i, m in enumerate(modes):
        lam, dl = complex(m.lam), complex(dlam[i])
        phi = _eigenspace(spectrum, lam, 1)[:, 0]
        phi = phi / np.sqrt(phi @ (A @ phi))
        psi = _eigenvector(spectrum, -lam)
        Q = (E + lam * G0 - lam ** 2 * M0).astype(np.complex128)
        Ql = G0 @ phi - 2.0 * lam * (M0 @ phi)
        dQ = (dE + lam * dG0 - lam ** 2 * dM0 + dl * (G0 - 2.0 * lam * M0)).astype(np.complex128)
        # the eigenpair's derivative with phi^T A phi = 1 held (dlam is known: one bordered solve)
        K1 = sp.bmat([[Q, sp.csc_matrix(Ql[:, None])], [sp.csc_matrix((A @ phi)[None, :]), None]], format="csc")
        s1 = bsolve(K1, np.concatenate([-(dQ @ phi), [-0.5 * (phi @ (dA @ phi))]]))
        dphi = s1[:n]
        # the left eigenvector: Q^T psi = 0, any scale
        Qlt = G0.T @ psi + 2.0 * lam * (M0 @ psi)               # (G0 - 2 lam M0)^T psi
        K2 = sp.bmat([[Q.T, sp.csc_matrix(Qlt[:, None])], [sp.csc_matrix(psi.conj()[None, :]), None]], format="csc")
        dpsi = bsolve(K2, np.concatenate([-(dQ.T @ psi), [0.0]]))[:n]
        dQl = (dG0 @ phi + G0 @ dphi - 2.0 * dl * (M0 @ phi) - 2.0 * lam * (dM0 @ phi + M0 @ dphi))
        den = psi @ Ql
        dden = dpsi @ Ql + psi @ dQl
        Qx = E_x @ phi + lam * (G_x @ phi) - lam ** 2 * (M_x @ phi)
        dQx = (dE_x @ phi + E_x @ dphi + dl * (G_x @ phi) + lam * (dG_x @ phi + G_x @ dphi)
               - 2.0 * lam * dl * (M_x @ phi) - lam ** 2 * (dM_x @ phi + M_x @ dphi))
        num = psi @ Qx
        rate = -num / den
        drate = -(dpsi @ Qx + psi @ dQx) / den + num * dden / den ** 2
        Sq = tE @ phi + lam * (tG @ phi) - lam ** 2 * (tM @ phi)
        dSq = (dtE @ phi + tE @ dphi + dl * (tG @ phi) + lam * (dtG @ phi + tG @ dphi)
               - 2.0 * lam * dl * (tM @ phi) - lam ** 2 * (dtM @ phi + tM @ dphi))
        sn = psi @ Sq
        dshift = -(dpsi @ Sq + psi @ dSq) / den + sn * dden / den ** 2
        # phi' along the beam, its bordered solve and that solve's tangent
        r0 = np.concatenate([-Qx, [-0.5 * (phi @ (A_x @ phi))]])
        u_s = bsolve(K1, r0)
        u = u_s[:n]
        dK1 = sp.bmat([[dQ, sp.csc_matrix(dQl[:, None])],
                       [sp.csc_matrix((dA @ phi + A @ dphi)[None, :]), None]], format="csc")
        dr0 = np.concatenate([-dQx, [-(dphi @ (A_x @ phi)) - 0.5 * (phi @ (dA_x @ phi))]])
        du = bsolve(K1, dr0 - dK1 @ u_s)[:n]
        g = G0 @ u - 2.0 * lam * (M0 @ u)
        dg = (dG0 @ u + G0 @ du - 2.0 * dl * (M0 @ u) - 2.0 * lam * (dM0 @ u + M0 @ du))
        h = Cx_x.T @ phi + lam * (Mx_x @ phi)
        dh = dCx_x.T @ phi + Cx_x.T @ dphi + dl * (Mx_x @ phi) + lam * (dMx_x @ phi + Mx_x @ dphi)
        mp = M0 @ phi
        dmp = dM0 @ phi + M0 @ dphi
        tn = psi @ g - rate * (psi @ mp) - psi @ h
        dtn = (dpsi @ g + psi @ dg - drate * (psi @ mp) - rate * (dpsi @ mp + psi @ dmp) - dpsi @ h - psi @ dh)
        dtransport = -dtn / den + tn * dden / den ** 2
        out.append((complex(drate), complex(dshift), complex(dtransport)))
    return out


def _area_x_full(tp):
    """``sum w_x N N^T (x) I_3`` before the tie reduction (``_taper_matrices``' ``M_x``)."""
    from anisotropic_section_model.solid.section_analysis import _taper_rates

    nf = tp.n_full
    rows, cols, vals = [], [], []
    for p in tp._points:
        w_x = _taper_rates(p)[3]
        r, c = np.meshgrid(p.dofs, p.dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        vals.append((w_x * np.kron(np.outer(p.N, p.N), np.eye(3))).ravel())
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nf, nf))


__all__ = ["SpectrumDerivative", "spectrum_derivative"]
