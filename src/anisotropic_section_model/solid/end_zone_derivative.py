# anisotropic_section_model/solid/end_zone_derivative.py
"""Layup derivatives of a thermal end zone (B3, R8 section 3.15).

``HygrothermalEndZone`` adds decaying modes ``phi_j e^{lambda_j x}`` to the free beam so
that an end is traction free (Galerkin on the kept modes) or clamped (least squares in the
area metric), and its stresses are

    sigma(x) = sigma_T + Re sum_j a_j sigma_j e^{lambda_j x},
    sigma_j = C (B + lambda_j N_x) phi_j.

The stresses do not depend on the scale or phase of each ``phi_j`` (``a_j`` takes the
inverse), so they are differentiated with any consistent eigenvector rates:

- the free beam's ``sigma_T`` and warping ``g_T`` from ``hygrothermal_derivative``
  (every geometry);
- the modes' ``lambda_j`` and ``phi_j`` from the pencil ``Q(mu) = E + mu G - mu^2 M`` the
  zone's modes solve, ``E = T^T K_ss T``, ``G = C^T - C`` with ``C = T^T K_xs T``,
  ``M = T^T K_xx T`` on the analysis' own operators (the prismatic spectrum's pencil, or a
  tapered station's own, with the fibre tilt and the drift; R14 section 3h), by the
  bordered solve of ``spectrum_derivative``;
- the tractions ``p_T``, ``t_j`` and the end condition's small dense solve by the product
  rule.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

Array = npt.NDArray[np.float64]
CArray = npt.NDArray[np.complex128]


@dataclass(frozen=True)
class EndZoneDerivative:
    """Derivatives of a ``HygrothermalEndZone`` for one layup parameter (the load held):
    ``lams`` (m,), and the stresses through ``point_stresses(x)``; ``rigid`` (6,) at a clamp."""

    zone: Any
    lams: CArray
    amplitudes: CArray
    sigma_T: Array
    sigma_modes: CArray
    d_sigma_modes: CArray
    d_amplitudes: CArray
    rigid: Array

    def point_stresses(self, x: float) -> Array:
        """The derivative of ``zone.point_stresses(x)`` (n_points, 6), section axes."""
        z = self.zone
        e = z.amplitudes * np.exp(z.lams * float(x))
        de = (self.d_amplitudes + z.amplitudes * self.lams * float(x)) * np.exp(z.lams * float(x))
        return np.asarray(self.sigma_T + np.real(self.d_sigma_modes @ e + z._sigma_modes @ de), dtype=np.float64)


def _pencil(an, rates, dT):
    """``(E, G, M)`` of the zone's pencil (free coordinates) and their rates."""
    from anisotropic_section_model.solid.mode_basis import _Operators
    from anisotropic_section_model.solid.mode_basis_derivative import _assembled

    T = sp.csr_matrix(an.T)
    full = _Operators(an).full
    d = _assembled(an, rates, "A")

    def red(X, dX):
        v = (T.T @ X @ T).tocsr()
        dv = T.T @ dX @ T
        if dT is not None:
            dv = dv + dT.T @ X @ T + T.T @ X @ dT
        return v, sp.csr_matrix(dv)

    E, dE = red(full["ss"], d["ss"])
    C, dC = red(full["xs"], d["xs"])
    M, dM = red(full["xx"], d["xx"])
    return (E, (C.T - C).tocsr(), M), (dE, (dC.T - dC).tocsr(), dM)


def _eigen_rates(an, ops, dops, lams, Phi, dT):
    """``(dlam, dPhi)`` of the zone's eigenpairs ``(lams, Phi)`` (Phi full nodal, columns)
    by the bordered solve (repeated eigenvalues as clusters)."""
    from anisotropic_section_model.solid.mode_basis import _SAME

    E, G, M = ops
    dE, dG, dM = dops
    T = sp.csr_matrix(an.T)
    TtT = spla.splu((T.T @ T).tocsc())
    m = lams.size
    dlam = np.zeros(m, dtype=np.complex128)
    dPhi = np.zeros_like(Phi)
    done: set = set()
    for i in range(m):
        if i in done:
            continue
        cl = [j for j in range(m) if j not in done and abs(lams[j] - lams[i]) <= _SAME * abs(lams[i])]
        done.update(cl)
        lam = complex(lams[i])
        B = np.asarray(T.T @ Phi[:, cl])
        F = np.column_stack([TtT.solve(B[:, c].real) + 1j * TtT.solve(B[:, c].imag) for c in range(len(cl))])
        Q = (E + lam * G - lam ** 2 * M).astype(np.complex128)
        Qp = (G - 2.0 * lam * M).astype(np.complex128)
        dQ = (dE + lam * dG - lam ** 2 * dM).astype(np.complex128)
        k = len(cl)
        K = sp.bmat([[Q, sp.csr_matrix(np.asarray(Qp @ F))], [sp.csr_matrix(F.conj().T), None]], format="csc")
        lu = spla.splu(K)
        n = F.shape[0]
        for c, j in enumerate(cl):
            sol = lu.solve(np.concatenate([-(dQ @ F[:, c]), np.zeros(k, dtype=np.complex128)]))
            dlam[j] = sol[n + c]
            df = np.asarray(T @ sol[:n])
            if dT is not None:
                df = df + np.asarray(dT @ F[:, c])
            dPhi[:, j] = df
    return dlam, dPhi


def end_zone_derivative(zone, param) -> EndZoneDerivative:
    """Exact derivative of a ``HygrothermalEndZone``'s stresses for a ply angle, tilt or
    thickness ``param`` (module docstring), on every geometry, free or clamped."""
    from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative
    from anisotropic_section_model.solid.layup_sensitivity import _parameter_rates
    from anisotropic_section_model.solid.mode_basis import _Operators
    from anisotropic_section_model.solid.mode_basis_derivative import _assembled, _plane_rate

    from anisotropic_section_model.solid import wall_layup_derivative as walls

    if walls.on_walls(zone.analysis, param):
        return walls.WallEndZoneDerivative(zone, param)
    an = zone.analysis
    m = zone.lams.size
    npts = len(an._points)
    got = _parameter_rates(an, param)
    if got is None:
        zc = np.zeros(m, dtype=np.complex128)
        return EndZoneDerivative(zone, zc, zone.amplitudes, np.zeros((npts, 6)), zone._sigma_modes,
                                 np.zeros_like(zone._sigma_modes), zc.copy(), np.zeros(6))
    _, V, rates, dT = got
    hd = hygrothermal_derivative(an, zone.response.load, param)
    ops, dops = _pencil(an, rates, dT)
    Phi = zone._phi
    lams = zone.lams
    dlam, dPhi = _eigen_rates(an, ops, dops, lams, Phi, dT)

    # the tractions of the free beam and of the modes, and their rates
    sig_T = zone._sigma_T
    dsig_T = hd.stresses
    nf = an.n_full
    p_T = np.zeros(nf)
    dp_T = np.zeros(nf)
    tr = np.zeros((nf, m), dtype=np.complex128)
    dtr = np.zeros((nf, m), dtype=np.complex128)
    dsm_all = np.zeros((npts, 6, m), dtype=np.complex128)
    for k, (p, q) in enumerate(zip(an._points, rates)):
        dw = q.dw or 0.0
        dNx = q.dNx if q.dNx is not None else 0.0 * p.Nx
        dB = q.dB if q.dB is not None else 0.0 * p.B
        st, dst = sig_T[k], dsig_T[k]
        np.add.at(p_T, p.dofs, p.weight * (p.Nx.T @ st))
        np.add.at(dp_T, p.dofs, dw * (p.Nx.T @ st) + p.weight * (dNx.T @ st + p.Nx.T @ dst))
        ph, dph = Phi[p.dofs], dPhi[p.dofs]
        eps = p.B @ ph + (p.Nx @ ph) * lams[None, :]
        deps = (dB @ ph + p.B @ dph + (dNx @ ph + p.Nx @ dph) * lams[None, :]
                + (p.Nx @ ph) * dlam[None, :])
        sm = zone._sigma_modes[k]
        dsm = p.C @ deps + (q.dC @ eps if q.dC is not None else 0.0)
        dsm_all[k] = dsm
        tr[p.dofs] += p.weight * (p.Nx.T @ sm)
        dtr[p.dofs] += dw * (p.Nx.T @ sm) + p.weight * (dNx.T @ sm + p.Nx.T @ dsm)
    T = sp.csr_matrix(an.T)
    a = zone.amplitudes
    rigid = np.zeros(6)
    if zone.end == "free":
        W = np.asarray(T.T @ Phi)
        dW = np.asarray(T.T @ dPhi) + (np.asarray(dT.T @ Phi) if dT is not None else 0.0)

        def red(x, dx):
            v = np.asarray(T.T @ x)
            dv = np.asarray(T.T @ dx) + (np.asarray(dT.T @ x) if dT is not None else 0.0)
            return v, dv

        R, dR = red(tr, dtr)
        r, dr = red(p_T, dp_T)
        A = W.conj().T @ R
        dA = dW.conj().T @ R + W.conj().T @ dR
        db = -(dW.conj().T @ r + W.conj().T @ dr)
        da = np.linalg.solve(A, db - dA @ a)
    else:
        ops_ = _Operators(an)
        Gm = ops_.full["A"]
        dGm = _assembled(an, rates, "A")["metric"]
        X = np.hstack([ops_.plane, Phi])
        dX = np.hstack([_plane_rate(V, nf), dPhi])
        g0, dg0 = zone.response.warping, hd.warping
        sol = np.concatenate([zone.rigid, a])
        A = X.conj().T @ (Gm @ X)
        dA = dX.conj().T @ (Gm @ X) + X.conj().T @ (dGm @ X) + X.conj().T @ (Gm @ dX)
        db = -(dX.conj().T @ (Gm @ g0) + X.conj().T @ (dGm @ g0) + X.conj().T @ (Gm @ dg0))
        dsol = np.linalg.solve(A, db - dA @ sol)
        rigid, da = np.real(dsol[:6]), dsol[6:]
    return EndZoneDerivative(zone, dlam, a, np.asarray(dsig_T, dtype=np.float64), zone._sigma_modes, dsm_all,
                             da, rigid)


__all__ = ["EndZoneDerivative", "end_zone_derivative"]
