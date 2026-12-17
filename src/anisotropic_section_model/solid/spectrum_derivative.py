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

The first-order taper terms of a mode (``lam_rate``, ``lam_shift``, ``transport``) are not
differentiated yet (B3.3).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, List, Tuple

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

    an = spectrum.analysis
    modes = spectrum.modes
    nm = len(modes)
    nn = an.mesh.nodes.shape[0]
    rates, _, dT, dops = _operators_rate(an, param)
    if rates is None:
        return SpectrumDerivative(np.zeros(nm, dtype=np.complex128), np.zeros((nm, nn, 3), dtype=np.complex128))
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
    return SpectrumDerivative(dlam, dphi)


__all__ = ["SpectrumDerivative", "spectrum_derivative"]
