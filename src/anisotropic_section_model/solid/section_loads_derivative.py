# anisotropic_section_model/solid/section_loads_derivative.py
"""Layup derivatives of a section's response to lateral loads (B3, R8 section 3.14).

``SectionLoads.response`` reads the response at the station off the spectrum's pencil
(R15): the central basis ``V`` (the Saint-Venant states ``[R, W] y`` and ``[R, W] A y``),
the left basis ``Y = [G V_g - M V_d; V_g]``, two bordered solves of ``A p = r`` for the
complement (``p_1``, then ``p_0``), the central amplitudes ``a_0`` (zero section force) and
``a_1 = N a_0 + h_0``, and the state ``z = V a_0 + p_0`` with its rate ``V a_1 + p_1``.
Each step is differentiated here for a ply angle, tilt or thickness:

- the pencil's operators from ``operator_derivative.matrices_rate``;
- the central space from the Saint-Venant fields' derivative (B3.1): the rigid motions move
  with the nodes, ``W`` and the generator's strains ``P_0`` change with the solve. Only the
  span of ``V`` (and of ``Y``) enters the response at the station, so ``dV`` is taken in the
  basis of the raw states, ``V = V_raw C`` with ``C`` held;
- the bordered solves by their tangents, ``dx = K^-1 (db - dK x)``;
- ``a_0``, a least-squares fit whose null space is the rigid states (no strain, no force,
  removed from the displacement), by any solution of the differentiated equations;
- the outputs: the stresses ``C (B g + N_x g')`` at the points (which move), the beam
  strains with no section force ``psi_f = sum w eps_F^T C eps`` (``eps_F`` the Saint-Venant
  strains per unit force), the force rate, and the displacement less its rigid fit.

The length ``L`` that scales the states is held: the response does not depend on it. The
load's nodal forces are held unless ``dload`` gives their derivative (a gravity or pressure
load built on the mesh changes with it). Tapered sections, solved to first order in the
taper along the station's series, follow in B3.3.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

Array = npt.NDArray[np.float64]


@dataclass(frozen=True)
class LoadResponseDerivative:
    """Derivatives of a ``LoadResponse`` for one layup parameter (the load held):
    ``force_rate`` (6,), ``strain_offset`` (6,), ``displacement`` (n_nodes, 3) and ``stresses``
    (n_points, 6), section axes, at the quadrature points in their order."""

    force_rate: Array
    strain_offset: Array
    displacement: Array
    stresses: Array


def _sym(X):
    X = sp.csr_matrix(X)
    return (0.5 * (X + X.T)).tocsr()


def _state_maps(an, rows, drows, rates, dT, L):
    """``F = [Fg, Fd]`` of ``SectionLoads._state_map`` on free states and its derivative, for
    point row blocks ``rows(k, p)`` and their rates ``drows(k, p, q)``."""
    nf = an.n_full
    Fg = np.zeros((6, nf))
    Fd = np.zeros((6, nf))
    dFg = np.zeros((6, nf))
    dFd = np.zeros((6, nf))
    for k, (p, q) in enumerate(zip(an._points, rates)):
        R = rows(k, p)
        dR = drows(k, p, q)
        Fg[:, p.dofs] += R @ p.B
        Fd[:, p.dofs] += R @ p.Nx / L
        dFg[:, p.dofs] += dR @ p.B + (R @ q.dB if q.dB is not None else 0.0)
        dFd[:, p.dofs] += (dR @ p.Nx + (R @ q.dNx if q.dNx is not None else 0.0)) / L
    T = an.T
    F = np.hstack([(T.T @ Fg.T).T, (T.T @ Fd.T).T])
    dF = np.hstack([(T.T @ dFg.T).T, (T.T @ dFd.T).T])
    if dT is not None:
        dF = dF + np.hstack([(dT.T @ Fg.T).T, (dT.T @ Fd.T).T])
    return F, dF


def section_load_derivative(analysis, load, param, dload=None) -> LoadResponseDerivative:
    """Exact derivative of ``SectionLoads(analysis).response(load)`` for a ply angle, tilt or
    thickness ``param`` (module docstring); ``dload`` (a ``SectionLoad``) is the derivative of
    the load's nodal forces and rates, zero when ``None``. Straight, curved and twisted."""
    from anisotropic_section_model.solid.layup_sensitivity import _dphi, _fields_rate, _parameter_rates
    from anisotropic_section_model.solid.mode_basis_derivative import _plane_rate
    from anisotropic_section_model.solid.operator_derivative import STILL, constraint_rate, matrices_rate
    from anisotropic_section_model.solid.section_loads import SectionLoads

    if getattr(analysis, "taper_rates", None) is not None:
        raise NotImplementedError("the layup derivative of a tapered section's response to lateral loads "
                                  "(solved to first order in the taper) is not available yet (B3.3)")
    an = analysis
    sl = SectionLoads(an)
    s = sl._spectrum
    n, L = s.n, s.length
    nn = an.mesh.nodes.shape[0]
    npts = len(an._points)
    got = _parameter_rates(an, param)
    if got is None and dload is None:
        return LoadResponseDerivative(np.zeros(6), np.zeros(6), np.zeros((nn, 3)), np.zeros((npts, 6)))
    if got is None:
        dC, V, rates, dT = {}, None, [STILL] * npts, None
    else:
        dC, V, rates, dT = got
    T = an.T

    # the pencil's operators (free coordinates, states z = (g, L g'))
    E, G, M = s._ops
    dm = matrices_rate(an, rates, dT)
    dE = _sym(dm["E"])
    dCx = sp.csr_matrix(dm["Cx"])
    dG = ((dCx - dCx.T) / L).tocsr()
    dM = (_sym(dm["Mx"]) / L ** 2).tocsr()

    # the central space: V = V_raw C, V_raw = [Phi; L Phi A], Phi = [rigid, W0]
    _, fields, dfields = _fields_rate(an, rates, dT, dC, V)
    free = an._free_nodes
    rows = (3 * free[:, None] + np.arange(3)[None, :]).ravel()
    Phi = np.hstack([an._full_modes[rows], an._solution["W0_free"]])
    dmodes = _plane_rate(V, an.n_full)
    dPhi = np.hstack([dmodes[rows], np.real(dfields[1])[rows]])
    Ag = s._generator
    dP0 = np.real(dfields[0])
    dAg = np.zeros_like(Ag)
    dAg[0:3, 6:], dAg[3:6, 6:] = dP0[[0, 3, 4]], dP0[[5, 1, 2]]
    Vraw = np.vstack([Phi, L * Phi @ Ag])
    dVraw = np.vstack([dPhi, L * (dPhi @ Ag + Phi @ dAg)])
    norms = np.linalg.norm(Vraw, axis=0)
    Vc = s.central_basis
    Cb = np.linalg.lstsq(Vraw / norms, Vc, rcond=None)[0]
    dV = (dVraw / norms) @ Cb
    Vg, Vd, dVg, dVd = Vc[:n], Vc[n:], dV[:n], dV[n:]
    Y = s._left_central
    dY = np.vstack([dG @ Vg + G @ dVg - dM @ Vd - M @ dVd, dVg])

    def Bm(z):
        return np.vstack([z[:n], M @ z[n:]]) if z.ndim == 2 else np.concatenate([z[:n], M @ z[n:]])

    def dBm(z, dz):
        if z.ndim == 2:
            return np.vstack([dz[:n], dM @ z[n:] + M @ dz[n:]])
        return np.concatenate([dz[:n], dM @ z[n:] + M @ dz[n:]])

    BV, dBV = Bm(Vc), dBm(Vc, dV)
    BY, dBY = Bm(Y), dBm(Y, dY)
    Ginv = np.linalg.inv(BY.T @ Vc)
    dGinv = -Ginv @ (dBY.T @ Vc + BY.T @ dV) @ Ginv
    I = sp.identity(n, format="csr")
    Am = sp.bmat([[None, I], [E, G]], format="csr")
    dAm = sp.bmat([[sp.csr_matrix((n, n)), None], [dE, dG]], format="csr")
    K, dscale, lu = sl._pencil[-1]
    dK = sp.bmat([[dAm, sp.csr_matrix(dBV)], [sp.csr_matrix(dBY.T), None]], format="csr")

    def solve(rhs):
        x = lu.solve(dscale * rhs)
        for _ in range(2):
            x += lu.solve(dscale * (rhs - K @ x))
        return x

    m12 = Vc.shape[1]

    def bordered(r, dr):
        x = solve(np.concatenate([r, np.zeros(m12)]))
        dx = solve(np.concatenate([dr, np.zeros(m12)]) - dK @ x)
        return x[:2 * n], dx[:2 * n]

    def left_project(c, dc):
        u = Ginv @ (Y.T @ c)
        du = dGinv @ (Y.T @ c) + Ginv @ (dY.T @ c + Y.T @ dc)
        return c - BV @ u, dc - dBV @ u - BV @ du

    # the load (held nodal forces, or with their rate dload)
    f0, f1 = T.T @ load.force.ravel(), T.T @ load.rate.ravel() * L
    df0 = np.zeros(n) if dT is None else dT.T @ load.force.ravel()
    df1 = np.zeros(n) if dT is None else dT.T @ load.rate.ravel() * L
    if dload is not None:
        df0 = df0 + T.T @ dload.force.ravel()
        df1 = df1 + T.T @ dload.rate.ravel() * L
    z_n = np.zeros(n)
    c0, dc0 = np.concatenate([z_n, -f0]), np.concatenate([z_n, -df0])
    c1, dc1 = np.concatenate([z_n, -f1]), np.concatenate([z_n, -df1])
    r1, dr1 = left_project(c1, dc1)
    p1, dp1 = bordered(-r1, -dr1)
    r0, dr0 = left_project(c0, dc0)
    p0, dp0 = bordered(Bm(p1) - r0, dBm(p1, dp1) - dr0)
    h0 = Ginv @ (Y.T @ c0)
    dh0 = dGinv @ (Y.T @ c0) + Ginv @ (dY.T @ c0 + Y.T @ dc0)
    AV = Am @ Vc
    dAV = dAm @ Vc + Am @ dV
    Nc = Ginv @ (Y.T @ AV)
    dNc = dGinv @ (Y.T @ AV) + Ginv @ (dY.T @ AV + Y.T @ dAV)

    # zero section force at the station
    Fz, dFz = _state_maps(an, lambda k, p: p.weight * p.Z.T @ p.C,
                          lambda k, p, q: _force_rows_rate(p, q), rates, dT, L)
    FV = Fz @ Vc
    dFV = dFz @ Vc + Fz @ dV
    a0 = -np.linalg.lstsq(FV, Fz @ p0, rcond=1e-10)[0]
    da0 = -np.linalg.pinv(FV, rcond=1e-10) @ (dFV @ a0 + dFz @ p0 + Fz @ dp0)
    a1 = Nc @ a0 + h0
    da1 = dNc @ a0 + Nc @ da0 + dh0
    z0, dz0 = Vc @ a0 + p0, dV @ a0 + Vc @ da0 + dp0
    zr, dzr = Vc @ a1 + p1, dV @ a1 + Vc @ da1 + dp1

    # outputs
    force_rate = dFz @ zr / L + Fz @ dzr / L
    g, gd = T @ z0[:n], T @ z0[n:] / L
    dg, dgd = T @ dz0[:n], T @ dz0[n:] / L
    if dT is not None:
        dg, dgd = dg + dT @ z0[:n], dgd + dT @ z0[n:] / L
    stresses = np.zeros((npts, 6))
    psi = np.zeros(6)
    for k, (p, q) in enumerate(zip(an._points, rates)):
        eps = p.B @ g[p.dofs] + p.Nx @ gd[p.dofs]
        deps = p.B @ dg[p.dofs] + p.Nx @ dgd[p.dofs]
        if q.dB is not None:
            deps = deps + q.dB @ g[p.dofs]
        if q.dNx is not None:
            deps = deps + q.dNx @ gd[p.dofs]
        sig = p.C @ eps
        dsig = p.C @ deps + (q.dC @ eps if q.dC is not None else 0.0)
        stresses[k] = np.real(dsig)
        unit = an._phi(p, *fields)                         # Saint-Venant strains per unit force
        dunit = _dphi(an, p, q, fields, dfields)
        psi += np.real((q.dw or 0.0) * unit.T @ sig + p.weight * (dunit.T @ sig + unit.T @ dsig))
    # the displacement less its mass-weighted rigid fit (SectionLoads._rigid_fit)
    D = an._matrices["D_modes"]
    dD, _ = constraint_rate(an, rates, V, dT)
    Rr, dRr = an._full_modes[rows], dmodes[rows]
    X = np.linalg.inv(D.T @ Rr)
    dX = -X @ (dD.T @ Rr + D.T @ dRr) @ X
    c = X @ (D.T @ z0[:n])
    dc = dX @ (D.T @ z0[:n]) + X @ (dD.T @ z0[:n] + D.T @ dz0[:n])
    ddisp = dg - dmodes @ c - an._full_modes @ dc
    return LoadResponseDerivative(np.real(force_rate), psi, np.real(ddisp).reshape(-1, 3), stresses)


def _force_rows_rate(p, q):
    """``d (w Z^T C)`` at a point."""
    out = (q.dw or 0.0) * p.Z.T @ p.C
    if q.dZ is not None:
        out = out + p.weight * q.dZ.T @ p.C
    if q.dC is not None:
        out = out + p.weight * p.Z.T @ q.dC
    return out


__all__ = ["LoadResponseDerivative", "section_load_derivative"]
