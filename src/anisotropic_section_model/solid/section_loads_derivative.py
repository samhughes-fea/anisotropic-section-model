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
- ``a_0``, the minimum-norm amplitudes of the orthonormal ``V`` for zero section force, by
  the exact derivative of the minimum-norm solution (``dV`` taken as an orthonormal basis's
  rate). On a prismatic section the free part is the rigid states (no strain, removed from
  the displacement); on a tapered one the first-order fit's free part reaches the stresses
  at second order in the taper, so the norm (and its weight, since ``L`` moves with a
  thickness) must be followed exactly;
- the outputs: the stresses ``C (B g + N_x g')`` at the points (which move), the beam
  strains with no section force ``psi_f = sum w eps_F^T C eps`` (``eps_F`` the Saint-Venant
  strains per unit force), the force rate, and the displacement less its rigid fit.

A tapered section (R15 section 6b) is solved on its station's pencil by two Taylor series,
the zeroth order and the first-order correction driven by the taper's operators
(``SectionSpectrum._taper_ops``, ``_taper_terms``); both series and the tapered force map
and its rate along the beam are differentiated the same way.

The length ``L`` that scales the states is held (states ``(g, L_0 g')``), with the
minimum-norm weight's rate in its place. The load's nodal forces are held unless ``dload``
gives their derivative (a gravity or pressure load built on the mesh changes with it).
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
    (n_points, 6), section axes, at the quadrature points in their order, and
    ``stresses_material`` (n_points, 6), in each point's material axes (which an angle or a
    tilt turns)."""

    force_rate: Array
    strain_offset: Array
    displacement: Array
    stresses: Array
    stresses_material: Array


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


class _Station:
    """The station's pencil (``SectionLoads._pencil``) with its tangent for one parameter."""

    def __init__(self, sl, param, dload) -> None:
        from anisotropic_section_model.solid.layup_sensitivity import _fields_rate, _parameter_rates
        from anisotropic_section_model.solid.mode_basis_derivative import _plane_rate
        from anisotropic_section_model.solid.operator_derivative import STILL, matrices_rate

        s = sl._spectrum
        st = sl._station
        self.sl, self.s, self.st = sl, s, st
        n, L = s.n, s.length
        self.n, self.L = n, L
        got = _parameter_rates(st, param)
        npts = len(st._points)
        if got is None:
            dC, V, rates, dT = {}, None, [STILL] * npts, None
        else:
            dC, V, rates, dT = got
        self.dC, self.V, self.rates, self.dT = dC, V, rates, dT
        E, G, M = s._ops
        self.E, self.G, self.M = E, G, M
        dm = matrices_rate(st, rates, dT)
        self.dE = _sym(dm["E"])
        dCx = sp.csr_matrix(dm["Cx"])
        self.dG = ((dCx - dCx.T) / L).tocsr()
        self.dM = (_sym(dm["Mx"]) / L ** 2).tocsr()
        self.dm = dm

        # the central space: V = V_raw C, V_raw = [Phi; L Phi A], Phi = [rigid, W0]
        _, fields, dfields = _fields_rate(st, rates, dT, dC, V)
        self.fields, self.dfields = fields, dfields
        free = st.node_map.restrict
        Phi = np.hstack([free(st._full_modes), st._solution["W0_free"]])
        self.dmodes = _plane_rate(V, st.n_full)
        dPhi = np.hstack([free(self.dmodes), free(np.real(dfields[1]))])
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
        # as the rate of an orthonormal basis (the minimum-norm fits are taken in it)
        VtdV = Vc.T @ dV
        dV = dV - 0.5 * Vc @ (VtdV + VtdV.T)
        self.Vc, self.dV = Vc, dV
        # the length L = the section's larger extent: the states (g, L g') are held at the
        # base L, so a minimum norm over them weighs g' by (L / L_0)^2, whose rate is dH
        dL = 0.0
        if V is not None:
            dL = st.mesh.size_rate(V)
        self.dH = (2.0 * dL / L) * (Vc[n:].T @ Vc[n:])
        Vg, Vd, dVg, dVd = Vc[:n], Vc[n:], dV[:n], dV[n:]
        self.Y = s._left_central
        self.dY = np.vstack([self.dG @ Vg + G @ dVg - self.dM @ Vd - M @ dVd, dVg])
        self.BV, self.dBV = self.Bm(Vc), self.dBm(Vc, dV)
        BY, dBY = self.Bm(self.Y), self.dBm(self.Y, self.dY)
        self.Ginv = np.linalg.inv(BY.T @ Vc)
        self.dGinv = -self.Ginv @ (dBY.T @ Vc + BY.T @ dV) @ self.Ginv
        I = sp.identity(n, format="csr")
        self.Am = sp.bmat([[None, I], [E, G]], format="csr")
        self.dAm = sp.bmat([[sp.csr_matrix((n, n)), None], [self.dE, self.dG]], format="csr")
        self.K, self.dscale, self.lu = sl._pencil[-1]
        self.dK = sp.bmat([[self.dAm, sp.csr_matrix(self.dBV)], [sp.csr_matrix(dBY.T), None]], format="csr")
        AV = self.Am @ Vc
        dAV = self.dAm @ Vc + self.Am @ dV
        self.Nc = self.Ginv @ (self.Y.T @ AV)
        self.dNc = self.dGinv @ (self.Y.T @ AV) + self.Ginv @ (self.dY.T @ AV + self.Y.T @ dAV)

    def Bm(self, z):
        n, M = self.n, self.M
        return np.vstack([z[:n], M @ z[n:]]) if z.ndim == 2 else np.concatenate([z[:n], M @ z[n:]])

    def dBm(self, z, dz):
        n, M, dM = self.n, self.M, self.dM
        if z.ndim == 2:
            return np.vstack([dz[:n], dM @ z[n:] + M @ dz[n:]])
        return np.concatenate([dz[:n], dM @ z[n:] + M @ dz[n:]])

    def _solve(self, rhs):
        x = self.lu.solve(self.dscale * rhs)
        for _ in range(2):
            x += self.lu.solve(self.dscale * (rhs - self.K @ x))
        return x

    def bordered(self, r, dr):
        m = self.Vc.shape[1]
        x = self._solve(np.concatenate([r, np.zeros(m)]))
        dx = self._solve(np.concatenate([dr, np.zeros(m)]) - self.dK @ x)
        return x[:2 * self.n], dx[:2 * self.n]

    def left_project(self, c, dc):
        u = self.Ginv @ (self.Y.T @ c)
        du = self.dGinv @ (self.Y.T @ c) + self.Ginv @ (self.dY.T @ c + self.Y.T @ dc)
        return c - self.BV @ u, dc - self.dBV @ u - self.BV @ du

    def h(self, c, dc):
        return (self.Ginv @ (self.Y.T @ c),
                self.dGinv @ (self.Y.T @ c) + self.Ginv @ (self.dY.T @ c + self.Y.T @ dc))

    def series(self, c, dc, n_terms):
        """``SectionLoads._series`` with its tangent: ``(P, dP, Phi, dPhi, Q, dQ)``."""
        K = len(c)
        N = max(K, n_terms) + 1
        z = np.zeros(2 * self.n)
        P, dP = [z.copy() for _ in range(N)], [z.copy() for _ in range(N)]
        for k in range(K - 1, -1, -1):
            r, dr = self.left_project(c[k], dc[k])
            P[k], dP[k] = self.bordered(self.Bm(P[k + 1]) - r, self.dBm(P[k + 1], dP[k + 1]) - dr)
        hs = [self.h(ck, dck) for ck, dck in zip(c, dc)]
        m = self.Vc.shape[1]
        Phi, dPhi, Q, dQ = [np.eye(m)], [np.zeros((m, m))], [np.zeros(m)], [np.zeros(m)]
        for k in range(N - 1):
            dPhi.append(self.dNc @ Phi[-1] + self.Nc @ dPhi[-1])
            Phi.append(self.Nc @ Phi[-1])
            hk, dhk = hs[k] if k < K else (0.0, 0.0)
            dQ.append(self.dNc @ Q[-1] + self.Nc @ dQ[-1] + dhk)
            Q.append(self.Nc @ Q[-1] + hk)
        return P, dP, Phi, dPhi, Q, dQ

    def forces(self, load, dload, T, dT, scale=1.0):
        """``T^T f * scale`` and its rate (held nodal forces unless ``dload``)."""
        f = T.T @ load.ravel() * scale
        df = np.zeros(self.n) if dT is None else dT.T @ load.ravel() * scale
        if dload is not None:
            df = df + T.T @ dload.ravel() * scale
        return f, df


def _fit(F, dF, V, dV, P, dP, target=None, dtarget=None, dH=None):
    """``a = lstsq(F V, t - F P)``, the minimum-norm amplitudes of the orthonormal central
    basis ``V`` (``F V`` has full row rank), and its exact derivative: ``a = A^T y`` with
    ``A A^T y = r``. On a tapered section the norm fixes the part of the first-order state
    the section force leaves free, so the derivative is that of the minimum-norm solution,
    with ``dH`` the rate of the norm's weight ``V^T W V`` (``I`` at the base)."""
    A = F @ V
    dA = dF @ V + F @ dV
    r = (np.zeros(F.shape[0]) if target is None else target) - F @ P
    dr = (np.zeros(F.shape[0]) if dtarget is None else dtarget) - dF @ P - F @ dP
    a = np.linalg.lstsq(A, r, rcond=1e-10)[0]
    AAt = A @ A.T
    y = np.linalg.solve(AAt, r)
    if dH is None:
        dH = np.zeros((A.shape[1], A.shape[1]))
    dy = np.linalg.solve(AAt, dr - (dA @ A.T + A @ dA.T - A @ dH @ A.T) @ y)
    return a, dA.T @ y + A.T @ dy - dH @ (A.T @ y)


def _stress_rate(p, q, g, gd, dg, dgd):
    """The stress at a point under the nodal warping ``g`` and its slope ``gd``, and its derivative."""
    eps = p.B @ g[p.dofs] + p.Nx @ gd[p.dofs]
    deps = p.B @ dg[p.dofs] + p.Nx @ dgd[p.dofs]
    if q.dB is not None:
        deps = deps + q.dB @ g[p.dofs]
    if q.dNx is not None:
        deps = deps + q.dNx @ gd[p.dofs]
    return p.C @ eps, p.C @ deps + (q.dC @ eps if q.dC is not None else 0.0)


def _offset_rate(an, rates, dT, fields, dfields, z, dz, L):
    """The derivative of ``SectionLoads._strain_map @ z``."""
    from anisotropic_section_model.solid.layup_sensitivity import _dphi

    n = z.size // 2
    g, gd = an.T @ z[:n], an.T @ z[n:] / L
    dg, dgd = an.T @ dz[:n], an.T @ dz[n:] / L
    if dT is not None:
        dg, dgd = dg + dT @ z[:n], dgd + dT @ z[n:] / L
    psi = np.zeros(6)
    for p, q in zip(an._points, rates):
        sig, dsig = _stress_rate(p, q, g, gd, dg, dgd)
        unit = an._phi(p, *fields)                         # Saint-Venant strains per unit force
        dunit = _dphi(an, p, q, fields, dfields)
        psi += np.real((q.dw or 0.0) * unit.T @ sig + p.weight * (dunit.T @ sig + unit.T @ dsig))
    return psi


def section_load_derivative(analysis, load, param, dload=None) -> LoadResponseDerivative:
    """Exact derivative of ``SectionLoads(analysis).response(load)`` for a ply angle, tilt or
    thickness ``param`` (module docstring); ``dload`` (a ``SectionLoad``) is the derivative of
    the load's nodal forces and rates, zero when ``None``. Every geometry."""
    from anisotropic_section_model.solid.layup_sensitivity import _fields_rate, _parameter_rates
    from anisotropic_section_model.solid.operator_derivative import STILL, constraint_rate
    from anisotropic_section_model.solid.section_loads import _SLIGHT, SectionLoads, _extrapolate

    from anisotropic_section_model.solid import wall_layup_derivative as walls

    if walls.on_walls(analysis, param):
        return walls.load_response(analysis, load, param, dload)
    an = analysis
    sl = SectionLoads(an)
    nn = an.mesh.nodes.shape[0]
    npts = len(an._points)
    if _parameter_rates(an, param) is None and dload is None:
        z = np.zeros((npts, 6))
        return LoadResponseDerivative(np.zeros(6), np.zeros(6), np.zeros((nn, 3)), z, z.copy())
    S = _Station(sl._slight if sl.tapered else sl, param, dload)
    n, L = S.n, S.L
    if sl.tapered:
        got = _parameter_rates(an, param)
        if got is None:
            dC, V, rates, dT = {}, None, [STILL] * npts, None
        else:
            dC, V, rates, dT = got
        near = an._slight
        got = _parameter_rates(near, param)
        near_rates = [STILL] * npts if got is None else got[2]
        still, part = load._parts()
        dstill, dpart = (None, (0.0 * load.force,) * 2) if dload is None else dload._parts()
        _, fields, dfields = _fields_rate(near, near_rates, dT, dC, V)
        base, first, (Fz, dFz), (F0, dF0) = _tapered_state(
            S, near, near_rates, dT, still, dstill, first=tuple(_SLIGHT * f for f in part),
            dfirst=tuple(_SLIGHT * f for f in dpart))
        z0, dz0, zr, dzr = (a + b / _SLIGHT for a, b in zip(base, first))
        zs, dzs, zrs, dzrs = (a + b for a, b in zip(base, first))
        Fx, dFx = _force_map_rate(near, near_rates, dT, L)
        force_rate = _extrapolate((dF0 @ base[2] + F0 @ base[3]) / L,
                                  (dFz @ zrs + Fz @ dzrs) / L + dFx @ zs + Fx @ dzs)
        psi = _extrapolate(
            _offset_rate(S.st, S.rates, S.dT, S.fields, S.dfields, base[0], base[1], L),
            _offset_rate(near, near_rates, dT, fields, dfields, zs, dzs, L))
    else:
        dC, V, rates, dT = S.dC, S.V, S.rates, S.dT
        fields, dfields = S.fields, S.dfields
        f0, df0 = S.forces(load.force, None if dload is None else dload.force, an.T, dT)
        f1, df1 = S.forces(load.rate, None if dload is None else dload.rate, an.T, dT, L)
        zn = np.zeros(n)
        c = [np.concatenate([zn, -f0]), np.concatenate([zn, -f1])]
        dc = [np.concatenate([zn, -df0]), np.concatenate([zn, -df1])]
        r1, dr1 = S.left_project(c[1], dc[1])
        p1, dp1 = S.bordered(-r1, -dr1)
        r0, dr0 = S.left_project(c[0], dc[0])
        p0, dp0 = S.bordered(S.Bm(p1) - r0, S.dBm(p1, dp1) - dr0)
        h0, dh0 = S.h(c[0], dc[0])
        Fz, dFz = _state_maps(an, lambda k, p: p.weight * p.Z.T @ p.C,
                              lambda k, p, q: _force_rows_rate(p, q), rates, dT, L)
        a0, da0 = _fit(Fz, dFz, S.Vc, S.dV, p0, dp0, dH=S.dH)
        a1, da1 = S.Nc @ a0 + h0, S.dNc @ a0 + S.Nc @ da0 + dh0
        z0, dz0 = S.Vc @ a0 + p0, S.dV @ a0 + S.Vc @ da0 + dp0
        zr, dzr = S.Vc @ a1 + p1, S.dV @ a1 + S.Vc @ da1 + dp1
        force_rate = dFz @ zr / L + Fz @ dzr / L
        psi = _offset_rate(an, rates, dT, fields, dfields, z0, dz0, L)

    # outputs at the analysis' points
    T = an.T
    g, gd = T @ z0[:n], T @ z0[n:] / L
    dg, dgd = T @ dz0[:n], T @ dz0[n:] / L
    if dT is not None:
        dg, dgd = dg + dT @ z0[:n], dgd + dT @ z0[n:] / L
    from anisotropic_section_model.solid.layup_sensitivity import material_stress_rate

    stresses = np.zeros((npts, 6))
    material = np.zeros((npts, 6))
    for k, (p, q) in enumerate(zip(an._points, rates)):
        sig, dsig = _stress_rate(p, q, g, gd, dg, dgd)
        stresses[k] = np.real(dsig)
        material[k] = material_stress_rate(an, param, dC, p, q, np.real(sig), np.real(dsig))
    # the displacement less its mass-weighted rigid fit (SectionLoads._rigid_fit)
    D = an._matrices["D_modes"]
    dD, _ = constraint_rate(an, rates, V, dT)
    Rr, dRr = an.node_map.restrict(an._full_modes), an.node_map.restrict(S.dmodes)
    X = np.linalg.inv(D.T @ Rr)
    dX = -X @ (dD.T @ Rr + D.T @ dRr) @ X
    c_ = X @ (D.T @ z0[:n])
    dc_ = dX @ (D.T @ z0[:n]) + X @ (dD.T @ z0[:n] + D.T @ dz0[:n])
    ddisp = dg - S.dmodes @ c_ - an._full_modes @ dc_
    return LoadResponseDerivative(np.real(force_rate), psi, np.real(ddisp).reshape(-1, 3), stresses, material)


def _tapered_state(S: _Station, tp, rates, dT, load, dload, targets=None, dtargets=None, first=None, dfirst=None):
    """``SectionLoads._tapered_solve`` (first order in the taper, R15 section 6b) with its
    tangent: ``(z_0, dz_0, z_0', dz_0')`` and the same of ``z_1`` at the station, and the force maps with
    their rates, ``(F, dF)`` tapered and ``(F_0, dF_0)`` prismatic. ``S`` is the station of the slightly
    tapered section ``tp`` (``SectionLoads._first_order``).
    ``targets`` ``(t_0, t)`` and ``first`` (two terms) with their rates ``dtargets`` and
    ``dfirst`` as there (default zero)."""
    from anisotropic_section_model.solid.operator_derivative import matrices_rate

    s, st = S.s, S.st
    n, L = S.n, S.L
    Vc, dV = S.Vc, S.dV
    # the taper's operators: E_x, G_x, M_x (untilted rates along the beam) and the
    # first-order pencil change (the tapered operators less the station's)
    E_x, G_x, M_x = s._taper_ops
    tdE, tdG, tdM, Cx_x, Mx_x, _, _ = s._taper_terms
    dt = matrices_rate(tp, rates, dT, untilted=True)
    dtt = matrices_rate(tp, rates, dT)
    dE_x = sp.csr_matrix(dt["E_x"])
    dCx_x = sp.csr_matrix(dt["Cx_x"])
    dG_x = (dCx_x - dCx_x.T).tocsr()
    dM_x = sp.csr_matrix(dt["Mx_x"])
    dCx = sp.csr_matrix(dtt["Cx"])
    dtdE = (sp.csr_matrix(dtt["E"]) - sp.csr_matrix(S.dm["E"])).tocsr()
    dtdG = ((dCx - dCx.T) - (sp.csr_matrix(S.dm["Cx"]) - sp.csr_matrix(S.dm["Cx"]).T)).tocsr()
    dtdM = (sp.csr_matrix(dtt["Mx"]) - sp.csr_matrix(S.dm["Mx"])).tocsr()
    sT, sdT = st.T, S.dT
    f0, df0 = S.forces(load.force, None if dload is None else dload.force, sT, sdT)
    f1, df1 = S.forces(load.rate, None if dload is None else dload.rate, sT, sdT, L)
    zn = np.zeros(n)
    c0 = [np.concatenate([zn, -f0]), np.concatenate([zn, -f1])]
    dc0 = [np.concatenate([zn, -df0]), np.concatenate([zn, -df1])]
    nt = 16
    P, dP, Ph, dPh, Q, dQ = S.series(c0, dc0, nt)
    F0, dF0 = _state_maps(st, lambda k, p: p.weight * p.Z.T @ p.C,
                          lambda k, p, q: _force_rows_rate(p, q), S.rates, sdT, L)
    z6 = np.zeros(6)
    t0, tt = (z6, z6) if targets is None else targets
    dt0, dtt_ = (z6, z6) if dtargets is None else dtargets
    a0, da0 = _fit(F0, dF0, Vc, dV, P[0], dP[0], target=t0, dtarget=dt0, dH=S.dH)
    z0 = [Vc @ (Pk @ a0 + q) + p for p, Pk, q in zip(P, Ph, Q)]
    dz0 = [dV @ (Pk @ a0 + q) + Vc @ (dPk @ a0 + Pk @ da0 + dq) + dp
           for p, dp, Pk, dPk, q, dq in zip(P, dP, Ph, dPh, Q, dQ)]
    CxT, dCxT = Cx_x.T.tocsr(), dCx_x.T.tocsr()

    def part(z, k):
        return z[k][:n], z[k][n:] / L, z[k + 1][n:] / L ** 2

    c1, dc1 = [], []
    for k in range(len(z0) - 1):
        g, gd, gdd = part(z0, k)
        dg, dgd, dgdd = part(dz0, k)
        r = tdE @ g + tdG @ gd - tdM @ gdd - CxT @ g - Mx_x @ gd
        dr = (dtdE @ g + tdE @ dg + dtdG @ gd + tdG @ dgd - dtdM @ gdd - tdM @ dgdd
              - dCxT @ g - CxT @ dg - dM_x @ gd - Mx_x @ dgd)
        if k >= 1:
            g, gd, gdd = part(z0, k - 1)
            dg, dgd, dgdd = part(dz0, k - 1)
            r = r + k * L * (E_x @ g + G_x @ gd - M_x @ gdd)
            dr = dr + k * L * (dE_x @ g + E_x @ dg + dG_x @ gd + G_x @ dgd - dM_x @ gdd - M_x @ dgdd)
        if first is not None and k < 2:
            f, df = S.forces(first[k], dfirst[k], sT, sdT, *((L,) if k else ()))
            r, dr = r - f, dr - df
        c1.append(np.concatenate([zn, r]))
        dc1.append(np.concatenate([zn, dr]))
    # trailing zero terms add nothing (SectionLoads drops them), but a power of the central
    # map can vanish while its derivative does not: keep a term while either is non-zero
    while len(c1) > 1 and not np.any(c1[-1]) and not np.any(dc1[-1]):
        c1.pop()
        dc1.pop()
    P1, dP1, Ph1, dPh1, Q1, dQ1 = S.series(c1, dc1, nt)
    Ft, dFt = _state_maps(tp, lambda k, p: p.weight * p.Z.T @ p.C,
                          lambda k, p, q: _force_rows_rate(p, q), rates, dT, L)
    # b0 = lstsq(Ft V, t - t0 - Ft P1_0 - (Ft - F0) z0_0)
    b0, db0 = _fit(Ft, dFt, Vc, dV, P1[0] + z0[0], dP1[0] + dz0[0], target=tt - t0 + F0 @ z0[0],
                   dtarget=dtt_ - dt0 + dF0 @ z0[0] + F0 @ dz0[0], dH=S.dH)
    z1 = [Vc @ (Pk @ b0 + q) + p for p, Pk, q in zip(P1[:2], Ph1[:2], Q1[:2])]
    dz1 = [dV @ (Pk @ b0 + q) + Vc @ (dPk @ b0 + Pk @ db0 + dq) + dp
           for p, dp, Pk, dPk, q, dq in zip(P1[:2], dP1[:2], Ph1[:2], dPh1[:2], Q1[:2], dQ1[:2])]
    return (z0[0], dz0[0], z0[1], dz0[1]), (z1[0], dz1[0], z1[1], dz1[1]), (Ft, dFt), (F0, dF0)



def _force_map_rate(an, rates, dT, L):
    """``SectionLoads._force_map_rate`` and its derivative (the points' rates along the beam,
    ``_taper_rates``, and theirs, ``PointRate.taper``)."""
    from anisotropic_section_model.solid.section_analysis import _taper_rates

    nf = an.n_full
    Fg, Fd, dFg, dFd = (np.zeros((6, nf)) for _ in range(4))
    for p, q in zip(an._points, rates):
        Z_x, B_x, Nx_x, w_x = _taper_rates(p)
        dZ = q.dZ if q.dZ is not None else 0.0 * p.Z
        dB = q.dB if q.dB is not None else 0.0 * p.B
        dNx = q.dNx if q.dNx is not None else 0.0 * p.Nx
        dC = q.dC if q.dC is not None else 0.0 * p.C
        dw = q.dw or 0.0
        if q.taper is not None:
            dZ_x, dB_x, dNx_x, dw_x = q.taper
        else:
            dZ_x, dB_x, dNx_x, dw_x = 0.0 * Z_x, 0.0 * B_x, 0.0 * Nx_x, 0.0
        C, Z, w = p.C, p.Z, p.weight
        R = w_x * Z.T @ C + w * Z_x.T @ C
        dR = (dw_x * Z.T @ C + w_x * (dZ.T @ C + Z.T @ dC) + dw * Z_x.T @ C
              + w * (dZ_x.T @ C + Z_x.T @ dC))
        S_ = w * Z.T @ C
        dS_ = dw * Z.T @ C + w * (dZ.T @ C + Z.T @ dC)
        Fg[:, p.dofs] += R @ p.B + S_ @ B_x
        dFg[:, p.dofs] += dR @ p.B + R @ dB + dS_ @ B_x + S_ @ dB_x
        Fd[:, p.dofs] += (R @ p.Nx + S_ @ Nx_x) / L
        dFd[:, p.dofs] += (dR @ p.Nx + R @ dNx + dS_ @ Nx_x + S_ @ dNx_x) / L
    T = an.T
    F = np.hstack([(T.T @ Fg.T).T, (T.T @ Fd.T).T])
    dF = np.hstack([(T.T @ dFg.T).T, (T.T @ dFd.T).T])
    if dT is not None:
        dF = dF + np.hstack([(dT.T @ Fg.T).T, (dT.T @ Fd.T).T])
    return np.real(F), np.real(dF)


def _force_rows_rate(p, q):
    """``d (w Z^T C)`` at a point."""
    out = (q.dw or 0.0) * p.Z.T @ p.C
    if q.dZ is not None:
        out = out + p.weight * q.dZ.T @ p.C
    if q.dC is not None:
        out = out + p.weight * p.Z.T @ q.dC
    return out


__all__ = ["LoadResponseDerivative", "section_load_derivative"]
