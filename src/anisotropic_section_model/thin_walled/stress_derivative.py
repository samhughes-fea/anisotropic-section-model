# anisotropic_section_model/thin_walled/stress_derivative.py
"""Exact derivatives of recovered ply stresses with respect to a ply angle or thickness.

The section forces are held fixed: this is how the stresses of one section change with its
layup under the same loads. (How the forces themselves change along a statically
indeterminate beam is the beam solver's part.)

Each step of ``stress_recovery.wall_point_stress`` is differentiated exactly:

1. **Kept wall strains.** ``kappa(s) = Z P0 f + Y P1 f + B W0 f + N_x W1 f`` is linear in the
   Saint-Venant solution, so ``d kappa`` takes its derivative ``(dP0, dP1, dW0, dW1)``
   (``SectionDerivative.beam_strains`` and ``warping_fields``). The wall mid-lines are held,
   so ``Z``, ``Y``, ``B`` and ``N_x`` do not change. The ``s`` stencil is fixed too.
2. **Mid-surface strains.** ``e_u = -K_uu^-1 K_uk e_k`` gives
   ``de_u = -K_uu^-1 (dK_uu e_u + dK_uk e_k + K_uk de_k)`` with ``dK = d ABD``
   (``layup_sensitivity.laminate_derivative``), on the walls of the parameter's laminate.
3. **Ply stresses.** A ply angle turns ``Q_bar`` and ``T_eps`` of its own ply. A ply
   thickness moves the interfaces (``[j > k] - 1/2`` when the stack stays centred, less or
   plus 1/2 when its top or bottom face stays in place, ``fixed_surface``), and every
   sampling height keeps its fraction through its ply, so it moves with the interfaces
   (``dn = dn_k + xi (dn_{k+1} - dn_k)``): a point follows its material.
4. **Interlaminar stresses.** The cumulative integrals ``I_k(n) = a_k + int_{n_k}^n c_k``
   change with the integrand, with the lower limit (``-c_k(n_k) dn_k``) and with the carried
   value ``a_{k+1} = I_k(n_{k+1})``; each value then also moves with its height
   (``I'(n) dn``).

Public API
----------
wall_point_stress_derivative.
"""

from __future__ import annotations

from typing import Any, List, Optional, Tuple

import numpy as np
import numpy.typing as npt
from numpy.polynomial import polynomial as P

from anisotropic_section_model.thin_walled.laminate import WallLaminate, ply_angle_rad, strain_rotation
from anisotropic_section_model.thin_walled.stress_recovery import _KEPT, _s_stencil

__all__ = ["wall_point_stress_derivative"]

Array = npt.NDArray[np.float64]

#: per degree
_DEG = np.pi / 180.0


def _unknowns(kept_size: int, hoop: str) -> List[int]:
    if kept_size == 6:
        return []
    if kept_size == 5:
        return [1]
    return [1] if hoop == "restrained" else [1, 4]


def _full_strains(kept: Array, hoop: str) -> Tuple[Array, List[int]]:
    e = np.zeros(6)
    if kept.shape == (6,):
        e[:] = kept
    elif kept.shape == (5,):
        e[list(_KEPT)] = kept
    else:
        e[[0, 2, 3, 5]] = kept
    return e, _unknowns(kept.shape[0], hoop)


def _mid_surface(K: Array, dK: Optional[Array], kept: Array, dkept: Array, hoop: str,
                 h: Optional[Array] = None, dh: Optional[Array] = None) -> Tuple[Array, Array]:
    """Mid-surface strains (6,) and their derivative; with the wall's free resultants ``h``
    (and ``dh``) the released resultants of ``ABD e - h`` are zero."""
    e, unknown = _full_strains(kept, hoop)
    de, _ = _full_strains(dkept, hoop)
    if not unknown:       # a deformable section gives all six
        return e, de
    known = [i for i in range(6) if i not in unknown]
    Kuu, Kuk = K[np.ix_(unknown, unknown)], K[np.ix_(unknown, known)]
    e[unknown] = np.linalg.solve(Kuu, (0.0 if h is None else h[unknown]) - Kuk @ e[known])
    rhs = Kuk @ de[known] - (0.0 if dh is None else dh[unknown])
    if dK is not None:
        rhs = rhs + dK[np.ix_(unknown, unknown)] @ e[unknown] + dK[np.ix_(unknown, known)] @ e[known]
    de[unknown] = -np.linalg.solve(Kuu, rhs)
    return e, de


#: five-point step of the free strain's closed form: degrees for an angle, a fraction of the
#: ply's thickness for a thickness
_FREE_STEP = {"angle": 1e-2, "thickness": 1e-3}


def _with_ply(lam: WallLaminate, k: int, kind: str, h: float, fixed_surface: str = "mid-plane") -> WallLaminate:
    """``lam`` with ply ``k``'s ``kind`` changed by ``h``, a thickness with ``fixed_surface`` in place."""
    from laminate_constitutive_model.laminate_mechanics import Ply

    from anisotropic_section_model.thin_walled.layup_sensitivity import _OFFSET_RATE

    plies = list(lam.lcm_plies)
    p = plies[k]
    plies[k] = Ply(p.material, p.thickness + (h if kind == "thickness" else 0.0),
                   p.angle + (h if kind == "angle" else 0.0))
    shift = _OFFSET_RATE[fixed_surface] * h if kind == "thickness" else 0.0
    return WallLaminate(plies, lam.shear_correction, lam.offset + shift)


def _free_polys(lam: WallLaminate, state, ply: Optional[int], kind: Optional[str], degree: int,
                fixed_surface: str = "mid-plane"):
    """``ply_free_strain_polys`` and its derivative. The polynomials are a closed form of
    the plies' angles and interfaces (LCM's expansion, no solve inside), so the derivative
    is their five-point difference on the changed stack, exact to round-off (as R8.18)."""
    from anisotropic_section_model.thin_walled.hygrothermal import ply_free_strain_polys

    f = ply_free_strain_polys(lam, state, degree)
    if ply is None or kind is None:
        return f, [np.zeros_like(c) for c in f]
    h = _FREE_STEP[kind] * (lam.lcm_plies[ply].thickness if kind == "thickness" else 1.0)
    vals = [ply_free_strain_polys(_with_ply(lam, ply, kind, m * h, fixed_surface), state, degree)
            for m in (-2, -1, 1, 2)]
    q = max(c.shape[1] for v in vals + [f] for c in v)
    pad = lambda c: np.pad(c, ((0, 0), (0, q - c.shape[1])))  # noqa: E731
    f = [pad(c) for c in f]
    df = [(pad(a) - 8.0 * pad(b) + 8.0 * pad(c) - pad(d)) / (12.0 * h) for a, b, c, d in zip(*vals)]
    return f, df


def _dT(theta: float) -> Array:
    """``d T_eps / d theta`` per radian."""
    c, s = np.cos(theta), np.sin(theta)
    return np.array([
        [-2 * c * s, 2 * c * s, c * c - s * s],
        [2 * c * s, -2 * c * s, -(c * c - s * s)],
        [-2 * (c * c - s * s), 2 * (c * c - s * s), -4 * c * s],
    ])


class _Layup:
    """Per-ply ``Q_bar``, ``T``, ``Q`` and their derivatives, and the interfaces and theirs."""

    def __init__(self, lam: WallLaminate, ply: Optional[int], kind: Optional[str], fixed_surface: str = "mid-plane"):
        self.z = lam.interfaces
        n = len(lam.plies)
        self.dz = np.zeros(n + 1)
        self.T = [strain_rotation(ply_angle_rad(p)) for p in lam.lcm_plies]
        self.Q = [np.array(p.Q, dtype=np.float64) for p in lam.lcm_plies]
        self.Qb = [T.T @ Q @ T for T, Q in zip(self.T, self.Q)]
        self.dT = [np.zeros((3, 3)) for _ in range(n)]
        self.dQb = [np.zeros((3, 3)) for _ in range(n)]
        self.dtheta = np.zeros(n)
        self.theta = np.array([ply_angle_rad(p) for p in lam.lcm_plies])
        if kind == "angle" and ply is not None:
            k = ply
            self.dtheta[k] = _DEG
            self.dT[k] = _dT(self.theta[k]) * _DEG
            T, Q, dT = self.T[k], self.Q[k], self.dT[k]
            self.dQb[k] = dT.T @ Q @ T + T.T @ Q @ dT
        elif kind == "thickness" and ply is not None:
            from anisotropic_section_model.thin_walled.layup_sensitivity import _interface_derivative

            self.dz = _interface_derivative(lam, ply, fixed_surface)

    def polys(self, e6: Array, de6: Array, free=None, dfree=None) -> Tuple[List[Array], List[Array]]:
        """Per ply: ``sigma_wall(n) = Q_bar (e0 + n e1 - f(n))`` coefficients (3, q) and their
        derivative, with ``f`` the ply's free strain in powers of ``n`` (``free``, per ply
        (3, q); ``dfree`` its derivative), if any."""
        c, dc = [], []
        for k, (Qb, dQb) in enumerate(zip(self.Qb, self.dQb)):
            ck = np.column_stack([Qb @ e6[:3], Qb @ e6[3:]])
            dck = np.column_stack([Qb @ de6[:3] + dQb @ e6[:3], Qb @ de6[3:] + dQb @ e6[3:]])
            if free is not None:
                f, df = np.asarray(free[k], dtype=np.float64), np.asarray(dfree[k], dtype=np.float64)
                q = max(2, f.shape[1])
                ck = np.pad(ck, ((0, 0), (0, q - 2))) - np.pad(Qb @ f, ((0, 0), (0, q - f.shape[1])))
                dck = (np.pad(dck, ((0, 0), (0, q - 2)))
                       - np.pad(Qb @ df + dQb @ f, ((0, 0), (0, q - f.shape[1]))))
            c.append(ck)
            dc.append(dck)
        return c, dc

    def cumulative(self, polys: List[Array], dpolys: List[Array]) -> Tuple[List[Array], List[Array]]:
        """``I_k(n) = a_k + int_{n_k}^n c_k`` per ply (coefficients, last axis ``n`` powers
        as ``P.polyint`` on the first axis) and the derivative of each coefficient."""
        z, dz = self.z, self.dz
        out, dout = [], []
        acc, dacc = 0.0, 0.0
        for k, (c, dc) in enumerate(zip(polys, dpolys)):
            Ik = P.polyint(c, lbnd=z[k])
            Ik[0] += acc
            dIk = P.polyint(dc, lbnd=z[k])
            dIk[0] += dacc - P.polyval(z[k], c) * dz[k]
            out.append(Ik)
            dout.append(dIk)
            acc = P.polyval(z[k + 1], Ik)
            dacc = P.polyval(z[k + 1], dIk) + P.polyval(z[k + 1], c) * dz[k + 1]
        return out, dout


def _value(n: float, dn: float, I: Array, dI: Array) -> Tuple[float, float]:
    return float(P.polyval(n, I)), float(P.polyval(n, dI) + P.polyval(n, P.polyder(I)) * dn)


def _through_thickness(lay: _Layup, e, ex, es, exs, ess, de, dex, des, dexs, dess,
                       points_per_ply: int, free=None) -> Tuple[Array, Array, Array, Array]:
    """Ply-axis stresses ``[s11, s22, s33, t23, t13, t12]`` (rows bottom to top), their
    derivative, and the ply index and height of each row, as ``stress_recovery.through_thickness``.

    ``free``, if given, is ``(f, df, f_s, df_s, f_ss, df_ss)``: per ply the free strain's
    coefficients in powers of ``n`` and their ``s`` rates (``through_thickness``'s ``free``,
    ``free_rate_s``, ``free_rate_ss``), each with its derivative."""
    z, dz = lay.z, lay.dz
    nply = len(lay.T)
    f0: Any = None
    df0: Any = None
    fs0: Any = None
    dfs0: Any = None
    fss0: Any = None
    dfss0: Any = None
    if free is not None:
        f0, df0, fs0, dfs0, fss0, dfss0 = free
    (sx, dsx), (sxs, dsxs) = (lay.polys(r, dr) for r, dr in ((ex, dex), (exs, dexs)))
    ss_, dss = lay.polys(es, des, fs0, dfs0)
    sss, dsss = lay.polys(ess, dess, fss0, dfss0)
    q = max(c.shape[1] for c in sx + ss_ + sss)
    sx, dsx, sxs, dsxs, ss_, dss, sss, dsss = ([np.pad(c, ((0, 0), (0, q - c.shape[1]))) for c in cs]
                                               for cs in (sx, dsx, sxs, dsxs, ss_, dss, sss, dsss))
    fx = [sx[k][0] + ss_[k][2] for k in range(nply)]
    dfx = [dsx[k][0] + dss[k][2] for k in range(nply)]
    fs = [sx[k][2] + ss_[k][1] for k in range(nply)]
    dfs = [dsx[k][2] + dss[k][1] for k in range(nply)]
    txn, dtxn = lay.cumulative(fx, dfx)
    tsn, dtsn = lay.cumulative(fs, dfs)
    g = [-(2.0 * sxs[k][2] + sss[k][1]) for k in range(nply)]
    dg = [-(2.0 * dsxs[k][2] + dsss[k][1]) for k in range(nply)]
    G1, dG1 = lay.cumulative(g, dg)
    G2, dG2 = lay.cumulative(G1, dG1)

    rows, drows, plies, heights = [], [], [], []
    for k in range(nply):
        T, dT, Q = lay.T[k], lay.dT[k], lay.Q[k]
        c, s = np.cos(lay.theta[k]), np.sin(lay.theta[k])
        dc, ds = -s * lay.dtheta[k], c * lay.dtheta[k]
        for xi in np.linspace(0.0, 1.0, max(points_per_ply, 2)):
            n = z[k] + xi * (z[k + 1] - z[k])
            dn = dz[k] + xi * (dz[k + 1] - dz[k])
            eps = e[:3] + n * e[3:]
            deps = de[:3] + n * de[3:] + dn * e[3:]
            if f0 is not None:
                fk = np.asarray(f0[k], dtype=np.float64)
                eps = eps - P.polyval(n, fk.T)
                deps = deps - P.polyval(n, np.asarray(df0[k], dtype=np.float64).T) - P.polyval(n, P.polyder(fk, axis=1).T) * dn
            sp = Q @ (T @ eps)
            dsp = Q @ (dT @ eps + T @ deps)
            t_xn, dt_xn = _value(n, dn, txn[k], dtxn[k])
            t_sn, dt_sn = _value(n, dn, tsn[k], dtsn[k])
            s_nn, ds_nn = _value(n, dn, G2[k], dG2[k])
            t_xn, t_sn, s_nn = -t_xn, -t_sn, -s_nn
            dt_xn, dt_sn, ds_nn = -dt_xn, -dt_sn, -ds_nn
            t13 = c * t_xn + s * t_sn
            t23 = -s * t_xn + c * t_sn
            dt13 = dc * t_xn + ds * t_sn + c * dt_xn + s * dt_sn
            dt23 = -ds * t_xn + dc * t_sn - s * dt_xn + c * dt_sn
            rows.append([sp[0], sp[1], s_nn, t23, t13, sp[2]])
            drows.append([dsp[0], dsp[1], ds_nn, dt23, dt13, dsp[2]])
            plies.append(k)
            heights.append(n)
    return np.array(rows), np.array(drows), np.array(plies), np.array(heights)


def wall_point_stress_derivative(laminate: WallLaminate, kept, dkept, s: float, element_span: Tuple[float, float],
                                 hoop: str = "free", points_per_ply: int = 3, ply: Optional[int] = None,
                                 kind: Optional[str] = None, state_field=None,
                                 fixed_surface: str = "mid-plane") -> Tuple[Array, Array, Array, Array]:
    """Ply-axis stresses at one wall point and their derivative for one layup parameter.

    Parameters
    ----------
    laminate : WallLaminate
        The wall's laminate.
    kept, dkept : callable ``s -> (kept strains, their x rate)``
        The kept-strain field along the wall (``stress_recovery.KeptField``) and its
        derivative with respect to the parameter at fixed section forces.
    s, element_span, hoop, points_per_ply
        As ``stress_recovery.wall_point_stress``.
    ply, kind : int and ``"angle"`` / ``"thickness"``, optional
        The parameter when it is a ply of this wall's own laminate (per degree, per metre);
        ``None`` when the laminate itself does not change (only ``dkept`` moves).
    state_field : callable ``s -> state``, optional
        A thermal, moisture or residual state along the wall, as ``wall_point_stress``
        takes it (``kept`` then holds the free beam's strains): the stresses are net of the
        free strains, whose resultants have LCM's ``free_resultant_derivatives`` and whose
        polynomials through the plies are differentiated by ``_free_polys``.
    fixed_surface : {"mid-plane", "top", "bottom"}
        The surface of the laminate that stays in place when the ply thickens, as
        ``LayupParameter.fixed_surface``.

    Returns
    -------
    stress, dstress : ndarray (rows, 6)
        ``[sigma_11, sigma_22, sigma_33, tau_23, tau_13, tau_12]`` at every height (bottom to
        top, ``points_per_ply`` per ply) and the derivative.
    ply, n : ndarray (rows,)
        Ply index and height of each row.
    """
    lay = _Layup(laminate, ply, kind, fixed_surface)
    K = laminate.ABD()
    dK = None
    if kind is not None and ply is not None:
        from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, laminate_derivative

        dK, _ = laminate_derivative(laminate, LayupParameter(0, ply, kind, fixed_surface))
    pts = _s_stencil(s, *element_span)
    V = np.vander(pts - s, 3, increasing=True)
    Ci = np.linalg.inv(V)
    states: List[Any] = [None] * len(pts) if state_field is None else [state_field(si) for si in pts]
    hs: List[Any] = [None] * len(pts)
    dhs: List[Any] = [None] * len(pts)
    frees = None
    if state_field is not None:
        from laminate_constitutive_model.laminate_derivatives import free_resultant_derivatives

        from anisotropic_section_model.thin_walled.hygrothermal import (_ENGINE, state_degree,
                                                                         wall_free_resultants)

        deg = max(state_degree(st) for st in states)
        polys = [_free_polys(laminate, st, ply, kind, deg, fixed_surface) for st in states]
        q = max(c.shape[1] for f, _ in polys for c in f)
        pad = lambda c: np.pad(c, ((0, 0), (0, q - c.shape[1])))  # noqa: E731
        F = np.array([[pad(c) for c in f] for f, _ in polys])
        dF = np.array([[pad(c) for c in df] for _, df in polys])
        cF, cdF = np.tensordot(Ci, F, axes=(1, 0)), np.tensordot(Ci, dF, axes=(1, 0))
        frees = (list(cF[0]), list(cdF[0]), list(cF[1]), list(cdF[1]), list(2.0 * cF[2]), list(2.0 * cdF[2]))
        for i, st in enumerate(states):
            hs[i] = wall_free_resultants(laminate, st)
            dhs[i] = np.zeros(6)
            if kind is not None and ply is not None and not st.is_null:
                d_angle, d_thick = free_resultant_derivatives(laminate.laminate, st, fixed_surface, engine=_ENGINE)
                dhs[i] = np.asarray((d_angle if kind == "angle" else d_thick)[ply], dtype=np.float64)
    e_, de_, ex_, dex_ = [], [], [], []
    for si, h, dh in zip(pts, hs, dhs):
        k0, k1 = kept(si)
        dk0, dk1 = dkept(si)
        a, da = _mid_surface(K, dK, np.asarray(k0, dtype=np.float64), np.asarray(dk0, dtype=np.float64), hoop,
                             h, dh)
        b, db = _mid_surface(K, dK, np.asarray(k1, dtype=np.float64), np.asarray(dk1, dtype=np.float64), hoop)
        e_.append(a)
        de_.append(da)
        ex_.append(b)
        dex_.append(db)
    c_e, dc_e = Ci @ np.array(e_), Ci @ np.array(de_)
    c_x, dc_x = Ci @ np.array(ex_), Ci @ np.array(dex_)
    return _through_thickness(lay, c_e[0], c_x[0], c_e[1], c_x[1], 2.0 * c_e[2],
                              dc_e[0], dc_x[0], dc_e[1], dc_x[1], 2.0 * dc_e[2], points_per_ply, frees)
