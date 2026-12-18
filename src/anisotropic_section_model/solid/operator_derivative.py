# anisotropic_section_model/solid/operator_derivative.py
"""The derivative of a 2D-meshed section's operator for one layup parameter (G0, parity B3).

Every output of ``SolidSectionAnalysis`` is built from one operator: the quadrature points
(``section_analysis._Point``: weight, ``Z``, ``B``, ``N_x``, ``C``) and the matrices
assembled from them. A straight, curved, twisted or tapered section differs only in how
the points are built (``_curved``, ``_taper_point``, ``_taper_rates``), so the derivative of
every output starts from the derivative of the points, taken here once for every geometry,
and goes through the solves by their tangents (``layup_sensitivity``).

A parameter changes a point in two ways (R8):

* the material stiffness ``C0`` of the elements it tags turns (an angle or a tilt): ``dC0``;
* the mesh nodes move at the velocity ``V`` (a thickness), so the point moves by ``N V``,
  its Jacobian ``J = dN_nat X`` by ``dJ = dN_nat V``, the plain weight by
  ``w tr(J^-1 dJ)`` and the in-plane gradients ``G = J^-1 dN_nat`` by ``-J^-1 dJ G``.

The rest is the chain rule through the point builders, exactly, with no differences:

* **Curved and twisted** (``_curved``). With ``sqrt(g) = 1 - y k3 + z k2`` and the frame's
  turning ``R_k`` (linear in ``y``, ``z`` and the gradients), ``Z / sqrt(g)``,
  ``B + R_k / sqrt(g)``, ``N_x / sqrt(g)`` and the weight ``w sqrt(g)`` follow by the
  quotient rule, with ``d sqrt(g) = -dy k3 + dz k2``.
* **Tapered** (``_taper_point``). The rate ``r' = N R'`` of the point (``R'`` the nodes'
  ``taper_rates``) is held unless the mesh gives its own span rate of the velocity
  (``velocity_rates``); the drift ``r' . grad`` follows ``G``; the fibre tilt ``Tb`` is the
  smallest rotation taking ``e_x`` to ``(1, a)``, ``a = r' / sqrt(g)``. Written as
  ``R = I + K + K^2 / (1 + c)`` with ``K`` the cross-product matrix of ``e_x x t`` and
  ``c = t_x`` (``t`` the unit fibre) it is rational in ``t``, so ``dR = dK + (dK K + K dK) /
  (1 + c) - K^2 dc / (1 + c)^2``, and ``dC = dTb C0 Tb^T + Tb C0 dTb^T + Tb dC0 Tb^T``.
  The operators' own rates along the beam (``_taper_rates``) are differentiated the same way.

The solves are written once on value-derivative pairs (``Dual``): ``S_k[X] = S X - N1 X Tk
- N2 X Tk^2`` has the tangent ``S_k[dX] = db - dS X + dN1 X Tk + dN2 X Tk^2`` on the held
factorisation, ``Tk`` (the forces' rate map) being independent of the layup. The warping
constraint ``D^T g = 0``, ``D = T^T M modes``, is one span at every station, so it moves with
the nodes, and so does its rate along a tapered beam (``constraint_rate``).

Public API
----------
PointRate, point_rates, matrices_rate, constraint_rate.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import numpy.typing as npt

from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

from anisotropic_section_model.solid.elements import quadrature, shape
from anisotropic_section_model.solid.material import _PAIRS
from anisotropic_section_model.solid.section_analysis import (_XX, _XY, _XZ, _frame_turning, _gradient_rows,
                                                               _operators)

__all__ = ["PointRate", "point_rates", "matrices_rate", "constraint_rate"]


class PointRate:
    """The derivative of one quadrature point's data for one parameter.

    ``dw``, ``dy``, ``dz`` (the weight, with the metric of a curved beam, and the position),
    ``dZ``, ``dB``, ``dNx`` (the strain operators the station solves with: ``B`` after a
    taper's drift) and ``dC`` (the stiffness, after a taper's tilt). ``dB``, ``dZ`` and
    ``dNx`` are ``None`` when the point does not move; ``dC`` is ``None`` when its stiffness
    does not change. On a tapered section ``dB0`` and ``dC0`` are ``B`` before the drift and
    ``C`` before the tilt, ``dCd`` the tilted loss stiffness, ``dTb`` the fibre tilt's
    bond matrix, ``dG`` the shape functions' gradients (``p.dN``; None when the point does not
    move), and ``taper`` holds the
    derivatives of ``_taper_rates``: ``(dZ_x, dB_x, dNx_x, dw_x)``.
    """

    __slots__ = ("dw", "dy", "dz", "dZ", "dB", "dNx", "dC", "dB0", "dC0", "dCd", "dTb", "dG", "taper")

    def __init__(self, dw=0.0, dy=0.0, dz=0.0, dZ=None, dB=None, dC=None, dNx=None):
        self.dw, self.dy, self.dz, self.dZ, self.dB, self.dC = dw, dy, dz, dZ, dB, dC
        self.dNx = dNx
        self.dB0 = dB
        self.dC0 = dC
        self.dCd = None
        self.dTb = None
        self.dG = None
        self.taper = None

    @property
    def moves(self) -> bool:
        return self.dB is not None

    @property
    def changes(self) -> bool:
        """Whether anything of the point changes."""
        return self.moves or self.dC is not None or self.dCd is not None or self.taper is not None


STILL = PointRate()


def _skew(v: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    return np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])


def _bond_pair(R: np.ndarray, dR: np.ndarray) -> np.ndarray:
    """``T(R, dR) + T(dR, R)``: the derivative of ``bond_matrix`` along ``dR``."""
    T = np.zeros((6, 6))
    for I, (i, j) in enumerate(_PAIRS):
        for J, (k, m) in enumerate(_PAIRS):
            v = R[i, k] * dR[j, m] + dR[i, k] * R[j, m]
            if k != m:
                v += R[i, m] * dR[j, k] + dR[i, m] * R[j, k]
            T[I, J] = v
    return T



def bond_pair(R: npt.NDArray[np.float64], dR: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The derivative of ``bond_matrix_3d(R)`` along ``dR`` (it is bilinear in ``R``)."""
    return _bond_pair(R, dR)


def tilt_rotation(a: npt.NDArray[np.float64], da: Optional[npt.NDArray[np.float64]] = None):
    """The smallest rotation ``R`` taking ``e_x`` to the fibre ``(1, a_y, a_z)`` and, with
    ``da``, its derivative along ``da`` (module docstring)."""
    t0 = np.array([1.0, a[0], a[1]])
    n = float(np.linalg.norm(t0))
    t = t0 / n
    K = _skew(np.array([0.0, -t[2], t[1]]))
    c = t[0]
    R = np.eye(3) + K + K @ K / (1.0 + c)
    if da is None:
        return R, None
    dt0 = np.array([0.0, da[0], da[1]])
    dt = (dt0 - t * (t @ dt0)) / n
    dK = _skew(np.array([0.0, -dt[2], dt[1]]))
    dc = dt[0]
    dR = dK + (dK @ K + K @ dK) / (1.0 + c) - K @ K * dc / (1.0 + c) ** 2
    return R, dR


def _tilted_rate(C0, dC0, Tb, dTb):
    """``d (Tb C0 Tb^T)`` for ``C0`` changing by ``dC0`` (or None) and ``Tb`` by ``dTb`` (or None)."""
    out = np.zeros((6, 6), dtype=np.result_type(C0, float))
    if dTb is not None:
        out = out + dTb @ C0 @ Tb.T + Tb @ C0 @ dTb.T
    if dC0 is not None:
        out = out + Tb @ dC0 @ Tb.T
    return 0.5 * (out + out.T)


def point_rates(an, dC: Dict[int, npt.NDArray[np.float64]], V: Optional[npt.NDArray[np.float64]],
                dCd: Optional[Dict[int, npt.NDArray[np.float64]]] = None,
                velocity_rates: Optional[npt.NDArray[np.float64]] = None) -> List[PointRate]:
    """``PointRate`` of every point of ``an._points``, on any geometry.

    ``dC`` maps element -> the derivative of its material stiffness in section axes (before
    a taper's tilt), ``V`` (n_nodes, 2) is the node velocity (``None`` for an angle or a
    tilt) and ``dCd`` the derivative of the elements' loss stiffness. ``velocity_rates``
    (n_nodes, 2) is the velocity's own rate along a tapered beam (``d taper_rates``); held
    (zero) when ``None``.
    """
    if getattr(an, "has_material_rates", False):
        raise NotImplementedError("layup derivatives of a section whose material changes along the beam "
                                  "(angle_rates, stiffness_rates) are not built yet (R18 section 3.8)")
    mesh = an.mesh
    dCd = dCd or {}
    k = getattr(an, "_rates", None)
    taper = getattr(an, "taper_rates", None)
    out: List[PointRate] = []
    points = iter(an._points)
    for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        X = mesh.nodes[conn]
        Ve = None if V is None else V[conn]
        moving = Ve is not None and bool(np.any(Ve))
        dRe = None if (velocity_rates is None or taper is None) else velocity_rates[conn]
        if dRe is not None and not np.any(dRe):
            dRe = None
        for xi, _ in zip(*quadrature(kind)):
            p = next(points)
            if p.element != e:
                raise RuntimeError("the quadrature points are not in element order")
            dC0, dCd0 = dC.get(e), dCd.get(e)
            if not moving and dC0 is None and dCd0 is None and dRe is None:
                out.append(STILL)
                continue
            out.append(_point_rate(p, kind, xi, X, Ve if moving else None, dC0, dCd0, k,
                                   None if taper is None else taper[conn], dRe))
    return out


def _point_rate(p, kind, xi, X, Ve, dC0, dCd0, k, rates_el, dRe) -> PointRate:
    q = PointRate(dC=dC0)
    q.dC0 = dC0
    N = p.N
    dN = p.dN
    moves = Ve is not None
    if moves:
        _, dNn = shape(kind, *xi)
        J, dJ = dNn @ X, dNn @ Ve
        JidJ = np.linalg.solve(J, dJ)
        dG = -JidJ @ dN
        dqw = p.q_weight * float(np.trace(JidJ))
        dy, dz = (float(v) for v in N @ Ve)
        Zp, Bp, Nxp = _operators(p.y, p.z, N, dN)
        dZp = _operators(dy, dz, N, dG)[0] - _operators(0.0, 0.0, N, dG)[0]
        dBp = _operators(0.0, 0.0, N, dG)[1]
        q.dG = dG
    else:
        dG = np.zeros_like(dN)
        dqw, dy, dz = 0.0, 0.0, 0.0
    q.dy, q.dz = dy, dz

    # curved and twisted: the metric and the frame's turning
    sg, dsg = 1.0, 0.0
    dRk = None
    if k is not None:
        k1, k2, k3 = k
        sg = p.sqrt_g
        dsg = -dy * k3 + dz * k2
        if moves:
            dRk = _frame_turning(p.y, p.z, N, dG, k, twist_only=True)
            dRk = dRk + k1 * _gradient_rows(N.size, dz * dN[0] - dy * dN[1])
    q.dw = dqw * sg + p.q_weight * dsg
    if moves:
        if k is None:
            q.dZ, q.dB0, q.dNx = dZp, dBp, np.zeros_like(Nxp)
        else:
            assert p.Rk is not None and dRk is not None
            q.dZ = dZp / sg - Zp * dsg / sg ** 2
            q.dB0 = dBp + dRk / sg - p.Rk * dsg / sg ** 2
            q.dNx = -Nxp * dsg / sg ** 2
        q.dB = q.dB0

    if rates_el is None:
        if dCd0 is not None:
            q.dCd = dCd0
        return q

    # tapered: the drift, the fibre tilt and the operators' rates along the beam
    rate = p.rate
    drate = np.zeros(2) if dRe is None else N @ dRe
    dGt = np.array([[dG[j] @ rates_el[:, i] + (0.0 if dRe is None else dN[j] @ dRe[:, i]) for j in range(2)]
                    for i in range(2)])
    a = rate / sg
    da = drate / sg - rate * dsg / sg ** 2
    R, dR = tilt_rotation(a, da)
    Tb, dTb = bond_matrix_3d(R), bond_pair(R, dR)
    if p.Tb is None:            # a straight fibre: ``C`` is untilted, ``Tb`` the identity
        Tb = np.eye(6)
    q.dTb = dTb
    C0 = p.C0
    q.dC = _tilted_rate(C0, dC0, Tb, dTb) if (dC0 is not None or np.any(dTb)) else None
    if p.Cd is not None:
        Cd0 = _untilted_loss(p)
        q.dCd = _tilted_rate(Cd0, dCd0, Tb, dTb) if (dCd0 is not None or np.any(dTb)) else None
    drift_rate = drate[0] * dN[0] + drate[1] * dN[1] + rate[0] * dG[0] + rate[1] * dG[1]
    drift = rate[0] * dN[0] + rate[1] * dN[1]
    Rt = _gradient_rows(N.size, drift)
    dRt = _gradient_rows(N.size, drift_rate)
    if moves or dRe is not None:
        dB0 = q.dB0 if q.dB0 is not None else np.zeros_like(p.B)
        q.dB = dB0 - dRt / sg + Rt * dsg / sg ** 2
        if q.dB0 is None:
            q.dB0 = np.zeros_like(p.B)
        if q.dZ is None:
            q.dZ = np.zeros_like(p.Z)
            q.dNx = np.zeros_like(p.Nx)
        q.taper = _taper_rates_rate(p, q, dG, dGt, drate, dqw, dsg, dRk)
    return q


def _untilted_loss(p):
    """The loss stiffness of ``p`` before the fibre tilt (``Tb^-1 Cd Tb^-T``)."""
    if p.Tb is None:
        return p.Cd
    Ti = np.linalg.inv(p.Tb)
    return Ti @ p.Cd @ Ti.T


def _taper_rates_rate(p, q: PointRate, dG, dGt, drate, dqw, dsg, dRk):
    """``d _taper_rates(p)``: ``(dZ_x, dB_x, dNx_x, dw_x)`` (module docstring)."""
    dN = p.dN
    Gt = p.G
    yp, zp = float(p.rate[0]), float(p.rate[1])
    dyp, dzp = float(drate[0]), float(drate[1])
    dZp_x = np.zeros((6, 6))
    dZp_x[_XX, 1:3] = (dzp, -dyp)
    dZp_x[_XZ, 5] = dyp
    dZp_x[_XY, 5] = -dzp
    dN_x = -(Gt.T @ dN)
    ddN_x = -(dGt.T @ dN + Gt.T @ dG)
    dBp_x = _operators(0.0, 0.0, p.N, ddN_x)[1]
    area_x = float(np.trace(Gt))
    darea_x = float(np.trace(dGt))
    if p.k is None:
        dw_x = q.dw * area_x + p.weight * darea_x
        return dZp_x, dBp_x, np.zeros_like(p.Nx), dw_x
    k1, k2, k3 = p.k
    sg = p.sqrt_g
    sg_x = zp * k2 - yp * k3
    dsg_x = dzp * k2 - dyp * k3
    Zp, _, Nxp = _operators(p.y, p.z, p.N, dN)
    Zp_x = np.zeros((6, 6))
    Zp_x[_XX, 1:3] = (zp, -yp)
    Zp_x[_XZ, 5] = yp
    Zp_x[_XY, 5] = -zp
    dZp = _operators(q.dy, q.dz, p.N, dG)[0] - _operators(0.0, 0.0, p.N, dG)[0]
    R_x = _frame_turning(p.y, p.z, p.N, dN_x, p.k, twist_only=True)
    R_x = R_x + k1 * _gradient_rows(p.N.size, zp * dN[0] - yp * dN[1])
    dR_x = _frame_turning(p.y, p.z, p.N, ddN_x, p.k, twist_only=True)
    dR_x = dR_x + k1 * _gradient_rows(p.N.size, q.dz * dN_x[0] - q.dy * dN_x[1])
    dR_x = dR_x + k1 * _gradient_rows(p.N.size, dzp * dN[0] + zp * dG[0] - dyp * dN[1] - yp * dG[1])
    Rk = p.Rk
    dRk = np.zeros_like(Rk) if dRk is None else dRk
    dZ_x = dZp_x / sg - Zp_x * dsg / sg ** 2 - (dZp * sg_x + Zp * dsg_x) / sg ** 2 + 2.0 * Zp * sg_x * dsg / sg ** 3
    dB_x = (dBp_x + dR_x / sg - R_x * dsg / sg ** 2 - (dRk * sg_x + Rk * dsg_x) / sg ** 2
            + 2.0 * Rk * sg_x * dsg / sg ** 3)
    dNx_x = -Nxp * (dsg_x / sg ** 2 - 2.0 * sg_x * dsg / sg ** 3)
    dw_x = dqw * (area_x * sg + sg_x) + p.q_weight * (darea_x * sg + area_x * dsg + dsg_x)
    return dZ_x, dB_x, dNx_x, dw_x


# ---------------------------------------------------------------------- assembly
def _form(w, X, C, Y, dw, dX, dC, dY):
    """``d (w X^T C Y)`` for ``w``, ``X``, ``C``, ``Y`` changing by ``dw``, ``dX``, ``dC``, ``dY``
    (each may be 0 or None)."""
    out = dw * (X.T @ C @ Y) if dw else 0.0
    if dX is not None:
        out = out + w * dX.T @ C @ Y
    if dC is not None:
        out = out + w * X.T @ dC @ Y
    if dY is not None:
        out = out + w * X.T @ C @ dY
    return out


#: matrices of ``_matrices`` (``"main"``) and of ``_taper_matrices`` (``"taper"``): their shape
#: kind (``"nn"`` warping x warping, ``"n6"`` warping x strains, ``"66"``)
_KEYS = {"E": "nn", "Cx": "nn", "R": "n6", "L": "n6", "A": "66", "Mx": "nn"}
_TAPER_KEYS = {"E0": "nn", "Cx0": "nn", "E_x": "nn", "Cx_x": "nn", "Mx_x": "nn", "R0": "n6", "R_x": "n6",
               "L_x": "n6", "A_x": "66"}


def _point_forms(an, p, q: Optional[PointRate], taper: bool, derivative: bool, untilted: bool = False):
    """Each matrix's contribution at ``p`` (``derivative=False``) or its derivative for ``q``."""
    from anisotropic_section_model.solid.section_analysis import _taper_rates

    def f(w, X, C, Y, dw=0.0, dX=None, dC=None, dY=None):
        if not derivative:
            return w * X.T @ C @ Y
        return _form(w, X, C, Y, dw, dX, dC, dY)

    w, Z, B, Nx, C = p.weight, p.Z, p.B, p.Nx, p.C
    dw = q.dw if q is not None else 0.0
    dZ, dB, dNx, dC = (q.dZ, q.dB, q.dNx, q.dC) if q is not None else (None,) * 4
    out = {"E": f(w, B, C, B, dw, dB, dC, dB), "Cx": f(w, B, C, Nx, dw, dB, dC, dNx),
           "R": f(w, B, C, Z, dw, dB, dC, dZ), "L": f(w, Nx, C, Z, dw, dNx, dC, dZ),
           "A": f(w, Z, C, Z, dw, dZ, dC, dZ), "Mx": f(w, Nx, C, Nx, dw, dNx, dC, dNx)}
    if not taper:
        return out
    Z_x, B_x, Nx_x, w_x = _taper_rates(p)
    if q is not None and q.taper is not None:
        dZ_x, dB_x, dNx_x, dw_x = q.taper
    else:
        dZ_x = dB_x = dNx_x = None
        dw_x = 0.0
    B0 = p.B0
    dB0 = q.dB0 if q is not None else None
    Ct = p.C0 if untilted else C
    dCt = (q.dC0 if untilted else dC) if q is not None else None
    out["E0"] = f(w, B0, Ct, B0, dw, dB0, dCt, dB0)
    out["Cx0"] = f(w, B0, Ct, Nx, dw, dB0, dCt, dNx)
    out["R0"] = f(w, B0, Ct, Z, dw, dB0, dCt, dZ)
    # the rates: products with one rate factor, each differentiated by the product rule
    out["E_x"] = (f(w_x, B0, Ct, B0, dw_x, dB0, dCt, dB0) + f(w, B_x, Ct, B0, dw, dB_x, dCt, dB0)
                  + f(w, B0, Ct, B_x, dw, dB0, dCt, dB_x))
    out["Cx_x"] = (f(w_x, B0, Ct, Nx, dw_x, dB0, dCt, dNx) + f(w, B_x, Ct, Nx, dw, dB_x, dCt, dNx)
                   + f(w, B0, Ct, Nx_x, dw, dB0, dCt, dNx_x))
    out["Mx_x"] = (f(w_x, Nx, Ct, Nx, dw_x, dNx, dCt, dNx) + f(w, Nx_x, Ct, Nx, dw, dNx_x, dCt, dNx)
                   + f(w, Nx, Ct, Nx_x, dw, dNx, dCt, dNx_x))
    out["R_x"] = (f(w_x, B0, Ct, Z, dw_x, dB0, dCt, dZ) + f(w, B_x, Ct, Z, dw, dB_x, dCt, dZ)
                  + f(w, B0, Ct, Z_x, dw, dB0, dCt, dZ_x))
    out["L_x"] = (f(w_x, Nx, Ct, Z, dw_x, dNx, dCt, dZ) + f(w, Nx, Ct, Z_x, dw, dNx, dCt, dZ_x)
                  + f(w, Nx_x, Ct, Z, dw, dNx_x, dCt, dZ))
    out["A_x"] = (f(w_x, Z, Ct, Z, dw_x, dZ, dCt, dZ) + f(w, Z_x, Ct, Z, dw, dZ_x, dCt, dZ)
                  + f(w, Z, Ct, Z_x, dw, dZ, dCt, dZ_x))
    return out


def _full(an, rates: Optional[List[PointRate]], taper: bool, untilted: bool = False):
    """The matrices (``rates=None``) or their derivatives, before the tie reduction."""
    import scipy.sparse as sp

    keys = dict(_KEYS, **(_TAPER_KEYS if taper else {}))
    nf = an.n_full
    rows, cols = [], []
    vals: Dict[str, list] = {k: [] for k, s in keys.items() if s == "nn"}
    dense = {k: np.zeros((nf, 6) if s == "n6" else (6, 6), dtype=an._dtype) for k, s in keys.items() if s != "nn"}
    for i, p in enumerate(an._points):
        q = None
        if rates is not None:
            q = rates[i]
            if not q.changes:
                continue
        blk = _point_forms(an, p, q, taper, rates is not None, untilted)
        d = p.dofs
        rr, cc = np.meshgrid(d, d, indexing="ij")
        rows.append(rr.ravel())
        cols.append(cc.ravel())
        for k, s in keys.items():
            v = blk[k]
            if s == "nn":
                vals[k].append(np.broadcast_to(v, (d.size, d.size)).ravel())
            elif s == "n6":
                dense[k][d] += v
            else:
                dense[k] += v
    out: Dict[str, object] = dict(dense)
    r = np.concatenate(rows) if rows else np.zeros(0, dtype=np.int64)
    c = np.concatenate(cols) if cols else np.zeros(0, dtype=np.int64)
    for k in vals:
        v = np.concatenate(vals[k]) if vals[k] else np.zeros(0)
        out[k] = sp.csr_matrix((v, (r, c)), shape=(nf, nf))
    return out


def matrices_rate(an, rates: List[PointRate], dT=None, untilted: bool = False) -> Dict[str, object]:
    """Derivatives of the tie-reduced matrices of ``_matrices`` (``E``, ``Cx``, ``R``, ``L``,
    ``A``, ``Mx``) and, on a tapered section, of ``_taper_matrices`` (with ``untilted`` as
    there), for the point rates ``rates`` and the tie matrix's rate ``dT`` (``None`` when it
    does not change). The warping constraint is held: it fixes only the gauge of the warping."""
    import scipy.sparse as sp

    taper = getattr(an, "taper_rates", None) is not None
    d = _full(an, rates, taper, untilted)
    T = an.T
    out: Dict[str, object] = {}
    f = _full(an, None, taper, untilted) if dT is not None else None
    for k, v in d.items():
        if sp.issparse(v):
            red = T.T @ v @ T
            if f is not None:
                red = red + dT.T @ f[k] @ T + T.T @ f[k] @ dT
            out[k] = sp.csr_matrix(red)
        elif v.shape[0] == an.n_full:
            red = T.T @ v
            if f is not None:
                red = red + dT.T @ f[k]
            out[k] = np.asarray(red)
        else:
            out[k] = v
    return out


# ---------------------------------------------------------------------- solve tangents
class Dual:
    """A value with its derivative for one parameter: ``(v, d)``. Products follow the product
    rule, so a solve written once on ``Dual`` gives the value and its tangent together."""

    __slots__ = ("v", "d")

    def __init__(self, v, d=None):
        self.v = v
        self.d = d

    @staticmethod
    def _parts(o):
        return (o.v, o.d) if isinstance(o, Dual) else (o, None)

    def __add__(self, o):
        v, d = self._parts(o)
        return Dual(self.v + v, _sum(self.d, d))

    __radd__ = __add__

    def __sub__(self, o):
        v, d = self._parts(o)
        return Dual(self.v - v, _sum(self.d, None if d is None else -d))

    def __neg__(self):
        return Dual(-self.v, None if self.d is None else -self.d)

    def __mul__(self, s: float):
        return Dual(s * self.v, None if self.d is None else s * self.d)

    __rmul__ = __mul__

    def __matmul__(self, o):
        v, d = self._parts(o)
        out = None
        if self.d is not None:
            out = self.d @ v
        if d is not None:
            out = _sum(out, self.v @ d)
        return Dual(self.v @ v, out)

    def __rmatmul__(self, o):          # a constant on the left
        return Dual(o @ self.v, None if self.d is None else o @ self.d)


def _sum(a, b):
    if a is None:
        return b
    if b is None:
        return a
    return a + b


def _dual_blocks(fn, *args):
    """``fn`` (linear in its arguments) of ``Dual`` arguments: ``Dual(fn(values), fn(derivatives))``,
    a missing derivative taken as zero."""
    vals = [a.v if isinstance(a, Dual) else a for a in args]
    if not any(isinstance(a, Dual) and a.d is not None for a in args):
        return Dual(fn(*vals))
    ders = [(a.d if a.d is not None else _zero_like(a.v)) if isinstance(a, Dual) else _zero_like(a) for a in args]
    return Dual(fn(*vals), fn(*ders))


def _zero_like(a):
    import scipy.sparse as sp

    if sp.issparse(a):
        return sp.csr_matrix(a.shape)
    return np.zeros_like(np.asarray(a))


class _DualRateSolver:
    """``Y = Sk^-1 b`` with ``Sk[Y] = S Y - N1 Y Tk - N2 Y Tk^2`` and its tangent
    ``dY = Sk^-1 (db - dSk[Y])``, on one held factorization (``_RateSolver``)."""

    def __init__(self, S: Dual, N1: Dual, N2: Dual, Tk):
        from anisotropic_section_model.solid.section_analysis import _RateSolver

        self.S, self.N1, self.N2, self.Tk = S, N1, N2, Tk
        self._solve = _RateSolver(S.v, N1.v, N2.v, Tk).solve

    def apply_rate(self, Y):
        """``dSk[Y]``."""
        out = None
        Tk = self.Tk
        if self.S.d is not None:
            out = _sum(out, self.S.d @ Y)
        if self.N1.d is not None:
            out = _sum(out, -(self.N1.d @ Y @ Tk))
        if self.N2.d is not None:
            out = _sum(out, -(self.N2.d @ Y @ Tk @ Tk))
        return out

    def __call__(self, b: Dual) -> Dual:
        b = b if isinstance(b, Dual) else Dual(b)
        Y = self._solve(b.v)
        r = self.apply_rate(Y)
        db = b.d
        if r is not None:
            db = -r if db is None else db - r
        return Dual(Y, None if db is None else self._solve(db))


def _ops(nd: int, nD: int):
    import scipy.sparse as sp

    csr = sp.csr_matrix

    def saddle(E, R, A, Dd):
        return sp.bmat([[csr(E), csr(R), csr(Dd)], [csr(R.T), csr(A), None], [csr(Dd.T), None, None]], format="csr")

    def first(Cx, L):
        return sp.bmat([[csr(-(Cx - Cx.T)), csr(L), None], [csr(-L.T), None, None],
                        [None, None, csr((nD, nD))]], format="csr")

    def second(Mx):
        return sp.bmat([[csr(Mx), None], [None, csr((6 + nD, 6 + nD))]], format="csr")

    def by_parts(Cx_x, L_x):
        return sp.bmat([[csr(-Cx_x.T), csr(-L_x), None], [None, csr((6, 6)), None],
                        [None, None, csr((nD, nD))]], format="csr")

    return saddle, first, second, by_parts


def _dual(m, dm, k):
    return Dual(m[k], dm.get(k) if dm is not None else None)


def curved_solution_rate(an, D, dm, dD_modes=None) -> Tuple[Dual, Dual, Dual, Dual]:
    """``(G, P, W1, P1)`` of ``_curved_solution`` with their tangents for the matrix rates ``dm``
    and the constraint's rate ``dD_modes`` (``constraint_rate``)."""
    from anisotropic_section_model.solid.section_analysis import _rate_map

    m = an._matrices
    nd, nD = an.n_dof, D.shape[1]
    saddle, first, second, _ = _ops(nd, nD)
    E, R, A, Cx, L, Mx = (_dual(m, dm, k) for k in ("E", "R", "A", "Cx", "L", "Mx"))
    S = _dual_blocks(saddle, E, R, A, _gauge(m["D_modes"], dD_modes, D))
    N1 = _dual_blocks(first, Cx, L)
    N2 = _dual_blocks(second, Mx)
    Tk = _rate_map(an._rates)
    J = np.zeros((nd + 6 + nD, 6))
    J[nd:nd + 6] = np.eye(6)
    X = _DualRateSolver(S, N1, N2, Tk)(Dual(J))
    G, P = _rows(X, 0, nd), _rows(X, nd, nd + 6)
    return G, P, G @ Tk, P @ Tk


def _gauge(D_modes, dD_modes, D) -> Dual:
    """The constraint ``D = D_modes Rm`` with ``Rm`` held (the constraint is its span) and its rate."""
    if dD_modes is None:
        return Dual(D)
    Rm = np.linalg.lstsq(D_modes, D, rcond=None)[0]
    return Dual(D, dD_modes @ Rm)


def _rows(X: Dual, a: int, b: int) -> Dual:
    return Dual(X.v[a:b], None if X.d is None else X.d[a:b])


def tapered_solution_rate(an, D, dm, dD_modes=None, dD_modes_x=None) -> Tuple[Dual, Dual, Dual, Dual]:
    """``(G, P, W1, P1)`` of ``_tapered_solution`` with their tangents (``dm`` from
    ``matrices_rate``, which holds the warping constraint and its rate)."""
    from anisotropic_section_model.solid.section_analysis import _rate_map

    m, t = an._matrices, an._taper_matrices()
    nd, nD = an.n_dof, D.shape[1]
    saddle, first, second, by_parts = _ops(nd, nD)
    Rm = np.linalg.lstsq(m["D_modes"], D, rcond=None)[0]
    D = Dual(D, None if dD_modes is None else dD_modes @ Rm)
    D_x = Dual(t["D_modes_x"] @ Rm, None if dD_modes_x is None else dD_modes_x @ Rm)
    E, R, A, Cx, L, Mx = (_dual(m, dm, k) for k in ("E", "R", "A", "Cx", "L", "Mx"))
    E0, Cx0, E_x, Cx_x, Mx_x, R0, R_x, L_x, A_x = (_dual(t, dm, k) for k in _TAPER_KEYS)
    Tk = _rate_map(an._rates)
    Tk2 = Tk @ Tk
    J = Dual(np.zeros((nd + 6 + nD, 6)))
    J.v[nd:nd + 6] = np.eye(6)
    S0 = _dual_blocks(saddle, E0, R0, A, D)
    N10 = _dual_blocks(first, Cx0, L)
    N2 = _dual_blocks(second, Mx)
    inv0 = _DualRateSolver(S0, N10, N2, Tk)
    X0 = inv0(J)
    S_x = _dual_blocks(saddle, E_x, R_x, A_x, D_x)
    N1_x, N2_x = _dual_blocks(first, Cx_x, L_x), _dual_blocks(second, Mx_x)
    Xx = inv0(-(S_x @ X0) + N1_x @ X0 @ Tk + N2_x @ X0 @ Tk2)
    S = _dual_blocks(saddle, E, R, A, D)
    N1 = _dual_blocks(first, Cx, L)
    K0 = _dual_blocks(by_parts, Cx_x, L_x)
    K1 = _dual_blocks(second, Mx_x)
    X = _DualRateSolver(S + K0, N1 + K1, N2, Tk)(J + N1 @ Xx + 2.0 * (N2 @ Xx @ Tk))
    G, P = _rows(X, 0, nd), _rows(X, nd, nd + 6)
    return G, P, G @ Tk + _rows(Xx, 0, nd), P @ Tk + _rows(Xx, nd, nd + 6)


def taper_jets_rate(an, rates_of) -> Dict[str, Tuple[Dual, Dual, Dual]]:
    """``_taper_jets`` with their derivatives: the same five-point stencil applied to the
    derivatives of the moved sections' matrices. ``rates_of(analysis, x)`` gives the point
    rates of the section moved to ``x`` (its own points)."""
    from dataclasses import replace

    import scipy.sparse as sp

    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    jets = an._taper_jets()
    V = an.taper_rates
    Acc = an.taper_accelerations if an.taper_accelerations is not None else np.zeros_like(V)
    size = float(np.ptp(an.mesh.nodes, axis=0).max())
    speed = max(float(np.abs(V).max()), float(np.sqrt(np.abs(Acc).max() * size)))
    h = an._JET_STEP * size / speed
    der: Dict[int, Dict[str, Any]] = {}
    for k in (-2, -1, 0, 1, 2):
        x = k * h
        if k == 0:
            a = an
        else:
            moved = replace(an.mesh, nodes=an.mesh.nodes + x * V + 0.5 * x * x * Acc)
            a = SolidSectionAnalysis(moved, initial_curvature=an.initial_curvature, taper_rates=V + x * Acc)
            a._dtype = an._dtype                        # complex moduli: the loss twin's stations
        rates, dT, Vx = rates_of(a, x)
        dm = _main_rate(a, rates, dT)
        dm["D_modes"] = constraint_rate(a, rates, Vx, dT)[0]
        der[k] = {key: (sp.csr_matrix(dm[key]) if sp.issparse(dm[key]) else np.asarray(dm[key]))
                  for key in ("E", "Cx", "Mx", "R", "L", "A", "D_modes")}
    out: Dict[str, Tuple[Dual, Dual, Dual]] = {}
    for key in an._JET_KEYS:
        v0, v1, v2 = jets[key]
        f = {k: der[k][key] for k in der}
        d1 = (f[-2] - 8.0 * f[-1] + 8.0 * f[1] - f[2]) / (12.0 * h)
        d2 = (-f[-2] + 16.0 * f[-1] - 30.0 * f[0] + 16.0 * f[1] - f[2]) / (12.0 * h * h)
        out[key] = (Dual(v0, f[0]), Dual(v1, d1), Dual(v2, d2))
    return out


def _main_rate(an, rates, dT):
    """``matrices_rate`` of the main matrices only (no taper rates)."""
    import scipy.sparse as sp

    d = _full(an, rates, False)
    T = an.T
    f = _full(an, None, False) if dT is not None else None
    out: Dict[str, object] = {}
    for k, v in d.items():
        if sp.issparse(v):
            red = T.T @ v @ T
            if f is not None:
                red = red + dT.T @ f[k] @ T + T.T @ f[k] @ dT
            out[k] = sp.csr_matrix(red)
        elif v.shape[0] == an.n_full:
            out[k] = np.asarray(T.T @ v + (dT.T @ f[k] if f is not None else 0.0))
        else:
            out[k] = v
    return out


def tapered_solution_2_rate(an, D, jets) -> Tuple[Dual, Dual, Dual, Dual]:
    """``(G, P, W1, P1)`` of ``_tapered_solution_2`` with their tangents, from
    ``taper_jets_rate``. The same sequence of solves as there, on ``Dual``."""
    from anisotropic_section_model.solid.section_analysis import _rate_map

    nd, nD = an.n_dof, D.shape[1]
    saddle0, first, second, by_parts = _ops(nd, nD)
    Rm = np.linalg.lstsq(jets["D_modes"][0].v, D, rcond=None)[0]

    def saddle(E, R, A, Dm):
        return _dual_blocks(saddle0, E, R, A, Dm @ Rm)

    E, Cx, Mx, R, L, A, Dm = (jets[k] for k in an._JET_KEYS)
    S = saddle(E[0], R[0], A[0], Dm[0]) + _dual_blocks(by_parts, Cx[1], L[1])
    S_x = saddle(E[1], R[1], A[1], Dm[1]) + _dual_blocks(by_parts, Cx[2], L[2])
    S_xx = saddle(E[2], R[2], A[2], Dm[2])
    N1 = _dual_blocks(first, Cx[0], L[0]) + _dual_blocks(second, Mx[1])
    N1_x = _dual_blocks(first, Cx[1], L[1]) + _dual_blocks(second, Mx[2])
    N1_xx = _dual_blocks(first, Cx[2], L[2])
    N2, N2_x, N2_xx = (_dual_blocks(second, Mx[i]) for i in range(3))
    Tk = _rate_map(an._rates)
    Tk2 = Tk @ Tk

    def sk_x(Y):
        return S_x @ Y - N1_x @ Y @ Tk - N2_x @ Y @ Tk2

    def sk_xx(Y):
        return S_xx @ Y - N1_xx @ Y @ Tk - N2_xx @ Y @ Tk2

    J = Dual(np.zeros((nd + 6 + nD, 6)))
    J.v[nd:nd + 6] = np.eye(6)
    inv = _DualRateSolver(S, N1, N2, Tk)
    X0 = inv(J)
    X0_x = -inv(sk_x(X0))
    X0_xx = -inv(sk_xx(X0) + 2.0 * sk_x(X0_x))
    X1 = inv(N1 @ X0_x + 2.0 * (N2 @ X0_x @ Tk))
    X1_x = inv(N1_x @ X0_x + N1 @ X0_xx + 2.0 * ((N2_x @ X0_x + N2 @ X0_xx) @ Tk) - sk_x(X1))
    X2 = inv(N1 @ X1_x + 2.0 * (N2 @ X1_x @ Tk) + N2 @ X0_xx)
    X = X0 + X1 + X2
    X_x = X0_x + X1_x
    G, P = _rows(X, 0, nd), _rows(X, nd, nd + 6)
    return G, P, G @ Tk + _rows(X_x, 0, nd), P @ Tk + _rows(X_x, nd, nd + 6)


def constraint_rate(an, rates: List[PointRate], V: Optional[npt.NDArray[np.float64]], dT=None,
                    velocity_rates: Optional[npt.NDArray[np.float64]] = None):
    """``(d D_modes, d D_modes_x)``: the rates of the warping constraint ``T^T M modes`` and,
    on a tapered section, of its rate along the beam (``_taper_matrices``), for the node
    velocity ``V`` (``None``: nothing moves, both zero). The constraint ``D_modes^T g = 0``
    holds at every ``x``, so its rate moves with the nodes as the section does."""
    import scipy.sparse as sp

    from anisotropic_section_model.solid.section_analysis import _taper_rates

    tapered = getattr(an, "taper_rates", None) is not None
    nf, T = an.n_full, an.T
    if V is None and velocity_rates is None:
        z = np.zeros((an.n_dof, 6))
        return z, (z.copy() if tapered else None)
    V = np.zeros_like(an.mesh.nodes) if V is None else V

    def rot(U):
        out = np.zeros((nf, 6))
        out[1::3, 3], out[2::3, 3] = -U[:, 1], U[:, 0]
        out[0::3, 4] = U[:, 1]
        out[0::3, 5] = -U[:, 0]
        return out

    modes = an._full_modes
    dmodes = rot(V)
    rows, cols, m_v, dm_v, mx_v, dmx_v = [], [], [], [], [], []
    for p, q in zip(an._points, rates):
        d = p.dofs
        K = np.kron(np.outer(p.N, p.N), np.eye(3))
        rr, cc = np.meshgrid(d, d, indexing="ij")
        rows.append(rr.ravel())
        cols.append(cc.ravel())
        m_v.append((p.weight * K).ravel())
        dm_v.append((q.dw * K).ravel())
        if tapered:
            w_x = _taper_rates(p)[3]
            dw_x = q.taper[3] if q.taper is not None else 0.0
            mx_v.append((w_x * K).ravel())
            dmx_v.append((dw_x * K).ravel())
    r, c = np.concatenate(rows), np.concatenate(cols)

    def mat(v):
        return sp.csr_matrix((np.concatenate(v), (r, c)), shape=(nf, nf))

    M, dM = mat(m_v), mat(dm_v)
    full = M @ modes
    dfull = dM @ modes + M @ dmodes
    dD = T.T @ dfull
    if dT is not None:
        dD = dD + dT.T @ full
    if not tapered:
        return np.asarray(dD), None
    Mx, dMx = mat(mx_v), mat(dmx_v)
    modes_x = rot(an.taper_rates)
    dmodes_x = rot(velocity_rates) if velocity_rates is not None else np.zeros_like(modes_x)
    fx = Mx @ modes + M @ modes_x
    dfx = dMx @ modes + Mx @ dmodes + dM @ modes_x + M @ dmodes_x
    dDx = T.T @ dfx
    if dT is not None:
        dDx = dDx + dT.T @ fx
    return np.asarray(dD), np.asarray(dDx)
