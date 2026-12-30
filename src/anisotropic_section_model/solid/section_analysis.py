# anisotropic_section_model/solid/section_analysis.py
"""Saint-Venant analysis of beam sections meshed in 2D: ``SolidSectionAnalysis``.

The Giavotto method (Giavotto, Borri et al. 1983), as implemented in BECAS (Blasques and
Stolpe 2012), on a 2D mesh of the section with 3D anisotropic materials. It gives the fully
coupled 6 x 6 Timoshenko stiffness, the shear and tension centres and the mass properties
of any section shape: solid, thick-walled, laminated, sandwich or a mix. The results are
the same quantities as ``thin_walled.ThinWalledSectionAnalysis`` gives from wall mid-lines,
in the same order and signs, so ``SectionAnalysis.from_solid`` fills the same element data.

Kinematics (right-handed, as ``thin_walled/section_analysis.py``)
------------------------------------------------------------------
The section moves rigidly and warps in all three directions, ``g = (g_x, g_y, g_z)``::

    u_x = u - y theta_z + z theta_y + g_x
    u_y = v - z theta_x + g_y,   u_z = w + y theta_x + g_z

so with ``psi = [eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`` (``STRAINS``) the 3D
engineering strains, Voigt order ``[xx, yy, zz, yz, xz, xy]``, are::

    eps_xx = eps + z kappa_y - y kappa_z          + g_x'
    eps_yy = dg_y/dy,   eps_zz = dg_z/dz,   gamma_yz = dg_y/dz + dg_z/dy
    gamma_xz = gamma_xz + y phi + dg_x/dz         + g_z'
    gamma_xy = gamma_xy - z phi + dg_x/dy         + g_y'

or ``eps = Z psi + B g_hat + N_x g_hat'`` in discrete form (``g_hat`` the nodal warping).
Unlike the thin-walled walls there is no ``Y`` (``psi'``) term: the section's own
through-thickness shear carries what the Kirchhoff walls' ``Q_x`` did.

Weak form
---------
With ``E = int B^T C B``, ``Cx = int B^T C N_x``, ``R = int B^T C Z``, ``L = int N_x^T C Z``,
``A = int Z^T C Z`` and ``D`` the warping fields equal to rigid motions (``g_x = 1``,
``g_y = 1``, ``g_z = 1``, the in-plane rotation ``(0, -z, y)`` and ``g_x = z``, ``g_x = -y``)::

    [E   R  D] [g1  ]   [0    ]          [E   R  D] [g0  ]   [-(Cx - Cx^T) g1 + L psi1]
    [R^T A  0] [psi1] = [T F0 ]          [R^T A  0] [psi0] = [F0 - L^T g1             ]
    [D^T 0  0] [lam1]   [0    ]          [D^T 0  0] [lam0]   [0                       ]

the thin-walled system with its ``Y`` terms zero. With ``eps = Phi F0`` at ``x = 0`` the
flexibility is ``int Phi^T C Phi dA``. Tied nodes (``SectionMesh.ties``, where a wall's end
joins another wall's strip) are eliminated before the solve.

Initial twist and curvature
---------------------------
With ``initial_curvature`` the section belongs to a beam whose frame turns as
``b_i' = k x b_i`` (twist ``k1`` and curvatures ``k2``, ``k3`` in the engine frame). The
strain operators become ``Z / sqrt(g)``, ``N_x / sqrt(g)`` and ``B + R_k / sqrt(g)``, with
``sqrt(g) = 1 - y k3 + z k2`` and ``R_k`` the frame's turning applied to the warping, and
each point weighs ``sqrt(g) dA`` (Yu et al. 2002, in Giavotto's form). The forces turn with
the frame too, ``F' = (T_RATE - k x) F``, which is no longer nilpotent, so the warping
equations of all six forces are solved together (``_curved_solution``). Nothing is
truncated in ``k`` times the section size: a curved bar in pure bending matches the exact
elasticity solution (Golovin) to round-off, and a pretwisted strip Rosen's coupling.

Taper
-----
With ``taper_rates`` (``dr/dx`` of every node) the section belongs to a tapered beam: each
material point moves as ``r = xi + x r'``, so at the station ``B~ = B - R_t`` (the warping's
drift ``r' . grad`` in the rows of ``d/dx``) and the fibres tilt to ``(1, y', z')``
(``_taper_point``), and the operators' rates along the beam (``_taper_rates``) enter the
warping equation and the derivative of the warping (``_tapered_solution``). First order in
the taper; a tapered strip has its plane-stress energy to 3e-6 (R9 section 3.5).
With ``taper_order=2`` (and, optionally, the nodes' ``taper_accelerations`` ``d2r/dx2``) the
expansion goes one order further (``_tapered_solution_2``, R9 section 3.6): the operators'
first and second rates come from the section assembled on its moved meshes
(``_taper_jets``), and the warping is solved to second order in the rates. On a sandwich
strip whose core is a thousandth as stiff as its faces it misses 3e-4 of the taper's effect
where the first order misses 8 %.
With ``initial_curvature`` as well the same solve runs on the curved operators: the
rates carry the metric ``sqrt(g)``, which moves with the point, and the twist's gradient
term, the drift and the fibre tilt divide by ``sqrt(g)``, and the forces turn with the
frame (R12 section 6a); a tapered arch has its plane-stress energy to 3e-6.

Stresses and restrained warping
-------------------------------
``point_stresses`` and ``stress_at`` give the 3D stresses anywhere in the section, in
section, material and wall axes; the wall-axes ``sigma_nn``, ``tau_sn``, ``tau_xn`` are the
interlaminar stresses of laminated walls and the material-axes stresses those of cores.
``benscoter_stiffness`` extends the 6 x 6 with the torsional warping amplitude ``psi``
(Benscoter / Vlasov), in the thin-walled order. Cross-section distortion is left to GBT.

Public API
----------
SolidSectionAnalysis, PointStress, BENSCOTER_STRAINS.

See Also
--------
docs/element_library/solid_section_analysis.md
"""

from __future__ import annotations

import copy
import warnings
from dataclasses import dataclass, replace
from functools import cached_property
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from laminate_constitutive_model import bond_matrix_3d

from anisotropic_section_model.stage_log import stage
from anisotropic_section_model.solid.material import material_axes
from anisotropic_section_model.solid.mesh import SectionMesh, _middle
from anisotropic_section_model.thin_walled.section_analysis import CLASSICAL, GEOMETRIC_TERMS, T_RATE

__all__ = ["SolidSectionAnalysis", "PointStress", "BENSCOTER_STRAINS"]

#: generalised strains of the restrained-warping (Benscoter) section, as the thin-walled one
BENSCOTER_STRAINS: Tuple[str, ...] = ("eps", "kappa_y", "kappa_z", "gamma_xy", "gamma_xz", "phi", "d", "psi'")

_XX, _YY, _ZZ, _YZ, _XZ, _XY = range(6)


def _operators(y: float, z: float, N: npt.NDArray[np.float64], dN: npt.NDArray[np.float64]):
    """``Z`` (6, 6), ``B`` (6, 3n) and ``N_x`` (6, 3n) at a point; element DOFs node-major ``(g_x, g_y, g_z)``."""
    n = N.size
    Z = np.zeros((6, 6))
    Z[_XX, :3] = (1.0, z, -y)
    Z[_XZ, 4], Z[_XZ, 5] = 1.0, y
    Z[_XY, 3], Z[_XY, 5] = 1.0, -z
    B = np.zeros((6, 3 * n))
    gx, gy, gz = slice(0, None, 3), slice(1, None, 3), slice(2, None, 3)
    B[_YY, gy] = dN[0]
    B[_ZZ, gz] = dN[1]
    B[_YZ, gy] = dN[1]
    B[_YZ, gz] = dN[0]
    B[_XZ, gx] = dN[1]
    B[_XY, gx] = dN[0]
    Nx = np.zeros((6, 3 * n))
    Nx[_XX, gx] = N
    Nx[_XZ, gz] = N
    Nx[_XY, gy] = N
    return Z, B, Nx


def field_strain(y: float, z: float, g, grad, rates: Optional[Tuple[float, float, float]]):
    """Strains (6,) at ``(y, z)`` of a displacement field that does not change along the beam:
    its value ``g`` (3,) and gradients along ``y`` and ``z``, ``grad`` (2, 3), there; ``rates``
    the beam's initial twist and curvatures (``_curved``) or None."""
    N = np.array([1.0, 0.0, 0.0])
    dN = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
    Z, B, Nx = _operators(y, z, N, dN)
    if rates is not None:
        B = _curved(y, z, N, dN, Z, B, Nx, rates)[1]
    return B @ np.concatenate([g, grad[0], grad[1]])


def _symmetric(A: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    return A + A.T


class _Point:
    """A quadrature point with its strain operators and material stiffness.

    With initial rates ``k = (k1, k2, k3)`` (engine frame) the operators are those of the
    curved and twisted beam (``_curved``) and ``weight`` carries the metric ``sqrt(g)``;
    ``dN`` keeps the plain in-plane shape-function gradients.
    """

    __slots__ = ("element", "y", "z", "weight", "dofs", "Z", "B", "Nx", "C", "N", "dN", "sqrt_g", "B0", "rate", "G",
                 "k", "Rk", "q_weight", "C0", "Cd", "Tb", "C_x", "C0_x", "Cd_x", "S", "own_rates", "alpha",
                 "plain")

    def __init__(self, q, dofs, C, rates: Optional[Tuple[float, float, float]] = None):
        self.element, self.y, self.z, self.weight = q.element, q.y, q.z, q.weight
        self.dofs = dofs
        self.N = q.N
        self.dN = q.dN
        self.Z, self.B, self.Nx = _operators(q.y, q.z, q.N, q.dN)
        self.C = C
        #: the material stiffness before a taper's fibre tilt
        self.C0 = C
        #: the loss stiffness ``C''`` in section axes (tilted with ``C``), or None when undamped
        self.Cd: Optional[npt.NDArray[np.float64]] = None
        #: the stress rotation (bond matrix) of a taper's fibre tilt, or None: ``C = Tb C0 Tb^T``
        self.Tb: Optional[npt.NDArray[np.float64]] = None
        #: the material's own rate along the beam at fixed material point, ``dC/dx`` in section
        #: axes (a ply angle that turns, a material that grades; ``stiffness_rates``), before
        #: (``C0_x``) and after (``C_x``) the taper's fibre tilt, or None; ``Cd_x`` the loss
        #: stiffness's (tilted), or None
        self.C_x: Optional[npt.NDArray[np.float64]] = None
        self.C0_x: Optional[npt.NDArray[np.float64]] = None
        self.Cd_x: Optional[npt.NDArray[np.float64]] = None
        #: the rate of the nodal field that the unknowns' own turning along a tapered beam makes,
        #: ``g' = S g`` (``SectionMesh.taper_turns``), or None
        self.S: Optional[npt.NDArray[np.float64]] = None
        #: rates given with the point (``mesh.corner_points``) in place of ``_taper_rates``
        self.own_rates: Optional[Tuple[Any, Any, Any, float]] = None
        #: ``(B, N_x)`` before what a wall's plies do on their own (``WallMesh.thicken``), or None
        self.plain: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
        #: direction [degrees] of the element's wall at the point (``SectionMesh.alpha_at``)
        self.alpha = 0.0
        self.sqrt_g = 1.0
        self.q_weight = q.weight
        self.k = rates
        self.Rk: Optional[npt.NDArray[np.float64]] = None
        self.rate: Optional[npt.NDArray[np.float64]] = None
        self.G: Optional[npt.NDArray[np.float64]] = None
        if rates is not None:
            self.Z, self.B, self.Nx, self.sqrt_g, self.Rk = _curved(q.y, q.z, q.N, q.dN, self.Z, self.B, self.Nx,
                                                                    rates)
            self.weight = q.weight * self.sqrt_g
        #: the station's ``B`` before a taper's drift (with the frame's turning if curved)
        self.B0 = self.B


def _curved(y: float, z: float, N, dN, Z, B, Nx, rates: Tuple[float, float, float]):
    """Strain operators of a beam with initial twist ``k1`` and curvatures ``k2``, ``k3``.

    The section frame ``b_i(x)`` turns as ``b_i' = k x b_i``. A point at ``(y, z)`` has the
    metric ``sqrt(g) = 1 - y k3 + z k2``, and the derivative along the beam of a field ``u``
    with components in ``b_i`` is ``(u' + k x u + k1 (z u_,y - y u_,z)) / sqrt(g)`` (Hodges
    2006; Yu et al. 2002). So, with ``R`` that operator's ``k`` part on the warping::

        Z~ = Z / sqrt(g),   N_x~ = N_x / sqrt(g),   B~ = B + R / sqrt(g),   dA~ = sqrt(g) dA.

    These are exact for the linear strains of a beam whose rates are constant; nothing is
    truncated in ``k`` times the section size.
    """
    k1, k2, k3 = rates
    sg = 1.0 - y * k3 + z * k2
    if sg <= 0.0:
        raise ValueError(
            f"the section point ({y:.4g}, {z:.4g}) is past the centre of curvature "
            f"(1 - y k3 + z k2 = {sg:.3g}): the initial curvature is too large for the section")
    R = _frame_turning(y, z, N, dN, rates)
    return Z / sg, B + R / sg, Nx / sg, sg, R


def _frame_turning(y: float, z: float, N, dN, rates: Tuple[float, float, float],
                   twist_only: bool = False) -> npt.NDArray[np.float64]:
    """``R_k`` (6, 3n): the frame's turning ``k x u + k1 (z u_,y - y u_,z)`` on the warping,
    in the rows that carry ``d/dx``; ``twist_only`` keeps the ``k1`` gradient part alone
    (with ``dN`` replaced by a rate of it, that part is all of ``R_k``'s rate)."""
    k1, k2, k3 = rates
    n = N.size
    K = np.zeros((3, 3)) if twist_only else np.array([[0.0, -k3, k2], [k3, 0.0, -k1], [-k2, k1, 0.0]])
    tw = k1 * (z * dN[0] - y * dN[1])                                  # k1 (z d/dy - y d/dz) N
    R3 = np.zeros((3, 3 * n))
    for c in range(3):
        R3[:, c::3] = np.outer(K[:, c], N)
        R3[c, c::3] += tw
    R = np.zeros((6, 3 * n))
    R[_XX], R[_XY], R[_XZ] = R3[0], R3[1], R3[2]
    return R


#: the part of a taper at which its first-order effects are taken (``SolidSectionAnalysis._slight``)
_SLIGHT = 1e-2
#: a tapered solve is checked where the taper's own warping has this much of a section force's
#: prismatic energy (``SolidSectionAnalysis._check_taper``)
_TAPER_ENERGY = 0.1
#: and warns where the section changes its shape faster than this part of its slowest decay rate
_TAPER_RATE = 0.1


def _tilt_bond(rate: npt.NDArray[np.float64]) -> Optional[npt.NDArray[np.float64]]:
    """The stress rotation (bond matrix, 6 x 6) taking ``e_x`` to the tapered fibre
    ``(1, y', z')`` by the smallest rotation (Rodrigues), or None when the fibre is straight.
    Stresses turn by ``Tb``, engineering strains by ``Tb^-T``."""
    t = np.array([1.0, rate[0], rate[1]])
    t /= np.linalg.norm(t)
    axis = np.array([0.0, -t[2], t[1]])            # e_x x t
    s = np.linalg.norm(axis)
    if s == 0.0:
        return None
    k = axis / s
    K = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    R = np.eye(3) + s * K + (1.0 - t[0]) * K @ K
    return bond_matrix_3d(R)


def _tilt(C: npt.NDArray[np.float64], rate: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``C`` turned so that its ``x`` axis follows the tapered fibre ``(1, y', z')``: the
    smallest rotation taking ``e_x`` to the fibre (Rodrigues), so a ply stays in its wall."""
    Tb = _tilt_bond(rate)
    if Tb is None:
        return C
    out = Tb @ C @ Tb.T
    return 0.5 * (out + out.T)


def _taper_point(p: "_Point", rates_el: npt.NDArray[np.float64],
                 turn: Optional[npt.NDArray[np.float64]] = None) -> None:
    """Make ``p`` a point of a tapered section whose element nodes move at ``rates_el``
    (n, 2) = ``dr/dx``: the fibre tilt in ``C`` and ``B~ = B - R_t / sqrt(g)``, with ``R_t``
    the in-plane drift ``r' . grad`` of the warping in the rows that carry ``d/dx`` (divided
    by the metric of a curved beam, as every ``d/dx`` is). The fibre turns from ``b_1`` to
    the material line's slope ``(sqrt(g), y', z')`` per unit length of the reference line."""
    rate = p.N @ rates_el
    p.rate = rate
    p.G = np.array([[p.dN[j] @ rates_el[:, i] for j in range(2)] for i in range(2)])   # d r'_i / d xi_j
    p.C = _tilt(p.C, rate / p.sqrt_g)
    p.Tb = _tilt_bond(rate / p.sqrt_g)
    if p.Cd is not None:
        p.Cd = _tilt(p.Cd, rate / p.sqrt_g)
    if p.C0_x is not None:
        p.C_x = _tilt(p.C0_x, rate / p.sqrt_g)
    if p.Cd_x is not None:
        p.Cd_x = _tilt(p.Cd_x, rate / p.sqrt_g)
    drift = rate[0] * p.dN[0] + rate[1] * p.dN[1]
    Rt = np.zeros_like(p.B)
    Rt[_XX, 0::3] = drift
    Rt[_XY, 1::3] = drift
    Rt[_XZ, 2::3] = drift
    p.B = p.B0 - Rt / p.sqrt_g
    p.S = turn
    if turn is not None:
        # the nodal field of unknowns whose map turns along the beam has the rate S g of its own
        p.B = p.B + p.Nx @ turn


def _untapered(p: "_Point") -> "_Point":
    """A copy of a tapered section's point as its prismatic station's: the material stiffness
    before the fibre tilt and ``B`` before the drift (the other operators are the station's)."""
    q = copy.copy(p)
    q.C, q.B, q.Tb, q.rate, q.G, q.C_x, q.S = p.C0, p.B0, None, None, None, p.C0_x, None
    return q


def _material_rate(p: "_Point", untilted: bool = False):
    """``dC/dx`` of the point's material along the beam at fixed material point (section
    axes; ``untilted``: before the taper's fibre tilt, as ``C0``), or None when the material
    does not change along the beam (``SolidSectionAnalysis(stiffness_rates=)``)."""
    return p.C0_x if untilted else p.C_x


def _taper_rates(p: Any):
    """``d/dx`` along the tapered beam of ``Z``, ``B`` (before the drift), ``N_x`` and the
    weight at a point, at fixed material point: ``Z`` follows the point (``Z`` at ``r'``
    less its constant part), the in-plane gradient turns as ``-G^T grad`` and the area grows
    as ``tr G``. On a curved or twisted beam the metric ``sqrt(g) = 1 - y k3 + z k2`` moves
    with the point too, ``sqrt(g)' = z' k2 - y' k3``, and so does the twist's gradient term
    of ``R_k``; the operators are ``Z / sqrt(g)``, ``B + R_k / sqrt(g)`` and
    ``N_x / sqrt(g)``. Returns ``(Z_x, B_x, Nx_x, w_x)``; ``Nx_x`` is zero when straight."""
    if p.own_rates is not None:
        return p.own_rates
    assert p.rate is not None and p.G is not None
    yp, zp = float(p.rate[0]), float(p.rate[1])
    Zp_x = np.zeros((6, 6))
    Zp_x[_XX, 1:3] = (zp, -yp)
    Zp_x[_XZ, 5] = yp
    Zp_x[_XY, 5] = -zp
    dN_x = -(p.G.T @ p.dN)
    Bp_x = _operators(p.y, p.z, p.N, dN_x)[1]
    area_x = float(np.trace(p.G))
    if p.k is None:
        Nx_x = np.zeros_like(p.Nx)
        if p.S is not None:
            Bp_x, Nx_x = Bp_x + p.B0 @ p.S, p.Nx @ p.S
        return Zp_x, Bp_x, Nx_x, p.weight * area_x
    k1, k2, k3 = p.k
    sg = p.sqrt_g
    sg_x = zp * k2 - yp * k3
    Zp, _, Nxp = _operators(p.y, p.z, p.N, p.dN)
    assert p.Rk is not None
    # the rate of R_k: its twist part moves with the point and with the turning gradient
    R_x = _frame_turning(p.y, p.z, p.N, dN_x, p.k, twist_only=True)
    R_x += k1 * _gradient_rows(p.N.size, zp * p.dN[0] - yp * p.dN[1])
    Z_x = Zp_x / sg - Zp * sg_x / sg ** 2
    B_x = Bp_x + R_x / sg - p.Rk * sg_x / sg ** 2
    Nx_x = -Nxp * sg_x / sg ** 2
    w_x = p.q_weight * (area_x * sg + sg_x)
    if p.S is not None:
        B_x, Nx_x = B_x + p.B0 @ p.S, Nx_x + p.Nx @ p.S
    return Z_x, B_x, Nx_x, w_x


def _gradient_rows(n: int, row: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """(6, 3n) with ``row`` on each component in the rows that carry ``d/dx``."""
    R = np.zeros((6, 3 * n))
    R[_XX, 0::3] = row
    R[_XY, 1::3] = row
    R[_XZ, 2::3] = row
    return R


def _rate_map(rates: Optional[Tuple[float, float, float]]) -> npt.NDArray[np.float64]:
    """``F' = T F`` for section forces ``FORCES`` of a beam with initial rates ``k`` (engine
    frame): ``F' = -k x F``, ``M' = -k x M - e_1 x F`` (no distributed load)."""
    if rates is None:
        return T_RATE
    k1, k2, k3 = rates
    K = np.array([[0.0, -k3, k2], [k3, 0.0, -k1], [-k2, k1, 0.0]])
    # FORCES = [N, M_y, M_z, V_y, V_z, T]: force vector (N, V_y, V_z), moment vector (T, M_y, M_z)
    f, m = [0, 3, 4], [5, 1, 2]
    out = T_RATE.copy()
    out[np.ix_(f, f)] -= K
    out[np.ix_(m, m)] -= K
    return out


def _solve_rate_system(S, N1, N2, Tk: npt.NDArray[np.float64], rhs: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``X`` (n, 6) with ``S X - N1 X Tk - N2 X Tk^2 = rhs``, ``Tk`` the 6 x 6 rate map.

    The six columns couple through ``Tk``. Rather than factor the Kronecker system
    ``I x S - Tk^T x N1 - (Tk^2)^T x N2``, six times the size of ``S`` with a fill-in that
    runs out of memory on a blade section (SM-007), ``Tk = Q U Q^H`` is put in complex Schur
    form (Bartels and Stewart). With ``Y = X Q`` the system is upper triangular in the
    columns: column ``j`` solves ``(S - u_jj N1 - (U^2)_jj N2) y_j = (rhs Q)_j +
    sum_{i<j} (u_ij N1 + (U^2)_ij N2) y_i``. One matrix the size of ``S`` is factored for
    each new diagonal shift (once for a nilpotent ``Tk``, up to six times for curved
    rates), one at a time, so the memory is that of one factorization of ``S``.
    """
    U, Q = sla.schur(np.asarray(Tk, dtype=complex), output="complex")
    U2 = U @ U
    B = np.asarray(rhs, dtype=complex) @ Q
    n = B.shape[0]
    Y = np.zeros((n, 6), dtype=complex)
    lu = None
    real = True
    shift: Optional[Tuple[complex, complex]] = None
    for j in range(6):
        b = B[:, j].copy()
        for i in range(j):
            if U[i, j] != 0.0:
                b += U[i, j] * (N1 @ Y[:, i])
            if U2[i, j] != 0.0:
                b += U2[i, j] * (N2 @ Y[:, i])
        if shift is None or (U[j, j], U2[j, j]) != shift:
            shift = (U[j, j], U2[j, j])
            real = shift[0].imag == 0.0 and shift[1].imag == 0.0 and not np.iscomplexobj(S) \
                and not np.iscomplexobj(N1) and not np.iscomplexobj(N2)
            A = sp.csc_matrix(S) - shift[0] * N1 - shift[1] * N2
            # a contiguous copy of the real part: SuperLU refuses a strided view
            A = sp.csc_matrix(A.real.astype(np.float64) if real else A.astype(np.complex128))
            A.sort_indices()
            lu = None                                   # free the last factors first
            lu = spla.splu(A)
        assert lu is not None
        Y[:, j] = lu.solve(b.real) + 1j * lu.solve(b.imag) if real else lu.solve(b)
    X = Y @ Q.conj().T
    if np.iscomplexobj(S) or np.iscomplexobj(N1) or np.iscomplexobj(N2) or np.iscomplexobj(rhs):
        return np.ascontiguousarray(X)                  # complex moduli (``_loss_twin``)
    return np.ascontiguousarray(X.real)


def _slowest_decay(S, N1, N2) -> float:
    """``|lambda|`` of the prismatic section's slowest end effect ``y e^(lambda x)``, from its
    saddle system ``S y = lambda N1 y + lambda^2 N2 y`` with no section force: the largest
    ``mu = 1 / lambda`` of ``(y, w) -> (S^-1 (N1 y + N2 w), y)``, by Arnoldi on one factorization.
    A coarse tolerance: it is compared with a threshold."""
    n = S.shape[0]
    lu = spla.splu(sp.csc_matrix(S))
    # w = lambda y in units of the first image's size, so that the two halves are alike
    start = lu.solve(np.random.default_rng(0).normal(size=n))
    y = lu.solve(N1 @ start)
    scale = max(float(np.linalg.norm(y) / np.linalg.norm(start)), 1e-300)

    def image(v):
        a, b = v[:n], v[n:]
        return np.concatenate([lu.solve(N1 @ a + N2 @ b / scale), scale * a])

    op = spla.LinearOperator((2 * n, 2 * n), matvec=image, dtype=np.float64)
    v0 = np.concatenate([start, start]) / np.linalg.norm(start)
    try:
        mu = spla.eigs(op, k=1, which="LM", v0=v0, ncv=20, tol=1e-2, maxiter=20, return_eigenvectors=False)
    except spla.ArpackNoConvergence as err:
        mu = err.eigenvalues
    return float(1.0 / np.abs(mu).max()) if len(mu) else np.inf


class _RateSolver:
    """``_solve_rate_system`` for many right-hand sides on the same ``S``, ``N1``, ``N2`` and
    ``Tk``: the Schur form and one factorization per diagonal shift are kept and reused (the
    second-order taper solves seven systems on one operator). The arithmetic is that of
    ``_solve_rate_system``; the memory is one factorization of ``S`` per distinct shift (one
    for a straight beam, up to six for curved rates)."""

    def __init__(self, S, N1, N2, Tk: npt.NDArray[np.float64]) -> None:
        self.S, self.N1, self.N2 = sp.csc_matrix(S), N1, N2
        self.U, self.Q = sla.schur(np.asarray(Tk, dtype=complex), output="complex")
        self.U2 = self.U @ self.U
        self._lu: Dict[Tuple[complex, complex], Tuple[Any, bool]] = {}
        #: complex moduli (``_loss_twin``): every factor and the result are complex
        self._complex = np.iscomplexobj(S) or np.iscomplexobj(N1) or np.iscomplexobj(N2)

    def _factor(self, shift: Tuple[complex, complex]):
        if shift not in self._lu:
            real = shift[0].imag == 0.0 and shift[1].imag == 0.0 and not self._complex
            A = self.S - shift[0] * self.N1 - shift[1] * self.N2
            A = sp.csc_matrix(A.real.astype(np.float64) if real else A.astype(np.complex128))
            A.sort_indices()
            self._lu[shift] = (spla.splu(A), real)
        return self._lu[shift]

    def solve(self, rhs: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """``X`` (n, 6) with ``S X - N1 X Tk - N2 X Tk^2 = rhs``."""
        U, U2 = self.U, self.U2
        B = np.asarray(rhs, dtype=complex) @ self.Q
        Y = np.zeros((B.shape[0], 6), dtype=complex)
        for j in range(6):
            b = B[:, j].copy()
            for i in range(j):
                if U[i, j] != 0.0:
                    b += U[i, j] * (self.N1 @ Y[:, i])
                if U2[i, j] != 0.0:
                    b += U2[i, j] * (self.N2 @ Y[:, i])
            lu, real = self._factor((U[j, j], U2[j, j]))
            Y[:, j] = lu.solve(b.real) + 1j * lu.solve(b.imag) if real else lu.solve(b)
        X = Y @ self.Q.conj().T
        if self._complex or np.iscomplexobj(rhs):
            return np.ascontiguousarray(X)
        return np.ascontiguousarray(X.real)


@dataclass(frozen=True)
class PointStress:
    """3D state at a point of the section.

    All vectors are Voigt-ordered with engineering shear strains:

    - ``strain``, ``stress``: section axes ``[xx, yy, zz, yz, xz, xy]``;
    - ``stress_material``: material axes ``[11, 22, 33, 23, 13, 12]`` (ply or core axes);
    - ``stress_wall``: wall axes ``[xx, ss, nn, sn, xn, xs]`` (``s`` the element's wall
      direction ``alpha``, ``n = x cross s``). ``sigma_nn``, ``tau_sn`` and ``tau_xn`` are
      the interlaminar (through-thickness) stresses of a laminated wall. In a tilted
      element (``SectionMesh.tilt``) ``x`` and ``n`` turn with the ply's plane about ``s``,
      so they stay the ply's in-plane and normal directions.
    """

    element: int
    y: float
    z: float
    strain: npt.NDArray[np.float64]
    stress: npt.NDArray[np.float64]
    stress_material: npt.NDArray[np.float64]
    stress_wall: npt.NDArray[np.float64]

    @property
    def interlaminar(self) -> Tuple[float, float, float]:
        """``(sigma_nn, tau_sn, tau_xn)`` in wall axes."""
        return float(self.stress_wall[2]), float(self.stress_wall[3]), float(self.stress_wall[4])


class _NaturalPoint:
    """``QuadraturePoint``-like data at natural coordinates ``(xi, eta)`` of element ``e`` (zero weight)."""

    def __init__(self, mesh: SectionMesh, e: int, xi: float, eta: float):
        conn = mesh.elements[e]
        X = mesh.nodes[conn]
        N, dNn = mesh.element_shape(e, xi, eta)
        J = dNn @ X
        if np.linalg.det(J) <= 0.0:
            raise ValueError(f"({xi}, {eta}) is outside element {e} or the element is degenerate there")
        self.element = e
        self.y, self.z = (float(v) for v in N @ X)
        self.weight = 0.0
        self.N, self.dN, self.nodes = N, np.linalg.solve(J, dNn), conn


class SolidSectionAnalysis:
    """Saint-Venant stiffness and properties of a section meshed in 2D.

    Parameters
    ----------
    mesh : SectionMesh
        The section (``solid/mesh.py``). Results are about its coordinate origin.
    initial_curvature : (k_X, k_Y, k_Z), optional
        Rates [1/m] at which the section frame turns along the beam, in frame B: the
        curvatures about ``X`` and ``Y`` (prebend, sweep) and the pretwist rate ``k_Z`` about
        ``+Z`` (the sign ``SectionAnalysis.with_pretwist`` uses). The section is then solved
        on the curved and twisted beam (``_curved``): its stiffness, centres, mass per unit
        length of the reference axis and stresses include the rates exactly, with the
        warping solved for them, so the helical stretch of the warping is in. Each rate
        times the section size must stay below 1. ``None`` or zeros: the straight beam,
        bit for bit.
    taper_rates : array (n_nodes, 2), optional
        ``dr/dx`` of every mesh node, in the mesh's own axes: how fast each material point
        moves in the section plane along a tapered beam (``between`` builds them from two
        meshes). The section is then solved to first order in the taper
        (``_tapered_solution``): the fibres tilt with their walls, the warping drifts with
        the points, and the change of the section along the beam enters the warping
        equations, so the Resal effect and the free inclined surfaces are in. The 6 x 6,
        centres and stresses carry the taper; the restrained-warping (Benscoter) data are the
        prismatic section's, with the tapered 6 x 6. Not with ``initial_curvature`` yet.
        A ``UserWarning`` says when the section changes its shape too fast along the beam for
        this solve (R9 section 3.9): thin closed sections on a steep taper.
    taper_accelerations : array (n_nodes, 2), optional
        ``d2r/dx2`` of every mesh node, in the mesh's own axes: how the taper itself changes
        along the beam at the station (a depth that varies quadratically, a chord that
        flares). Only with ``taper_order=2``; zero if left out.
    taper_order : {1, 2}
        Order in the taper of the solved section (default 1, as before). ``2`` keeps the
        terms of second order in the rates and the first order of the accelerations
        (``_tapered_solution_2``, R9 section 3.6). The 6 x 6, centres, stresses and the
        unit-force states carry it; the Benscoter data, the spectrum's rates and the load
        corrections of a tapered section stay first order.
    angle_rates : array (n_elements,) or (n_elements, 2), optional
        How fast each element's ply angle ``theta`` (and its tilt, the second column) turns
        along the beam at fixed material point [degrees/m]: a steered ply. The stiffness, the
        loss stiffness and the free strains turn with it.
    wall_rates : array (n_elements,), optional
        How fast each element's wall angle ``alpha`` turns along the beam [degrees/m], and its plies
        with it: their stiffness, loss stiffness and free strains. ``mesh.wall_rates(taper_rates)``
        gives those of plies that stay in walls whose nodes move. Left out, the plies keep their
        directions in the section while the nodes move.
    stiffness_rates : array (n_elements, 6, 6), optional
        ``dC/dx`` of every element's material along the beam at fixed material point [Pa/m],
        in section axes as ``SectionMesh.element_stiffness``, on top of what ``angle_rates``
        and ``wall_rates`` turn: a material that grades. ``loss_stiffness_rates`` are its loss stiffness's (for
        ``damping_matrix``). Its free strains do not change.

        With any of these, the material's change enters the operators' rates beside the nodes'
        (R18 section 3.8), at first order, with or without ``taper_rates`` (zero node rates
        if left out), so every output that carries a taper carries it. Not with
        ``taper_order=2``.

    Attributes
    ----------
    n_dof : int
        Warping unknowns after tied nodes are eliminated (three per free node).

    Notes
    -----
    Results are in the order ``STRAINS`` / ``FORCES`` of ``thin_walled.section_analysis``
    (right-handed). See the module docstring for the weak form.
    """

    def __init__(self, mesh: SectionMesh, initial_curvature: Optional[Sequence[float]] = None,
                 taper_rates: Optional[npt.ArrayLike] = None, *,
                 taper_accelerations: Optional[npt.ArrayLike] = None, taper_order: int = 1,
                 angle_rates: Optional[npt.ArrayLike] = None, stiffness_rates: Optional[npt.ArrayLike] = None,
                 loss_stiffness_rates: Optional[npt.ArrayLike] = None,
                 wall_rates: Optional[npt.ArrayLike] = None) -> None:
        self.mesh = mesh
        self.taper_rates: Optional[npt.NDArray[np.float64]] = None
        if taper_order not in (1, 2):
            raise ValueError(f"taper_order must be 1 or 2, got {taper_order!r}")
        self.taper_order = int(taper_order)
        self.taper_accelerations: Optional[npt.NDArray[np.float64]] = None
        if taper_rates is not None:
            V = np.array(taper_rates, dtype=np.float64)
            if V.shape != mesh.nodes.shape:
                raise ValueError(f"taper_rates must be (n_nodes, 2) = {mesh.nodes.shape}, got {V.shape}")
            if np.any(V):
                self.taper_rates = V
        if taper_accelerations is not None:
            Acc = np.array(taper_accelerations, dtype=np.float64)
            if Acc.shape != mesh.nodes.shape:
                raise ValueError(f"taper_accelerations must be (n_nodes, 2) = {mesh.nodes.shape}, got {Acc.shape}")
            if np.any(Acc):
                if self.taper_order != 2:
                    raise ValueError("taper_accelerations enter at second order in the taper: give taper_order=2")
                self.taper_accelerations = Acc
                if self.taper_rates is None:
                    self.taper_rates = np.zeros_like(Acc)
        n_el = len(mesh.elements)
        self.angle_rates: Optional[npt.NDArray[np.float64]] = None
        if angle_rates is not None:
            Ar = np.array(angle_rates, dtype=np.float64)
            if Ar.ndim == 1:
                Ar = np.column_stack([Ar, np.zeros_like(Ar)])
            if Ar.shape != (n_el, 2):
                raise ValueError(f"angle_rates must be (n_elements,) or (n_elements, 2) with n_elements = {n_el}, "
                                 f"got {np.shape(angle_rates)}")
            if np.any(Ar):
                self.angle_rates = Ar
        self.wall_rates: Optional[npt.NDArray[np.float64]] = None
        if wall_rates is not None:
            turns = np.array(wall_rates, dtype=np.float64)
            if turns.shape != (n_el,):
                raise ValueError(f"wall_rates must be (n_elements,) = ({n_el},), got {turns.shape}")
            if np.any(turns):
                self.wall_rates = turns
        self.stiffness_rates: Optional[npt.NDArray[np.float64]] = None
        self.loss_stiffness_rates: Optional[npt.NDArray[np.float64]] = None
        for name, given in (("stiffness_rates", stiffness_rates), ("loss_stiffness_rates", loss_stiffness_rates)):
            if given is None:
                continue
            S = np.array(given, dtype=np.float64)
            if S.shape != (n_el, 6, 6):
                raise ValueError(f"{name} must be (n_elements, 6, 6) = ({n_el}, 6, 6), got {S.shape}")
            if not np.allclose(S, np.swapaxes(S, 1, 2), rtol=0.0, atol=1e-12 * max(np.abs(S).max(), 1e-300)):
                raise ValueError(f"{name} must be symmetric")
            if np.any(S):
                setattr(self, name, 0.5 * (S + np.swapaxes(S, 1, 2)))
        if self.has_material_rates:
            if self.taper_order != 1:
                raise NotImplementedError("angle_rates, wall_rates and stiffness_rates enter at first order: not with taper_order=2")
            if self.taper_rates is None:
                self.taper_rates = np.zeros_like(mesh.nodes, dtype=np.float64)
        #: the material's own change over a step along the beam, added to each element's
        #: stiffness (``_moved``: the section a step along a beam whose material grades)
        self._stiffness_shift: Optional[npt.NDArray[np.float64]] = None
        self._loss_shift: Optional[npt.NDArray[np.float64]] = None
        self.initial_curvature: Tuple[float, float, float] = (0.0, 0.0, 0.0)
        self._rates: Optional[Tuple[float, float, float]] = None
        if initial_curvature is not None:
            kX, kY, kZ = (float(v) for v in initial_curvature)
            self.initial_curvature = (kX, kY, kZ)
            if kX or kY or kZ:
                # engine (x, y, z) = B's (Z, Y, X), a reflection: the rates change sign
                self._rates = (-kZ, -kY, -kX)
        if self.taper_rates is not None:
            self.mesh = mesh = mesh._for_taper()
        self._turns = {} if self.taper_rates is None else mesh.taper_turns(self.taper_rates)
        self.section_id = mesh.section_id
        #: complex for the twin solved with complex moduli ``C + i C''`` (``_loss_twin``)
        self._dtype: Any = np.float64
        #: the free unknowns and the full nodal field they make
        self.node_map = mesh.node_map()
        self._free_index = self.node_map.index
        self._free_nodes = np.array(list(self._free_index), dtype=np.int64)
        self.n_dof = self.node_map.n_free
        self.n_full = self.node_map.n_full
        #: full nodal warping = T @ free warping
        self.T = self.node_map.T

    # ------------------------------------------------------------------ #
    # Discretisation
    # ------------------------------------------------------------------ #
    @cached_property
    def _points(self) -> List[_Point]:
        mesh = self.mesh
        C_el = [mesh.element_stiffness(e) for e in range(len(mesh.elements))]
        Cd_el = [mesh.element_loss_stiffness(e) for e in range(len(mesh.elements))] if mesh.has_damping else None
        shift = self._stiffness_shift
        if shift is not None:
            C_el = [C + dC for C, dC in zip(C_el, shift)]
        if Cd_el is not None and self._loss_shift is not None:
            Cd_el = [C + dC for C, dC in zip(Cd_el, self._loss_shift)]
        S, Sd = self._element_rates if self.has_material_rates else (None, None)
        out = []
        for q in mesh.quadrature_points():
            dofs = (3 * q.nodes[:, None] + np.arange(3)[None, :]).ravel()
            e = q.element
            pt = self._point(q, dofs, C_el[e])
            if Cd_el is not None:
                pt.Cd = Cd_el[e]
                if self._dtype is not np.float64:
                    pt.C = pt.C0 = C_el[e] + 1j * Cd_el[e]
            if S is not None or Sd is not None:
                Ce = np.zeros((6, 6)) if S is None else S[e]
                if Sd is not None:
                    pt.Cd_x = Sd[e]
                    if self._dtype is not np.float64:
                        Ce = Ce + 1j * Sd[e]
                pt.C0_x = Ce
                pt.C_x = Ce
            if self.taper_rates is not None:
                _taper_point(pt, self.taper_rates[q.nodes], self._turns.get(q.element))
            out.append(pt)
        mesh.thicken(out, self._rates, self.taper_rates, self._turns, self.angle_rates)
        return out

    def _point(self, q, dofs, C) -> _Point:
        """A point of element stiffness ``C``, which on a curved wall turns along the element."""
        mesh, e = self.mesh, q.element
        alpha = mesh.alpha_at(e, q.N)
        p = _Point(q, dofs, C if alpha == mesh.alpha[e] else mesh.element_stiffness(e, alpha), self._rates)
        p.alpha = alpha
        return p

    @cached_property
    def _energy_points(self) -> List[Any]:
        """What the strain energy is summed over: the quadrature points, then the mesh's
        ``corner_points``."""
        return [*self._points, *self.mesh.corner_points(self._rates, self.taper_rates, self._turns, self.angle_rates)]

    @property
    def has_material_rates(self) -> bool:
        """True when the material changes along the beam (``angle_rates``, ``stiffness_rates``
        or ``loss_stiffness_rates``)."""
        return any(r is not None for r in (self.angle_rates, self.wall_rates, self.stiffness_rates, self.loss_stiffness_rates))

    @cached_property
    def _element_rates(self) -> Tuple[Optional[npt.NDArray[np.float64]], Optional[npt.NDArray[np.float64]]]:
        """``(dC/dx, dC''/dx)`` per element (n_elements, 6, 6), section axes: what
        ``angle_rates`` turn (``layup_sensitivity.material_derivative``) plus
        ``stiffness_rates`` and ``loss_stiffness_rates``; None where nothing changes."""
        from anisotropic_section_model.solid.layup_sensitivity import material_derivative

        mesh = self.mesh
        n_el = len(mesh.elements)
        S = None if self.stiffness_rates is None else self.stiffness_rates.copy()
        Sd = None if self.loss_stiffness_rates is None else self.loss_stiffness_rates.copy()
        Ar = self.angle_rates
        if self.wall_rates is not None:                   # the plies turn about the beam with their walls
            S = np.zeros((n_el, 6, 6)) if S is None else S
            if mesh.has_damping and Sd is None:
                Sd = np.zeros((n_el, 6, 6))
            step = 1e-2
            J = np.subtract(*(bond_matrix_3d(material_axes(0.0, h, 0.0)) for h in (step, -step))) / (2.0 * step)
            for e in map(int, np.flatnonzero(self.wall_rates)):
                S[e] += self.wall_rates[e] * _symmetric(J @ mesh.element_stiffness(e))
                if Sd is not None:
                    Sd[e] += self.wall_rates[e] * _symmetric(J @ mesh.element_loss_stiffness(e))
        if Ar is not None:
            S = np.zeros((n_el, 6, 6)) if S is None else S
            walls = mesh.angle_stiffness_rates(Ar)
            if walls is not None:
                return S + walls, Sd
            damped = mesh.has_damping
            if damped and Sd is None:
                Sd = np.zeros((n_el, 6, 6))
            for e in range(n_el):
                mat = mesh.materials[mesh.material_ids[e]]
                tilt = 0.0 if mesh.tilt is None else mesh.tilt[e]
                for k, kind in enumerate(("angle", "tilt")):
                    if Ar[e, k] == 0.0:
                        continue
                    S[e] += Ar[e, k] * material_derivative(mat, mesh.theta[e], mesh.alpha[e], tilt, kind)
                    if Sd is not None and getattr(mat, "damping", None) is not None:
                        S_d = material_derivative(mat, mesh.theta[e], mesh.alpha[e], tilt, kind, loss=True)
                        Sd[e] += Ar[e, k] * S_d
        return S, Sd

    @cached_property
    def _rigid_fit(self) -> npt.NDArray[np.float64]:
        """``(6, n)``: the rigid motion ``c`` of a free warping vector, weighted by area."""
        D = self._matrices["D_modes"]
        return np.asarray(np.linalg.pinv(D.T @ self.node_map.restrict(self._full_modes), rcond=1e-12) @ D.T)

    @cached_property
    def _rigid_rates(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """The rates along a tapered beam of ``_rigid_fit`` and of the rigid motions ``_full_modes``, at fixed
        material point (central differences of moved stations)."""
        h = self._rate_step()
        ahead, behind = (self._moved(s * h) for s in (1.0, -1.0))
        return ((ahead._rigid_fit - behind._rigid_fit) / (2.0 * h), (ahead._full_modes - behind._full_modes) / (2.0 * h))

    @cached_property
    def _map_rate(self):
        """``S`` of ``SectionMesh.map_rate`` on a tapered section, or None."""
        return None if self.taper_rates is None else self.mesh.map_rate(self.taper_rates)

    def _load_rate(self, force: npt.NDArray[np.float64], rate: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """The rate along the beam of the work ``force . T(x) q`` on the unknowns ``q`` as nodal forces, for forces
        that change by ``rate`` at the nodes."""
        return rate if self._map_rate is None else rate + self._map_rate.T @ force

    def _moved(self, x: float, taper_rates: Optional[npt.NDArray[np.float64]] = None,
                nodes: Optional[npt.NDArray[np.float64]] = None) -> "SolidSectionAnalysis":
        """The station a distance ``x`` along the tapered beam, to first order: the nodes moved
        by ``x`` times their rates (or to ``nodes``), the ply angles turned by ``x`` times
        their ``angle_rates`` and each element's material changed by ``x`` times its
        ``stiffness_rates``, solved with ``taper_rates`` (default this section's) and the
        same curvature and material rates. Every rate taken by differencing moved
        stations goes through here, so a material that grades along the beam moves with it."""
        V = self.taper_rates if taper_rates is None else taper_rates
        if nodes is None:
            nodes = self.mesh.nodes if self.taper_rates is None else self.mesh.nodes + x * self.taper_rates
        k = self.initial_curvature
        moved: Dict[str, Any] = {"nodes": nodes}
        if self.wall_rates is not None:
            moved["alpha"] = [a + x * r for a, r in zip(self.mesh.alpha, self.wall_rates)]
        Ar = self.angle_rates
        if Ar is not None:
            moved["theta"] = [t + x * r for t, r in zip(self.mesh.theta, Ar[:, 0])]
            if np.any(Ar[:, 1]):
                tilt = [0.0] * len(self.mesh.elements) if self.mesh.tilt is None else self.mesh.tilt
                moved["tilt"] = [t + x * r for t, r in zip(tilt, Ar[:, 1])]
        mesh = self.mesh._with(**moved)                    # the laws of walls' corners move too
        an = SolidSectionAnalysis(mesh, initial_curvature=k if any(k) else None, taper_rates=V,
                                  angle_rates=Ar, wall_rates=self.wall_rates, stiffness_rates=self.stiffness_rates,
                                  loss_stiffness_rates=self.loss_stiffness_rates)
        for name, rate in (("_stiffness_shift", self.stiffness_rates), ("_loss_shift", self.loss_stiffness_rates)):
            base = getattr(self, name)
            if rate is not None or base is not None:
                setattr(an, name, (0.0 if base is None else base) + (0.0 if rate is None else x * rate))
        return an

    def _rate_step(self, fraction: float = 1e-3) -> float:
        """A step along the tapered beam over which the nodes move by ``fraction`` of the
        section's size, or the materials change by ``fraction`` of their stiffness, whichever
        comes first (central differences of moved stations, ``_moved``)."""
        span = self.mesh.size
        speed = 0.0
        if self.taper_rates is not None:
            speed = float(np.abs(self.taper_rates).max()) / span
        if self.angle_rates is not None:                  # a degree turns C by about C / 57
            speed = max(speed, float(np.abs(self.angle_rates).max()) * np.deg2rad(1.0))
        if self.wall_rates is not None:
            speed = max(speed, float(np.abs(self.wall_rates).max()) * np.deg2rad(1.0))
        for S in (self.stiffness_rates, self.loss_stiffness_rates):
            if S is not None:
                C = max(float(np.abs(self.mesh.element_stiffness(e)).max()) for e in range(len(self.mesh.elements)))
                speed = max(speed, float(np.abs(S).max()) / C)
        return fraction / max(speed, 1e-300)

    @classmethod
    def between(cls, start: SectionMesh, end: SectionMesh, distance: float,
                taper_order: int = 1) -> "SolidSectionAnalysis":
        """The tapered section midway between two meshes of the same topology ``distance``
        apart (``end`` further along ``x``): the mean mesh, with node rates
        ``(end - start) / distance``. The two meshes are inputs at one station, as for
        ``solid.taper.solid_section_taper``. Two meshes give no acceleration, so
        ``taper_order=2`` takes the nodes as moving linearly between them."""
        if distance <= 0.0:
            raise ValueError("distance must be positive")
        return cls(_middle(start, end), taper_rates=(end.nodes - start.nodes) / distance, taper_order=taper_order)

    @cached_property
    def _straight(self) -> "SolidSectionAnalysis":
        """The same mesh solved prismatic: its restrained warping and Benscoter data stand in
        for a tapered section's, as for ``SectionAnalysis.with_taper`` (curved and twisted as
        the section is), with the station's own material (a ``_moved`` station keeps its
        graded stiffness)."""
        k = self.initial_curvature
        st = SolidSectionAnalysis(self.mesh, initial_curvature=k if any(k) else None)
        st._stiffness_shift, st._loss_shift = self._stiffness_shift, self._loss_shift
        return st

    @cached_property
    def _held_angles(self) -> Optional["SolidSectionAnalysis"]:
        """The same walls with joints that keep their angles, where the mesh has joints that do not. ``None`` otherwise."""
        rigid = self.mesh._with_rigid_corners()
        if rigid is self.mesh:
            return None
        k = self.initial_curvature
        out = SolidSectionAnalysis(rigid, initial_curvature=k if any(k) else None)
        out._stiffness_shift, out._loss_shift = self._stiffness_shift, self._loss_shift
        return out

    @cached_property
    def _slight(self) -> "SolidSectionAnalysis":
        """This section with ``_SLIGHT`` times its change along the beam (nodes, angles, materials). What a
        response gains there, over ``_SLIGHT``, is its first-order change with the taper and no more."""
        def part(rates):
            return None if rates is None else _SLIGHT * rates

        k = self.initial_curvature
        an = SolidSectionAnalysis(self.mesh, initial_curvature=k if any(k) else None, taper_rates=part(self.taper_rates),
                                  angle_rates=part(self.angle_rates), wall_rates=part(self.wall_rates),
                                  stiffness_rates=part(self.stiffness_rates),
                                  loss_stiffness_rates=part(self.loss_stiffness_rates))
        an._stiffness_shift, an._loss_shift = self._stiffness_shift, self._loss_shift
        return an

    @cached_property
    def _full_modes(self) -> npt.NDArray[np.float64]:
        """Nodal warping (n_full, 6) of the rigid motions (see the module docstring)."""
        y, z = self.mesh.nodes[:, 0], self.mesh.nodes[:, 1]
        M = np.zeros((self.n_full, 6))
        one = self.mesh.translation
        M[0::3, 0] = one
        M[1::3, 1] = one
        M[2::3, 2] = one
        M[1::3, 3], M[2::3, 3] = -z, y
        M[0::3, 4] = z
        M[0::3, 5] = -y
        return M

    @cached_property
    def _matrices(self) -> Dict[str, Any]:
        nf = self.n_full
        e_r, e_c, e_v = [], [], []
        c_v = []
        Mv = []
        x_v = []
        R = np.zeros((nf, 6), dtype=self._dtype)
        L = np.zeros((nf, 6), dtype=self._dtype)
        A = np.zeros((6, 6), dtype=self._dtype)
        by_element: Dict[int, list] = {}
        for p in self._energy_points:
            by_element.setdefault(p.element, []).append(p)
        for pts in by_element.values():
            d = pts[0].dofs
            nd = d.size
            Ee = np.zeros((nd, nd), dtype=self._dtype)
            Ce = np.zeros((nd, nd), dtype=self._dtype)
            Me = np.zeros((nd, nd))
            Xe = np.zeros((nd, nd), dtype=self._dtype)
            for p in pts:
                CB = p.C @ p.B
                CZ = p.C @ p.Z
                w = p.weight
                Ee += w * p.B.T @ CB
                Ce += w * CB.T @ p.Nx
                R[d] += w * p.B.T @ CZ
                L[d] += w * p.Nx.T @ CZ
                A += w * p.Z.T @ CZ
                Me += w * np.kron(np.outer(p.N, p.N), np.eye(3))
                if self._rates is not None or self.taper_rates is not None:
                    Xe += w * p.Nx.T @ p.C @ p.Nx
            rr, cc = np.meshgrid(d, d, indexing="ij")
            e_r.append(rr.ravel())
            e_c.append(cc.ravel())
            e_v.append(Ee.ravel())
            c_v.append(Ce.ravel())
            Mv.append(Me.ravel())
            x_v.append(Xe.ravel())
        r, c = np.concatenate(e_r), np.concatenate(e_c)
        T = self.T
        E = T.T @ sp.csr_matrix((np.concatenate(e_v), (r, c)), shape=(nf, nf)) @ T
        Cx = T.T @ sp.csr_matrix((np.concatenate(c_v), (r, c)), shape=(nf, nf)) @ T
        M = sp.csr_matrix((np.concatenate(Mv), (r, c)), shape=(nf, nf))
        D_full = T.T @ (M @ self._full_modes)
        out = {"E": E.tocsr(), "Cx": Cx.tocsr(), "R": T.T @ R, "L": T.T @ L, "A": A,
               "D_modes": D_full}
        if self._rates is not None or self.taper_rates is not None:
            out["Mx"] = (T.T @ sp.csr_matrix((np.concatenate(x_v), (r, c)), shape=(nf, nf)) @ T).tocsr()
        return out

    @staticmethod
    def _independent(D: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """An orthonormal basis of the columns of ``D`` (a strip on ``z = 0`` has no ``g_x = z`` mode)."""
        U, sv, _ = np.linalg.svd(D, full_matrices=False)
        return U[:, sv > 1e-12 * sv[0]]

    def _saddle_matrix(self, D: npt.NDArray[np.float64]):
        m = self._matrices
        return sp.bmat([[m["E"], sp.csr_matrix(m["R"]), sp.csr_matrix(D)],
                        [sp.csr_matrix(m["R"].T), sp.csr_matrix(m["A"]), None],
                        [sp.csr_matrix(D.T), None, None]], format="csc")

    def _saddle(self, D: npt.NDArray[np.float64], with_psi: bool = True):
        m = self._matrices
        blocks = [[m["E"], sp.csr_matrix(m["R"]) if with_psi else None, sp.csr_matrix(D)]]
        if with_psi:
            blocks.append([sp.csr_matrix(m["R"].T), sp.csr_matrix(m["A"]), None])
            blocks.append([sp.csr_matrix(D.T), None, None])
        else:
            blocks = [[m["E"], sp.csr_matrix(D)], [sp.csr_matrix(D.T), None]]
        return spla.splu(sp.bmat(blocks, format="csc"))

    @cached_property
    def _solution(self) -> Dict[str, npt.NDArray[np.float64]]:
        with stage("anisotropic_section_model", "section_analysis") as rec:
            rec.set("stations", 1)
            m = self._matrices
            nd = self.n_dof
            D = self._independent(m["D_modes"])
            n_tot = nd + 6 + D.shape[1]
            Cx, L = m["Cx"], m["L"]

            if self._rates is None and self.taper_rates is None:
                lu = self._saddle(D)
                rhs1 = np.zeros((n_tot, 6))
                rhs1[nd:nd + 6] = T_RATE
                X1 = lu.solve(rhs1)
                W1, P1 = X1[:nd], X1[nd:nd + 6]

                rhs0 = np.zeros((n_tot, 6), dtype=self._dtype)
                rhs0[:nd] = -(Cx - Cx.T) @ W1 + L @ P1
                rhs0[nd:nd + 6] = np.eye(6) - L.T @ W1
                X0 = lu.solve(rhs0)
                W0, P0 = X0[:nd], X0[nd:nd + 6]
            elif self.taper_rates is not None and self.taper_order == 2:
                W0, P0, W1, P1 = self._tapered_solution_2(D)
            elif self.taper_rates is not None:
                W0, P0, W1, P1 = self._tapered_solution(D)
            else:
                W0, P0, W1, P1 = self._curved_solution(D)
            W0f, W1f = self.T @ W0, self.T @ W1

            flex = np.zeros((6, 6), dtype=self._dtype)
            for p in self._energy_points:
                Phi = self._phi(p, P0, W0f, W1f)
                flex += p.weight * Phi.T @ p.C @ Phi
            flex = 0.5 * (flex + flex.T)
            return {"W0": W0f, "W1": W1f, "P0": P0, "P1": P1, "flexibility": flex, "W0_free": W0}

    def _curved_solution(self, D: npt.NDArray[np.float64]):
        """Warping ``W0 = G`` and strains ``P0 = P`` per unit section force of a curved and
        twisted beam, the solution of

            E G + R P + D lam = -(Cx - Cx^T) G T + L P T + Mx G T^2,   R^T G + A P + L^T G T = I,
            D^T G = 0,

        with ``T = _rate_map(k)``, from the warping equation ``E g + R psi = -(Cx - Cx^T) g'
        + L psi' + Mx g''`` and ``g' = G F' = G T F``. For a straight beam ``T^2 = 0`` and this
        is the two-level solution. With initial rates ``T`` is not nilpotent (the forces turn
        with the frame), so the six columns couple; ``_solve_rate_system`` solves them
        together, one column at a time in the Schur basis of ``T``."""
        m = self._matrices
        nd = self.n_dof
        nD = D.shape[1]
        n_tot = nd + 6 + nD
        S = self._saddle_matrix(D)
        Cx, L, Mx = m["Cx"], m["L"], m["Mx"]
        N1 = sp.bmat([[-(Cx - Cx.T), sp.csr_matrix(L), None],
                      [sp.csr_matrix(-L.T), None, None],
                      [None, None, sp.csr_matrix((nD, nD))]], format="csr")
        N2 = sp.bmat([[Mx, None], [None, sp.csr_matrix((6 + nD, 6 + nD))]], format="csr")
        Tk = _rate_map(self._rates)
        J = np.zeros((n_tot, 6))
        J[nd:nd + 6] = np.eye(6)
        X = _solve_rate_system(S, N1, N2, Tk, J)
        G, P = X[:nd], X[nd:nd + 6]
        return G, P, G @ Tk, P @ Tk

    def _taper_matrices(self, untilted: bool = False) -> Dict[str, Any]:
        """The prismatic operators of the station (``B``, not ``B~``) and their rates along a
        tapered beam at fixed material point (``_taper_rates``, and the material's own rate
        ``_material_rate``), assembled as ``_matrices``.
        ``untilted`` uses each point's material stiffness before the fibre tilt (``C0``): the
        rates of the station's own prismatic section (``SectionSpectrum`` of a taper)."""
        nf, T = self.n_full, self.T
        keys = ("E0", "Cx0", "E_x", "Cx_x", "Mx_x", "M_x")
        vals: Dict[str, list] = {k: [] for k in keys}
        rows, cols = [], []
        R0, R_x, L_x = (np.zeros((nf, 6), dtype=self._dtype) for _ in range(3))
        A_x = np.zeros((6, 6), dtype=self._dtype)
        by_element: Dict[int, list] = {}
        for p in self._energy_points:
            by_element.setdefault(p.element, []).append(p)
        for pts in by_element.values():
            d = pts[0].dofs
            blk = {k: np.zeros((d.size, d.size), dtype=self._dtype) for k in keys}
            for p in pts:
                Z_x, B_x, Nx_x, w_x = _taper_rates(p)
                w, C, Z, B, Nx = p.weight, p.C0 if untilted else p.C, p.Z, p.B0, p.Nx
                CB, CZ, CN = C @ B, C @ Z, C @ Nx
                blk["E0"] += w * B.T @ CB
                blk["Cx0"] += w * B.T @ CN
                blk["E_x"] += w_x * B.T @ CB + w * (B_x.T @ CB + CB.T @ B_x)
                blk["Cx_x"] += w_x * B.T @ CN + w * B_x.T @ CN
                blk["Mx_x"] += w_x * Nx.T @ CN
                area = np.kron(np.outer(p.N, p.N), np.eye(3))
                blk["M_x"] += w_x * area
                if p.S is not None:
                    blk["M_x"] += w * (area @ p.S + p.S.T @ area)
                R0[d] += w * B.T @ CZ
                R_x[d] += w_x * B.T @ CZ + w * (B_x.T @ CZ + CB.T @ Z_x)
                L_x[d] += w_x * Nx.T @ CZ + w * CN.T @ Z_x
                if p.k is not None or p.S is not None:   # N_x / sqrt(g) moves with the point
                    blk["Cx_x"] += w * CB.T @ Nx_x
                    blk["Mx_x"] += w * (Nx_x.T @ CN + CN.T @ Nx_x)
                    L_x[d] += w * Nx_x.T @ CZ
                A_x += w_x * Z.T @ CZ + w * (Z_x.T @ CZ + CZ.T @ Z_x)
                Cr = _material_rate(p, untilted)
                if Cr is not None:                       # the material's own change
                    CrB, CrN, CrZ = Cr @ B, Cr @ Nx, Cr @ Z
                    blk["E_x"] += w * B.T @ CrB
                    blk["Cx_x"] += w * B.T @ CrN
                    blk["Mx_x"] += w * Nx.T @ CrN
                    R_x[d] += w * B.T @ CrZ
                    L_x[d] += w * Nx.T @ CrZ
                    A_x += w * Z.T @ CrZ
            rr, cc = np.meshgrid(d, d, indexing="ij")
            rows.append(rr.ravel())
            cols.append(cc.ravel())
            for k in keys:
                vals[k].append(blk[k].ravel())
        r, c = np.concatenate(rows), np.concatenate(cols)

        def full(k):
            return sp.csr_matrix((np.concatenate(vals[k]), (r, c)), shape=(nf, nf))

        out: Dict[str, Any] = {k: (T.T @ full(k) @ T).tocsr() for k in ("E0", "Cx0", "E_x", "Cx_x", "Mx_x")}
        V = self.taper_rates
        assert V is not None
        modes_x = np.zeros((nf, 6))                      # the rigid motions follow the nodes
        modes_x[1::3, 3], modes_x[2::3, 3] = -V[:, 1], V[:, 0]
        modes_x[0::3, 4] = V[:, 1]
        modes_x[0::3, 5] = -V[:, 0]
        M = sp.csr_matrix(self._mass_matrix)
        out["D_modes_x"] = T.T @ (full("M_x") @ self._full_modes + M @ modes_x)
        out.update(R0=T.T @ R0, R_x=T.T @ R_x, L_x=T.T @ L_x, A_x=A_x,
                   area_x=(T.T @ full("M_x") @ T).tocsr())
        return out

    @cached_property
    def _mass_matrix(self) -> sp.csr_matrix:
        nf = self.n_full
        rows, cols, vals = [], [], []
        for p in self._points:
            d = p.dofs
            rr, cc = np.meshgrid(d, d, indexing="ij")
            rows.append(rr.ravel())
            cols.append(cc.ravel())
            vals.append((p.weight * np.kron(np.outer(p.N, p.N), np.eye(3))).ravel())
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nf, nf))

    @cached_property
    def _corner_squares(self) -> sp.csr_matrix:
        """``sum w dB^T C dB`` (n_full, n_full) of the mesh's further points of the strain energy, with
        ``dB = B~ - B``: second order in the taper, but times a stiffness that holds a corner."""
        out = sp.lil_matrix((self.n_full, self.n_full), dtype=self._dtype)
        for p in self._energy_points[len(self._points):]:
            dB = p.B - p.B0
            out[np.ix_(p.dofs, p.dofs)] += p.weight * dB.T @ p.C @ dB
        return out.tocsr()

    def _corner_terms(self, X0, Xx, Tk, n_tot: int):
        """What the mesh's further points of the strain energy (``corner_points``) change in
        ``_tapered_solution``: ``(K0, K1, rhs)`` to add.

        Their strain is held near zero by a large stiffness ``C``, so the reaction
        ``r = C eps`` is what stays finite, and terms of second order in the taper times
        ``C`` are not small. Along the beam ``(N_x^T r)' = N_x'^T r + N_x^T r'``, with ``r``
        the unknown solution's and ``r'`` that of the station's own prismatic solution ``X0``
        and its change ``Xx``, where the two large parts cancel exactly.
        """
        nd = X0.shape[0] - 6
        T = self.T.tocsr()
        rhs = np.zeros((n_tot, 6), dtype=self._dtype)
        G0, P0, Gx = X0[:nd], X0[nd:], Xx[:nd]
        K0 = sp.csr_matrix((n_tot, n_tot), dtype=self._dtype)
        K1 = K0.copy()

        def full(a, Z):                                      # (6, n_tot): on (g, psi)
            return sp.hstack([sp.csr_matrix(a), sp.csr_matrix(Z), sp.csr_matrix((6, n_tot - nd - 6))], format="csr")

        for p in self._energy_points[len(self._points):]:
            Z_x, B_x, N_x, _ = _taper_rates(p)
            t = T[p.dofs]
            b, b0, bx, n, nx = (sp.csr_matrix(op) @ t for op in (p.B, p.B0, B_x, p.Nx, N_x))
            C, Cr = p.weight * p.C, p.weight * _material_rate(p)
            zero = np.zeros((6, 6))
            left, turn = (sp.vstack([a.T, sp.csr_matrix((n_tot - nd, 6))], format="csr") for a in (n, nx))
            # take the reaction's rate off the unknown solution ...
            K0 = K0 + left @ sp.csr_matrix(C) @ full(bx, Z_x) + left @ sp.csr_matrix(Cr) @ full(b0, p.Z)
            K1 = K1 - left @ sp.csr_matrix(C) @ full(nx, zero) - left @ sp.csr_matrix(Cr) @ full(n, zero)
            # ... and give it as known
            e = b0 @ G0 + p.Z @ P0 + n @ G0 @ Tk
            ex = bx @ G0 + Z_x @ P0 + nx @ G0 @ Tk
            rhs += left @ (C @ ex + Cr @ e) - left @ (C @ ((b - b0) @ Gx))
            # the turning of N_x acts on the reaction as it is
            K0 = K0 - turn @ sp.csr_matrix(C) @ full(b - b0, zero)
            rhs += turn @ (C @ (n @ Gx))
        return K0, K1, rhs

    def _tapered_solution(self, D: npt.NDArray[np.float64]):
        """Warping and strains per unit section force of a tapered section, to first order in
        the taper (``taper_rates``).

        Along a tapered beam the section's operators change with ``x`` at fixed material
        point, so the warping equation ``E g + R psi = -(Cx - Cx^T) g' + L psi' + Mx g''``
        gains ``Cx^T_x g + L_x psi + Mx_x g'`` from the integration by parts along the beam,
        and ``g' = (G T + G_x) F`` gains the change ``G_x`` of the section's own solution. The
        rates are those of ``_taper_rates``; ``G_x`` solves the prismatic system
        differentiated along ``x``. The station's own operators carry the fibre tilt and the
        in-plane drift ``B~ = B - R_t`` (``_taper_point``). Terms of second order in the
        taper are left out.
        """
        m, t = self._matrices, self._taper_matrices()
        nd = self.n_dof
        nD = D.shape[1]
        n_tot = nd + 6 + nD
        csr = sp.csr_matrix
        Rm = np.linalg.lstsq(m["D_modes"], D, rcond=None)[0]      # D = D_modes Rm, held along x
        D_x = t["D_modes_x"] @ Rm

        def saddle(E, R, A, Dd):
            return sp.bmat([[E, csr(R), csr(Dd)], [csr(R.T), csr(A), None], [csr(Dd.T), None, None]], format="csr")

        def first(Cx, L):
            return sp.bmat([[-(Cx - Cx.T), csr(L), None], [csr(-L.T), None, None],
                            [None, None, csr((nD, nD))]], format="csr")

        def second(Mx):
            return sp.bmat([[Mx, None], [None, csr((6 + nD, 6 + nD))]], format="csr")

        Tk = _rate_map(self._rates)
        J = np.zeros((n_tot, 6))
        J[nd:nd + 6] = np.eye(6)
        # the prismatic section at the station and its change along the beam
        S0, N10, N2 = saddle(t["E0"], t["R0"], m["A"], D), first(t["Cx0"], m["L"]), second(m["Mx"])
        X0 = _solve_rate_system(S0, N10, N2, Tk, J)
        S_x = saddle(t["E_x"], t["R_x"], t["A_x"], D_x)
        N1_x, N2_x = first(t["Cx_x"], t["L_x"]), second(t["Mx_x"])
        Xx = _solve_rate_system(S0, N10, N2, Tk, -(S_x @ X0) + N1_x @ X0 @ Tk + N2_x @ X0 @ Tk @ Tk)
        # the tapered station
        S, N1 = saddle(m["E"], m["R"], m["A"], D), first(m["Cx"], m["L"])
        K0 = sp.bmat([[-t["Cx_x"].T, csr(-t["L_x"]), None], [None, csr((6, 6)), None],
                      [None, None, csr((nD, nD))]], format="csr")
        K1 = second(t["Mx_x"])
        rhs = J + N1 @ Xx + 2.0 * N2 @ Xx @ Tk
        if len(self._energy_points) > len(self._points):
            dK0, dK1, drhs = self._corner_terms(X0[:nd + 6], Xx[:nd + 6], Tk, n_tot)
            K0, K1, rhs = K0 + dK0, K1 + dK1, rhs + drhs
        X = _solve_rate_system(S + K0, N1 + K1, N2, Tk, rhs)
        G, P = X[:nd], X[nd:nd + 6]
        self._check_taper(S0, N10, N2, X0, G)
        return G, P, G @ Tk + Xx[:nd], P @ Tk + Xx[nd:nd + 6]

    def _shape_rate(self) -> float:
        """How fast the section changes its shape along the tapered beam [1/length]: the largest
        rate of a material point over the section's half size, without the section's rigid motion.
        With ``taper_accelerations`` at least the root of the same measure of them."""
        rate = self._shape_change()
        if self.taper_accelerations is None:
            return rate
        flare = SolidSectionAnalysis(self.mesh, taper_rates=self.taper_accelerations)
        return max(rate, float(np.sqrt(flare._shape_change())))

    def _shape_change(self) -> float:
        """The largest ``taper_rates`` of a material point over the section's half size, without the
        section's rigid motion."""
        r = np.array([(p.y, p.z) for p in self._points])
        V = np.array([p.rate for p in self._points])
        r = r - r.mean(axis=0)
        V = V - V.mean(axis=0)
        turn = np.column_stack([-r[:, 1], r[:, 0]])
        V = V - turn * float(np.sum(turn * V) / np.sum(turn * turn))
        return float(np.linalg.norm(V, axis=1).max() / np.linalg.norm(r, axis=1).max())

    def _check_taper(self, S, N1, N2, X0: npt.NDArray[np.float64], G: npt.NDArray[np.float64]) -> None:
        """Warn where the taper is too fast for its expansion (R9 section 3.9).

        The tapered solve takes the warping as following the section, which holds while the
        section changes its shape slowly against its end effects. ``S``, ``N1``, ``N2`` and ``X0``
        are the prismatic station's system and solution, ``G`` the tapered warping. The slowest
        decay rate is found only where the taper's own warping has energy enough to matter."""
        if self._dtype is not np.float64:
            return                                       # the loss twin: its real section has been checked
        nd = G.shape[0]
        dG = G - X0[:nd]
        E = S[:nd, :nd]
        # P0 is the prismatic flexibility: the strains per unit section force
        share = np.einsum("ij,ij->j", dG, E @ dG) / np.abs(np.diag(X0[nd:nd + 6]))
        if share.max() < _TAPER_ENERGY:
            return
        rate = self._shape_rate()
        decay = _slowest_decay(S, N1, N2)
        if rate <= _TAPER_RATE * decay:
            return
        names = ", ".join(n for n, e in zip(("N", "M_y", "M_z", "V_y", "V_z", "T"), share) if e >= _TAPER_ENERGY)
        warnings.warn(
            f"the section changes its shape too fast along the beam for the solved taper: at {rate:.2g} per unit "
            f"length, against {decay:.2g} for its slowest end effect. Its compliances under {names} may be far too "
            "large. Use the prismatic section with solid_section_taper (or thin_walled.taper.section_taper) where ribs "
            "or webs hold the section's shape, and a shell model where nothing does (R9 section 3.9).",
            UserWarning, stacklevel=2)

    #: the operators ``_taper_jets`` differentiates along the beam
    _JET_KEYS = ("E", "Cx", "Mx", "R", "L", "A", "D_modes")
    #: step of ``_taper_jets``: the fraction of the section's size a node moves in one step
    _JET_STEP = 1e-2

    def _taper_jets(self) -> Dict[str, Tuple[Any, Any, Any]]:
        """The station's operators and their first and second rates along the tapered beam,
        at fixed material point: ``{key: (value, d/dx, d2/dx2)}`` for ``_JET_KEYS``.

        At ``x`` a node is at ``r + x r' + x^2 r''/2`` and moves at ``r' + x r''``, so the
        section there is this mesh moved to those positions and solved with those rates
        (``_taper_point``: the fibre tilt and the drift, the metric of a curved beam). Its
        operators are assembled exactly, on the same unknowns, and the rates are the
        five-point central differences of them at ``x = 0, +-h, +-2h``, with ``h`` moving the
        fastest node ``_JET_STEP`` of the section's size: the truncation is ``(h r'/a)^4``
        (1e-8 of a rate), the rounding ``eps / (h r'/a)^2`` (1e-12). Unlike
        ``_taper_rates`` the drift's and the tilt's own rates are in.
        """
        V = self.taper_rates
        assert V is not None
        Acc = self.taper_accelerations if self.taper_accelerations is not None else np.zeros_like(V)
        size = self.mesh.size
        speed = max(float(np.abs(V).max()), float(np.sqrt(np.abs(Acc).max() * size)))
        h = self._JET_STEP * size / speed
        vals: Dict[int, Dict[str, Any]] = {}
        for k in (-2, -1, 0, 1, 2):
            x = k * h
            if k == 0:
                mm = self._matrices
            else:
                moved = replace(self.mesh, nodes=self.mesh.nodes + x * V + 0.5 * x * x * Acc)
                ms = SolidSectionAnalysis(moved, initial_curvature=self.initial_curvature, taper_rates=V + x * Acc)
                ms._dtype = self._dtype                 # the loss twin's stations are complex too
                mm = ms._matrices
            vals[k] = {key: (sp.csr_matrix(mm[key]) if sp.issparse(mm[key]) else np.asarray(mm[key]))
                       for key in self._JET_KEYS}
        out = {}
        for key in self._JET_KEYS:
            f = {k: vals[k][key] for k in vals}
            d1 = (f[-2] - 8.0 * f[-1] + 8.0 * f[1] - f[2]) / (12.0 * h)
            d2 = (-f[-2] + 16.0 * f[-1] - 30.0 * f[0] + 16.0 * f[1] - f[2]) / (12.0 * h * h)
            out[key] = (f[0], d1, d2)
        return out

    def _tapered_solution_2(self, D: npt.NDArray[np.float64]):
        """Warping and strains per unit section force of a tapered section, to second order
        in the taper (``taper_order=2``, R9 section 3.6).

        With ``y = (g, psi, lam) = X(x) F(x)`` and ``F' = Tk F`` the warping equation of the
        tapered beam is ``S X - N1 (X' + X Tk) - N2 (X'' + 2 X' Tk + X Tk^2) = J`` at every
        ``x``, where ``S`` holds the integration-by-parts rates ``-Cx^T'``, ``-L'`` and ``N1``
        the rate ``Mx'`` (R9.7). With ``Sk[Y] = S Y - N1 Y Tk - N2 Y Tk^2``, the station's own
        operator, the slow solution is expanded in the number of ``x`` derivatives::

            X0 = Sk^-1 J,   X1 = Sk^-1 (N1 X0' + 2 N2 X0' Tk),
            X2 = Sk^-1 (N1 X1' + 2 N2 X1' Tk + N2 X0''),

        with ``X0'``, ``X0''`` and ``X1'`` from differentiating those equations along ``x``
        (the rates of ``_taper_jets``). ``X = X0 + X1 + X2`` and ``X' = X0' + X1'`` leave out
        third order. The first-order solve (``_tapered_solution``) is ``X0 + X1`` with the
        prismatic section's ``X0'``.
        """
        jets = self._taper_jets()
        nd = self.n_dof
        nD = D.shape[1]
        n_tot = nd + 6 + nD
        csr = sp.csr_matrix
        Rm = np.linalg.lstsq(jets["D_modes"][0], D, rcond=None)[0]       # D = D_modes Rm, held along x

        def saddle(E, R, A, Dm):
            Dd = Dm @ Rm
            return sp.bmat([[csr(E), csr(R), csr(Dd)], [csr(R.T), csr(A), None], [csr(Dd.T), None, None]],
                           format="csr")

        def first(Cx, L):
            return sp.bmat([[csr(-(Cx - Cx.T)), csr(L), None], [csr(-L.T), None, None],
                            [None, None, csr((nD, nD))]], format="csr")

        def second(Mx):
            return sp.bmat([[csr(Mx), None], [None, csr((6 + nD, 6 + nD))]], format="csr")

        def by_parts(Cx_x, L_x):
            return sp.bmat([[csr(-Cx_x.T), csr(-L_x), None], [None, csr((6, 6)), None],
                            [None, None, csr((nD, nD))]], format="csr")

        E, Cx, Mx, R, L, A, Dm = (jets[k] for k in self._JET_KEYS)
        S = saddle(E[0], R[0], A[0], Dm[0]) + by_parts(Cx[1], L[1])
        S_x = saddle(E[1], R[1], A[1], Dm[1]) + by_parts(Cx[2], L[2])
        S_xx = saddle(E[2], R[2], A[2], Dm[2])                         # + third rates: third order
        N1 = first(Cx[0], L[0]) + second(Mx[1])
        N1_x = first(Cx[1], L[1]) + second(Mx[2])
        N1_xx = first(Cx[2], L[2])
        N2, N2_x, N2_xx = second(Mx[0]), second(Mx[1]), second(Mx[2])
        Tk = _rate_map(self._rates)
        Tk2 = Tk @ Tk

        def sk_x(Y):
            return S_x @ Y - N1_x @ Y @ Tk - N2_x @ Y @ Tk2

        def sk_xx(Y):
            return S_xx @ Y - N1_xx @ Y @ Tk - N2_xx @ Y @ Tk2

        J = np.zeros((n_tot, 6))
        J[nd:nd + 6] = np.eye(6)
        inv = _RateSolver(S, N1, N2, Tk).solve
        X0 = inv(J)
        X0_x = -inv(sk_x(X0))
        X0_xx = -inv(sk_xx(X0) + 2.0 * sk_x(X0_x))
        X1 = inv(N1 @ X0_x + 2.0 * N2 @ X0_x @ Tk)
        X1_x = inv(N1_x @ X0_x + N1 @ X0_xx + 2.0 * (N2_x @ X0_x + N2 @ X0_xx) @ Tk - sk_x(X1))
        X2 = inv(N1 @ X1_x + 2.0 * N2 @ X1_x @ Tk + N2 @ X0_xx)
        X = X0 + X1 + X2
        t = self._taper_matrices()
        S0, N10 = saddle(t["E0"], t["R0"], A[0], Dm[0]), first(t["Cx0"], L[0])
        self._check_taper(S0, N10, N2, _solve_rate_system(S0, N10, N2, Tk, J), X[:nd])
        X_x = X0_x + X1_x
        G, P = X[:nd], X[nd:nd + 6]
        return G, P, G @ Tk + X_x[:nd], P @ Tk + X_x[nd:nd + 6]

    @staticmethod
    def _phi(p: _Point, P0, W0f, W1f) -> npt.NDArray[np.float64]:
        return p.Z @ P0 + p.B @ W0f[p.dofs] + p.Nx @ W1f[p.dofs]

    # ------------------------------------------------------------------ #
    # Stiffness
    # ------------------------------------------------------------------ #
    @property
    def flexibility(self) -> npt.NDArray[np.float64]:
        """Section compliance (6, 6): ``psi = flexibility @ F`` about the origin."""
        return self._solution["flexibility"].copy()

    @cached_property
    def _stiffness(self) -> npt.NDArray[np.float64]:
        K = np.linalg.inv(self._solution["flexibility"])
        return 0.5 * (K + K.T)

    @property
    def stiffness(self) -> npt.NDArray[np.float64]:
        """Timoshenko section stiffness (6, 6): ``F = stiffness @ psi``, order ``STRAINS``."""
        return self._stiffness.copy()

    @property
    def classical_stiffness(self) -> npt.NDArray[np.float64]:
        """Shear-rigid stiffness (4, 4) for ``[eps, kappa_y, kappa_z, phi]`` (inverse of the
        ``[N, M_y, M_z, T]`` flexibility block)."""
        K = np.linalg.inv(self._solution["flexibility"][np.ix_(CLASSICAL, CLASSICAL)])
        return 0.5 * (K + K.T)

    @cached_property
    def _pretwist_pair(self) -> Tuple[float, "SolidSectionAnalysis", "SolidSectionAnalysis"]:
        """``(h, plus, minus)``: this section twisted at ``+-h``, whose difference is ``pretwist_rate``."""
        kX, kY, kZ = self.initial_curvature
        if kZ:
            raise ValueError(f"this section was solved with its pretwist (initial_curvature k_Z = {kZ:g} 1/m): pretwist_rate "
                             "is the rate from a section without one")
        if self.taper_rates is not None:
            raise NotImplementedError("pretwist_rate of a section solved with taper_rates or material rates is not derived: "
                                      "solve it with initial_curvature=(0, 0, rate) as well")
        # central difference with k times the section size at 1e-4. The next term is not (k size)^2 but that over the
        # softest distortion of a closed cell, so the step is small; round-off is 1e-12 / 1e-4
        h = 1e-4 / float(np.abs(self.mesh.nodes).max())
        plus, minus = (SolidSectionAnalysis(self.mesh, initial_curvature=(kX, kY, s * h)) for s in (1.0, -1.0))
        return h, plus, minus

    @cached_property
    def _pretwist_rate(self) -> npt.NDArray[np.float64]:
        h, plus, minus = self._pretwist_pair
        R = (plus.stiffness - minus.stiffness) / (2.0 * h)
        return np.asarray(0.5 * (R + R.T))

    @property
    def pretwist_rate(self) -> npt.NDArray[np.float64]:
        """``dK/dk_Z`` (6, 6) at zero pretwist, on ``STRAINS``: the change of ``stiffness`` per unit
        rate [rad/m] at which the section turns about ``+Z`` of frame B (``initial_curvature``'s ``k_Z``),
        the warping solved for it (R9 section 3.10). Costs two solves the first time. For an isotropic
        section about its centroid the extension-twist entry is ``E (I_p - J_t)`` in size.
        """
        return self._pretwist_rate.copy()

    @cached_property
    def pretwist_softening(self) -> float:
        """``b`` [m^2] in ``G J / (1 + b k^2)``: how the torsional stiffness, shear free and extension and bending
        held, falls with a small twist ``k`` [rad/m] of the section (R9 section 3.10). Large on thin closed cells, whose
        walls bend as their stresses turn; negative where the twist stiffens. From the solves of ``pretwist_rate``."""
        h, plus, minus = self._pretwist_pair
        cl = [0, 1, 2, 5]
        J = [float(np.linalg.inv(np.linalg.inv(a.stiffness)[np.ix_(cl, cl)])[3, 3]) for a in (self, plus, minus)]
        return (J[0] - 0.5 * (J[1] + J[2])) / (h * h * J[0])

    @property
    def has_damping(self) -> bool:
        """True when a material of the mesh carries loss factors (``SolidMaterial.damping``)."""
        return bool(self.mesh.has_damping)

    @cached_property
    def _loss_twin(self) -> "SolidSectionAnalysis":
        """The same section solved with complex moduli ``C + i C''`` (the correspondence
        principle): every operator and solve is the elastic one in complex arithmetic."""
        twin = SolidSectionAnalysis(self.mesh, initial_curvature=self.initial_curvature,
                                    taper_rates=self.taper_rates, taper_accelerations=self.taper_accelerations,
                                    taper_order=self.taper_order, angle_rates=self.angle_rates, wall_rates=self.wall_rates,
                                    stiffness_rates=self.stiffness_rates,
                                    loss_stiffness_rates=self.loss_stiffness_rates)
        twin._stiffness_shift, twin._loss_shift = self._stiffness_shift, self._loss_shift
        twin._dtype = np.complex128
        twin._JET_STEP = self._JET_STEP
        return twin

    @cached_property
    def _loss_neighbours(self) -> Optional[Tuple[float, "SolidSectionAnalysis", "SolidSectionAnalysis"]]:
        """``(h, plus, minus)``: this section on the meshes of ``SectionMesh.loss_neighbours``, for which a
        loss is half the difference over ``h``."""
        found = self.mesh.loss_neighbours()
        if found is None:
            return None
        if self.loss_stiffness_rates is not None or self._stiffness_shift is not None:
            self.mesh.require("the damping of a section with loss stiffness rates")
        plus, minus = (SolidSectionAnalysis(mesh, initial_curvature=self.initial_curvature, taper_rates=self.taper_rates,
                                            angle_rates=self.angle_rates, wall_rates=self.wall_rates,
                                            stiffness_rates=self.stiffness_rates)
                       for mesh in found[1:])
        return found[0], plus, minus

    @cached_property
    def _damping(self) -> npt.NDArray[np.float64]:
        if self._loss_neighbours is not None:
            h, plus, minus = self._loss_neighbours
            return np.asarray((plus.stiffness - minus.stiffness) / (2.0 * h))
        D = np.ascontiguousarray(np.asarray(self._loss_twin._stiffness).imag)
        return 0.5 * (D + D.T)

    @property
    def damping_matrix(self) -> npt.NDArray[np.float64]:
        """Section loss stiffness (6, 6) on ``STRAINS``, about the origin (R16): under a harmonic
        beam strain ``psi`` the section forces are ``(stiffness + i damping_matrix) @ psi``.

        By the correspondence principle of linear viscoelasticity the section with complex
        moduli ``C* = C + i C''`` (each point's loss stiffness from ``SolidMaterial.damping``)
        is solved exactly as the elastic one, in complex arithmetic: warping, strains and
        flexibility, so the warping's own response to the loss is in. This is
        ``Im K(C + i C'')`` (R16.3); one material with one loss factor ``eta`` gives
        ``eta * stiffness`` exactly. ``stiffness`` stays the elastic one (``Re K*`` differs
        from it at second order in the loss factors). Curved, twisted and tapered sections
        carry their rates as the stiffness does. Zeros when no material is damped.
        """
        if not self.has_damping:
            return np.zeros((6, 6))
        return self._damping.copy()

    def strain_response(self, forces: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Generalised strains (6,) for section forces (6,) in order ``FORCES``."""
        return self._solution["flexibility"] @ np.asarray(forces, dtype=np.float64)

    def point_strains(self, forces: npt.ArrayLike) -> List[Tuple[int, float, float, npt.NDArray[np.float64]]]:
        """3D strains at the quadrature points for section forces ``forces`` (constant shear).

        Returns ``(element, y, z, strain (6,))`` with the strain in Voigt order
        ``[xx, yy, zz, yz, xz, xy]`` (engineering shear strains), section axes.
        """
        sol = self._solution
        f = np.asarray(forces, dtype=np.float64)
        P0, W0, W1 = sol["P0"] @ f, sol["W0"] @ f, sol["W1"] @ f
        return [(p.element, p.y, p.z, p.Z @ P0 + p.B @ W0[p.dofs] + p.Nx @ W1[p.dofs]) for p in self._points]

    def nodal_warping(self, forces: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Warping ``(g_x, g_y, g_z)`` at every node (n_nodes, 3) at ``x = 0`` for ``forces``."""
        return (self._solution["W0"] @ np.asarray(forces, dtype=np.float64)).reshape(-1, 3)

    # ------------------------------------------------------------------ #
    # Centres
    # ------------------------------------------------------------------ #
    @property
    def shear_centre(self) -> Tuple[float, float]:
        """Point ``(y, z)`` where a transverse force causes no twist."""
        F = self._solution["flexibility"]
        return float(-F[5, 4] / F[5, 5]), float(F[5, 3] / F[5, 5])

    @property
    def tension_centre(self) -> Tuple[float, float]:
        """Point ``(y, z)`` where an axial force causes no bending curvature."""
        F = self._solution["flexibility"]
        M = np.array([[-F[1, 2], F[1, 1]], [-F[2, 2], F[2, 1]]])
        y_t, z_t = np.linalg.solve(M, -np.array([F[1, 0], F[2, 0]]))
        return float(y_t), float(z_t)

    # ------------------------------------------------------------------ #
    # Torsional warping and E Gamma
    # ------------------------------------------------------------------ #
    @cached_property
    def _axial_modulus(self) -> List[float]:
        """Axial modulus ``E_x`` per element (``SectionMesh.axial_modulus``)."""
        return [self.mesh.axial_modulus(e) for e in range(len(self.mesh.elements))]

    @cached_property
    def _torsion_warping(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """Warping (n_full,) per unit twist rate and the coefficients ``c`` of its extension and
        bending parts ``c0 + c1 z - c2 y`` in the axial stiffness (removed: pole at the shear centre)."""
        if self.taper_rates is not None:
            return self._straight._torsion_warping
        m = self._matrices
        nd = self.n_dof
        # only the warping fields with no strain are fixed; g_x = y, z shear the section
        D = self._independent(m["D_modes"][:, :4])
        lu = self._saddle(D, with_psi=False)
        rhs = np.zeros(nd + D.shape[1])
        rhs[:nd] = -m["R"][:, 5]
        omega = self.T @ lu.solve(rhs)[:nd]
        G = np.zeros((3, 3))
        b = np.zeros(3)
        for p in self._points:
            Ex = self._axial_modulus[p.element]
            r = np.array([1.0, p.z, -p.y])
            om = p.N @ omega[p.dofs[0::3]]
            G += p.weight * Ex * np.outer(r, r)
            b += p.weight * Ex * r * om
        return omega, np.linalg.solve(G, b)

    def warping_function(self) -> npt.NDArray[np.float64]:
        """Torsional (axial) warping ``omega`` per unit twist rate at every node, about the shear
        centre and orthogonal to extension and bending in the axial stiffness."""
        omega, c = self._torsion_warping
        y, z = self.mesh.nodes[:, 0], self.mesh.nodes[:, 1]
        return omega[0::3] - (c[0] * self.mesh.translation + c[1] * z - c[2] * y)

    @property
    def warping_constant(self) -> float:
        """Vlasov warping stiffness ``E Gamma``: the axial energy of a unit warping gradient,
        the section relaxing in its own plane (``benscoter_stiffness[7, 7]``). It includes the
        warping through the wall thickness (secondary warping)."""
        return float(self._benscoter[0][7, 7])

    # ------------------------------------------------------------------ #
    # Restrained warping (Benscoter): the 7th beam DOF psi, warping amplitude
    # ------------------------------------------------------------------ #
    @cached_property
    def _omega_tilde(self) -> npt.NDArray[np.float64]:
        """Torsional warping (n_full,) about the shear centre, its extension and bending parts removed."""
        omega, c = self._torsion_warping
        return omega - self._full_modes[:, [0, 4, 5]] @ c

    @cached_property
    def _relaxed_gradient(self) -> npt.NDArray[np.float64]:
        """Warping (n_full,) that lets the section relax in its own plane (and in shear) under the
        axial strain ``N_x omega`` of a unit warping gradient ``psi'``: the Poisson contraction of
        restrained warping. Without it ``K[7, 7]`` would use the laterally constrained ``C_xx``."""
        if self.taper_rates is not None:
            return self._straight._relaxed_gradient
        m = self._matrices
        nd = self.n_dof
        om_free = self.node_map.restrict(self._omega_tilde)
        # only the strain-free fields are fixed (g_x = y, z would hold the shear strains)
        D = self._independent(m["D_modes"][:, :4])
        lu = self._saddle(D, with_psi=False)
        rhs = np.zeros(nd + D.shape[1])
        rhs[:nd] = -(m["Cx"] @ om_free)
        return self.T @ lu.solve(rhs)[:nd]

    def _benscoter_operator(self, p) -> npt.NDArray[np.float64]:
        """3D strains (6, 8) at a point per unit Benscoter strain ``[psi6, d, psi']`` (``BENSCOTER_STRAINS``)."""
        sol = self._solution
        G = np.zeros((6, 8))
        G[:, :6] = self._phi(p, sol["P0"], sol["W0"], sol["W1"]) @ self._stiffness
        if self.taper_rates is not None:
            # the restrained warping is the prismatic station's (as benscoter_stiffness):
            # its fields at the same material point, before the tilt and the drift
            G[:, 6:] = self._straight._warping_columns(_untapered(p))
        else:
            G[:, 6:] = self._warping_columns(p)
        return G

    def _warping_columns(self, p) -> npt.NDArray[np.float64]:
        """3D strains (6, 2) at a point per unit ``d`` and ``psi'`` (``_benscoter_operator``)."""
        om = self._omega_tilde[p.dofs]
        G = np.zeros((6, 2))
        # warping deviation d = psi - phi strains the section in shear; in a wall only the
        # primary warping: the through-thickness shear of the secondary warping is left out
        G[:, 0] = self._primary_shear(p, p.B @ om)
        # warping amplitude gradient psi' stretches it; the section relaxes in its own plane
        G[:, 1] = p.Nx @ om + p.B @ self._relaxed_gradient[p.dofs]
        return G

    def _primary_shear(self, p, strain: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """The strain (6,) of the warping deviation ``d`` with, in a wall, its through-thickness
        shear ``gamma_xn`` left out.

        Through a thin wall the torsional warping also varies linearly (secondary warping,
        ``d omega / d n = -r_t``). The wall's normals stay normal, so in restrained warping that
        part follows the twist rate, not the warping amplitude, and ``d`` does not strain the
        wall in through-thickness shear: ``S`` is the shear stiffness of the primary warping,
        as in the thin-walled engine. Keeping ``gamma_xn = -r_t d`` adds ``G t int r_t^2 ds`` to
        ``S`` (GB-003, #143). Elements of no wall (``SectionMesh.stations`` ``None``) keep it all.
        """
        if self.mesh.stations is None or p.element >= len(self.mesh.elements) or self.mesh.stations[p.element] is None:
            return strain                                     # the second: a joint's own strain
        es = np.array([np.cos(np.radians(p.alpha)), np.sin(np.radians(p.alpha))])
        out = strain.copy()
        g = strain[[_XY, _XZ]]                                # (gamma_xy, gamma_xz)
        out[[_XY, _XZ]] = es * (es @ g)                       # keep gamma_xs only
        return out

    @cached_property
    def _benscoter(self) -> Tuple[npt.NDArray[np.float64], float, npt.NDArray[np.float64]]:
        if self.taper_rates is not None:
            # the prismatic restrained warping with the tapered 6 x 6, as SectionAnalysis.with_taper
            K8, inertia, X = self._straight._benscoter
            K8 = K8.copy()
            K8[:6, :6] = self._stiffness
            return K8, inertia, X.copy()
        K8 = np.zeros((8, 8))
        X = np.zeros((len(GEOMETRIC_TERMS), 2))
        inertia = 0.0
        mesh = self.mesh
        cross = np.zeros(6)
        for p in self._points:
            G = self._benscoter_operator(p)
            CG = p.C @ G
            K8 += p.weight * G.T @ CG
            # d against the six beam strains with all of B omega (GB-006): the Saint-Venant
            # fields are energy-orthogonal to it, so a symmetric section has no twist-d term
            cross += p.weight * CG[:, :6].T @ (p.B @ self._omega_tilde[p.dofs])
            X += self._geometric_rows(p, CG[:, 6:])
            om = p.N @ self._omega_tilde[p.dofs[0::3]]
            inertia += p.weight * mesh.density(p.element) * om * om
        for p in self._energy_points[len(self._points):]:
            if p.is_law or p.holds:                           # not a wall's foot (R2 section 3.16), which takes ``gamma_xn`` only
                G = np.zeros((6, 8))
                G[:, :6] = self._phi(p, self._solution["P0"], self._solution["W0"], self._solution["W1"]) @ self._stiffness
                G[:, 7] = self._warping_columns(p)[:, 1]
                K8 += p.weight * G.T @ p.C @ G
        K8 = 0.5 * (K8 + K8.T)
        K8[:6, :6] = self._stiffness
        K8[:6, 6] = K8[6, :6] = cross
        if self._held_angles is not None:                     # else ``S`` is a small difference of large energies (R2 section 3.17)
            K8[6] = K8[:, 6] = self._held_angles._benscoter[0][6]
        return K8, float(inertia), X

    @property
    def benscoter_stiffness(self) -> npt.NDArray[np.float64]:
        """Restrained-warping section stiffness (8, 8), right-handed, about the origin.

        Strains ``BENSCOTER_STRAINS``: the Saint-Venant section of ``psi6`` plus the torsional
        warping ``omega`` (all three components, about the shear centre) times
        ``d = psi - phi``, with ``psi`` the warping amplitude. Then ``eps += N_x omega psi'``
        and ``eps += B omega d``. The order and meaning are those of
        ``ThinWalledSectionAnalysis.benscoter_stiffness``; here the warping also varies
        through the wall thickness (secondary warping). In an element of a wall
        (``SectionMesh.stations``) ``d`` does not strain the wall in through-thickness shear
        (``_primary_shear``), so ``K[6, 6]`` is the primary warping's ``S``, as in thin-wall
        theory. Its couplings with the six beam strains, ``K[:6, 6]``, take all of ``B omega``,
        to which the Saint-Venant fields are energy-orthogonal: without the through-thickness
        part they would pick up the Saint-Venant shear that turns round at wall ends and
        junctions, about 0.4 GJ on an I-beam (GB-006). The leading 6 x 6 block is
        ``stiffness``; ``K[7, 7]`` is ``warping_constant``.
        """
        return self._benscoter[0].copy()

    @property
    def warping_inertia(self) -> float:
        """Mass moment of the warping amplitude, ``int rho omega_x^2 dA`` per length."""
        return self._benscoter[1]

    @property
    def benscoter_geometric_terms(self) -> npt.NDArray[np.float64]:
        """Second-order terms (7, 2) per unit Benscoter strain ``[d, psi']``."""
        return self._benscoter[2].copy()

    # ------------------------------------------------------------------ #
    # 3D stresses over the section
    # ------------------------------------------------------------------ #
    def _mode_strain(self, p, mode_basis, modes: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Strain (6,) at a point under ``[q'; q]`` of a basis: ``N_x Phi q' + B Phi q``, and
        ``N_x Phi_x q`` where the basis' fields change along the beam (``fields_rate``)."""
        Phi = getattr(mode_basis, "fields", None)
        if Phi is None:
            raise ValueError("mode_basis carries no nodal fields: build it with solid_mode_basis or "
                             "SectionAnalysis.from_solid(mode_basis=)")
        if Phi.shape[0] != self.n_full:
            raise ValueError(f"mode_basis fields have {Phi.shape[0]} rows; the analysis has {self.n_full} "
                             "nodal values: it is the basis of another section")
        z = np.asarray(modes, dtype=np.float64).ravel()
        n = Phi.shape[1]
        if z.size != 2 * n:
            raise ValueError(f"modes must have {2 * n} amplitudes [q'; q], got {z.size}")
        Pe = Phi[p.dofs]
        Phi_x = getattr(mode_basis, "fields_rate", None)
        u_x = Pe @ z[:n]                        # U' = Phi q' + Phi_x q
        if Phi_x is not None:
            u_x = u_x + Phi_x[p.dofs] @ z[n:]
        return p.Nx @ u_x + p.B @ (Pe @ z[n:])

    def _state(self, p, forces: Optional[npt.ArrayLike], benscoter: Optional[npt.ArrayLike],
               hygrothermal=None, free_strain: Optional[npt.NDArray[np.float64]] = None,
               mode_basis=None, modes: Optional[npt.ArrayLike] = None) -> PointStress:
        if (mode_basis is None) != (modes is None):
            raise ValueError("a mode-basis state needs both mode_basis and modes ([q'; q])")
        if hygrothermal is not None:
            if hygrothermal.analysis is not self:
                raise ValueError("the hygrothermal response is of another analysis")
            if forces is None and benscoter is None and modes is None:
                forces = np.zeros(6)
        if sum(v is not None for v in (forces, benscoter, modes)) != 1:
            raise ValueError("give either section forces (6,), Benscoter strains (8,) or a mode-basis state (2n,)")
        if modes is not None:
            eps = self._mode_strain(p, mode_basis, modes)
        elif benscoter is not None:
            eps = self._benscoter_operator(p) @ np.asarray(benscoter, dtype=np.float64)
        else:
            sol = self._solution
            eps = self._phi(p, sol["P0"], sol["W0"], sol["W1"]) @ np.asarray(forces, dtype=np.float64)
        e = p.element
        C = p.C
        if hygrothermal is not None:
            if modes is not None:
                pass            # the beam's amplitudes already hold the thermal expansion
            elif hygrothermal.warping_rate is None:
                eps = eps + p.Z @ hygrothermal.free_strains + p.B @ hygrothermal.warping[p.dofs]
            else:   # tapered: the free beam's whole displacement and its rate
                eps = eps + p.B @ hygrothermal.warping[p.dofs] + p.Nx @ hygrothermal.warping_rate[p.dofs]
            if free_strain is None:
                free_strain = hygrothermal.free_strain_at(e, p.y, p.z, p.alpha)
                if p.Tb is not None:
                    free_strain = np.linalg.solve(p.Tb.T, free_strain)
            sig = C @ (eps - free_strain)
        else:
            sig = C @ eps
        th, al, ph = self.mesh.theta[e], p.alpha, self.mesh.tilt_of(e)
        s_mat = np.linalg.solve(bond_matrix_3d(material_axes(th, al, ph)), sig)
        s_wall = np.linalg.solve(bond_matrix_3d(material_axes(0.0, al, ph)), sig)
        return PointStress(e, float(p.y), float(p.z), eps, sig, s_mat, s_wall)

    def point_stresses(self, forces: Optional[npt.ArrayLike] = None,
                       benscoter: Optional[npt.ArrayLike] = None, hygrothermal=None,
                       mode_basis=None, modes: Optional[npt.ArrayLike] = None) -> List[PointStress]:
        """3D state at every quadrature point (``PointStress``).

        Give the right-handed section forces ``forces`` (6,), order ``FORCES``, for the
        Saint-Venant state (forces varying along the beam as with no distributed load, so
        the transverse shear and interlaminar stresses of the bending gradient are in), or
        the right-handed Benscoter strains ``benscoter`` (8,) for restrained warping.

        With ``hygrothermal`` (a ``hygrothermal`` response of this analysis) the free beam's
        state is added and the stress is ``C (eps - eps_T)``; ``strain`` is then the total
        strain. Without forces it is the residual (self-equilibrated) state of the free beam.

        On a beam of a mode basis give ``mode_basis`` (a ``solid.ModeBasis`` of this analysis with
        its ``fields``, in any frame, turned or not) and ``modes`` (2n,), its amplitudes
        ``[q'; q]`` at the station, instead of forces: the strain is ``N_x Phi q' + B Phi q``
        (plus ``N_x Phi_x q`` on a ``"rebuilt"`` basis of a tapered section).
        ``hygrothermal`` then takes off its free strain only, since the amplitudes of a beam
        loaded with ``ModeBasis.loads`` already hold the expansion. That is exact where the
        basis can take the free beam's warping (an isotropic section's does). On a laminated
        section it cannot in general: superpose instead the amplitudes less the free beam's
        (``free_strains`` as the rates of the first six, ``warping`` projected on ``fields``)
        and the free beam's own state (``hygrothermal`` alone).
        """
        if hygrothermal is None:
            return [self._state(p, forces, benscoter, mode_basis=mode_basis, modes=modes) for p in self._points]
        eps_T = hygrothermal.free_strain_points
        return [self._state(p, forces, benscoter, hygrothermal, eps_T[k], mode_basis, modes)
                for k, p in enumerate(self._points)]

    def stress_at(self, element: int, xi: float, eta: float, forces: Optional[npt.ArrayLike] = None,
                  benscoter: Optional[npt.ArrayLike] = None, hygrothermal=None,
                  mode_basis=None, modes: Optional[npt.ArrayLike] = None) -> PointStress:
        """3D state at natural coordinates ``(xi, eta)`` of a mesh element (as ``point_stresses``).

        On a ``SectionMesh.from_thin_walled`` mesh ``eta`` runs through the thickness, so a
        ply interface is at ``eta = +1`` of one row and ``eta = -1`` of the next.
        """
        q = _NaturalPoint(self.mesh, element, xi, eta)
        dofs = (3 * q.nodes[:, None] + np.arange(3)[None, :]).ravel()
        p = self._point(q, dofs, self.mesh.element_stiffness(element))
        if self.taper_rates is not None:
            _taper_point(p, self.taper_rates[q.nodes], self._turns.get(element))
        self.mesh.thicken([p], self._rates, self.taper_rates, self._turns, self.angle_rates)
        return self._state(p, forces, benscoter, hygrothermal, mode_basis=mode_basis, modes=modes)

    def hygrothermal(self, load):
        """Free beam strains, thermal section forces and residual state under a temperature
        and moisture change (``solid.hygrothermal``).

        Parameters
        ----------
        load : HygrothermalState, mapping, LinearSectionField or callable
            The change from the stress-free state (so a cure residual is
            ``T_service - T_stress_free``): one laminate-constitutive-model
            ``HygrothermalState`` everywhere; a state per material id; a
            ``thin_walled.hygrothermal.LinearSectionField`` (gradients ``(d/dy, d/dz)``); or
            ``load(element, (y, z))``. The materials' expansion coefficients are their
            ``SolidMaterial.hygrothermal``.

        Returns
        -------
        solid.hygrothermal.SolidHygrothermalResponse
            ``free_strains`` ``psi_T`` and ``forces = stiffness @ psi_T`` (engine frame, about
            the origin), so ``F = K (psi - psi_T)``; pass it to ``point_stresses``,
            ``stress_at`` or ``interface_stresses`` as ``hygrothermal=`` for the 3D stresses.

        Notes
        -----
        A curved or twisted section's free beam is constant in the turning frame and solves
        the same system on the curved operators (R14 section 3d). On a section solved with
        ``taper_rates`` the eigenstress changes along the beam as the section and its fibres
        move, and the free beam is solved to first order in the taper as a distributed load
        (R14 section 3f); the response then carries ``warping_rate``.
        """
        from anisotropic_section_model.solid.hygrothermal import solve

        return solve(self, load)

    # ------------------------------------------------------------------ #
    # Interlaminar stresses on ply interfaces
    # ------------------------------------------------------------------ #
    @cached_property
    def _row_neighbours(self) -> Dict[Tuple[int, int], int]:
        """Layered ``Q8`` rows: ``(e, +1)`` is the element on top of ``e`` (its edge ``eta = +1``,
        nodes 3-2), ``(e, -1)`` the one below (edge ``eta = -1``, nodes 0-1)."""
        mesh = self.mesh
        bottom, top = {}, {}
        for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
            if kind != "Q8":
                continue
            bottom[frozenset((int(conn[0]), int(conn[1])))] = e
            top[frozenset((int(conn[3]), int(conn[2])))] = e
        out = {}
        for key, e in top.items():
            f = bottom.get(key)
            if f is not None:
                out[(e, +1)] = f
                out[(f, -1)] = e
        return out

    def _same_ply(self, e: int, f: int) -> bool:
        m = self.mesh
        return (m.material_ids[e] == m.material_ids[f] and m.theta[e] == m.theta[f] and m.alpha[e] == m.alpha[f]
                and m.tilt_of(e) == m.tilt_of(f))

    def ply_interfaces(self) -> List[Tuple[int, int]]:
        """``(below, above)`` element pairs of a layered ``Q8`` mesh whose shared edge is a ply
        interface (a change of material, ply angle or wall direction)."""
        nb = self._row_neighbours
        return sorted((e, f) for (e, side), f in nb.items() if side == +1 and not self._same_ply(e, f))

    def _side_fit(self, e: int, eta_edge: float, xi: float, forces, benscoter, hygrothermal=None,
                  mode_basis=None, modes=None) -> Tuple[np.ndarray, np.ndarray]:
        """Interlaminar stresses (3,) of the ply below or above an interface, at the interface:
        a quadratic in the distance from it through the values at the Gauss lines of the two
        rows of that ply nearest the interface (a linear fit with one row), and the point."""
        rows = [e]
        f = self._row_neighbours.get((e, -int(eta_edge)))
        if f is not None and self._same_ply(e, f):
            rows.append(f)
        state = dict(forces=forces, benscoter=benscoter, hygrothermal=hygrothermal, mode_basis=mode_basis, modes=modes)
        p0 = self.stress_at(e, xi, eta_edge, **state)
        x0 = np.array([p0.y, p0.z])
        g = 1.0 / np.sqrt(3.0)
        d, v = [], []
        for r in rows:
            for eta in (-g, g):
                q = self.stress_at(r, xi, eta, **state)
                d.append(float(np.hypot(q.y - x0[0], q.z - x0[1])))
                v.append(q.interlaminar)
        d_arr, v_arr = np.asarray(d), np.asarray(v)
        coef = np.polyfit(d_arr, v_arr, min(d_arr.size - 1, 2))
        return coef[-1], x0

    def interface_stress(self, below: int, above: int, xi: float = 0.0, forces: Optional[npt.ArrayLike] = None,
                         benscoter: Optional[npt.ArrayLike] = None,
                         hygrothermal=None, mode_basis=None,
                         modes: Optional[npt.ArrayLike] = None) -> Tuple[float, float, np.ndarray]:
        """``(y, z, [sigma_nn, tau_sn, tau_xn])`` on the interface between elements ``below`` and
        ``above`` (``ply_interfaces``) at ``xi`` along it, in the wall axes of ``below``.

        Each ply's stresses are fitted through its two rows nearest the interface and taken to
        the interface; the two plies' values are averaged. With two rows per ply this is exact
        for the quadratic shear of a layered beam, where the raw edge values of the elements
        need six rows per ply for 2 %. ``hygrothermal`` adds the free beam's state, and
        ``mode_basis`` with ``modes`` replaces the forces (as ``point_stresses``).
        """
        a, x0 = self._side_fit(below, 1.0, xi, forces, benscoter, hygrothermal, mode_basis, modes)
        same = int(self.mesh.elements[below][3]) == int(self.mesh.elements[above][0])
        b, _ = self._side_fit(above, -1.0, xi if same else -xi, forces, benscoter, hygrothermal, mode_basis, modes)
        return float(x0[0]), float(x0[1]), 0.5 * (a + b)

    def interface_stresses(self, forces: Optional[npt.ArrayLike] = None, benscoter: Optional[npt.ArrayLike] = None,
                           xi: Sequence[float] = (0.0,),
                           hygrothermal=None, mode_basis=None,
                           modes: Optional[npt.ArrayLike] = None) -> List[Tuple[int, int, float, float, np.ndarray]]:
        """``interface_stress`` on every ply interface: ``(below, above, y, z, stresses)``."""
        out = []
        for e, f in self.ply_interfaces():
            for x in xi:
                y, z, s = self.interface_stress(e, f, x, forces=forces, benscoter=benscoter, hygrothermal=hygrothermal,
                                                 mode_basis=mode_basis, modes=modes)
                out.append((e, f, y, z, s))
        return out

    # ------------------------------------------------------------------ #
    # Second-order terms, axial quadrature and mass
    # ------------------------------------------------------------------ #
    @cached_property
    def geometric_terms(self) -> npt.NDArray[np.float64]:
        """Second-order section terms (7, 6) per unit section force, order ``GEOMETRIC_TERMS``
        (as ``ThinWalledSectionAnalysis.geometric_terms``), from the 3D stresses at ``x = 0``."""
        sol = self._solution
        H = np.zeros((len(GEOMETRIC_TERMS), 6))
        for p in self._points:
            H += self._geometric_rows(p, p.C @ self._phi(p, sol["P0"], sol["W0"], sol["W1"]))
        return H

    @staticmethod
    def _geometric_rows(p, s: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """Weighted ``GEOMETRIC_TERMS`` rows (7, n) at a point for stresses ``s`` (6, n)."""
        sxx, txz, txy = s[_XX], s[_XZ], s[_XY]
        y, z = p.y, p.z
        return p.weight * np.vstack([sxx, sxx * y, sxx * z, sxx * (y * y + z * z),
                                     txy, txz, txy * y + txz * z])

    @property
    def axial_points(self) -> npt.NDArray[np.float64]:
        """Quadrature ``(m, 3)`` of ``[y, z, k]`` with ``sum k f = int E_x f dA``."""
        return np.array([[p.y, p.z, p.weight * self._axial_modulus[p.element]] for p in self._points])

    @cached_property
    def mass_properties(self) -> Dict[str, float]:
        """Mass per length, mass centre and mass moments per length about the origin
        (keys as ``ThinWalledSectionAnalysis.mass_properties``)."""
        mesh = self.mesh
        t = dict(m=0.0, my=0.0, mz=0.0, yy=0.0, zz=0.0, yz=0.0)
        for p in self._points:
            w = p.weight * mesh.density(p.element)
            t["m"] += w
            t["my"] += w * p.y
            t["mz"] += w * p.z
            t["yy"] += w * p.z * p.z
            t["zz"] += w * p.y * p.y
            t["yz"] += w * p.y * p.z
        m = t["m"]
        return {"m": m, "y_m": t["my"] / m if m > 0 else 0.0, "z_m": t["mz"] / m if m > 0 else 0.0,
                "I_yy": t["yy"], "I_zz": t["zz"], "I_yz": t["yz"], "I_p": t["yy"] + t["zz"]}

    @property
    def principal_axes(self) -> Tuple[float, Tuple[float, float]]:
        """Principal angle and centroidal mass moments of the full 2D section.

        Same convention as ``ReducedBeamSection`` and ``SectionAnalysis.principal_axes``.
        """
        from anisotropic_section_model.geometry_to_properties import principal_axes_from_mass

        return principal_axes_from_mass(self.mass_properties)

    @property
    def principal_angle(self) -> float:
        return self.principal_axes[0]

    @property
    def principal_moments(self) -> Tuple[float, float]:
        return self.principal_axes[1]
