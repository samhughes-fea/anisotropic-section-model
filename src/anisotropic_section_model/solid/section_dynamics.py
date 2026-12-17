# anisotropic_section_model/solid/section_dynamics.py
"""Section terms of a rotating, prestressed beam: geometric stiffness and mass blocks.

A beam spinning at ``Omega = omega a`` (rad/s, unit axis ``a``) and analysed in the frame
that turns with it carries, at every material point, the inertia load
``-rho (Omega x (Omega x x) + 2 Omega x u_dot)``. Linearised about its steady state, with
the prestress ``sigma0`` that state holds, free motion obeys (R17)::

    M u_dd + G u_d + (K + K_sigma(sigma0) + K_soft) u = 0
    K_soft = int rho N^T W^2 N dA      (W = [Omega x]; negative semi-definite)
    G      = int 2 rho N^T W N dA      (skew)

On a section whose displacement is ``U(x) = Phi q(x)`` (``solid.mode_basis``) each term is
an integral over the section of the fields ``Phi``:

- ``K_sigma``: the prestress ``sigma0_ij`` works through the quadratic strain
  ``1/2 u_c,i u_c,j`` (summed over the components ``c``). With ``u_c,x`` from the beam's
  ``d/dx`` (``N_x`` on ``q'`` and, on a curved, twisted or tapered section, the frame's
  turning and the drift on ``q``) and ``u_c,y``, ``u_c,z`` the in-plane gradients on
  ``q``, the energy per unit length is ``1/2 [q'; q]^T K_sigma [q'; q]``, ``K_sigma``
  symmetric (2n, 2n) on the same rows as ``ModeBasis.stiffness``. It is linear in
  ``sigma0``: ``prestress_stiffness`` returns one matrix per stress state.
- ``K_soft`` and ``G``: both are sums of the mass split by displacement direction,
  ``J_kl = int rho Phi_k^T Phi_l dA`` (``mass_blocks``, (3, 3, n, n)), so
  ``K_soft = omega^2 (sum_kl a_k a_l J_kl - sum_k J_kk)`` and
  ``G = 2 omega sum_kl W_kl J_kl`` with ``W = [a x]``: the rotor axis is the beam code's,
  not the section's (``spin_softening``, ``gyroscopic``). ``a`` is a rotation vector: from
  the engine frame to B it maps as the rotation amplitudes do (``_D6[3:, 3:]``, the frames
  are mirror images), while the blocks' direction indices map as translations.

On the continuum these three terms are complete: the rotation-load stiffness of a beam
with rigid sections (the second-order rotation of its point masses under the centrifugal
force) is part of ``K_sigma`` of the centrifugal stresses plus ``K_soft``.

The section forces' share of ``sigma0`` is per unit section force (the Saint-Venant states
of ``SolidSectionAnalysis.point_stresses``); a load along the beam adds its own stresses at
zero section force (``SectionLoads.response``, R15), such as the in-plane centrifugal load.

Public names: ``prestress_stiffness``, ``mass_blocks``, ``spin_softening``, ``gyroscopic``.
"""

from __future__ import annotations

from typing import Any, Sequence

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from anisotropic_section_model.solid.section_analysis import _operators

__all__ = ["prestress_stiffness", "mass_blocks", "spin_softening", "gyroscopic"]

_XX, _YY, _ZZ, _YZ, _XZ, _XY = range(6)
#: Voigt index of the stress component ``sigma_ij`` (i, j in x, y, z)
_VOIGT = np.array([[_XX, _XY, _XZ], [_XY, _YY, _YZ], [_XZ, _YZ, _ZZ]])


def _gradient_operators(p):
    """``(Lq', Lq)`` (3 components, 3 directions, 3 m) at a point: ``u_c,i = Lq'[c, i] g'
    + Lq[c, i] g`` for the element's nodal field ``g`` (node-major ``g_x, g_y, g_z``)."""
    n = p.N.size
    B_plain = _operators(p.y, p.z, p.N, p.dN)[1]
    extra = p.B - B_plain                     # the frame's turning and the drift, in the d/dx rows
    rows = (_XX, _XY, _XZ)                    # the d/dx rows of u_x, u_y, u_z
    Lp = np.zeros((3, 3, 3 * n))
    Lq = np.zeros((3, 3, 3 * n))
    for c in range(3):
        Lp[c, 0] = p.Nx[rows[c]]
        Lq[c, 0] = extra[rows[c]]
        Lq[c, 1, c::3] = p.dN[0]
        Lq[c, 2, c::3] = p.dN[1]
    return Lp, Lq


def prestress_stiffness(analysis, fields: npt.ArrayLike, stresses: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Geometric stiffness ``K_sigma`` (s, 2n, 2n) of the fields under ``s`` stress states.

    ``fields`` (n_full, n) are nodal fields on the analysis' full nodal vector (engine axes,
    3 per node; ``ModeBasis.fields``). ``stresses`` (m, 6, s) are 3D stresses in section
    axes, Voigt ``[xx, yy, zz, yz, xz, xy]``, at the analysis' ``m`` quadrature points in
    their order (``point_stresses``, ``LoadResponse.stresses``). Each matrix is symmetric
    and adds ``1/2 [q'; q]^T K_sigma [q'; q]`` to the energy per unit length of the
    reference axis (module docstring). The operators are the analysis' own, so a curved,
    twisted or tapered section is handled as its stiffness is.
    """
    Phi = np.asarray(fields, dtype=np.float64)
    S = np.asarray(stresses, dtype=np.float64)
    pts = analysis._points
    if S.ndim == 2:
        S = S[:, :, None]
    if S.shape[:2] != (len(pts), 6):
        raise ValueError(f"stresses must be (m, 6, s) with m = {len(pts)} quadrature points, got {S.shape}")
    n = Phi.shape[1]
    ns = S.shape[2]
    m = len(pts)
    L = np.zeros((m, 3, 3, 2 * n))
    w = np.zeros(m)
    for k, p in enumerate(pts):
        Lp, Lq = _gradient_operators(p)
        Pe = Phi[p.dofs]
        L[k, :, :, :n] = Lp @ Pe
        L[k, :, :, n:] = Lq @ Pe
        w[k] = p.weight
    sig = S[:, _VOIGT, :] * w[:, None, None, None]               # (m, 3, 3, s): w sigma_ij
    Lr = L.reshape(m * 3, 3, 2 * n)
    out = np.empty((ns, 2 * n, 2 * n))
    for s in range(ns):
        Y = np.einsum("mij,mcjb->mcib", sig[:, :, :, s], L).reshape(m * 3, 3, 2 * n)
        K = np.einsum("pia,pib->ab", Lr, Y, optimize=True)
        out[s] = 0.5 * (K + K.T)
    return out


def mass_blocks(mass: Any, fields: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """``J`` (3, 3, n, n): ``J[k, l] = Phi_k^T M_s Phi_l``, the mass of the fields split by
    displacement direction, from the full nodal mass ``mass`` (``kron(M_s, I_3)``, sparse or dense) and the
    nodal fields (n_full, n). ``sum_k J[k, k]`` is the fields' mass matrix."""
    Phi = np.asarray(fields, dtype=np.float64)
    Ms = sp.csr_matrix(mass)[0::3, 0::3]
    comp = [Phi[c::3] for c in range(3)]
    J = np.empty((3, 3, Phi.shape[1], Phi.shape[1]))
    for k in range(3):
        MPk = Ms @ comp[k]
        for l in range(3):
            J[l, k] = comp[l].T @ MPk
    return J


def _axis(axis: Sequence[float]) -> npt.NDArray[np.float64]:
    a = np.asarray(axis, dtype=np.float64)
    if a.shape != (3,) or not np.linalg.norm(a) > 0.0:
        raise ValueError(f"axis must be a non-zero 3-vector, got {axis!r}")
    return a / np.linalg.norm(a)


def spin_softening(blocks: npt.ArrayLike, omega: float, axis: Sequence[float]) -> npt.NDArray[np.float64]:
    """``K_soft = omega^2 (sum_kl a_k a_l J_kl - sum_k J_kk)`` (n, n) from mass blocks ``J``
    (3, 3, n, n) for a spin ``omega`` [rad/s] about the unit ``axis`` in the blocks' axes:
    the stiffness ``int rho Phi^T W^2 Phi dA`` (negative semi-definite) on ``q``."""
    J = np.asarray(blocks, dtype=np.float64)
    a = _axis(axis)
    K = np.einsum("k,l,klij->ij", a, a, J) - np.einsum("kkij->ij", J)
    K = float(omega) ** 2 * K
    return 0.5 * (K + K.T)


def gyroscopic(blocks: npt.ArrayLike, omega: float, axis: Sequence[float]) -> npt.NDArray[np.float64]:
    """``G = 2 omega sum_kl W_kl J_kl`` (n, n, skew), ``W = [a x]``: the Coriolis matrix on
    ``q_dot`` of a spin ``omega`` about the unit ``axis`` in the blocks' axes."""
    J = np.asarray(blocks, dtype=np.float64)
    a = _axis(axis)
    W = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
    G = 2.0 * float(omega) * np.einsum("kl,klij->ij", W, J)
    return 0.5 * (G - G.T)
