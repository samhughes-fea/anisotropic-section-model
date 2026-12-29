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

The general prestress of a beam is not a Saint-Venant state: under a mode-basis model the
prebuckling state ``[q0'; q0]`` holds warping, distortion and decaying fields too. Its
stresses are linear in the amplitudes, ``sigma0 = sum_i E_i sigma_i`` with ``sigma_i`` the
stresses of the unit state ``i`` of ``[q'; q]`` (``mode_stresses``), so ``K_sigma`` is a
third-order tensor on the basis (``geometric_tensor``, (2n, 2n, 2n), P2c of the response-mode
plan): ``K_sigma(E) = sum_i E_i T[i]``.

Brazier flattening is not in ``K_sigma``: it is the change of the bending strain's lever arm
when the section moves in its plane under a finite curvature (R11 section 3.4). For a field
``k`` with in-plane motion ``(d_y, d_z)`` the lever arm changes by ``g_k = (d_z, -d_y)``, and
``brazier_terms`` gives ``T = int g sigma dA`` (the stresses of the unit states) and
``Q = int E_x g g dA`` over the basis' non-rigid fields, as ``CrossSectionModes.brazier_tensor``
gives them for the GBT modes.

Public names: ``prestress_stiffness``, ``mass_blocks``, ``spin_softening``, ``gyroscopic``,
``mode_stresses``, ``geometric_tensor``, ``brazier_terms``.
"""

from __future__ import annotations

from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from anisotropic_section_model.solid.section_analysis import _operators

__all__ = ["prestress_stiffness", "prestress_operators", "mass_blocks", "spin_softening", "gyroscopic",
           "spin_operators", "load_operator", "mode_stresses", "geometric_tensor", "brazier_terms"]

_XX, _YY, _ZZ, _YZ, _XZ, _XY = range(6)
#: Voigt index of the stress component ``sigma_ij`` (i, j in x, y, z)
_VOIGT = np.array([[_XX, _XY, _XZ], [_XY, _YY, _YZ], [_XZ, _YZ, _ZZ]])


def _gradient_operators(p):
    """``(Lq', Lq)`` (3 components, 3 directions, 3 m) at a point: ``u_c,i = Lq'[c, i] g'
    + Lq[c, i] g`` for the element's nodal field ``g`` (node-major ``g_x, g_y, g_z``)."""
    n = p.N.size
    B_plain = _operators(p.y, p.z, p.N, p.dN)[1]
    B, Nx = p.plain if p.plain is not None else (p.B, p.Nx)
    extra = B - B_plain                       # the frame's turning and the drift, in the d/dx rows
    rows = (_XX, _XY, _XZ)                    # the d/dx rows of u_x, u_y, u_z
    Lp = np.zeros((3, 3, 3 * n))
    Lq = np.zeros((3, 3, 3 * n))
    for c in range(3):
        Lp[c, 0] = Nx[rows[c]]
        Lq[c, 0] = extra[rows[c]]
        Lq[c, 1, c::3] = p.dN[0]
        Lq[c, 2, c::3] = p.dN[1]
    return Lp, Lq


def _corner_forces(analysis, stresses: npt.NDArray[np.float64]) -> List[Tuple[Any, npt.NDArray[np.float64]]]:
    """``(point, force (6, s))`` of the mesh's further points of the strain energy (the corners of a
    ``WallMesh``) under the ``s`` stress states ``stresses`` (m, 6, s) of the walls (R2 (R2.35)).

    The walls' forces that a corner's law reads follow from the stresses of the end elements. The
    moments and couples on its turns follow from equilibrium of the walls' normals there."""
    held = analysis._energy_points[len(analysis._points):]
    if not held:
        return []
    pts = analysis._points
    of: Dict[int, list] = {}
    for k, p in enumerate(pts):
        of.setdefault(p.element, []).append(k)
    ns = stresses.shape[2]
    rest = np.zeros((analysis.n_full, ns))
    for k, p in enumerate(pts):
        rest[p.dofs] += p.weight * p.B.T @ stresses[k]
    # what each law reads from the walls
    reads = []
    for h in held:
        strain = np.zeros((6, ns))
        for end in h.reads:
            ks = [k for e in dict.fromkeys(e for e, *_ in end) for k in of[e]]
            J = np.vstack([pts[k].C @ np.hstack([pts[k].Z, pts[k].Nx, pts[k].B]) for k in ks])
            size = np.linalg.norm(J, axis=0)
            size[size == 0.0] = 1.0
            H = np.zeros((6, J.shape[1]))
            for e, xi, eta, part in end:
                q = analysis.mesh.ply_point(e, xi, eta, analysis._rates, analysis.taper_rates)
                H += part @ np.hstack([q.Z, q.Nx, q.B])
            strain += (H / size) @ np.linalg.lstsq(J / size, np.vstack([stresses[k] for k in ks]), rcond=1e-10)[0]
        strain[h.turns] = 0.0
        reads.append(strain)
    # force = own + G m, with m on the turns: from C with the turns eliminated
    own, by_turn = [], []
    for h, strain in zip(held, reads):
        a = h.turns
        G = np.zeros((6, len(a)))
        f = h.C @ strain
        if a:
            G = h.C[:, a] @ np.linalg.inv(h.C[np.ix_(a, a)])
            f = f - G @ f[a]
        own.append(f)
        by_turn.append(G)
    rows = np.unique(np.concatenate([h.dofs[h.normals] for h in held if h.normals] or [np.zeros(0, dtype=np.int64)]))
    if not rows.size:
        return list(zip(held, own))
    # the free motions of those normals alone (a normal keeps its length: its reaction does no work)
    T = analysis.T.tocsc()
    inside = np.zeros(analysis.n_full)
    inside[rows] = 1.0
    for end, *_ in analysis.mesh.hung():                         # a wall's end that hangs from a normal goes with it
        inside[3 * end:3 * end + 3] = 1.0
    touch = abs(T).sign()
    turns = np.flatnonzero(np.isclose(touch.T @ inside, np.asarray(touch.sum(axis=0)).ravel()))
    free = T[:, turns].T.tocsr()
    starts = np.cumsum([0, *(G.shape[1] for G in by_turn)])
    A, b = np.zeros((turns.size, int(starts[-1]))), -(free @ rest)
    for h, f, G, at in zip(held, own, by_turn, starts):
        full = np.zeros((analysis.n_full, 6))
        np.add.at(full, h.dofs, h.B.T)
        b -= free @ full @ f
        A[:, at:at + G.shape[1]] = free @ full @ G
    m = np.linalg.lstsq(A, b, rcond=1e-10)[0]
    return [(h, f + G @ m[at:at + G.shape[1]]) for h, f, G, at in zip(held, own, by_turn, starts)]


def _along_normals(mesh, forces: npt.NDArray[np.float64]) -> Dict[int, npt.NDArray[np.float64]]:
    """The work (s,) of nodal forces ``forces`` (n_full, s) as a normal's end draws in when it turns by one
    radian, per row of ``normal_rows``, times -2: the forces along it, and those on the wall ends that
    hang from it."""
    nodes = mesh.nodes
    out = {int(row): nodes[row] @ forces[3 * row + 1:3 * row + 3] for row in mesh.normal_rows()}
    for end, on, offset in mesh.hung():
        for row in on:
            out[row] = out[row] + offset @ forces[3 * end + 1:3 * end + 3] / len(on)
    return {row: along / float(nodes[row] @ nodes[row]) for row, along in out.items()}


def load_operator(mesh, force: npt.ArrayLike) -> sp.csr_matrix:
    """What a load ``force`` (n_nodes, 3) of fixed direction adds to the geometric stiffness of its stresses on
    the full nodal vector: on thin walls it also acts on the walls' normals, which draw in as they
    turn (R2 (R2.36)). Zero on a 2D mesh."""
    f = np.asarray(force, dtype=np.float64).reshape(-1, 1)
    diagonal = np.zeros(f.size)
    for row, along in _along_normals(mesh, f).items():
        diagonal[3 * row:3 * row + 3] = along
    return sp.diags(diagonal).tocsr()


def _prestressed_points(analysis, stresses: npt.NDArray[np.float64], corners=None):
    """``(dofs, Lq', Lq, w sigma (6, s))``, the gradients of ``_gradient_operators`` and the stress on
    them: at the quadrature points and, on thin walls (R2 (R2.35)),

    - at the walls' ends, whose strains the corners' laws read: a corner's force works through the
      quadratic part of those strains as a stress does;
    - on the walls' normals, which keep their length: the reaction that holds a normal is the
      stress through the thickness, and works through the quadratic part of that strain. The
      force on a wall's end that hangs from a face turns with the normal it hangs from;
    - at the quadrature points again, the stress on the strains that depend on those there (a
      curved wall's thickening, ``WallMesh.with_thickening``).

    ``corners`` gives the corners' forces where the states are known, in place of ``_corner_forces``."""
    mesh = analysis.mesh
    normals = mesh.normal_rows()
    internal = np.zeros((analysis.n_full, stresses.shape[2])) if normals.size else None
    pts = analysis._points
    works = mesh.with_thickening(pts, stresses * np.array([p.weight for p in pts])[:, None, None], analysis._rates)
    for k, p in enumerate(pts):
        if internal is not None:
            internal[p.dofs] += p.weight * p.B.T @ stresses[k]
        yield (p.dofs, *_gradient_operators(p), works[k])
    if internal is None:
        return
    for h, force in _corner_forces(analysis, stresses) if corners is None else corners:
        np.add.at(internal, h.dofs, h.B.T @ force)
        for end in h.reads:
            for e, xi, eta, H in end:
                p = mesh.ply_point(e, xi, eta, analysis._rates, analysis.taper_rates)
                yield (p.dofs, *_gradient_operators(p), H.T @ force)
    turn = np.zeros((3, 3, 3))
    turn[[0, 1, 2], 1, [0, 1, 2]] = 1.0                          # the normal's own motion, as one gradient
    for row, along in _along_normals(mesh, internal).items():
        dofs = 3 * row + np.arange(3)
        held = np.zeros((6, stresses.shape[2]))
        held[_YY] = -along
        yield dofs, np.zeros((3, 3, 3)), turn, held


def prestress_stiffness(analysis, fields: npt.ArrayLike, stresses: npt.ArrayLike,
                        fields_rate: Optional[npt.NDArray[np.float64]] = None) -> npt.NDArray[np.float64]:
    """Geometric stiffness ``K_sigma`` (s, 2n, 2n) of the fields under ``s`` stress states.

    ``fields`` (n_full, n) are nodal fields on the analysis' full nodal vector (engine axes,
    3 per node; ``ModeBasis.fields``). ``stresses`` (m, 6, s) are 3D stresses in section
    axes, Voigt ``[xx, yy, zz, yz, xz, xy]``, at the analysis' ``m`` quadrature points in
    their order (``point_stresses``, ``LoadResponse.stresses``). Each matrix is symmetric
    and adds ``1/2 [q'; q]^T K_sigma [q'; q]`` to the energy per unit length of the
    reference axis (module docstring). The operators are the analysis' own, so a curved,
    twisted or tapered section is handled as its stiffness is. ``fields_rate`` (n_full, n) is
    the fields' own rate along the beam (``ModeBasis.fields_rate``), or ``None``.
    """
    return _prestress_stiffness(analysis, fields, stresses, fields_rate)


def _prestress_stiffness(analysis, fields: npt.ArrayLike, stresses: npt.ArrayLike,
                         fields_rate: Optional[npt.NDArray[np.float64]] = None, corners=None) -> npt.NDArray[np.float64]:
    """``prestress_stiffness``, with the corners' forces ``corners`` if known (``_prestressed_points``)."""
    Phi = np.asarray(fields, dtype=np.float64)
    S = np.asarray(stresses, dtype=np.float64)
    pts = analysis._points
    if S.ndim == 2:
        S = S[:, :, None]
    if S.shape[:2] != (len(pts), 6):
        raise ValueError(f"stresses must be (m, 6, s) with m = {len(pts)} quadrature points, got {S.shape}")
    n = Phi.shape[1]
    ns = S.shape[2]
    at = list(_prestressed_points(analysis, S, corners))
    m = len(at)
    L = np.zeros((m, 3, 3, 2 * n))
    for k, (dofs, Lp, Lq, _) in enumerate(at):
        Pe = Phi[dofs]
        L[k, :, :, :n] = Lp @ Pe
        L[k, :, :, n:] = Lq @ Pe if fields_rate is None else Lq @ Pe + Lp @ fields_rate[dofs]
    sig = np.array([row for *_, row in at])[:, _VOIGT, :]         # (m, 3, 3, s): w sigma_ij
    Lr = L.reshape(m * 3, 3, 2 * n)
    out = np.empty((ns, 2 * n, 2 * n))
    for s in range(ns):
        Y = np.einsum("mij,mcjb->mcib", sig[:, :, :, s], L).reshape(m * 3, 3, 2 * n)
        K = np.einsum("pia,pib->ab", Lr, Y, optimize=True)
        out[s] = 0.5 * (K + K.T)
    return out


def mode_stresses(analysis, fields: npt.ArrayLike,
                  fields_rate: Optional[npt.NDArray[np.float64]] = None) -> npt.NDArray[np.float64]:
    """Stresses (m, 6, 2n) of the ``2n`` unit states of ``[q'; q]`` of the fields at the
    analysis' quadrature points: ``sigma = C (N_x Phi q' + B Phi q)`` in section axes, Voigt
    ``[xx, yy, zz, yz, xz, xy]``. ``fields`` (n_full, n) as for ``prestress_stiffness``. The
    point operators are the analysis' own (curved, twisted and tapered sections included);
    fields that change along the beam (``fields_rate``, as for ``prestress_stiffness``) add
    ``N_x Phi_x q`` to the strain."""
    Phi = np.asarray(fields, dtype=np.float64)
    if Phi.ndim != 2 or Phi.shape[0] != analysis.n_full:
        raise ValueError(f"fields must be (n_full, n) with n_full = {analysis.n_full}, got {Phi.shape}")
    out = np.empty((len(analysis._points), 6, 2 * Phi.shape[1]))
    for k, p in enumerate(analysis._points):
        Pe = Phi[p.dofs]
        on_q = p.B @ Pe if fields_rate is None else p.B @ Pe + p.Nx @ fields_rate[p.dofs]
        out[k] = np.real(p.C @ np.hstack([p.Nx @ Pe, on_q]))
    return out


def geometric_tensor(analysis, fields: npt.ArrayLike,
                     fields_rate: Optional[npt.NDArray[np.float64]] = None) -> npt.NDArray[np.float64]:
    """``T`` (2n, 2n, 2n): the geometric stiffness of the fields under each unit state of
    ``[q'; q]``. A prebuckling state ``E = [q0'; q0]`` adds ``1/2 [q'; q]^T (sum_i E_i T[i])
    [q'; q]`` to the energy per unit length; each ``T[i]`` is symmetric
    (``prestress_stiffness`` of ``mode_stresses``)."""
    Phi = np.asarray(fields, dtype=np.float64)
    # a unit state alone need not be in equilibrium, so the corners' forces come from its strains
    corners = []
    for h in analysis._energy_points[len(analysis._points):]:
        on_q = h.B @ Phi[h.dofs] if fields_rate is None else h.B @ Phi[h.dofs] + h.Nx @ fields_rate[h.dofs]
        corners.append((h, h.C @ np.hstack([h.Nx @ Phi[h.dofs], on_q])))
    return _prestress_stiffness(analysis, Phi, mode_stresses(analysis, Phi, fields_rate), fields_rate, corners).copy()


def brazier_terms(analysis, fields: npt.ArrayLike, skip: int = 6,
                  fields_rate: Optional[npt.NDArray[np.float64]] = None
                  ) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Brazier terms ``(T, Q)`` of the fields after the first ``skip`` (the plane-section
    motions): ``T`` (m, 2, 2n) ``= int g_k sigma_xx dA`` with ``sigma_xx`` of the unit states
    of ``[q'; q]`` (``mode_stresses``), ``Q`` (m, m, 2, 2) ``= int E_x g_k g_l dA``, where
    ``g_k = (d_z, -d_y)`` is the change of the bending lever arm by field ``k``'s in-plane
    motion and ``E_x`` the axial modulus with the in-plane stresses free. The curvature
    index is the engine's ``(kappa_y, kappa_z)``. Under a curvature ``kappa`` and
    amplitudes ``a`` of those fields the energy per unit length gains
    ``a_k kappa_c T[k, c] E + 1/2 Q[k, l, c, d] a_k a_l kappa_c kappa_d`` (R11 section 3.4)."""
    Phi = np.asarray(fields, dtype=np.float64)
    S = mode_stresses(analysis, Phi, fields_rate)
    D = Phi[:, int(skip):]
    m = D.shape[1]
    T = np.zeros((m, 2, S.shape[2]))
    Q = np.zeros((m, m, 2, 2))
    Ex = analysis._axial_modulus
    for k, p in enumerate(analysis._points):
        d = p.dofs
        g = np.stack([p.N @ D[d[2::3]], -(p.N @ D[d[1::3]])], axis=1)        # (m, 2)
        w = float(np.real(p.weight))
        T += w * np.einsum("kc,e->kce", g, S[k, _XX])
        Q += w * Ex[p.element] * np.einsum("kc,ld->klcd", g, g)
    return T, Q


def prestress_operators(analysis, stresses: npt.ArrayLike) -> Dict[str, sp.csr_matrix]:
    """The geometric stiffness of one stress state on the full nodal vector, sparse:
    ``{"xx", "xs", "ss"}`` (n_full, n_full), the blocks on ``g' g'``, ``g' g`` and ``g g``
    of ``1/2 [g'; g]^T K_sigma [g'; g]`` (``prestress_stiffness`` with every nodal motion
    as a field). ``stresses`` (m, 6) as for ``prestress_stiffness``. Used by
    ``SectionSpectrum(prestress=)``."""
    S = np.asarray(stresses, dtype=np.float64)
    pts = analysis._points
    if S.shape != (len(pts), 6):
        raise ValueError(f"stresses must be (m, 6) with m = {len(pts)} quadrature points, got {S.shape}")
    nf = analysis.n_full
    rows, cols = [], []
    vals: Dict[str, list] = {"xx": [], "xs": [], "ss": []}
    for dofs, Lp, Lq, row in _prestressed_points(analysis, S[:, :, None]):
        sig = row[:, 0][_VOIGT]                                      # w sigma_ij
        Lp2, Lq2 = Lp.reshape(9, -1), Lq.reshape(9, -1)
        Sg = np.kron(np.eye(3), sig)                                 # sum over components c of L_c^T sigma L_c
        r, c = np.meshgrid(dofs, dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        vals["xx"].append((Lp2.T @ Sg @ Lp2).ravel())
        vals["xs"].append((Lp2.T @ Sg @ Lq2).ravel())
        vals["ss"].append((Lq2.T @ Sg @ Lq2).ravel())
    r, c = np.concatenate(rows), np.concatenate(cols)
    return {k: sp.csr_matrix((np.concatenate(v), (r, c)), shape=(nf, nf)) for k, v in vals.items()}


def spin_operators(mass: Any, omega: float, axis: npt.ArrayLike, mesh=None) -> Tuple[sp.csr_matrix, sp.csr_matrix]:
    """``(K_soft, G)`` on the full nodal vector, sparse, from the full nodal mass
    ``kron(M_s, I_3)``: ``K_soft = omega^2 kron(M_s, a a^T - I)`` and the Coriolis matrix
    ``G = 2 omega kron(M_s, [a x])`` (skew) of a spin ``omega`` [rad/s] about the unit
    ``axis`` (section axes). With ``mesh`` the softening takes in the centrifugal load on a thin
    wall's normals (``load_operator``). Used by ``SectionSpectrum(spin=)``."""
    Ms = sp.csr_matrix(mass)[0::3, 0::3]
    a = _axis(axis)
    W = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
    om = float(omega)
    soft = (om ** 2 * sp.kron(Ms, np.outer(a, a) - np.eye(3))).tocsr()
    if mesh is not None and mesh.normal_rows().size:
        at = np.column_stack([np.zeros(len(mesh.nodes)), mesh.nodes]).ravel()
        soft = (soft + load_operator(mesh, -(soft @ at))).tocsr()
    return soft, (2.0 * om * sp.kron(Ms, W)).tocsr()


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


def _axis(axis: npt.ArrayLike) -> npt.NDArray[np.float64]:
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
