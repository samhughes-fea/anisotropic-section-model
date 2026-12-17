# anisotropic_section_model/solid/mode_basis_derivative.py
"""Layup derivatives of a solid section's mode basis (B3, R8 section 3.12).

The beam basis of ``solid_mode_basis`` is built in four steps, each differentiated here
for one ply angle, tilt or thickness, so that the result is the derivative of the basis a
rebuilt section gives (what a beam model rebuilt at each design sees):

1. the plane-section fields ``P`` (rigid motions at the nodes), which a thickness moves;
2. the Saint-Venant warping ``W = [W0, W1]`` of the section (of its prismatic station
   when tapered), whose derivative is that of the section's solve (sections 3.5 and 3.9);
3. ``W`` less its ``G``-projection on ``P``, ``G`` the mass (or area) operator, and its
   ``G``-orthonormal basis by Gram-Schmidt in column order: on the kept columns that is
   the Cholesky QR ``E = F R^-1``, ``R^T R = F^T G F``, whose derivative is
   ``dR = triu*(R^-T dS R^-1) R`` (``triu*`` halving the diagonal) and
   ``dE = (dF - E dR) R^-1``;
4. the generalised matrices ``Phi^T X Phi`` of ``Phi = [P, E]`` with ``X`` each assembled
   operator, by the product rule with the operators' derivatives from the point rates
   (``operator_derivative``).

The stiffness and mass, the loss stiffness, the load vectors of thermal loads, the rates
along a tapered beam (of the matrices, the mass blocks and the load vectors), the mass
blocks and the geometric stiffness follow. A tapered load vector's rate is
``hygrothermal._tapered_load``'s central difference over the moved station, differentiated
at its held step.

The ``"spectral"`` basis adds the real and imaginary parts of decaying eigenvectors, whose
phase (and, at a repeated eigenvalue, whose basis) is the eigensolver's: a rebuilt
section's basis is not a smooth function of the layup, only its span is. Its Saint-Venant
block is the beam basis's; its decaying block ``E_d`` is differentiated in the parallel
transport of its span, ``E_d^T G dE_d = -E_d^T dG E_d / 2`` (no turn within the span), from
the eigenvectors' rates (``spectrum_derivative``'s bordered solve). A beam built on the
basis is the same for any basis of the span, so its responses' derivatives do not depend on
this choice; a rebuilt basis compares after its decaying fields are turned to these by an
orthogonal Procrustes fit. The solid-GBT basis (eigenvectors of the GBT problem) and the
geometric stiffness of prestress loads refuse until #344.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

Array = npt.NDArray[np.float64]


@dataclass(frozen=True)
class ModeBasisDerivative:
    """Derivatives of a ``ModeBasis`` (engine frame) for one layup parameter, field for field:
    ``stiffness`` (2n, 2n), ``mass`` (n, n), ``damping`` (2n, 2n or None), ``loads`` by name,
    ``stiffness_rate``, ``mass_rate``, ``load_rates`` and ``mass_blocks_rate`` (tapered, or
    None / empty), ``mass_blocks`` (3, 3, n, n) and ``fields`` (n_full, n), the derivative of
    ``Phi``; ``geometric`` (6, 2n, 2n) and ``load_geometric`` by name (2n, 2n) when asked for."""

    stiffness: Array
    mass: Array
    fields: Array
    mass_blocks: Array
    damping: Optional[Array] = None
    loads: Dict[str, Array] = field(default_factory=dict)
    stiffness_rate: Optional[Array] = None
    mass_rate: Optional[Array] = None
    load_rates: Dict[str, Array] = field(default_factory=dict)
    mass_blocks_rate: Optional[Array] = None
    geometric: Optional[Array] = None
    load_geometric: Dict[str, Array] = field(default_factory=dict)


def _kept(F: Array, G, scale: float) -> List[int]:
    """The columns ``_orthonormal_columns`` keeps (same loop, same tolerance)."""
    from anisotropic_section_model.solid.mode_basis import _RANK_TOL

    out: list = []
    kept: List[int] = []
    for j in range(F.shape[1]):
        f = F[:, j].copy()
        for _ in range(2):
            for q in out:
                f -= q * float(q @ (G @ f))
        nrm = float(np.sqrt(max(f @ (G @ f), 0.0)))
        if nrm > _RANK_TOL * scale:
            out.append(f / nrm)
            kept.append(j)
    return kept


def _plane_rate(V: Optional[Array], n_full: int) -> Array:
    """``d plane`` for nodes moving at ``V`` (zeros when they stay)."""
    dP = np.zeros((n_full, 6))
    if V is None:
        return dP
    vy, vz = V[:, 0], V[:, 1]
    dP[1::3, 3], dP[2::3, 3] = -vz, vy
    dP[0::3, 4] = vz
    dP[0::3, 5] = -vy
    return dP


def _gram(Phi: Array, X, dPhi: Array, dX) -> Array:
    """``d (Phi^T X Phi)``."""
    out = dPhi.T @ (X @ Phi)
    out = out + out.T
    if dX is not None:
        out = out + Phi.T @ (dX @ Phi)
    return 0.5 * (out + out.T)


def _blocks2(Ms, A: Array, B: Array) -> Array:
    """``J[l, k] = A_l^T Ms B_k`` (3, 3, n, n) with ``A_l`` the ``l``-th displacement rows."""
    J = np.empty((3, 3, A.shape[1], B.shape[1]))
    for k in range(3):
        MBk = Ms @ B[k::3]
        for l in range(3):
            J[l, k] = A[l::3].T @ MBk
    return J


def _assembled(an, rates, metric_kind: str):
    """``d`` of the full operators ``xx``, ``xs``, ``ss``, ``M`` (and the metric's) and of the loss
    operators, from the point rates (``_Operators.full``'s assembly, differentiated)."""
    from anisotropic_section_model.solid.operator_derivative import _form, _full

    d = _full(an, rates, False)
    mesh = an.mesh
    nf = an.n_full
    damped = bool(mesh.has_damping)
    rows: List[Any] = []
    cols: List[Any] = []
    vm: List[Any] = []
    va: List[Any] = []
    vd: Dict[str, List[Any]] = {"xx_d": [], "xs_d": [], "ss_d": []}
    for p, q in zip(an._points, rates):
        if not q.changes:
            continue
        r, c = np.meshgrid(p.dofs, p.dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        NN = np.kron(np.outer(p.N, p.N), np.eye(3))
        rho = float(mesh.materials[mesh.material_ids[p.element]].rho)
        dw = q.dw or 0.0
        vm.append((dw * rho * NN).ravel())
        va.append((dw * NN).ravel())
        if damped:
            Cd, dCd = p.Cd, q.dCd
            nd = p.dofs.size
            for k, (X, dXp, Y, dYp) in {"xx_d": (p.Nx, q.dNx, p.Nx, q.dNx), "xs_d": (p.Nx, q.dNx, p.B, q.dB),
                                         "ss_d": (p.B, q.dB, p.B, q.dB)}.items():
                vd[k].append(np.broadcast_to(_form(p.weight, X, Cd, Y, dw, dXp, dCd, dYp), (nd, nd)).ravel())
    rr = np.concatenate(rows) if rows else np.zeros(0, dtype=np.int64)
    cc = np.concatenate(cols) if cols else np.zeros(0, dtype=np.int64)

    def csr(v):
        return sp.csr_matrix((np.concatenate([np.ravel(x) for x in v]) if v else np.zeros(0), (rr, cc)),
                             shape=(nf, nf))

    out = {"xx": d["Mx"], "xs": d["Cx"].T.tocsr(), "ss": d["E"], "M": csr(vm)}
    out["metric"] = out["M"] if metric_kind == "M" else csr(va)
    if damped:
        for k, v in vd.items():
            out[k] = csr(v)
    return out


def _taper_assembled(an, rates):
    """``d`` of ``_Operators.rates`` (the operators' rates along a tapered beam)."""
    from anisotropic_section_model.solid.operator_derivative import _full

    d = _full(an, rates, True, untilted=True)
    mesh = an.mesh
    nf = an.n_full
    rows, cols, vm = [], [], []
    for p, q in zip(an._points, rates):
        if not q.changes or q.taper is None:
            continue
        r, c = np.meshgrid(p.dofs, p.dofs, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        rho = float(mesh.materials[mesh.material_ids[p.element]].rho)
        vm.append((q.taper[3] * rho * np.kron(np.outer(p.N, p.N), np.eye(3))).ravel())
    rr = np.concatenate(rows) if rows else np.zeros(0, dtype=np.int64)
    cc = np.concatenate(cols) if cols else np.zeros(0, dtype=np.int64)
    dM = sp.csr_matrix((np.concatenate(vm) if vm else np.zeros(0), (rr, cc)), shape=(nf, nf))
    return {"xx": d["Mx_x"], "xs": d["Cx_x"].T.tocsr(), "ss": d["E_x"], "M": dM}


def _work_rate(an, rates, tau, dtau):
    """``d (r_x, r_s)`` of ``int N_x^T tau``, ``int B^T tau`` over the points of ``an`` for the
    point rates ``rates`` and the eigenstress's rate ``dtau`` (n_points, 6), and
    ``d int Z^T tau`` (``hygrothermal._loads``)."""
    drx = np.zeros(an.n_full)
    drs = np.zeros(an.n_full)
    dfz = np.zeros(6)
    for p, q, t, dt in zip(an._points, rates, tau, dtau):
        if not (t.any() or dt.any()):
            continue
        dw = q.dw or 0.0
        dB = q.dB if q.dB is not None else 0.0 * p.B
        dNx = q.dNx if q.dNx is not None else 0.0 * p.Nx
        dZ = q.dZ if q.dZ is not None else 0.0 * p.Z
        np.add.at(drx, p.dofs, dw * (p.Nx.T @ t) + p.weight * (dNx.T @ t + p.Nx.T @ dt))
        np.add.at(drs, p.dofs, dw * (p.B.T @ t) + p.weight * (dB.T @ t + p.B.T @ dt))
        dfz += dw * (p.Z.T @ t) + p.weight * (dZ.T @ t + p.Z.T @ dt)
    return drx, drs, dfz


def _eigenstress_rate(an, rates, eps0, deps0):
    """``(tau, dtau)`` at the points of ``an``: ``tau = Tb C0 eps0`` (``C eps0`` when untilted),
    with the free strain before the tilt ``eps0`` changing by ``deps0`` (``hygrothermal._tilted``)."""
    tau = np.zeros((len(an._points), 6))
    dtau = np.zeros_like(tau)
    for k, (p, q) in enumerate(zip(an._points, rates)):
        e, de = eps0[k], deps0[k]
        if not (e.any() or de.any()):
            continue
        Tb = np.eye(6) if p.Tb is None else p.Tb
        C0 = p.C if p.Tb is None else p.C0
        tau[k] = Tb @ (C0 @ e) if p.Tb is not None else p.C @ e
        d = Tb @ (C0 @ de)
        if q.dC0 is not None:
            d = d + Tb @ (q.dC0 @ e)
        if q.dTb is not None:
            d = d + q.dTb @ (C0 @ e)
        dtau[k] = np.real(d)
    return tau, dtau


def _load_rate(an, load, param, rates, V, dC, dCd):
    """``d (r_x, r_s, f_z)`` of ``eigenstress_load`` and ``hygrothermal._loads``, and on a
    tapered section also ``d (r_x', r_s', f_z')``, the derivative of ``hygrothermal._tapered_load``'s rates along the beam
    (its central difference over the station moved at the taper's node rates, at a held step)."""
    import dataclasses

    from anisotropic_section_model.solid.hygrothermal import _coords, free_strain_at, point_state_function
    from anisotropic_section_model.solid.hygrothermal_derivative import free_strain_derivative
    from anisotropic_section_model.solid.operator_derivative import point_rates
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    mesh = an.mesh
    at = point_state_function(load, mesh)
    coords = _coords(mesh)
    eps0 = np.array([free_strain_at(mesh, at, p.element, p.y, p.z, coords) for p in an._points]).reshape(-1, 6)
    deps0 = free_strain_derivative(an, load, param, V)
    tau, dtau = _eigenstress_rate(an, rates, eps0, deps0)
    here = _work_rate(an, rates, tau, dtau)
    Vt = getattr(an, "taper_rates", None)
    if Vt is None:
        return here, None
    span = float(np.ptp(mesh.nodes, axis=0).max())
    h = 1e-3 * span / max(float(np.abs(Vt).max()), 1e-300)
    moved = []
    for sgn in (1.0, -1.0):
        ms = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + sgn * h * Vt),
                                  initial_curvature=an.initial_curvature, taper_rates=Vt)
        rs_ = point_rates(ms, dC, V, dCd=dCd)
        tau_s, dtau_s = _eigenstress_rate(ms, rs_, eps0, deps0)
        moved.append(_work_rate(ms, rs_, tau_s, dtau_s))
    rate = tuple((a - b) / (2.0 * h) for a, b in zip(moved[0], moved[1]))
    return here, rate


def _project_rate(W, dW, P, dP, G, dG):
    """``F = W - P (P^T G P)^-1 P^T G W`` (``mode_basis._project_out``) and its rate."""
    QGQ = P.T @ (G @ P)
    c = np.linalg.solve(QGQ, P.T @ (G @ W))
    dQGQ = dP.T @ (G @ P) + P.T @ (G @ dP) + P.T @ (dG @ P)
    dc = np.linalg.solve(QGQ, dP.T @ (G @ W) + P.T @ (dG @ W) + P.T @ (G @ dW) - dQGQ @ c)
    return W - P @ c, dW - dP @ c - P @ dc


def _cholesky_rate(F, dF, G, dG):
    """The ``G``-orthonormal ``E = F R^-1`` of Gram-Schmidt in column order (``R^T R = F^T G F``)
    and its rate ``dE = (dF - E dR) R^-1``, ``dR = triu*(R^-T dS R^-1) R``."""
    S = F.T @ (G @ F)
    S = 0.5 * (S + S.T)
    R = np.linalg.cholesky(S).T                     # S = R^T R, R upper
    E = np.linalg.solve(R.T, F.T).T                 # F R^-1
    dS = dF.T @ (G @ F)
    dS = dS + dS.T + F.T @ (dG @ F)
    Ri = np.linalg.inv(R)
    X = Ri.T @ dS @ Ri
    Up = np.triu(X)
    Up[np.diag_indices_from(Up)] *= 0.5
    dR = Up @ R
    return E, (dF - E @ dR) @ Ri


def _spectral_columns(analysis, n_modes: int):
    """The complex fields behind the ``"spectral"`` basis' decaying columns, in
    ``mode_basis._spectral_fields``' order: ``[(lam, field (n_full,))]``; each gives its real
    part, then its imaginary part when ``lam`` is complex."""
    from anisotropic_section_model.solid.mode_basis import _SAME, _eigenspace
    from anisotropic_section_model.solid.spectrum import SectionSpectrum

    spec = SectionSpectrum(analysis, n_modes=n_modes)
    T = analysis.T
    lam_all, Z = spec._eigen
    n = spec.n
    seen: list = []
    partners: Dict[int, Any] = {}
    out: list = []
    for m in spec.modes:
        if abs(m.lam.imag) > _SAME * abs(m.lam) and any(abs(m.lam - np.conj(l)) <= _SAME * abs(l) for l in seen):
            continue
        seen.append(m.lam)
        key = next((i for i, l in enumerate(seen) if abs(m.lam - l) <= _SAME * abs(l)), len(seen) - 1)
        if key not in partners:
            k = sum(1 for o in spec.modes if abs(o.lam - m.lam) <= _SAME * abs(m.lam))
            js = np.where(np.abs(lam_all + m.lam) <= 1e-8 * abs(m.lam))[0]
            Vp = Z[:n, js] if js.size >= k else _eigenspace(spec, -m.lam, k)
            partners[key] = np.asarray(T @ Vp)
        partner = partners[key]
        out.append((complex(m.lam), np.asarray(m.phi).reshape(-1)))
        out += [(complex(-m.lam), partner[:, i]) for i in range(partner.shape[1])]
    return spec, out


def _spectral_rate(analysis, param, n_modes, Phi, W, dW, P, dP, G, dG):
    """``dE`` of the ``"spectral"`` basis (module docstring): the Saint-Venant block as the
    beam basis's, the decaying block in the parallel-transport gauge of its span."""
    from anisotropic_section_model.solid.end_zone_derivative import _eigen_rates, _pencil
    from anisotropic_section_model.solid.layup_sensitivity import _parameter_rates

    spec, fields = _spectral_columns(analysis, n_modes)
    st = spec.analysis
    got = _parameter_rates(st, param)
    lams = np.array([lam for lam, _ in fields], dtype=np.complex128)
    Fc = np.column_stack([f for _, f in fields])
    if got is None:
        dFc = np.zeros_like(Fc)
    else:
        _, _, rs, dTs = got
        ops, dops = _pencil(st, rs, dTs)
        _, dFc = _eigen_rates(st, ops, dops, lams, Fc, dTs)
    cols, dcols = [], []
    for j, lam in enumerate(lams):
        cols.append(Fc[:, j].real)
        dcols.append(dFc[:, j].real)
        if abs(lam.imag) > 1e-9 * abs(lam):
            cols.append(Fc[:, j].imag)
            dcols.append(dFc[:, j].imag)
    R, dR = np.column_stack(cols), np.column_stack(dcols)
    nw = W.shape[1]
    F, dF = _project_rate(np.hstack([W, R]), np.hstack([dW, dR]), P, dP, G, dG)
    norms = np.sqrt(np.maximum(np.einsum("ij,ij->j", F, G @ F), 1e-300))
    kept = _kept(F / norms, G, 1.0)
    kw = [j for j in kept if j < nw]
    kd = [j for j in kept if j >= nw]
    Ew, dEw = _cholesky_rate(F[:, kw], dF[:, kw], G, dG)
    Fd, dFd = F[:, kd], dF[:, kd]
    c = Ew.T @ (G @ Fd)
    dc = dEw.T @ (G @ Fd) + Ew.T @ (dG @ Fd) + Ew.T @ (G @ dFd)
    Ec, dEc = _cholesky_rate(Fd - Ew @ c, dFd - dEw @ c - Ew @ dc, G, dG)
    Ed0 = Phi[:, 6 + len(kw):]
    U = Ec.T @ (G @ Ed0)                            # Ed0 = Ec U, U orthogonal
    A = Ec.T @ (G @ dEc) + 0.5 * Ec.T @ (dG @ Ec)   # skew: the turn the transport removes
    dEd = (dEc - Ec @ A) @ U
    return np.hstack([dEw, dEd])


def _gradient_rates(p, q):
    """``d`` of ``section_dynamics._gradient_operators(p)`` for the point rate ``q``."""
    from anisotropic_section_model.solid.section_analysis import _XX, _XY, _XZ, _operators

    n = p.N.size
    dLp = np.zeros((3, 3, 3 * n))
    dLq = np.zeros((3, 3, 3 * n))
    if q.dB is None:
        return dLp, dLq
    dG = q.dG if q.dG is not None else np.zeros_like(p.dN)
    dextra = q.dB - _operators(0.0, 0.0, p.N, dG)[1]
    dNx = q.dNx if q.dNx is not None else np.zeros_like(p.Nx)
    for c, row in enumerate((_XX, _XY, _XZ)):
        dLp[c, 0] = dNx[row]
        dLq[c, 0] = dextra[row]
        dLq[c, 1, c::3] = dG[0]
        dLq[c, 2, c::3] = dG[1]
    return dLp, dLq


def _geometric_rate(an, Phi, dPhi, rates, S, dS):
    """``d prestress_stiffness(an, Phi, S)`` (s, 2n, 2n) for the point rates, ``dPhi`` and the
    stresses' rate ``dS`` (m, 6, s): ``sum_p w L^T sigma L`` by the product rule."""
    from anisotropic_section_model.solid.section_dynamics import _VOIGT, _gradient_operators

    n = Phi.shape[1]
    ns = S.shape[2]
    out = np.zeros((ns, 2 * n, 2 * n))
    for k, (p, q) in enumerate(zip(an._points, rates)):
        Lp, Lq = _gradient_operators(p)
        dLp, dLq = _gradient_rates(p, q)
        Pe, dPe = Phi[p.dofs], dPhi[p.dofs]
        L = np.concatenate([Lp @ Pe, Lq @ Pe], axis=2)                       # (3, 3, 2n)
        dL = np.concatenate([dLp @ Pe + Lp @ dPe, dLq @ Pe + Lq @ dPe], axis=2)
        w, dw = p.weight, q.dw or 0.0
        sig = S[k][_VOIGT]                                                   # (3, 3, s)
        dsig = dw * sig + w * dS[k][_VOIGT]
        sig = w * sig
        for s in range(ns):
            Y = np.einsum("ij,cjb->cib", sig[:, :, s], L)
            dK = np.einsum("cia,cib->ab", dL, Y)
            out[s] += dK + dK.T + np.einsum("cia,ij,cjb->ab", L, dsig[:, :, s], L)
    return 0.5 * (out + np.transpose(out, (0, 2, 1)))


def mode_basis_derivative(analysis, param, kind: str = "beam", n_modes: int = 0,
                          loads: Optional[Mapping[str, Any]] = None, *, geometric: bool = False,
                          prestress_loads: Optional[Mapping[str, Any]] = None) -> ModeBasisDerivative:
    """Exact derivative of ``solid_mode_basis(analysis, kind, loads=loads)`` for a ply angle,
    tilt or thickness ``param`` (engine frame; module docstring): the ``"beam"`` and
    ``"spectral"`` bases (``n_modes`` as ``solid_mode_basis``)."""
    from anisotropic_section_model.solid.layup_sensitivity import (_dphi, _fields_rate, _parameter_rates,
                                                                   material_derivative)
    from anisotropic_section_model.solid.mode_basis import (_Operators, _norm_scale, _project_out, _station,
                                                            solid_mode_basis)
    from anisotropic_section_model.solid.operator_derivative import point_rates

    if kind not in ("beam", "spectral"):
        raise NotImplementedError(f"the layup derivative of the {kind!r} basis (eigenvectors of the GBT "
                                  "problem) is not available yet (#344)")
    ops = _Operators(analysis)
    base = solid_mode_basis(analysis, kind, n_modes, loads=loads, geometric=geometric,
                            prestress_loads=prestress_loads)
    n = base.mass.shape[0]
    Phi = np.asarray(base.fields)
    got = _parameter_rates(analysis, param)
    if got is None:
        z2, z1 = np.zeros((2 * n, 2 * n)), np.zeros((n, n))
        return ModeBasisDerivative(z2, z1, np.zeros_like(Phi), np.zeros((3, 3, n, n)),
                                   None if base.damping is None else z2.copy(),
                                   {k: np.zeros(2 * n) for k in base.loads},
                                   None if base.stiffness_rate is None else z2.copy(),
                                   None if base.mass_rate is None else z1.copy(),
                                   {k: np.zeros(2 * n) for k in base.load_rates},
                                   None if base.mass_blocks_rate is None else np.zeros((3, 3, n, n)),
                                   None if base.geometric is None else np.zeros_like(base.geometric),
                                   {k: np.zeros_like(v) for k, v in base.load_geometric.items()})
    dC, V, rates, dT = got
    mesh = analysis.mesh
    dCd: Dict[int, Any] = {}
    if mesh.has_damping and dC:
        dCd = {e: material_derivative(mesh.materials[mesh.material_ids[e]], mesh.theta[e], mesh.alpha[e],
                                      mesh.tilt_of(e), param.kind, loss=True) for e in dC}
        rates = point_rates(analysis, dC, V, dCd=dCd)

    full = ops.full
    G = ops.metric
    metric_kind = "M" if G is full["M"] else "A"
    dX = _assembled(analysis, rates, metric_kind)
    dG = dX["metric"]

    # 1-2: the plane fields and the Saint-Venant warping (the station's when tapered)
    P = ops.plane
    dP = _plane_rate(V, analysis.n_full)
    st = _station(analysis)
    if st is analysis:
        _, fields, dfields = _fields_rate(analysis, rates, dT, dC, V)
    else:
        _, Vs, rs, dTs = _parameter_rates(st, param)
        _, fields, dfields = _fields_rate(st, rs, dTs, dC, Vs)
    W = np.hstack([fields[1], fields[2]])
    dW = np.hstack([dfields[1], dfields[2]])

    # 3: projection and orthonormalisation
    if kind == "beam":
        F, dF = _project_rate(W, dW, P, dP, G, dG)
        kept = _kept(_project_out(W, P, G), G, _norm_scale(_project_out(W, P, G), G))
        _, dE = _cholesky_rate(F[:, kept], dF[:, kept], G, dG)
    else:
        dE = _spectral_rate(analysis, param, int(n_modes), Phi, W, dW, P, dP, G, dG)
    dPhi = np.hstack([dP, dE])

    # 4: the generalised matrices
    def blocks(xx, xs, ss, dxx, dxs, dss):
        A = _gram(Phi, xx, dPhi, dxx)
        Bm = dPhi.T @ (xs @ Phi) + Phi.T @ (xs @ dPhi) + Phi.T @ (dxs @ Phi)
        Cm = _gram(Phi, ss, dPhi, dss)
        K = np.block([[A, Bm], [Bm.T, Cm]])
        return 0.5 * (K + K.T)

    dK = blocks(full["xx"], full["xs"], full["ss"], dX["xx"], dX["xs"], dX["ss"])
    dM = _gram(Phi, full["M"], dPhi, dX["M"])
    dKd = None
    if base.damping is not None:
        dKd = blocks(full["xx_d"], full["xs_d"], full["ss_d"], dX["xx_d"], dX["xs_d"], dX["ss_d"])
    Ms, dMs = sp.csr_matrix(full["M"])[0::3, 0::3], sp.csr_matrix(dX["M"])[0::3, 0::3]
    dJ = _blocks2(dMs, Phi, Phi) + _blocks2(Ms, dPhi, Phi) + _blocks2(Ms, Phi, dPhi)
    dloads: Dict[str, Array] = {}
    dload_rates: Dict[str, Array] = {}
    if loads:
        from anisotropic_section_model.solid.hygrothermal import _tapered_load, eigenstress_load

        for name, load in loads.items():
            (drx, drs, _), drate = _load_rate(analysis, load, param, rates, V, dC, dCd)
            if ops.tapered:
                _, _, _, (rx, rs, _), (rx1, rs1, _) = _tapered_load(analysis, load)
                assert drate is not None
                dload_rates[str(name)] = np.concatenate([dPhi.T @ rx1 + Phi.T @ drate[0],
                                                         dPhi.T @ rs1 + Phi.T @ drate[1]])
            else:
                rx, rs = eigenstress_load(analysis, load)
            dloads[str(name)] = np.concatenate([dPhi.T @ rx + Phi.T @ drx, dPhi.T @ rs + Phi.T @ drs])
    dKx = dMx = dJx = None
    if ops.tapered:
        r0 = ops.rates
        dr = _taper_assembled(analysis, rates)
        dKx = blocks(r0["xx"], r0["xs"], r0["ss"], dr["xx"], dr["xs"], dr["ss"])
        dMx = _gram(Phi, r0["M"], dPhi, dr["M"])
        Mxs, dMxs = sp.csr_matrix(r0["M"])[0::3, 0::3], sp.csr_matrix(dr["M"])[0::3, 0::3]
        dJx = _blocks2(dMxs, Phi, Phi) + _blocks2(Mxs, dPhi, Phi) + _blocks2(Mxs, Phi, dPhi)
    dgeo = None
    if geometric:
        if st is analysis:
            sol_fields, sol_dfields = fields, dfields
        else:
            _, sol_fields, sol_dfields = _fields_rate(analysis, rates, dT, dC, V)
        P0, W0f, W1f = sol_fields
        S = np.empty((len(analysis._points), 6, 6))
        dS = np.empty_like(S)
        for k, (p, q) in enumerate(zip(analysis._points, rates)):
            eps = analysis._phi(p, P0, W0f, W1f)
            S[k] = np.real(p.C @ eps)
            ds = p.C @ _dphi(analysis, p, q, sol_fields, sol_dfields)
            if q.dC is not None:
                ds = ds + q.dC @ eps
            dS[k] = np.real(ds)
        dgeo = _geometric_rate(analysis, Phi, dPhi, rates, S, dS)
    dload_geo: Dict[str, Array] = {}
    if prestress_loads:
        from anisotropic_section_model.solid.section_loads import SectionLoads
        from anisotropic_section_model.solid.section_loads_derivative import section_load_derivative

        solver = SectionLoads(analysis)
        for name, load in prestress_loads.items():
            r = solver.response(load)
            S1 = np.array([np.real(st[3]) for st in r.stresses])[:, :, None]
            dS1 = np.real(section_load_derivative(analysis, load, param).stresses)[:, :, None]
            dload_geo[str(name)] = _geometric_rate(analysis, Phi, dPhi, rates, S1, dS1)[0]
    return ModeBasisDerivative(dK, dM, dPhi, dJ, dKd, dloads, dKx, dMx, dload_rates, dJx, dgeo, dload_geo)


__all__ = ["ModeBasisDerivative", "mode_basis_derivative"]
