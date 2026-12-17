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
along a tapered beam and the mass blocks follow. The spectral and solid-GBT bases (built
on eigenvectors of the spectrum and of the GBT problem) and the tapered load vectors come
next in B3.3 and refuse until then.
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
    ``stiffness_rate`` and ``mass_rate`` (tapered, or None), ``mass_blocks`` (3, 3, n, n) and
    ``fields`` (n_full, n), the derivative of ``Phi``."""

    stiffness: Array
    mass: Array
    fields: Array
    mass_blocks: Array
    damping: Optional[Array] = None
    loads: Dict[str, Array] = field(default_factory=dict)
    stiffness_rate: Optional[Array] = None
    mass_rate: Optional[Array] = None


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


def _load_rate(an, load, param, rates, V):
    """``d (r_x, r_s)`` of ``eigenstress_load`` (untapered): the eigenstress's rate at each
    point as in ``hygrothermal_derivative``."""
    from anisotropic_section_model.solid.hygrothermal import _coords, free_strain_at, point_state_function
    from anisotropic_section_model.solid.hygrothermal_derivative import free_strain_derivative

    mesh = an.mesh
    at = point_state_function(load, mesh)
    coords = _coords(mesh)
    deps = free_strain_derivative(an, load, param, V)
    drx = np.zeros(an.n_full)
    drs = np.zeros(an.n_full)
    for p, q, de in zip(an._points, rates, deps):
        e0 = free_strain_at(mesh, at, p.element, p.y, p.z, coords)
        tau = p.C @ e0
        dtau = p.C @ de + (q.dC @ e0 if q.dC is not None else 0.0)
        if not (tau.any() or np.any(dtau)):
            continue
        dw = q.dw or 0.0
        dB = q.dB if q.dB is not None else 0.0 * p.B
        dNx = q.dNx if q.dNx is not None else 0.0 * p.Nx
        np.add.at(drx, p.dofs, dw * (p.Nx.T @ tau) + p.weight * (dNx.T @ tau + p.Nx.T @ dtau))
        np.add.at(drs, p.dofs, dw * (p.B.T @ tau) + p.weight * (dB.T @ tau + p.B.T @ dtau))
    return drx, drs


def mode_basis_derivative(analysis, param, kind: str = "beam",
                          loads: Optional[Mapping[str, Any]] = None) -> ModeBasisDerivative:
    """Exact derivative of ``solid_mode_basis(analysis, kind, loads=loads)`` for a ply angle,
    tilt or thickness ``param`` (engine frame; module docstring). Only the ``"beam"`` basis
    yet; a tapered section's ``loads`` refuse (B3.3)."""
    from anisotropic_section_model.solid.layup_sensitivity import (_fields_rate, _parameter_rates,
                                                                   material_derivative)
    from anisotropic_section_model.solid.mode_basis import (_Operators, _norm_scale, _project_out, _station,
                                                            solid_mode_basis)
    from anisotropic_section_model.solid.operator_derivative import point_rates

    if kind != "beam":
        raise NotImplementedError(f"the layup derivative of the {kind!r} basis (eigenvectors of the spectrum or "
                                  "of the GBT problem) is not available yet (B3.3)")
    ops = _Operators(analysis)
    if loads and ops.tapered:
        raise NotImplementedError("the layup derivative of a tapered section's load vectors is not available yet "
                                  "(B3.3)")
    base = solid_mode_basis(analysis, kind, loads=loads)
    n = base.mass.shape[0]
    Phi = np.asarray(base.fields)
    got = _parameter_rates(analysis, param)
    if got is None:
        z2, z1 = np.zeros((2 * n, 2 * n)), np.zeros((n, n))
        return ModeBasisDerivative(z2, z1, np.zeros_like(Phi), np.zeros((3, 3, n, n)),
                                   None if base.damping is None else z2.copy(),
                                   {k: np.zeros(2 * n) for k in base.loads},
                                   None if base.stiffness_rate is None else z2.copy(),
                                   None if base.mass_rate is None else z1.copy())
    dC, V, rates, dT = got
    mesh = analysis.mesh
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
    QGQ = P.T @ (G @ P)
    c = np.linalg.solve(QGQ, P.T @ (G @ W))
    dQGQ = dP.T @ (G @ P) + P.T @ (G @ dP) + P.T @ (dG @ P)
    dc = np.linalg.solve(QGQ, dP.T @ (G @ W) + P.T @ (dG @ W) + P.T @ (G @ dW) - dQGQ @ c)
    F = W - P @ c
    dF = dW - dP @ c - P @ dc
    kept = _kept(_project_out(W, P, G), G, _norm_scale(_project_out(W, P, G), G))
    F, dF = F[:, kept], dF[:, kept]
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
    dE = (dF - E @ dR) @ Ri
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
    if loads:
        from anisotropic_section_model.solid.hygrothermal import eigenstress_load

        for name, load in loads.items():
            rx, rs = eigenstress_load(analysis, load)
            drx, drs = _load_rate(analysis, load, param, rates, V)
            dloads[str(name)] = np.concatenate([dPhi.T @ rx + Phi.T @ drx, dPhi.T @ rs + Phi.T @ drs])
    dKx = dMx = None
    if ops.tapered:
        r0 = ops.rates
        dr = _taper_assembled(analysis, rates)
        dKx = blocks(r0["xx"], r0["xs"], r0["ss"], dr["xx"], dr["xs"], dr["ss"])
        dMx = _gram(Phi, r0["M"], dPhi, dr["M"])
    return ModeBasisDerivative(dK, dM, dPhi, dJ, dKd, dloads, dKx, dMx)


__all__ = ["ModeBasisDerivative", "mode_basis_derivative"]
