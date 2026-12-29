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
orthogonal Procrustes fit.

The ``"solid_gbt"`` basis orthonormalises five groups in order (axial warping, Poisson
warping, distortion, distortional warping, Poisson companions), each through its span only.
Each group's span is differentiated from a spanning set that changes smoothly (the axial
warping before its Lowdin turn, the distortional eigenvectors of the in-plane problem on the
complement of the rigid motions by their bordered solve, and the tangents of the axial
warping, rigid-body and torsion corrections and the companions' solve), and each group's
block in the parallel transport of its span, G-orthogonal to the plane fields and the groups
before it. A rebuilt basis compares after each group is turned by its own Procrustes fit.
A prestress load's geometric stiffness takes the load response's derivative
(``section_loads_derivative``).
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Dict, List, Mapping, Optional

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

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
    #: ``"engine"`` as ``mode_basis_derivative`` gives it; ``"B"`` in a
    #: ``SectionAnalysisDerivative`` (``ModeBasis.frame``)
    frame: str = "engine"

    def mapped(self, L: Array, frame: str, force_map: Optional[Array] = None) -> "ModeBasisDerivative":
        """The same derivative in ``frame``, mapped exactly as ``ModeBasis.mapped`` maps the
        basis (the map does not depend on the parameter)."""
        import dataclasses

        from anisotropic_section_model.solid.mode_basis import ModeBasis

        n = self.mass.shape[0]
        shell = ModeBasis(kind="", stiffness=self.stiffness, mass=self.mass, labels=("",) * n, supports={},
                          fields=self.fields, damping=self.damping, loads=self.loads,
                          stiffness_rate=self.stiffness_rate, mass_rate=self.mass_rate, load_rates=self.load_rates,
                          geometric=self.geometric, load_geometric=self.load_geometric,
                          mass_blocks=self.mass_blocks, mass_blocks_rate=self.mass_blocks_rate,
                          frame=self.frame)
        m = shell.mapped(L, frame, force_map=force_map)
        return dataclasses.replace(self, **{k: getattr(m, k) for k in (
            "stiffness", "mass", "fields", "mass_blocks", "damping", "loads", "stiffness_rate", "mass_rate",
            "load_rates", "mass_blocks_rate", "geometric", "load_geometric")}, frame=frame)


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
        rho = float(mesh.density(p.element))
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
        rho = float(mesh.density(p.element))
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
    span = mesh.size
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


# ---------------------------------------------------------------------- the solid-GBT basis
def _gbt_operators_rate(an, rates, dT):
    """``SolidCrossSectionModes._operators`` (tie-reduced) and their derivatives."""
    from anisotropic_section_model.solid.operator_derivative import _form

    nf = an.n_full
    keys = ("Exx", "Exd", "Kd", "Ax", "Md")
    rows, cols = [], []
    val: Dict[str, list] = {k: [] for k in keys}
    dval: Dict[str, list] = {k: [] for k in keys}
    for p, q in zip(an._points, rates):
        d = p.dofs
        nd = d.size
        b = {k: np.zeros((nd, nd)) for k in keys}
        db = {k: np.zeros((nd, nd)) for k in keys}
        xs, ys = np.arange(0, nd, 3), np.r_[np.arange(1, nd, 3), np.arange(2, nd, 3)]
        w, dw = p.weight, q.dw or 0.0
        C, dC = np.real(p.C), (None if q.dC is None else np.real(q.dC))
        dB = q.dB if q.dB is not None else None
        dNx = q.dNx if q.dNx is not None else None
        Bx, Nd, Bd = p.B[:, xs], p.Nx[:, ys], p.B[:, ys]
        dBx = None if dB is None else dB[:, xs]
        dNd = None if dNx is None else dNx[:, ys]
        dBd = None if dB is None else dB[:, ys]
        b["Exx"][np.ix_(xs, xs)] = w * Bx.T @ C @ Bx
        b["Exd"][np.ix_(xs, ys)] = w * Bx.T @ C @ Nd
        b["Kd"][np.ix_(ys, ys)] = w * Bd.T @ C @ Bd
        NN = np.outer(p.N, p.N)
        b["Ax"][np.ix_(xs, xs)] = w * C[0, 0] * NN
        b["Md"][np.ix_(ys, ys)] = w * np.kron(np.eye(2), NN)
        db["Exx"][np.ix_(xs, xs)] = _form(w, Bx, C, Bx, dw, dBx, dC, dBx)
        db["Exd"][np.ix_(xs, ys)] = _form(w, Bx, C, Nd, dw, dBx, dC, dNd)
        db["Kd"][np.ix_(ys, ys)] = _form(w, Bd, C, Bd, dw, dBd, dC, dBd)
        db["Ax"][np.ix_(xs, xs)] = (dw * C[0, 0] + (w * dC[0, 0] if dC is not None else 0.0)) * NN
        db["Md"][np.ix_(ys, ys)] = dw * np.kron(np.eye(2), NN)
        r, c = np.meshgrid(d, d, indexing="ij")
        rows.append(r.ravel())
        cols.append(c.ravel())
        for k in keys:
            val[k].append(b[k].ravel())
            dval[k].append(db[k].ravel())
    rr, cc = np.concatenate(rows), np.concatenate(cols)
    T = sp.csr_matrix(an.T)
    out, dout = {}, {}
    for k in keys:
        F = sp.csr_matrix((np.concatenate(val[k]), (rr, cc)), shape=(nf, nf))
        dF = sp.csr_matrix((np.concatenate(dval[k]), (rr, cc)), shape=(nf, nf))
        out[k] = (T.T @ F @ T).tocsr()
        red = T.T @ dF @ T
        if dT is not None:
            dTs = sp.csr_matrix(dT)
            red = red + dTs.T @ F @ T + T.T @ F @ dTs
        dout[k] = sp.csr_matrix(red)
    return out, dout


def _bordered(K, cols, rows, rhs):
    """Solve ``[[K, cols], [rows, 0]] [x; y] = rhs`` (sparse ``K``, dense borders)."""
    S = sp.bmat([[sp.csr_matrix(K), sp.csr_matrix(cols)], [sp.csr_matrix(rows), None]], format="csc")
    return spla.splu(S).solve(np.asarray(rhs, dtype=np.float64))


def _gbt_groups_rate(st, rates, dT, V, fields, dfields, n_modes: int):
    """The groups of the ``"solid_gbt"`` basis (``solid_mode_basis``) as spanning sets of full
    nodal fields with their rates, in the basis' order: axial warping, Poisson warping,
    distortion, distortional warping, Poisson companions. Each group enters the basis only
    through its span, so a set that spans it and changes smoothly will do (the eigenvectors
    without their max-entry scale, the axial warping before its Lowdin turn)."""
    from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
    from anisotropic_section_model.solid.layup_sensitivity import _dphi

    modes = SolidCrossSectionModes(st, max_modes=max(int(n_modes), 1))
    nf, nd = st.n_full, st.n_dof
    T = sp.csr_matrix(st.T)
    dTs = None if dT is None else sp.csr_matrix(dT)
    fr = (3 * st._free_nodes[:, None] + np.arange(3)[None, :]).ravel()
    j = np.arange(nd)
    x, yz = j[j % 3 == 0], j[j % 3 != 0]
    y, z = st.mesh.nodes[:, 0], st.mesh.nodes[:, 1]
    vy = np.zeros_like(y) if V is None else V[:, 0]
    vz = np.zeros_like(z) if V is None else V[:, 1]

    def full(X, dX):
        F = np.asarray(T @ X)
        dF = np.asarray(T @ dX)
        if dTs is not None:
            dF = dF + np.asarray(dTs @ X)
        return F, dF

    ops, dops = _gbt_operators_rate(st, rates, dT)
    A, dA = ops["Ax"], dops["Ax"]
    P0, W0f, W1f = fields
    dP0, dW0f, dW1f = dfields
    W0f, W1f, dW0f, dW1f = (np.real(a) for a in (W0f, W1f, dW0f, dW1f))
    # 1: the axial warping, off 1, y, z in the axial area metric
    W, dW = np.hstack([W0f, W1f])[fr], np.hstack([dW0f, dW1f])[fr]
    Wx, dWx = np.zeros_like(W), np.zeros_like(dW)
    Wx[x], dWx[x] = W[x], dW[x]
    R, dR = np.zeros((nf, 3)), np.zeros((nf, 3))
    R[0::3, 0], R[0::3, 1], R[0::3, 2] = 1.0, y, z
    dR[0::3, 1], dR[0::3, 2] = vy, vz
    Q, dQ = R[fr], dR[fr]
    has = modes._sv_axial[1]                            # the fields the basis takes, not round-off
    Om, dOm = _project_rate(Wx[:, has], dWx[:, has], Q, dQ, A, dA)
    Om_f, dOm_f = full(Om, dOm)
    # 2: the Poisson warping per unit strain spans the in-plane part of W0
    S, dS = W0f.copy(), dW0f.copy()
    S[0::3], dS[0::3] = 0.0, 0.0
    # 3: the distortional eigenvectors (rigid in-plane motions M-projected out of D)
    lam, Dm, _ = modes._modes
    lam, Dm = lam[:n_modes], Dm[:, :n_modes]
    K, M = ops["Kd"][yz][:, yz], ops["Md"][yz][:, yz]
    dK, dM = dops["Kd"][yz][:, yz], dops["Md"][yz][:, yz]
    Rf = np.zeros((nf, 3))
    Rf[1::3, 0], Rf[2::3, 1] = 1.0, 1.0
    Rf[1::3, 2], Rf[2::3, 2] = -z, y
    dRf = np.zeros((nf, 3))
    dRf[1::3, 2], dRf[2::3, 2] = -vz, vy
    Rr, dRr = Rf[fr][yz], dRf[fr][yz]
    # the eigenproblem on the M-orthogonal complement of the rigid in-plane motions (which a
    # curved section's in-plane stiffness does not leave free): K x - M Rr mu = lam M x
    MR = np.asarray(M @ Rr)
    X = Dm[yz] - Rr @ np.linalg.solve(Rr.T @ MR, MR.T @ Dm[yz])
    dX = np.zeros_like(X)
    nr = Rr.shape[1]
    for k in range(X.shape[1]):
        xk = X[:, k] / np.sqrt(X[:, k] @ (M @ X[:, k]))
        X[:, k] = xk
        Mx = M @ xk
        mu = np.linalg.solve(Rr.T @ MR, Rr.T @ (K @ xk))
        cols = np.hstack([-Mx[:, None], -MR])
        rows = np.vstack([Mx[None, :], MR.T])
        rhs = np.concatenate([-(dK @ xk - lam[k] * (dM @ xk)) + (dM @ Rr + M @ dRr) @ mu,
                              [-0.5 * (xk @ (dM @ xk))], -(dRr.T @ Mx + Rr.T @ (dM @ xk))])
        dX[:, k] = _bordered(K - lam[k] * M, cols, rows, rhs)[:-1 - nr]
    D0, dD0 = np.zeros((nd, X.shape[1])), np.zeros((nd, X.shape[1]))
    D0[yz], dD0[yz] = X, dX
    # 4: their axial warping, int u = 0 ...
    Exx, Exd = ops["Exx"][x][:, x], ops["Exd"][x][:, yz]
    dExx, dExd = dops["Exx"][x][:, x], dops["Exd"][x][:, yz]
    ones = np.ones(x.size)
    a, da = ops["Ax"][x][:, x] @ ones, dops["Ax"][x][:, x] @ ones
    Su = sp.bmat([[Exx, sp.csr_matrix(a[:, None])], [sp.csr_matrix(a[None, :]), None]], format="csc")
    luu = spla.splu(Su)
    su = luu.solve(np.vstack([-(Exd @ D0[yz]), np.zeros((1, D0.shape[1]))]))
    dSu_s = np.vstack([dExx @ su[:-1] + np.outer(da, su[-1]), da @ su[:-1]])
    dsu = luu.solve(np.vstack([-(dExd @ D0[yz] + Exd @ dD0[yz]), np.zeros((1, D0.shape[1]))]) - dSu_s)
    U0, dU0 = np.zeros_like(D0), np.zeros_like(D0)
    U0[x], dU0[x] = su[:-1], dsu[:-1]
    # ... less its axial and bending content, which moves to the rigid translations
    Qa = Q.T @ (A @ Q)
    c = np.linalg.solve(Qa, Q.T @ (A @ U0))
    dQa = dQ.T @ (A @ Q) + Q.T @ (dA @ Q) + Q.T @ (A @ dQ)
    dc = np.linalg.solve(Qa, dQ.T @ (A @ U0) + Q.T @ (dA @ U0) + Q.T @ (A @ dU0) - dQa @ c)
    U1, dU1 = U0 - Q @ c, dU0 - dQ @ c - Q @ dc
    ey, ez = np.zeros(nd), np.zeros(nd)
    ey[1::3], ez[2::3] = 1.0, 1.0
    D1 = D0 + np.outer(ey, c[1]) + np.outer(ez, c[2])
    dD1 = dD0 + np.outer(ey, dc[1]) + np.outer(ez, dc[2])
    # ... and the torsion of the rigid rotation, free of the Saint-Venant torsion shear
    K6 = np.real(st.stiffness)
    dflex = np.zeros((6, 6))
    for p, q in zip(st._points, rates):
        Ph = np.real(st._phi(p, P0, fields[1], fields[2]))
        dPh = np.real(_dphi(st, p, q, fields, dfields))
        C = np.real(p.C)
        dflex += (q.dw or 0.0) * Ph.T @ C @ Ph + p.weight * (dPh.T @ C @ Ph + Ph.T @ C @ dPh)
        if q.dC is not None:
            dflex += p.weight * Ph.T @ np.real(q.dC) @ Ph
    dflex = 0.5 * (dflex + dflex.T)
    dK6 = -K6 @ dflex @ K6
    rot, drot = np.zeros(nf), np.zeros(nf)
    rot[1::3], rot[2::3] = -z, y
    drot[1::3], drot[2::3] = -vz, vy
    om, dom = np.zeros(nf), np.zeros(nf)
    om[0::3] = (W0f @ K6[:, 5])[0::3]
    dom[0::3] = (dW0f @ K6[:, 5] + W0f @ dK6[:, 5])[0::3]
    rot, drot, om, dom = rot[fr], drot[fr], om[fr], dom[fr]
    of, dof = full(om[:, None], dom[:, None])
    of, dof = of[:, 0], dof[:, 0]
    Df, dDf = full(D1, dD1)
    Uf, dUf = full(U1, dU1)
    num, dnum = np.zeros(D1.shape[1]), np.zeros(D1.shape[1])
    den, dden = 0.0, 0.0
    for p, q in zip(st._points, rates):
        dd = p.dofs
        Z5, B, Nx, C, w = p.Z[:, 5], p.B, p.Nx, np.real(p.C), p.weight
        dZ5 = q.dZ[:, 5] if q.dZ is not None else 0.0 * Z5
        dB = q.dB if q.dB is not None else 0.0 * B
        dNx = q.dNx if q.dNx is not None else 0.0 * Nx
        dC = np.real(q.dC) if q.dC is not None else 0.0 * C
        dw = q.dw or 0.0
        sT = Z5 + B @ of[dd]
        dsT = dZ5 + dB @ of[dd] + B @ dof[dd]
        g = B @ Uf[dd] + Nx @ Df[dd]
        dg = dB @ Uf[dd] + B @ dUf[dd] + dNx @ Df[dd] + Nx @ dDf[dd]
        Cs = C @ sT
        dCs = dC @ sT + C @ dsT
        den += w * (Cs @ sT)
        dden += dw * (Cs @ sT) + w * (dCs @ sT + Cs @ dsT)
        num += w * (Cs @ g)
        dnum += dw * (Cs @ g) + w * (dCs @ g + Cs @ dg)
    beta = num / den
    dbeta = dnum / den - num * dden / den ** 2
    D = D1 - np.outer(rot, beta)
    dD = dD1 - np.outer(drot, beta) - np.outer(rot, dbeta)
    U = U1 - np.outer(om, beta)
    dU = dU1 - np.outer(dom, beta) - np.outer(om, dbeta)
    D_f, dD_f = full(D, dD)
    U_f, dU_f = full(U, dU)
    # 5: the Poisson companions of the axial fields, through their tangent solve
    axial, daxial = np.hstack([Om_f, U_f]), np.hstack([dOm_f, dU_f])
    comp, dcomp = _companions_rate(st, rates, dT, V, axial, daxial)
    return [(Om_f, dOm_f, "gbt_warping"), (S, dS, "gbt_poisson"), (D_f, dD_f, "gbt_distortion"),
            (U_f, dU_f, "gbt_distortional_warping"), (comp, dcomp, "poisson_companion")]


def _companions_rate(st, rates, dT, V, Fx, dFx):
    """``mode_basis._companions`` of the station and its derivative."""
    from anisotropic_section_model.solid.mode_basis import _Operators

    ops = _Operators(st)
    G0 = ops.metric
    dX = _assembled(st, rates, "M" if G0 is ops.full["M"] else "A")
    T = sp.csr_matrix(st.T)
    dTs = None if dT is None else sp.csr_matrix(dT)

    def red(F, dF):
        out = T.T @ dF @ T
        if dTs is not None:
            out = out + dTs.T @ F @ T + T.T @ F @ dTs
        return (T.T @ F @ T).tocsr(), sp.csr_matrix(out)

    Kss, dKss = red(ops.full["ss"], dX["ss"])
    Kxs, dKxs = red(ops.full["xs"], dX["xs"])
    G, dG = red(G0, dX["metric"])
    nd = st.n_dof
    yz = st.node_map.in_plane
    free = st.node_map.restrict
    Pf, dPf = free(ops.plane)[:, [1, 2, 3]], free(_plane_rate(V, st.n_full))[:, [1, 2, 3]]
    Rr, dRr = Pf[yz], dPf[yz]
    K, dK = Kss[yz][:, yz], dKss[yz][:, yz]
    Gy, dGy = G[yz][:, yz], dG[yz][:, yz]
    C = np.asarray(Gy @ Rr)
    dC = np.asarray(dGy @ Rr + Gy @ dRr)
    S = sp.bmat([[K, sp.csr_matrix(C)], [sp.csr_matrix(C.T), None]], format="csc")
    lu = spla.splu(S)
    Ff, dFf = free(Fx), free(dFx)
    rhs = -np.asarray(Kxs.T @ Ff)[yz]
    drhs = -np.asarray(dKxs.T @ Ff + Kxs.T @ dFf)[yz]
    n3 = C.shape[1]
    sol = lu.solve(np.vstack([rhs, np.zeros((n3, rhs.shape[1]))]))
    o, mu = sol[:yz.size], sol[yz.size:]
    dS_sol = np.vstack([dK @ o + dC @ mu, dC.T @ o])
    dsol = lu.solve(np.vstack([drhs, np.zeros((n3, rhs.shape[1]))]) - dS_sol)
    out, dout = np.zeros((nd, Fx.shape[1])), np.zeros((nd, Fx.shape[1]))
    out[yz], dout[yz] = o, dsol[:yz.size]
    F = np.asarray(T @ out)
    dF = np.asarray(T @ dout)
    if dTs is not None:
        dF = dF + np.asarray(dTs @ out)
    return F, dF


def _transport_rate(groups, labels, Phi, P, dP, G, dG):
    """``d E`` of the basis' fields after the plane ones, each group orthonormalised in the
    parallel transport of its span (``E_k^T G dE_k = -E_k^T dG E_k / 2``), the groups in order
    (``E_k`` G-orthogonal to ``P`` and to the groups before it); a group spans ``F_k``."""
    n = Phi.shape[1]
    kinds = [lab.kind for lab in labels]
    PGP = P.T @ (G @ P)
    B = np.zeros((Phi.shape[0], 0))
    dB = np.zeros_like(B)
    dE = np.zeros((Phi.shape[0], n - P.shape[1]))
    for F, dF, kind in groups:
        idx = [i for i in range(P.shape[1], n) if kinds[i] == kind]
        if not idx or F.shape[1] == 0:
            continue
        Ek = Phi[:, idx]
        # the columns at unit size (a constant scale leaves the span and its rate alone)
        nrm = np.sqrt(np.maximum(np.einsum("ij,ij->j", F, np.asarray(G @ F)), 0.0))
        big = nrm > 1e-12 * max(float(nrm.max()), 1e-300)
        F, dF = F[:, big] / nrm[big], dF[:, big] / nrm[big]
        cP = np.linalg.solve(PGP, P.T @ (G @ F))
        cB = B.T @ (G @ F)
        Rk = F - P @ cP - B @ cB
        Cm = Ek.T @ (G @ Rk)
        Y = (dF - dP @ cP - dB @ cB) @ np.linalg.pinv(Cm, rcond=1e-13)
        All = np.hstack([P, B, Ek])
        out = Y - All @ np.linalg.solve(All.T @ (G @ All), All.T @ (G @ Y))
        a = np.linalg.solve(PGP, -(dP.T @ (G @ Ek) + P.T @ (dG @ Ek)))
        b = -(B.T @ (dG @ Ek) + dB.T @ (G @ Ek))
        c = -0.5 * (Ek.T @ (dG @ Ek))
        dEk = P @ a + B @ b + Ek @ c + out
        dE[:, [i - P.shape[1] for i in idx]] = dEk
        B, dB = np.hstack([B, Ek]), np.hstack([dB, dEk])
    return dE


def mode_basis_derivative(analysis, param, kind: str = "beam", n_modes: int = 0,
                          loads: Optional[Mapping[str, Any]] = None, *, geometric: bool = False,
                          prestress_loads: Optional[Mapping[str, Any]] = None) -> ModeBasisDerivative:
    """Exact derivative of ``solid_mode_basis(analysis, kind, n_modes, loads=, geometric=,
    prestress_loads=)`` for a ply angle, tilt or thickness ``param`` (engine frame; module
    docstring), for every kind."""
    from anisotropic_section_model.solid.layup_sensitivity import (_dphi, _fields_rate, _parameter_rates,
                                                                   material_derivative)
    from anisotropic_section_model.solid.mode_basis import (_Operators, _norm_scale, _project_out, _station,
                                                            _exact_translations, solid_mode_basis)
    from anisotropic_section_model.solid.operator_derivative import point_rates

    if kind not in ("beam", "spectral", "solid_gbt"):
        raise ValueError(f"unknown basis kind {kind!r}")
    from anisotropic_section_model.solid import wall_layup_derivative as walls

    if walls.on_walls(analysis, param):
        return walls.mode_basis(analysis, param, kind, n_modes, loads, geometric, prestress_loads)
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
    elif kind == "spectral":
        dE = _spectral_rate(analysis, param, int(n_modes), Phi, W, dW, P, dP, G, dG)
    else:
        if st is analysis:
            srates, sdT, sV, sf, sdf = rates, dT, V, fields, dfields
        else:
            _, sV, srates, sdT = _parameter_rates(st, param)
            sf, sdf = fields, dfields
        groups = _gbt_groups_rate(st, srates, sdT, sV, sf, sdf, int(n_modes))
        dE = _transport_rate(groups, base.labels, Phi, P, dP, G, dG)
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

    # the frame's rates do not depend on the layup, so the derivatives keep the translations' rule
    def exact(X, axes=(0, 1)):
        return None if X is None else _exact_translations(X, base.rates, axes)

    return ModeBasisDerivative(exact(dK), dM, dPhi, dJ, exact(dKd), {k: exact(v, (0,)) for k, v in dloads.items()},
                               exact(dKx), dMx, {k: exact(v, (0,)) for k, v in dload_rates.items()}, dJx,
                               exact(dgeo, (1, 2)), {k: exact(v) for k, v in dload_geo.items()})


__all__ = ["ModeBasisDerivative", "mode_basis_derivative"]
