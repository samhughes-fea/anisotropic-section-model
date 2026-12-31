# anisotropic_section_model/solid/layup_sensitivity.py
"""Exact derivatives of a 2D-meshed section's properties with respect to ply angles and thicknesses.

A parameter is one ply of one laminate (``thin_walled.layup_sensitivity.LayupParameter``):
the elements the mesh tags with that ply (``SectionMesh.plies``) turn with its angle, and
the nodes move with its thickness as ``SectionMesh.velocities`` says. ``TiltParameter``
turns the same elements' ply plane out of the wall plane (``SectionMesh.tilt``): a 2D mesh
has it, a thin wall does not, so it is a parameter of this module only (each stack stays
centred on its wall's mid-line, as for thin-walled sections, so the two derivatives agree).

Every step is differentiated exactly, with no finite differences:

1. **Material** (angle or tilt). ``C = T C_m T^T`` with ``T`` the bond matrix of the material axes
   ``R``; ``T`` is bilinear in ``R``, so ``dT = T(dR, R) + T(R, dR)`` with ``dR`` the
   derivative of the axes, and ``dC = dT C_m T^T + T C_m dT^T``.
2. **Geometry** (thickness). With the node velocity ``V`` each quadrature point moves by
   ``N V``, its Jacobian ``J = dN_nat X`` by ``dJ = dN_nat V``, so the weight ``w det J``
   changes by ``w tr(J^-1 dJ)`` and the shape-function gradients ``G = J^-1 dN_nat`` by
   ``-J^-1 dJ G``. ``B`` is linear in ``G`` and ``Z`` affine in the point; ``N_x`` does not
   change. Tied nodes (``SectionMesh.ties``) sit at fixed natural coordinates of their
   master element only while the master moves with them: their natural coordinates change
   by ``dxi = J^-T (v_node - N V_master)`` (``SectionMesh.tie_points``), and the tie
   weights ``N(xi)`` with them.
3. **Section.** ``E``, ``Cx``, ``R``, ``L`` and ``A`` are sums over the points of products
   of ``w``, ``B``, ``Z``, ``N_x`` and ``C``, reduced by the tie matrix ``T``, so the product
   rule gives their derivatives. The two Saint-Venant solves
   (``SolidSectionAnalysis._solution``) give ``dX = S^-1 (d rhs - dS X)``; the warping
   constraint ``D`` only fixes the rigid-motion gauge of the warping, which the flexibility
   does not depend on, so it is held. Then
   ``dF = sum dw Phi^T C Phi + w (dPhi^T C Phi + Phi^T C dPhi + Phi^T dC Phi)`` and
   ``dK = -K dF K``.
4. **Mass.** ``int rho``, ``int rho y`` ... are sums over the points: the product rule in
   ``w``, ``y`` and ``z`` (zero for an angle).
5. **Benscoter** (``benscoter=True``). The torsional warping solve, the 3 x 3 removal of its
   rigid part in the axial modulus ``E_x = C_xx - C_xi C_ii^-1 C_ix`` and the relaxed
   gradient solve are differentiated; then ``K8 = sum w G^T C G`` and
   ``int rho omega^2`` by the product rule.
6. **Second-order terms** (``geometric=True``) and the axial quadrature ``[y, z, w E_x]``
   are products of the stresses, ``w``, ``y``, ``z`` and ``E_x``.
7. **Curved, twisted and tapered sections** (``initial_curvature``, ``taper_rates``, either
   taper order). Steps 2 and 3 run on the points and solves of that geometry:
   ``operator_derivative`` differentiates its points and matrices and the tangents of its
   solves (R8 section 3.9). A tapered section's restrained warping is its prismatic
   station's, so its Benscoter derivative is the station's with the tapered 6 x 6's.

Public API
----------
TiltParameter, material_derivative, solid_section_derivative, point_stress_derivative.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Optional

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from anisotropic_section_model.solid.elements import shape
from laminate_constitutive_model import bond_matrix_3d

from anisotropic_section_model.solid.material import material_axes
from anisotropic_section_model.solid.operator_derivative import (STILL, PointRate, _bond_pair, constraint_rate,
                                                                 curved_solution_rate,
                                                                 matrices_rate, point_rates, taper_jets_rate,
                                                                 tapered_solution_2_rate, tapered_solution_rate)
from anisotropic_section_model.thin_walled import LayupParameter, SectionDerivative
from anisotropic_section_model.thin_walled.layup_sensitivity import _wall_axial_derivative, derivative_to_b

__all__ = ["TiltParameter", "material_derivative", "solid_section_derivative", "point_stress_derivative"]


@dataclass(frozen=True)
class TiltParameter:
    """The tilt (per degree) of ply ``ply`` (0-based, bottom first) of laminate ``laminate_id``:
    its elements' ply plane turning about the wall direction (``SectionMesh.tilt``). Used as a
    ``LayupParameter`` by this module's functions and ``SectionStrength`` on a 2D mesh."""

    laminate_id: int
    ply: int
    kind: str = "tilt"

    def __post_init__(self) -> None:
        if self.kind != "tilt":
            raise ValueError(f"TiltParameter.kind is 'tilt', got {self.kind!r}")

    @property
    def label(self) -> str:
        return f"L{self.laminate_id}.p{self.ply + 1}.tilt"


_TURNS = ("angle", "tilt")                              # kinds that turn the material axes

_MASS_KEYS = ("m", "my", "mz", "yy", "zz", "yz")


def _axes_rate(theta_deg: float, alpha_deg: float, tilt_deg: float = 0.0, kind: str = "angle") -> np.ndarray:
    """``d material_axes / d theta`` or ``/ d phi`` (``kind`` ``"angle"`` or ``"tilt"``; 3, 3, per degree)."""
    th, al, ph = np.deg2rad(theta_deg), np.deg2rad(alpha_deg), np.deg2rad(tilt_deg)
    x = np.array([1.0, 0.0, 0.0])
    s = np.array([0.0, np.cos(al), np.sin(al)])
    n = np.array([0.0, -np.sin(al), np.cos(al)])
    d1 = np.cos(ph) * x + np.sin(ph) * n
    if kind == "angle":
        de1 = -np.sin(th) * d1 + np.cos(th) * s
        de2 = -np.cos(th) * d1 - np.sin(th) * s
        de3 = np.zeros(3)
    elif kind == "tilt":
        dd1 = -np.sin(ph) * x + np.cos(ph) * n
        de1, de2, de3 = np.cos(th) * dd1, -np.sin(th) * dd1, np.cross(dd1, s)
    else:
        raise ValueError(f"kind must be 'angle' or 'tilt', got {kind!r}")
    return np.deg2rad(1.0) * np.column_stack([de1, de2, de3])


def material_derivative(material, theta_deg: float, alpha_deg: float, tilt_deg: float = 0.0,
                        kind: str = "angle", loss: bool = False) -> npt.NDArray[np.float64]:
    """``d C / d theta`` (``kind="angle"``) or ``d C / d phi`` (``kind="tilt"``), (6, 6, per
    degree), of the material's ``stiffness_in_section(theta, alpha, phi)``; with ``loss``, of
    its ``loss_stiffness_in_section`` (the loss stiffness turns with ``C``)."""
    R = material_axes(theta_deg, alpha_deg, tilt_deg)
    T, dT = bond_matrix_3d(R), _bond_pair(R, _axes_rate(theta_deg, alpha_deg, tilt_deg, kind))
    Cm = material.loss_stiffness() if loss else material.stiffness()
    dC = dT @ Cm @ T.T + T @ Cm @ dT.T
    return 0.5 * (dC + dC.T)


# ---------------------------------------------------------------------- the design change
#: the derivative of one point's data (``operator_derivative.PointRate``)
_Rate = PointRate
_STILL = STILL


def _point_rates(an, dC: Dict[int, np.ndarray], V: Optional[np.ndarray], velocity_rates=None) -> List[PointRate]:
    """``PointRate`` of every point of ``an._points`` on any geometry (``operator_derivative.point_rates``)."""
    return point_rates(an, dC, V, velocity_rates=velocity_rates)


def _tie_rate(an, V: np.ndarray) -> Optional[sp.csr_matrix]:
    """``d T`` (n_full, n_dof) of the tie matrix for the node velocity ``V`` (step 2)."""
    mesh = an.mesh
    if not mesh.ties:
        return None
    if mesh.tie_points is None:
        raise ValueError(f"section {mesh.section_id}: the mesh has ties but no SectionMesh.tie_points; "
                         "thickness sensitivities need how each node was tied (SectionMesh.from_thin_walled)")
    rows: Dict[int, Dict[int, float]] = {}       # the ties as they were built (unfiltered)
    drows: Dict[int, Dict[int, float]] = {}
    elements_of: Dict[int, List[int]] = {}       # node -> the elements that have it
    for k, c in enumerate(mesh.elements):
        for m in c:
            elements_of.setdefault(int(m), []).append(k)
    for n, e, xi, eta in mesh.tie_points:
        # a tied node that sits on a node or edge its master element shares with a neighbour
        # (a butt joint whose other wall's outer face meets a ply interface of the master) moves
        # into one element or the other as the thickness grows or shrinks: the tie weights have
        # a kink there, and the rate is the mean of the two one-sided rates, as a central
        # difference of the rebuilt section gives (#155)
        sides = [(int(e), xi, eta)] + _tie_neighbours(mesh, elements_of, int(n), int(e))
        row: Dict[int, float] = {}
        drow: Dict[int, float] = {}
        for e_k, xi_k, eta_k in sides:
            r_k, d_k = _tie_row(mesh, V, rows, drows, int(n), e_k, xi_k, eta_k)
            row = r_k if not row else row
            for m, dc in d_k.items():
                drow[m] = drow.get(m, 0.0) + dc / len(sides)
        rows[int(n)], drows[int(n)] = _free_of_rate(row, drow, int(n))
        for other in [k for k, held in rows.items() if k != n and (n in held or n in drows[k])]:
            rows[other], drows[other] = _through(rows[other], drows[other], int(n), rows[int(n)], drows[int(n)])
            rows[other], drows[other] = _free_of_rate(rows[other], drows[other], other)
    r, c, v = [], [], []
    for n, drow in drows.items():
        for m, dc in drow.items():
            if m not in an._free_index:
                if abs(dc) > 1e-14:
                    raise RuntimeError(f"tie of node {n} onto node {m}, which is not free")
                continue
            for k in range(3):
                r.append(3 * n + k)
                c.append(3 * an._free_index[m] + k)
                v.append(dc)
    return sp.csr_matrix((v, (r, c)), shape=(an.n_full, an.n_dof))


def _through(row, drow, n, tie, dtie):
    """``row`` and its rate ``drow`` with the master ``n``, tied after them, replaced by its own masters (``tie``, ``dtie``)."""
    row, drow = dict(row), dict(drow)
    c, dc = row.pop(n, 0.0), drow.pop(n, 0.0)
    for m, cc in tie.items():
        row[m] = row.get(m, 0.0) + c * cc
        drow[m] = drow.get(m, 0.0) + dc * cc
    for m, dcc in dtie.items():
        drow[m] = drow.get(m, 0.0) + c * dcc
    return row, drow


def _free_of_rate(row, drow, n):
    """The row and rate of node ``n``, solved for ``n`` where it is among its own masters (``solid.mesh._free_of``)."""
    if n not in row and n not in drow:
        return row, drow
    rest, drest = 1.0 - row.get(n, 0.0), -drow.get(n, 0.0)
    return ({m: c / rest for m, c in row.items() if m != n},
            {m: drow.get(m, 0.0) / rest - row.get(m, 0.0) * drest / rest ** 2 for m in {*row, *drow} if m != n})


def _tie_row(mesh, V, rows, drows, n, e, xi, eta):
    """The tie row of node ``n`` on element ``e`` at ``(xi, eta)`` and its rate for ``V``."""
    conn = mesh.elements[e]
    X, Ve = mesh.nodes[conn], V[conn]
    N, dNn = shape(mesh.kinds[e], xi, eta)
    Jt = (dNn @ X).T                          # columns d(y, z)/dxi, d(y, z)/deta
    free = [k for k, c in enumerate((xi, eta)) if abs(abs(c) - 1.0) > 1e-12]
    dxi = np.zeros(2)
    # a coordinate on the element's edge stays there: the strips' edges move with the
    # nodes on them (a point clamped onto an edge from outside keeps its clamp)
    inside = np.linalg.norm(N @ X - mesh.nodes[n]) < 1e-9 * max(float(np.ptp(X, axis=0).max()), 1e-300)
    if inside:
        dxi = np.linalg.solve(Jt, V[n] - N @ Ve)
    elif free:
        dxi[free] = np.linalg.lstsq(Jt[:, free], V[n] - N @ Ve, rcond=None)[0]
    dN = dNn.T @ dxi
    row: Dict[int, float] = {}
    drow: Dict[int, float] = {}
    for m, c, dc in zip(conn, N, dN):
        m = int(m)
        for mm, cc in rows.get(m, {m: 1.0}).items():
            row[mm] = row.get(mm, 0.0) + c * cc
            drow[mm] = drow.get(mm, 0.0) + dc * cc + c * drows.get(m, {}).get(mm, 0.0)
    return row, drow


def _tie_neighbours(mesh, elements_of, n: int, e: int):
    """Elements next to ``e`` (sharing a node with it, not having ``n``) whose boundary holds
    the tied node ``n`` exactly where ``e``'s does: ``[(element, xi, eta)]``."""
    from anisotropic_section_model.solid.mesh import _closest_natural

    conn = [int(m) for m in mesh.elements[e]]
    X = mesh.nodes[mesh.elements[e]]
    tol = 1e-9 * max(float(np.ptp(X, axis=0).max()), 1e-300)
    N, _ = shape(mesh.kinds[e], *_closest_natural(X, mesh.nodes[n])[:2])
    if np.linalg.norm(N @ X - mesh.nodes[n]) > tol:
        return []                                # clamped onto e from outside: no kink
    out = []
    for k in sorted({k for m in conn for k in elements_of.get(m, [])} - {e}):
        c = mesh.elements[k]
        if mesh.kinds[k] != "Q8" or n in c:
            continue
        xi, eta, d = _closest_natural(mesh.nodes[c], mesh.nodes[n])
        if d < tol:
            out.append((k, xi, eta))
    return out


def _assemble(an, rates: List[_Rate]) -> Dict[str, Any]:
    """Derivatives of ``E``, ``Cx``, ``R``, ``L``, ``A`` of ``an._matrices`` before the tie
    reduction (``full``) for the point rates ``rates``."""
    nf = an.n_full
    rr, cc, ev, cv = [], [], [], []
    R = np.zeros((nf, 6), dtype=an._dtype)
    L = np.zeros((nf, 6), dtype=an._dtype)
    A = np.zeros((6, 6), dtype=an._dtype)
    for p, q in zip(an._points, rates):
        if q is _STILL or (q.dC is None and not q.moves):
            continue
        d, w = p.dofs, p.weight
        C, B, Z, Nx = p.C, p.B, p.Z, p.Nx
        CB, CZ = C @ B, C @ Z
        dE = q.dw * B.T @ CB
        dCx = q.dw * CB.T @ Nx
        dR = q.dw * B.T @ CZ
        dL = q.dw * Nx.T @ CZ
        dA = q.dw * Z.T @ CZ
        if q.moves:
            CdB, CdZ = C @ q.dB, C @ q.dZ
            dE += w * (q.dB.T @ CB + CB.T @ q.dB)
            dCx += w * CdB.T @ Nx
            dR += w * (q.dB.T @ CZ + B.T @ CdZ)
            dL += w * Nx.T @ CdZ
            dA += w * (q.dZ.T @ CZ + CZ.T @ q.dZ)
        if q.dC is not None:
            dCB, dCZ = q.dC @ B, q.dC @ Z
            dE += w * B.T @ dCB
            dCx += w * dCB.T @ Nx
            dR += w * B.T @ dCZ
            dL += w * Nx.T @ dCZ
            dA += w * Z.T @ dCZ
        r, c = np.meshgrid(d, d, indexing="ij")
        rr.append(r.ravel())
        cc.append(c.ravel())
        ev.append(dE.ravel())
        cv.append(dCx.ravel())
        R[d] += dR
        L[d] += dL
        A += dA
    if rr:
        r, c = np.concatenate(rr), np.concatenate(cc)
        E = sp.csr_matrix((np.concatenate(ev), (r, c)), shape=(nf, nf))
        Cx = sp.csr_matrix((np.concatenate(cv), (r, c)), shape=(nf, nf))
    else:
        E = Cx = sp.csr_matrix((nf, nf))
    return {"E": E, "Cx": Cx, "R": R, "L": L, "A": A}


def _full_matrices(an):
    """``E``, ``Cx``, ``R``, ``L`` before the tie reduction (needed with a moving tie matrix)."""
    cache = an.__dict__.get("_full_matrices_cache")
    if cache is None:
        nf = an.n_full
        rr, cc, ev, cv = [], [], [], []
        R = np.zeros((nf, 6), dtype=an._dtype)
        L = np.zeros((nf, 6), dtype=an._dtype)
        for p in an._points:
            d, w = p.dofs, p.weight
            CB, CZ = p.C @ p.B, p.C @ p.Z
            r, c = np.meshgrid(d, d, indexing="ij")
            rr.append(r.ravel())
            cc.append(c.ravel())
            ev.append((w * p.B.T @ CB).ravel())
            cv.append((w * CB.T @ p.Nx).ravel())
            R[d] += w * p.B.T @ CZ
            L[d] += w * p.Nx.T @ CZ
        r, c = np.concatenate(rr), np.concatenate(cc)
        cache = {"E": sp.csr_matrix((np.concatenate(ev), (r, c)), shape=(nf, nf)),
                 "Cx": sp.csr_matrix((np.concatenate(cv), (r, c)), shape=(nf, nf)), "R": R, "L": L}
        an.__dict__["_full_matrices_cache"] = cache
    return cache


def _reduce(an, full: Dict[str, Any], dT: Optional[sp.csr_matrix]) -> Dict[str, Any]:
    """The derivatives of the reduced matrices ``T^T M T``, ``T^T R``, with ``dT`` the tie
    matrix's (``None`` when it does not change)."""
    T = an.T
    out = {"E": sp.csr_matrix(T.T @ full["E"] @ T), "Cx": sp.csr_matrix(T.T @ full["Cx"] @ T),
           "R": T.T @ full["R"], "L": T.T @ full["L"], "A": full["A"]}
    if dT is not None:
        f = _full_matrices(an)
        for k in ("E", "Cx"):
            out[k] = sp.csr_matrix(out[k] + dT.T @ f[k] @ T + T.T @ f[k] @ dT)
        out["R"] = out["R"] + dT.T @ f["R"]
        out["L"] = out["L"] + dT.T @ f["L"]
    return out


# ---------------------------------------------------------------------- per-point products
def _dphi(an, p, q: _Rate, sol, dsol) -> np.ndarray:
    """``d Phi`` at a point: the fields' derivatives and the point's own."""
    P0, W0f, W1f = sol
    dP0, dW0f, dW1f = dsol
    out = an._phi(p, dP0, dW0f, dW1f)
    if q.moves:
        out = out + q.dZ @ P0 + q.dB @ W0f[p.dofs]
        if q.dNx is not None:
            out = out + q.dNx @ W1f[p.dofs]
    return out


def _energy_rate(p, q: _Rate, G: np.ndarray, dG: np.ndarray) -> np.ndarray:
    """``d (w G^T C G)`` for ``G`` changing by ``dG``."""
    CG = p.C @ G
    out = p.weight * (dG.T @ CG + CG.T @ dG) + q.dw * G.T @ CG
    if q.dC is not None:
        out = out + p.weight * G.T @ q.dC @ G
    return out


def _geometric_rows_rate(p, q: _Rate, s: np.ndarray, ds: np.ndarray) -> np.ndarray:
    """``d _geometric_rows(p, s)``: the stresses change by ``ds`` and the point by ``q``."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis, _XX, _XY, _XZ

    out = SolidSectionAnalysis._geometric_rows(p, ds)
    if q.dw or q.dy or q.dz:
        sxx, txz, txy = s[_XX], s[_XZ], s[_XY]
        y, z, dy, dz = p.y, p.z, q.dy, q.dz
        out = out + q.dw / p.weight * SolidSectionAnalysis._geometric_rows(p, s) + p.weight * np.vstack([
            0.0 * sxx, sxx * dy, sxx * dz, sxx * 2.0 * (y * dy + z * dz), 0.0 * txy, 0.0 * txz,
            txy * dy + txz * dz])
    return out


def _zero(param, an, benscoter, geometric, moves=False) -> SectionDerivative:
    z6 = np.zeros((6, 6))
    n = len(an._points)
    return SectionDerivative(param, z6, z6.copy(), {k: 0.0 for k in _MASS_KEYS}, z6.copy(),
                             np.zeros((8, 8)) if benscoter else None, 0.0,
                             np.zeros((7, 6)) if geometric else None, np.zeros(n), 0.0,
                             axial_positions=np.zeros((n, 2)) if moves else None,
                             damping=z6.copy() if an.has_damping else None)


def _axial_modulus_derivative(C: np.ndarray, dC: np.ndarray) -> float:
    ip = [1, 2, 3]
    Cii = C[np.ix_(ip, ip)]
    a = np.linalg.solve(Cii, C[ip, 0])
    return float(dC[0, 0] - 2.0 * dC[0, ip] @ a + a @ dC[np.ix_(ip, ip)] @ a)


def check_fixed_surface(mesh, param) -> None:
    """Refuse a thickness that asks for another ``fixed_surface`` than the mesh's node velocities keep
    in place. A 2D mesh's velocities say how its nodes move, so the default of a parameter
    (``"mid-plane"``) takes them as they are."""
    asked = getattr(param, "fixed_surface", "mid-plane")
    if asked == "mid-plane":
        return
    kept = (getattr(mesh, "fixed_surfaces", None) or {}).get(int(param.laminate_id))
    if kept != asked:
        says = "does not say which surface it keeps in place" if kept is None else f"keeps its {kept} in place"
        raise ValueError(f"{param.label}: laminate {param.laminate_id} of the 2D mesh {says}. Its node velocities decide: "
                         "build the mesh with SectionMesh.from_thin_walled(fixed_surfaces=), or leave the "
                         "parameter's fixed_surface at its default to take them as they are")


def _velocity(mesh, param: LayupParameter) -> np.ndarray:
    if mesh.velocities is None:
        raise ValueError(f"section {mesh.section_id}: the 2D mesh has no node velocities for ply thicknesses "
                         "(SectionMesh.velocities, filled by SectionMesh.from_thin_walled)")
    check_fixed_surface(mesh, param)
    V = mesh.velocities.get((param.laminate_id, param.ply))
    if V is None:
        return np.zeros_like(mesh.nodes)
    return np.asarray(V, dtype=np.float64)


def _mass_rate(an, rates: List[_Rate]) -> Dict[str, float]:
    mesh = an.mesh
    t = {k: 0.0 for k in _MASS_KEYS}
    for p, q in zip(an._points, rates):
        if not (q.dw or q.dy or q.dz):
            continue
        rho = mesh.density(p.element)
        w, dw = p.weight * rho, q.dw * rho
        y, z, dy, dz = p.y, p.z, q.dy, q.dz
        t["m"] += dw
        t["my"] += dw * y + w * dy
        t["mz"] += dw * z + w * dz
        t["yy"] += dw * z * z + 2.0 * w * z * dz
        t["zz"] += dw * y * y + 2.0 * w * y * dy
        t["yz"] += dw * y * z + w * (dy * z + y * dz)
    return t


def _parameter_rates(an, param: LayupParameter, loss: bool = False):
    """The point rates and tie-matrix rate of ``param``, or ``None`` when it tags no element.
    With ``loss`` (``an`` the loss twin) the material rate is complex, ``dC + i dC''``."""
    mesh = an.mesh
    if mesh.plies is None:
        raise ValueError(f"section {mesh.section_id}: the 2D mesh has no ply tags (SectionMesh.plies, "
                         "[Section_Element_Ply] in section_mesh_2d.txt)")
    tag = (param.laminate_id, param.ply)
    elems = [e for e, t in enumerate(mesh.plies) if t is not None and tuple(t) == tag]
    if not elems:
        return None
    mesh.require("this layup derivative")
    if param.kind == "thickness":
        dC: Dict[int, np.ndarray] = {}
        V = _velocity(mesh, param)
        return dC, V, _point_rates(an, dC, V), _tie_rate(an, V)
    if param.kind not in _TURNS:
        raise ValueError(f"a 2D section takes a ply's angle, tilt or thickness, not {param.kind!r}")
    dC = {e: material_derivative(mesh.materials[mesh.material_ids[e]], mesh.theta[e], mesh.alpha[e],
                                 mesh.tilt_of(e), param.kind) for e in elems}
    if loss:
        dC = {e: dC[e] + 1j * material_derivative(mesh.materials[mesh.material_ids[e]], mesh.theta[e],
                                                  mesh.alpha[e], mesh.tilt_of(e), param.kind, loss=True)
              for e in elems}
    return dC, None, _point_rates(an, dC, None), None


def _fields_rate(an, rates: List[_Rate], dT, dC: Optional[Dict[int, np.ndarray]] = None,
                 V: Optional[np.ndarray] = None):
    """``d E``, ``d R`` ... (``_reduce``) and the Saint-Venant fields ``(P0, W0, W1)`` (full
    DOFs) with their derivative: the two solves of step 3 on a straight section, the
    tangents of ``operator_derivative`` on a curved, twisted or tapered one (``dC`` and ``V``,
    the parameter's material and node rates, rebuild the moved stations of a second-order
    taper)."""
    if getattr(an, "_rates", None) is not None or getattr(an, "taper_rates", None) is not None:
        return _general_fields_rate(an, rates, dT, dC or {}, V)
    m = an._matrices
    dm = _reduce(an, _assemble(an, rates), dT)
    nd = an.n_dof
    D = an._independent(m["D_modes"])
    lu = an._saddle(D)
    n_tot = nd + 6 + D.shape[1]
    sol = an._solution
    W0f, W1f, P0, P1 = sol["W0"], sol["W1"], sol["P0"], sol["P1"]
    W0, W1 = an.node_map.restrict(W0f), an.node_map.restrict(W1f)

    def dS_times(W, P):
        out = np.zeros((n_tot, W.shape[1]), dtype=an._dtype)
        out[:nd] = dm["E"] @ W + dm["R"] @ P
        out[nd:nd + 6] = dm["R"].T @ W + dm["A"] @ P
        return out

    dX1 = lu.solve(-dS_times(W1, P1))
    dW1, dP1 = dX1[:nd], dX1[nd:nd + 6]
    Cx, L, dCx, dL = m["Cx"], m["L"], dm["Cx"], dm["L"]
    drhs = np.zeros((n_tot, 6), dtype=an._dtype)
    drhs[:nd] = -(dCx - dCx.T) @ W1 - (Cx - Cx.T) @ dW1 + dL @ P1 + L @ dP1
    drhs[nd:nd + 6] = -dL.T @ W1 - L.T @ dW1
    dX0 = lu.solve(drhs - dS_times(W0, P0))
    dW0, dP0 = dX0[:nd], dX0[nd:nd + 6]
    dW0f, dW1f = an.T @ dW0, an.T @ dW1
    if dT is not None:
        dW0f, dW1f = dW0f + dT @ W0, dW1f + dT @ W1
    return dm, (P0, W0f, W1f), (dP0, dW0f, dW1f)


def _general_fields_rate(an, rates: List[_Rate], dT, dC: Dict[int, np.ndarray], V: Optional[np.ndarray]):
    """``_fields_rate`` of a curved, twisted or tapered section: the matrix rates
    (``operator_derivative.matrices_rate``) through the tangent of the section's own solve."""
    m = an._matrices
    D = an._independent(m["D_modes"])
    dm = matrices_rate(an, rates, dT)
    dD, dDx = constraint_rate(an, rates, V, dT)
    if getattr(an, "taper_rates", None) is not None and an.taper_order == 2:
        def rates_of(a, x):
            if a is an:
                return rates, dT, V
            return point_rates(a, dC, V), (_tie_rate(a, V) if V is not None else None), V

        G, P, W1, P1 = tapered_solution_2_rate(an, D, taper_jets_rate(an, rates_of))
    elif getattr(an, "taper_rates", None) is not None:
        G, P, W1, P1 = tapered_solution_rate(an, D, dm, dD, dDx)
    else:
        G, P, W1, P1 = curved_solution_rate(an, D, dm, dD)
    T = an.T
    z = np.zeros_like(G.v)
    dW0f, dW1f = T @ (G.d if G.d is not None else z), T @ (W1.d if W1.d is not None else z)
    if dT is not None:
        dW0f, dW1f = dW0f + dT @ G.v, dW1f + dT @ W1.v
    sol = an._solution
    dP0 = P.d if P.d is not None else np.zeros((6, 6), dtype=an._dtype)
    return dm, (sol["P0"], sol["W0"], sol["W1"]), (dP0, dW0f, dW1f)


def point_stress_derivative(an, param: LayupParameter) -> npt.NDArray[np.float64]:
    """Exact derivative of the material-axis stresses per unit section force at every
    quadrature point (``point_stresses``, ``stress_material``): (points, 6, 6), forces held fixed.

    A thickness moves each point with its element (fixed natural coordinates), so the
    derivative follows the material; an angle turns the stiffness and the material axes of
    the elements it tags. Zeros for a parameter that tags no element.
    """
    from anisotropic_section_model.solid import wall_layup_derivative as walls

    if walls.on_walls(an, param):
        return walls.point_stresses(an, param)
    n = len(an._points)
    got = _parameter_rates(an, param)
    if got is None:
        return np.zeros((n, 6, 6))
    dC, V, rates, dT = got
    _, fields, dfields = _fields_rate(an, rates, dT, dC, V)
    P0, W0f, W1f = fields
    out = np.empty((n, 6, 6))
    for i, (p, q) in enumerate(zip(an._points, rates)):
        eps = an._phi(p, P0, W0f, W1f)
        deps = _dphi(an, p, q, fields, dfields)
        sig = p.C @ eps
        dsig = p.C @ deps
        if q.dC is not None:
            dsig = dsig + q.dC @ eps
        out[i] = material_stress_rate(an, param, dC, p, q, sig, dsig)
    return out


def material_stress_rate(an, param, dC, p, q, sig, dsig) -> npt.NDArray[np.float64]:
    """``d`` of the material-axis stress ``(Tb T)^-1 sigma`` at a point ``p`` with rates ``q``, from the
    section-axis stress ``sig`` and its derivative ``dsig``, (6,) or (6, m). The ply's axes ``T`` turn with
    an angle or tilt; the taper's lean ``Tb`` with the slope of a point that a thickness moves."""
    mesh = an.mesh
    e = p.element
    R = mesh.element_axes(e)
    T = bond_matrix_3d(R)
    own, down = (sig, dsig) if p.Tb is None else (np.linalg.solve(p.Tb, sig), np.linalg.solve(p.Tb, dsig))
    if q.dTb is not None:
        lean = q.dTb @ own
        down = down - (lean if p.Tb is None else np.linalg.solve(p.Tb, lean))
    if e in dC and param.kind in _TURNS:
        dR = _axes_rate(mesh.theta[e], mesh.alpha[e], mesh.tilt_of(e), param.kind)
        down = down - _bond_pair(R, dR) @ np.linalg.solve(T, own)
    return np.asarray(np.linalg.solve(T, down))


def solid_section_derivative(an, param: LayupParameter, benscoter: bool = False,
                             geometric: bool = False, taper=None,
                             laminates: Optional[Dict[int, Any]] = None, *,
                             mode_basis: Optional[str] = None, mode_basis_modes: int = 0,
                             hygrothermal: Optional[Mapping[str, Any]] = None,
                             mode_basis_geometric: bool = False,
                             prestress_loads: Optional[Mapping[str, Any]] = None) -> SectionDerivative:
    """Exact derivatives of a ``SolidSectionAnalysis`` for a ply-angle, ply-thickness or ply-tilt
    (``TiltParameter``) ``param``.

    The fields are those of ``thin_walled.layup_sensitivity.SectionDerivative`` (frame B,
    about the origin). A thickness also gives ``axial_positions``, the
    motion of the axial quadrature points. A parameter that tags no element of the mesh
    gives zeros.

    A thickness moves the nodes as the mesh's ``velocities`` say. ``SectionMesh.from_thin_walled``
    holds each laminate's mid-plane by default, which is the wrong derivative for skins and caps
    whose outer shape is fixed: build the mesh with its ``fixed_surfaces`` there.

    The mesh must carry ``plies`` tags (``SectionMesh.from_thin_walled`` or a
    ``[Section_Element_Ply]`` block); a thickness needs ``velocities`` (and ``tie_points``
    where nodes are tied), which ``SectionMesh.from_thin_walled`` fills. A ``taper``
    (``solid.taper.solid_section_taper`` of this section) adds the derivative of its
    coupling (``SectionDerivative.taper``).

    ``laminates`` (``{laminate_id: WallLaminate}``, the laminates the mesh's ply tags name)
    fills ``SectionDerivative.wall_axial``, the derivative of the parameter's laminate's
    axial wall stiffness. A section whose taper is split by laminate
    (``SectionTaper.parts``, a thin-walled taper such as ``section_taper_from_geometry``
    gives) needs it: ``section_analysis_derivative`` then adds ``d.wall_axial`` times the
    laminate's share, exactly as for a thin-walled section. Without ``laminates`` it is 0.

    ``mode_basis``, ``mode_basis_modes``, ``hygrothermal``, ``mode_basis_geometric`` and
    ``prestress_loads`` are ``SectionAnalysis.from_solid``'s: with them the derivative also
    carries ``mode_basis`` (``solid.mode_basis_derivative.mode_basis_derivative`` of that
    basis, its named loads' vectors included) and ``hygrothermal`` (per name, the
    derivatives of the free beam strains and forces, ``hygrothermal_derivative``), which
    ``section_analysis_derivative`` passes on (contract v3.17). Every geometry is exact:
    straight, curved, twisted and tapered, to first or second order.
    """
    from dataclasses import replace

    d = _engine_solid_section_derivative(an, param, benscoter, geometric, taper, laminates)
    if mode_basis is not None:
        from anisotropic_section_model.solid.mode_basis_derivative import mode_basis_derivative

        d = replace(d, mode_basis=mode_basis_derivative(an, param, mode_basis, int(mode_basis_modes),
                                                        loads=dict(hygrothermal) if hygrothermal else None,
                                                        geometric=mode_basis_geometric,
                                                        prestress_loads=prestress_loads))
    elif mode_basis_geometric or prestress_loads:
        raise ValueError("mode_basis_geometric and prestress_loads need a mode_basis")
    if hygrothermal:
        from anisotropic_section_model.section_analysis import SectionHygrothermal
        from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative

        out = {}
        for name, load in hygrothermal.items():
            h = hygrothermal_derivative(an, load, param)
            out[str(name)] = SectionHygrothermal(np.array(h.free_strains, dtype=np.float64),
                                                 np.array(h.forces, dtype=np.float64))
        d = replace(d, hygrothermal=out)
    return derivative_to_b(d)


def _engine_solid_section_derivative(an, param: LayupParameter, benscoter: bool = False, geometric: bool = False,
                                     taper=None, laminates: Optional[Dict[int, Any]] = None) -> SectionDerivative:
    """``solid_section_derivative`` in the engine frame (the solver's own)."""
    from dataclasses import replace

    d = _solid_section_derivative(an, param, benscoter, geometric)
    if laminates is not None and param.laminate_id in laminates and param.kind != "tilt":
        d = replace(d, wall_axial=_wall_axial_derivative(laminates[param.laminate_id], param))
    if taper is None:
        return d
    from anisotropic_section_model.thin_walled import taper_derivative

    return replace(d, taper=taper_derivative(taper, d))


def _mass_matrix_of(mass: Dict[str, float]) -> npt.NDArray[np.float64]:
    """The mass matrix, or its derivative, from the mass integrals."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import _mass_matrix

    return np.asarray(_mass_matrix(mass))


def _solid_section_derivative(an, param: LayupParameter, benscoter: bool, geometric: bool) -> SectionDerivative:
    from anisotropic_section_model.solid import wall_layup_derivative as walls

    if walls.on_walls(an, param):
        return walls.section(an, param, benscoter, geometric)
    mesh = an.mesh
    thickness = param.kind == "thickness"
    got = _parameter_rates(an, param)
    if got is None:
        return _zero(param, an, benscoter, geometric, moves=thickness)
    dC, V, rates, dT = got

    dm, fields, dfields = _fields_rate(an, rates, dT, dC, V)
    P0, W0f, W1f = fields

    phi = an._phi
    dF, dK = _stiffness_rate(an, rates, fields, dfields)

    dEx = {e: _axial_modulus_derivative(mesh.element_stiffness(e), dC[e]) for e in dC}
    Ex = an._axial_modulus
    dw = np.array([q.dw * Ex[p.element] + p.weight * dEx.get(p.element, 0.0) for p, q in zip(an._points, rates)])
    dpos = np.array([[q.dy, q.dz] for q in rates]) if thickness else None

    dH = None
    if geometric:
        dH = np.zeros((7, 6), dtype=an._dtype)
        for p, q in zip(an._points, rates):
            Phi = phi(p, P0, W0f, W1f)
            ds = p.C @ _dphi(an, p, q, fields, dfields)
            if q.dC is not None:
                ds = ds + q.dC @ Phi
            dH += _geometric_rows_rate(p, q, p.C @ Phi, ds)

    dK8, dI = None, 0.0
    if benscoter and getattr(an, "taper_rates", None) is not None:
        # the prismatic station's restrained warping with the tapered 6 x 6 (``_benscoter``)
        st = an._straight
        _, Vs, rs, dTs = _parameter_rates(st, param)
        dms, fs, dfs = _fields_rate(st, rs, dTs, dC, Vs)
        dK8, dI = _benscoter_derivative(st, rs, dEx, dms, dTs, Vs, fs, dfs, _stiffness_rate(st, rs, fs, dfs)[1])
        dK8[:6, :6] = dK
    elif benscoter:
        dK8, dI = _benscoter_derivative(an, rates, dEx, dm, dT, V, fields, dfields, dK)
    dmass = _mass_rate(an, rates)

    return SectionDerivative(param, dF, dK, dmass, _mass_matrix_of(dmass), dK8, dI, dH, dw, 0.0,
                             axial_positions=dpos, damping=_damping_rate(an, param))


def _damping_rate(an, param: LayupParameter) -> Optional[npt.NDArray[np.float64]]:
    """``d damping_matrix`` (6, 6): ``Im dK`` of the loss twin (complex moduli ``C + i C''``,
    ``_loss_twin``), the elastic derivative taken in complex arithmetic with the material rate
    ``dC + i dC''`` (R8.17); ``None`` on an undamped section."""
    if not an.has_damping:
        return None
    tw = an._loss_twin
    got = _parameter_rates(tw, param, loss=True)
    if got is None:
        return np.zeros((6, 6))
    dC, V, rates, dT = got
    _, fields, dfields = _fields_rate(tw, rates, dT, dC, V)
    dD = np.asarray(_stiffness_rate(tw, rates, fields, dfields)[1]).imag
    return 0.5 * (dD + dD.T)


def _stiffness_rate(an, rates, fields, dfields):
    """``(d flexibility, d stiffness)`` from the fields and their derivatives (step 3)."""
    P0, W0f, W1f = fields
    dF = np.zeros((6, 6), dtype=an._dtype)
    for p, q in zip(an._points, rates):
        dF += _energy_rate(p, q, an._phi(p, P0, W0f, W1f), _dphi(an, p, q, fields, dfields))
    dF = 0.5 * (dF + dF.T)
    K = an._stiffness
    dK = -K @ dF @ K
    return dF, 0.5 * (dK + dK.T)


def _constraint_rate(an, rates, V, dT) -> np.ndarray:
    """``d D_modes[:, :4]^T`` (4, n_dof): ``D = T^T M modes`` with the nodes moving at ``V``."""
    modes = an._full_modes[:, :4]
    dmodes = np.zeros_like(modes)
    dmodes[1::3, 3], dmodes[2::3, 3] = -V[:, 1], V[:, 0]
    nf = an.n_full
    Mm, dMm = np.zeros((nf, 4)), np.zeros((nf, 4))
    for p, q in zip(an._points, rates):
        Mp = np.kron(np.outer(p.N, p.N), np.eye(3))
        d = p.dofs
        Mm[d] += p.weight * Mp @ modes[d]
        dMm[d] += q.dw * Mp @ modes[d] + p.weight * Mp @ dmodes[d]
    out = an.T.T @ dMm
    if dT is not None:
        out = out + dT.T @ Mm
    return np.asarray(out).T


def _benscoter_derivative(an, rates, dEx, dm, dT, V, sol, dsol, dK):
    """``(d benscoter_stiffness, d warping_inertia)``, right-handed (module docstring, step 5)."""
    m = an._matrices
    nd = an.n_dof
    mesh = an.mesh
    P0, W0f, W1f = sol
    free = an.node_map.restrict

    D4 = an._independent(m["D_modes"][:, :4])
    lu = an._saddle(D4, with_psi=False)
    n4 = nd + D4.shape[1]

    # torsional warping: E omega = -R[:, 5]. Its in-plane rotation is fixed by the constraint
    # D^T omega = 0 and stays in the strains of psi' (no warping cancels it), so the
    # constraint moves with the nodes: D^T d omega = -dD^T omega
    omega_full, c = an._torsion_warping
    omega = free(omega_full)
    # the multipliers: zero on a straight section, whose rigid warping is strain-free; on a
    # curved one the frame's turning strains it, so the constraint carries a load
    rhs0 = np.zeros(n4)
    rhs0[:nd] = -m["R"][:, 5]
    lam = lu.solve(rhs0)[nd:]
    dD4 = None
    if V is not None:
        Dm = m["D_modes"][:, :4]
        Q = np.linalg.lstsq(Dm, D4, rcond=None)[0]             # D4 = Dm Q
        dD4 = (_constraint_rate(an, rates, V, dT).T @ Q)
    rhs = np.zeros(n4)
    rhs[:nd] = -dm["R"][:, 5] - dm["E"] @ omega
    if dD4 is not None:
        rhs[:nd] -= dD4 @ lam
        rhs[nd:] = -dD4.T @ omega
    domega_full = an.T @ lu.solve(rhs)[:nd]
    if dT is not None:
        domega_full = domega_full + dT @ omega

    # rigid part c = G^-1 b in the axial modulus
    G = np.zeros((3, 3))
    dG = np.zeros((3, 3))
    db = np.zeros(3)
    for p, q in zip(an._points, rates):
        Ex = an._axial_modulus[p.element]
        dEx_p = dEx.get(p.element, 0.0)
        r = np.array([1.0, p.z, -p.y])
        dr = np.array([0.0, q.dz, -q.dy])
        om = p.N @ omega_full[p.dofs[0::3]]
        dom = p.N @ domega_full[p.dofs[0::3]]
        wE, dwE = p.weight * Ex, q.dw * Ex + p.weight * dEx_p
        G += wE * np.outer(r, r)
        dG += dwE * np.outer(r, r) + wE * (np.outer(dr, r) + np.outer(r, dr))
        db += dwE * r * om + wE * (dr * om + r * dom)
    dc = np.linalg.solve(G, db - dG @ c)
    modes = an._full_modes[:, [0, 4, 5]]
    dmodes = np.zeros_like(modes)
    if V is not None:
        dmodes[0::3, 1] = V[:, 1]
        dmodes[0::3, 2] = -V[:, 0]
    om_t = an._omega_tilde
    dom_t = domega_full - modes @ dc - dmodes @ c

    # relaxed gradient: E g = -Cx omega_tilde
    g = an._relaxed_gradient
    rhs = np.zeros(n4)
    rhs[:nd] = -(dm["Cx"] @ free(om_t)) - m["Cx"] @ free(dom_t) - dm["E"] @ free(g)
    if dD4 is not None:
        rhs0 = np.zeros(n4)
        rhs0[:nd] = -(m["Cx"] @ free(om_t))
        rhs[:nd] -= dD4 @ lu.solve(rhs0)[nd:]
        rhs[nd:] = -dD4.T @ free(g)
    dg = an.T @ lu.solve(rhs)[:nd]
    if dT is not None:
        dg = dg + dT @ free(g)

    K = an._stiffness
    dK8 = np.zeros((8, 8))
    dcross = np.zeros(6)
    dI = 0.0
    for p, q in zip(an._points, rates):
        Gp = an._benscoter_operator(p)
        dGp = np.zeros((6, 8))
        dGp[:, :6] = _dphi(an, p, q, sol, dsol) @ K + an._phi(p, P0, W0f, W1f) @ dK
        dGp[:, 6] = p.B @ dom_t[p.dofs]
        dGp[:, 7] = p.Nx @ dom_t[p.dofs] + p.B @ dg[p.dofs]
        if q.moves:
            dGp[:, 6] += q.dB @ om_t[p.dofs]
            dGp[:, 7] += q.dB @ g[p.dofs]
            if q.dNx is not None:
                dGp[:, 7] += q.dNx @ om_t[p.dofs]
        # K[:6, 6] takes all of B omega (GB-006); K[6:, 6:] the primary part
        Gf, dGf = Gp.copy(), dGp.copy()
        Gf[:, 6] = p.B @ om_t[p.dofs]
        dcross += _energy_rate(p, q, Gf, dGf)[:6, 6]
        dGp[:, 6] = an._primary_shear(p, dGp[:, 6])     # linear, and the wall stays put
        dK8 += _energy_rate(p, q, Gp, dGp)
        om = p.N @ om_t[p.dofs[0::3]]
        dom = p.N @ dom_t[p.dofs[0::3]]
        rho = mesh.density(p.element)
        dI += rho * (q.dw * om * om + p.weight * 2.0 * om * dom)
    dK8 = 0.5 * (dK8 + dK8.T)
    dK8[:6, :6] = dK
    dK8[:6, 6] = dK8[6, :6] = dcross
    return dK8, float(dI)

