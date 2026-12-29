# anisotropic_section_model/thin_walled/layup_sensitivity.py
"""Exact derivatives of thin-walled section properties with respect to ply angles and thicknesses.

A design parameter is one ply of one laminate (``LayupParameter``): its fibre angle (per
degree) or its thickness (per metre). Every step from the ply to the section is
differentiated exactly, with no finite differences:

1. **Laminate.** ``Q_bar(theta) = T^T Q T`` gives ``dQ_bar/dtheta`` from ``dT/dtheta``.
   A thickness change moves every interface ``n_j`` by ``[j > k] + s``, with ``s = -1/2``
   when the stack keeps its mid-plane (the default), ``-1`` when it keeps its top face (a
   skin or cap on the outer mould line) and ``0`` when it keeps its bottom face
   (``LayupParameter.fixed_surface``), so the moments
   ``sum_i Q_bar_i (n_{i+1}^p - n_i^p) / p`` change by
   ``sum_i Q_bar_i (n_{i+1}^{p-1} dn_{i+1} - n_i^{p-1} dn_i)``. The same holds for the
   mass moments ``int rho n^p``.
2. **Wall law.** The condensed law ``K_c = P^T K P`` (``P = [I; -K_rr^-1 K_rk]``) has
   ``dK_c = P^T dK P``, exactly, because the released resultants are zero.
3. **Section.** The Saint-Venant solution (``ThinWalledSectionAnalysis._solution``) is two
   linear solves whose matrices are all linear in the wall laws. Differentiating them gives
   the derivatives of the warping fields, then
   ``dF = sum w (dPhi^T K Phi + Phi^T K dPhi + Phi^T dK Phi)`` and ``dS = -S dF S``.
   (The shortcut ``dF = -sum Phi^T dK Phi`` is not exact here: the rate-of-warping
   problem is not a minimum of the section energy.)
4. **Mass.** The section mass per length and its moments are linear in the wall mass
   moments, so ``d mass_matrix`` follows directly.
5. **Benscoter** (``benscoter=True``). The torsional warping ``omega`` is one more linear
   solve with the same wall-law matrices, and its rigid part is removed by a 3 x 3 solve in
   the walls' axial stiffness; both are differentiated. The 8 x 8 stiffness
   ``sum w G^T K G`` (``G`` the wall strains of the beam strains, ``omega_s d`` and
   of ``psi'``, which stretches the walls by ``omega`` and bends them by its slope through the
   thickness) and the warping inertia ``int rho omega^2 dA`` then follow by the product rule.
6. **Second-order terms** (``geometric=True``). ``geometric_terms`` sums the wall
   resultants of the Saint-Venant wall strains against the section geometry, linear in
   the wall law and in the strain fields, so ``dH`` takes the derivative law and fields.
7. **GBT** (``gbt_section_derivative``). The GBT matrices integrate the cross-section modes
   against the GBT wall law (``N_ss`` released). The distortional modes are eigenvectors of
   ``B x = lambda C x`` and the shear-lag modes of ``E x = mu A x`` in the complement of the
   Saint-Venant warping; their derivatives follow from the eigenproblems, expanded on the
   other eigenvectors, which complete the space. Only the components that leave the span
   of the modes kept are formed: a GBT beam with one section does not see a change of basis
   within a block, its amplitudes being free.

Public API
----------
LayupParameter, laminate_derivative, wall_law_derivative, SectionDerivative,
section_derivative, gbt_section_derivative, SectionAnalysisDerivative,
section_analysis_derivative.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, Mapping, Optional, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.thin_walled.laminate import OFFSET_RATE, WallLaminate, interface_derivative
from anisotropic_section_model.thin_walled.wall_stiffness import WALL_RESULTANTS, WALL_STRAINS  # noqa: F401

__all__ = ["LayupParameter", "laminate_derivative", "wall_law_derivative", "SectionDerivative", "section_derivative",
           "gbt_section_derivative", "SectionAnalysisDerivative", "section_analysis_derivative"]

KINDS = ("angle", "thickness")


@dataclass(frozen=True)
class LayupParameter:
    """Ply ``ply`` (0-based, bottom first) of laminate ``laminate_id``: its ``angle`` (per degree)
    or ``thickness`` (per metre).

    ``fixed_surface`` is the surface of the laminate that stays in place when the ply thickens:
    ``"mid-plane"`` (the default: the laminate's ``offset`` is held), ``"top"`` (the face its
    last ply ends on) or ``"bottom"``. A skin or cap cut from a blade lists its plies from the
    inside out and keeps its outer face on the outer mould line, which is ``"top"``
    (``ThinWalledSection.fixed_surfaces`` says which a section's walls keep). With the default,
    the thickness derivatives of such a wall are wrong: they let its outer face move out by half
    the change. An angle moves no surface, so there it changes nothing."""

    laminate_id: int
    ply: int
    kind: str
    fixed_surface: str = "mid-plane"

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise ValueError(f"kind must be one of {KINDS}, got {self.kind!r}")
        if self.fixed_surface not in OFFSET_RATE:
            raise ValueError(f"fixed_surface must be one of {tuple(OFFSET_RATE)}, got {self.fixed_surface!r}")

    @property
    def label(self) -> str:
        held = "" if self.kind == "angle" or self.fixed_surface == "mid-plane" else f"@{self.fixed_surface}"
        return f"L{self.laminate_id}.p{self.ply + 1}.{self.kind}{held}"


def _dT(theta: float) -> np.ndarray:
    """``d T_eps / d theta`` (per radian) of ``laminate.strain_rotation``."""
    c, s = np.cos(theta), np.sin(theta)
    return np.array([
        [-2 * c * s, 2 * c * s, c * c - s * s],
        [2 * c * s, -2 * c * s, -(c * c - s * s)],
        [-2 * (c * c - s * s), 2 * (c * c - s * s), -4 * c * s],
    ])


def laminate_derivative(lam: WallLaminate, param: LayupParameter) -> Tuple[np.ndarray, np.ndarray]:
    """``d ABD`` (6, 6) and ``d [m0, m1, m2]`` (the mass moments ``int rho n^p dn``, p = 0, 1, 2)."""
    from anisotropic_section_model.thin_walled.laminate import ply_angle_rad, ply_density, strain_rotation

    if param.kind not in KINDS:
        raise ValueError(f"a thin wall takes a ply's angle or thickness, not {param.kind!r} (a ply's tilt "
                         "is a parameter of a 2D mesh: solid.layup_sensitivity.TiltParameter)")
    k = int(param.ply)
    if not 0 <= k < len(lam.plies):
        raise ValueError(f"laminate {param.laminate_id} has {len(lam.plies)} plies, asked for ply {k + 1}")
    z = lam.interfaces
    dM = [np.zeros((3, 3)) for _ in range(3)]
    dm = np.zeros(3)
    if param.kind == "angle":
        p = lam.lcm_plies[k]
        T = strain_rotation(ply_angle_rad(p))
        dTk = _dT(ply_angle_rad(p)) * np.pi / 180.0
        Q = np.array(p.Q, dtype=np.float64)
        dQ = dTk.T @ Q @ T + T.T @ Q @ dTk
        for i, power in enumerate((1, 2, 3)):
            dM[i] = dQ * (z[k + 1] ** power - z[k] ** power) / power
    else:
        dz = interface_derivative(len(lam.plies), k, param.fixed_surface)
        for i, power in enumerate((1, 2, 3)):
            for j, p in enumerate(lam.lcm_plies):
                dM[i] += np.array(p.Q_bar, dtype=np.float64) * (z[j + 1] ** (power - 1) * dz[j + 1] - z[j] ** (power - 1) * dz[j])
        for power in range(3):
            dm[power] = sum(ply_density(p) * (z[j + 1] ** power * dz[j + 1] - z[j] ** power * dz[j])
                            for j, p in enumerate(lam.lcm_plies))
    dA, dB, dD = dM
    return np.block([[dA, dB], [dB, dD]]), dm


def wall_law_derivative(lam: WallLaminate, dABD: np.ndarray, hoop: str = "free") -> np.ndarray:
    """``d wall_law(lam, hoop)`` (4, 4; 6, 6 for ``"deformable"``) for a change ``dABD`` of the
    laminate stiffness."""
    if hoop == "deformable":
        return 0.5 * (dABD + dABD.T)
    released = ("N_ss",) if hoop == "restrained" else ("N_ss", "M_ss")
    rel = [WALL_RESULTANTS.index(r) for r in released]
    kept = [i for i in range(6) if i not in rel]
    K = lam.ABD()
    P = np.zeros((6, len(kept)))
    P[kept, np.arange(len(kept))] = 1.0
    P[rel] = -np.linalg.solve(K[np.ix_(rel, rel)], K[np.ix_(rel, kept)])
    dKc = P.T @ dABD @ P
    dKc = 0.5 * (dKc + dKc.T)
    strains = [WALL_STRAINS[i] for i in kept]
    keep = [strains.index(n) for n in WALL_STRAINS if n in strains]
    if hoop == "restrained":
        keep = [strains.index(n) for n in ("eps_xx", "eps_ss", "gamma_xs", "kappa_xx", "kappa_xs")
                if n in strains]
    return dKc[np.ix_(keep, keep)]


@dataclass(frozen=True)
class SectionDerivative:
    """Derivatives of a section for one ``LayupParameter``, in frame B (contract v3).

    ``flexibility``, ``stiffness`` (6, 6 on ``axes.STRAINS``, about the origin), ``mass``
    (the derivative of each mass integral: ``m``, ``mX`` = int rho X, ``mY``, ``XX`` =
    int rho Y^2 (``SectionAnalysis.mass["I_XX"]``), ``YY``, ``XY``) and ``mass_matrix`` (6, 6,
    as ``SectionAnalysis.mass_matrix``). Every other field maps as the ``SectionAnalysis``
    field of the same name; ``warping_fields`` keep the solver's warping degrees of freedom
    as rows, with one column per unit B force, and ``beam_strains`` are B strains per unit B
    force. Inside the solvers (``frame == "engine"``) the fields are in the engine frame and
    ``mass`` has the keys ``m``, ``mz``, ``my``, ``zz``, ``yy``, ``yz``.
    """

    parameter: LayupParameter
    flexibility: npt.NDArray[np.float64]
    stiffness: npt.NDArray[np.float64]
    mass: Dict[str, float]
    mass_matrix: npt.NDArray[np.float64]
    #: right-handed ``d benscoter_stiffness`` (8, 8) and ``d warping_inertia``, with ``benscoter=True``
    benscoter_stiffness: Optional[npt.NDArray[np.float64]] = None
    warping_inertia: float = 0.0
    #: right-handed ``d geometric_terms`` (7, 6), with ``geometric=True``
    geometric_terms: Optional[npt.NDArray[np.float64]] = None
    #: ``d axial_points[:, 2]``: the axial wall stiffness weights (``with_pretwist`` is linear in them)
    axial_weights: Optional[npt.NDArray[np.float64]] = None
    #: ``d A`` of the parameter's laminate, ``A`` the axial wall stiffness of ``beam_wall_stiffness``
    #: (the taper coupling ``sum A_l parts[l]`` is linear in it)
    wall_axial: float = 0.0
    #: right-handed GBT stiffness, mass and geometric tensors with the modes held fixed
    #: (``gbt_section_derivative``), for GBT elements
    gbt_stiffness: Optional[npt.NDArray[np.float64]] = None
    gbt_mass: Optional[npt.NDArray[np.float64]] = None
    gbt_geometric: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
    #: ``(dW0, dW1)``: the Saint-Venant warping fields (free DOFs, per unit section force)
    warping_fields: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
    #: ``(dP0, dP1)``: the Saint-Venant beam strains (6, 6) per unit section force; with
    #: ``warping_fields`` they give the derivative of the wall strains (stress recovery)
    beam_strains: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
    #: ``d axial_points[:, :2]``: how the axial quadrature points move (a ply thickness of a
    #: section meshed in 2D; ``None`` where they stay put, as on wall mid-lines)
    axial_positions: Optional[npt.NDArray[np.float64]] = None
    #: ``d`` of the section's taper coupling (``thin_walled.taper.taper_derivative``), when the
    #: derivative was taken with its taper; ``section_analysis_derivative`` adds it
    taper: Optional[Any] = None
    #: ``d damping`` (6, 6), the section's loss stiffness (``SolidSectionAnalysis.damping_matrix``),
    #: on a section whose materials carry loss factors; ``None`` otherwise
    damping: Optional[npt.NDArray[np.float64]] = None
    #: ``d mode_basis`` (``solid.mode_basis_derivative.ModeBasisDerivative``) when
    #: ``solid_section_derivative`` was asked for the section's mode basis; ``None`` otherwise
    mode_basis: Optional[Any] = None
    #: ``d hygrothermal``: per named load, a ``SectionHygrothermal`` of the derivatives of its
    #: free beam strains and forces, when ``solid_section_derivative`` was given the loads
    hygrothermal: Optional[Dict[str, Any]] = None
    #: ``"B"`` as ``section_derivative`` and ``solid_section_derivative`` hand it out (contract
    #: v3); ``"engine"`` inside the solvers
    frame: str = "engine"


def _assemble(an, laws: Dict[int, np.ndarray]) -> Dict[str, np.ndarray]:
    """The section matrices of ``an._matrices`` with the wall laws replaced by ``laws``
    (every matrix is linear in them; the warping constraint ``D`` is left out)."""
    nd = an.n_law_dof
    out = {k: np.zeros(s) for k, s in (("E", (nd, nd)), ("C", (nd, nd)), ("R", (nd, 6)), ("L", (nd, 6)),
                                        ("Ly", (nd, 6)), ("A", (6, 6)), ("Q", (6, 6)))}
    lid_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    for g in (p.law for p in an._gauss_points):
        K = laws.get(lid_of[g.wall_id])
        if K is None:
            continue
        d, wt = g.dofs, g.weight
        KB, KZ, KY = K @ g.B_local, K @ g.Z, K @ g.Y
        ix = np.ix_(d, d)
        np.add.at(out["E"], ix, wt * g.B_local.T @ KB)
        np.add.at(out["C"], ix, wt * KB.T @ g.Nx_local)
        np.add.at(out["R"], d, wt * g.B_local.T @ KZ)
        np.add.at(out["L"], d, wt * g.Nx_local.T @ KZ)
        np.add.at(out["Ly"], d, wt * g.B_local.T @ KY)
        out["A"] += wt * g.Z.T @ KZ
        out["Q"] += wt * g.Z.T @ KY
    return out


def _constraint_derivative(an, laminate_id: int) -> np.ndarray:
    """``d D`` of the warping constraint per unit wall thickness of laminate ``laminate_id``.

    ``D`` spans ``int t U^T U`` (``U`` the displacement interpolation) times the rigid modes
    (orthonormal, ``D = M2 R V / s`` with the kept singular vectors, whose ``V / s``
    ``_matrices`` keeps as ``T``). Only its span constrains the warping, so holding ``V`` and
    ``s`` gives the same tangent of the solution's primal part; the span
    moves with the walls' thickness, and the rigid warping it removes (``w = y`` with a
    shear ``gamma_xy``, ...) is not energy-free in the free strains of a load, so a
    thickness reaches the free beam's shear strains through it."""
    nd = an.n_law_dof
    lid_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    dM2 = np.zeros((nd, nd))
    for g in (p.law for p in an._gauss_points):
        if lid_of[g.wall_id] == laminate_id:
            np.add.at(dM2, np.ix_(g.dofs, g.dofs), g.weight * g.U_local.T @ g.U_local)
    return dM2 @ an._law_rigid_modes @ an._matrices["T"]


def _with_multipliers(an, W: np.ndarray, P: np.ndarray, top: np.ndarray) -> np.ndarray:
    """The full solution vector(s) of ``an._system`` from the warping ``W`` and beam strains
    ``P`` of a solve whose warping rows had the right-hand side ``top``: the constraint's
    multipliers ``lambda = D^T (top - E W - R P)`` (``D`` orthonormal), which ``dD`` meets."""
    m = an._matrices
    nd = an.n_law_dof
    D = m["D"]
    X = np.zeros((an._system.shape[0],) + W.shape[1:])
    X[:nd], X[nd:nd + 6] = W, P
    X[nd + 6:] = D.T @ (top - m["E"] @ W - m["R"] @ P)
    return X


def _system_derivative(an, laminate_id: int, dlaw: np.ndarray, dmx: Optional[Dict[str, np.ndarray]] = None,
                       dthick: float = 0.0) -> np.ndarray:
    """``d an._system`` for a change ``dlaw`` of laminate ``laminate_id``'s wall law and
    ``dthick`` of its thickness (the warping constraint, ``_constraint_derivative``)."""
    if dmx is None:
        dmx = _assemble(an, {laminate_id: dlaw})
    nd = an.n_law_dof
    dS = np.zeros(an._system.shape)
    dS[:nd, :nd] = dmx["E"]
    dS[:nd, nd:nd + 6] = dmx["R"]
    dS[nd:nd + 6, :nd] = dmx["R"].T
    dS[nd:nd + 6, nd:nd + 6] = dmx["A"]
    if dthick:
        dD = dthick * _constraint_derivative(an, laminate_id)
        dS[:nd, nd + 6:] = dD
        dS[nd + 6:, :nd] = dD.T
    return dS


def section_derivative(an, param: LayupParameter, benscoter: bool = False,
                       geometric: bool = False, taper=None, *,
                       hygrothermal: Optional[Mapping[str, Any]] = None) -> SectionDerivative:
    """Exact derivatives of the section stiffness, flexibility and mass for ``param``.

    By default a thickness holds the mid-plane of the wall's laminate in place. Where the outer
    shape is fixed instead, as on the skins and caps of a blade, that is the wrong derivative
    until ``param.fixed_surface`` is set (``"top"`` there: ``ThinWalledSection.fixed_surfaces``).

    ``an`` is a ``ThinWalledSectionAnalysis``, straight or solved with ``initial_curvature``.
    A parameter of a laminate the section does not use gives zeros. ``benscoter=True`` adds
    the derivatives of the Benscoter stiffness and the warping inertia, ``geometric=True``
    that of the second-order terms (both straight sections only, as the section's own), a
    ``taper`` (``thin_walled.taper.SectionTaper`` of this section) that of its coupling
    (``SectionDerivative.taper``), and ``hygrothermal`` (name -> engine-frame load, as
    ``SectionAnalysis.from_thin_walled(hygrothermal=)`` takes it) the derivatives of each
    load's free beam (``SectionDerivative.hygrothermal``,
    ``thin_walled.hygrothermal_derivative``).
    """
    if taper is not None:
        _points_only(an, "the layup derivatives of a taper coupling")
    d = _engine_section_derivative(an, param, benscoter, geometric, taper)
    if hygrothermal:
        from dataclasses import replace

        from anisotropic_section_model.section_analysis import SectionHygrothermal
        from anisotropic_section_model.thin_walled.hygrothermal_derivative import hygrothermal_derivative

        out = {}
        for name, load in hygrothermal.items():
            h = hygrothermal_derivative(an, load, param, d)
            out[str(name)] = SectionHygrothermal(h.free_strains, h.forces)
        d = replace(d, hygrothermal=out)
    return derivative_to_b(d)


def _points_only(an, what: str) -> None:
    """Refuse a section whose walls end at each other's faces, for what does not yet follow the ends
    as a ply moves them (``_moved_ends``)."""
    if getattr(an, "junctions", "points") != "points":
        raise NotImplementedError(f'{what} are not built for junctions="faces" yet: a ply also moves the faces '
                                  "the walls end at. The stiffness, flexibility, mass, hygrothermal and "
                                  "strength derivatives are.")


def _engine_section_derivative(an, param: LayupParameter, benscoter: bool = False, geometric: bool = False,
                               taper=None, ends: bool = True) -> SectionDerivative:
    """``section_derivative`` in the engine frame (the solvers' own). ``ends=False`` holds the faces
    the walls end at (``junctions="faces"``): the wall laws' share alone."""
    d = _section_derivative(an, param, benscoter, geometric, ends)
    if taper is None:
        return d
    from dataclasses import replace

    from anisotropic_section_model.thin_walled.taper import taper_derivative

    return replace(d, taper=taper_derivative(taper, d))


#: derivative mass keys, B from engine
_DMASS_TO_B = {"m": "m", "mz": "mX", "my": "mY", "zz": "XX", "yy": "YY", "yz": "XY"}


def derivative_to_b(d: SectionDerivative) -> SectionDerivative:
    """An engine-frame ``SectionDerivative`` in frame B (exact: a signed permutation)."""
    from anisotropic_section_model.section_analysis import _convert_fields

    return _convert_fields(d, True, {"mass": _DMASS_TO_B})


def _derivative_to_engine(d: SectionDerivative) -> SectionDerivative:
    if d.frame == "engine":
        return d
    from anisotropic_section_model.section_analysis import _convert_fields

    return _convert_fields(d, False, {"mass": _DMASS_TO_B})


def _section_derivative(an, param: LayupParameter, benscoter: bool, geometric: bool,
                        ends: bool = True) -> SectionDerivative:
    from anisotropic_section_model.thin_walled.section_analysis import _solve

    faces = getattr(an, "junctions", "points") != "points"
    if faces and (benscoter or geometric):
        raise NotImplementedError('with junctions="faces" the layup derivatives of the stiffness, flexibility and '
                                  "mass are built, those of the Benscoter and second-order terms not yet")
    curved = getattr(an, "_rates", None) is not None
    if faces and curved:
        raise NotImplementedError('with junctions="faces" the layup derivatives of a section solved with '
                                  "initial_curvature are not built yet")
    if curved and benscoter:
        raise ValueError("no Benscoter terms for a section solved with initial_curvature yet")
    if curved and geometric:
        raise ValueError("no second-order terms for a section solved with initial_curvature yet")
    lam = an.laminates.get(param.laminate_id)
    used = lam is not None and any(w.laminate_id == param.laminate_id for w in an.section.walls)
    if not used:
        z6 = np.zeros((6, 6))
        return SectionDerivative(param, z6, z6.copy(), {k: 0.0 for k in ("m", "my", "mz", "yy", "zz", "yz")},
                                 z6.copy(), np.zeros((8, 8)) if benscoter else None, 0.0,
                                 np.zeros((7, 6)) if geometric else None, np.zeros(len(an._gauss_points)),
                                 _wall_axial_derivative(lam, param) if lam is not None else 0.0)
    dABD, dm = laminate_derivative(lam, param)
    dlaw = wall_law_derivative(lam, dABD, an.hoop)
    # the law of the warping points: the wall free of hoop resultants on a deformable section
    dwall = wall_law_derivative(lam, dABD, "free") if an.deformable else dlaw

    m = an._matrices
    dmx = _assemble(an, {param.laminate_id: dlaw})
    S = an._system
    nd = an.n_law_dof
    # walls that end at each other's faces: the ply also moves those ends, with the laws held
    moved = _moved_ends(an, param) if faces and ends else None
    if moved is not None:
        for key in dmx:
            rate = _rate(moved, lambda c, key=key: c._matrices[key])
            dmx[key] = dmx[key] + (rate.toarray() if hasattr(rate, "toarray") else rate)
    dS = _system_derivative(an, param.laminate_id, dlaw, dmx, float(param.kind == "thickness"))
    if moved is not None:
        dD = _rate(moved, lambda c: c._thickness_product @ c._law_rigid_modes) @ m["T"]
        dS[:nd, nd + 6:] += dD
        dS[nd + 6:, :nd] += dD.T
    sol = an._solution
    W1, P1, W0, P0 = sol["W1"], sol["P1"], sol["W0"], sol["P0"]
    # a thickness moves the warping constraint, which meets the solution's multipliers
    n_tot = S.shape[0]
    X1 = _with_multipliers(an, W1, P1, np.zeros((nd, 6)))
    dX1 = _solve(S, -dS @ X1)
    dW1, dP1 = dX1[:nd], dX1[nd:nd + 6]

    C, Lm, Ly, Q = m["C"], m["L"], m["Ly"], m["Q"]
    dC, dL, dLy, dQ = dmx["C"], dmx["L"], dmx["Ly"], dmx["Q"]
    X0 = _with_multipliers(an, W0, P0, -(C - C.T) @ W1 + (Lm - Ly) @ P1)
    drhs = np.zeros((n_tot, 6))
    drhs[:nd] = -(dC - dC.T) @ W1 - (C - C.T) @ dW1 + (dL - dLy) @ P1 + (Lm - Ly) @ dP1
    drhs[nd:nd + 6] = -(dL - dLy).T @ W1 - (Lm - Ly).T @ dW1 - (dQ - dQ.T) @ P1 - (Q - Q.T) @ dP1
    dX0 = _solve(S, drhs - dS @ X0)
    dW0, dP0 = dX0[:nd], dX0[nd:nd + 6]

    lid_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    dF = np.zeros((6, 6))
    walls = len(an._gauss_points)
    for i, g in enumerate(p.law for p in an._law_points):       # the buried ends that slip come last
        Phi = g.strains(P0, P1, W0, W1)
        dPhi = g.strains(dP0, dP1, dW0, dW1)
        KdPhi = g.K @ dPhi
        dF += g.weight * (dPhi.T @ g.K @ Phi + Phi.T @ KdPhi)
        if i < walls and lid_of[g.wall_id] == param.laminate_id:
            dF += g.weight * Phi.T @ dlaw @ Phi
    if moved is not None:
        dF += _rate(moved, lambda c: sum(g.weight * g.strains(P0, P1, W0, W1).T @ g.K @ g.strains(P0, P1, W0, W1)
                                         for g in (p.law for p in c._law_points)))
    dF = 0.5 * (dF + dF.T)
    Ks = an._straight_stiffness
    dK = -Ks @ dF @ Ks
    dK = 0.5 * (dK + dK.T)
    if curved:
        return _curved_derivative(an, param, lam, dABD, dK, dwall)
    dmass = _mass_derivative(an, param.laminate_id, dm)
    if moved is not None:
        shift = _rate(moved, _mass_integrals)
        dmass = {key: value + float(shift[i]) for i, (key, value) in enumerate(dmass.items())}
    dK8, dI = None, 0.0
    if benscoter:
        dK8, dI = _benscoter_derivative(an, param.laminate_id, dlaw, dwall, dmx, dm, (P0, P1, W0, W1),
                                        (dP0, dP1, dW0, dW1), dK)
    dH = None
    if geometric:
        from types import SimpleNamespace

        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        rows = type(an)._geometric_rows
        dH = np.zeros((7, 6))
        for g in (p.law for p in an._gauss_points):
            Phi = g.strains(P0, P1, W0, W1)
            dPhi = g.strains(dP0, dP1, dW0, dW1)
            dH += rows(g, dPhi, dPhi @ T_RATE)
            if lid_of[g.wall_id] == param.laminate_id:
                gd = SimpleNamespace(K=dlaw, kept=g.kept, position=g.position, normal=g.normal, weight=g.weight)
                dH += rows(gd, Phi, Phi @ T_RATE)
    dwE = np.array([g.weight * dwall[0, 0] if lid_of[g.wall_id] == param.laminate_id else 0.0
                    for g in an._gauss_points])
    dr = None
    if moved is not None:
        points = _rate(moved, lambda c: c.axial_points)
        dwE, dr = dwE + points[:, 2], points[:, :2]
    return SectionDerivative(param, dF, dK, dmass, _mass_matrix(dmass), dK8, dI, dH, dwE,
                             _wall_axial_derivative(lam, param), warping_fields=(dW0, dW1),
                             beam_strains=(dP0, dP1), axial_positions=dr)


#: step of the difference that moves the walls' ends (``_moved_ends``): a fraction of the ply's
#: thickness, or degrees
_END_STEP = {"thickness": 1e-4, "angle": 1e-3}


def _moved_ends(an, param: LayupParameter):
    """The section of ``an`` twice, its laminates and laws as they are, its walls ending where they
    would with ``param`` a step ``h`` up and down (``thin_walled.junctions``): ``(up, down, h)``.

    A section with ``junctions="faces"`` depends on a ply in two ways: through the wall laws, which
    the derivative takes in closed form, and through where the walls end (the heights of the
    faces, and the stiffness a buried end slips against), which this carries. The matrices are
    smooth in the ends, so their central difference is good to about ``1e-8`` of them."""
    from anisotropic_section_model.thin_walled.junctions import wall_ends
    from anisotropic_section_model.thin_walled.stress_derivative import _with_ply

    cached = an.__dict__.get("_moved_ends_of")
    if cached is not None and cached[0] == (param.laminate_id, param.ply, param.kind, param.fixed_surface):
        return cached[1]
    lam = an.laminates[param.laminate_id]
    h = _END_STEP[param.kind] * (float(lam.lcm_plies[param.ply].thickness) if param.kind == "thickness" else 1.0)
    out = []
    for sign in (1.0, -1.0):
        laminates = dict(an.laminates)
        laminates[param.laminate_id] = _with_ply(lam, param.ply, param.kind, sign * h, param.fixed_surface)
        c = type(an)(an.section, an.laminates, hoop=an.hoop, n_sub=an.n_sub, junctions=an.junctions)
        c._ends = wall_ends(an.section, laminates)
        c._build_dofs()
        if c.n_law_dof != an.n_law_dof or c._stands != an._stands:
            raise NotImplementedError(f"{param.label}: a joint of the section changes kind at this value")
        out.append(c)
    an.__dict__["_moved_ends_of"] = ((param.laminate_id, param.ply, param.kind, param.fixed_surface), (out[0], out[1], h))
    return out[0], out[1], h


def _mass_integrals(an) -> np.ndarray:
    """``mass_properties`` as the integrals ``m, my, mz, yy, zz, yz`` (the keys of ``_mass_derivative``)."""
    p = an.mass_properties
    return np.array([p["m"], p["m"] * p["y_m"], p["m"] * p["z_m"], p["I_yy"], p["I_zz"], p["I_yz"]])


def _rate(moved, of):
    up, down, h = moved
    return (of(up) - of(down)) / (2.0 * h)


def _curved_derivative(an, param: LayupParameter, lam: WallLaminate, dABD: np.ndarray, dK_straight: np.ndarray,
                       dlaw: np.ndarray) -> SectionDerivative:
    """The derivative of a section solved with ``initial_curvature``: its stiffness is the
    straight one plus the ring model's change from zero rates (``curved_stiffness``), so
    ``dK`` is the straight ``dK`` plus that change's derivative
    (``curved_stiffness_derivative``, the ring model's tangent solve), or the ring model's own
    derivative for a deformable section; the flexibility is
    its inverse and the mass carries the metric (``_curved_mass_derivative``). The section
    has no wall strains, Benscoter or second-order terms on a curved beam, nor their
    derivatives."""
    from anisotropic_section_model.thin_walled.initial_curvature import curved_stiffness_derivative

    dthick = float(param.kind == "thickness")
    dK = curved_stiffness_derivative(an, an._rates, param.laminate_id, dABD, dthick)
    if not an.deformable:
        dK = dK + dK_straight
    dK = 0.5 * (dK + dK.T)
    F = an._flexibility
    dF = -F @ dK @ F
    dmass = _curved_mass_derivative(an, param)
    lid_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    dwE = np.array([g.weight * dlaw[0, 0] if lid_of[g.wall_id] == param.laminate_id else 0.0
                    for g in an._gauss_points])
    return SectionDerivative(param, 0.5 * (dF + dF.T), dK, dmass, _mass_matrix(dmass), None, 0.0, None, dwE,
                             _wall_axial_derivative(lam, param))


def _curved_mass_derivative(an, param: LayupParameter) -> Dict[str, float]:
    """Derivatives of ``_curved_mass_properties``. Along a wall normal ``n`` at the mid-line
    point ``p`` the integrands (density times the metric ``1 - y k3 + z k2`` times ``1``,
    ``y``, ``z``, ``y^2``, ``z^2``, ``y z`` at ``(y, z) = p + zeta n``) are cubics in
    ``zeta``, so each integral is a sum of the wall's mass moments ``int rho zeta^j``,
    ``j = 0..3``, whose derivatives follow from those of the ply interfaces; along the wall
    they are cubics too (two Gauss points, as the section's own rule)."""
    from anisotropic_section_model.thin_walled.laminate import ply_density

    tot = dict(m=0.0, my=0.0, mz=0.0, yy=0.0, zz=0.0, yz=0.0)
    lam = an.laminates[param.laminate_id]
    if param.kind != "thickness":
        return tot
    z = lam.interfaces
    dz = interface_derivative(len(lam.plies), int(param.ply), param.fixed_surface)
    rho = [ply_density(p) for p in lam.lcm_plies]
    dmom = np.array([sum(r * (z[j + 1] ** q * dz[j + 1] - z[j] ** q * dz[j]) for j, r in enumerate(rho))
                     for q in range(4)])
    _, k2, k3 = an._rates
    sec = an.section
    P = np.polynomial.polynomial
    xg, wg = np.polynomial.legendre.leggauss(2)
    for w in sec.walls:
        if w.laminate_id != param.laminate_id:
            continue
        a, b = sec.endpoints(w)
        L = sec.length(w)
        nrm = np.asarray(sec.normal(w), dtype=np.float64)
        for xs, ws in zip(xg, wg):
            mid = a + 0.5 * (1.0 + xs) * (b - a)
            y, zz = np.array([mid[0], nrm[0]]), np.array([mid[1], nrm[1]])   # in powers of zeta
            g = P.polyadd(P.polymul([-k3], y), P.polymul([k2], zz))
            g = P.polyadd(g, [1.0])
            f = 0.5 * L * ws
            for key, poly in (("m", g), ("my", P.polymul(g, y)), ("mz", P.polymul(g, zz)),
                              ("zz", P.polymul(g, P.polymul(y, y))), ("yy", P.polymul(g, P.polymul(zz, zz))),
                              ("yz", P.polymul(g, P.polymul(y, zz)))):
                c = np.zeros(4)
                c[:len(poly)] = poly
                tot[key] += f * float(c @ dmom)
    return tot


def _wall_axial_derivative(lam: WallLaminate, param: LayupParameter) -> float:
    """``d A`` of ``beam_wall_stiffness(lam)`` (``N_ss = M_ss = 0``), the taper coupling's wall stiffness."""
    dABD, _ = laminate_derivative(lam, param)
    return float(wall_law_derivative(lam, dABD, "free")[0, 0])


def _in_plane_response_derivative(an, laminate_id, dlaw, field, dfield, U):
    """``d`` of ``an._in_plane_response(field)`` (``U``), whose field moves by ``dfield``."""
    from anisotropic_section_model.thin_walled.section_analysis import _solve

    if not an.deformable:
        return np.zeros_like(U)
    nd = an.n_dof
    out = np.zeros_like(U)
    for w, g in _wall_points(an):
        law = g.law
        f = law.K[:, law.kept] @ dfield(g)
        if w.laminate_id == laminate_id:
            f = f + dlaw @ an._field_strains(g, field(g), U)
        out[law.dofs[4:]] -= g.weight * law.B_local[:, 4:].T @ f
    S, _ = an._in_plane
    out[nd:] = _solve(S, np.vstack([out[nd:], np.zeros((3, U.shape[1]))]))[:an.n_law_dof - nd]
    return out


def _wall_points(an):
    """``(wall, point)`` of every Gauss point."""
    walls = {w.wall_id: w for w in an.section.walls}
    return [(walls[g.wall_id], g) for g in an._gauss_points]


def _torsional_warping_derivative(an, dmx) -> np.ndarray:
    """That of ``an._torsion_fields[1]``, ``dmx`` being the rates of the section's matrices.

    ``E omega = -R[:, 5]`` with the constant (and the rigid motions in the plane) fixed; the constraint only sets those,
    which strain no wall or are taken out by the caller, so it is not differentiated."""
    from anisotropic_section_model.thin_walled.section_analysis import _bordered, _solve

    x, nl = an._torsion_fields[1], an.n_law_dof
    rhs = np.zeros(x.size)
    rhs[:nl] = -dmx["R"][:, 5] - dmx["E"] @ x[:nl]
    return _solve(_bordered(an._matrices["E"], an._torsion_constraint), rhs)


def _benscoter_derivative(an, laminate_id, dlaw, dwall, dmx, dm, sol, dsol, dKs):
    """``(d benscoter_stiffness, d warping_inertia)``, right-handed (module docstring, step 5)."""
    from anisotropic_section_model.thin_walled.section_analysis import _grown_moments, _mass_moments

    nd, nl = an.n_dof, an.n_law_dof
    omega, c = an._torsion_warping
    dx = _torsional_warping_derivative(an, dmx)
    domega = dx[:nd]

    # the rigid part of omega, removed in the axial energy; the in-plane response's own change
    # does no work on the relaxed fields
    points = _wall_points(an)
    U3, Ut = an._axial_response
    G3, dG3 = np.zeros((3, 3)), np.zeros((3, 3))
    db = np.zeros(3)
    for w, g in points:
        M = an._field_strains(g, an._rigid_axial_field(g), U3)
        KM = g.law.K @ M
        G3 += g.weight * M.T @ KM
        db += g.weight * KM[g.law.kept[0]] * float(g.Nx_local[0] @ domega[g.dofs])
        if w.laminate_id == laminate_id:
            a = an._field_strains(g, an._torsion_axial_field(g), Ut)
            dG3 += g.weight * M.T @ dlaw @ M
            db += g.weight * (M.T @ dlaw @ a)[:, 0]
    dc = np.linalg.solve(G3, db - dG3 @ c)

    curved = _curved_lag_derivative(an, domega, laminate_id, dwall)

    def dfield(g):
        """``d`` of ``an._benscoter_field(g)``: ``omega`` and its slopes along and through the wall."""
        t_y, t_z = g.normal[1], -g.normal[0]
        y, z = g.position
        out = np.zeros((4, 2))
        out[1, 0] = float(g.B_local[1] @ domega[g.dofs]) - (dc[1] * t_z - dc[2] * t_y)
        out[0, 1] = float(g.Nx_local[0] @ domega[g.dofs]) - (dc[0] + dc[1] * z - dc[2] * y)
        out[2, 1] = -float(an._rigid_axial_field(g)[2] @ dc)
        d_shear, out[3, 0] = curved(g)
        out[1, 0] += d_shear
        return out

    U = an._benscoter_response
    dU = _in_plane_response_derivative(an, laminate_id, dlaw, an._benscoter_field, dfield, U)
    if an.deformable:                                  # d carries the twist's own movement
        dU[nd:, 0] = dx[nd:nl]
    P0, P1, W0, W1 = sol
    dP0, dP1, dW0, dW1 = dsol
    Ks = an._stiffness
    dK8 = np.zeros((8, 8))
    dI = 0.0
    for w, g in points:
        law = g.law
        own = w.laminate_id == laminate_id
        Phi = law.strains(P0, P1, W0, W1)
        Gm = np.hstack([Phi @ Ks, an._field_strains(g, an._benscoter_field(g), U)])
        dGm = np.hstack([law.strains(dP0, dP1, dW0, dW1) @ Ks + Phi @ dKs, an._field_strains(g, dfield(g), dU)])
        KdG = law.K @ dGm
        dK8 += g.weight * (dGm.T @ law.K @ Gm + Gm.T @ KdG)
        # the warping and its slope through the wall, against the wall's mass moments
        om, dom = an._benscoter_field(g)[[0, 2], 1], dfield(g)[[0, 2], 1]
        m0, m1, m2 = _mass_moments(an.laminates[w.laminate_id])
        dI += g.weight * 2.0 * float(om @ np.array([[m0, m1], [m1, m2]]) @ dom)
        if own:
            dK8 += g.weight * Gm.T @ dlaw @ Gm
            dI += g.weight * float(om @ np.array([[dm[0], dm[1]], [dm[1], dm[2]]]) @ om)
    dK8 = 0.5 * (dK8 + dK8.T)
    dK8[:6, :6] = dKs
    K67 = an._benscoter[0][7, :6]                      # the couplings of ``d`` (an._benscoter_coupling)
    grown = _grown_moments()
    x = np.linalg.solve(Ks, K67)
    dK8[6, :6] = dK8[:6, 6] = (np.linalg.solve(Ks, dK8[7, :6] - dKs @ x)) @ grown @ Ks + x @ grown @ dKs
    return dK8, float(dI)


def _mass_derivative(an, laminate_id: int, dm: np.ndarray) -> Dict[str, float]:
    """Derivatives of the ``mass_properties`` integrals for wall mass moments changed by ``dm``."""
    sec = an.section
    tot = dict(m=0.0, my=0.0, mz=0.0, yy=0.0, zz=0.0, yz=0.0)
    m0, m1, m2 = dm
    for w in sec.walls:
        if w.laminate_id != laminate_id:
            continue
        a, b = sec.endpoints(w)
        s0, s1 = an.wall_span(w.wall_id) if hasattr(an, "wall_span") else (0.0, sec.length(w))
        t = (b - a) / sec.length(w)
        a, b, L = a + s0 * t, a + s1 * t, s1 - s0             # the wall's own material
        ny, nz = sec.normal(w)
        iy, iz = L * (a[0] + b[0]) / 2, L * (a[1] + b[1]) / 2
        iyy = L * (a[0] ** 2 + a[0] * b[0] + b[0] ** 2) / 3
        izz = L * (a[1] ** 2 + a[1] * b[1] + b[1] ** 2) / 3
        iyz = L * (2 * a[0] * a[1] + a[0] * b[1] + b[0] * a[1] + 2 * b[0] * b[1]) / 6
        tot["m"] += m0 * L
        tot["my"] += m0 * iy + m1 * ny * L
        tot["mz"] += m0 * iz + m1 * nz * L
        tot["zz"] += m0 * iyy + 2 * m1 * ny * iy + m2 * ny * ny * L
        tot["yy"] += m0 * izz + 2 * m1 * nz * iz + m2 * nz * nz * L
        tot["yz"] += m0 * iyz + m1 * (ny * iz + nz * iy) + m2 * ny * nz * L
    return tot


def _mass_matrix(t: Dict[str, float]) -> np.ndarray:
    """``SectionAnalysis.mass_matrix`` from the mass integrals (it is linear in them)."""
    M = np.zeros((6, 6))
    M[0, 0] = M[1, 1] = M[2, 2] = t["m"]
    Sy, Sz = t["mz"], t["my"]
    M[0, 4] = M[4, 0] = Sy
    M[0, 5] = M[5, 0] = -Sz
    M[1, 3] = M[3, 1] = -Sy
    M[2, 3] = M[3, 2] = Sz
    M[3, 3] = t["yy"] + t["zz"]
    M[4, 4] = t["yy"]
    M[5, 5] = t["zz"]
    M[4, 5] = M[5, 4] = -t["yz"]
    return M


def _gbt_law_derivative(lam: WallLaminate, dABD: np.ndarray) -> np.ndarray:
    """``d gbt_wall_stiffness(lam)`` (5, 5): ``N_ss`` released, ``P^T dABD P``."""
    rel = [WALL_RESULTANTS.index("N_ss")]
    kept = [i for i in range(6) if i not in rel]
    K = lam.ABD()
    P = np.zeros((6, 5))
    P[kept, np.arange(5)] = 1.0
    P[rel] = -np.linalg.solve(K[np.ix_(rel, rel)], K[np.ix_(rel, kept)])
    dK = P.T @ dABD @ P
    return 0.5 * (dK + dK.T)


def _ring_shear_rates(modes, lam: WallLaminate, param: LayupParameter, dlaw: np.ndarray) -> Tuple[float, float]:
    """``(d phi, d S)`` of a Mindlin wall's ring: the shear stiffness ``S`` (``ring_shear_stiffness``,
    LCM's ``transverse_shear_matrix[0, 0]``) has LCM's ``transverse_shear_derivatives``, and
    ``phi = 6 D / S`` with ``D`` the ring-bending entry of the GBT law. Zero for Kirchhoff walls."""
    if getattr(modes, "wall_theory", "kirchhoff") == "kirchhoff":
        return 0.0, 0.0
    from laminate_constitutive_model import transverse_shear_derivatives

    d_angle, d_thick = transverse_shear_derivatives(lam.laminate, modes._shear_model)
    dS = float((d_angle if param.kind == "angle" else d_thick)[int(param.ply)][0, 0])
    S = modes._shear[param.laminate_id]
    D = modes._laws[param.laminate_id][3, 3]
    return 6.0 * (dlaw[3, 3] / S - D * dS / S**2), dS


def _mode_derivative(modes, lid: int, dlaw: np.ndarray, n_modes: int, dphi: float = 0.0,
                     dS: float = 0.0) -> np.ndarray:
    """``dX`` of the first ``n_modes`` distortional modes, up to a change of basis of their span.

    The modes are eigenvectors of ``B x = lambda C x`` on the admissible frame space, whose
    other eigenvectors (the remaining distortional modes) and rigid modes (``B r = 0``)
    complete it. With ``r_k = (dB - lambda_k dC) x_k``, the component of ``dx_k`` on another
    mode ``x_j`` is ``-x_j^T r_k / ((lambda_j - lambda_k) x_j^T C x_j)`` and on the rigid modes
    ``R`` it solves ``R^T C R c = -R^T dC x_k``. The components on the first ``n_modes`` modes
    only turn the basis of their span, which a GBT beam does not see (its amplitudes are free
    within the block), so they are left out.
    """
    lam_all, X_all = modes._modes
    X, rest, R = X_all[:, :n_modes], X_all[:, n_modes:], modes._rigid
    W = np.hstack([rest, R])
    # W^T dC X and W^T dB X from the strains at each point: the entries of dB itself go as
    # 1 / le^3 and would drown a section with a very short wall in round-off (D6 GB-005)
    dC, dB = np.zeros((W.shape[1], n_modes)), np.zeros((W.shape[1], n_modes))

    def add(e, wt, f, g, law, S):
        """The energies of the strains ``f`` (of ``W``) and ``g`` (of ``X``) with ``law`` and ``S``."""
        d = modes._element_dofs(e)
        w, x = W[d], X[d]
        dC[:] += wt * np.vstack([f["u"] @ w, -f["w"] @ w]).T @ law[np.ix_([0, 2], [0, 2])] @ np.vstack(
            [g["u"] @ x, -g["w"] @ x])
        dB[:] += wt * (law[3, 3] * np.outer(f["th_s"] @ w, g["th_s"] @ x) + S * np.outer(f["gam"] @ w, g["gam"] @ x))

    xg, wg = np.polynomial.legendre.leggauss(5)
    for e, f, wt, l in modes._gauss():
        if l == lid:
            add(e, wt, f, f, dlaw, dS)
    if dphi:
        # Mindlin walls: the frame element's interpolation moves with phi = 6 D / S
        for e in modes._elements:
            if e["wall"].laminate_id != lid:
                continue
            K, S = modes._laws[lid], modes._shear[lid]
            for x, w in zip(xg, wg):
                xi = 0.5 * (1.0 + x)
                wt = 0.5 * w * e["le"]
                f, r = modes._fields(e, xi), modes._field_rates(e, xi, dphi)
                add(e, wt, f, r, K, S)
                add(e, wt, r, f, K, S)
    n_rest = rest.shape[1]
    YR, Yr = modes._strains(R)[0], modes._strains(rest)[0]
    cj = np.einsum("ik,ik->k", Yr, Yr)
    out = np.zeros((modes.n_frame_dof, n_modes))
    for k in range(n_modes):
        c = -(dB[:n_rest, k] - lam_all[k] * dC[:n_rest, k]) / ((lam_all[n_modes:] - lam_all[k]) * cj)
        out[:, k] = rest @ c + R @ np.linalg.solve(YR.T @ YR, -dC[n_rest:, k])
    return out


def _warping_derivative(modes, lid: int, dlaw_r: np.ndarray, d: SectionDerivative, n_shear: int) -> np.ndarray:
    """``dOmega`` of the warping modes, up to a change of basis of the Saint-Venant span.

    The Saint-Venant warping modes span ``D = W - Q (Q^T A Q)^-1 Q^T A W`` (``W = [W0, W1]``,
    ``Q`` the rigid axial fields, ``A`` the axial warping stiffness), so ``Omega_sv = D T`` and
    ``dOmega_sv = dD T``. The shear-lag modes ``x_k`` solve ``E x = mu A x + A Q' nu`` with
    ``Q'^T A x = 0`` (``Q' = [Q, Omega_sv]``, ``nu = (Q'^T A Q')^-1 Q'^T E x``); their other
    shear-lag modes and ``Q'`` complete the warping space, and the components of ``dx_k`` on
    them follow from the derivative of these equations, as for the distortional modes.
    """
    an = modes.analysis
    A = modes._axial_warping_stiffness
    lid_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    dA = np.zeros_like(A)
    for g in an._gauss_points:
        if lid_of[g.wall_id] == lid:
            np.add.at(dA, np.ix_(g.dofs, g.dofs), g.weight * dlaw_r[0, 0] * np.outer(g.Nx_local[0], g.Nx_local[0]))
    sol = an._solution
    W = np.hstack([sol["W0"], sol["W1"]])
    if d.warping_fields is None:
        raise ValueError("the section derivative has no warping fields")
    dW = np.hstack(d.warping_fields)
    U, sv, _ = np.linalg.svd(an._rigid_modes, full_matrices=False)
    Q = U[:, sv > 1e-12 * sv[0]]
    S = Q.T @ A @ Q
    G = np.linalg.solve(S, Q.T @ A)                       # (Q^T A Q)^-1 Q^T A
    dG = np.linalg.solve(S, Q.T @ dA) - np.linalg.solve(S, Q.T @ dA @ Q @ G)
    D = W - Q @ (G @ W)
    dD = dW - Q @ (G @ dW) - Q @ (dG @ W)
    Om = modes._check_warping(n_shear)
    n_sv = modes.n_sv_warping
    T, *_ = np.linalg.lstsq(D, Om[:, :n_sv], rcond=None)
    out = np.zeros_like(Om)
    out[:, :n_sv] = dD @ T
    if n_shear:
        full, _, mu = modes._warping_basis
        Xs, mus = full[:, n_sv:], mu[n_sv:]
        E = an._matrices["E"].toarray()
        dE = _assemble(an, {lid: dlaw_r})["E"]
        Qp = np.hstack([Q, Om[:, :n_sv]])
        dQp = np.hstack([np.zeros_like(Q), out[:, :n_sv]])
        QAQ = Qp.T @ A @ Qp
        rest = Xs[:, n_shear:]
        aj = np.einsum("ik,ij,jk->k", rest, A, rest)
        dAQ = dA @ Qp + A @ dQp
        for k in range(n_shear):
            x = Xs[:, k]
            nu = np.linalg.solve(QAQ, Qp.T @ (E @ x))
            r = dE @ x - mus[k] * (dA @ x) - dAQ @ nu
            c = -(rest.T @ r) / ((mus[n_shear:] - mus[k]) * aj)
            cq = np.linalg.solve(QAQ, -(dQp.T @ (A @ x) + Qp.T @ (dA @ x)))
            out[:, n_sv + k] = rest @ c + Qp @ cq
    return out


def gbt_section_derivative(modes, d: SectionDerivative, n_modes: int, n_shear: int = 0):
    """Derivatives of the GBT section matrices: ``(dK, dM, (dTX, dTY))``.

    ``modes`` is the ``CrossSectionModes`` of the section and ``d`` its ``section_derivative``
    (for the warping fields). The results are in the layout of ``SectionAnalysis.gbt_stiffness``,
    ``gbt_mass`` and ``gbt_geometric`` for ``n_modes`` and ``n_shear``, in the frame of ``d``
    (B as ``section_derivative`` gives it).
    """
    from anisotropic_section_model.section_analysis import _FIELD_MAPS

    _points_only(modes.analysis, "the layup derivatives of the GBT matrices")
    dK, dM, dG = _engine_gbt_section_derivative(modes, _derivative_to_engine(d), n_modes, n_shear)
    if d.frame == "engine":
        return dK, dM, dG
    return (_FIELD_MAPS["gbt_stiffness"](dK, True), _FIELD_MAPS["gbt_mass"](dM, True),
            _FIELD_MAPS["gbt_geometric"](dG, True))


def _twist_carried_derivative(modes, dmx, d_reach, dflex, dOm) -> Tuple[np.ndarray, np.ndarray]:
    """``(dq, dt)`` of ``CrossSectionModes._twist_carried``. ``dmx``: the rates of the section's matrices,
    ``d_reach`` that of ``_shear_reach``, ``dflex`` of the flexibility, ``dOm`` of the warping modes."""
    an = modes.analysis
    W, _, A, kept = modes._twist_warping
    F, dF = np.asarray(an._solution["flexibility"])[3:6, 3:6], dflex[3:6, 3:6]
    # Psi = F U with U the forces: the torque per unit twist, and the shears with the torque that undoes theirs
    r, dr = F[2] / F[2, 2], dF[2] / F[2, 2] - F[2] * dF[2, 2] / F[2, 2] ** 2
    Psi = np.column_stack([F[:, 2] / F[2, 2], F[:, :2] - np.outer(F[:, 2], r[:2])])
    dPsi = np.column_stack([dF[:, 2] / F[2, 2] - F[:, 2] * dF[2, 2] / F[2, 2] ** 2,
                            dF[:, :2] - np.outer(dF[:, 2], r[:2]) - np.outer(F[:, 2], dr[:2])])
    dt = dPsi[:, 0]
    if not W.shape[1]:
        return np.zeros(an.n_dof), dt
    E, dE = an._matrices["E"], dmx["E"]
    R, dR = an._matrices["R"][:, 3:6], np.asarray(dmx["R"])[:, 3:6]
    reach = modes._shear_reach
    Om, dOm = modes._check_warping(0), dOm[:, :modes.n_sv_warping]
    f = R @ reach @ Psi[:, kept]
    df = dR @ reach @ Psi[:, kept] + R @ d_reach @ Psi[:, kept] + R @ reach @ dPsi[:, kept]
    G = Om.T @ (E @ Om)
    dG = dOm.T @ (E @ Om) + Om.T @ (dE @ Om) + Om.T @ (E @ dOm)
    c = -np.linalg.solve(G, Om.T @ f)
    dc = -np.linalg.solve(G, dG @ c + dOm.T @ f + Om.T @ df)
    dW = dOm @ c + Om @ dc
    a = np.linalg.solve(A, np.eye(len(A))[0])
    dA = dW.T @ (E @ W) + W.T @ (dE @ W) + W.T @ (E @ dW)
    da = -np.linalg.solve(A, dA @ a)
    return dE @ (W @ a) + E @ (dW @ a + W @ da), dt


def _uniform_warping_derivative(modes, d: SectionDerivative, dK00, dS, Om, dOm) -> Tuple[np.ndarray, np.ndarray]:
    """The derivatives of ``CrossSectionModes._uniform_warping`` and ``_uniform_amplitudes[0]``, for the warping modes ``Om`` and
    their rates ``dOm``. ``dK00``: the rate of each wall point's axial stiffness, ``dS`` that of ``_shear_reach``."""
    from anisotropic_section_model.thin_walled.warping_lag import NOT_CARRIED, section_size

    if d.beam_strains is None or d.warping_fields is None:
        raise ValueError("the GBT derivative needs a section_derivative that carries its warping fields and beam strains")
    an, k = modes.analysis, modes.n_sv_warping
    Om, dOm, plane = Om[:, :k], dOm[:, :k], an._rigid_modes
    A = modes._axial_warping_stiffness
    across = np.array([1.0, *[1.0 / section_size(an)] * 2])
    if np.linalg.cond(across[:, None] * (plane.T @ A @ plane) * across) * NOT_CARRIED > 1.0:
        raise ValueError("the GBT stiffness of a flat strip has no layup derivative here, as its walls carry no shear force across it: take differences "
                         "of rebuilt sections")
    dA = np.zeros_like(A)
    for g, rate in zip(an._gauss_points, dK00):
        if rate:
            np.add.at(dA, np.ix_(g.dofs, g.dofs), g.weight * rate * np.outer(g.Nx_local[0], g.Nx_local[0]))
    W, dW = an._solution["W0"], d.warping_fields[0]
    M0, rho = modes._uniform_amplitudes

    def share(Q, dQ, x):                             # the rate of x, W in the fields Q in the walls' axial stiffness
        dG = dQ.T @ A @ Q + Q.T @ dA @ Q + Q.T @ A @ dQ
        return np.linalg.solve(Q.T @ A @ Q, dQ.T @ A @ W + Q.T @ dA @ W + Q.T @ A @ dW - dG @ x)

    dM0, d_rho = share(Om, dOm, M0), share(plane, np.zeros_like(plane), rho)
    walls, d_walls = an._solution["P0"].copy(), d.beam_strains[0].copy()
    walls[3:5] += rho[1:]
    d_walls[3:5] += d_rho[1:]
    reach, d_reach = np.eye(6), np.zeros((6, 6))
    reach[3:, 3:], d_reach[3:, 3:] = modes._shear_reach, dS
    at = np.linalg.solve(walls, reach)
    return dM0 @ at + M0 @ np.linalg.solve(walls, d_reach - d_walls @ at), dM0


def _twist_of_modes_derivative(modes, d: SectionDerivative, dtwist, dM0, Om, dOm) -> np.ndarray:
    """The derivative of ``CrossSectionModes._twist_of_modes``; ``dtwist`` that of ``_twist_carried``, ``dM0`` that of ``_uniform_amplitudes``."""
    from anisotropic_section_model.thin_walled.warping_lag import SAME_WARPING, energy_axes

    out = dtwist @ Om + modes._twist_carried[0] @ dOm
    k = modes.n_sv_warping
    if k > len(modes._twist_warping[3]) > 0:
        assert d.beam_strains is not None
        solution, twists, d_twists = modes.analysis._solution, modes.analysis._solution["P0"][5], d.beam_strains[0][5]
        L = energy_axes(solution["flexibility"])
        dL = -0.5 * L @ (L.T @ np.asarray(d.flexibility) @ L)          # up to a turn of the forces among each other, which the fit does not see
        M, dM = modes._uniform_amplitudes[0] @ L, dM0 @ L + modes._uniform_amplitudes[0] @ dL
        inv = np.linalg.pinv(M, rcond=SAME_WARPING)
        d_inv = (-inv @ dM @ inv + inv @ inv.T @ dM.T @ (np.eye(k) - M @ inv)
                 + (np.eye(M.shape[1]) - inv @ M) @ dM.T @ inv.T @ inv)
        out[:k] = (d_twists @ L + twists @ dL) @ inv + twists @ L @ d_inv
    return out


def _curved_lag_derivative(an, domega, laminate_id: int, dlaw):
    """``d(g)``, the derivative ``(d shear, d less)`` of ``an._curved_lag(g)`` from those of the torsional warping and of the wall's law."""
    from anisotropic_section_model.thin_walled.section_analysis import _scatter, _solve

    closed, w = an.junctions == "points", an._layer_closure
    own = {wall.wall_id for wall in an.section.walls if wall.laminate_id == laminate_id}

    def layer(g):
        """``an._layer(g)``, the length of the line per length of the layer, the jumps' shear, and the derivatives of the five."""
        (arm, shear, turning), T = an._layer(g), an._turning[g.wall_id]
        d_arm = float(dlaw[3, 1] - arm * dlaw[1, 1]) / float(g.K[1, 1]) if g.wall_id in own else 0.0
        d_shear, longer = float(g.B_local[1] @ domega[g.dofs]) - 2.0 * d_arm, 1.0 + turning * arm
        jump, d_jump = T * arm * (shear + arm), T * (d_arm * (shear + arm) + arm * (d_shear + d_arm))
        return (arm, shear, turning, longer, jump), (d_arm, d_shear, turning**2 * d_arm, longer**2 * T * d_arm, d_jump)

    dw = np.zeros(an.n_dof)
    if closed and w.any():
        K, b = [], np.zeros(an.n_dof)
        for g in an._gauss_points:
            (_, _, _, longer, jump), (_, _, _, d_longer, d_jump) = layer(g)
            B, k = g.B_local[1], float(g.K[1, 1])
            dk = float(dlaw[1, 1]) if g.wall_id in own else 0.0
            K.append((g.dofs, g.weight * k * longer * np.outer(B, B)))
            b[g.dofs] -= g.weight * ((dk * longer + k * d_longer) * (jump + float(B @ w[g.dofs])) + k * longer * d_jump) * B
        dw[1:] = _solve(_scatter(an.n_dof, K)[1:, 1:], b[1:])

    def rates(g) -> Tuple[float, float]:
        (arm, shear, turning, longer, jump), (d_arm, d_shear, d_turning, d_longer, d_jump) = layer(g)
        gap = float(g.B_local[1] @ w[g.dofs]) + (jump if closed else 0.0)
        d_gap = float(g.B_local[1] @ dw[g.dofs]) + (d_jump if closed else 0.0)
        closing, d_closing = gap * longer, d_gap * longer + gap * d_longer
        less = (shear + closing) * turning
        d_less = (d_shear + d_closing) * turning + (shear + closing) * d_turning
        return d_closing - d_arm * less - arm * d_less, d_less

    return rates


def _lag_work_derivative(loose, d_loose, works, d_works, lag, d_lag) -> np.ndarray:
    """Derivative of ``warping_lag.lag_work``. ``loose``: the energy of the walls' own torsion, ``energy - free`` there. ``works``: its ``own``, ``on`` and
    ``growth``. Each with its derivative after it, and the size of the section forces held."""
    from anisotropic_section_model.thin_walled.warping_lag import NOT_CARRIED

    (own, on, growth), (d_own, d_on, d_growth) = works, d_works
    n, p = len(loose), len(lag)
    b = np.arange(6 + p, 6 + 2 * p)
    at = np.r_[:6, b]

    def rest(work, d_work):
        out, d_out = work.copy(), d_work.copy()
        out[:, b] = d_out[:, b] = 0.0
        out[:, :6] -= work[:, b] @ lag[:, :6]
        d_out[:, :6] -= d_work[:, b] @ lag[:, :6] + work[:, b] @ d_lag[:, :6]
        return out, d_out

    uniform, d_uniform = rest(on, d_on)
    uniform[:, at] += growth @ lag
    d_uniform[:, at] += d_growth @ lag + growth @ d_lag
    torsion, d_torsion = rest(loose[b], d_loose[b])
    ridge = own + NOT_CARRIED * np.eye(6)
    x = np.linalg.solve(ridge, on[:, b] - growth)
    dx = np.linalg.solve(ridge, d_on[:, b] - d_growth - d_own @ x)
    work = np.zeros((n, n))
    work[:, at] = (d_torsion.T + d_uniform.T @ x + uniform.T @ dx) @ lag + (torsion.T + uniform.T @ x) @ d_lag
    return work + work.T


def _engine_gbt_section_derivative(modes, d: SectionDerivative, n_modes: int, n_shear: int = 0):
    """``gbt_section_derivative`` in the engine frame (the layout of ``modes.stiffness``,
    ``modes.mass`` and ``modes.geometric_tensor``, right-handed). Each is an integral of the mode fields against the GBT wall law
    (``N_ss`` released) or the wall mass, so ``dK = sum w (dH^T K H + H^T K dH + H^T dK H)``
    with ``dH`` the strains of the derivatives of the distortional modes (``_mode_derivative``)
    and of the warping modes (``_warping_derivative``).
    """
    from anisotropic_section_model.thin_walled.warping_lag import uniform_strains, unit_energy, without_torsion

    param = d.parameter
    an = modes.analysis
    X, Om = modes._check(n_modes), modes._check_warping(n_shear)
    m, p = X.shape[1], Om.shape[1]
    nE, nM, nq = 6 + 2 * p + 3 * m, 6 + p + 2 * m, 3 + m
    dK, dM = np.zeros((nE, nE)), np.zeros((nM, nM))
    dTX, dTY = np.zeros((nq, nq, nE)), np.zeros((nq, nq, nE))
    lam = an.laminates.get(param.laminate_id)
    if lam is None or not any(w.laminate_id == param.laminate_id for w in an.section.walls):
        return dK, dM, (dTX, dTY)
    dABD, dm = laminate_derivative(lam, param)
    dlaw = _gbt_law_derivative(lam, dABD)
    dphi, dS = _ring_shear_rates(modes, lam, param, dlaw)
    dX = _mode_derivative(modes, param.laminate_id, dlaw, n_modes, dphi, dS)
    dlaw4 = wall_law_derivative(lam, dABD, an.hoop)
    dOm = _warping_derivative(modes, param.laminate_id, dlaw4, d, n_shear)
    # S = (I + G)^-T of modes._shear_reach: H = H0 S, so dH = -H dG^T S on the shear strains
    if d.beam_strains is None or d.warping_fields is None:
        raise ValueError("the GBT derivative needs a section_derivative that carries its warping fields and beam strains")
    mx, dmx, sol = an._matrices, _assemble(an, {param.laminate_id: dlaw4}), an._solution
    size = unit_energy(sol["flexibility"])[:, None]
    dG = np.zeros((3, 3))
    dG[:, :2] = (dmx["Q"].T @ sol["P1"] + mx["Q"].T @ d.beam_strains[1]
                 + dmx["Ly"].T @ sol["W1"] + mx["Ly"].T @ d.warping_fields[1])[3:6, 3:5]
    d_reach = -dG.T @ modes._shear_reach
    twist, turn = modes._twist_carried
    dtwist, dturn = _twist_carried_derivative(modes, dmx, modes._shear_reach @ d_reach, np.asarray(d.flexibility), dOm)
    lid_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    iq = np.r_[1, 2, 3, 6 + p:6 + p + m]
    o_a = 6 + 2 * p + 2 * m

    # the twist of the warping amplitudes' lag (modes._twist_lag), and the energies that modes._lag_work takes
    domega = _torsional_warping_derivative(an, dmx)[:an.n_dof]
    curved = _curved_lag_derivative(an, domega, param.laminate_id, dlaw4)
    at, lag, kxs, d_lag, dkxs = np.r_[:6, 6 + p:6 + 2 * p], np.zeros((0, 6)), np.zeros(6), np.zeros((0, 6)), np.zeros(6)
    if p:
        lag, kxs = modes._warping_lag(p), modes._twist_lag(p)
        d_amplitudes, dM0 = _uniform_warping_derivative(
            modes, d, [dlaw4[0, 0] if lid_of[g.wall_id] == param.laminate_id else 0.0 for g in an._gauss_points],
            modes._shear_reach @ d_reach, Om, dOm)
        d_lag = np.zeros_like(lag)
        d_lag[:len(d_amplitudes), :6] = -d_amplitudes
        d_modes = _twist_of_modes_derivative(modes, d, dtwist, dM0, Om, dOm)
        dkxs = -(d_modes @ lag + modes._twist_of_modes[:p] @ d_lag)
    energy, free, d_free = np.zeros((nE, nE)), np.zeros((nE, nE)), np.zeros((nE, nE))
    d_energy = np.zeros((nE, nE))
    rate_of = {"P0": d.beam_strains[0], "P1": d.beam_strains[1], "W0": d.warping_fields[0], "W1": d.warping_fields[1]}
    works, d_works = ([np.zeros((6, 6)), np.zeros((6, nE)), np.zeros((6, p))] for _ in range(2))   # warping_lag.uniform_work, and its rate

    def frame(g, Xm, Om_, ex, xi):
        Pi, _ = modes._displacement_map(g, Xm, Om_)
        w_s = modes._fields(ex, xi)["w_s"] @ Xm[modes._element_dofs(ex)]
        return Pi, w_s

    for g in an._gauss_points:
        lid = lid_of[g.wall_id]
        own = lid == param.laminate_id
        law = modes._laws[lid]
        H, ex = modes._strain_map(g, X, Om)
        dH, _ = modes._strain_map(g, dX, dOm)
        shear, less = an._curved_lag(g)
        d_shear, d_less = curved(g)
        rows, part = np.ix_([1, 4], at), np.array([-shear, 1.0 - less])
        H[rows] -= np.outer(part, kxs)                    # the lag's twist, back in below
        dH[rows] -= np.outer(part, kxs)
        dH[:, :6] = 0.0                                   # the rigid fields do not change
        dH[:, 3:6] = H[:, 3:6] @ d_reach
        dH[2, 6:6 + p] += (g.Y[2, 3:6] @ turn) * (dtwist @ Om) + (g.Y[2, 3:6] @ dturn) * (twist @ Om)
        xi = modes._locate(g.wall_id, g.position)[1]
        q = X[modes._element_dofs(ex)]
        rates = modes._field_rates(ex, xi, dphi if own else 0.0)
        # a Mindlin wall's interpolation moves with its phi: the modes' fields change at fixed dofs
        dH[2, 6 + 2 * p:6 + 2 * p + m] -= rates["w"] @ q
        dH[4, 6 + 2 * p + m:o_a] -= (rates["w_s"] + rates["th"]) @ q
        dH[3, o_a:] -= rates["th_s"] @ q
        H[rows] += np.outer(part, kxs)
        dH[rows] += np.outer(part, dkxs) + np.outer([-d_shear, -d_less], kxs)
        loose, d_loose = without_torsion(law), np.zeros_like(law)
        if own:
            away = law[4, 1] / law[1, 1]
            flow = law[4] - away * law[1]
            d_flow = dlaw[4] - away * dlaw[1] - (dlaw[4, 1] - away * dlaw[1, 1]) / law[1, 1] * law[1]
            both = np.outer(d_flow, flow)
            d_loose = dlaw - (both + both.T) / flow[4] + np.outer(flow, flow) * d_flow[4] / flow[4]**2
        for total, rate, stiff, d_stiff in ((energy, d_energy, law, dlaw if own else 0.0 * law), (free, d_free, loose, d_loose)):
            half = dH.T @ stiff @ H
            total += g.weight * H.T @ stiff @ H
            rate += g.weight * (half + half.T + H.T @ d_stiff @ H)
        u, du = uniform_strains(g, sol), uniform_strains(g, rate_of)
        stress, d_stress = g.weight * u.T @ loose, g.weight * (du.T @ loose + u.T @ d_loose)
        grown, d_grown = (g.Z @ x["P1"] + g.B_local @ x["W1"][g.dofs] for x in (sol, rate_of))
        axial, d_axial = g.weight * g.K[0] @ grown, g.weight * (g.K[0] @ d_grown + (dlaw4[0] @ grown if own else 0.0))
        for sums, value in ((works, (stress @ u, stress @ H, np.outer(axial, H[0, 6:6 + p]))),
                            (d_works, (d_stress @ u + stress @ du, d_stress @ H + stress @ dH,
                                       np.outer(d_axial, H[0, 6:6 + p]) + np.outer(axial, dH[0, 6:6 + p])))):
            for whole, piece in zip(sums, value):
                whole += piece
        if modes._shear[lid] > 0.0:
            f = modes._fields(ex, xi)
            gam = f["gam"] @ q
            dgam = f["gam"] @ dX[modes._element_dofs(ex)] + rates["gam"] @ q
            dK[o_a:, o_a:] += g.weight * (modes._shear[lid] * (np.outer(dgam, gam) + np.outer(gam, dgam))
                                          + (dS * np.outer(gam, gam) if own else 0.0))
        Pi, w_s = frame(g, X, Om, ex, xi)
        dPi, dw_s = frame(g, dX, dOm, ex, xi)
        dPi[:, :6] = 0.0
        dw_k = rates["w"] @ q
        o = 6 + p
        dPi[1, o:o + m] += dw_k * ex["n"][0]
        dPi[2, o:o + m] += dw_k * ex["n"][1]
        dw_s = dw_s + rates["w_s"] @ q
        rho = an.laminates[lid_of[g.wall_id]].mass_per_area
        dM += g.weight * rho * (dPi.T @ Pi + Pi.T @ dPi)
        if own:
            dM += g.weight * dm[0] * Pi.T @ Pi
        # geometric tensors: X = int N_xx Pq^T Pq, Y = int N_xs Pq^T Ps, (N_xx, N_xs) = law[:2] H
        Rs = law[:2] @ H
        dRs = law[:2] @ dH + (dlaw[:2] @ H if own else 0.0)
        Pq, dPq = Pi[1:, iq], dPi[1:, iq]
        t, nn = ex["t"], ex["n"]
        Ps = np.zeros((2, nq))
        Ps[:, 2] = [-t[1], t[0]]
        Ps[:, 3:] = np.outer(nn, w_s)
        dPs = np.zeros((2, nq))
        dPs[:, 3:] = np.outer(nn, dw_s)
        w = g.weight
        dTX += w * (np.einsum("ia,ib,e->abe", dPq, Pq, Rs[0]) + np.einsum("ia,ib,e->abe", Pq, dPq, Rs[0])
                    + np.einsum("ia,ib,e->abe", Pq, Pq, dRs[0]))
        dTY += w * (np.einsum("ia,ib,e->abe", dPq, Ps, Rs[1]) + np.einsum("ia,ib,e->abe", Pq, dPs, Rs[1])
                    + np.einsum("ia,ib,e->abe", Pq, Ps, dRs[1]))
    dK += d_energy
    if p:
        scaled, d_scaled = ([size * w[0] * size.T, size * w[1], size * w[2]] for w in (works, d_works))
        dK -= _lag_work_derivative(energy - free, d_energy - d_free, scaled, d_scaled, lag, d_lag)
    return 0.5 * (dK + dK.T), 0.5 * (dM + dM.T), (dTX, dTY)


def _axial_points_derivative(points, dk, dr=None) -> np.ndarray:
    """Axial quadrature ``[y, z, k]`` whose sums are the derivatives of the sums of ``points``.

    ``d sum k f(r) = sum dk f(r) + sum k grad f . dr``. The second sum is carried by four
    points per moving point, at ``r +- e dr`` and ``r +- 2 e dr`` with weights
    ``k (+-8, -+1) / (12 e)``: the five-point derivative along ``dr``, exact for the
    polynomials of degree four and less that the axial quadrature integrates
    (``with_pretwist`` and the fourth-order energy).
    """
    P = np.array(points, dtype=np.float64, copy=True)
    P[:, 2] = dk
    if dr is None:
        return P
    dr = np.asarray(dr, dtype=np.float64)
    moving = np.flatnonzero(np.any(dr != 0.0, axis=1))
    if moving.size == 0:
        return P
    size = float(np.ptp(P[:, :2], axis=0).max()) or 1.0
    e = 0.01 * size / float(np.abs(dr[moving]).max())
    r, k, v = P[moving, :2], np.asarray(points, dtype=np.float64)[moving, 2], dr[moving]
    extra = [np.column_stack([r + a * e * v, k * c / (12.0 * e)]) for a, c in ((1, 8.0), (-1, -8.0), (2, -1.0), (-2, 1.0))]
    return np.vstack([P] + extra)


@dataclass(frozen=True)
class SectionAnalysisDerivative:
    """Derivative of a station's ``SectionAnalysis`` for one ``LayupParameter``: plain arrays.

    Field for field with ``SectionAnalysis``, in frame B (about the origin), per unit change
    of the parameter (degree for an angle, m for a thickness). A field
    is ``None`` where the section has no such data or the derivative was not asked for.

    ``stiffness`` includes the derivative of the section's taper coupling. ``mass_matrix``
    is the derivative of ``SectionAnalysis.mass_matrix()``. ``axial_points`` is a
    quadrature whose sums are the derivatives of the section's ``axial_points`` sums
    (``with_pretwist`` and the fourth-order energy are linear in them).

    ``mode_basis`` (a ``solid.mode_basis_derivative.ModeBasisDerivative`` in B) and
    ``hygrothermal`` (name -> ``SectionHygrothermal`` of the derivatives of the free beam
    strains and forces) are filled when the ``solid_section_derivative`` was taken with the
    same ``mode_basis`` and ``hygrothermal`` arguments as ``SectionAnalysis.from_solid``
    (contract v3.17). A section solved with ``initial_curvature`` or ``taper_rates`` has every
    field exactly, its taper and turning frame in.
    """

    parameter: LayupParameter
    stiffness: npt.NDArray[np.float64]
    classical_stiffness: npt.NDArray[np.float64]
    mass_matrix: npt.NDArray[np.float64]
    benscoter_stiffness: Optional[npt.NDArray[np.float64]] = None
    warping_inertia: float = 0.0
    geometric_terms: Optional[npt.NDArray[np.float64]] = None
    axial_points: Optional[npt.NDArray[np.float64]] = None
    gbt_stiffness: Optional[npt.NDArray[np.float64]] = None
    gbt_mass: Optional[npt.NDArray[np.float64]] = None
    gbt_geometric: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
    damping: Optional[npt.NDArray[np.float64]] = None
    mode_basis: Optional[Any] = None
    hygrothermal: Optional[Dict[str, Any]] = None
    frame: str = "B"


def _check_named(sa, d: SectionDerivative) -> None:
    """``d``'s mode basis and named loads must be those of ``sa`` when it has them."""
    if d.mode_basis is not None:
        mb = getattr(sa, "mode_basis", None)
        if mb is None or mb.mass.shape != d.mode_basis.mass.shape:
            raise ValueError("the derivative's mode basis does not match the section's (build both with the same "
                             "mode_basis and mode_basis_modes)")
    if d.hygrothermal is not None:
        names = set(sa.hygrothermal or ())
        if set(d.hygrothermal) != names:
            raise ValueError(f"the derivative's hygrothermal loads {sorted(d.hygrothermal)} are not the section's "
                             f"{sorted(names)}")


def section_analysis_derivative(sa, d: SectionDerivative) -> SectionAnalysisDerivative:
    """The derivative of the station's section ``sa`` (a ``SectionAnalysis`` in frame B,
    with its taper if it has one) from ``d``, the ``section_derivative`` or
    ``solid_section_derivative`` of the analysis it was built from. Frame B in and out.

    The classical stiffness is ``C = inv(F_c)`` with ``F_c`` the classical rows of the
    flexibility, so ``dC = -C dF_c C``. A tapered section adds ``d.taper`` when the
    derivative was taken with its taper, else the laminate's share of the taper
    (``taper_parts``) scaled by ``d.wall_axial``.
    """
    from anisotropic_section_model.section_analysis import (_ENGINE_CLASSICAL, B_FRAME, _convert,
                                                            _convert_fields)

    if getattr(sa, "frame", None) != B_FRAME:
        raise ValueError(f"section_analysis_derivative takes a section in frame B, not {sa.frame!r}")
    sa = _convert(sa, False)
    d = _derivative_to_engine(d)
    dM = np.array(d.mass_matrix, dtype=np.float64, copy=True)
    dK0 = np.array(d.stiffness, dtype=np.float64, copy=True)
    dK = dK0.copy()
    if sa.tapered and d.taper is not None:
        dK += d.taper._engine_matrix()
    elif sa.tapered:
        from anisotropic_section_model.thin_walled.taper import SectionTaper

        if sa.taper_parts is None:
            # a coupling given as numbers alone (a [Section_Taper] row) does not say which walls
            # carry it, so no layup derivative of it exists; a taper the package built has its parts
            raise ValueError("the section's taper coupling is not split by laminate, so its layup derivative "
                             "is unknown: give the split ([Section_Taper_Laminate] in section_taper.txt), or "
                             "take the derivative with the section's SectionTaper (section_derivative(taper=))")
        row = sa.taper_parts.get(d.parameter.laminate_id)
        if row is not None:
            dK += d.wall_axial * SectionTaper.from_row(row)._engine_matrix()
    idx = np.array(_ENGINE_CLASSICAL)
    C = np.asarray(sa.classical_stiffness, dtype=np.float64)
    dC = -C @ np.asarray(d.flexibility, dtype=np.float64)[np.ix_(idx, idx)] @ C
    kw: Dict[str, Any] = {"parameter": d.parameter, "stiffness": dK, "classical_stiffness": 0.5 * (dC + dC.T),
          "mass_matrix": dM}
    if d.axial_weights is not None and sa.axial_points is not None:
        kw["axial_points"] = _axial_points_derivative(sa.axial_points, d.axial_weights, d.axial_positions)
    if d.benscoter_stiffness is not None:
        dK8 = np.array(d.benscoter_stiffness, dtype=np.float64, copy=True)
        dK8[:6, :6] = dK
        kw["benscoter_stiffness"] = dK8
        kw["warping_inertia"] = float(d.warping_inertia)
    if d.geometric_terms is not None:
        kw["geometric_terms"] = np.array(d.geometric_terms, dtype=np.float64, copy=True)
    if d.damping is not None:
        kw["damping"] = np.array(d.damping, dtype=np.float64, copy=True)
    _check_named(sa, d)
    kw["mode_basis"], kw["hygrothermal"] = d.mode_basis, d.hygrothermal
    if d.gbt_stiffness is not None:
        Kg = np.array(d.gbt_stiffness, dtype=np.float64, copy=True)
        Kg[:6, :6] += dK - dK0
        Mg = np.array(d.gbt_mass, dtype=np.float64, copy=True)
        Mg[:6, :6] = dM
        kw["gbt_stiffness"], kw["gbt_mass"] = Kg, Mg
        if d.gbt_geometric is not None:
            kw["gbt_geometric"] = tuple(np.array(T, dtype=np.float64, copy=True) for T in d.gbt_geometric)
    return _convert_fields(SectionAnalysisDerivative(**kw, frame="engine"), True, {})
