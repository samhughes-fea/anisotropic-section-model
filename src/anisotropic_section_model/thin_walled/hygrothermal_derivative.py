# anisotropic_section_model/thin_walled/hygrothermal_derivative.py
"""Layup derivatives of a thin-walled section's free beam under a thermal, moisture or
residual load (B3.5, R8 section 3.18).

The free beam of ``thin_walled.hygrothermal.solve`` is one saddle solve with the walls'
condensed free resultants on the right::

    S X = b,    b = (int B^T h_c ds, int Z^T h_c ds, 0),
    h_c = h_k - ABD_kr ABD_rr^-1 h_r,

with ``h = [N_T; M_T]`` the wall's free resultants (LCM's ``HygrothermalEngine``) and ``r``
the resultants the wall law releases. For a ply's angle or thickness its derivative is the
tangent of that solve, ``S X' = b' - S' X``: ``S'`` is the straight section's operator
derivative (``layup_sensitivity._system_derivative``), ``h'`` is LCM's
``free_resultant_derivatives`` (the load held at the wall's mid-line point, the parameter's
``fixed_surface`` in place) and ``h_c'`` follows by the product rule through the condensation. The free
beam's forces ``F_T = K psi_T`` give ``F_T' = K' psi_T + K psi_T'``.

A section solved with ``initial_curvature`` has no thermal free beam yet
(``ThinWalledSectionAnalysis.hygrothermal``), so neither has its derivative.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model import free_resultant_derivatives

from anisotropic_section_model.thin_walled.hygrothermal import (_ENGINE, _check_plies, condensed_free_resultants,
                                                                 released_indices, state_function,
                                                                 wall_free_resultants)

Array = npt.NDArray[np.float64]

__all__ = ["ThinHygrothermalDerivative", "hygrothermal_derivative"]

_KEPT = [0, 2, 3, 5]


@dataclass(frozen=True)
class ThinHygrothermalDerivative:
    """Derivatives of a ``HygrothermalSectionResponse`` for one layup parameter (engine
    frame, about the origin, per degree or per metre), the load held.

    Attributes
    ----------
    free_strains : (6,)
        ``d psi_T``.
    forces : (6,)
        ``d F_T``, ``F_T = stiffness @ psi_T``.
    warping : (n_law_dof,)
        ``d`` of the free beam's warping at the wall nodes (and of its movement in its plane).
    """

    free_strains: Array
    forces: Array
    warping: Array


def _condensed_derivative(ABD: Array, dABD: Array, h: Array, dh: Array, hoop: str) -> Array:
    """``d h_c`` of ``h_c = h_k - ABD_kr ABD_rr^-1 h_r``."""
    rel = list(released_indices(hoop))
    if not rel:
        return np.array(dh, dtype=np.float64)
    Kkr, Krr = ABD[np.ix_(_KEPT, rel)], ABD[np.ix_(rel, rel)]
    dKkr, dKrr = dABD[np.ix_(_KEPT, rel)], dABD[np.ix_(rel, rel)]
    a = np.linalg.solve(Krr, h[rel])
    da = np.linalg.solve(Krr, dh[rel] - dKrr @ a)
    return dh[_KEPT] - dKkr @ a - Kkr @ da


def hygrothermal_derivative(an, load, param, d=None, ends: bool = True) -> ThinHygrothermalDerivative:
    """The derivative of ``an.hygrothermal(load)`` for the ``LayupParameter`` ``param``.

    ``an`` is a straight ``ThinWalledSectionAnalysis`` and ``load`` an engine-frame load,
    as ``hygrothermal`` takes it. ``d`` is the engine-frame ``section_derivative`` of ``an``
    for ``param`` (taken when not given), for the stiffness's share of the forces.
    ``ends=False`` holds the faces the walls end at (``junctions="faces"``): the laws' share alone.
    """
    from anisotropic_section_model.thin_walled.layup_sensitivity import (_engine_section_derivative, _law_change, _moved_ends, _rate,
                                                                         _system_derivative, _with_multipliers,
                                                                         laminate_derivative,
                                                                         wall_law_derivative)

    an._require_straight("hygrothermal")
    r = an.hygrothermal(load)
    faces = getattr(an, "junctions", "points") != "points"
    nd = an.n_law_dof
    S = an._system.toarray()
    lam = an.laminates.get(param.laminate_id)
    if lam is None or not any(w.laminate_id == param.laminate_id for w in an.section.walls):
        z = np.zeros(6)
        return ThinHygrothermalDerivative(z, z.copy(), np.zeros(nd))
    if d is None or faces:      # with walls that end at faces: the laws' share here, the ends' below
        d = _engine_section_derivative(an, param, ends=not faces)
    dABD, _ = laminate_derivative(lam, param)
    ABD = lam.ABD()
    at = state_function(load, an.section)
    k = int(param.ply)
    drhs = np.zeros(S.shape[0])
    rw = np.zeros(nd)
    for g in (p.law for p in an._gauss_points):
        w = an.section.wall(g.wall_id)
        state = at(g.wall_id, g.position)
        if state.is_null:
            continue
        own = an.laminates[w.laminate_id]
        hc = condensed_free_resultants(own, wall_free_resultants(own, state), an.hoop)
        np.add.at(rw, g.dofs, g.weight * g.B_local.T @ hc)
        if w.laminate_id != param.laminate_id:
            continue
        _check_plies(lam, state)
        h = wall_free_resultants(lam, state)
        d_angle, d_thick = free_resultant_derivatives(lam.laminate, state, param.fixed_surface, engine=_ENGINE)
        dh = np.asarray((d_angle if param.kind == "angle" else d_thick)[k], dtype=np.float64)
        dhc = _condensed_derivative(ABD, dABD, h, dh, an.hoop)
        np.add.at(drhs, g.dofs, g.weight * g.B_local.T @ dhc)
        drhs[nd:nd + 6] += g.weight * g.Z.T @ dhc
    X = _with_multipliers(an, r.warping, r.free_strains, rw)
    dlaw = wall_law_derivative(lam, dABD, an.hoop)
    dS = _system_derivative(an, param.laminate_id, dlaw, _law_change(an, param, dlaw),
                            dthick=float(param.kind == "thickness"))
    try:
        dX = np.linalg.solve(S, drhs - dS @ X)
    except np.linalg.LinAlgError:
        dX = np.linalg.lstsq(S, drhs - dS @ X, rcond=None)[0]
    dpsi = dX[nd:nd + 6]
    dF = np.asarray(d.stiffness, dtype=np.float64) @ r.free_strains + an.stiffness @ dpsi
    dwarp = dX[:nd]
    if faces and ends:
        # the ply also moves the faces the walls end at: the response of the section with its
        # laws and free resultants held and its ends moved (layup_sensitivity._moved_ends, R8.26)
        moved = _moved_ends(an, param)
        responses = {id(c): c.hygrothermal(load) for c in moved[:2]}
        dpsi = dpsi + _rate(moved, lambda c: responses[id(c)].free_strains)
        dF = dF + _rate(moved, lambda c: responses[id(c)].forces)
        dwarp = dwarp + _rate(moved, lambda c: responses[id(c)].warping)
    return ThinHygrothermalDerivative(np.asarray(dpsi, dtype=np.float64), np.asarray(dF, dtype=np.float64),
                                      np.asarray(dwarp, dtype=np.float64))
