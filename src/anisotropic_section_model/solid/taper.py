# anisotropic_section_model/solid/taper.py
"""Taper coupling of a section meshed in 2D: the Resal effect, as ``thin_walled.taper``.

A point of the section at ``r(x) = (y(x), z(x))`` lies on a material fibre inclined at
``r' = dr/dx`` to the beam axis, so a rigid translation and rotation of the section
stretches the fibre by ``y' gamma_xy + z' gamma_xz`` as well. With the axial modulus
``E_x`` (``SolidSectionAnalysis._axial_modulus``: the in-plane stresses free, the shears
held, the 2D counterpart of the thin-walled wall's axial ``A``) the energy
``1/2 int E_x eps_fibre^2 dA`` adds::

    C[a, g] = int E_x f_a r'_g dA,     f = (1, z, -y)
    Q[g, h] = int E_x r'_g r'_h dA

to the section stiffness, as ``thin_walled.taper.SectionTaper`` (the same 6 x 6 layout): the share of a
section that stays rigid. The whole change (``SectionTaper.full``), with the coupling of extension and bending with
twist, comes from the section solved on its tapered beam (``SolidSectionAnalysis(taper_rates=)``) at a small part of the rates
either way, so its first order alone (R9 section 3.11).

``solid_section_taper`` takes two meshes of the same topology a distance apart (each
node the same material point at the two positions): the cuts either side of an element's
mid-point, or ``SectionMesh.from_thin_walled`` of the two thin-walled sections.
The section between them is the mesh at the mean of their nodes, and ``r'`` interpolates
the nodes' rates ``(X_end - X_start) / distance``.

``solid_taper_derivative`` differentiates the coupling for a ply angle (``E_x``) or a ply
thickness (the nodes of both meshes moving at their ``SectionMesh.velocities``, so the
mean section and the rates move with them), exactly.

Public API
----------
solid_section_taper, solid_taper_derivative.
"""

from __future__ import annotations

from typing import Optional

import numpy as np

from anisotropic_section_model.solid.mesh import SectionMesh, _middle
from anisotropic_section_model.thin_walled import SectionTaper
from anisotropic_section_model.taper_stiffness import stiffness_change, stiffness_change_rate

__all__ = ["solid_section_taper", "solid_taper_derivative"]


#: the fastest node's slope at which the first order of the taper is taken. On a box with 3 mm webs the third order is
#: 1e-3 of it at 5e-4, so 4e-7 here; the solve's rounding is as small down to 1e-6
_SLOPE = 1e-5


def _part(rate: np.ndarray) -> float:
    fastest = float(np.abs(rate).max())
    return _SLOPE / fastest if fastest else 1.0


def solid_section_taper(start: SectionMesh, end: SectionMesh, distance: float, *,
                        pretwist: Optional[float] = None) -> SectionTaper:
    """Taper coupling (right-handed) of the section midway between two meshes ``distance`` apart.

    ``end`` lies further along ``x``. The result's ``source`` keeps the two meshes for
    ``solid_taper_derivative``. ``pretwist`` is ``section_taper``'s: the rate of ``with_pretwist`` where both meshes are in the
    same fixed axes, or 0.0 where they have been turned back into their own.
    """
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    if distance <= 0.0:
        raise ValueError("distance must be positive")
    mid = _middle(start, end)
    an = SolidSectionAnalysis(mid)
    rate = (end.nodes - start.nodes) / distance
    Ex = an._axial_modulus
    C = np.zeros((3, 2))
    Q = np.zeros((2, 2))
    for p in an._points:
        rp = p.N @ rate[mid.elements[p.element]]
        f = np.array([1.0, p.z, -p.y])
        wE = p.weight * Ex[p.element]
        C += wE * np.outer(f, rp)
        Q += wE * np.outer(rp, rp)
    part = _part(rate)
    a, b = (SolidSectionAnalysis(mid, taper_rates=s * part * rate)._solution["flexibility"] for s in (1.0, -1.0))
    return SectionTaper(C, 0.5 * (Q + Q.T), source=(start, end, float(distance)),
                        full=stiffness_change(an._stiffness, (a - b) / (2.0 * part)),
                        pretwist=None if pretwist is None else float(pretwist))


def solid_taper_derivative(taper: SectionTaper, param) -> SectionTaper:
    """``d`` of a ``solid_section_taper`` coupling for a ply ``param`` (``LayupParameter`` or
    ``TiltParameter``)."""
    from anisotropic_section_model.solid.layup_sensitivity import (_axial_modulus_derivative, _point_rates,
                                                                   check_fixed_surface, material_derivative)
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    if taper.source is None:
        raise ValueError("this taper was not made by solid_section_taper (it keeps no meshes)")
    start, end, distance = taper.source
    mid = _middle(start, end)
    if mid.plies is None:
        raise ValueError("the meshes have no ply tags (SectionMesh.plies)")
    an = SolidSectionAnalysis(mid)
    tag = (param.laminate_id, param.ply)
    elems = {e for e, t in enumerate(mid.plies) if t is not None and tuple(t) == tag}
    rate = (end.nodes - start.nodes) / distance
    Ex = an._axial_modulus
    if param.kind in ("angle", "tilt"):
        dEx = {e: _axial_modulus_derivative(mid.element_stiffness(e), material_derivative(
            mid.materials[mid.material_ids[e]], mid.theta[e], mid.alpha[e], mid.tilt_of(e), param.kind))
            for e in elems}
        rates = None
        drate = np.zeros_like(rate)
    else:
        dEx = {}
        vel = []
        for m in (start, end):
            if m.velocities is None:
                raise ValueError("a thickness derivative needs both meshes' SectionMesh.velocities")
            check_fixed_surface(m, param)
            vel.append(np.asarray(m.velocities.get(tag, np.zeros_like(m.nodes)), dtype=float))
        rates = _point_rates(an, {}, 0.5 * (vel[0] + vel[1])) if elems else None
        drate = (vel[1] - vel[0]) / distance
    dC = np.zeros((3, 2))
    dQ = np.zeros((2, 2))
    if not elems:
        return SectionTaper(dC, dQ, full=np.zeros((6, 6)))
    for i, p in enumerate(an._points):
        conn = mid.elements[p.element]
        rp, drp = p.N @ rate[conn], p.N @ drate[conn]
        f = np.array([1.0, p.z, -p.y])
        wE = p.weight * Ex[p.element]
        dwE = p.weight * dEx.get(p.element, 0.0)
        df = np.zeros(3)
        if rates is not None:
            q = rates[i]
            dwE += q.dw * Ex[p.element]
            df = np.array([0.0, q.dz, -q.dy])
        dC += dwE * np.outer(f, rp) + wE * (np.outer(df, rp) + np.outer(f, drp))
        dQ += dwE * np.outer(rp, rp) + wE * (np.outer(drp, rp) + np.outer(rp, drp))
    dK, dF = _flexibility_rates(taper.source, an, rate, param, None if rates is None else (0.5 * (vel[0] + vel[1]), drate))
    part = _part(rate)
    F = [SolidSectionAnalysis(mid, taper_rates=s * part * rate)._solution["flexibility"] for s in (1.0, -1.0)]
    return SectionTaper(dC, 0.5 * (dQ + dQ.T), pretwist=0.0,
                        full=stiffness_change_rate(an._stiffness, (F[0] - F[1]) / (2.0 * part), dK, dF))


def _flexibility_rates(source, straight, rate, param, moves):
    """The derivatives of the uniform section's stiffness and of the first-order change of its flexibility with the taper.
    ``moves``: how fast the nodes, and their rates along the beam, move with a thickness."""
    from dataclasses import replace

    from anisotropic_section_model.solid.layup_sensitivity import (_general_fields_rate, _parameter_rates,
                                                                   _stiffness_rate, _fields_rate)
    from anisotropic_section_model.solid.operator_derivative import point_rates
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    mesh = straight.mesh
    if moves is not None:
        mesh = replace(mesh, velocities={(param.laminate_id, param.ply): moves[0]}, tie_points=source[0].tie_points,
                       fixed_surfaces=source[0].fixed_surfaces)

    def of(share):
        an = SolidSectionAnalysis(mesh, taper_rates=share * rate) if share else SolidSectionAnalysis(mesh)
        got = _parameter_rates(an, param)
        assert got is not None
        dC, V, points, dT = got
        if share and moves is not None:
            points = point_rates(an, dC, V, velocity_rates=share * moves[1])
            fields, dfields = _general_fields_rate(an, points, dT, dC, V, share * moves[1])[1:]
        else:
            fields, dfields = _fields_rate(an, points, dT, dC, V)[1:]
        return _stiffness_rate(an, points, fields, dfields)

    part = _part(rate)
    a, b = of(part)[0], of(-part)[0]
    return of(0.0)[1], (a - b) / (2.0 * part)
