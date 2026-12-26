# anisotropic_section_model/solid/hygrothermal_rate.py
"""Thermal, moisture and residual loads that vary along the beam: ``hygrothermal_gradient``.

``solid.hygrothermal`` gives the free beam under a load uniform along the beam. When the
temperature (or moisture, or eigenstrain) changes along the beam, the eigenstress
``tau_T(x) = tau_0 + x tau_1`` changes too, and its axial derivative acts on the section as
a body force: the layers' thermal forces change along the beam, so shear passes between
them (between the plies of a laminate, a bimetal's two metals, a skin and a spar cap),
which a uniform load never gives.

Formulation
-----------
With the section's whole displacement ``g(y, z, x)`` and strains ``eps = B g + N_x g'``, the
load's energy per unit length is ``-(g'^T r_x + g^T r_s)``, ``r_x = int N_x^T tau dA``,
``r_s = int B^T tau dA`` (``solid.hygrothermal.eigenstress_load``). Integrating the ``g'``
term by parts along the beam puts the load in Giavotto's equilibrium
(``solid.section_loads``) as the nodal force

    E g + G g' - M g'' = f(x),   f = r_s - r_x'

uniform plus linear in ``x`` for a load linear along the beam. ``SectionLoads`` solves it
(complement by bordered solves, central part by its finite series); the central constant
is fixed by the section forces of the thermal state, ``F = int Z^T (C eps - tau) dA``,
being zero at ``x = 0``. The result at ``x = 0`` holds the free beam of ``tau_0``, the
correction the rate brings (the shear between layers, a change of the free beam strains),
and ``F'(0) = 0`` (the free beam carries no force anywhere along it), a check of the solve.
A load uniform along the beam (``rate`` zero) gives the free beam of
``solid.hygrothermal`` to round-off.

The beam strains ``free_strains`` are those of the state's rigid fit, as ``solve`` defines
them, so the law stays ``F = stiffness @ (psi - psi_T(x))``.

Scope
-----
Any section: straight, curved and twisted (the same equation on the curved operators, in
the turning frame, R14 section 3g) or tapered (first order in the taper, the load and its
rate following the material, ``_gradient_tapered``). Loads linear along the beam.
Components are in the mesh's axes (engine frame), as ``solid.hygrothermal``. The beam
strains are those of the state's rigid fit (``solid.hygrothermal._beam_strains``), so a
uniform load gives ``solve``'s free strains on every section.

Public API
----------
hygrothermal_gradient, HygrothermalGradientResponse.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, List, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid.hygrothermal import SolidHygrothermalLoad, _beam_strains, eigenstresses, solve

if TYPE_CHECKING:  # pragma: no cover
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

__all__ = ["hygrothermal_gradient", "HygrothermalGradientResponse"]

Array = npt.NDArray[np.float64]


@dataclass(frozen=True)
class HygrothermalGradientResponse:
    """The free beam at ``x = 0`` under a load that changes along the beam.

    Attributes
    ----------
    free_strains : ndarray (6,)
        Beam strains ``psi(0)`` with no section force, order ``STRAINS``
        ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`` (engine frame), by work.
    uniform_free_strains : ndarray (6,)
        ``psi_T`` of the load at ``x = 0`` alone (``solid.hygrothermal``), for comparison:
        ``free_strains - uniform_free_strains`` is what the rate adds.
    free_strain_rate : ndarray (6,)
        ``psi'(x)``: the free beam strains of the rate (``solid.hygrothermal`` of ``rate``).
    force_rate : ndarray (6,)
        ``F'(0)`` of the solution, order ``FORCES``: zero to round-off (a check).
    displacement : ndarray (n_nodes, 3)
        The section's displacement ``(g_x, g_y, g_z)`` at ``x = 0``, less its mass-weighted
        rigid fit.
    stresses : list of tuple
        ``(element, y, z, stress)`` at the quadrature points: the 3D stress
        ``C (eps - eps_T)`` (6,), Voigt
        ``[xx, yy, zz, yz, xz, xy]``.
    stress_rate : ndarray (n_points, 6)
        Their change along the beam, ``d sigma / dx``, at the same points: the free beam's
        stresses under ``rate`` (``solid.hygrothermal``), as the solution's derivative (a
        check). Its axial part over a layer is the change of the layer's force, which the
        shear ``sigma_xz`` through the layer's faces carries.
    """

    free_strains: Array
    uniform_free_strains: Array
    free_strain_rate: Array
    force_rate: Array
    displacement: Array
    stresses: List[Tuple[int, float, float, Array]]
    stress_rate: Array


def _work(analysis, tau: Array) -> Tuple[Array, Array, Array]:
    """``(r_x, r_s, F_tau)``: the eigenstress' work on ``g'`` and ``g`` (n_full each) and its
    section forces ``int Z^T tau dA``."""
    rx = np.zeros(analysis.n_full)
    rs = np.zeros(analysis.n_full)
    F = np.zeros(6)
    for p, t in zip(analysis._points, tau):
        if t.any():
            np.add.at(rx, p.dofs, p.weight * (p.Nx.T @ t))
            np.add.at(rs, p.dofs, p.weight * (p.B.T @ t))
            F += p.weight * (p.Z.T @ t)
    return rx, rs, F


def hygrothermal_gradient(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad,
                          rate: SolidHygrothermalLoad) -> HygrothermalGradientResponse:
    """The free beam at ``x = 0`` under ``load + x rate`` (module docstring).

    Parameters
    ----------
    analysis : SolidSectionAnalysis
        Any section: straight, curved, twisted or tapered.
    load : object
        The change from the stress-free state at ``x = 0`` (any load
        ``SolidSectionAnalysis.hygrothermal`` takes: a ``HygrothermalState``, a mapping, a
        profile, a ``LinearSectionField`` or a callable).
    rate : object
        Its change per unit length along the beam: a ``HygrothermalState`` with
        ``delta_temperature = dT/dx`` [K/m], and so on. The free strains are linear in the
        state, so the rate is a load of the same kind.

    Returns
    -------
    HygrothermalGradientResponse

    Notes
    -----
    On a tapered section ``free_strain_rate`` is the free beam of ``rate`` on the tapered
    station (``solve``), and ``stress_rate`` the stresses' change at fixed material point,
    the operators' own change included (first order in the taper).
    """
    from anisotropic_section_model.solid.section_loads import SectionLoads

    an = analysis
    if getattr(an, "taper_rates", None) is not None:
        return _gradient_tapered(an, load, rate)
    _, tau0 = eigenstresses(an, load)
    _, tau1 = eigenstresses(an, rate)
    rx0, rs0, F0 = _work(an, tau0)
    rx1, rs1, F1 = _work(an, tau1)
    del rx0  # enters only through the end conditions, not the station
    sl = SectionLoads(an)
    s = sl._spectrum
    n, L = s.n, s.length
    V = s.central_basis
    f0 = an.T.T @ (rs0 - rx1)
    f1 = an.T.T @ rs1 * L
    c = [np.concatenate([np.zeros(n), -f0]), np.concatenate([np.zeros(n), -f1])]
    P, Phi, Q = sl._series(c, 4)
    Fz = sl._force_map
    a0 = np.linalg.lstsq(Fz @ V, F0 - Fz @ P[0], rcond=1e-10)[0]
    z0 = V @ a0 + P[0]
    z1 = V @ (Phi[1] @ a0 + Q[1]) + P[1]
    force_rate = Fz @ z1 / L - F1
    stresses = [(p.element, p.y, p.z, p.C @ eps - t) for p, eps, t in zip(an._points, sl._strains(z0), tau0)]
    stress_rate = np.array([p.C @ eps / L - t for p, eps, t in zip(an._points, sl._strains(z1), tau1)])
    g = an.T @ z0[:n]
    disp = g - an._full_modes @ (sl._rigid_fit @ z0[:n])
    return HygrothermalGradientResponse(
        free_strains=_beam_strains(an, sl._rigid_fit, z0[:n], z0[n:] / L),
        uniform_free_strains=np.asarray(solve(an, load).free_strains, dtype=np.float64),
        free_strain_rate=np.asarray(solve(an, rate).free_strains, dtype=np.float64),
        force_rate=np.asarray(force_rate, dtype=np.float64),
        displacement=disp.reshape(-1, 3),
        stresses=stresses,
        stress_rate=stress_rate,
    )


def _material_eigenstress_rate(an, load: SolidHygrothermalLoad):
    """``d tau / dx`` (n_points, 6) of the eigenstress of ``load`` at each point from the
    material's own change along the beam (``angle_rates``, ``stiffness_rates``): the
    stiffness changes and a steered ply's free strain turns, at fixed node positions."""
    from anisotropic_section_model.solid.hygrothermal import _coords, _tilted, free_strain_at, point_state_function

    h = an._rate_step()
    mesh = an.mesh
    at, coords = point_state_function(load, mesh), _coords(mesh)
    out = []
    for sgn in (1.0, -1.0):
        moved = an._moved(sgn * h, nodes=mesh.nodes)
        e0 = np.array([free_strain_at(moved.mesh, at, p.element, p.y, p.z, coords) for p in an._points])
        out.append(_tilted(moved, e0.reshape(-1, 6))[1])
    return (out[0] - out[1]) / (2.0 * h)


def _gradient_tapered(an, load: SolidHygrothermalLoad, rate: SolidHygrothermalLoad) -> HygrothermalGradientResponse:
    """``hygrothermal_gradient`` on a tapered section, to first order in the taper (R14
    section 3g). The load and its rate follow the material, so at fixed material point the
    eigenstress is ``tau_0 + x tau_1``, each tilted with the fibres, and its work
    ``r(x) = r[tau_0](x) + x r[tau_1](x)`` also changes as the section moves. To first
    order in the taper (and in full in the rate) the load ``f = r_s - r_x'`` is::

        f = (r_s0 - r_x0,x - r_x1) + x (r_s0,x + r_s1 - 2 r_x1,x) + x^2 r_s1,x

    with ``r_0``, ``r_1`` the work of ``tau_0``, ``tau_1`` on the tapered station and ``,x``
    their rates with the section's motion. It is solved as ``_solve_tapered`` solves a
    uniform load (the prismatic station's part of ``f`` first, the rest with the taper's first
    order), the section force of ``tau_0`` held at the station."""
    from anisotropic_section_model.solid.hygrothermal import _loads, _tapered_load, _tilted
    from anisotropic_section_model.solid.section_analysis import _taper_rates
    from anisotropic_section_model.solid.section_loads import SectionLoad, SectionLoads, _extrapolate

    e00, _, _, (_, rs0, fz), (rx0x, rs0x, fz0x) = _tapered_load(an._slight, load)
    e10, _, _, (rx1, rs1, fz1), (rx1x, rs1x, _) = _tapered_load(an._slight, rate)
    tau0, tau1 = _tilted(an, e00)[1], _tilted(an, e10)[1]
    sl = SectionLoads(an)
    station = sl._station
    tau_station = np.array([p.C @ e if e.any() else np.zeros(6) for p, e in zip(station._points, e00)])
    _, rs0_s, fz_station = _loads(station, tau_station)
    tau1_station = np.array([p.C @ e if e.any() else np.zeros(6) for p, e in zip(station._points, e10)])
    rx1_s, rs1_s, fz1_s = _loads(station, tau1_station)
    f = SectionLoad((rs0_s - rx1_s).reshape(-1, 3), rs1_s.reshape(-1, 3))
    (z0, z1, _), base, near = sl._first_order(f, targets=(fz_station, fz), n_out=3, first=(
        rs0 - rs0_s - rx0x - (rx1 - rx1_s), rs0x + rs1 - rs1_s - 2.0 * rx1x, rs1x))
    n, L = sl._spectrum.n, sl._spectrum.length
    g, gd, gdd = an.T @ z0[:n], an.T @ z0[n:] / L, an.T @ z1[n:] / L ** 2
    small = sl._slight
    force_rate = _extrapolate(sl._force_map_station @ base[1] / L - fz1_s,
                              small._force_map @ near[1] / L + small._force_map_rate @ near[0] - (fz0x + fz1))
    stresses = [(p.element, p.y, p.z, p.C @ eps - t) for p, eps, t in zip(an._points, sl._strains(z0), tau0)]
    tau0_x = _material_eigenstress_rate(an, load) if an.has_material_rates else np.zeros_like(tau0)
    rates = []
    for p, t, eps, t0x in zip(an._points, tau1, sl._strains(z0), tau0_x):
        _, B_x, Nx_x, _ = _taper_rates(p)
        d = p.dofs
        eps_x = p.B @ gd[d] + p.Nx @ gdd[d] + B_x @ g[d] + Nx_x @ gd[d]
        sig_x = p.C @ eps_x - t
        if p.C_x is not None:                            # the material's own change
            sig_x = sig_x + p.C_x @ eps - t0x
        rates.append(sig_x)
    disp = g - an._full_modes @ (sl._rigid_fit @ z0[:n])
    return HygrothermalGradientResponse(
        free_strains=_beam_strains(an, sl._rigid_fit, z0[:n], z0[n:] / L),
        uniform_free_strains=np.asarray(solve(an, load).free_strains, dtype=np.float64),
        free_strain_rate=np.asarray(solve(an, rate).free_strains, dtype=np.float64),
        force_rate=np.asarray(force_rate, dtype=np.float64),
        displacement=np.asarray(disp, dtype=np.float64).reshape(-1, 3),
        stresses=stresses,
        stress_rate=np.array(rates),
    )
