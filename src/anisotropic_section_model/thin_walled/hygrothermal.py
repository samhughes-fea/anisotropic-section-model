# anisotropic_section_model/thin_walled/hygrothermal.py
"""Thermal and moisture loads on a thin-walled section.

A temperature and moisture change from the stress-free state gives each ply a free
strain (laminate-constitutive-model's ``HygrothermalEngine``). Integrated through a
wall it gives the wall's free resultants ``h = [N_ht; M_ht]`` in wall axes
``(x, s)``, and the wall law becomes ``[N; M] = ABD e - h``. The resultants a beam
theory releases (``N_ss``, and ``M_ss`` with ``hoop="free"``) stay zero, so their
strains take up the free expansion and the kept wall law is::

    f = K e - h_c,    h_c = h_k - ABD_kr ABD_rr^-1 h_r

with ``K`` the condensed wall stiffness (``wall_law``).

The load is the same at every station, so the Saint-Venant problem has no ``x``
rates. With ``e = Z psi + B w`` the warping and beam strains of the free beam
solve the zeroth-order system of ``ThinWalledSectionAnalysis`` with the free
resultants on the right::

    [E   R  D] [w  ]   [int B^T h_c ds]
    [R^T A  0] [psi] = [int Z^T h_c ds]     (section forces F = 0)
    [D^T 0  0] [lam]   [0             ]

``psi_T`` are the free beam strains (stretch, curvatures, shear and twist of a beam
free to deform) and ``F_T = K_beam psi_T`` the thermal section forces, so the beam
law under the load is ``F = K_beam (psi - psi_T)``. Under section forces ``F`` the
wall strains are those of ``F`` plus those of the free beam; the wall forces of the
free beam ``K (Z psi_T + B w_T) - h_c`` are self-equilibrated (zero section forces):
the residual stresses a beam never sees.

The state is given relative to the stress-free state, so a cure residual is a
temperature change ``T_service - T_stress_free``. A wall's state is LCM's
``HygrothermalState`` (uniform or linear through the wall) or its
``ThroughThicknessProfile``: per ply, the temperature and moisture changes and an
eigenstrain in the ply's material axes as polynomials across the ply, for cure profiles
of thick walls and residual strains that are not hygrothermal.

Public API
----------
LinearSectionField, WallState, HygrothermalLoad, HygrothermalBeamLoad, state_function, wall_free_resultants, condensed_free_resultants,
HygrothermalSectionResponse.

See Also
--------
docs/r/R14_hygrothermal_sections.md
"""

from __future__ import annotations

import warnings

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Callable, Mapping, Tuple, Union

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalEngine, HygrothermalState
from laminate_constitutive_model.laminate_hygrothermal_profile import PlyProfile, ThroughThicknessProfile
from numpy.polynomial import polynomial as P

from anisotropic_section_model.thin_walled.laminate import WallLaminate

CLASSICAL = (0, 1, 2, 5)  # [eps, kappa_y, kappa_z, phi], as section_analysis.CLASSICAL

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

Array = npt.NDArray[np.float64]



@dataclass(frozen=True)
class LinearSectionField:
    """Temperature and moisture changes linear over the section plane.

    ``dT(y, z) = delta_temperature + g_y y + g_z z`` with
    ``temperature_gradient = (g_y, g_z)`` [K/m], and the same for moisture. Each wall
    gets the field at its mid-line point and its gradient through the thickness
    ``g . n`` along the wall normal, so a free homogeneous section under it has no
    stress at all (the field is compatible).

    Parameters
    ----------
    delta_temperature : float, optional
        Change at the section origin [K]. Default 0.
    temperature_gradient : tuple of float, optional
        ``(dT/dy, dT/dz)`` [K/m]. Default ``(0, 0)``.
    delta_moisture : float, optional
        Moisture content change at the origin (mass fraction) [-]. Default 0.
    moisture_gradient : tuple of float, optional
        ``(dC/dy, dC/dz)`` [1/m]. Default ``(0, 0)``.
    """

    delta_temperature: float = 0.0
    temperature_gradient: Tuple[float, float] = (0.0, 0.0)
    delta_moisture: float = 0.0
    moisture_gradient: Tuple[float, float] = (0.0, 0.0)

    def state(self, position: npt.ArrayLike, normal: npt.ArrayLike) -> HygrothermalState:
        """The wall's state at mid-line ``position`` with unit ``normal`` (through-thickness axis)."""
        p = np.asarray(position, dtype=np.float64)
        n = np.asarray(normal, dtype=np.float64)
        gT = np.asarray(self.temperature_gradient, dtype=np.float64)
        gC = np.asarray(self.moisture_gradient, dtype=np.float64)
        return HygrothermalState(
            delta_temperature=float(self.delta_temperature + gT @ p),
            delta_moisture=float(self.delta_moisture + gC @ p),
            temperature_gradient=float(gT @ n),
            moisture_gradient=float(gC @ n),
        )


#: a wall's state: uniform or linear through the wall, or ply by ply (LCM)
WallState = Union[HygrothermalState, ThroughThicknessProfile]

#: a state for every wall, one per wall id, a field linear over the section, or a
#: function of ``(wall_id, (y, z))``
HygrothermalLoad = Union[
    HygrothermalState,
    ThroughThicknessProfile,
    Mapping[int, WallState],
    LinearSectionField,
    Callable[[int, Array], WallState],
]

_STATES = (HygrothermalState, ThroughThicknessProfile)

_ENGINE = HygrothermalEngine()
_NULL = HygrothermalState()
#: released wall resultants (indices in ``WallLaminate.ABD`` order) for each hoop option
_RELEASED: Mapping[str, Tuple[int, ...]] = {"free": (1, 4), "restrained": (1,), "deformable": ()}


def state_function(load: HygrothermalLoad, section=None) -> Callable[[int, Array], WallState]:
    """The load as a function of ``(wall_id, position)``.

    Parameters
    ----------
    load : HygrothermalState, ThroughThicknessProfile, mapping, LinearSectionField or callable
        One state for every wall; a state per wall id (walls not named have no
        change); a field linear over the section; or ``load(wall_id, (y, z))`` giving
        the state at a point of a wall's mid-line (a sun-heated skin, a measured
        field). A ``HygrothermalState`` is uniform or linear through the wall
        thickness, about the laminate mid-plane, along the wall normal; a
        ``ThroughThicknessProfile`` gives each ply its own polynomials (and
        eigenstrain) and must have as many plies as the wall's laminate.
    section : MidlineGeometry, optional
        Needed for a ``LinearSectionField`` (the wall normals).

    Returns
    -------
    callable
        ``f(wall_id, position) -> state``.
    """
    if isinstance(load, _STATES):
        return lambda wall_id, position: load
    if isinstance(load, LinearSectionField):
        if section is None:
            raise ValueError("a LinearSectionField needs the section (its wall normals)")
        normals = {w.wall_id: section.normal(w) for w in section.walls}
        return lambda wall_id, position: load.state(position, normals[int(wall_id)])
    if isinstance(load, Mapping):
        states = dict(load)
        bad = [k for k, v in states.items() if not isinstance(v, _STATES)]
        if bad:
            raise TypeError(f"the states of walls {bad} are not HygrothermalState or ThroughThicknessProfile")
        return lambda wall_id, position: states.get(int(wall_id), _NULL)
    if callable(load):
        return lambda wall_id, position: load(int(wall_id), np.asarray(position, dtype=np.float64))
    raise TypeError("load must be a HygrothermalState, a ThroughThicknessProfile, a mapping wall_id -> state, "
                    f"a LinearSectionField or a callable (wall_id, position) -> state, got {type(load).__name__}")


def _check_plies(laminate: WallLaminate, state) -> None:
    if isinstance(state, ThroughThicknessProfile) and state.n_plies != len(laminate.lcm_plies):
        raise ValueError(f"the profile has {state.n_plies} plies but the wall's laminate has "
                         f"{len(laminate.lcm_plies)}")
    if isinstance(state, ThroughThicknessProfile):
        _warn_out_of_plane_eigenstrain(laminate, state, state.n_plies)


def wall_free_resultants(laminate: WallLaminate, state: WallState) -> Array:
    """Free resultants ``[N_ht; M_ht]`` (6,) of a wall in wall axes, order of ``WallLaminate.ABD``.

    LCM's ``HygrothermalEngine.resultant_vector`` on the wall's laminate: a state's
    gradients act about the laminate mid-plane, a profile's polynomials across each
    ply; the moments are about the wall's reference line. Exact for both.
    """
    if state.is_null:
        return np.zeros(6)
    _check_plies(laminate, state)
    return np.asarray(_ENGINE.resultant_vector(laminate.laminate, state), dtype=np.float64)


def released_indices(hoop: str) -> Tuple[int, ...]:
    """Wall resultants a beam theory releases, as indices of ``WallLaminate.ABD``."""
    try:
        return _RELEASED[hoop]
    except KeyError:
        raise ValueError(f"hoop must be one of {tuple(_RELEASED)}, got {hoop!r}") from None


def condensed_free_resultants(laminate: WallLaminate, h6: npt.ArrayLike, hoop: str = "free") -> Array:
    """Free resultants (4,) of the kept wall law, order ``WALL_STRAINS``; all six as they are for
    ``hoop="deformable"``, whose wall law releases none.

    ``h_c = h_k - ABD_kr ABD_rr^-1 h_r`` with ``r`` the released resultants (``N_ss``,
    and ``M_ss`` with ``hoop="free"``) and ``k`` the kept strains
    ``[eps_xx, gamma_xs, kappa_xx, kappa_xs]``.
    """
    h = np.asarray(h6, dtype=np.float64)
    rel = list(released_indices(hoop))
    if not rel:
        return h.copy()
    keep = [0, 2, 3, 5]
    K = laminate.ABD()
    return np.asarray(h[keep] - K[np.ix_(keep, rel)] @ np.linalg.solve(K[np.ix_(rel, rel)], h[rel]),
                      dtype=np.float64)


def ply_free_strain_polys(laminate: WallLaminate, state: WallState, degree: int = 1) -> list:
    """Per ply: coefficients (3, q) of its free strain ``[eps_xx, eps_ss, gamma_xs](n) = sum_i c_i n^i``.

    ``n`` is measured from the wall's reference line, as ``WallLaminate.interfaces``.
    A ``HygrothermalState`` gives a free strain linear in ``n`` inside each ply (LCM's
    fields are linear about the laminate mid-plane), so two evaluations give it
    exactly. A ``ThroughThicknessProfile`` gives LCM's polynomial in the ply
    coordinate ``zeta`` (``HygrothermalEngine.free_strain_polynomial``), rewritten in
    powers of ``n`` with ``zeta = (2 n - z_b - z_t) / (z_t - z_b)``; its eigenstrain is
    in it. Every ply gets ``q = max(degree, p) + 1`` coefficients (zeros padded), ``p``
    the profile's degree.
    """
    z = laminate.interfaces
    n_ply = len(laminate.lcm_plies)
    if state.is_null:
        return [np.zeros((3, degree + 1)) for _ in range(n_ply)]
    _check_plies(laminate, state)
    out = []
    if isinstance(state, HygrothermalState):
        for k, ply in enumerate(laminate.lcm_plies):
            zb, zt = float(z[k]), float(z[k + 1])
            fb = np.asarray(_ENGINE.global_free_strain(ply, state, zb, laminate.offset), dtype=np.float64)
            ft = np.asarray(_ENGINE.global_free_strain(ply, state, zt, laminate.offset), dtype=np.float64)
            c1 = (ft - fb) / (zt - zb)
            out.append(np.column_stack([fb - c1 * zb, c1]))
    else:
        for k in range(n_ply):
            zb, zt = float(z[k]), float(z[k + 1])
            cz = np.asarray(_ENGINE.free_strain_polynomial(laminate.laminate, k, state), dtype=np.float64)
            # zeta = a + b n
            ab = np.array([-(zt + zb) / (zt - zb), 2.0 / (zt - zb)])
            cn = np.zeros((3, len(cz)))
            for i, ci in enumerate(cz):
                cn += np.outer(ci, pad(P.polypow(ab, i), len(cz)))
            out.append(cn)
    q = max(degree + 1, max(c.shape[1] for c in out))
    return [np.column_stack([c, np.zeros((3, q - c.shape[1]))]) for c in out]


def _warn_out_of_plane_eigenstrain(laminate: WallLaminate, state: ThroughThicknessProfile, n_ply: int) -> None:
    """A wall is a plane-stress laminate: an eigenstrain's ``33``, ``23`` and ``13`` parts
    strain the ply freely through its thickness and change no in-plane stress, so the
    thin-walled engine leaves them out. Say so when a profile has them (a 2D section meshed
    through the plies keeps them)."""
    for k in range(n_ply):
        E = np.atleast_2d(np.asarray(state.ply_polynomials(laminate.laminate, k)[2], dtype=np.float64))
        if E.shape[-1] == 6 and np.any(E[:, 2:5] != 0.0):
            warnings.warn("the thin-walled engine ignores the eigenstrain's through-thickness parts (33, 23, 13): "
                          "a wall is a plane-stress laminate, so they change no in-plane stress; mesh the "
                          "section through its plies (solid engine) to keep them", RuntimeWarning, stacklevel=4)
            return


def state_degree(state: WallState) -> int:
    """Degree in ``n`` of a state's free strain inside a ply (1 for a ``HygrothermalState``)."""
    if isinstance(state, ThroughThicknessProfile):
        return max(1, state.degree)
    return 1


def pad(c: npt.ArrayLike, q: int) -> Array:
    """Coefficients ``c`` (powers last) padded with zeros to ``q`` powers."""
    c = np.asarray(c, dtype=np.float64)
    if c.shape[-1] >= q:
        return c
    width = [(0, 0)] * (c.ndim - 1) + [(0, q - c.shape[-1])]
    return np.pad(c, width)


@dataclass(frozen=True)
class HygrothermalSectionResponse:
    """The free beam under a temperature and moisture load (``ThinWalledSectionAnalysis.hygrothermal``).

    Attributes
    ----------
    free_strains : ndarray (6,)
        ``psi_T``, beam strains of the free beam, order ``STRAINS``
        ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``, about the section origin.
    forces : ndarray (6,)
        ``F_T = stiffness @ psi_T``, order ``FORCES``: the beam law under the load is
        ``F = stiffness @ (psi - psi_T)``, so ``-F_T`` are the section forces of a beam
        held straight. When the 6 x 6 stiffness is unbounded (all walls collinear) only
        the classical forces ``[N, M_y, M_z, T]`` are given (``classical_stiffness``) and the
        shear forces are NaN.
    warping : ndarray (n_law_dof,)
        Warping of the free beam at the wall nodes, followed for a deformable section by its
        movement in its plane.
    """

    analysis: "ThinWalledSectionAnalysis" = field(repr=False)
    load: HygrothermalLoad = field(repr=False)
    free_strains: Array
    forces: Array
    warping: Array = field(repr=False)

    def state_at(self, wall_id: int, position: npt.ArrayLike) -> WallState:
        """The state at a point of a wall's mid-line."""
        return state_function(self.load, self.analysis.section)(wall_id, np.asarray(position, dtype=np.float64))

    def wall_strains_at(self, wall_id: int, s: float) -> Array:
        """Kept wall strains (4,) of the free beam at distance ``s`` along a wall, order ``WALL_STRAINS``."""
        g = self.analysis.point_at(wall_id, s)
        return np.asarray(self.law_strains_at(wall_id, s)[g.law.kept], dtype=np.float64)

    def law_strains_at(self, wall_id: int, s: float) -> Array:
        """Wall strains of the free beam at distance ``s`` along a wall as the section's wall law
        takes them (``ThinWalledSectionAnalysis.law_strains_at``)."""
        g = self.analysis.point_at(wall_id, s).law
        return np.asarray(g.Z @ self.free_strains + g.warping_strains(self.warping[g.dofs]), dtype=np.float64)

    def residual_wall_forces_at(self, wall_id: int, s: float) -> Array:
        """Kept wall forces (4,) of the free beam, ``K e - h_c``, order ``[N_xx, N_xs, M_xx, M_xs]``.

        Self-equilibrated over the section: they add up to zero section forces.
        """
        an = self.analysis
        g = an.point_at(wall_id, s).law
        lam = an.laminates[an.section.wall(wall_id).laminate_id]
        h = wall_free_resultants(lam, self.state_at(wall_id, g.position))
        f = g.K @ self.law_strains_at(wall_id, s) - condensed_free_resultants(lam, h, an.hoop)
        return np.asarray(f[g.kept], dtype=np.float64)


def solve(analysis: "ThinWalledSectionAnalysis", load: HygrothermalLoad) -> HygrothermalSectionResponse:
    """Free beam strains, thermal section forces and warping of ``analysis`` under ``load``."""
    at = state_function(load, analysis.section)
    nd = analysis.n_law_dof
    rw = np.zeros(nd)
    f0 = np.zeros(6)
    for g in (p.law for p in analysis._gauss_points):
        lam = analysis.laminates[analysis.section.wall(g.wall_id).laminate_id]
        state = at(g.wall_id, g.position)
        if state.is_null:
            continue
        hc = condensed_free_resultants(lam, wall_free_resultants(lam, state), analysis.hoop)
        np.add.at(rw, g.dofs, g.weight * g.B_local.T @ hc)
        f0 += g.weight * g.Z.T @ hc
    S = analysis._system.toarray()
    rhs = np.zeros(S.shape[0])
    rhs[:nd] = rw
    rhs[nd:nd + 6] = f0
    try:
        X = np.linalg.solve(S, rhs)
    except np.linalg.LinAlgError:
        X = np.linalg.lstsq(S, rhs, rcond=None)[0]
    psi = np.asarray(X[nd:nd + 6], dtype=np.float64)
    try:
        forces = analysis.stiffness @ psi
    except ValueError:
        # collinear Kirchhoff walls: no shear stiffness, only the classical forces exist
        forces = np.full(6, np.nan)
        forces[list(CLASSICAL)] = analysis.classical_stiffness @ psi[list(CLASSICAL)]
    return HygrothermalSectionResponse(analysis, load, psi, np.asarray(forces, dtype=np.float64),
                                       np.asarray(X[:nd], dtype=np.float64))


@dataclass(frozen=True)
class HygrothermalBeamLoad:
    """The beam's view of a temperature and moisture load, in the public frame B (``axes``).

    ``ThinWalledSection.hygrothermal`` and ``SolidSection.hygrothermal`` return it. The beam law under the load is
    ``F = K (psi - free_strains)`` with ``K`` the section's ``timoshenko_stiffness`` about
    the same reference.

    Attributes
    ----------
    free_strains : ndarray (6,)
        ``[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]`` of the free beam (``axes.STRAINS``).
    forces : ndarray (6,)
        ``K @ free_strains``, ``[F_X, F_Y, N, M_X, M_Y, M_Z]`` (``axes.FORCES``): the thermal
        section forces. A beam held straight carries ``-forces``.
    reference : tuple of float
        ``(X, Y)`` of the reference point.
    response : anisotropic_section_model.thin_walled.hygrothermal.HygrothermalSectionResponse or anisotropic_section_model.solid.hygrothermal.SolidHygrothermalResponse
        The engine-frame solution (for ``SaintVenantRecovery.at(..., hygrothermal=)``, or a
        solid section's ``point_stresses(hygrothermal=)``).
    """

    free_strains: Array
    forces: Array
    reference: Tuple[float, float]
    response: Any = field(repr=False)


def beam_load(response: Any, reference=(0.0, 0.0)) -> HygrothermalBeamLoad:
    """``response`` (engine frame, about the origin) in B about ``reference`` (X, Y)."""
    from anisotropic_section_model import axes
    from anisotropic_section_model.thin_walled.section_analysis import translation_matrix

    X, Y = float(reference[0]), float(reference[1])
    P = translation_matrix(Y, X)  # engine (y, z) = B's (Y, X)
    psi = P @ response.free_strains
    F = np.linalg.solve(P.T, response.forces)
    return HygrothermalBeamLoad(np.asarray(axes.from_engine(psi), dtype=np.float64),
                                np.asarray(axes.from_engine(F), dtype=np.float64), (X, Y), response)


def load_to_engine(load, names=None):
    """A load given in B (``ThinWalledSection.hygrothermal``, ``SolidSection.hygrothermal``)
    as the engine's load.

    Positions and gradients swap (engine ``(y, z)`` = B's ``(Y, X)``); a mapping may name
    walls by index or by ``Wall.name`` (``names``: wall index by name), or a solid mesh's
    material ids.
    """
    if isinstance(load, _STATES + (PlyProfile,)):
        return load
    if isinstance(load, LinearSectionField):
        gX, gY = load.temperature_gradient
        mX, mY = load.moisture_gradient
        return LinearSectionField(load.delta_temperature, (gY, gX), load.delta_moisture, (mY, mX))
    if isinstance(load, Mapping):
        out = {}
        for key, state in load.items():
            if isinstance(key, str):
                hits = [] if names is None else names.get(key, [])
                if not hits:
                    raise KeyError(f"no wall is named {key!r}")
                for k in hits:
                    out[k] = state
            else:
                out[int(key)] = state
        return out
    if callable(load):
        return lambda wall_id, p: load(wall_id, np.asarray(p, dtype=np.float64)[::-1])
    raise TypeError(f"unsupported load type {type(load).__name__}")
