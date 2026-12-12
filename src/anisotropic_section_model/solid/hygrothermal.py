# anisotropic_section_model/solid/hygrothermal.py
"""Thermal and moisture loads on a section meshed in 2D.

A temperature and moisture change from the stress-free state gives every material point a
free strain ``eps_T``: ``alpha_i dT + beta_i dC`` on the normal strains in the material's
own axes (laminate-constitutive-model's ``material_free_strain``), turned to section axes
(``SolidMaterial.free_strain_in_section``). The stress is ``C (eps - eps_T)``, so the load
is the eigenstress ``tau_T = C eps_T`` at every point.

The load is the same at every station, so the Saint-Venant problem has no ``x`` rates
(``g' = 0``). With ``eps = Z psi + B g`` the warping and beam strains of the free beam
solve the zeroth-order system of ``SolidSectionAnalysis`` with the eigenstress on the
right::

    [E   R  D] [g  ]   [int B^T tau_T dA]
    [R^T A  0] [psi] = [int Z^T tau_T dA]     (section forces F = 0)
    [D^T 0  0] [lam]   [0               ]

``psi_T`` are the free beam strains and ``F_T = K psi_T`` the thermal section forces, so
the beam law under the load is ``F = K (psi - psi_T)``. The stresses of the free beam
``C (Z psi_T + B g_T - eps_T)`` are self-equilibrated (zero section forces): the residual
and cure stresses a beam never sees, including the interlaminar stresses at free edges
and ply drops. Under section forces ``F`` the 3D state is that of ``F`` plus that of the
free beam.

The thin-walled model (``thin_walled.hygrothermal``) solves the same problem with walls
whose hoop resultants are released; this one resolves the plies through the thickness.
R14 holds both.

A point's state is LCM's ``HygrothermalState`` (temperature and moisture change) or its
``PlyProfile``, which adds an eigenstrain in the material's axes (a residual strain that is
not hygrothermal); the material's expansion vectors carry shear terms for an off-axis or
general material. On a mesh with ply tags (``SectionMesh.from_thin_walled``) a wall's
``ThroughThicknessProfile`` is read ply by ply at each point's ply coordinate, as the
thin-walled wall reads it.

Public API
----------
PointState, SolidHygrothermalLoad, PlyCoordinates, point_state_function, free_strain_at,
SolidHygrothermalResponse, eigenstresses, solve.

See Also
--------
docs/r/R14_hygrothermal_sections.md
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Callable, Dict, Mapping, Optional, Tuple, Union

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalState
from laminate_constitutive_model.laminate_hygrothermal_profile import PlyProfile, ThroughThicknessProfile

from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

Array = npt.NDArray[np.float64]

#: the state at a point: a temperature and moisture change, or LCM's ``PlyProfile`` (with an
#: eigenstrain, and polynomials across the point's ply)
PointState = Union[HygrothermalState, PlyProfile]

#: one state everywhere; a state per material id; a ply-by-ply profile per laminate id (or
#: one for every laminate) on a mesh with ply tags; a field linear over the section; or a
#: function of ``(element, (y, z))``
SolidHygrothermalLoad = Union[
    HygrothermalState,
    PlyProfile,
    ThroughThicknessProfile,
    Mapping[int, PointState],
    Mapping[int, ThroughThicknessProfile],
    LinearSectionField,
    Callable[[int, Array], PointState],
]

_NULL = HygrothermalState()
_ZERO = np.zeros(2)
_POINT = (HygrothermalState, PlyProfile)


def _uniform(state: PointState, what: str) -> PointState:
    if isinstance(state, HygrothermalState) and (state.temperature_gradient != 0.0
                                                 or state.moisture_gradient != 0.0):
        raise ValueError(f"{what}: a point of a 2D section has no thickness of its own; give the "
                         "temperature and moisture at the point (gradients zero), a LinearSectionField, "
                         "or a ThroughThicknessProfile on a mesh with ply tags")
    return state


class PlyCoordinates:
    """The ply coordinate ``zeta`` in ``[-1, 1]`` of a point of a mesh with ply tags.

    ``SectionMesh.from_thin_walled`` stacks each wall's plies from ``n = -h/2`` (ply 0) to
    ``+h/2`` along the wall normal ``(-sin alpha, cos alpha)`` and tags every element with its
    ply and wall station. The elements of one ply at one station span the ply's thickness, so
    their nodes' extent along the normal gives the ply's bottom and top there, and
    ``zeta = (2 n - n_b - n_t) / (n_t - n_b)`` with ``n`` the point's coordinate along the
    normal. This is LCM's ply coordinate (``ThroughThicknessProfile``), so a profile is read
    as on the wall.
    """

    def __init__(self, mesh) -> None:
        if mesh.plies is None or mesh.stations is None:
            raise ValueError("a ply-by-ply profile needs a mesh with ply and station tags "
                             "(SectionMesh.from_thin_walled)")
        groups: Dict[Tuple[int, int, int], list] = {}
        for e, (tag, st) in enumerate(zip(mesh.plies, mesh.stations)):
            if tag is not None and st is not None:
                groups.setdefault((st, tag[0], tag[1]), []).append(e)
        self._of: Dict[int, Tuple[Array, float, float]] = {}
        for elems in groups.values():
            al = np.deg2rad(mesh.alpha[elems[0]])
            n = np.array([-np.sin(al), np.cos(al)])
            proj = np.concatenate([mesh.nodes[mesh.elements[e]] @ n for e in elems])
            lo, hi = float(proj.min()), float(proj.max())
            for e in elems:
                self._of[e] = (n, lo, hi)

    def zeta(self, element: int, y: float, z: float) -> float:
        """``zeta`` of ``(y, z)`` in the ply of ``element``."""
        try:
            n, lo, hi = self._of[int(element)]
        except KeyError:
            raise ValueError(f"element {element} has no ply tag") from None
        return float((2.0 * (n @ np.array([y, z])) - lo - hi) / (hi - lo))


def point_state_function(load: SolidHygrothermalLoad,
                         mesh=None) -> Callable[[int, float, float], PointState]:
    """The load as a function of ``(element, y, z)``.

    Parameters
    ----------
    load : HygrothermalState, PlyProfile, ThroughThicknessProfile, mapping, LinearSectionField or callable
        One state everywhere; a state per material id of the mesh (materials not named
        have no change); a ``ThroughThicknessProfile`` per laminate id, or one for every
        laminate, read ply by ply on a mesh with ply tags (``SectionMesh.from_thin_walled``);
        a field linear over the section plane; or ``load(element, (y, z))`` giving the
        state at a point. A ``HygrothermalState``'s through-thickness gradients must be
        zero: the field's value at the point is what counts. A ``PlyProfile`` (LCM) adds
        an eigenstrain in the material's axes; when its polynomials are not constant it is
        read at the point's ply coordinate (``PlyCoordinates``).
    mesh : SectionMesh, optional
        Needed for a mapping and for profiles (the elements' material ids and ply tags).
    """
    if isinstance(load, _POINT):
        st = _uniform(load, "the state")
        return lambda e, y, z: st
    if isinstance(load, ThroughThicknessProfile):
        return _profiles(lambda lid: load, mesh)
    if isinstance(load, LinearSectionField):
        return lambda e, y, z: load.state((y, z), _ZERO)
    if isinstance(load, Mapping):
        if mesh is None:
            raise ValueError("a mapping needs the mesh")
        values = list(load.values())
        if values and all(isinstance(v, ThroughThicknessProfile) for v in values):
            profiles = {int(k): v for k, v in load.items()}
            return _profiles(lambda lid: profiles.get(lid), mesh)
        states = {}
        for k, v in load.items():
            if not isinstance(v, _POINT):
                raise TypeError(f"the state of material {k} is not a HygrothermalState or PlyProfile "
                                "(profiles per laminate id must all be ThroughThicknessProfile)")
            states[int(k)] = _uniform(v, f"material {k}")
        unknown = set(states) - set(mesh.materials)
        if unknown:
            raise KeyError(f"the mesh has no material ids {sorted(unknown)}")
        ids = mesh.material_ids
        return lambda e, y, z: states.get(int(ids[e]), _NULL)
    if callable(load):
        def at(e, y, z):
            st = load(int(e), np.array([y, z], dtype=np.float64))
            if not isinstance(st, _POINT):
                raise TypeError("load(element, (y, z)) must give a HygrothermalState or a PlyProfile, "
                                f"got {type(st).__name__}")
            return _uniform(st, f"load at element {e}")
        return at
    raise TypeError("load must be a HygrothermalState, a PlyProfile, a ThroughThicknessProfile, a mapping, a "
                    "LinearSectionField or a callable (element, (y, z)) -> state, got "
                    f"{type(load).__name__}")


def _profiles(profile_of: Callable[[int], Optional[ThroughThicknessProfile]],
              mesh) -> Callable[[int, float, float], PointState]:
    if mesh is None:
        raise ValueError("a ThroughThicknessProfile needs the mesh")
    coords = PlyCoordinates(mesh)

    def at(e, y, z):
        tag = mesh.plies[e]
        if tag is None:
            return _NULL
        prof = profile_of(tag[0])
        if prof is None:
            return _NULL
        if tag[1] >= prof.n_plies:
            raise ValueError(f"the profile for laminate {tag[0]} has {prof.n_plies} plies; element {e} "
                             f"is in ply {tag[1]}")
        return _AtZeta(prof.plies[tag[1]], coords.zeta(e, y, z))

    return at


@dataclass(frozen=True)
class _AtZeta:
    """A ply's profile read at a known ply coordinate."""

    ply: PlyProfile
    zeta: float


def _values(st, coords: Optional[PlyCoordinates], e: int, y: float,
            z: float) -> Tuple[float, float, Optional[Array]]:
    """``(dT, dC, eps*)`` of a point state."""
    if isinstance(st, HygrothermalState):
        return st.delta_temperature, st.delta_moisture, None
    if isinstance(st, _AtZeta):
        p, zeta = st.ply, st.zeta
    else:
        p = st
        if p.degree == 0:
            zeta = 0.0
        else:
            if coords is None:
                raise ValueError("a PlyProfile that varies across its ply needs a mesh with ply tags")
            zeta = coords.zeta(e, y, z)
    eig = p.eigenstrain_at(zeta) if p.eigenstrain else None
    return p.temperature_at(zeta), p.moisture_at(zeta), eig


def free_strain_at(mesh, at: Callable[[int, float, float], PointState], e: int, y: float,
                   z: float, coords: Optional[PlyCoordinates] = None) -> Array:
    """Free strain (6,) in section axes at ``(y, z)`` of element ``e`` (order ``VOIGT``).

    ``alpha dT + beta dC + eps*`` in the material's axes (``SolidMaterial.free_strain_in_section``).
    ``coords`` (``PlyCoordinates``) is needed only for a ``PlyProfile`` that varies across its ply.
    """
    st = at(e, y, z)
    if isinstance(st, HygrothermalState) and st.is_null:
        return np.zeros(6)
    dT, dC, eig = _values(st, coords, e, y, z)
    if dT == 0.0 and dC == 0.0 and eig is None:
        return np.zeros(6)
    mat = mesh.materials[mesh.material_ids[e]]
    return mat.free_strain_in_section(dT, dC, mesh.theta[e], mesh.alpha[e], eig)


def _coords(mesh) -> Optional[PlyCoordinates]:
    if mesh.plies is None or mesh.stations is None:
        return None
    return PlyCoordinates(mesh)


@dataclass(frozen=True)
class SolidHygrothermalResponse:
    """The free beam under a temperature and moisture load (``SolidSectionAnalysis.hygrothermal``).

    Attributes
    ----------
    free_strains : ndarray (6,)
        ``psi_T``, order ``STRAINS`` ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``,
        about the section origin (engine frame).
    forces : ndarray (6,)
        ``F_T = stiffness @ psi_T``, order ``FORCES``: the beam law under the load is
        ``F = stiffness @ (psi - psi_T)``.
    warping : ndarray (n_full,)
        Nodal warping ``(g_x, g_y, g_z)`` of the free beam, node-major, all nodes.
    free_strain_points : ndarray (n_points, 6)
        ``eps_T`` at the analysis' quadrature points, in their order (section axes).
    eigenstress_points : ndarray (n_points, 6)
        ``tau_T = C eps_T`` at the same points: the load in the weak form, for solutions
        that add end effects or vary along the beam.
    """

    analysis: "SolidSectionAnalysis" = field(repr=False)
    load: SolidHygrothermalLoad = field(repr=False)
    free_strains: Array
    forces: Array
    warping: Array = field(repr=False)
    free_strain_points: Array = field(repr=False)
    eigenstress_points: Array = field(repr=False)

    def free_strain_at(self, element: int, y: float, z: float) -> Array:
        """``eps_T`` (6,) at ``(y, z)`` of ``element``, section axes."""
        an = self.analysis
        return free_strain_at(an.mesh, point_state_function(self.load, an.mesh), element, y, z, _coords(an.mesh))


def eigenstresses(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad):
    """``(eps_T, tau_T)``, each (n_points, 6), at the quadrature points of ``analysis`` in
    the order of its points (``SolidSectionAnalysis.point_stresses``), section axes."""
    mesh = analysis.mesh
    at = point_state_function(load, mesh)
    coords = _coords(mesh)
    pts = analysis._points
    eps = np.zeros((len(pts), 6))
    tau = np.zeros((len(pts), 6))
    for k, p in enumerate(pts):
        eps[k] = free_strain_at(mesh, at, p.element, p.y, p.z, coords)
        if eps[k].any():
            tau[k] = p.C @ eps[k]
    return eps, tau


def solve(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad) -> SolidHygrothermalResponse:
    """Free beam strains, thermal section forces and warping of ``analysis`` under ``load``."""
    eps, tau = eigenstresses(analysis, load)
    rw = np.zeros(analysis.n_full)
    f0 = np.zeros(6)
    for p, t in zip(analysis._points, tau):
        if not t.any():
            continue
        np.add.at(rw, p.dofs, p.weight * (p.B.T @ t))
        f0 += p.weight * (p.Z.T @ t)
    m = analysis._matrices
    nd = analysis.n_dof
    D = analysis._independent(m["D_modes"])
    rhs = np.zeros(nd + 6 + D.shape[1])
    rhs[:nd] = analysis.T.T @ rw
    rhs[nd:nd + 6] = f0
    X = analysis._saddle(D).solve(rhs)
    psi = np.asarray(X[nd:nd + 6], dtype=np.float64)
    forces = analysis.stiffness @ psi
    return SolidHygrothermalResponse(analysis, load, psi, np.asarray(forces, dtype=np.float64),
                                     np.asarray(analysis.T @ X[:nd], dtype=np.float64), eps, tau)
