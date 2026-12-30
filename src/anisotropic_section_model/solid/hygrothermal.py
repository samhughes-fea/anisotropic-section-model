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

On a curved or twisted section the free beam is constant in the turning frame and solves
the same system on the curved operators. On a tapered section the eigenstress changes
along the beam as the section and its fibres move, and the free beam is solved to first
order in the taper as a distributed load (``SectionLoads``' tapered solve); its response
then carries ``warping_rate``, and its end zone uses the tapered station's own modes.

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
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Mapping, Optional, Tuple, Union

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model import NULL_STATE, HygrothermalState, PlyProfile, ThroughThicknessProfile

from anisotropic_section_model.thin_walled import LinearSectionField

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
    as on the wall. A ``WallMesh`` holds its plies' faces as ``heights`` above the walls'
    reference lines, and its nodes are not on them.
    """

    def __init__(self, mesh) -> None:
        if mesh.plies is None or mesh.stations is None:
            raise ValueError("a ply-by-ply profile needs a mesh with ply and station tags "
                             "(SectionMesh.from_thin_walled)")
        groups: Dict[Tuple[int, int, int], list] = {}
        for e, (tag, st) in enumerate(zip(mesh.plies, mesh.stations)):
            if tag is not None and st is not None:
                groups.setdefault((st, tag[0], tag[1]), []).append(e)
        heights = getattr(mesh, "heights", None)
        slopes = getattr(mesh, "slopes", None) or [(0.0, 0.0)] * len(mesh.elements)
        #: elements whose plies' faces are not straight lines along the reference line
        self._bent = {e for e, bent in enumerate(getattr(mesh, "curved", ())) if bent or any(slopes[e])}
        self._mesh = mesh
        self._of: Dict[int, Tuple[Array, float, float]] = {}
        for elems in groups.values():
            al = np.deg2rad(mesh.alpha[elems[0]])
            n = np.array([-np.sin(al), np.cos(al)])
            if heights:
                line = float(mesh.nodes[mesh.elements[elems[0]][0]] @ n)
                lo, hi = (line + z for z in heights[elems[0]])
            else:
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
        if int(element) in self._bent:
            return float(self._mesh.ply_coordinate(int(element), y, z))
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
        return lambda e, y, z: states.get(int(ids[e]), NULL_STATE)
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
            return NULL_STATE
        prof = profile_of(tag[0])
        if prof is None:
            return NULL_STATE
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
                   z: float, coords: Optional[PlyCoordinates] = None, alpha: Optional[float] = None) -> Array:
    """Free strain (6,) in section axes at ``(y, z)`` of element ``e`` (order ``VOIGT``).

    ``alpha dT + beta dC + eps*`` in the material's axes (``SolidMaterial.free_strain_in_section``).
    ``coords`` (``PlyCoordinates``) is needed only for a ``PlyProfile`` that varies across its ply;
    ``alpha`` is the wall's direction there if it is not the element's (a curved wall).
    """
    st = at(e, y, z)
    if isinstance(st, HygrothermalState) and st.is_null:
        return np.zeros(6)
    dT, dC, eig = _values(st, coords, e, y, z)
    if dT == 0.0 and dC == 0.0 and eig is None:
        return np.zeros(6)
    mat = mesh.materials[mesh.material_ids[e]]
    return mat.free_strain_in_section(dT, dC, mesh.theta[e], mesh.alpha[e] if alpha is None else alpha, eig,
                                      mesh.tilt_of(e))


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
    warping_rate : ndarray (n_full,) or None
        On a tapered section, ``g'``: the free beam's state is then the whole displacement
        ``warping`` and its rate, ``eps = B g + N_x g'`` (``Z psi_T`` is inside ``g``).
        None on a section with no taper, where ``eps = Z psi_T + B g``.
    """

    analysis: "SolidSectionAnalysis" = field(repr=False)
    load: SolidHygrothermalLoad = field(repr=False)
    free_strains: Array
    forces: Array
    warping: Array = field(repr=False)
    free_strain_points: Array = field(repr=False)
    eigenstress_points: Array = field(repr=False)
    warping_rate: Optional[Array] = field(default=None, repr=False)

    def free_strain_at(self, element: int, y: float, z: float, alpha: Optional[float] = None) -> Array:
        """``eps_T`` (6,) at ``(y, z)`` of ``element``, section axes (before a taper's fibre
        tilt, which ``SolidSectionAnalysis.stress_at`` applies at the point); ``alpha`` as in
        ``solid.hygrothermal.free_strain_at``."""
        an = self.analysis
        return free_strain_at(an.mesh, point_state_function(self.load, an.mesh), element, y, z, _coords(an.mesh),
                              alpha)


def eigenstresses(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad):
    """``(eps_T, tau_T)``, each (n_points, 6), at the quadrature points of ``analysis`` in
    the order of its points (``SolidSectionAnalysis.point_stresses``), section axes. On a
    tapered section the material's free strain turns with the fibre tilt, as its stiffness
    does: ``eps_T = Tb^-T eps_T0`` and ``tau_T = Tb C0 eps_T0``."""
    return _held(analysis, _free_strains(analysis, load))


def _free_strains(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad) -> Array:
    mesh = analysis.mesh
    at = point_state_function(load, mesh)
    coords = _coords(mesh)
    return np.array([free_strain_at(mesh, at, p.element, p.y, p.z, coords, p.alpha) for p in analysis._points]).reshape(-1, 6)


def _held(analysis: "SolidSectionAnalysis", eps0: Array, grows: Optional[Array] = None) -> Tuple[Array, Array]:
    """``(eps_T, tau_T)`` at the points of ``analysis`` from the free strains ``eps0`` of their materials, less
    what of them is a displacement the section's unknowns cannot follow (``SectionMesh.free_stretch``).
    ``grows`` (n, 3) is the rate of that displacement along a tapered beam, at fixed material point."""
    mesh, points = analysis.mesh, analysis._points
    known = _known(analysis, eps0, grows)
    if known is None:
        return _tilted(analysis, mesh.free_shear(eps0, points))
    if points[0].rate is None:
        return _tilted(analysis, mesh.free_shear(eps0 - known, points))
    eps, tau = _tilted(analysis, mesh.free_shear(eps0, points))
    return eps - known, tau - np.array([p.C @ e for p, e in zip(points, known)])


def _known(analysis: "SolidSectionAnalysis", eps0: Array, grows: Optional[Array] = None) -> Optional[Array]:
    """The strains (n, 6) of the displacement that ``_held`` takes off, None where there is none."""
    points = analysis._points
    stretch = analysis.mesh.free_stretch(eps0, points)
    if stretch is None:
        return None
    from anisotropic_section_model.solid.section_analysis import _XX, _XY, _XZ, field_strain

    known = np.array([field_strain(p.y, p.z, g, grad, analysis._rates) for p, g, grad in zip(points, *stretch)])
    if points[0].rate is None:
        return known
    # a tapered beam's material points move across the section, and the displacement with them
    for k, (p, grad) in enumerate(zip(points, stretch[1])):
        assert p.rate is not None
        along = (0.0 if grows is None else grows[k]) - p.rate @ grad
        known[k, [_XX, _XY, _XZ]] += along / p.sqrt_g
    return known


def _corners_free(analysis: "SolidSectionAnalysis", eps0: Array, grows: Optional[Array] = None) -> List[Tuple[Any, Array]]:
    """``_corner_strains`` from the plies' free strains ``eps0``."""
    points = analysis._points
    corners = analysis._energy_points[len(points):]
    if not corners:
        return []
    free = analysis.mesh.corner_free_strains(eps0, points)
    known = _known(analysis, eps0, grows)
    if known is not None:                                     # the bonds hold the walls' whole strains
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)
        for k, c in enumerate(corners):
            if c.bonds:
                free[k] -= sum(H @ analysis.mesh._between_points(e, xi, eta, known[first[e]:]) for end in c.reads for e, xi, eta, H in end)
    return list(zip(corners, free))


def _corner_strains(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad) -> List[Tuple[Any, Array]]:
    """``(point, eps_T)`` of the mesh's further points of the strain energy (``corner_points``)."""
    if len(analysis._energy_points) == len(analysis._points):
        return []
    return _corners_free(analysis, _free_strains(analysis, load))


def _work(analysis: "SolidSectionAnalysis", tau: Array, corners: List[Tuple[Any, Array]]) -> Tuple[Array, Array, Array]:
    """``_loads`` with the work of the corners' own turns."""
    rx, rs, fz = _loads(analysis, tau)
    for p, e in corners:
        t = p.weight * (p.C @ e)
        np.add.at(rx, p.dofs, p.Nx.T @ t)
        np.add.at(rs, p.dofs, p.B.T @ t)
        fz += p.Z.T @ t
    return rx, rs, fz


def _tilted(analysis: "SolidSectionAnalysis", eps0: Array) -> Tuple[Array, Array]:
    """``(eps_T, tau_T)`` at the points of ``analysis`` from the free strains ``eps0`` before
    the fibre tilt of a taper (point by point, in the analysis' order)."""
    pts = analysis._points
    eps = np.zeros((len(pts), 6))
    tau = np.zeros((len(pts), 6))
    for k, p in enumerate(pts):
        if not eps0[k].any():
            continue
        if p.Tb is None:
            eps[k] = eps0[k]
            tau[k] = p.C @ eps0[k]
        else:
            eps[k] = np.linalg.solve(p.Tb.T, eps0[k])
            tau[k] = p.Tb @ (p.C0 @ eps0[k])
    return eps, tau


def _loads(analysis: "SolidSectionAnalysis", tau: Array) -> Tuple[Array, Array, Array]:
    """``(r_x, r_s, f_Z)``: ``int N_x^T tau``, ``int B^T tau`` (each (n_full,)) and
    ``int Z^T tau`` (6,) over the points of ``analysis``."""
    rx = np.zeros(analysis.n_full)
    rs = np.zeros(analysis.n_full)
    fz = np.zeros(6)
    for p, t in zip(analysis._points, tau):
        if t.any():
            np.add.at(rx, p.dofs, p.weight * (p.Nx.T @ t))
            np.add.at(rs, p.dofs, p.weight * (p.B.T @ t))
            fz += p.weight * (p.Z.T @ t)
    return rx, rs, fz


def solve(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad) -> SolidHygrothermalResponse:
    """Free beam strains, thermal section forces and warping of ``analysis`` under ``load``."""
    if analysis.taper_rates is not None:
        return _solve_tapered(analysis, load)
    eps, tau = eigenstresses(analysis, load)
    _, rw, f0 = _work(analysis, tau, _corner_strains(analysis, load))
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


def _tapered_load(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad):
    """On a tapered section: the free strains before the tilt ``eps0``, the tilted
    ``(eps_T, tau_T)``, ``_loads`` at the station and the rates ``(r_x', r_s', F_tau')`` along
    the beam at fixed material point (central differences on the station mesh moved at its node
    rates; the free strain follows the material)."""
    mesh = analysis.mesh
    at = point_state_function(load, mesh)
    coords = _coords(mesh)
    eps0 = np.array([free_strain_at(mesh, at, p.element, p.y, p.z, coords, p.alpha)
                     for p in analysis._points]).reshape(-1, 6)
    h = analysis._rate_step()
    moved, stations = [], []
    for sgn in (1.0, -1.0):
        an = analysis._moved(sgn * h)
        e0 = eps0
        if analysis.angle_rates is not None or analysis.wall_rates is not None:
            # a steered ply's free strain turns with it, and a turning wall's
            e0 = np.array([free_strain_at(an.mesh, at, p.element, p.y, p.z, coords,
                                          p.alpha + an.mesh.alpha[p.element] - mesh.alpha[p.element])
                           for p in analysis._points]).reshape(-1, 6)
        stations.append((an, e0))
    stretch = [an.mesh.free_stretch(e0, an._points) for an, e0 in stations]
    grows = None if stretch[0] is None or stretch[1] is None else (stretch[0][0] - stretch[1][0]) / (2.0 * h)
    for an, e0 in stations:
        moved.append(_work(an, _held(an, e0, grows)[1], _corners_free(an, e0, grows)))
    eps, tau = _held(analysis, eps0, grows)
    here = _work(analysis, tau, _corners_free(analysis, eps0, grows))
    rx1, rs1, fz1 = ((a - b) / (2.0 * h) for a, b in zip(moved[0], moved[1]))
    rx1, rs1 = (analysis._load_rate(r, r1) for r, r1 in zip(here, (rx1, rs1)))
    return eps0, eps, tau, here, (rx1, rs1, fz1)


def _solve_tapered(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad) -> SolidHygrothermalResponse:
    """The free beam at the station of a tapered beam, to first order in the taper (R14
    section 3f). The temperature and moisture follow the material along the beam. The
    eigenstress is a distributed load ``f = r_s - r_x'`` on the beam equation, with
    ``r_s = int B^T tau``, ``r_x = int N_x^T tau`` changing along the beam as the section
    and its fibres move; it is solved as ``SectionLoads`` solves a load on a tapered beam,
    with the section force ``int Z^T (C eps - tau)`` zero at the station. What the taper changes
    of the load is first order, so it enters that order's equation with the operators' rates."""
    from anisotropic_section_model.solid.section_loads import SectionLoad, SectionLoads

    eps0, _, _, (_, rs0, fz), (rx1, rs1, _) = _tapered_load(analysis._slight, load)
    _, eps, tau, _, _ = _tapered_load(analysis, load)
    loads = SectionLoads(analysis)
    station = loads._station
    _, rs_station, fz0 = _work(station, _held(station, eps0)[1], _corners_free(station, eps0))
    f = SectionLoad(rs_station.reshape(-1, 3), np.zeros((rs0.size // 3, 3)))
    (z0, dz0), _, _ = loads._first_order(f, targets=(fz0, fz), first=(rs0 - rs_station - rx1, rs1))
    n, L = loads._spectrum.n, loads._spectrum.length
    g = np.asarray(analysis.T @ z0[:n], dtype=np.float64)
    gd = np.asarray(analysis.T @ z0[n:], dtype=np.float64) / L
    psi = _beam_strains(analysis, loads._rigid_fit, z0[:n], z0[n:] / L)
    forces = analysis.stiffness @ psi
    return SolidHygrothermalResponse(analysis, load, psi, np.asarray(forces, dtype=np.float64), g, eps, tau,
                                     warping_rate=gd)


def _beam_strains(analysis: "SolidSectionAnalysis", rigid_fit: Array, g: Array, gd: Array) -> Array:
    """The beam strains ``psi`` (6,) of a state ``(g, g')`` (free coordinates): those of its
    rigid fit ``c = rigid_fit g`` and ``c' = rigid_fit g'`` (the gauge of the zeroth-order
    system, so a prismatic section's ``psi`` is the one ``solve`` gives); on a tapered section
    ``c'`` is the rate of all of ``rigid_fit g``, whose weights follow the points. A rigid motion
    that changes along the beam strains the section as ``Z psi`` does, so ``psi`` is the
    least-squares fit of ``Z psi`` to its strains at the points (exact to round-off)."""
    R = analysis._full_modes
    c, cd = rigid_fit @ g, rigid_fit @ gd
    u, ud = R @ c, R @ cd
    if analysis.taper_rates is not None:                 # the fit and the rigid motion follow the points
        fit_x, R_x = analysis._rigid_rates
        ud = ud + R @ (fit_x @ g) + R_x @ c
    Zs = np.vstack([p.Z for p in analysis._points])
    eps = np.concatenate([p.B @ u[p.dofs] + p.Nx @ ud[p.dofs] for p in analysis._points])
    return np.asarray(np.linalg.lstsq(Zs, eps, rcond=None)[0], dtype=np.float64)


# ---------------------------------------------------------------------------------------- #
# The decaying part: the end zone of a free end (P5b)
# ---------------------------------------------------------------------------------------- #
def eigenstress_load(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad) -> Tuple[Array, Array]:
    """``(r_x, r_s)``, each (n_full,): the work of the eigenstress on the full nodal field,
    ``r_x = int N_x^T tau_T dA`` (on ``g'``) and ``r_s = int B^T tau_T dA`` (on ``g``), so the
    load's energy per unit length is ``-(g'^T r_x + g^T r_s)`` (R14 section 3c)."""
    _, tau = eigenstresses(analysis, load)
    return _work(analysis, tau, _corner_strains(analysis, load))[:2]



def _tapered_station_modes(analysis, modes, spec, side: str) -> list:
    """The decaying modes of a tapered station's own pencil (fibre tilt in ``C``, drift in
    ``B~``), from the frozen station's ``(lambda, phi)``: Newton on
    ``Q(mu) x = (E + mu G - mu^2 M) x = 0`` with ``w^H x = 1``, started at
    ``lambda + lam_shift`` (``-`` that at an end: the tapered pencil keeps its ``+-mu``
    pairs, ``Q(-mu)^T = Q(mu)``). The end conditions are met with the tapered points'
    tractions, so the modes must be those of the same operators (R14 section 3h)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    from anisotropic_section_model.solid.mode_basis import _Operators

    T = analysis.T
    full = _Operators(analysis).full
    E = (T.T @ full["ss"] @ T).tocsc()
    Cx = (T.T @ full["xs"] @ T).tocsc()
    M = (T.T @ full["xx"] @ T).tocsc()
    G = (Cx.T - Cx).tocsc()
    TtT = spla.splu((T.T @ T).tocsc())
    scale = float(abs(E).sum(axis=1).max())
    sign = 1.0 if side == "start" else -1.0
    shifts = {complex(m.lam): (m.lam_shift if np.isfinite(m.lam_shift) else 0.0) for m in spec.modes}

    def newton(mu: complex, x: Array):
        """The mode at the start ``(mu, x)``, ``None`` where Newton does not settle."""
        if abs(mu.imag) <= 1e-12 * abs(mu):
            x = x * np.exp(-1j * np.angle(x[np.argmax(np.abs(x))]))
            x, mu = np.real(x), mu.real
        x = x / np.linalg.norm(x)
        w = x.conj()
        for _ in range(12):
            Q = E + mu * G - mu ** 2 * M
            r = Q @ x
            if np.linalg.norm(r) <= 1e-12 * scale * np.linalg.norm(x):
                return complex(mu), x
            d = (G - 2.0 * mu * M) @ x
            J = sp.bmat([[Q, sp.csc_matrix(d.reshape(-1, 1))], [sp.csc_matrix(w.reshape(1, -1)), None]], format="csc")
            step = spla.splu(J).solve(-np.concatenate([r, [w @ x - 1.0]]))
            x = x + step[:-1]
            mu = mu + step[-1]
        return None

    first = []
    for lam, phi in modes:
        lam = complex(lam)
        base = lam if side == "start" else -lam
        shift = next((v for k, v in shifts.items() if abs(k - base) <= 1e-9 * abs(base)), 0.0)
        b = np.asarray(T.T @ np.asarray(phi, dtype=np.complex128).reshape(-1))
        first.append((lam, lam + sign * complex(shift), TtT.solve(b.real) + 1j * TtT.solve(b.imag)))
    out: list = []
    for _, mu, x in first:
        found = newton(mu, x)
        if found is None or _repeats(out, *found):
            break
        out.append(found)
    if len(out) < len(first):
        # modes close to each other mix at once with the taper: start from the tapered pencil on
        # the span of the station's modes, each paired with the nearest rate
        out = []
        for lam, mu, x in _mixed_starts(E, G, M, first):
            found = newton(mu, x)
            if found is None or _repeats(out, *found):
                raise RuntimeError(f"the tapered station's mode near lambda = {lam:.6g} did not converge")
            out.append(found)
    return [(mu, np.asarray(T @ x, dtype=np.complex128)) for mu, x in out]


def _repeats(found: list, mu: complex, x: Array) -> bool:
    """Whether the mode ``(mu, x)`` is one of ``found`` already."""
    return any(abs(m - mu) <= 1e-8 * abs(mu)
               and abs(np.vdot(y, x)) >= (1.0 - 1e-8) * np.linalg.norm(y) * np.linalg.norm(x) for m, y in found)


def _mixed_starts(E, G, M, modes: list) -> list:
    """``(lambda, mu, x)`` for each of ``modes`` ``(lambda, start, x)``: the modes of ``E + mu G - mu^2 M``
    on the span of their fields, paired with the ``lambda`` they lie nearest to."""
    import scipy.linalg as la
    from scipy.optimize import linear_sum_assignment

    X = np.column_stack([p for _, _, x in modes for p in (x.real, x.imag)])
    U, s, _ = la.svd(X / np.maximum(np.linalg.norm(X, axis=0), 1e-300), full_matrices=False)
    U = U[:, s > 1e-8 * s[0]]
    e, g, m = (U.T @ (A @ U) for A in (E, G, M))
    k = U.shape[1]
    left = np.block([[np.zeros((k, k)), np.eye(k)], [e, g]])
    right = np.block([[np.eye(k), np.zeros((k, k))], [np.zeros((k, k)), m]])
    mus, vecs = la.eig(left, right)
    keep = np.flatnonzero(np.isfinite(mus))
    lams = np.array([lam for lam, _, _ in modes])
    rows, cols = linear_sum_assignment(np.abs(lams[:, None] - mus[keep][None, :]))
    return [(lams[i], complex(mus[keep[j]]), U @ vecs[:k, keep[j]]) for i, j in zip(rows, cols)]


class HygrothermalEndZone:
    """The end zone of a beam under a load that is the same at every station.

    Far from its ends the beam is the free beam of ``solve``: its own warping ``g_T`` and a
    self-equilibrated residual stress ``sigma_T``, zero section forces but not zero point
    by point. At an end the decaying solutions ``phi_j e^{lambda_j x}`` of the section
    (``SectionSpectrum``) restore the end condition::

        g(x) = g_T(x) + P c + sum_j a_j phi_j e^{lambda_j x}

    - a **free** end is traction free: ``p(0) = p_T + sum_j a_j t_j = 0`` with
      ``p_T = int N_x^T sigma_T dA`` and ``t_j = int N_x^T C (B + lambda_j N_x) phi_j dA``;
    - a **clamped** end holds every node: ``g_T(0) + P c + sum_j a_j phi_j = 0``, with ``P c``
      the rigid motion of the beam (no stress).

    With the whole spectrum this is the exact solution of the discretised section. With the
    ``n`` slowest modes a free end is met in the Galerkin sense, tested by the kept modes'
    own fields (``phi_k^H p(0) = 0``, a beam on those modes meets its natural end condition
    so), and a clamped end in the least-squares sense of the section's area metric. What the
    kept modes cannot carry stays at the end, within the faster modes' reach
    (``traction_residual``, ``displacement_residual``; R14 section 3c). Conjugate partners of
    the kept modes are added, so the response is real.

    On a tapered section the end is the station's: its free beam (``solve``, first order in
    the taper) and its tractions (fibre tilt in ``C``, drift in ``B~``). The modes are then
    those of the tapered station's own pencil, found by Newton from the frozen station's
    (``SectionSpectrum``, started at ``lambda + lam_shift``), so the end condition is met as
    on a prismatic section; the frozen station's modes would leave an error of first order
    in the taper at the end. Along the zone the modes stay frozen (``e^{mu_j x}``), so the
    error grows as the taper times the distance from the end (R14 section 3h).

    Parameters
    ----------
    analysis : SolidSectionAnalysis
        The section: straight, curved or twisted (the curved spectrum's modes, R14
        section 3d), and tapered (R14 section 3h).
    load : SolidHygrothermalLoad
        As ``SolidSectionAnalysis.hygrothermal``.
    n_modes : int, optional
        Decaying modes to find (``SectionSpectrum(n_modes=)``). Default 12.
    end : {"free", "clamped"}, optional
        The end condition. Default ``"free"``.
    side : {"start", "end"}, optional
        ``"start"``: the beam lies on ``x > 0`` and its end is at ``x = 0`` (modes with
        ``Re lambda < 0``); ``"end"``: the beam lies on ``x < 0`` (the partners,
        ``Re lambda > 0``). Default ``"start"``.
    modes : sequence of (complex, array), optional
        ``(lambda, phi)`` pairs (``phi`` full nodal, ``(n_nodes, 3)`` or ``(3 n_nodes,)``)
        decaying into the beam, to use instead of a ``SectionSpectrum`` (for example the
        whole spectrum of a small mesh, from a dense solve). On a tapered section they must
        be the tapered station's own (they are used as given).

    Attributes
    ----------
    response : SolidHygrothermalResponse
        The free beam (far from the end).
    lams : ndarray (m,), complex
        The modes used, conjugates included.
    amplitudes : ndarray (m,), complex
        ``a_j``.
    rigid : ndarray (6,)
        ``c``, the rigid motion ``[u, v, w, theta_x, theta_y, theta_z]`` (clamped end).
    traction_residual : float
        ``|p(0)| / |p_T|`` on the free coordinates (a free end).
    displacement_residual : float
        ``|g(0)| / |g_T(0)|`` in the area metric (a clamped end).
    """

    def __init__(self, analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad, n_modes: int = 12,
                 end: str = "free", side: str = "start", modes=None) -> None:
        if end not in ("free", "clamped"):
            raise ValueError(f"end must be 'free' or 'clamped', got {end!r}")
        if side not in ("start", "end"):
            raise ValueError(f"side must be 'start' or 'end', got {side!r}")
        self.analysis = analysis
        self.end = end
        self.side = side
        sign = -1.0 if side == "start" else 1.0
        self.response = solve(analysis, load)
        if modes is None:
            from anisotropic_section_model.solid.mode_basis import _SAME, _eigenspace
            from anisotropic_section_model.solid.spectrum import SectionSpectrum

            spec = SectionSpectrum(analysis, n_modes=n_modes)
            if side == "start":
                modes = [(mode.lam, mode.phi) for mode in spec.modes]
            else:
                # the partners at -lambda: the whole eigenspace, one vector for each mode
                # that shares lambda (SM-011)
                modes = []
                done: list = []
                for mode in spec.modes:
                    # the conjugate of a complex eigenvalue already done comes in below with
                    # the conjugate vectors; iterating at it again would add each vector twice
                    if any(abs(mode.lam - d) <= _SAME * abs(d) or abs(mode.lam - d.conjugate()) <= _SAME * abs(d)
                           for d in done):
                        continue
                    done.append(mode.lam)
                    k = sum(1 for o in spec.modes if abs(o.lam - mode.lam) <= _SAME * abs(mode.lam))
                    V = analysis.T @ _eigenspace(spec, -mode.lam, k)
                    modes += [(-mode.lam, V[:, i]) for i in range(k)]
            if getattr(analysis, "taper_rates", None) is not None:
                modes = _tapered_station_modes(analysis, modes, spec, side)
        from anisotropic_section_model.solid.mode_basis import _SAME, _in_span

        lams: list = []
        phis: list = []
        for lam, phi in modes:
            lam = complex(lam)
            if sign * lam.real <= 0.0:
                raise ValueError("the modes must decay into the beam: Re lambda < 0 at its start, > 0 at its end")
            phi = np.asarray(phi, dtype=np.complex128).reshape(-1)
            for lj, pj in ((lam, phi), (lam.conjugate(), phi.conj())):
                # a mode already used (or the conjugate of a real mode) is skipped; another
                # mode with the same eigenvalue is not (SM-011)
                same = [p for l, p in zip(lams, phis) if abs(lj - l) <= _SAME * abs(l)]
                if _in_span(pj, same):
                    continue
                lams.append(lj)
                phis.append(pj)
        self.lams = np.array(lams, dtype=np.complex128)
        self._phi = np.column_stack(phis)                     # (n_full, m)
        pts = analysis._points
        sig_T = np.array([s.stress for s in analysis.point_stresses(hygrothermal=self.response)])
        self._sigma_T = sig_T
        nf = analysis.n_full
        p_T = np.zeros(nf)
        for p, st in zip(pts, sig_T):
            np.add.at(p_T, p.dofs, p.weight * (p.Nx.T @ st))
        m = self.lams.size
        self._sigma_modes = np.zeros((len(pts), 6, m), dtype=np.complex128)
        tr = np.zeros((nf, m), dtype=np.complex128)
        for k, p in enumerate(pts):
            ph = self._phi[p.dofs]
            sm = p.C @ (p.B @ ph + (p.Nx @ ph) * self.lams[None, :])
            self._sigma_modes[k] = sm
            tr[p.dofs] += p.weight * (p.Nx.T @ sm)
        g0 = self.response.warping
        for p, e in _corner_strains(analysis, load):
            state = p.Z @ self.response.free_strains + p.B @ g0[p.dofs]
            np.add.at(p_T, p.dofs, p.weight * (p.Nx.T @ (p.C @ (state - e))))
            ph = self._phi[p.dofs]
            tr[p.dofs] += p.weight * (p.Nx.T @ (p.C @ (p.B @ ph + (p.Nx @ ph) * self.lams[None, :])))
        Tt = analysis.T.T
        self.rigid = np.zeros(6)
        self.traction_residual = float("nan")
        self.displacement_residual = float("nan")
        if end == "free":
            W = np.asarray(Tt @ self._phi)
            self.amplitudes = np.linalg.solve(W.conj().T @ np.asarray(Tt @ tr), -(W.conj().T @ np.asarray(Tt @ p_T)))
            ref = np.asarray(Tt @ p_T)
            res = np.asarray(Tt @ (p_T + tr @ self.amplitudes))
            nrm = float(np.linalg.norm(ref))
            self.traction_residual = float(np.linalg.norm(res)) / nrm if nrm > 0.0 else 0.0
        else:
            from anisotropic_section_model.solid.mode_basis import _Operators

            ops = _Operators(analysis)
            Gm = ops.full["A"]
            X = np.hstack([ops.plane, self._phi])
            sol = np.linalg.solve(X.conj().T @ (Gm @ X), -(X.conj().T @ (Gm @ g0)))
            self.rigid = np.real(sol[:6])
            self.amplitudes = sol[6:]
            r = g0 + X @ sol
            nrm = float(np.sqrt(abs(g0 @ (Gm @ g0))))
            self.displacement_residual = float(np.sqrt(abs(np.vdot(r, Gm @ r)))) / nrm if nrm > 0.0 else 0.0

    @property
    def decay_length(self) -> float:
        """``1 / min |Re lambda|`` [m]: the reach of the slowest mode used."""
        return float(1.0 / np.abs(self.lams.real).min())

    def point_stresses(self, x: float) -> Array:
        """3D stresses (n_points, 6), section axes, at the analysis' points at ``x`` (the end
        at ``x = 0``; ``x > 0`` at a start, ``x < 0`` at an end): the free beam's residual
        state plus the decaying modes."""
        e = self.amplitudes * np.exp(self.lams * float(x))
        return np.asarray(self._sigma_T + np.real(self._sigma_modes @ e), dtype=np.float64)

    def decaying_displacement(self, x: float, derivative: bool = False) -> Array:
        """The decaying part of the nodal displacement (n_full,) at ``x``, or its ``x``
        derivative: what the end adds to the free beam (with the rigid motion ``c`` at a
        clamp, which is not included here)."""
        e = self.amplitudes * np.exp(self.lams * float(x))
        if derivative:
            e = e * self.lams
        return np.asarray(np.real(self._phi @ e), dtype=np.float64)

    def section_force_of(self, elements, x: float) -> float:
        """``int sigma_xx dA`` over ``elements`` (a layer, a ply) at ``x``."""
        sel = set(int(e) for e in elements)
        st = self.point_stresses(x)
        return float(sum(p.weight * st[k, 0] for k, p in enumerate(self.analysis._points) if p.element in sel))
