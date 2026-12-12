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

Public API
----------
SolidHygrothermalLoad, point_state_function, SolidHygrothermalResponse, solve.

See Also
--------
docs/r/R14_hygrothermal_sections.md
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Callable, Mapping, Union

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalState

from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

Array = npt.NDArray[np.float64]

#: one state everywhere, a state per material id, a field linear over the section, or a
#: function of ``(element, (y, z))``
SolidHygrothermalLoad = Union[
    HygrothermalState,
    Mapping[int, HygrothermalState],
    LinearSectionField,
    Callable[[int, Array], HygrothermalState],
]

_NULL = HygrothermalState()
_ZERO = np.zeros(2)


def _uniform(state: HygrothermalState, what: str) -> HygrothermalState:
    if state.temperature_gradient != 0.0 or state.moisture_gradient != 0.0:
        raise ValueError(f"{what}: a point of a 2D section has no thickness of its own; give the "
                         "temperature and moisture at the point (gradients zero), or a LinearSectionField")
    return state


def point_state_function(load: SolidHygrothermalLoad,
                         mesh=None) -> Callable[[int, float, float], HygrothermalState]:
    """The load as a function of ``(element, y, z)``.

    Parameters
    ----------
    load : HygrothermalState, mapping int -> HygrothermalState, LinearSectionField or callable
        One state everywhere; a state per material id of the mesh (materials not named
        have no change); a field linear over the section plane; or ``load(element, (y, z))``
        giving the state at a point. A state's through-thickness gradients must be zero:
        the field's value at the point is what counts.
    mesh : SectionMesh, optional
        Needed for a mapping (the elements' material ids).
    """
    if isinstance(load, HygrothermalState):
        st = _uniform(load, "the state")
        return lambda e, y, z: st
    if isinstance(load, LinearSectionField):
        return lambda e, y, z: load.state((y, z), _ZERO)
    if isinstance(load, Mapping):
        if mesh is None:
            raise ValueError("a mapping of material ids needs the mesh")
        states = {}
        for k, v in load.items():
            if not isinstance(v, HygrothermalState):
                raise TypeError(f"the state of material {k} is not a HygrothermalState")
            states[int(k)] = _uniform(v, f"material {k}")
        unknown = set(states) - set(mesh.materials)
        if unknown:
            raise KeyError(f"the mesh has no material ids {sorted(unknown)}")
        ids = mesh.material_ids
        return lambda e, y, z: states.get(int(ids[e]), _NULL)
    if callable(load):
        def at(e, y, z):
            st = load(int(e), np.array([y, z], dtype=np.float64))
            if not isinstance(st, HygrothermalState):
                raise TypeError(f"load(element, (y, z)) must give a HygrothermalState, got {type(st).__name__}")
            return _uniform(st, f"load at element {e}")
        return at
    raise TypeError("load must be a HygrothermalState, a mapping material id -> HygrothermalState, a "
                    f"LinearSectionField or a callable (element, (y, z)) -> HygrothermalState, got "
                    f"{type(load).__name__}")


def free_strain_at(mesh, at: Callable[[int, float, float], HygrothermalState], e: int, y: float,
                   z: float) -> Array:
    """Free strain (6,) in section axes at ``(y, z)`` of element ``e`` (order ``VOIGT``)."""
    st = at(e, y, z)
    if st.is_null:
        return np.zeros(6)
    mat = mesh.materials[mesh.material_ids[e]]
    return mat.free_strain_in_section(st.delta_temperature, st.delta_moisture, mesh.theta[e], mesh.alpha[e])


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
        return free_strain_at(an.mesh, point_state_function(self.load, an.mesh), element, y, z)


def eigenstresses(analysis: "SolidSectionAnalysis", load: SolidHygrothermalLoad):
    """``(eps_T, tau_T)``, each (n_points, 6), at the quadrature points of ``analysis`` in
    the order of its points (``SolidSectionAnalysis.point_stresses``), section axes."""
    mesh = analysis.mesh
    at = point_state_function(load, mesh)
    pts = analysis._points
    eps = np.zeros((len(pts), 6))
    tau = np.zeros((len(pts), 6))
    for k, p in enumerate(pts):
        eps[k] = free_strain_at(mesh, at, p.element, p.y, p.z)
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
