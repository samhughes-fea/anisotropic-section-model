# anisotropic_section_model/solid/hygrothermal_derivative.py
"""Layup derivatives of the free beam under a thermal, moisture or residual load (B3, R8 section 3.11).

The free beam of ``solid.hygrothermal.solve`` is one saddle solve with the eigenstress on
the right::

    S X = b,    S = [[E, R, D], [R^T, A, 0], [D^T, 0, 0]],
    b = (T^T int B^T tau dA, int Z^T tau dA, 0),    tau = C eps_T.

For a ply's angle, tilt or thickness ``p`` its derivative is the tangent of that solve,
``S X' = b' - S' X``, on the factorisation the value already holds. ``S'`` is the
operator's derivative (``operator_derivative.matrices_rate`` on a curved or twisted
section, the straight assembly otherwise) with the warping constraint moving with the
nodes (``constraint_rate``). ``b'`` follows the points: their weights and operators
(``PointRate``), their stiffness, and the free strain ``eps_T``, which turns with the ply
and, under a thickness, is read where the point has moved to. The free strain is the
load's own data, a closed form of the point (LCM's expansion vectors, a field or a profile
over the ply): its derivative is the five-point difference of that closed form at the
moved or turned point, with no solve inside, so it is exact to round-off.

The stresses ``C (Z psi + B g - eps_T)`` follow by the product rule. A tapered section's
free beam is solved along its span as a distributed load (``SectionLoads``), whose
derivative is that of the load solver (B3.3).
"""

from __future__ import annotations

import dataclasses
from dataclasses import dataclass
from typing import List, Optional

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

from anisotropic_section_model.solid.hygrothermal import _coords, free_strain_at, point_state_function
from anisotropic_section_model.solid.material import material_axes

Array = npt.NDArray[np.float64]

#: five-point steps of the free strain's closed form: degrees for an angle or a tilt, a
#: fraction of the section's size over the fastest node for a thickness
_ANGLE_STEP = 1e-2
_MOVE_STEP = 1e-4


@dataclass(frozen=True)
class HygrothermalDerivative:
    """Derivatives of a ``SolidHygrothermalResponse`` for one layup parameter (engine frame,
    per degree or per metre), the load held.

    Attributes
    ----------
    free_strains : (6,)
        ``d psi_T``.
    forces : (6,)
        ``d F_T``, ``F_T = stiffness @ psi_T``.
    warping : (n_full,)
        ``d g`` at the nodes (they move with a thickness: the derivative follows them).
    free_strain_points : (n_points, 6)
        ``d eps_T`` at the quadrature points (they move with their elements).
    stresses : (n_points, 6)
        ``d sigma`` in section axes, ``sigma = C (eps - eps_T)``.
    stresses_material : (n_points, 6)
        ``d`` of the stresses in each point's material axes (``PointStress.stress_material``).
    """

    free_strains: Array
    forces: Array
    warping: Array
    free_strain_points: Array
    stresses: Array
    stresses_material: Array


def _moved_mesh(mesh, param, V: Optional[Array], s: float):
    """The mesh with ``param`` changed by ``s`` (degrees or metres), for the free strain only."""
    tag = (param.laminate_id, param.ply)
    tagged = [t is not None and tuple(t) == tag for t in mesh.plies]
    if param.kind == "thickness":
        assert V is not None
        return dataclasses.replace(mesh, nodes=mesh.nodes + s * V)
    if param.kind == "angle":
        return dataclasses.replace(mesh, theta=[th + (s if hit else 0.0) for th, hit in zip(mesh.theta, tagged)])
    return mesh.with_tilt([mesh.tilt_of(e) + (s if hit else 0.0) for e, hit in enumerate(tagged)])


def _free_strains(mesh, load) -> Array:
    at = point_state_function(load, mesh)
    coords = _coords(mesh)
    return np.array([free_strain_at(mesh, at, q.element, q.y, q.z, coords)
                     for q in mesh.quadrature_points()]).reshape(-1, 6)


def free_strain_derivative(an, load, param, V: Optional[Array]) -> Array:
    """``d eps_T`` (n_points, 6) at the points of ``an`` (an untapered section): the five-point
    difference of the free strain's closed form at the turned or moved points."""
    mesh = an.mesh
    if param.kind == "thickness":
        speed = float(np.abs(V).max()) if V is not None else 0.0
        if speed == 0.0:
            return np.zeros((len(an._points), 6))
        h = _MOVE_STEP * float(np.ptp(mesh.nodes, axis=0).max()) / speed
    else:
        h = _ANGLE_STEP
    f = {k: _free_strains(_moved_mesh(mesh, param, V, k * h), load) for k in (-2, -1, 1, 2)}
    return (f[-2] - 8.0 * f[-1] + 8.0 * f[1] - f[2]) / (12.0 * h)


def _z(a, shape):
    return np.zeros(shape) if a is None else a


def hygrothermal_derivative(an, load, param) -> HygrothermalDerivative:
    """Exact derivative of ``an.hygrothermal(load)`` for a ply angle, tilt or thickness
    ``param`` (``LayupParameter``, ``TiltParameter``), engine frame, the load held (module
    docstring). ``an`` is straight, curved or twisted."""
    from anisotropic_section_model.solid.layup_sensitivity import (_TURNS, _assemble, _axes_rate, _fields_rate,
                                                                   _parameter_rates, _reduce, _stiffness_rate)
    from anisotropic_section_model.solid.operator_derivative import (_bond_pair, _gauge, _ops, constraint_rate,
                                                                     matrices_rate)

    if getattr(an, "taper_rates", None) is not None:
        raise NotImplementedError("the layup derivative of a tapered section's free beam goes through the load "
                                  "solver along the span (SectionLoads), which has no derivative yet (B3.3)")
    resp = an.hygrothermal(load)
    n_pts = len(an._points)
    got = _parameter_rates(an, param)
    if got is None:
        z = np.zeros((n_pts, 6))
        return HygrothermalDerivative(np.zeros(6), np.zeros(6), np.zeros(an.n_full), z, z.copy(), z.copy())
    dC, V, rates, dT = got
    eps0 = np.asarray(resp.free_strain_points)
    deps0 = free_strain_derivative(an, load, param, V)

    m = an._matrices
    nd = an.n_dof
    D = an._independent(m["D_modes"])
    nD = D.shape[1]
    curved = getattr(an, "_rates", None) is not None
    dm = matrices_rate(an, rates, dT) if curved else _reduce(an, _assemble(an, rates), dT)
    Dd = _gauge(m["D_modes"], constraint_rate(an, rates, V, dT)[0], D)

    # the value's solve, again (solve() keeps only psi and g)
    rw = np.zeros(an.n_full)
    drw = np.zeros(an.n_full)
    f0 = np.zeros(6)
    df0 = np.zeros(6)
    for p, q, e0, de0 in zip(an._points, rates, eps0, deps0):
        tau = p.C @ e0
        dtau = p.C @ de0 + (q.dC @ e0 if q.dC is not None else 0.0)
        if not (tau.any() or np.any(dtau)):
            continue
        dB, dZ = _z(q.dB, p.B.shape), _z(q.dZ, p.Z.shape)
        dw = q.dw or 0.0
        np.add.at(rw, p.dofs, p.weight * (p.B.T @ tau))
        np.add.at(drw, p.dofs, dw * (p.B.T @ tau) + p.weight * (dB.T @ tau + p.B.T @ dtau))
        f0 += p.weight * (p.Z.T @ tau)
        df0 += dw * (p.Z.T @ tau) + p.weight * (dZ.T @ tau + p.Z.T @ dtau)
    T = an.T
    rhs = np.zeros(nd + 6 + nD)
    rhs[:nd] = T.T @ rw
    rhs[nd:nd + 6] = f0
    lu = an._saddle(D)
    X = np.asarray(lu.solve(rhs)).real
    drhs = np.zeros(nd + 6 + nD)
    drhs[:nd] = T.T @ drw + (dT.T @ rw if dT is not None else 0.0)
    drhs[nd:nd + 6] = df0
    saddle = _ops(nd, nD)[0]
    zero = sp.csr_matrix((nd, nd))
    dE = dm.get("E", zero)
    dR = _z(dm.get("R"), (nd, 6))
    dA = _z(dm.get("A"), (6, 6))
    dDd = Dd.d if Dd.d is not None else np.zeros_like(D)
    dS = saddle(dE, dR, dA, dDd)
    dX = np.asarray(lu.solve(drhs - dS @ X)).real

    psi, dpsi = X[nd:nd + 6], dX[nd:nd + 6]
    g = T @ X[:nd]
    dg = T @ dX[:nd] + (dT @ X[:nd] if dT is not None else 0.0)
    _, fields, dfields = _fields_rate(an, rates, dT, dC, V)
    dK = _stiffness_rate(an, rates, fields, dfields)[1]
    dforces = dK @ psi + an.stiffness @ dpsi

    mesh = an.mesh
    dsig = np.empty((n_pts, 6))
    dmat = np.empty((n_pts, 6))
    for k, (p, q) in enumerate(zip(an._points, rates)):
        e = p.element
        eps = p.Z @ psi + p.B @ g[p.dofs]
        deps = p.Z @ dpsi + p.B @ dg[p.dofs]
        if q.dZ is not None:
            deps = deps + q.dZ @ psi
        if q.dB is not None:
            deps = deps + q.dB @ g[p.dofs]
        sig = p.C @ (eps - eps0[k])
        ds = p.C @ (deps - deps0[k])
        if q.dC is not None:
            ds = ds + q.dC @ (eps - eps0[k])
        dsig[k] = ds
        Rm = material_axes(mesh.theta[e], mesh.alpha[e], mesh.tilt_of(e))
        Tm = bond_matrix_3d(Rm)
        s_mat = np.linalg.solve(Tm, sig)
        if e in dC and param.kind in _TURNS:
            ds = ds - _bond_pair(Rm, _axes_rate(mesh.theta[e], mesh.alpha[e], mesh.tilt_of(e), param.kind)) @ s_mat
        dmat[k] = np.linalg.solve(Tm, ds)
    return HygrothermalDerivative(dpsi, dforces, dg, deps0, dsig, dmat)


__all__: List[str] = ["HygrothermalDerivative", "hygrothermal_derivative", "free_strain_derivative"]
