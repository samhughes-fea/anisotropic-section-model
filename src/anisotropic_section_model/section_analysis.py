# anisotropic_section_model/section_analysis.py
"""Section constitutive data shared by every beam element: ``SectionAnalysis``.

A ``SectionAnalysis`` holds the section stiffness that elements turn into
their ``D`` matrices. It is built from the classical isotropic inputs
(``section.txt`` and ``material.txt``), from a thin-walled anisotropic
section analysis (``laminate.txt``, ``section_geometry.txt`` and
``element_section.txt``) or from a 2D section mesh (``section_mesh_2d.txt``
and ``element_section.txt``, ``solid/section_analysis.py``).

Frame and order
---------------
Every field of a ``SectionAnalysis`` is in the geometry kernel's blade frame B (``axes``,
contract v3): beam axis ``Z``, section axes ``(X, Y)`` (``X`` flapwise to the suction side,
``Y`` edgewise to the trailing edge), BeamDyn's strains
``axes.STRAINS = [gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]`` against
``axes.FORCES = [F_X, F_Y, N, M_X, M_Y, M_Z]``, the mass on ``axes.DISPLACEMENTS``.
``frame`` is ``"B"``.

The section solvers (``thin_walled``, ``solid``) compute in their own engine frame (beam
axis ``x``, section ``(y, z)`` = B's ``(Y, X)``, a reflection of B). The builders here
convert their results once (``docs/d/D10_package_boundary.md`` lists the map of every field); the
maps are signed permutations, so the conversion is exact. A beam code whose elements use
another frame (1d-fem) converts each section once itself, after the station modifiers
(``with_pretwist``, ``with_curvature``, ``with_taper``); those refuse a section whose ``frame`` is not ``"B"``,
so a section is never converted twice.

Section-provider contract
-------------------------
``SectionAnalysis`` is what this package hands a beam code (1d-fem by default) for one
section at one station: no nodes, shape functions or mesh. ``SECTION_API_VERSION`` is the
version of that contract (``docs/d/D10_package_boundary.md``): a beam code checks the major
number matches and the minor is at least the one it needs. Adding an optional field is a
minor change; renaming, re-signing or reshaping one is a major change.

Torsion and polar constants
---------------------------
Two section constants in m^4 are easily confused. The Saint-Venant torsion constant
``J_t`` enters only the stiffness (``G J_t``, N m^2); the polar second moment of area
``I_p = int (X^2 + Y^2) dA`` enters only the mass (``rho I_p``, kg m, the twist rotary
inertia ``mass["I_p"] = mass_matrix()[5, 5]``) and the Wagner term ``I_p / A``. They are
equal only for a circle or a circular tube. ``section_constants`` holds the geometric
values (isotropic sections only); every mass moment is about the section origin.

Public API
----------
SECTION_API_VERSION, SectionAnalysis, SectionHygrothermal, B_FRAME, CLASSICAL_INDEX, SECTION_CONSTANTS, MASS_KEYS.
"""

from __future__ import annotations

import dataclasses
import warnings
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

if TYPE_CHECKING:  # pragma: no cover
    from anisotropic_section_model.gbt_alignment import GBTFields
    from anisotropic_section_model.solid import ModeBasis

__all__ = ["B_FRAME", "CLASSICAL_INDEX", "MASS_KEYS", "SECTION_API_VERSION", "SECTION_CONSTANTS", "SectionAnalysis",
           "SectionHygrothermal"]

#: version of the section-provider contract (``docs/d/D10_package_boundary.md``): (major, minor)
SECTION_API_VERSION: Tuple[int, int] = (3, 27)

#: the frame of every contract section: the geometry kernel's blade frame B (``axes``)
B_FRAME = "B"
#: the section solvers' own frame; a ``SectionAnalysis`` is in it only inside this module
ENGINE_FRAME = "engine"

#: the classical (shear-rigid) strains ``[eps, kappa_X, kappa_Y, kappa_Z]`` in ``axes.STRAINS``
CLASSICAL_INDEX = (2, 3, 4, 5)
_ENGINE_CLASSICAL = (0, 1, 2, 5)   # [eps_x, kappa_y, kappa_z, phi_x]

#: keys of ``SectionAnalysis.section_constants`` and their units
SECTION_CONSTANTS = {"A": "m^2", "I_XX": "m^4", "I_YY": "m^4", "I_p": "m^4", "J_t": "m^4", "Gamma": "m^6"}
#: keys of ``SectionAnalysis.mass`` and their units
MASS_KEYS = {"m": "kg/m", "X_m": "m", "Y_m": "m", "I_XX": "kg m", "I_YY": "kg m", "I_XY": "kg m", "I_p": "kg m"}

# ---------------------------------------------------------------- engine frame <-> B
# Every map below is a signed permutation ``Q`` with ``v_B = Q v_engine`` (so
# ``v_engine = Q.T v_B``); docs/d/D10_package_boundary.md (contract v3) lists them by name.


def _signed(rows) -> npt.NDArray[np.float64]:
    """Signed permutation: ``rows[i] = (j, s)`` puts ``s * v[j]`` in entry ``i``."""
    Q = np.zeros((len(rows), len(rows)))
    for i, (j, sg) in enumerate(rows):
        Q[i, j] = sg
    return Q


def _blockdiag(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    n, m = A.shape[0], B.shape[0]
    out = np.zeros((n + m, n + m))
    out[:n, :n], out[n:, n:] = A, B
    return out


# strains and forces (axes.from_engine): [gX, gY, eps, kX, kY, kZ] = [g_xz, g_xy, eps, -k_z, -k_y, -phi]
_T6 = _signed([(4, 1), (3, 1), (0, 1), (2, -1), (1, -1), (5, -1)])
# classical strains [eps, kX, kY, kZ] = [eps, -k_z, -k_y, -phi]
_T4 = _signed([(0, 1), (2, -1), (1, -1), (3, -1)])
# displacements and rotations: [u_X, u_Y, u_Z, th_X, th_Y, th_Z] = [u_z, u_y, u_x, -th_z, -th_y, -th_x]
_D6 = _signed([(2, 1), (1, 1), (0, 1), (5, -1), (4, -1), (3, -1)])
# Benscoter warping [d, psi']: both change sign with the twist
_W2 = -np.eye(2)
# third-order strains [chi_X, chi_Y] = [chi_z, chi_y]
_C2 = _signed([(1, 1), (0, 1)])
# second-order terms [N, S_X, S_Y, W, V_X, V_Y, Q_r] = [N, S_z, S_y, W, V_z, V_y, Q_r]
_G7 = _signed([(0, 1), (2, 1), (1, 1), (3, 1), (5, 1), (4, 1), (6, 1)])
# GBT in-plane motion [u_X, u_Y, th_Z] = [w, v, -th_x]
_Q3 = _signed([(1, 1), (0, 1), (2, -1)])
# Brazier curvatures (kX, kY) = (-k_z, -k_y)
_K2 = _signed([(1, -1), (0, -1)])
# mass and section-constant keys, B from engine
_MASS_TO_B = {"m": "m", "z_m": "X_m", "y_m": "Y_m", "I_zz": "I_XX", "I_yy": "I_YY", "I_yz": "I_XY", "I_p": "I_p"}
_CONSTANTS_TO_B = {"A": "A", "I_z": "I_XX", "I_y": "I_YY", "I_p": "I_p", "J_t": "J_t", "Gamma": "Gamma"}


def _rename(d: Optional[Dict[str, float]], names: Dict[str, str], to_b: bool) -> Optional[Dict[str, float]]:
    if d is None:
        return None
    d = dict(d)
    m = names if to_b else {v: k for k, v in names.items()}
    return {m.get(k, k): v for k, v in d.items()}


def _q(Q: np.ndarray, to_b: bool) -> np.ndarray:
    return Q if to_b else Q.T


def _mat(A, L: np.ndarray, R: Optional[np.ndarray], to_b: bool):
    """``L A R^T`` (B from engine) or ``L^T A R`` (engine from B); ``None`` stays ``None``."""
    if A is None:
        return None
    return _q(L, to_b) @ np.asarray(A, dtype=np.float64) @ _q(L if R is None else R, to_b).T


def _gbt_map(n: int) -> np.ndarray:
    return _blockdiag(_T6, np.eye(n - 6))


def _gbt_geometric(G, to_b: bool):
    if G is None:
        return None
    Q = _q(_blockdiag(_Q3, np.eye(G[0].shape[0] - 3)), to_b)
    Tg = _q(_gbt_map(G[0].shape[2]), to_b)
    return tuple(np.einsum("ai,bj,ije,fe->abf", Q, Q, np.asarray(X, dtype=np.float64), Tg) for X in G)


def _gbt_brazier(Bz, to_b: bool):
    if Bz is None:
        return None
    Tb, Qb = (np.asarray(x, dtype=np.float64) for x in Bz)
    K2, Tg = _q(_K2, to_b), _q(_gbt_map(Tb.shape[2]), to_b)
    return (np.einsum("ab,mbe,fe->maf", K2, Tb, Tg), np.einsum("ab,mnbc,dc->mnad", K2, Qb, K2))


def _swap_points(P, ncols: int):
    if P is None:
        return None
    P = np.asarray(P, dtype=np.float64)
    return P[:, [1, 0, 2][:ncols]]


# field name -> its map (value, to_b) -> value; shared by SectionAnalysis and the derivatives
_FIELD_MAPS = {
    "stiffness": lambda A, b: _mat(A, _T6, None, b),
    "flexibility": lambda A, b: _mat(A, _T6, None, b),
    "classical_stiffness": lambda A, b: _mat(A, _T4, None, b),
    "shear_centre": lambda c, b: (float(c[1]), float(c[0])),
    "tension_centre": lambda c, b: (float(c[1]), float(c[0])),
    "mass_matrix": lambda A, b: _mat(A, _D6, None, b),
    "benscoter_stiffness": lambda A, b: _mat(A, _blockdiag(_T6, _W2), None, b),
    "third_order_stiffness": lambda A, b: _mat(A, _blockdiag(_T6, _C2), None, b),
    "third_order_rate": lambda A, b: _mat(A, _C2, _T6, b),
    "geometric_terms": lambda A, b: _mat(A, _G7, _T6, b),
    "benscoter_geometric_terms": lambda A, b: _mat(A, _G7, _W2, b),
    "third_order_geometric_terms": lambda A, b: _mat(A, _G7, _C2, b),
    "axial_points": lambda P, b: _swap_points(P, 3),
    "axial_positions": lambda P, b: _swap_points(P, 2),
    "gbt_stiffness": lambda A, b: None if A is None else _mat(A, _gbt_map(np.shape(A)[0]), None, b),
    "gbt_mass": lambda A, b: None if A is None else _mat(A, _blockdiag(_D6, np.eye(np.shape(A)[0] - 6)), None, b),
    "gbt_stiffness_rate": lambda A, b: None if A is None else _mat(A, _gbt_map(np.shape(A)[0]), None, b),
    "gbt_mass_rate": lambda A, b: None if A is None else _mat(A, _blockdiag(_D6, np.eye(np.shape(A)[0] - 6)), None, b),
    "gbt_geometric": _gbt_geometric,
    "gbt_brazier": _gbt_brazier,
    "beam_strains": lambda P, b: None if P is None else tuple(_mat(x, _T6, None, b) for x in P),
    "warping_fields": lambda W, b: None if W is None else tuple(_mat(x, np.eye(np.shape(x)[0]), _T6, b) for x in W),
    "mode_basis": lambda mb, b: None if mb is None else mb.mapped(_q(_D6, b), B_FRAME if b else ENGINE_FRAME,
                                                                force_map=_q(_T6, b)),
    "hygrothermal": lambda h, b: None if h is None else {k: v._mapped(_q(_T6, b)) for k, v in h.items()},
    "damping": lambda A, b: None if A is None else _mat(A, _T6, None, b),
    "pretwist_rate": lambda A, b: _mat(A, _T6, None, b),
}


def _convert_fields(obj, to_b: bool, renames: Dict[str, Dict[str, str]]):
    """``obj`` (a dataclass with a ``frame``) from the engine frame to B or back: every field
    ``_FIELD_MAPS`` knows is mapped, the dictionaries in ``renames`` get their B keys."""
    want_from = ENGINE_FRAME if to_b else B_FRAME
    frame = getattr(obj, "frame", None)
    if frame != want_from:
        raise ValueError(f"expected frame {want_from!r}, got {frame!r}")
    names = {f.name for f in dataclasses.fields(obj)}
    kw: Dict[str, object] = {k: fn(getattr(obj, k), to_b) for k, fn in _FIELD_MAPS.items() if k in names}
    for k, table in renames.items():
        if k in names:
            kw[k] = _rename(getattr(obj, k), table, to_b)
    kw["frame"] = B_FRAME if to_b else ENGINE_FRAME
    return dataclasses.replace(obj, **kw)


def _convert(sa: "SectionAnalysis", to_b: bool) -> "SectionAnalysis":
    """``sa`` from the engine frame to B (``to_b``) or back, field for field (exact)."""
    return _convert_fields(sa, to_b, {"mass": _MASS_TO_B, "section_constants": _CONSTANTS_TO_B})


def _rectangle_points(E: float, A: float, I_y: float, I_z: float) -> Optional[npt.NDArray[np.float64]]:
    """3 x 3 Gauss points ``[y, z, E dA]`` of the rectangle with the given ``A``, ``I_y``, ``I_z``."""
    if A <= 0 or I_y <= 0 or I_z <= 0:
        return None
    h, b = np.sqrt(12.0 * I_y / A), np.sqrt(12.0 * I_z / A)
    x, w = np.polynomial.legendre.leggauss(3)
    return np.array([[0.5 * b * yi, 0.5 * h * zi, E * 0.25 * b * h * wy * wz]
                     for yi, wy in zip(x, w) for zi, wz in zip(x, w)])


def _rectangle_5x5(points: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """5 x 5 Gauss points ``[y, z, E dA]`` of the rectangle a 3 x 3 set of ``_rectangle_points``
    describes (that rule is exact for its area and inertias, so the extents are the rectangle's)."""
    y, z, w = points.T
    wsum = float(w.sum())
    b = float(np.sqrt(max(12.0 * float(w @ (y * y)) / wsum, 0.0))) if wsum else 0.0
    h = float(np.sqrt(max(12.0 * float(w @ (z * z)) / wsum, 0.0))) if wsum else 0.0
    if b == 0.0 or h == 0.0:
        return points
    x, gw = np.polynomial.legendre.leggauss(5)
    return np.array([[0.5 * b * yi, 0.5 * h * zi, wsum * 0.25 * wy * wz]
                     for yi, wy in zip(x, gw) for zi, wz in zip(x, gw)])


@dataclass(frozen=True)
class SectionHygrothermal:
    """One named thermal, moisture or residual load on a section (``SectionAnalysis.hygrothermal``).

    Attributes
    ----------
    free_strains : ndarray (6,)
        ``psi_T``, the beam strains of the free (unrestrained) beam under the load, on
        ``axes.STRAINS`` in the section's frame, about the section origin.
    forces : ndarray (6,)
        ``F_T = stiffness @ psi_T`` on ``axes.FORCES``. The beam law under the load is
        ``F = stiffness @ (psi - psi_T)``, so a beam element's load is the initial-strain
        vector of ``F_T``. Where the 6 x 6 is unbounded (thin walls all collinear) only the
        classical entries are given and the shear forces are NaN.

    Both are linear in the load state (temperature change, moisture change and eigenstrain,
    with constant expansion coefficients), as is ``mode_basis.loads`` of the same name, so a
    beam code may scale a named load by a spanwise amplitude exactly.
    """

    free_strains: npt.NDArray[np.float64]
    forces: npt.NDArray[np.float64]

    def _mapped(self, Q: np.ndarray) -> "SectionHygrothermal":
        return SectionHygrothermal(Q @ np.asarray(self.free_strains, dtype=np.float64),
                                   Q @ np.asarray(self.forces, dtype=np.float64))


def _warn_taper_axes(stacklevel: int) -> None:
    warnings.warn(
        "this section has both a taper and a pretwist from its solved pretwist_rate. A taper from cuts in fixed axes already "
        "holds the rigid part of the pretwist's shear coupling, which is now counted twice. Give "
        "with_pretwist(rate, taper_in_fixed_axes=True) for such a taper, or False if its cuts turn with the section",
        UserWarning, stacklevel=stacklevel)


def _axial_sums(points):
    """``(S, h4, rows)`` of the axial quadrature: ``S = int E b b^T`` with ``b = (1, Y, -X, r^2)``, ``int E r^4`` and the
    rigid shear rows ``int E a r'^T`` per unit pretwist, ``a = (1, Y, -X)`` and ``r' = (-Y, X)``. All are linear in the
    quadrature, so a derivative's points give the derivatives."""
    X, Y, wE = np.asarray(points, dtype=np.float64).T
    b = np.stack([np.ones_like(X), Y, -X, X * X + Y * Y])
    S = (b * wE) @ b.T
    return S, (b[:3] * wE) @ np.stack([-Y, X]).T


def _warped_part(share, I_min, I_max):
    """The part of the helical twist stiffness, extension and bending free, that the turning warping leaves
    (R9.17): ``s^(2 - m (5/2 - m))`` with ``m = sqrt(I_min / I_max)`` and ``s`` the part of the
    extension-twist coupling that is left. A fit to solved rectangles, 0 for a round section and 1 for thin open walls."""
    if not 0.0 < share.real < 1.0:
        return 0.0 if share.real <= 0.0 else 1.0
    m = np.sqrt(I_min / I_max) if I_min.real > 0.0 else 0.0
    return share ** (2.0 - m * (2.5 - m))


def _pretwist_twist(K, K1, S):
    """``(C1, twist)``: the rate of the classical stiffness, and the twist stiffness per square of the pretwist
    (R9.17), from the 6 x 6 ``K``, its rate ``K1`` and ``S`` of ``_axial_sums``. Written for complex steps too."""
    cl = list(CLASSICAL_INDEX)
    # the classical stiffness takes the whole rate through the strains P of a shear-rigid beam: a
    # taper adds nothing to it
    F = np.linalg.inv(K)
    C = np.linalg.inv(F[np.ix_(cl, cl)])
    P = F[:, cl] @ C
    C1 = P.T @ K1 @ P
    # what the coupling takes from a beam free to stretch and bend, so that it loses no torsional stiffness
    c = C1[:3, 3]
    taken = c @ np.linalg.solve(C[:3, :3], c)
    # the helical fibres' stiffness beyond that, times the part the warping leaves
    A = S[0, 0]
    Y, X = S[0, 1] / A, -S[0, 2] / A
    I_X, I_Y, I_XY = S[1, 1] - A * Y * Y, S[2, 2] - A * X * X, -S[1, 2] - A * X * Y
    mean, root = 0.5 * (I_X + I_Y), np.sqrt((0.5 * (I_X - I_Y)) ** 2 + I_XY**2)
    helical = S[3, 3] - S[3, :3] @ np.linalg.solve(S[:3, :3], S[:3, 3])
    # the fibres turn about the beam axis and the section twists about its shear centre, (-P[1, 3], P[0, 3]): their
    # levers to the centroid stretch the section evenly, with no part for the warping to take
    lever = X * (X + P[1, 3]) + Y * (Y - P[0, 3])
    share = (c[0] - A * lever) / (2.0 * mean)
    return C1, taken + _warped_part(share, mean - root, mean + root) * helical


def _pretwist_change(sa, k: float, taper_in_fixed_axes: bool, d=None):
    """``(dK, dC)``: what ``with_pretwist(k)`` adds to the 6 x 6 and the classical stiffness by the solved
    ``pretwist_rate`` (R9 section 3.10), frame B. With ``d`` (the ``SectionAnalysisDerivative`` of ``sa``) also their
    derivatives, ``(dK, dC, ddK, ddC)``."""
    K, K1 = np.asarray(sa.stiffness, dtype=np.float64), np.asarray(sa.pretwist_rate, dtype=np.float64)
    S, rows = _axial_sums(sa.axial_points)

    def add(K1, C1, rows, twist):
        dK, dC = k * K1, k * C1
        if taper_in_fixed_axes:
            dK[2:5, :2] -= k * rows
            dK[:2, 2:5] -= k * rows.T
        dK[5, 5] += k * k * twist
        dC[3, 3] += k * k * twist
        return 0.5 * (dK + dK.T), 0.5 * (dC + dC.T)

    C1, twist = _pretwist_twist(K, K1, S)
    out = add(K1, C1, rows, twist)
    if d is None:
        return out
    dK1 = np.asarray(d.pretwist_rate, dtype=np.float64)
    dS, drows = _axial_sums(d.axial_points)
    # a complex step: exact to round-off, whatever the scale of the design variable
    dK = np.asarray(d.stiffness, dtype=np.float64)
    h = 1e-20 / max(np.abs(dK).max() / np.abs(K).max(), np.abs(dS).max() / np.abs(S).max(), 1e-300)
    dC1, dtwist = (np.imag(x) / h for x in _pretwist_twist(K + 1j * h * dK, K1 + 1j * h * dK1, S + 1j * h * dS))
    return (*out, *add(dK1, dC1, drows, dtwist))


def _hygrothermal_fields(analysis, loads: Optional[Mapping[str, Any]]) -> Optional[Dict[str, SectionHygrothermal]]:
    """Each named load's free beam on an engine analysis (engine frame), or ``None``."""
    if not loads:
        return None
    out = {}
    for name, load in loads.items():
        r = analysis.hygrothermal(load)
        out[str(name)] = SectionHygrothermal(np.array(r.free_strains, dtype=np.float64),
                                             np.array(r.forces, dtype=np.float64))
    return out


#: elements of order 4 along each wall of a section with a mode basis: the slowest decaying
#: modes' rates are within 2 % of a fully refined mesh's (R2 section 3.12)
_WALL_ELEMENTS = 2


def _shear_deformable(analysis):
    """The walls of a ``ThinWalledSectionAnalysis`` as a ``SolidSectionAnalysis`` on ``solid.WallMesh``."""
    from anisotropic_section_model.solid import SolidSectionAnalysis
    from anisotropic_section_model.solid import WallMesh

    if analysis.hoop != "deformable" or analysis.junctions != "points":
        raise NotImplementedError('a thin-walled mode basis needs hoop="deformable" and junctions="points", got '
                                  f"hoop={analysis.hoop!r} and junctions={analysis.junctions!r}")
    rates = analysis.initial_curvature
    return SolidSectionAnalysis(WallMesh.from_thin_walled(analysis.section, analysis.laminates,
                                                          elements_along=_WALL_ELEMENTS),
                                initial_curvature=rates if any(rates) else None)


@dataclass(frozen=True)
class SectionAnalysis:
    """Section stiffness and properties at one station, in frame B (module docstring).

    Every quantity is per unit length and about the section origin (the beam reference
    axis) unless its entry says otherwise.

    Attributes
    ----------
    stiffness : ndarray (6, 6)
        Timoshenko section stiffness on ``axes.STRAINS``
        ``[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]``.
    classical_stiffness : ndarray (4, 4)
        Shear-rigid stiffness for ``[eps, kappa_X, kappa_Y, kappa_Z]`` (``CLASSICAL_INDEX``;
        the inverse of the force-flexibility block, not a sub-block of ``stiffness``).
    warping_stiffness : float
        Vlasov ``E Gamma`` about the shear centre.
    shear_centre, tension_centre : tuple of float
        ``(X, Y)`` about the beam reference axis.
    mass : dict
        Mass per length and its moments about the origin (``MASS_KEYS``): ``m`` [kg/m]; the
        mass centre ``X_m``, ``Y_m`` [m]; the mass moments ``I_XX = int rho Y^2 dA``,
        ``I_YY = int rho X^2 dA``, ``I_XY = int rho X Y dA`` and the twist rotary inertia
        ``I_p = int rho (X^2 + Y^2) dA`` [kg m] (``rho I_p`` of an isotropic section, never
        ``rho J_t``). Principal axes of those moments about the mass centre are
        ``principal_angle`` and ``principal_moments``.
    source : str
        ``"isotropic"``, ``"thin_walled"``, ``"solid"`` (a section meshed in 2D) or ``"matrix"``.
    section_id : int or None
        Section id, when ``source`` is ``"thin_walled"`` or ``"solid"``.
    benscoter_stiffness : ndarray (8, 8) or None
        Benscoter stiffness for ``[axes.STRAINS, d, psi']`` with ``d = psi - kappa_Z``
        (thin-walled and 2D sections). ``psi`` is the warping amplitude against the warping
        of a unit twist rate about ``+Z``.
    warping_inertia : float
        ``int rho_A omega^2 ds`` for the warping amplitude DOF.
    gbt_modes : int
        Cross-section distortional modes carried, ``M`` (0 when none were asked for).
    gbt_shear_modes : int
        Extra shear-lag warping modes carried, ``P``.
    gbt_sv_modes : int
        Warping modes spanning the Saint-Venant warping, ``n_sv`` (always carried by a GBT
        section; 0 without GBT matrices).
    third_order_stiffness : ndarray (8, 8) or None
        Third-order shear stiffness (Reddy, Levinson) for ``[axes.STRAINS, chi_X, chi_Y]``,
        where ``chi = gamma' - third_order_rate @ psi6`` stretches the walls through the
        slaved shear warping (``chi_X`` with ``gamma_X``). Its leading 6 x 6 block is
        ``stiffness``.
    third_order_rate : ndarray (2, 6) or None
        ``R``: the shear-strain rate ``[gamma_X', gamma_Y']`` of the Saint-Venant solution
        is ``R @ psi6`` (zero for an uncoupled section).
    geometric_terms : ndarray (7, 6) or None
        Second-order section terms ``[N, S_X, S_Y, W, V_X, V_Y, Q_r]`` per unit section force
        (``geometric_terms @ F``): ``S_X = int sigma X``, ``S_Y = int sigma Y``, the Wagner
        term ``W``, the shear-flow resultants ``V_X``, ``V_Y`` and ``Q_r``
        (``docs/element_library/second_order.md``).
    benscoter_geometric_terms : ndarray (7, 2) or None
        The same terms per unit Benscoter strain ``[d, psi']`` (the bimoment's part).
    third_order_geometric_terms : ndarray (7, 2) or None
        The same terms per unit third-order strain ``[chi_X, chi_Y]``.
    axial_points : ndarray (m, 3) or None
        Section quadrature ``[X, Y, k]`` with ``sum k f = int E f dA`` (fourth-order energy).
    gbt_stiffness : ndarray or None
        GBT stiffness, square of size ``6 + 2(n_sv + P) + 3M``, for
        ``[psi6, b'(n_sv + P), b(n_sv + P), a''(M), a'(M), a(M)]`` with ``psi6`` on
        ``axes.STRAINS``. The mode amplitudes ``b``, ``a`` belong to fields on the section,
        kept in the solvers' own coordinates.
    gbt_mass : ndarray or None
        Section mass, square of size ``6 + (n_sv + P) + 2M``, for
        ``[axes.DISPLACEMENTS, b(n_sv + P), a(M), a'(M)]``.
    gbt_geometric : (ndarray, ndarray) or None
        GBT second-order terms ``(X, Y)``, each ``(3 + M, 3 + M, n_gbt)``: the in-plane
        motion ``q = [u_X, u_Y, theta_Z, a(M)]`` does the work ``1/2 q'^T X q' + q'^T Y q``
        per length against the stresses of the GBT strains (``X @ E``).
        See ``gbt_geometric_terms``.
    gbt_brazier : (ndarray, ndarray) or None
        Brazier terms ``(T, Q)`` of the modes (``CrossSectionModes.brazier_tensor``):
        ``T`` (M, 2, n_gbt) and ``Q`` (M, M, 2, 2) on ``kappa = (kappa_X, kappa_Y)``. See
        ``gbt_brazier_terms``.
    gbt_moments : ndarray or None
        ``(6 + (n_sv + P) + 2M, c)``: moments of each field of the GBT mass order over the
        section (``CrossSectionModes.shape_moments``), in the solvers' own coordinates, used
        only to align the bases of neighbouring sections (``gbt_alignment``).
    gbt_ends : (GBTFields, GBTFields) or None
        The GBT fields of a thin-walled section at the two ends of its beam element, as ``gbt_stiffness``
        continues them there (contract v3.24; one object twice for a section that does not
        change along the element). Used only by ``gbt_alignment``, opaque to a beam code.
    tapered : bool
        The section carries a taper coupling (``with_taper``, or ``from_thin_walled`` with
        ``gbt_neighbours``); ``with_taper`` refuses it (a second call would add the coupling again).
    taper_parts : dict or None
        The taper's split by laminate (``SectionTaper.parts``: rows of ``section_taper.txt``),
        when it has one.
    frame : str
        ``"B"`` (module docstring). A beam code that converts a copy for its elements marks
        the copy with its own name; this package's station modifiers then refuse it.
    initial_curvature : tuple of float or None
        ``(k_X, k_Y, k_Z)`` [1/m], frame B: the rates at which the section frame turns along
        the beam (curvatures about ``X`` and ``Y``, prebend and sweep; ``k_Z`` the pretwist
        rate about ``+Z``) when the section was solved for them
        (``solid.SolidSectionAnalysis(initial_curvature=)``). Its stiffness, mass and
        stresses are then those of the curved and twisted beam, and ``with_pretwist``
        (with ``k_Z`` set) and ``with_curvature`` (with ``k_X`` or ``k_Y`` set) refuse it.
        ``None`` for a straight section (contract v3.3).
    taper_solved : bool
        The section was solved on a tapered beam (``solid.SolidSectionAnalysis(taper_rates=)``):
        its 6 x 6 already carries the taper, so ``with_taper`` refuses it (contract v3.4).
    mode_basis : anisotropic_section_model.solid.mode_basis.ModeBasis or None
        Generalised section matrices of a basis of section fields for a beam whose nodes
        carry the fields' amplitudes ``q`` (``solid.mode_basis``): stiffness on ``[q', q]``,
        mass on ``q``, a label per field and support rows. The first six fields are the
        plane-section motions on ``axes.DISPLACEMENTS``; the other amplitudes are scalars.
        Built on request (``from_solid(mode_basis=)``, and ``from_thin_walled(mode_basis=)``
        since contract v3.22); ``None`` otherwise (contract v3.5). On a curved or twisted section the amplitudes are in the
        turning frame, the frame's turning is in the stiffness and ``mode_basis.rates`` are
        the rates in B, the ``initial_curvature`` (contract v3.6). On a section solved with
        ``taper_rates`` it also carries ``stiffness_rate``, ``mass_rate`` and
        ``load_rates``, the rates along the beam at fixed material point about this
        station, and ``reach``, the length over which they stay a small change (contract
        v3.13; ``None`` on a prismatic section). Built with
        ``mode_basis_description="rebuilt"`` its matrices are instead those of a beam that
        takes a basis at each station (``ModeBasis.description``, contract v3.23).
    hygrothermal : dict of str to anisotropic_section_model.section_analysis.SectionHygrothermal, or None
        Named thermal, moisture or residual loads of the section: each one's free beam
        strains ``psi_T`` and forces ``F_T = stiffness @ psi_T`` (``SectionHygrothermal``;
        R14), built on request (``from_thin_walled(hygrothermal=)``,
        ``from_solid(hygrothermal=)``). With a ``mode_basis``, ``mode_basis.loads`` holds
        the same names' load vectors on ``[q', q]``: the eigenstress on the basis' fields
        (R14.10), which on the plane-section rows exceeds ``forces`` where the basis has no
        fields for the section's in-plane relaxation. Linear in the load, so a beam code may
        scale a name by a spanwise amplitude. Not on curved, twisted or tapered sections yet,
        and ``with_pretwist`` and ``with_taper`` refuse a section that carries it
        (contract v3.7).
    damping : ndarray or None
        Section loss stiffness (6, 6) on ``axes.STRAINS`` / ``axes.FORCES``, about the
        origin like ``stiffness`` (R16): under a harmonic beam strain ``psi`` the section
        forces are ``(stiffness + i damping) @ psi``. A beam code builds its element damping
        matrix from it as it builds the stiffness from ``stiffness``; for viscous
        stiffness-proportional damping at circular frequency ``omega`` it is
        ``damping / omega``. Filled by ``from_solid`` when a material of the mesh carries
        loss factors (``SolidMaterial.damping``, from LCM's ``MaterialCard.damping``), with
        ``mode_basis.damping`` the same on ``[q', q]``; ``None`` otherwise (undamped, or
        from another builder). ``with_pretwist`` and ``with_taper`` refuse a section that
        carries it; a section solved with ``initial_curvature`` or ``taper_rates`` has it
        exactly (contract v3.9).
    section_constants : dict or None
        Geometric constants of an isotropic section about its centroid (the origin), keys
        and units in ``SECTION_CONSTANTS``: ``A``, ``I_XX = int Y^2 dA``,
        ``I_YY = int X^2 dA``, the polar moment ``I_p``, the Saint-Venant torsion constant
        ``J_t`` and the warping constant ``Gamma``. ``None`` for composite sections, which
        have stiffness-weighted constants only.
    curvature : tuple of float or None
        ``(k_X, k_Y)`` [1/m] in B that ``with_curvature`` added (its Winkler correction is
        in the stiffnesses, and ``tension_centre`` follows it); ``None`` if it was not applied
        (contract v3.11). ``with_curvature`` refuses a section that carries it.
    pretwist : float or None
        The rate [rad/m] about ``+Z`` in B that ``with_pretwist`` added (its helical-fibre
        coupling is in the stiffnesses); ``None`` if it was not applied (contract v3.14).
        ``with_pretwist`` refuses a section that carries it.
    gbt_stiffness_rate, gbt_mass_rate : ndarray or None
        On a section solved with ``taper_rates`` (``taper_solved``), the rates along the beam
        [per m] of ``gbt_stiffness`` and ``gbt_mass`` at fixed material point, in the same rows:
        the GBT matrices are the tapered station's (its fibre tilt and drift in) on the
        station's fields, and a GBT beam on ``K + (x - x_s) K_x`` meets the first-order
        tapered equation (R5 section 3.9; contract v3.15). ``None`` otherwise. ``with_pretwist``
        and ``with_curvature`` leave them unchanged.
    pretwist_rate : ndarray (6, 6) or None
        ``dK/dk_Z`` at zero pretwist: how ``stiffness`` changes per unit rate about ``+Z``
        [rad/m] with the section's warping and in-plane deformation solved, on ``axes.STRAINS``
        about the origin, in the units of ``stiffness`` times m/rad (R9 section 3.10; contract
        v3.27). ``with_pretwist`` then uses it in place of the helical fibres' coupling. Built on
        request (``from_solid(pretwist_rate=True)``); ``None`` otherwise, and always ``None`` on a
        thin-walled section.
    taper_in_fixed_axes : bool or None
        The argument ``with_pretwist`` was given when it applied ``pretwist_rate``; ``None`` if it was
        not given or no rate was applied (contract v3.27).
    pretwist_softening : float or None
        ``b`` [m^2] in ``G J / (1 + b k^2)``, how the torsional stiffness of the section solved with
        a small twist ``k`` falls (R9 section 3.10; contract v3.27). Built with ``pretwist_rate``.
        ``with_pretwist`` only warns by it. Negative where the twist stiffens.
    """

    stiffness: npt.NDArray[np.float64]
    classical_stiffness: npt.NDArray[np.float64]
    warping_stiffness: float = 0.0
    shear_centre: Tuple[float, float] = (0.0, 0.0)
    tension_centre: Tuple[float, float] = (0.0, 0.0)
    mass: Dict[str, float] = field(default_factory=dict)
    source: str = "isotropic"
    section_id: Optional[int] = None
    benscoter_stiffness: Optional[npt.NDArray[np.float64]] = None
    warping_inertia: float = 0.0
    gbt_modes: int = 0
    gbt_stiffness: Optional[npt.NDArray[np.float64]] = None
    gbt_mass: Optional[npt.NDArray[np.float64]] = None
    gbt_shear_modes: int = 0
    gbt_sv_modes: int = 0
    third_order_stiffness: Optional[npt.NDArray[np.float64]] = None
    third_order_rate: Optional[npt.NDArray[np.float64]] = None
    geometric_terms: Optional[npt.NDArray[np.float64]] = None
    benscoter_geometric_terms: Optional[npt.NDArray[np.float64]] = None
    third_order_geometric_terms: Optional[npt.NDArray[np.float64]] = None
    axial_points: Optional[npt.NDArray[np.float64]] = None
    gbt_geometric: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
    gbt_moments: Optional[npt.NDArray[np.float64]] = None
    tapered: bool = False
    taper_parts: Optional[Dict[int, npt.NDArray[np.float64]]] = None
    gbt_brazier: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = None
    frame: str = B_FRAME
    section_constants: Optional[Dict[str, float]] = None
    initial_curvature: Optional[Tuple[float, float, float]] = None
    taper_solved: bool = False
    mode_basis: Optional["ModeBasis"] = None
    hygrothermal: Optional[Dict[str, SectionHygrothermal]] = None
    damping: Optional[npt.NDArray[np.float64]] = None
    curvature: Optional[Tuple[float, float]] = None
    pretwist: Optional[float] = None
    gbt_stiffness_rate: Optional[npt.NDArray[np.float64]] = None
    gbt_mass_rate: Optional[npt.NDArray[np.float64]] = None
    gbt_ends: Optional[Tuple["GBTFields", "GBTFields"]] = None
    pretwist_rate: Optional[npt.NDArray[np.float64]] = None
    taper_in_fixed_axes: Optional[bool] = None
    pretwist_softening: Optional[float] = None

    def __post_init__(self) -> None:
        K = np.asarray(self.stiffness, dtype=np.float64)
        C = np.asarray(self.classical_stiffness, dtype=np.float64)
        if K.shape != (6, 6) or C.shape != (4, 4):
            raise ValueError("stiffness must be (6, 6) and classical_stiffness (4, 4)")
        if not (np.allclose(K, K.T, rtol=1e-10, atol=0.0) and np.allclose(C, C.T, rtol=1e-10, atol=0.0)):
            raise ValueError("section stiffness must be symmetric")
        object.__setattr__(self, "stiffness", K)
        object.__setattr__(self, "classical_stiffness", C)

    # ------------------------------------------------------------------ #
    @classmethod
    def from_isotropic(
        cls,
        *,
        E: float,
        G: float,
        A: float,
        J_t: float,
        I_XX: Optional[float] = None,
        I_YY: Optional[float] = None,
        kappa: float = 5.0 / 6.0,
        Gamma: float = 0.0,
        rho: float = 0.0,
        I_p: Optional[float] = None,
        X_sc: float = 0.0,
        Y_sc: float = 0.0,
        I_y: Optional[float] = None,
        I_z: Optional[float] = None,
        y_sc: Optional[float] = None,
        z_sc: Optional[float] = None,
    ) -> "SectionAnalysis":
        """Section from classical inputs, about the centroid (the origin), in frame B.

        ``E``, ``G`` [Pa] and ``rho`` [kg/m^3] turn the geometric constants into the
        stiffness and the mass per length; the constants are kept as ``section_constants``:

        - ``A`` [m^2]; ``I_XX = int Y^2 dA`` (edgewise bending, ``EI_XX`` against
          ``kappa_X``) and ``I_YY = int X^2 dA`` (flapwise, against ``kappa_Y``) [m^4];
        - ``J_t``, the Saint-Venant torsion constant (independent of the reference axis),
          gives only the torsional stiffness ``stiffness[5, 5] = G J_t`` [N m^2];
        - ``I_p``, the polar second moment ``int (X^2 + Y^2) dA`` about the centroid, gives
          only the twist rotary inertia ``mass["I_p"] = rho I_p`` [kg m]
          (``mass_matrix()[5, 5]``) and the Wagner term ``I_p / A``. ``None`` (or ``<= 0``)
          takes ``I_XX + I_YY``. ``J_t`` and ``I_p`` are equal only for a circular section.

        The stiffness is ``diag(kGA, kGA, EA, EI_XX, EI_YY, GJ_t)`` about the shear centre
        ``(X_sc, Y_sc)`` [m] from the centroid: shear and twist are uncoupled there, so a
        shear force through it twists nothing (``from_matrices`` finds the same centre) and
        the torsional stiffness about it is still ``G J_t``. The shear-rigid
        ``classical_stiffness`` keeps ``G J_t``, and the mass takes no shear-centre offset.
        The third-order shear terms assume a solid rectangle (Reddy's cubic shear warping);
        the second-order terms take a doubly symmetric section (``W = N I_p / A``).

        ``I_y``, ``I_z``, ``y_sc`` and ``z_sc`` are the contract-v2 names, in the engine's
        ``(y, z) = (Y, X)``: ``I_y`` is ``I_YY``, ``I_z`` is ``I_XX``, ``y_sc`` is ``Y_sc`` and
        ``z_sc`` is ``X_sc``. They warn and go in 1.0.
        """
        def alias(new, new_name, old, old_name):
            if old is None:
                return new
            if new is not None:
                raise TypeError(f"pass {new_name}= or {old_name}=, not both")
            warnings.warn(f"from_isotropic({old_name}=) is the contract-v2 name: pass {new_name}= "
                          f"(frame B); {old_name}= goes in 1.0", DeprecationWarning, stacklevel=3)
            return old

        I_YY = alias(I_YY, "I_YY", I_y, "I_y")
        I_XX = alias(I_XX, "I_XX", I_z, "I_z")
        if y_sc is not None:   # 0.0 is the default of the new name: treat it as not given
            Y_sc = alias(Y_sc or None, "Y_sc", y_sc, "y_sc")
        if z_sc is not None:
            X_sc = alias(X_sc or None, "X_sc", z_sc, "z_sc")
        if I_XX is None or I_YY is None:
            raise TypeError("from_isotropic needs I_XX= and I_YY=")
        return _convert(cls._isotropic_engine(E=E, G=G, A=A, I_y=float(I_YY), I_z=float(I_XX), J_t=J_t, kappa=kappa,
                                              Gamma=Gamma, rho=rho, I_p=I_p, y_sc=float(Y_sc), z_sc=float(X_sc)),
                        True)

    @classmethod
    def _isotropic_engine(
        cls,
        *,
        E: float,
        G: float,
        A: float,
        I_y: float,
        I_z: float,
        J_t: float,
        kappa: float,
        Gamma: float,
        rho: float,
        I_p: Optional[float],
        y_sc: float,
        z_sc: float,
    ) -> "SectionAnalysis":
        """``from_isotropic`` in the engine frame: ``diag(EA, EI_y, EI_z, kGA, kGA, GJ_t)``, shear and twist about the shear centre.

        The inputs are geometric constants of the section about its centroid, which is the
        section origin here; ``E``, ``G`` [Pa] and ``rho`` [kg/m^3] turn them into the
        stiffness and the mass per length. They are kept as ``section_constants``. Two
        torsion constants [m^4] mean different things:

        - ``J_t``, the Saint-Venant torsion constant (independent of the reference axis),
          gives only the torsional stiffness ``stiffness[5, 5] = G J_t`` [N m^2].
        - ``I_p``, the polar second moment of area ``int (y^2 + z^2) dA`` about the
          centroid, gives only the twist rotary inertia ``mass["I_p"] = rho I_p`` [kg m]
          (``mass_matrix()[3, 3]``, about the origin) and the Wagner term ``I_p / A``.
          ``None`` (or ``<= 0``) takes ``I_y + I_z``.

        They are equal only for a circular section (solid or tube); otherwise ``J_t < I_p``.
        The mass holds ``m = rho A`` [kg/m] and the bending rotary inertias
        ``I_yy = rho I_y``, ``I_zz = rho I_z`` [kg m], all about the origin. ``I_x=``, the
        contract-v1 name of ``I_p``, was removed in 0.9.0.

        ``y_sc``, ``z_sc`` [m] place the shear centre relative to the centroid. Shear and
        twist are uncoupled about the shear centre, so its shear strains are
        ``gamma_xy - z_sc phi`` and ``gamma_xz + y_sc phi`` (``phi`` the twist rate), and
        about the centroid the shear-torsion block becomes::

            stiffness[3, 5] = -z_sc kappa G A        stiffness[4, 5] = y_sc kappa G A
            stiffness[5, 5] = G J_t + kappa G A (y_sc^2 + z_sc^2)

        so a shear force through the shear centre twists nothing (``from_matrices`` finds the
        same centre) and the torsional stiffness about the shear centre is still ``G J_t``.
        Axial and bending stay uncoupled. The shear-rigid ``classical_stiffness`` keeps
        ``G J_t`` (the coupling condenses out), and the mass takes no shear-centre offset.
        The third-order shear terms assume a solid rectangle (Reddy's cubic shear
        warping): ``EI_z / 84`` for ``chi_y`` and ``EI_y / 84`` for ``chi_z``. The
        second-order terms take the centroid at the origin and a doubly symmetric
        section (Wagner term ``W = N I_p / A``); the cubic shear warping adds none.
        """
        if I_p is None or I_p <= 0:
            I_p = I_y + I_z
        D = np.diag([E * A, E * I_y, E * I_z, kappa * G * A, kappa * G * A, G * J_t])
        y_sc, z_sc = float(y_sc), float(z_sc)
        if y_sc or z_sc:
            # D = T^T D_s T with gamma_s = gamma - z_sc phi (y), gamma + y_sc phi (z)
            T = np.eye(6)
            T[3, 5], T[4, 5] = -z_sc, y_sc
            D = T.T @ D @ T
        C = np.diag([E * A, E * I_y, E * I_z, G * J_t])
        mass = {"m": rho * A, "y_m": 0.0, "z_m": 0.0, "I_yy": rho * I_y,
                "I_zz": rho * I_z, "I_yz": 0.0, "I_p": rho * I_p}
        constants = {"A": float(A), "I_y": float(I_y), "I_z": float(I_z), "I_p": float(I_p),
                     "J_t": float(J_t), "Gamma": float(Gamma)}
        D8 = np.zeros((8, 8))
        D8[:6, :6] = D
        D8[6, 6], D8[7, 7] = E * I_z / 84.0, E * I_y / 84.0
        H = np.zeros((7, 6))
        H[0, 0] = 1.0                  # N
        H[1, 2] = -1.0                 # S_y = int sigma y = -M_z
        H[2, 1] = 1.0                  # S_z = int sigma z = M_y
        H[3, 0] = I_p / A if A > 0 else 0.0
        H[4, 3] = H[5, 4] = 1.0        # V_y, V_z
        return cls(D, C, E * Gamma, (y_sc, z_sc), (0.0, 0.0), mass, "isotropic", None,
                   third_order_stiffness=D8, third_order_rate=np.zeros((2, 6)),
                   geometric_terms=H, third_order_geometric_terms=np.zeros((7, 2)),
                   axial_points=_rectangle_points(E, A, I_y, I_z), section_constants=constants,
                   frame=ENGINE_FRAME)

    @classmethod
    def from_matrices(
        cls,
        stiffness: npt.ArrayLike,
        mass: Optional[npt.ArrayLike] = None,
        *,
        frame: str = "public",
        section_id: Optional[int] = None,
        shear_centre: Optional[Tuple[float, float]] = None,
        tension_centre: Optional[Tuple[float, float]] = None,
        rtol: float = 1e-8,
    ) -> "SectionAnalysis":
        """A section given only as its 6 x 6 stiffness and 6 x 6 mass per length.

        For section tables from elsewhere: a BeamDyn blade file, windIO 2.0 elastic
        properties, VABS or BECAS output. Both matrices are about the beam reference axis
        (the section origin). ``frame`` says how they are written:

        - ``"public"`` (the default): this package's frame, the kernel's B (``axes``): beam
          axis Z, BeamDyn's order ``[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]``, mass
          in the form of ``axes.mass_matrix`` (``mass_matrix``);
        - ``"beamdyn"``: BeamDyn's blade frame, as a BeamDyn blade file or ``BeamDynBlade``
          writes it, untwisted (the station's twist is the beam's, not the section's).
          It is B, so this is ``"public"``;
        - ``"engine"`` (deprecated, goes in 1.0): the section solvers' frame, beam axis x,
          strains ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``, mass on
          ``[u_x, u_y, u_z, theta_x, theta_y, theta_z]``, centres in ``(y, z)``.

        The section is in B whatever ``frame`` the matrices came in.

        The stiffness may carry every coupling. The mass must be a rigid-section mass (a mass
        per length, its centre and the second moments; the polar moment may differ from
        ``I_yy + I_zz``); anything else raises ``ValueError``. ``mass=None`` gives a
        massless section (static analyses only).

        The centres are in the same frame as the matrices ((X, Y) for ``"public"`` and
        ``"beamdyn"``, the engine's (y, z) otherwise) and default to the ones the stiffness
        implies: the tension centre is where an
        axial force bends nothing (classical compliance), the shear centre where a shear force
        twists nothing (Timoshenko compliance). The section carries no second-order, warping,
        third-order or GBT data, so beam elements that need them refuse it.
        """
        from anisotropic_section_model import axes

        K = np.asarray(stiffness, dtype=np.float64)
        if K.shape != (6, 6):
            raise ValueError(f"stiffness must be 6 x 6, got {K.shape}")
        if not np.allclose(K, K.T, rtol=rtol, atol=rtol * np.abs(K).max()):
            raise ValueError("stiffness must be symmetric")
        K = 0.5 * (K + K.T)
        M = None if mass is None else np.asarray(mass, dtype=np.float64)
        if M is not None and M.shape != (6, 6):
            raise ValueError(f"mass must be 6 x 6, got {M.shape}")
        if frame == "beamdyn":  # BeamDyn's frame is B, the public frame
            frame = "public"
        if frame == "public":
            K_rh = axes.to_engine(K)
            props = None if M is None else _mass_from_public(M, rtol)
            # centres given in B (X, Y): the engine's (y, z) are (Y, X)
            if shear_centre is not None:
                shear_centre = (shear_centre[1], shear_centre[0])
            if tension_centre is not None:
                tension_centre = (tension_centre[1], tension_centre[0])
        elif frame == "engine":
            warnings.warn("from_matrices(frame='engine') is deprecated (contract v3): pass the matrices in B "
                          "(frame='public'); 'engine' goes in 1.0", DeprecationWarning, stacklevel=2)
            K_rh = K
            props = None if M is None else _mass_from_engine(M, rtol)
        else:
            raise ValueError(f"frame must be 'engine', 'public' or 'beamdyn', got {frame!r}")
        F = np.linalg.inv(K_rh)
        idx = np.array(_ENGINE_CLASSICAL)
        C_rh = np.linalg.inv(F[np.ix_(idx, idx)])
        C_rh = 0.5 * (C_rh + C_rh.T)
        if tension_centre is None:
            Fc = np.linalg.inv(C_rh)
            # an axial force N at (y, z) has M_y = N z, M_z = -N y: no curvature there
            A = np.array([[-Fc[1, 2], Fc[1, 1]], [-Fc[2, 2], Fc[2, 1]]])
            yc, zc = np.linalg.solve(A, -Fc[1:3, 0])
            tension_centre = (float(yc), float(zc))
        if shear_centre is None:
            # a shear force V at (y, z) has the torque T = y V_z - z V_y: no twist there
            shear_centre = (float(-F[5, 4] / F[5, 5]), float(F[5, 3] / F[5, 5]))
        out = cls(
            K_rh,
            C_rh,
            0.0,
            (float(shear_centre[0]), float(shear_centre[1])),
            (float(tension_centre[0]), float(tension_centre[1])),
            {} if props is None else props,
            "matrix",
            None if section_id is None else int(section_id),
            frame=ENGINE_FRAME,
        )
        return _convert(out, True)

    @classmethod
    def from_thin_walled(
        cls,
        analysis,
        section_id: Optional[int] = None,
        gbt_modes: int = 0,
        gbt_shear_modes: int = 0,
        gbt: bool = False,
        gbt_wall_theory: str = "kirchhoff",
        gbt_shear_model=None,
        hygrothermal: Optional[Mapping[str, Any]] = None,
        gbt_neighbours: Optional[Sequence[Any]] = None,
        gbt_step: Optional[float] = None,
        *,
        mode_basis: Optional[str] = None,
        mode_basis_modes: int = 0,
    ) -> "SectionAnalysis":
        """From a ``ThinWalledSectionAnalysis`` (its engine-frame matrices, converted to B).

        ``gbt=True`` (implied by ``gbt_modes`` or ``gbt_shear_modes`` > 0) also builds the
        GBT matrices with that many distortional and extra shear-lag modes
        (``CrossSectionModes``). The modes carry the hoop bending, so a GBT section is
        analysed with ``hoop="restrained"``: an analysis with another hoop option is
        rebuilt that way first. ``gbt_wall_theory="mindlin"`` lets the walls' ring bending
        shear (``CrossSectionModes``, for sandwich walls), with the transverse shear stiffness of
        ``gbt_shear_model`` (an LCM section model); the beam matrices do not change.

        ``hygrothermal`` (name -> load, any load ``ThinWalledSectionAnalysis.hygrothermal``
        takes) fills ``SectionAnalysis.hygrothermal`` with each load's free beam (contract
        v3.7), on the analysis the section is built from (rebuilt with ``hoop="restrained"`` for GBT).

        ``gbt_neighbours`` makes ``gbt_stiffness`` that of a section changing shape along the
        beam, whose bending, shear and torsion load the distortional modes
        (``thin_walled.gbt_taper``, R5 section 3.12): the analyses of the same walls at
        ``-2, -1, +1, +2`` times ``gbt_step`` along the beam, in the same fixed axes. For a
        beam element take ``gbt_step`` as half its length. The taper's coupling of the beam strains goes into the
        6 x 6, Benscoter and third-order stiffness too and the section is marked ``tapered``,
        so ``with_taper`` refuses it. A section that keeps its shape takes them too, with ``gbt=True`` and no
        ``gbt_modes``: an open one needs them, since its warping changes along the beam (D6 GB-023). The mass and the geometric and Brazier terms stay the
        prismatic station's.

        ``mode_basis`` (``"beam"`` or ``"spectral"``, with ``mode_basis_modes`` decaying modes)
        also builds that basis of section fields, as ``from_solid`` does (contract v3.22). Fields
        that decay along the beam need walls that shear, so the whole section is then solved on
        shear-deformable walls (``solid.WallMesh``, R2 section 3.12): its 6 x 6 is the basis' own
        and may differ from ``analysis.stiffness``, by up to 5 % in ``GJ`` with sandwich walls
        and by 2 to 4 % on open sections. It carries no third-order data, and ``hygrothermal`` takes the loads of
        ``SolidSectionAnalysis.hygrothermal``. For more elements along the walls build the
        ``WallMesh`` and use ``from_solid``.
        """
        if mode_basis is not None:
            if gbt or gbt_modes or gbt_shear_modes or gbt_neighbours is not None:
                raise ValueError("a thin-walled section carries GBT matrices or a mode_basis, not both: they are "
                                 "built on different walls")
            return dataclasses.replace(
                cls.from_solid(_shear_deformable(analysis), section_id, mode_basis=mode_basis,
                               mode_basis_modes=mode_basis_modes, hygrothermal=hygrothermal), source="thin_walled")
        if mode_basis_modes:
            raise ValueError("mode_basis_modes needs a mode_basis")
        if (gbt_neighbours is None) != (gbt_step is None):
            raise ValueError("gbt_neighbours and gbt_step go together: give both or neither")
        if gbt_neighbours is not None:
            if len(gbt_neighbours) != 4:
                raise ValueError(f"gbt_neighbours takes four analyses, at -2, -1, +1 and +2 steps; got {len(gbt_neighbours)}")
            if not (gbt or gbt_modes or gbt_shear_modes):
                raise ValueError("gbt_neighbours changes the GBT matrices: pass gbt=True, or gbt_modes for a section that distorts")
            if hygrothermal:
                raise NotImplementedError("gbt_neighbours on a section that carries hygrothermal loads: the free beam "
                                          "strains would change with the taper's coupling and are not derived yet")
        if (gbt or gbt_modes or gbt_shear_modes) and any(getattr(analysis, "initial_curvature", (0.0, 0.0, 0.0))):
            raise NotImplementedError(
                "GBT matrices of a section solved with initial_curvature are not checked yet; "
                "build the GBT section without it")
        if (gbt or gbt_modes or gbt_shear_modes) and analysis.hoop != "restrained":
            from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis

            analysis = ThinWalledSectionAnalysis(analysis._drawn, analysis.laminates, hoop="restrained",
                                                 n_sub=analysis.n_sub, junctions=analysis.junctions)
        hygro = _hygrothermal_fields(analysis, hygrothermal)
        K = np.array(analysis.stiffness, dtype=np.float64)
        C = np.array(analysis.classical_stiffness, dtype=np.float64)
        try:
            KB = np.array(analysis.benscoter_stiffness, dtype=np.float64)
            w_inertia = float(analysis.warping_inertia)
            K3 = np.array(analysis.third_order_stiffness, dtype=np.float64)
            R3 = np.array(analysis.third_order_rate, dtype=np.float64)
        except ValueError:
            KB, w_inertia, K3, R3 = None, 0.0, None, None
        H = np.array(analysis.geometric_terms, dtype=np.float64)
        try:
            XB, X3 = analysis.benscoter_geometric_terms, analysis.third_order_geometric_terms
        except ValueError:
            XB = X3 = None
        K_gbt = M_gbt = G_gbt = mom = brazier = ends = None
        n_sv = 0
        rates = tuple(getattr(analysis, "initial_curvature", (0.0, 0.0, 0.0)))
        curved = any(rates)
        if curved and (gbt or gbt_modes or gbt_shear_modes):
            raise NotImplementedError(
                "GBT matrices of a section solved with initial_curvature are not checked yet; "
                "build the GBT section without it")
        if gbt or gbt_modes or gbt_shear_modes:
            from anisotropic_section_model.thin_walled import CrossSectionModes

            modes = CrossSectionModes(analysis, wall_theory=gbt_wall_theory, shear_model=gbt_shear_model)
            tapered = None
            if gbt_neighbours is not None and gbt_step is not None:
                from anisotropic_section_model.thin_walled import TaperedCrossSectionModes

                near = [CrossSectionModes(a, wall_theory=gbt_wall_theory, shear_model=gbt_shear_model)
                        for a in gbt_neighbours]
                tapered = TaperedCrossSectionModes([*near[:2], modes, *near[2:]], gbt_step)
                modes = tapered.modes           # every matrix on one basis
            n_sv = modes.n_sv_warping
            modes._warn_of_stiff_clamps(gbt_shear_modes)
            K_gbt = (modes if tapered is None else tapered).stiffness(gbt_modes, gbt_shear_modes)
            M_gbt = modes.mass(gbt_modes, gbt_shear_modes)
            mom = modes.shape_moments(gbt_modes, gbt_shear_modes)
            G_gbt = modes.geometric_tensor(gbt_modes, gbt_shear_modes)
            brazier = modes.brazier_tensor(gbt_modes, gbt_shear_modes)
            if tapered is None:
                here = modes.alignment_fields(modes._check(gbt_modes), modes._check_warping(gbt_shear_modes))
                ends = (here, here)
            else:
                ends = tapered.ends(gbt_modes, gbt_shear_modes)
                dK = tapered.beam_coupling()
                for A in (K, KB, K3):
                    if A is not None:
                        A[:6, :6] += dK
        out = cls(
            K,
            C,
            float(analysis.warping_constant),
            tuple(analysis.shear_centre),
            tuple(analysis.tension_centre),
            dict(analysis.mass_properties),
            "thin_walled",
            None if section_id is None else int(section_id),
            KB,
            w_inertia,
            int(gbt_modes),
            K_gbt,
            M_gbt,
            int(gbt_shear_modes),
            int(n_sv),
            K3,
            R3,
            H,
            XB,
            X3,
            analysis.axial_points,
            G_gbt,
            gbt_brazier=brazier,
            frame=ENGINE_FRAME,
            initial_curvature=rates if curved else None,
            hygrothermal=hygro,
            tapered=gbt_neighbours is not None,
            gbt_ends=ends,
        )
        if M_gbt is not None:
            # rigid block with the walls' own rotary inertia, as mass_matrix()
            M_gbt[:6, :6] = out.mass_matrix()
            out = dataclasses.replace(out, gbt_moments=mom)
        return _convert(out, True)

    @classmethod
    def from_solid(cls, analysis, section_id: Optional[int] = None, gbt_modes: int = 0,
                   gbt_shear_modes: int = 0, gbt: bool = False, mode_basis: Optional[str] = None,
                   mode_basis_modes: int = 0,
                   hygrothermal: Optional[Mapping[str, Any]] = None, *,
                   mode_basis_geometric: bool = False,
                   prestress_loads: Optional[Mapping[str, Any]] = None,
                   mode_basis_geometric_tensor: bool = False,
                   mode_basis_brazier: bool = False,
                   mode_basis_description: str = "carried",
                   mode_basis_warping: Optional[int] = None,
                   pretwist_rate: bool = False, benscoter: bool = True) -> "SectionAnalysis":
        """From a ``SolidSectionAnalysis`` (a section meshed in 2D; its engine-frame matrices,
        converted to B). Carries the 6 x 6, classical stiffness, centres, ``E Gamma``, mass,
        second-order terms, axial quadrature and the Benscoter (restrained warping) data; no
        third-order data.

        ``gbt=True`` (implied by ``gbt_modes`` > 0) also builds the GBT matrices of the 2D
        section with that many distortional modes (``solid.cross_section_modes``). 2D
        sections have no extra shear-lag modes, so ``gbt_shear_modes`` must be 0.

        ``mode_basis`` (``"beam"``, ``"solid_gbt"`` or ``"spectral"``) also builds that basis
        of section fields (``solid.mode_basis.solid_mode_basis``), ``mode_basis_modes``
        distortional modes in the ``"solid_gbt"`` one or decaying modes in the
        ``"spectral"`` one.

        ``mode_basis_geometric=True`` fills ``mode_basis.geometric`` (the geometric stiffness
        per unit section force) and ``prestress_loads`` (name -> ``solid.SectionLoad``)
        ``mode_basis.load_geometric``; ``mode_basis.mass_blocks`` is always there
        (contract v3.16, R17). On a section with mass ``mode_basis.cut_on`` and
        ``mode_basis.frequency_limit`` give the section's cut-on frequencies and the first
        one the basis misses (contract v3.18, R17 section 3.7).

        ``mode_basis_geometric_tensor=True`` fills ``mode_basis.geometric_tensor`` (the
        geometric stiffness of every unit state of ``[q'; q]``, for a prebuckling state that
        holds warping, distortion or decaying fields) and ``mode_basis_brazier=True``
        ``mode_basis.brazier`` (contract v3.19, R17 section 3.9).

        ``mode_basis_description="rebuilt"`` builds a tapered section's basis for a beam that
        takes one section per element and continues them with ``align_mode_basis`` (contract
        v3.23, R5 section 3.16); the default ``"carried"`` one is a local description about its
        station, with the rates of its matrices (contract v3.13).

        ``mode_basis_warping`` keeps that many axial warping fields in a ``"solid_gbt"`` basis
        (``solid_mode_basis(n_warping=)``). Sections whose bases are to be joined along a beam
        need the same number: the smallest any of them has.

        ``hygrothermal`` (name -> load, any load ``SolidSectionAnalysis.hygrothermal`` takes)
        fills ``SectionAnalysis.hygrothermal`` with each load's free beam and, with a
        ``mode_basis``, ``mode_basis.loads`` with its load vectors (contract v3.7).

        When a material of the mesh carries loss factors, ``damping`` is the section's loss
        stiffness (``SolidSectionAnalysis.damping_matrix``) and ``mode_basis.damping`` the
        basis' one (contract v3.9).

        ``pretwist_rate=True`` fills ``SectionAnalysis.pretwist_rate``
        (``SolidSectionAnalysis.pretwist_rate``, two more solves), with which ``with_pretwist``
        gives the right first-order coupling (contract v3.27). It raises on a section solved with
        its twist or with taper rates. ``with_pretwist`` cannot carry the Benscoter data along and raises
        where the section has them: ``benscoter=False`` leaves them out (``None``), for beams without
        restrained warping.
        """
        if not benscoter and not pretwist_rate:
            raise ValueError("benscoter=False is for with_pretwist by the solved rate: it needs pretwist_rate=True")
        K_gbt = M_gbt = G_gbt = mom = brazier = None
        basis = None
        hygro = _hygrothermal_fields(analysis, hygrothermal)
        if mode_basis is not None:
            from anisotropic_section_model.solid import solid_mode_basis

            basis = solid_mode_basis(analysis, mode_basis, int(mode_basis_modes),
                                     loads=dict(hygrothermal) if hygrothermal else None,
                                     geometric=mode_basis_geometric, prestress_loads=prestress_loads,
                                     geometric_tensor=mode_basis_geometric_tensor, brazier=mode_basis_brazier,
                                     description=mode_basis_description, n_warping=mode_basis_warping)
        elif (mode_basis_geometric or prestress_loads or mode_basis_geometric_tensor or mode_basis_brazier
                or mode_basis_description != "carried" or mode_basis_warping is not None):
            raise ValueError("mode_basis_geometric, mode_basis_geometric_tensor, mode_basis_brazier, "
                             "mode_basis_description, mode_basis_warping and prestress_loads need a mode_basis")
        n_sv = 0
        rates = tuple(getattr(analysis, "initial_curvature", (0.0, 0.0, 0.0)))
        curved = any(rates)
        taper_solved = getattr(analysis, "taper_rates", None) is not None
        K_rate = M_rate = None
        if curved and (gbt or gbt_modes or gbt_shear_modes):
            raise NotImplementedError(
                "GBT matrices of a section solved with initial_curvature are refused: GBT's kinematics "
                "over-stiffen a curved beam's distortion (R5 section 3.10); use mode_basis='spectral'")
        if gbt or gbt_modes or gbt_shear_modes:
            from anisotropic_section_model.solid import SolidCrossSectionModes

            modes = SolidCrossSectionModes(analysis, max_modes=max(int(gbt_modes), 1))
            n_sv = modes.n_sv_warping
            K_gbt = modes.stiffness(gbt_modes, gbt_shear_modes)
            M_gbt = modes.mass(gbt_modes, gbt_shear_modes)
            mom = modes.shape_moments(gbt_modes, gbt_shear_modes)
            G_gbt = modes.geometric_tensor(gbt_modes, gbt_shear_modes)
            brazier = modes.brazier_tensor(gbt_modes, gbt_shear_modes)
            if taper_solved:
                K_rate = modes.stiffness_rate(gbt_modes, gbt_shear_modes)
                M_rate = modes.mass_rate(gbt_modes, gbt_shear_modes)
        out = cls(
            np.array(analysis.stiffness, dtype=np.float64),
            np.array(analysis.classical_stiffness, dtype=np.float64),
            float(analysis.warping_constant),
            tuple(analysis.shear_centre),
            tuple(analysis.tension_centre),
            dict(analysis.mass_properties),
            "solid",
            None if section_id is None else int(section_id),
            benscoter_stiffness=np.array(analysis.benscoter_stiffness, dtype=np.float64) if benscoter else None,
            warping_inertia=float(analysis.warping_inertia) if benscoter else 0.0,
            geometric_terms=np.array(analysis.geometric_terms, dtype=np.float64),
            benscoter_geometric_terms=analysis.benscoter_geometric_terms if benscoter else None,
            axial_points=analysis.axial_points,
            gbt_modes=int(gbt_modes),
            gbt_stiffness=K_gbt,
            gbt_mass=M_gbt,
            gbt_shear_modes=int(gbt_shear_modes),
            gbt_sv_modes=int(n_sv),
            gbt_geometric=G_gbt,
            gbt_brazier=brazier,
            gbt_stiffness_rate=K_rate,
            gbt_mass_rate=M_rate,
            frame=ENGINE_FRAME,
            initial_curvature=rates if curved else None,
            taper_solved=taper_solved,
            mode_basis=basis,
            hygrothermal=hygro,
            damping=np.array(analysis.damping_matrix, dtype=np.float64) if getattr(analysis, "has_damping", False)
            else None,
            pretwist_rate=np.array(analysis.pretwist_rate, dtype=np.float64) if pretwist_rate else None,
            pretwist_softening=float(analysis.pretwist_softening) if pretwist_rate else None,
        )
        if M_gbt is not None:
            M_gbt[:6, :6] = out.mass_matrix()
            out = dataclasses.replace(out, gbt_moments=mom)
        return _convert(out, True)

    # ------------------------------------------------------------------ #
    def gbt_indices(self, n_modes: int, n_shear: int = 0) -> Tuple[npt.NDArray[np.int64], npt.NDArray[np.int64]]:
        """Rows of the stored GBT stiffness and mass (or wall load) for the first modes.

        The element carries the ``gbt_sv_modes`` Saint-Venant warping modes, the first
        ``n_shear`` shear-lag modes and the first ``n_modes`` distortional modes.
        """
        M, P = self.gbt_modes, self.gbt_shear_modes
        if self.gbt_stiffness is None or not (0 <= n_modes <= M and 0 <= n_shear <= P):
            raise ValueError(
                f"section carries {M} cross-section and {P} shear-lag modes"
                f"{'' if self.gbt_stiffness is not None else ' (no GBT matrices)'}; "
                f"asked for {n_modes} and {n_shear}"
            )
        Pt = self.gbt_sv_modes + P
        j = np.arange(self.gbt_sv_modes + n_shear)
        k = np.arange(n_modes)
        oa = 6 + 2 * Pt
        ik = np.r_[np.arange(6), 6 + j, 6 + Pt + j, oa + k, oa + M + k, oa + 2 * M + k]
        im = np.r_[np.arange(6), 6 + j, 6 + Pt + k, 6 + Pt + M + k]
        return ik, im

    def gbt_matrices(self, n_modes: int, n_shear: int = 0) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """GBT stiffness and mass of the first modes (see ``gbt_indices``)."""
        ik, im = self.gbt_indices(n_modes, n_shear)
        # gbt_indices raises when the GBT matrices are absent
        assert self.gbt_stiffness is not None and self.gbt_mass is not None
        return self.gbt_stiffness[np.ix_(ik, ik)].copy(), self.gbt_mass[np.ix_(im, im)].copy()

    def gbt_geometric_terms(self, n_modes: int, n_shear: int = 0) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """GBT second-order terms ``(X, Y)`` of the first modes, on ``q = [u_X, u_Y, theta_Z, a(n_modes)]``
        and the strains of ``gbt_matrices(n_modes, n_shear)``."""
        if self.gbt_geometric is None:
            raise ValueError("the section has no GBT second-order terms")
        ik, _ = self.gbt_indices(n_modes, n_shear)
        iq = np.r_[0, 1, 2, 3 + np.arange(n_modes)]
        return tuple(T[np.ix_(iq, iq, ik)].copy() for T in self.gbt_geometric)

    def gbt_brazier_terms(self, n_modes: int, n_shear: int = 0):
        """Brazier terms ``(T, Q)`` of the first modes, on the strains of ``gbt_matrices(n_modes,
        n_shear)``, or ``None`` when the section has none: the fibre strain of the beam
        curvature at the modes' in-plane motion is ``sum_k a_k g_k . kappa`` and its work is
        ``sum_k a_k kappa^T T_k E + 1/2 sum_kl a_k a_l kappa^T Q_kl kappa``."""
        if self.gbt_brazier is None:
            return None
        ik, _ = self.gbt_indices(n_modes, n_shear)
        T, Q = self.gbt_brazier
        return T[:n_modes][:, :, ik].copy(), Q[:n_modes, :n_modes].copy()

    @property
    def is_coupled(self) -> bool:
        """True when any off-diagonal stiffness term is non-zero (relative to its diagonal)."""
        K = self.stiffness
        d = np.sqrt(np.abs(np.outer(np.diag(K), np.diag(K))))
        off = np.abs(K - np.diag(np.diag(K)))
        return bool(np.any(off > 1e-12 * np.where(d > 0, d, 1.0)))

    def with_pretwist(self, rate: float, taper_in_fixed_axes: Optional[bool] = None) -> "SectionAnalysis":
        """This section on a beam pretwisted at ``rate`` (rad/m, about ``+Z``, right-handed in
        B): the helical-fibre coupling added.

        A fibre at ``(X, Y)`` of a beam twisted by ``k`` per length lies on a helix, and a
        change ``kappa_Z`` of the twist rate stretches it by ``k r^2 kappa_Z``
        (``r^2 = X^2 + Y^2`` about the beam axis). With the fibre strain
        ``eps + Y kappa_X - X kappa_Y`` that adds::

            D[j, kZ] += k int E a_j r^2 dA,   a = (1, Y, -X) for rows (eps, kappa_X, kappa_Y)
            D[kZ, kZ] += k^2 int E r^4 dA

        to every stiffness carrying ``kappa_Z`` (the 6 x 6, classical, Benscoter, third-order
        and GBT ones). The integrals use ``axial_points``. This is the extension-twist coupling
        of a pretwisted strip (Rosen 1980; Hodges 2006, sec. 3.4); the frame's own turning
        along the beam is in the element geometry, not here.

        The warping turns with the section too and stretches the fibres to the same order in
        ``k``, which is left out (D6 SA-005): the coupling of an isotropic section should be
        ``k E (I_p - J_t)``, not ``k E I_p``. The result is right for thin open walls of balanced
        laminates. It is too large on closed cells (2.5 times on a box twice as wide as deep),
        on compact sections (6.4 times on a square bar; a round one should have none) and on
        walls whose plies are not balanced. Such a section warns: solve it with
        ``initial_curvature`` instead.

        **With a solved rate.** A section that carries ``pretwist_rate``
        (``from_solid(pretwist_rate=True)``) has the warping in it, and ``k * pretwist_rate``
        replaces the first line above. The second becomes an estimate (R9.17), within 10 % of the solved
        section on solid rectangles and thin open walls, that never lowers the torsional
        stiffness with extension and bending free. On a thin closed cell the solved section also softens (R9 section 3.10). A section with Benscoter data, GBT matrices, a mode
        basis or third-order data raises: the rate of their own rows is not derived. Build it with
        ``from_solid(pretwist_rate=True, benscoter=False)``.

        The solved rate also couples shear with extension and bending. A taper from cuts in
        fixed axes already holds the rigid part of that coupling, ``k int E a_j r'_g dA`` with
        ``r' = k (-Y, X)``, since such cuts show the section turning.
        ``taper_in_fixed_axes=True`` leaves that part out here; ``False`` adds the whole rate, for a
        section without a taper or with one from cuts that turn with the section. If it is not given, the
        whole rate is added, with a warning where the section also has a taper. Without a
        ``pretwist_rate`` no shear rows are added, so ``False`` raises.

        A section that already carries a pretwist (``pretwist``, from an earlier call) is
        refused: a second call would add the coupling again, and the coupling is not linear in
        the rate. Apply the total rate once to the uncorrected section.
        """
        if not rate:
            return self
        self._require_b("with_pretwist")
        if self.pretwist is not None:
            raise ValueError(
                f"with_pretwist was already applied to this section (rate = {self.pretwist:g} rad/m); "
                "applying it again would add the coupling twice. Apply the total rate once to the "
                "uncorrected section")
        self._refuse_hygrothermal("with_pretwist")
        self._refuse_damping("with_pretwist")
        if self.initial_curvature is not None and self.initial_curvature[2]:
            raise ValueError(
                "this section was solved with its pretwist (initial_curvature k_Z = "
                f"{self.initial_curvature[2]:g} 1/m); with_pretwist would count it twice")
        if self.axial_points is None:
            raise ValueError("pretwist needs the section's axial_points (a section with area and inertias)")
        if self.pretwist_rate is not None:
            return self._pretwist_solved(float(rate), taper_in_fixed_axes)
        if taper_in_fixed_axes is False:
            raise ValueError("taper_in_fixed_axes=False asks for the shear rows of the pretwist, which only a section with "
                             "a pretwist_rate has (SectionAnalysis.from_solid(pretwist_rate=True))")
        self._warn_pretwist()
        # the engine twist rate about x is -rate (engine x = Z, a reflection of B)
        out = _convert(_convert(self, False)._pretwist_engine(-float(rate)), True)
        return dataclasses.replace(out, pretwist=float(rate))

    def _pretwist_solved(self, k: float, taper_in_fixed_axes: Optional[bool]) -> "SectionAnalysis":
        """``with_pretwist`` from the solved ``pretwist_rate`` (R9 section 3.10), in frame B."""
        carried = [what for what, x in (("Benscoter data", self.benscoter_stiffness),
                                        ("GBT matrices", self.gbt_stiffness), ("a mode basis", self.mode_basis),
                                        ("third-order data", self.third_order_stiffness)) if x is not None]
        if carried:
            raise NotImplementedError(
                f"with_pretwist by the solved pretwist_rate on a section with {' and '.join(carried)}: the rate of their own "
                "rows is not derived, and the 6 x 6 alone would not match them. Build the section without them "
                "(from_solid(pretwist_rate=True, benscoter=False)), or for a mode basis solve it with initial_curvature=(0, 0, rate)")
        if self.tapered and taper_in_fixed_axes is None:
            _warn_taper_axes(4)
        dK, dC = _pretwist_change(self, k, bool(taper_in_fixed_axes))[:2]
        K, C = self.stiffness + dK, self.classical_stiffness + dC
        if np.linalg.eigvalsh(K)[0] <= 0.0 or np.linalg.eigvalsh(C)[0] <= 0.0:
            raise ValueError(f"the pretwist rate {k:g} rad/m is too fast for the first-order pretwist_rate: the stiffness is no "
                             "longer positive. Solve the section with initial_curvature=(0, 0, rate)")
        softer = 0.0 if self.pretwist_softening is None else self.pretwist_softening * k * k
        if softer > 0.05:
            warnings.warn(
                f"at a pretwist of {k:g} rad/m the walls of this section distort: in a long beam of that twist its torsional "
                f"stiffness is about {100.0 * softer / (1.0 + softer):.0f} % lower, and with_pretwist leaves this out (R9 section 3.10). "
                "Webs, ribs and the beam's ends hold the shape; where nothing does, solve the section with initial_curvature=(0, 0, rate)",
                UserWarning, stacklevel=3)
        return dataclasses.replace(self, stiffness=K, classical_stiffness=C, pretwist=k,
                                   taper_in_fixed_axes=taper_in_fixed_axes)

    def _warn_pretwist(self) -> None:
        """Warn where ``with_pretwist`` leaves out more than about 5 % (D6 SA-005): the warping's
        share of the coupling, or the shear that unbalanced plies make under extension.

        The first is ``J_t / I_p``, for a section solved from walls or a mesh the same in shear
        stiffness, ``G J / (G J + S)`` with ``S = benscoter_stiffness[6, 6]``: 0 for a thin open
        section and 1 for a round one. (A flat strip has ``S = 0`` too: its small ``G J`` tells it.) The second shows where the points' axial and bending
        stiffness, with the shear strains held, is above the section's own."""
        C = self.classical_stiffness
        c = self.section_constants
        if self.source == "isotropic" and c:
            closed = c["J_t"] / (c["I_XX"] + c["I_YY"])
        elif self.benscoter_stiffness is not None:
            closed = C[3, 3] / (C[3, 3] + self.benscoter_stiffness[6, 6])
        else:
            closed = 0.0
        X, Y, k = np.asarray(self.axial_points, dtype=np.float64).T
        if C[3, 3] < 2e-3 * (k @ (X * X + Y * Y)):
            closed = 0.0            # one flat wall: G J is small, and S is zero as well
        held = np.array([k.sum(), k @ (Y * Y), k @ (X * X)])
        own = np.diag(C)[:3]
        unbalanced = self.source != "isotropic" and bool(np.any(held > 1.05 * own + 1e-9 * abs(own[0])))
        if closed <= 0.05 and not unbalanced:
            return
        why = " and ".join(["closed or compact"] * bool(closed > 0.05) + ["of unbalanced plies"] * unbalanced)
        warnings.warn(
            f"with_pretwist makes the extension-twist coupling of this section too large: it is {why} "
            "(D6 SA-005). For example, it is 2.5 times too large on a closed box twice as wide as deep and 6 times on a square "
            "bar; a round section should have none. The untwist under tension is too large by the same factor; the torsional stiffness hardly changes. Solve the section with initial_curvature=(0, 0, rate) instead. "
            "A 2D mesh is right for any plies, and SectionAnalysis.from_solid(pretwist_rate=True, benscoter=False) lets with_pretwist use its rate. ThinWalledSectionAnalysis is within about 5 % on open sections, and on "
            "closed ones with isotropic or 0/90 plies; with other plies round a closed cell its rigid corners make "
            'the coupling up to 45 % too small, and solid.WallMesh with corners="straining" is within about 2 %',
            UserWarning, stacklevel=3)

    def _pretwist_engine(self, rate: float) -> "SectionAnalysis":
        y, z, wE = np.asarray(self.axial_points, dtype=np.float64).T
        r2 = y * y + z * z
        c = rate * np.array([wE @ r2, wE @ (z * r2), -(wE @ (y * r2))])   # rows eps_x, kappa_y, kappa_z
        d = rate * rate * (wE @ (r2 * r2))

        def add(K, rows, twist):
            if K is None:
                return None
            K = np.array(K, dtype=np.float64, copy=True)
            for cj, j in zip(c, rows):
                K[j, twist] += cj
                K[twist, j] += cj
            K[twist, twist] += d
            return K

        return dataclasses.replace(
            self,
            stiffness=add(self.stiffness, (0, 1, 2), 5),
            classical_stiffness=add(self.classical_stiffness, (0, 1, 2), 3),
            benscoter_stiffness=add(self.benscoter_stiffness, (0, 1, 2), 5),
            third_order_stiffness=add(self.third_order_stiffness, (0, 1, 2), 5),
            gbt_stiffness=add(self.gbt_stiffness, (0, 1, 2), 5),
            mode_basis=None if self.mode_basis is None else self.mode_basis.with_beam_stiffness_added(
                add(np.zeros((6, 6)), (0, 1, 2), 5)),
        )

    def with_curvature(self, k_X: float, k_Y: float) -> "SectionAnalysis":
        """This section on a beam curved at ``(k_X, k_Y)`` (1/m, about ``X`` and ``Y``, frame B):
        the Winkler-Bach correction of its axial and bending stiffness added.

        On a curved axis a fibre at ``(X, Y)`` has the length ``g = 1 + Y k_X - X k_Y`` per
        length of the axis (the fibre strain is ``eps + Y kappa_X - X kappa_Y``), so the axial
        and bending block of the stiffness becomes ``int E a a^T / g dA``::

            D[i, j] += int E a_i a_j (1/g - 1) dA,   a = (1, Y, -X) for rows (eps, kappa_X, kappa_Y)

        added to every stiffness carrying those strains (the 6 x 6, classical, Benscoter,
        third-order and GBT ones, and the mode basis through its plane-section motions). To
        first order it couples extension and bending by ``-k EI``; the rest is of order
        ``(k h)^2``. The integrals use ``axial_points``; the 3 x 3 points of a
        ``from_isotropic`` rectangle are rebuilt on 5 x 5, which ``1/g`` needs. Shear,
        torsion, warping and mass are left as they are: ``solid.SolidSectionAnalysis
        (initial_curvature=)`` solves the section on the curved beam and corrects them too
        (R9 section 3.7, R12). A centre of curvature inside the section is refused, and so is
        a section already solved with a curvature. Zero curvature returns this section.
        """
        if not k_X and not k_Y:
            return self
        self._require_b("with_curvature")
        if self.curvature is not None:
            raise ValueError(
                f"with_curvature was already applied to this section (k_X, k_Y = {self.curvature[0]:g}, "
                f"{self.curvature[1]:g} 1/m); applying it again would add the correction twice. Apply the "
                "total curvature once to the uncorrected section")
        self._refuse_hygrothermal("with_curvature")
        self._refuse_damping("with_curvature")
        if self.initial_curvature is not None and (self.initial_curvature[0] or self.initial_curvature[1]):
            raise ValueError(
                "this section was solved with its curvature (initial_curvature k_X, k_Y = "
                f"{self.initial_curvature[0]:g}, {self.initial_curvature[1]:g} 1/m); "
                "with_curvature would count it twice")
        if self.axial_points is None:
            raise ValueError("curvature needs the section's axial_points (a section with area and inertias)")
        # engine (y, z) = (Y, X) and its curvatures about y, z are (-k_Y, -k_X)
        out = _convert(_convert(self, False)._curvature_engine(-float(k_Y), -float(k_X)), True)
        return dataclasses.replace(out, curvature=(float(k_X), float(k_Y)))

    def _curvature_engine(self, k_y: float, k_z: float) -> "SectionAnalysis":
        P = np.asarray(self.axial_points, dtype=np.float64)
        if self.source == "isotropic" and P.shape == (9, 3):
            P = _rectangle_5x5(P)
        y, z, wE = P.T
        g = 1.0 + z * k_y - y * k_z
        if np.any(g <= 0.0):
            raise ValueError(
                "the curvature puts the centre of curvature inside the section "
                "(fibre length 1 + Y k_X - X k_Y <= 0 at a section point)")
        a = np.stack([np.ones_like(y), z, -y])                 # rows eps_x, kappa_y, kappa_z
        dD = (a * (wE * (1.0 / g - 1.0))) @ a.T
        dD = 0.5 * (dD + dD.T)

        def add(K):
            if K is None:
                return None
            K = np.array(K, dtype=np.float64, copy=True)
            K[:3, :3] += dD
            return K

        C = add(self.classical_stiffness)
        # the tension centre moves with the axial-bending block (the shear centre does not:
        # the shear and torsion rows are unchanged); the same rule as ``from_matrices``
        Fc = np.linalg.inv(C)
        A = np.array([[-Fc[1, 2], Fc[1, 1]], [-Fc[2, 2], Fc[2, 1]]])
        yc, zc = np.linalg.solve(A, -Fc[1:3, 0])
        return dataclasses.replace(
            self,
            stiffness=add(self.stiffness),
            classical_stiffness=C,
            tension_centre=(float(yc), float(zc)),
            benscoter_stiffness=add(self.benscoter_stiffness),
            third_order_stiffness=add(self.third_order_stiffness),
            gbt_stiffness=add(self.gbt_stiffness),
            mode_basis=None if self.mode_basis is None else self.mode_basis.with_beam_stiffness_added(
                add(np.zeros((6, 6)))),
        )

    def with_taper(self, taper) -> "SectionAnalysis":
        """This section in a tapered beam: the Resal coupling of ``taper`` added.

        ``taper`` is a ``thin_walled.taper.SectionTaper``. Its 6 x 6 in B
        (``taper.matrix()``, coupling the axial and bending strains with the shear strains)
        goes into every stiffness that carries the shear strains: the 6 x 6 and the leading
        blocks of the Benscoter, third-order and GBT ones. The classical (shear-rigid) stiffness
        is unchanged: the coupling acts through the shear strains only. A section that already
        carries a taper coupling (``tapered``) is refused: a second call would add it again.
        An open thin-walled section with GBT matrices and no distortional modes warns: the change of its
        warping is left out (D6 GB-023).
        """
        dK = np.asarray(taper.matrix(), dtype=np.float64)
        if not np.any(dK):
            return self
        self._require_b("with_taper")
        if self.tapered:
            raise ValueError(
                "with_taper was already applied to this section (tapered); applying it again would add "
                "the coupling twice. Apply one taper to the uncorrected section")
        self._refuse_hygrothermal("with_taper")
        self._refuse_damping("with_taper")
        if self.taper_solved:
            raise ValueError("this section was solved on its tapered beam (taper_solved); with_taper would "
                             "count the taper twice")
        if self.gbt_ends is not None and not self.gbt_modes and self.gbt_ends[0].open_walls:
            from anisotropic_section_model.gbt_alignment import _warn_open_taper

            _warn_open_taper()
        if self.pretwist is not None and self.pretwist_rate is not None and self.taper_in_fixed_axes is None:
            _warn_taper_axes(3)

        def add(K):
            if K is None:
                return None
            K = np.array(K, dtype=np.float64, copy=True)
            K[:6, :6] += dK
            return K

        return dataclasses.replace(
            self,
            stiffness=add(self.stiffness),
            benscoter_stiffness=add(self.benscoter_stiffness),
            third_order_stiffness=add(self.third_order_stiffness),
            gbt_stiffness=add(self.gbt_stiffness),
            mode_basis=None if self.mode_basis is None else self.mode_basis.mapped(_D6.T, ENGINE_FRAME, force_map=_T6.T)
            .with_beam_stiffness_added(_T6.T @ dK @ _T6).mapped(_D6, B_FRAME, force_map=_T6),
            tapered=True,
            taper_parts=getattr(taper, "parts", None),
        )

    def _refuse_hygrothermal(self, what: str) -> None:
        if self.hygrothermal:
            raise NotImplementedError(
                f"{what} on a section that carries hygrothermal loads: the free beam strains would change "
                "with the coupling and are not derived yet; add the loads to a section without it")

    def _refuse_damping(self, what: str) -> None:
        if self.damping is not None:
            raise NotImplementedError(
                f"{what} on a section that carries a damping matrix: the coupling's loss part is not derived; "
                "solve the section with initial_curvature or taper_rates instead, which carries it exactly")

    def _require_b(self, what: str) -> None:
        if self.frame != B_FRAME:
            raise ValueError(f"{what} takes a section in frame B; this one is in frame {self.frame!r} "
                             f"(convert it back first)")

    def euler_bernoulli_D(self) -> npt.NDArray[np.float64]:
        """6 x 6 ``D`` for shear-rigid elements: ``classical_stiffness`` on rows ``CLASSICAL_INDEX``
        ``(2, 3, 4, 5)``, zero shear rows."""
        idx = CLASSICAL_INDEX if self.frame == B_FRAME else _ENGINE_CLASSICAL
        D = np.zeros((6, 6))
        D[np.ix_(idx, idx)] = self.classical_stiffness
        return D

    def principal_axes(self) -> Tuple[float, Tuple[float, float]]:
        """Principal angle and centroidal mass moments ``(I_1, I_2)`` of this section.

        The angle is from ``X`` toward ``Y``, in ``[-π/2, π/2)``, and ``I_1``, the larger
        moment, is about the axis at that angle, from the mass second moments about the mass
        centre.
        """
        from anisotropic_section_model.geometry_to_properties import principal_axes_from_mass

        if not self.mass:
            raise ValueError("this SectionAnalysis has no mass properties")
        return principal_axes_from_mass(self.mass)

    @property
    def principal_angle(self) -> float:
        return self.principal_axes()[0]

    @property
    def principal_moments(self) -> Tuple[float, float]:
        return self.principal_axes()[1]

    def _engine_mass(self) -> Dict[str, float]:
        if self.frame == B_FRAME:
            return _rename(dict(self.mass), _MASS_TO_B, False) or {}
        return dict(self.mass)

    def mass_matrix(self) -> npt.NDArray[np.float64]:
        """Rigid-section mass per length (6, 6) on ``axes.DISPLACEMENTS``
        ``[u_X, u_Y, u_Z, theta_X, theta_Y, theta_Z]``, about the origin.

        BeamDyn's form (``axes.mass_matrix``), with ``I_p`` on the twist::

            M[0,0] = M[1,1] = M[2,2] = m
            M[0,5] = -m Y_m,  M[1,5] = m X_m,  M[2,3] = m Y_m,  M[2,4] = -m X_m
            M[3,3] = I_XX,  M[4,4] = I_YY,  M[3,4] = -I_XY,  M[5,5] = I_p
        """
        mp = self._engine_mass()
        if not mp:
            raise ValueError("this SectionAnalysis has no mass properties")
        m = mp["m"]
        Sy, Sz = m * mp["z_m"], m * mp["y_m"]
        M = np.zeros((6, 6))
        M[0, 0] = M[1, 1] = M[2, 2] = m
        M[0, 4] = M[4, 0] = Sy
        M[0, 5] = M[5, 0] = -Sz
        M[1, 3] = M[3, 1] = -Sy
        M[2, 3] = M[3, 2] = Sz
        M[3, 3] = mp["I_p"]
        M[4, 4] = mp["I_yy"]
        M[5, 5] = mp["I_zz"]
        M[4, 5] = M[5, 4] = -mp["I_yz"]
        if self.frame == B_FRAME:
            return _D6 @ M @ _D6.T
        return M

    def mass_blocks(self) -> npt.NDArray[np.float64]:
        """The rigid-section mass per length split by displacement direction, ``J`` (3, 3, 6, 6)
        on ``axes.DISPLACEMENTS``, about the origin: ``J[k, l] = int rho P_k^T P_l dA`` with
        ``P_k`` (1, 6) the ``k`` component of the rigid motion's displacement at a point
        (``k, l`` over ``X, Y, Z`` in B). ``sum_k J[k, k] = mass_matrix()``.
        ``solid.section_dynamics.spin_softening`` and ``gyroscopic`` form the rotating
        frame's spin softening and Coriolis matrices from it for any rotor axis (R17)."""
        mp = self._engine_mass()
        if not mp:
            raise ValueError("this SectionAnalysis has no mass properties")
        m = mp["m"]
        my, mz = m * mp["y_m"], m * mp["z_m"]
        Iyy, Izz, Iyz = mp["I_yy"], mp["I_zz"], mp["I_yz"]   # int rho z^2, int rho y^2, int rho y z
        # engine rigid motion: u_x = u + z th_y - y th_z, u_y = v - z th_x, u_z = w + y th_x;
        # each component's row is a combination of the moments 1, y, z, so J_kl is
        # sum_ab P_k[a] P_l[b] int rho f_a f_b over the basis f = (1, y, z)
        P = np.zeros((3, 3, 6))                      # P[k, a, :]: coefficient of f_a in u_k
        P[0, 0, 0], P[0, 2, 4], P[0, 1, 5] = 1.0, 1.0, -1.0
        P[1, 0, 1], P[1, 2, 3] = 1.0, -1.0
        P[2, 0, 2], P[2, 1, 3] = 1.0, 1.0
        F = np.array([[m, my, mz], [my, Izz, Iyz], [mz, Iyz, Iyy]])   # int rho f_a f_b
        J = np.einsum("kai,ab,lbj->klij", P, F, P)
        if self.frame == B_FRAME:
            D3 = _D6[:3, :3]
            return np.einsum("ka,lb,ij,abjm,nm->klin", D3, D3, _D6, J, _D6)
        return J

    def stress_resultants(self, strain: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """``F = stiffness @ strain`` (``axes.STRAINS`` to ``axes.FORCES``)."""
        return self.stiffness @ np.asarray(strain, dtype=np.float64)


def _rigid_check(M: np.ndarray, rebuilt: np.ndarray, rtol: float, where: str) -> None:
    scale = max(float(np.abs(M).max()), 1e-300)
    if not np.allclose(M, M.T, rtol=0.0, atol=rtol * scale):
        raise ValueError("mass must be symmetric")
    if not np.allclose(M, rebuilt, rtol=0.0, atol=rtol * scale):
        raise ValueError(f"mass is not a rigid-section mass matrix in the {where} form "
                         f"(largest misfit {np.abs(M - rebuilt).max():.3g}); see SectionAnalysis.mass_matrix")


def _mass_from_engine(M: np.ndarray, rtol: float) -> Dict[str, float]:
    """``mass_properties`` from an engine 6 x 6 in the form of ``SectionAnalysis.mass_matrix``."""
    m = float(M[0, 0])
    if m <= 0:
        raise ValueError("mass per length must be positive")
    props = {"m": m, "y_m": float(-M[0, 5] / m), "z_m": float(M[0, 4] / m), "I_yy": float(M[4, 4]),
             "I_zz": float(M[5, 5]), "I_yz": float(-M[4, 5]), "I_p": float(M[3, 3])}
    _rigid_check(M, SectionAnalysis(np.eye(6), np.eye(4), mass=props, frame=ENGINE_FRAME).mass_matrix(), rtol, "engine")
    return props


def _mass_from_public(M: np.ndarray, rtol: float) -> Dict[str, float]:
    """``mass_properties`` from a public (B, BeamDyn-order) 6 x 6 about the origin (``axes.mass_matrix``)."""
    from anisotropic_section_model import axes

    M_public = M
    M = axes.to_swapped(M)
    m = float(M[0, 0])
    if m <= 0:
        raise ValueError("mass per length must be positive")
    props = {"m": m, "y_m": float(M[1, 5] / m), "z_m": float(-M[0, 5] / m), "I_yy": float(M[3, 3]),
             "I_zz": float(M[4, 4]), "I_yz": float(-M[3, 4]), "I_p": float(M[5, 5])}
    rebuilt = axes.mass_matrix(props)
    rebuilt[5, 5] = props["I_p"]
    _rigid_check(M_public, rebuilt, rtol, "public")
    return props
