# anisotropic_section_model/thin_walled/stress_recovery.py
"""Wall and ply stresses of a thin-walled section from its beam solution.

Steps at a point ``s`` of a wall:

1. **Kept wall strains.** A beam theory gives the wall strains it carries:
   ``[eps_xx, gamma_xs, kappa_xx, kappa_xs]`` (Saint-Venant, Benscoter) or also
   ``kappa_ss`` (GBT), and their rates along the beam ``d/dx``.
2. **Mid-surface strains.** The released resultants are zero: ``N_ss = 0``, and
   ``kappa_ss = 0`` (``hoop="restrained"``) or ``M_ss = 0`` (``hoop="free"``).
   Solving the released rows of the wall law ``[N; M] = ABD [eps; kappa]`` gives
   all six ``[eps_xx, eps_ss, gamma_xs, kappa_xx, kappa_ss, kappa_xs]``. A section that
   deforms in its plane (``hoop="deformable"``) gives all six itself.
3. **Wall resultants** ``[N_xx, N_ss, N_xs, M_xx, M_ss, M_xs] = ABD e``.
4. **Ply stresses.** Through the thickness ``eps(n) = eps0 + n kappa``. Each ply
   has ``sigma = Q_bar eps`` in wall axes ``[sigma_xx, sigma_ss, tau_xs]`` and
   ``Q eps_ply`` in ply axes ``[sigma_11, sigma_22, tau_12]``.
5. **Interlaminar stresses** from 3D equilibrium integrated up from the bottom
   face (``n = -h/2``, traction free)::

       tau_xn(n) = -int (d sigma_xx/dx + d tau_xs/ds) dn
       tau_sn(n) = -int (d tau_xs/dx + d sigma_ss/ds) dn
       sigma_nn(n) = -int (d tau_xn/dx + d tau_sn/ds) dn

   The ``x`` rates come from the beam solution and the ``s`` rates from the wall
   strain field along the wall. On a straight wall these are exact for the
   in-plane stresses of each ply, which are linear in ``n``. With no surface
   load the values at the top face are the equilibrium residuals
   ``-(dN_xx/dx + dN_xs/ds)``, ``-(dN_xs/dx + dN_ss/ds)`` and
   ``-(dQ_x/dx + dQ_s/ds)``.

Public API
----------
FULL_WALL_STRAINS, mid_surface_strains, wall_resultants, through_thickness,
PlyPoint, WallPointStress, wall_point_stress, SaintVenantRecovery.

See Also
--------
docs/element_library/thin_walled_stress_recovery.md
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, List, Optional, Tuple

import numpy as np
import numpy.typing as npt
from numpy.polynomial import polynomial as P


from anisotropic_section_model.thin_walled.laminate import WallLaminate, ply_angle_rad, strain_rotation

#: mid-surface strains of a wall, order of ``WallLaminate.ABD``
FULL_WALL_STRAINS: Tuple[str, ...] = ("eps_xx", "eps_ss", "gamma_xs", "kappa_xx", "kappa_ss", "kappa_xs")
#: the five strains a beam theory can give, in their positions in ``FULL_WALL_STRAINS``
_KEPT = (0, 2, 3, 4, 5)

Array = npt.NDArray[np.float64]


def mid_surface_strains(
    laminate: WallLaminate, kept: npt.ArrayLike, hoop: str = "free",
    free_resultants: Optional[npt.ArrayLike] = None,
) -> Array:
    """All six mid-surface strains from the strains a beam theory carries.

    Parameters
    ----------
    laminate : WallLaminate
    kept : array (4,), (5,) or (6,)
        ``[eps_xx, gamma_xs, kappa_xx, kappa_xs]`` (beam theories) or
        ``[eps_xx, gamma_xs, kappa_xx, kappa_ss, kappa_xs]`` (GBT, which carries
        the hoop curvature itself), or all six of a deformable section, returned as they are.
    hoop : {"restrained", "free", "deformable"}
        With four kept strains: ``kappa_ss = 0`` or ``M_ss = 0``. Ignored with five or six.
    free_resultants : array (6,), optional
        The wall's free (hygrothermal) resultants ``h``: the wall law is then
        ``[N; M] = ABD e - h`` and the released resultants are still zero
        (``thin_walled.hygrothermal``).

    Returns
    -------
    ndarray (6,) in order ``FULL_WALL_STRAINS``; ``N_ss = 0`` holds for four and five kept strains.
    """
    k = np.asarray(kept, dtype=np.float64)
    if k.shape == (6,):
        return k.copy()
    e = np.zeros(6)
    if k.shape == (5,):
        e[list(_KEPT)] = k
        unknown = [1]
    elif k.shape == (4,):
        e[[0, 2, 3, 5]] = k
        if hoop == "restrained":
            unknown = [1]
        elif hoop == "free":
            unknown = [1, 4]
        else:
            raise ValueError(f"four kept strains need hoop 'restrained' or 'free', got {hoop!r}")
    else:
        raise ValueError(f"kept strains must have 4, 5 or 6 entries, got shape {k.shape}")
    K = laminate.ABD()
    known = [i for i in range(6) if i not in unknown]
    rhs = -K[np.ix_(unknown, known)] @ e[known]
    if free_resultants is not None:
        rhs = rhs + np.asarray(free_resultants, dtype=np.float64)[unknown]
    e[unknown] = np.linalg.solve(K[np.ix_(unknown, unknown)], rhs)
    return e


def wall_resultants(laminate: WallLaminate, strains6: npt.ArrayLike) -> Array:
    """``[N_xx, N_ss, N_xs, M_xx, M_ss, M_xs]`` for mid-surface strains (6,)."""
    return laminate.ABD() @ np.asarray(strains6, dtype=np.float64)


@dataclass(frozen=True)
class PlyPoint:
    """Stresses at one height ``n`` through a wall (``n = 0`` the mid-surface).

    Attributes
    ----------
    ply : int
        Ply index, from 0 at the bottom.
    n : float
    strain_wall, stress_wall : ndarray (3,)
        ``[eps_xx, eps_ss, gamma_xs]`` and ``[sigma_xx, sigma_ss, tau_xs]``.
    strain_ply, stress_ply : ndarray (3,)
        ``[eps_11, eps_22, gamma_12]`` and ``[sigma_11, sigma_22, tau_12]``.
    tau_xn, tau_sn, sigma_nn : float
        Interlaminar stresses in wall axes (zero when no rates were given).
    tau_13, tau_23 : float
        Transverse shear stresses in ply axes.
    free_strain_wall : ndarray (3,)
        Free (hygrothermal) strain ``[eps_xx, eps_ss, gamma_xs]`` of the ply at ``n``;
        zero without a load. The stresses are ``Q_bar (strain_wall - free_strain_wall)``.
    """

    ply: int
    n: float
    strain_wall: Array
    stress_wall: Array
    strain_ply: Array
    stress_ply: Array
    tau_xn: float = 0.0
    tau_sn: float = 0.0
    sigma_nn: float = 0.0
    tau_13: float = 0.0
    tau_23: float = 0.0
    free_strain_wall: Array = field(default_factory=lambda: np.zeros(3))


def _stress_polys(laminate: WallLaminate, e6: Array, free: Optional[List[Array]] = None,
                  q: int = 2) -> List[Array]:
    """Per ply: coefficients (3, q) of ``sigma_wall(n) = sum_i c_i n^i`` (zeros padded).

    ``free`` holds per ply the coefficients (3, q') of the free strain, ``q' <= q``,
    subtracted.
    """
    out = []
    for k, ply in enumerate(laminate.lcm_plies):
        Qb = np.array(ply.Q_bar, dtype=np.float64)
        c = np.zeros((3, q))
        c[:, 0], c[:, 1] = e6[:3], e6[3:]
        if free is not None:
            f = np.asarray(free[k], dtype=np.float64)
            c[:, :f.shape[1]] -= f
        out.append(Qb @ c)
    return out


def _cumulative(z: Array, polys: List[Array]) -> List[Array]:
    """Integrals ``F(n) = int_{z_0}^{n} f`` of a piecewise polynomial, per ply (coefficients)."""
    out = []
    acc = 0.0
    for k, c in enumerate(polys):
        I = P.polyint(c, lbnd=z[k])
        I[0] += acc
        out.append(I)
        acc = P.polyval(z[k + 1], I)
    return out


#: ``(tau_sn, sigma_nn, d tau_sn/ds)`` on the bottom and on the top face of a wall, ``None`` where it is not known
Faces = Tuple[Optional[Tuple[float, float, float]], Optional[Tuple[float, float, float]]]


def _from_faces(z: Array, faces: Faces, txn: List[Array], tsn: List[Array], inner: List[Array], snn: List[Array],
                sloped: Optional[Array]) -> Tuple[List[Array], List[Array], List[Array]]:
    """The interlaminar stresses, integrated from a bottom face without stress, moved to the stress on the ``faces``."""
    ways = []
    for face, at in zip(faces, (0, -1)):
        if face is None:
            continue
        tau, sigma, rate = face
        carried = np.zeros(2) if sloped is None or at == 0 else sloped       # by a top face that slopes along the beam
        dx, ds, slope = 0.0, tau, rate
        if at:
            dx = float(carried[0] - P.polyval(z[-1], txn[-1]))
            ds = float(tau + carried[1] - P.polyval(z[-1], tsn[-1]))
            slope = rate - float(P.polyval(z[-1], inner[-1]))                # d/ds of the shear that this adds at every height
        dn = [np.array([slope * z[0], -slope]) for _ in snn]
        up = sigma - (float(P.polyval(z[-1], snn[-1])) - slope * float(z[-1] - z[0]) if at else 0.0)
        ways.append(([P.polyadd(c, [dx]) for c in txn], [P.polyadd(c, [ds]) for c in tsn],
                     [P.polyadd(P.polyadd(c, d), [up]) for c, d in zip(snn, dn)]))
    return tuple([sum(c) / len(ways) for c in zip(*(w[i] for w in ways))] for i in range(3))  # type: ignore[return-value]


def through_thickness(
    laminate: WallLaminate,
    strains6: npt.ArrayLike,
    rate_x: Optional[npt.ArrayLike] = None,
    rate_s: Optional[npt.ArrayLike] = None,
    rate_xs: Optional[npt.ArrayLike] = None,
    rate_ss: Optional[npt.ArrayLike] = None,
    points_per_ply: int = 3,
    free: Optional[List[Array]] = None,
    free_rate_s: Optional[List[Array]] = None,
    free_rate_ss: Optional[List[Array]] = None,
    face_pressure: float = 0.0,
    ply_slopes: Optional[npt.ArrayLike] = None,
    sloped_strains: Optional[npt.ArrayLike] = None,
    faces: Optional[Faces] = None,
) -> List[PlyPoint]:
    """Ply stresses at ``points_per_ply`` heights per ply (bottom, ..., top of each ply).

    ``rate_x``, ``rate_s`` are ``d/dx`` and ``d/ds`` of the six mid-surface strains;
    ``rate_xs`` and ``rate_ss`` the mixed and second ``s`` rates (for ``sigma_nn``;
    ``d2/dx2`` is taken as zero). Without rates the interlaminar stresses are zero.
    ``free`` (per ply, coefficients (3, q) of the free strain in powers of ``n``,
    ``thin_walled.hygrothermal.ply_free_strain_polys``) and its ``s`` rates
    ``free_rate_s``, ``free_rate_ss`` add a hygrothermal load, constant along the beam.
    ``face_pressure`` is the pressure on the bottom face, where ``sigma_nn`` starts at minus its value.
    ``ply_slopes`` are the slopes along the beam of the ply surfaces (plies + 1,), bottom face first: a surface that slopes hands
    on ``tau_xn - sigma_xx slope`` and ``tau_sn - tau_xs slope`` from ply to ply, with the in-plane stresses
    of ``sloped_strains`` (default ``strains6``). ``sigma_nn`` leaves that out.
    ``faces`` replaces ``face_pressure`` by what is known of the stress on the bottom and on the top face, ``(tau_sn, sigma_nn, d tau_sn/ds)``
    or ``None`` each: the interlaminar stresses start at the face that is known, or are the mean of both ways.
    """
    if faces is not None and faces[0] is None and faces[1] is None:
        raise ValueError("faces needs the stress on one face at least")
    e = np.asarray(strains6, dtype=np.float64)
    z = laminate.interfaces
    zero = np.zeros(6)
    ex = zero if rate_x is None else np.asarray(rate_x, dtype=np.float64)
    es = zero if rate_s is None else np.asarray(rate_s, dtype=np.float64)
    exs = zero if rate_xs is None else np.asarray(rate_xs, dtype=np.float64)
    ess = zero if rate_ss is None else np.asarray(rate_ss, dtype=np.float64)

    q = max([2] + [np.asarray(c).shape[1] for f in (free, free_rate_s, free_rate_ss) if f is not None for c in f])
    sig = _stress_polys(laminate, e, free, q)
    sx, sxs = (_stress_polys(laminate, r, None, q) for r in (ex, exs))
    ss_ = _stress_polys(laminate, es, free_rate_s, q)
    sss = _stress_polys(laminate, ess, free_rate_ss, q)
    # f_x = d sigma_xx/dx + d tau_xs/ds ; f_s = d tau_xs/dx + d sigma_ss/ds
    fx = [sx[k][0] + ss_[k][2] for k in range(len(z) - 1)]
    fs = [sx[k][2] + ss_[k][1] for k in range(len(z) - 1)]
    txn = [-c for c in _cumulative(z, fx)]
    tsn = [-c for c in _cumulative(z, fs)]
    if ply_slopes is not None:
        loaded = sig if sloped_strains is None else _stress_polys(laminate, np.asarray(sloped_strains, dtype=np.float64))
        step, below = np.zeros(2), np.zeros(2)
        for k, slope in enumerate(np.asarray(ply_slopes, dtype=np.float64)[:-1]):
            step = step + slope * (P.polyval(z[k], loaded[k].T)[[0, 2]] - below)
            below = P.polyval(z[k + 1], loaded[k].T)[[0, 2]]
            txn[k][0] += step[0]
            tsn[k][0] += step[1]
    # d tau_xn/dx + d tau_sn/ds = -int (d2 tau_xs/dx ds) - int (d2 tau_xs/dx ds + d2 sigma_ss/ds2)
    g = [-(2.0 * sxs[k][2] + sss[k][1]) for k in range(len(z) - 1)]
    inner = _cumulative(z, g)
    snn = [-c for c in _cumulative(z, inner)]
    if faces is None:
        for c in snn:
            c[0] -= face_pressure
    else:
        txn, tsn, snn = _from_faces(z, faces, txn, tsn, inner, snn, None if ply_slopes is None else
                                    float(np.asarray(ply_slopes)[-1]) * P.polyval(z[-1], loaded[-1].T)[[0, 2]])

    out: List[PlyPoint] = []
    for k, ply in enumerate(laminate.lcm_plies):
        theta = ply_angle_rad(ply)
        T = strain_rotation(theta)
        Q = np.array(ply.Q, dtype=np.float64)
        c, s = np.cos(theta), np.sin(theta)
        for n in np.linspace(z[k], z[k + 1], max(points_per_ply, 2)):
            eps = e[:3] + n * e[3:]
            eps_p = T @ eps
            f = np.zeros(3) if free is None else P.polyval(n, np.asarray(free[k], dtype=np.float64).T)
            t_xn = float(P.polyval(n, txn[k]))
            t_sn = float(P.polyval(n, tsn[k]))
            out.append(PlyPoint(
                ply=k, n=float(n), strain_wall=eps, stress_wall=P.polyval(n, sig[k].T),
                strain_ply=eps_p, stress_ply=Q @ (eps_p - T @ f),
                tau_xn=t_xn, tau_sn=t_sn, sigma_nn=float(P.polyval(n, snn[k])),
                tau_13=c * t_xn + s * t_sn, tau_23=-s * t_xn + c * t_sn,
                free_strain_wall=f,
            ))
    return out


@dataclass(frozen=True)
class WallPointStress:
    """Recovered state at one point of a wall.

    Attributes
    ----------
    wall_id : int
    s : float
        Distance along the wall from its start point.
    position : ndarray (2,)
        ``(y, z)`` of the point.
    strains : ndarray (6,)
        Mid-surface strains, order ``FULL_WALL_STRAINS``.
    resultants : ndarray (6,)
        ``[N_xx, N_ss, N_xs, M_xx, M_ss, M_xs]``.
    transverse_shear : ndarray (2,)
        Kirchhoff wall shear forces ``Q_x = dM_xx/dx + dM_xs/ds``, ``Q_s = dM_xs/dx + dM_ss/ds``.
    plies : list of PlyPoint
    """

    wall_id: int
    s: float
    position: Array
    strains: Array
    resultants: Array
    transverse_shear: Array
    plies: List[PlyPoint]


#: callable ``s -> (kept strains, their x rate)`` along one wall
KeptField = Callable[[float], Tuple[Array, Array]]


def _s_stencil(s: float, lo: float, hi: float) -> Array:
    """Three points for ``d/ds`` and ``d2/ds2`` at ``s`` inside ``[lo, hi]``."""
    h = 1e-3 * (hi - lo)
    if s - h < lo:
        return np.array([s, s + h, s + 2 * h])
    if s + h > hi:
        return np.array([s - 2 * h, s - h, s])
    return np.array([s - h, s, s + h])


#: points of ``_field_rates`` in a wall element: exact for the element's polynomial strains (degree 5)
_FIT_POINTS = 0.5 * (1.0 - np.cos(np.pi * (np.arange(6) + 0.5) / 6))


#: a wall element shorter than these fractions of the wall's thickness has no second, and no first, rate of
#: its strains along it (``_field_rates``)
_NO_CURVE, _NO_SLOPE = 1e-3, 2e-5


def _field_rates(field: KeptField, s: float, lo: float, hi: float, h: float) -> Tuple[Array, Array, Array, Array, Array]:
    """``(v, v', v'', x, x')`` at ``s`` of a kept-strain field ``v`` and its ``x`` rate, ``' = d/ds``,
    in a wall of thickness ``h``.

    The field is a polynomial inside the wall element ``[lo, hi]``, so its rates are those of the
    polynomial through points spread over the whole element. A stencil a small fraction of the
    element wide divides the field's round-off by the square of that step, which on a wall far
    shorter than it is thick leaves nothing of ``sigma_nn``.

    The strains are differences of the section's movement over the element's length, so theirs is a
    round-off of about ``1e-16 size / span``. The rates divide it by the span once and twice more, and
    in a wall of some nanometres they are nothing else: a through-thickness stress far above the
    in-plane one. An element that short takes its strains as uniform (``_NO_SLOPE``), and a somewhat
    longer one as linear (``_NO_CURVE``), which leaves out a part of the through-thickness stresses of
    order ``h / size`` and ``(h / size)^2`` of the in-plane ones. The limits hold the round-off under 1e-3 of
    the in-plane stress for sections up to 1000 ``h`` wide.
    """
    span = hi - lo
    vals = [field(lo + p * span) for p in _FIT_POINTS]
    x0 = (s - lo) / span
    Ci = np.linalg.inv(np.vander(_FIT_POINTS - x0, len(_FIT_POINTS), increasing=True))
    c_v, c_x = (Ci[:3] @ np.array([np.asarray(v[k], dtype=np.float64) for v in vals]) for k in (0, 1))
    v, x = (np.asarray(q, dtype=np.float64) for q in field(s))
    if span < _NO_CURVE * h:
        c_v[2] = 0.0
    if span < _NO_SLOPE * h:
        c_v[1] = c_x[1] = 0.0
    return v, c_v[1] / span, 2.0 * c_v[2] / span**2, x, c_x[1] / span


def wall_point_stress(
    laminate: WallLaminate,
    field: KeptField,
    wall_id: int,
    s: float,
    position: npt.ArrayLike,
    element_span: Tuple[float, float],
    hoop: str = "free",
    points_per_ply: int = 3,
    state_field: Optional[Callable[[float], Any]] = None,
    pressure: float = 0.0,
    ply_slopes: Optional[npt.ArrayLike] = None,
    sloped_strains: Optional[npt.ArrayLike] = None,
    faces: Optional[Faces] = None,
) -> WallPointStress:
    """Recover the state at ``s`` from a kept-strain field along the wall.

    ``element_span`` is the interval of the wall element holding ``s`` (the field
    is a polynomial inside it); the ``s`` rates are those of that polynomial (``_field_rates``).
    ``state_field(s)`` is the wall's state along the wall (a ``HygrothermalState`` or a
    ``ThroughThicknessProfile``), if any: the
    resultants and ply stresses are then net of the free strains, and the kept
    strains from ``field`` must include those of the free beam. ``pressure`` is a pressure at ``s``
    along the wall's normal, whose strains ``field`` includes; it is taken to act on the face it pushes on.
    ``ply_slopes`` and ``sloped_strains`` are for a laminate that changes along the beam (``through_thickness``), and ``faces``, in place
    of ``pressure``, for a wall beside a foam fill (``PressureResponse.faces_at``).
    """
    from anisotropic_section_model.thin_walled.hygrothermal import ply_free_strain_polys, state_degree, wall_free_resultants

    pts = _s_stencil(s, *element_span)
    states = [None] * len(pts) if state_field is None else [state_field(si) for si in pts]
    hs = np.array([np.zeros(6) if st is None else wall_free_resultants(laminate, st) for st in states])
    # quadratic through the stencil: value, d/ds, d2/ds2 at s of the free resultants
    Ci = np.linalg.inv(np.vander(pts - s, 3, increasing=True))
    c_h = Ci @ hs
    # the six strains are linear in the kept strains and the free resultants, so are their rates
    v, vs, vss, x, xs = _field_rates(field, s, *element_span, laminate.thickness)
    e0 = mid_surface_strains(laminate, v, hoop, c_h[0])
    es = mid_surface_strains(laminate, vs, hoop, c_h[1])
    ess = mid_surface_strains(laminate, vss, hoop, 2.0 * c_h[2])
    ex0, exs = (mid_surface_strains(laminate, r, hoop, np.zeros(6)) for r in (x, xs))
    K = laminate.ABD()
    R, Rx, Rs = K @ e0 - c_h[0], K @ ex0, K @ es - c_h[1]
    if ply_slopes is not None:                                    # the resultants change with the laminate too
        z, dz = laminate.interfaces, np.asarray(ply_slopes, dtype=np.float64)
        loaded = _stress_polys(laminate, e0 if sloped_strains is None else np.asarray(sloped_strains, dtype=np.float64))
        for k, c in enumerate(loaded):
            for face, sign in ((k + 1, 1.0), (k, -1.0)):
                force = sign * dz[face] * P.polyval(z[face], c.T)
                Rx = Rx + np.concatenate([force, z[face] * force])
    Q = np.array([Rx[3] + Rs[5], Rx[5] + Rs[4]])
    free = free_s = free_ss = None
    if state_field is not None:
        deg = max(state_degree(st) for st in states)
        polys = [np.array(ply_free_strain_polys(laminate, st, deg)) for st in states]  # (3 points, plies, 3, q)
        c_f = np.tensordot(Ci, np.array(polys), axes=(1, 0))
        free, free_s, free_ss = list(c_f[0]), list(c_f[1]), list(2.0 * c_f[2])
    plies = through_thickness(laminate, e0, ex0, es, exs, ess, points_per_ply, free, free_s, free_ss,
                             max(float(pressure), 0.0), ply_slopes, sloped_strains, faces)
    return WallPointStress(int(wall_id), float(s), np.asarray(position, dtype=np.float64), e0, R, Q, plies)


class SaintVenantRecovery:
    """Wall and ply stresses of a ``ThinWalledSectionAnalysis`` under section forces.

    The section forces vary along the beam as with no distributed load
    (``M_y' = V_z``, ``M_z' = -V_y``), which sets the ``x`` rates.

    On a tapered beam give ``slopes``, ``{point id: (dy/dx, dz/dx)}`` (``wall_slopes``): the wall strains are then
    those of ``tapered_walls.TaperedWalls`` (R9 section 3.10), in axes along the lines that the section points
    follow. A superposed load's own strains stay the prismatic section's. Give ``ply_slopes`` (``thin_walled.ply_slopes``) as
    well where the laminates change along the beam.
    """

    def __init__(self, analysis, slopes=None, ply_slopes=None) -> None:
        self.analysis = analysis
        self._tapered = None
        if slopes is None and ply_slopes is not None:
            raise ValueError("ply_slopes need slopes, the section points' own (zero where they do not move)")
        if slopes is not None:
            from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls

            self._tapered = TaperedWalls(analysis, slopes, ply_slopes)

    def kept_field(self, wall_id: int, forces: npt.ArrayLike, hygrothermal=None, pressure=None) -> KeptField:
        """Wall strains (``law_strains_at``) and their ``x`` rates along a wall, plus those of the free beam
        of ``hygrothermal`` (a ``HygrothermalSectionResponse``) and of ``pressure`` (a ``PressureResponse``)
        if given."""
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        an = self.analysis
        if pressure is not None:
            rest = self.kept_field(wall_id, forces, hygrothermal)

            def with_pressure(s: float) -> Tuple[Array, Array]:
                e, ex = rest(s)
                return e + pressure.law_strains_at(wall_id, s), ex + pressure.law_strain_rates_at(wall_id, s)

            return with_pressure
        f = np.asarray(forces, dtype=np.float64)
        fx = T_RATE @ f
        if self._tapered is not None:
            tapered, ht = self._tapered, hygrothermal
            return lambda s: (tapered.law_strains_at(wall_id, s, f)
                              + (0.0 if ht is None else ht.law_strains_at(wall_id, s)),
                              tapered.law_strain_rates_at(wall_id, s, f))
        if hygrothermal is None:
            return lambda s: (an.law_strains_at(wall_id, s, f), an.law_strains_at(wall_id, s, fx))
        ht = hygrothermal
        return lambda s: (an.law_strains_at(wall_id, s, f) + ht.law_strains_at(wall_id, s),
                          an.law_strains_at(wall_id, s, fx))

    def element_span(self, wall_id: int, s: float) -> Tuple[float, float]:
        ends = self.analysis.element_ends(wall_id)
        k = int(np.clip(np.searchsorted(ends, s, side="right") - 1, 0, len(ends) - 2))
        return float(ends[k]), float(ends[k + 1])

    def at(self, wall_id: int, s: float, forces: npt.ArrayLike, points_per_ply: int = 3,
           hygrothermal=None, pressure=None) -> WallPointStress:
        """Recovered state at distance ``s`` along wall ``wall_id`` for section forces (6,).

        ``hygrothermal``, a ``HygrothermalSectionResponse`` of this analysis
        (``ThinWalledSectionAnalysis.hygrothermal``), adds a temperature and moisture
        load: the section forces are then the beam's, ``stiffness @ (psi - psi_T)``,
        and the stresses include the residual stresses of the free beam.
        ``pressure``, a ``PressureResponse`` of this analysis (``ThinWalledSectionAnalysis.pressure``), adds
        the strains of fluid pressure on the walls.
        """
        an = self.analysis
        w = an.section.wall(wall_id)
        lam = an.laminates[w.laminate_id]
        pos = an.point_at(wall_id, s).position
        state_field = None
        if hygrothermal is not None:
            if hygrothermal.analysis is not an:
                raise ValueError("hygrothermal is the response of another section analysis")
            sec = an.section
            a, _ = sec.endpoints(w)
            t = sec.tangent(w)
            ht = hygrothermal
            state_field = lambda si: ht.state_at(wall_id, a + si * t)  # noqa: E731
        if pressure is not None and pressure.analysis is not an:
            raise ValueError("pressure is the response of another section analysis")
        field, span = self.kept_field(wall_id, forces, hygrothermal), self.element_span(wall_id, s)
        if pressure is not None:                                  # its elements are finer beside foam: rates from those
            rest, (pressed, on) = field, pressure._field_about(wall_id, s)
            span = (max(span[0], on[0]), min(span[1], on[1]))

            def field(si: float) -> Tuple[Array, Array]:
                (e, ex), (p, px) = rest(si), pressed(si)
                return e + p, ex + px

        sloping = sloped = None
        if self._tapered is not None:
            sloping, sloped = self._tapered.ply_slopes_at(wall_id), self._tapered.law_strains_at(wall_id, s, forces)
        return wall_point_stress(lam, field, wall_id, s, pos,
                                 span, an.hoop, points_per_ply, state_field,
                                 ply_slopes=sloping, sloped_strains=sloped,
                                 faces=None if pressure is None else pressure.faces_at(wall_id, s))

    def along(self, wall_id: int, forces: npt.ArrayLike, n_points: int = 11,
              points_per_ply: int = 3, hygrothermal=None, pressure=None) -> List[WallPointStress]:
        """``at`` at ``n_points`` evenly spaced points along a wall's own material
        (``ThinWalledSectionAnalysis.wall_span``; both ends included)."""
        span = self.analysis.wall_span(wall_id)
        return [self.at(wall_id, s, forces, points_per_ply, hygrothermal, pressure)
                for s in np.linspace(span[0], span[1], n_points)]
