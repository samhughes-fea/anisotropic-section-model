# anisotropic_section_model/thin_walled/gbt_taper.py
"""GBT stiffness of a thin-walled section that changes shape along the beam.

``CrossSectionModes.stiffness`` is a prismatic section's: its walls are parallel to the
beam axis, so bending, shear and torsion do not load the distortional modes (beyond an
anisotropic wall's coupling). Where the section changes along the beam (a round root
turning into an aerofoil, a tapered box) they do. The walls' axial and shear flows run in
tilted walls, which pushes the walls sideways, and the section distorts over a long
length. ``TaperedCrossSectionModes`` adds that, to first order in the walls' tilt, on
the strains of ``CrossSectionModes.stiffness``, so a beam element that carries the modes
takes it unchanged (theory: ``docs/r/R5_gbt.md`` section 3.12).

A wall point moves in the section plane at the rate ``r' = rho n + tau t`` per metre of
beam (``n``, ``t`` the wall's normal and tangent), and the modes change with the section:
``d_k`` in the plane and ``u_k`` along the beam, at fixed material point. The wall strains
in the axes of the wall gain::

    eps_xx   += rho n . w  +  (r' . d_k + du_k/dx + Y_k) a_k'  +  (r' . dd_k/dx + dY_k/dx - tau g_k) a_k
    gamma_xs += g_k a_k,      g_k = r' . dd_k/ds + t . dd_k/dx + dY_k/ds

with ``w`` the in-plane part of the beam strains' field ``(gamma_xy - z phi, gamma_xz + y
phi)``. The warping of a uniform beam and of what lags behind it (``warping_lag``) change along the
beam too, and strain the walls by the rate of each (R5.19a). ``Y_k`` is the warping, linear in each frame element, that relieves the membrane
shear ``g_k``: a distorted tapered section would otherwise be held by its walls' membrane
shear stiffness. What it cannot relieve is one constant shear flow per closed cell, through
which a torque drives distortion. ``g_k`` is each frame element's mean, as the walls have
one warping rate per element (a varying ``g_k`` would lock them).

Each layer of a wall is such a surface too, which gives the walls their bending strains ``kappa_xx`` and
``kappa_xs`` (``_Change.tilt``) and puts ``g_k`` at the laminate's own plane (R5 section 3.18).

With ``junctions="faces"`` a wall ends short of the joint it hangs from. The tilt is then the rate of the
wall's own ends, and ``Y_k`` follows from the joint to the end over a rigid arm free of shear, plus the
slip of a buried end (R5 section 3.13). The stations share the middle one's joints: which walls carry on
and which feet have a node under them. A joint is left as it is at all five where one has no room for it.

The rates come from the section at four neighbouring stations, not from a tangent at one:
two on each side, ``step`` apart, with the same points and walls. For a beam element take
``step`` as half its length. The outer stations of one element are then the inner ones of
the next, and a kink of the blade's surface between two elements is carried by both.

The rates are those of one continuation of the modes along the element. Two elements therefore
have to share their amplitudes by that same continuation, at the station they share (``ends``,
``gbt_alignment``, R5 section 3.17).

Public API
----------
TaperedCrossSectionModes.
"""

from __future__ import annotations

import logging
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.gbt_alignment import MIN_MATCH, GBTFields, metric_turn
from anisotropic_section_model.thin_walled.cross_section_modes import _BEAM_ROWS, CrossSectionModes
from anisotropic_section_model.thin_walled.junctions import shared_joints, trimmed_walls
from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
from anisotropic_section_model.thin_walled.warping_lag import WarpingLag

__all__ = ["TaperedCrossSectionModes"]

log = logging.getLogger(__name__)

_Array = npt.NDArray[np.float64]
_GAUSS = np.polynomial.legendre.leggauss(3)


class _Station:
    """One station's modes on the frame DOFs, turned to continue the middle station's."""

    def __init__(self, modes: CrossSectionModes, X: _Array, Om: _Array, lag: WarpingLag, match: float = 1.0) -> None:
        self.modes, self.X, self.Om, self.lag, self.match = modes, X, Om, lag, match
        self._known: Dict[Tuple[int, float], Dict[str, _Array]] = {}

    def fields(self, element: int, xi: float) -> Dict[str, _Array]:
        """The modes' fields (m,) at ``xi`` on a frame element (``CrossSectionModes._fields``). Kept: a section asks for the same
        points many times over."""
        at = element, xi
        if at not in self._known:
            e = self.modes._elements[element]
            q = self.X[self.modes._element_dofs(e)]
            self._known[at] = {name: row @ q for name, row in self.modes._fields(e, xi).items()}
        return self._known[at]

    def in_plane(self, element: int, xi: float) -> _Array:
        """``d_k`` (2, m) at ``xi`` on a frame element."""
        e, f = self.modes._elements[element], self.fields(element, xi)
        return np.outer(e["t"], f["v"]) + np.outer(e["n"], f["w"])

    def along(self, element: int, xi: float) -> Tuple[_Array, _Array, _Array]:
        """``(d_k,xi (2, m), th_k, th_k,s)`` at ``xi`` on a frame element, ``d_k,xi`` per unit ``xi``."""
        e, f = self.modes._elements[element], self.fields(element, xi)
        v_s = self.modes._planes[e["wall"].laminate_id][0] * f["th_s"]
        return e["le"] * (np.outer(e["t"], v_s) + np.outer(e["n"], f["w_s"])), f["th"], f["th_s"]

    def warping(self, element: int, xi: float) -> _Array:
        """``u_k`` (m,) at ``xi`` on a frame element."""
        return self.fields(element, xi)["u"]

    def joint(self, element: int, side: int) -> _Array:
        """``d_k`` (2, m) of the joint that end ``side`` of a frame element hangs from."""
        first = 4 * self.modes._elements[element]["j" if side else "i"]
        return self.X[first:first + 2]


class _Change:
    """The modes' change along the beam at station ``at``, from its two neighbours ``distance`` apart."""

    def __init__(self, before: _Station, at: _Station, after: _Station, distance: float) -> None:
        self.before, self.at, self.after, self.distance = before, at, after, distance
        self._tilts: Dict[Tuple[int, float], Tuple[_Array, _Array, _Array, _Array]] = {}
        ends = TaperedCrossSectionModes._ends_of
        #: rates of the frame elements' two ends in the section plane (n_elements, 2, 2)
        self.rate = (ends(after.modes) - ends(before.modes)) / distance
        self.shear, self._warp, self.slip, self._plane = self._relief()

    def _between(self, k: int, xi: float, ends: _Array) -> _Array:
        """A relieving warping inside element ``k`` from that at its ends: linear at the laminate's own plane."""
        e6 = self.at.modes._planes[self.at.modes._elements[k]["wall"].laminate_id][1]
        out = (1.0 - xi) * ends[0] + xi * ends[1]
        if e6:
            out = out + e6 * (self.tilt(k, xi)[2] - (1.0 - xi) * self.tilt(k, 0.0)[2] - xi * self.tilt(k, 1.0)[2])
        return out

    def warping(self, k: int, xi: float) -> Tuple[_Array, _Array]:
        """``(Y, Psi)``: the relieving warping on the line and the slope of the normal, ``u_x = Y - n Psi`` per ``a_k'``."""
        return self._between(k, xi, self._warp[k]), self.tilt(k, xi)[2] + self.at.modes._elements[k]["n"] @ self._plane[1:]

    def tilt(self, k: int, xi: float) -> Tuple[_Array, _Array, _Array, _Array]:
        """What a mode of a changing section does to a wall per unit ``a_k``, each (m,), at ``xi`` on element ``k``:

        ``(gamma, kappa, psi, turn)`` with ``gamma`` the shear on the line before any warping, ``kappa`` the twist
        ``kappa_xs``, ``psi`` the slope of the wall's normal along the beam (``u_x = -n psi``) and ``turn`` the rate of
        ``th`` at a fixed ``xi``. A layer at height ``n`` moves by ``d - n th t`` and its line at the rate
        ``r - n omega t``, with ``omega`` the wall's turning; the strains of that surface, linear in ``n``, are these.
        Kept, as ``_Station.fields``.
        """
        if (k, xi) not in self._tilts:
            self._tilts[k, xi] = self._tilt(k, xi)
        return self._tilts[k, xi]

    def _tilt(self, k: int, xi: float) -> Tuple[_Array, _Array, _Array, _Array]:
        before, at, after, distance, rate = self.before, self.at, self.after, self.distance, self.rate
        e = at.modes._elements[k]
        t, nn, le = e["t"], e["n"], e["le"]
        r, r_s = (1.0 - xi) * rate[k, 0] + xi * rate[k, 1], (rate[k, 1] - rate[k, 0]) / le
        tau, omega = float(r @ t), float(r_s @ nn)
        (d_a, th_a, _), (d_b, th_b, _) = after.along(k, xi), before.along(k, xi)
        d_0, _, th_s = at.along(k, xi)
        v_s, w_s = t @ d_0 / le, nn @ d_0 / le
        dd = (after.in_plane(k, xi) - before.in_plane(k, xi)) / distance
        dd_s = (d_a - d_b) / (distance * le)
        w_ss = at.fields(k, xi)["w_ss"]
        turn = (th_a - th_b) / distance
        gamma = float(r @ nn) * w_s + t @ dd - tau * v_s
        psi = nn @ dd - tau * w_s
        psi_s = nn @ dd_s - float(r_s @ t) * w_s - tau * w_ss
        return gamma, -psi_s - turn + tau * th_s + omega * v_s, psi, turn

    def _relief(self) -> Tuple[_Array, _Array, _Array, _Array]:
        """``(g, Y, slip, plane)``: the mean shear of each frame element at its laminate's own plane
        (``free_planes``) per unit ``a_k`` (n_elements, m) after the warping that relieves it, that warping
        at the elements' ends (n_elements, 2, m), the slips of the walls' buried ends (n_slips, m), in the
        order of the analysis's, and the plane field ``[1, y, z]`` (3, m) that the warping has less of.

        An end that hangs off a joint by the arm ``v`` follows it without shear along the arm,
        ``Y_end = Y_joint - (r' . (d_end - d_joint) + v . dd/dx) + slip``."""
        before, at, after, distance, rate = self.before, self.at, self.after, self.distance, self.rate
        cm = at.modes
        m, n = at.X.shape[1], cm.n_nodes
        slips = {key: n + i for i, key in enumerate(cm.analysis._slip_dofs)}
        size = n + len(slips)
        joint_rate = (after.modes.node_xy - before.modes.node_xy) / distance
        # each element end's warping: rows on the unknowns (joints, then slips), and a given part
        rows = np.zeros((len(cm._elements), 2, size))
        given = np.zeros((len(cm._elements), 2, m))
        for k, e in enumerate(cm._elements):
            rows[k, 0, e["i"]] = rows[k, 1, e["j"]] = 1.0
        for k, side, v, key in TaperedCrossSectionModes._arms(cm):
            joint = cm._elements[k]["j" if side else "i"]
            xi = float(side)
            move = at.in_plane(k, xi) - at.joint(k, side)
            dd = 0.5 * (after.in_plane(k, xi) - before.in_plane(k, xi) + after.joint(k, side) - before.joint(k, side))
            given[k, side] = -(0.5 * (rate[k, side] + joint_rate[joint]) @ move + v @ dd / distance)
            if key in slips:
                rows[k, side, slips[key]] = 1.0
        g = np.zeros((len(cm._elements), m))
        G, F = np.zeros((size, size)), np.zeros((size, m))
        slopes = np.zeros((len(cm._elements), len(_GAUSS[0]), m))
        for k, e in enumerate(cm._elements):
            le, e6 = e["le"], cm._planes[e["wall"].laminate_id][1]
            for i, (x, w) in enumerate(zip(*_GAUSS)):
                gamma, kappa, slopes[k, i], _ = self.tilt(k, 0.5 * (1.0 + x))
                g[k] += 0.5 * w * (gamma + e6 * kappa)
            g[k] += (given[k, 1] - given[k, 0]) / le
            K = cm._laws[e["wall"].laminate_id]
            b = (rows[k, 1] - rows[k, 0]) / le
            G += K[1, 1] * le * np.outer(b, b)
            F -= K[1, 1] * le * np.outer(b, g[k])
        for (wall_id, end), i in slips.items():
            G[i, i] += float(cm.analysis._ends[wall_id][end].shear)
        Y = np.linalg.lstsq(G, F, rcond=1e-12)[0]
        # the beam strains carry the plane part, of the laminates and not of their lines alone
        RR, RY = np.zeros((3, 3)), np.zeros((3, m))
        for k, e in enumerate(cm._elements):
            law = cm._laws[e["wall"].laminate_id][np.ix_([0, 2], [0, 2])]
            for i, (x, w) in enumerate(zip(*_GAUSS)):
                xi = 0.5 * (1.0 + x)
                own = np.vstack([self._between(k, xi, rows[k] @ Y + given[k]), -slopes[k, i]])
                rigid = np.array([[1.0, *(e["a"] + xi * e["le"] * e["t"])], [0.0, *e["n"]]])
                RR += 0.5 * w * e["le"] * rigid.T @ law @ rigid
                RY += 0.5 * w * e["le"] * rigid.T @ law @ own
        plane = np.linalg.solve(RR, RY)
        R = np.zeros((size, 3))
        R[:n] = np.column_stack([np.ones(n), cm.node_xy])
        Y -= R @ plane
        ends = rows @ Y + given
        for k, e in enumerate(cm._elements):
            g[k] += (rows[k, 1] - rows[k, 0]) @ Y / e["le"]
        return g, ends, Y[n:], plane


class TaperedCrossSectionModes:
    """GBT stiffness of the middle one of five stations along a tapered beam.

    Parameters
    ----------
    stations : sequence
        Five ``CrossSectionModes``: the section at ``x - 2 step``, ``x - step``, ``x``, ``x + step`` and ``x + 2 step``,
        in one fixed pair of section axes (a section that moves sideways or turns along the
        beam does so in its points). All have the same points, walls and ``n_sub``, each point
        being the same material point; the laminates may differ. At a beam's end repeat the
        end station.
    step : float
        Distance between neighbouring stations.

    Raises
    ------
    ValueError
        Not five stations, a step that is not positive, or stations whose walls differ.
    """

    def __init__(self, stations: Sequence[CrossSectionModes], step: float) -> None:
        if len(stations) != 5:
            raise ValueError(f"need five stations (two either side of the section), got {len(stations)}")
        if not step > 0.0:
            raise ValueError("step must be positive")
        self.step = float(step)
        walls = self._topology(stations[2])
        for s in stations:
            if self._topology(s) != walls:
                raise ValueError("the five stations must have the same points, walls, n_sub and junctions")
        self.stations: Tuple[CrossSectionModes, ...] = self._joined(stations)
        #: the middle station; with ``junctions="faces"`` it may leave joints as they are for which
        #: only a neighbour has no room
        self.modes = self.stations[2]
        self._turned: Dict[Tuple[int, int], List[_Station]] = {}

    @staticmethod
    def _topology(modes: CrossSectionModes):
        sec = modes.section
        return (tuple(sorted(sec.points)), tuple((w.wall_id, w.start, w.end) for w in sec.walls), modes.n_sub,
                modes.analysis.junctions)

    @staticmethod
    def _joined(stations: Sequence[CrossSectionModes]) -> Tuple[CrossSectionModes, ...]:
        """The stations with one set of joints (``junctions="faces"``): of the middle one's kind, and left as
        they are in all five where one of them has no room (``junctions.shared_joints``)."""
        if stations[2].analysis.junctions == "points":
            return tuple(stations)

        def joints_of(a: ThinWalledSectionAnalysis):
            kinds = [(w.wall_id, [(end.host, end.shear is None, end.corner) for end in a._ends[w.wall_id]])
                     for w in a.section.walls]
            return kinds, a._stands, a._foot_nodes

        def rebuilt(station: CrossSectionModes, other: Optional[ThinWalledSectionAnalysis]) -> CrossSectionModes:
            an = station.analysis._joined_as(joints, other)
            if other is None and an._ends == station.analysis._ends and in_place(station.analysis):
                return station
            if other is not None and set(an._slip_dofs) != set(other._slip_dofs):
                raise ValueError("a wall meets another at a joint of one station and runs along it at the next: the "
                                 "stations are too far apart, or take junctions=\"points\"")
            return CrossSectionModes(an, wall_theory=station.wall_theory, shear_model=station._shear_model)

        def in_place(a: ThinWalledSectionAnalysis) -> bool:
            """Whether the pieces of its walls already lie where the shared joints put them."""
            points = trimmed_walls(a._drawn, a.laminates, joints).section.points
            return all(np.array_equal(p, a.section.points[pid]) for pid, p in points.items())

        joints = shared_joints([(s.analysis._drawn, s.analysis.laminates) for s in stations], 2)
        middle = rebuilt(stations[2], None)
        mid = middle.analysis
        return tuple(middle if s is stations[2]
                     else s if joints_of(s.analysis) == joints_of(mid) and in_place(s.analysis) else rebuilt(s, mid)
                     for s in stations)

    # ------------------------------------------------------------------ #
    # The neighbours' modes, and the rates
    # ------------------------------------------------------------------ #
    def _aligned(self, n_modes: int, n_shear: int) -> List[_Station]:
        """The five stations with their fields turned to continue the middle one's
        (``gbt_alignment.metric_turn``, on the walls' in-plane motion). The turn re-scales too: a mode is
        scaled to a unit largest displacement at each station, and the modes of a pair with nearly
        one eigenvalue come out at any angle and in other sizes there."""
        if (n_modes, n_shear) in self._turned:
            return self._turned[n_modes, n_shear]
        mid = self.modes
        X0, Om0 = mid._check(n_modes), mid._check_warping(n_shear)
        D0 = mid._motion_map @ X0
        out = []
        for s in self.stations:
            if s is mid:
                out.append(_Station(s, X0, Om0, s._warping_lag))
                continue
            X, match = s._check(n_modes), 1.0
            D = s._motion_map @ X
            A, match = metric_turn(D0.T, D.T)
            X = X @ A.T
            # the section forces' own warping continues by itself: the same forces at every station
            lag = WarpingLag(s.analysis, like=mid._warping_lag)
            Om = lag.modes
            if n_shear:
                own = Om0[:, Om.shape[1]:]
                if s.n_shear_modes >= n_shear:
                    lagging = s._warping_lag.shear_lag_modes[0][:, :n_shear]
                    A, cos = metric_turn(own.T, lagging.T)
                    own, match = lagging @ A.T, min(match, cos)
                Om = np.hstack([Om, own])
            out.append(_Station(s, X, Om, lag, match))
        worst = min(s.match for s in out)
        if worst < MIN_MATCH:
            log.warning("the GBT modes of a tapered section's stations do not continue each other (match %.2f): "
                        "shorten the element or change the number of modes", worst)
        self._turned[n_modes, n_shear] = out
        return out

    def ends(self, n_modes: int, n_shear: int = 0) -> Tuple[GBTFields, GBTFields]:
        """The fields at ``x - step`` and ``x + step``, the ends of a beam element of length ``2 step``, as the
        stiffness continues them there. ``gbt_alignment.align_gbt_pair`` joins two elements by
        them: at the station they share both hold the same modes."""
        at = self._aligned(n_modes, n_shear)
        first, second = (s.modes._alignment_fields(s.X, s.Om, s.match, s.lag) for s in (at[1], at[3]))
        return first, second

    @staticmethod
    def _ends_of(modes: CrossSectionModes) -> _Array:
        """Positions (n_elements, 2, 2) of the frame elements' two ends. With ``junctions="faces"``
        the end of a wall is not the joint it hangs from (``CrossSectionModes._build_frame``)."""
        return np.array([[e["a"], e["a"] + e["le"] * e["t"]] for e in modes._elements])

    @staticmethod
    def _arms(modes: CrossSectionModes) -> List[Tuple[int, int, _Array, Tuple[int, int]]]:
        """``(element, side, arm, (wall id, end))`` of the frame element ends that hang off a joint."""
        out = []
        for w in modes.section.walls:
            els = modes._wall_elements[w.wall_id]
            for end in (0, 1):
                v = modes.analysis._arm(w, end)
                if np.any(v) or (w.wall_id, end) in modes.analysis._slip_dofs:
                    out.append((els[-end], end, v, (w.wall_id, end)))
        return out

    # ------------------------------------------------------------------ #
    # Stiffness
    # ------------------------------------------------------------------ #
    def stiffness(self, n_modes: int, n_shear: int = 0) -> _Array:
        """Right-handed GBT stiffness of the tapered station, in the order of ``CrossSectionModes.stiffness``.

        The leading 6 x 6 block carries the beam strains' own taper coupling
        (``beam_coupling``): do not add a ``SectionTaper`` to it.
        """
        cm, d = self.modes, 2.0 * self.step
        first, before, at, after, last = self._aligned(n_modes, n_shear)
        X, Om = at.X, at.Om
        m, p = X.shape[1], Om.shape[1]
        n = 6 + 2 * p + 3 * m
        o_a = 6 + 2 * p
        change = _Change(before, at, after, d)
        ahead, behind = _Change(at, after, last, d), _Change(first, before, at, d)
        rate = change.rate
        lag = at.lag
        # what the amplitudes and the beam strains do: section force F, lag d and its growth g
        b, growth = lag.beam_amplitudes(p)
        F, lags, grows = np.zeros((6, n)), np.zeros((p, n)), np.zeros((p, n))
        F[:, :6] = lag.stiffness
        lags[:, :6], lags[:, 6 + p:o_a] = -b, np.eye(p)
        grows[:, :6], grows[:, 6:6 + p] = -growth, np.eye(p)
        answer = lag.lag_shear @ Om @ lags + lag.lag_growth @ Om @ grows
        kin = lag.solution["P0"] @ F + answer                       # the section's own strains
        average = (after.lag.uniform_average - before.lag.uniform_average) / d @ F
        turned = lag.answer @ ((after.lag.average @ after.Om - before.lag.average @ before.Om) / d @ lags
                               + (after.lag.rest - before.lag.rest) / d @ answer[3:])
        # both with the warping that keeps the walls' layers and the arms of their ends free of shear
        moved = turned - average
        index = {id(e): k for k, e in enumerate(cm._elements)}
        K = np.zeros((n, n))
        points = zip(cm.analysis._gauss_points, before.modes.analysis._gauss_points, after.modes.analysis._gauss_points)
        for g, g_before, g_after in points:
            H, _ = cm._strain_map(g, X, Om)
            e, xi = cm._locate(g.wall_id, g.position)
            k = index[id(e)]
            r = (1.0 - xi) * rate[k, 0] + xi * rate[k, 1]
            tau, nn = float(r @ e["t"]), e["n"]
            y, z = g.position
            # the walls' tilt, and the change of the warping along them (a point slides by tau)
            here, less, more = lag.along(g), before.lag.along(g_before), after.lag.along(g_after)
            H[0] += float(r @ nn) * np.array([nn[0], nn[1], nn[1] * y - nn[0] * z]) @ kin[3:]
            H[0] += ((more[0] - less[0]) / d - tau * here[3]) @ F + ((more[1] - less[1]) / d - tau * here[4]) @ answer[3:]
            H[0] += (g_after.Nx_local[0] @ after.Om[g.dofs] - g_before.Nx_local[0] @ before.Om[g.dofs]) / d @ lags
            H[0] -= tau * (g.B_local[1] @ Om[g.dofs]) @ lags
            H[2] += ((more[2] - less[2]) / d - tau * here[2 + 3]) @ F
            H[_BEAM_ROWS] += lag.answer_strains(g) @ moved
            # the modes: strains of the wall's line, and of the layers beside it (R5 section 3.12)
            omega = float((rate[k, 1] - rate[k, 0]) @ e["n"]) / e["le"]
            _, twist, _, turn_k = change.tilt(k, xi)
            Y, slope = change.warping(k, xi)
            (Y_a, slope_a), (Y_b, slope_b) = ahead.warping(k, xi), behind.warping(k, xi)
            shear = change.shear[k] - cm._planes[e["wall"].laminate_id][1] * twist
            in_plane, theta = at.in_plane(k, xi), at.along(k, xi)[1]
            dd = (after.in_plane(k, xi) - before.in_plane(k, xi)) / d
            du = (after.warping(k, xi) - before.warping(k, xi)) / d
            dw = (after.modes._elements[k]["n"] @ after.in_plane(k, xi) - before.modes._elements[k]["n"] @ before.in_plane(k, xi)) / d
            own, own_twist = H[1, o_a + m:o_a + 2 * m].copy(), H[4, o_a + m:o_a + 2 * m].copy()
            H[0, o_a + m:o_a + 2 * m] += r @ in_plane + du + Y - tau * own
            H[2, o_a + m:o_a + 2 * m] += -(dw + slope + tau * theta + omega * (e["t"] @ in_plane)) + omega * own - tau * own_twist
            H[0, o_a + 2 * m:] += r @ dd + (Y_a - Y_b) / d - tau * shear
            H[2, o_a + 2 * m:] -= ((slope_a - slope_b) / d + tau * turn_k + float(r @ e["n"]) * omega * theta + omega * (e["t"] @ dd)
                                   - omega * shear + tau * twist)
            H[1, o_a + 2 * m:] += shear
            H[4, o_a + 2 * m:] += twist
            lid = e["wall"].laminate_id
            K += g.weight * H.T @ cm._laws[lid] @ H
            if cm._shear[lid] > 0.0:
                gam = cm._fields(e, xi)["gam"] @ X[cm._element_dofs(e)]
                K[o_a + 2 * m:, o_a + 2 * m:] += g.weight * cm._shear[lid] * np.outer(gam, gam)
        slips = dict(zip(cm.analysis._slip_dofs.values(), change.slip))
        for g in cm.analysis._foot_points:                          # the buried ends that slip
            row = np.zeros(n)
            row[:o_a] = lag.end_slip(g, Om)
            row -= g.B_local[1] @ lag.shears[g.dofs] @ moved[3:]
            for j, dof in enumerate(g.dofs):
                if dof in slips:
                    row[o_a + 2 * m:] += g.B_local[1, j] * slips[dof]
            K += g.weight * g.K[1, 1] * np.outer(row, row)
        for g in cm.analysis._contact_points:                       # skins that touch
            row = lag.answer_strains(g)[1] @ moved
            row[:o_a] += lag.wall_strains(g, Om)[1]
            K += g.weight * g.K[1, 1] * np.outer(row, row)
        return 0.5 * (K + K.T)

    def _link_rates(self) -> Dict[int, List[Tuple[int, _Array, _Array]]]:
        """Per frame element with an end that hangs off a joint: ``(local warping node, link, its rate
        along the beam)``, where ``link`` (6,) is the end's warping per beam strain that keeps the arm
        free of shear, ``-(v . (gamma_xy, gamma_xz) + (r x v) phi)`` (``ThinWalledSectionAnalysis._point``)."""
        def links(modes: CrossSectionModes) -> Dict[Tuple[int, int], _Array]:
            """By ``(wall id, end)``, those without an arm too: an arm may vanish at one station and not at the next."""
            at, found = self._ends_of(modes), {}
            for w in modes.section.walls:
                for end in (0, 1):
                    v = modes.analysis._arm(w, end)
                    r = at[modes._wall_elements[w.wall_id][-end], end]
                    found[w.wall_id, end] = -np.array([0.0, 0.0, 0.0, v[0], v[1], r @ [v[1], -v[0]]])
            return found

        before, here, after = (links(self.stations[k]) for k in (1, 2, 3))
        out: Dict[int, List[Tuple[int, _Array, _Array]]] = {}
        for (wall_id, end), link in here.items():
            rate = (after[wall_id, end] - before[wall_id, end]) / (2.0 * self.step)
            if np.any(link) or np.any(rate):
                out.setdefault(self.modes._wall_elements[wall_id][-end], []).append((3 * end, link, rate))
        return out

    @staticmethod
    def _beam_row(e, g, r, links) -> _Array:
        """The axial strain ``rho n . w`` per beam strain ``[eps_x, kappa_y, kappa_z, gamma_xy, gamma_xz,
        phi]``, and that of the hanging ends' warping (``_link_rates``) as it changes along the beam."""
        n = e["n"]
        y, z = g.position
        row = float(r @ n) * np.array([0.0, 0.0, 0.0, n[0], n[1], n[1] * y - n[0] * z])
        for j, link, rate in links:
            row = row + g.Nx_local[0, j] * rate - float(r @ e["t"]) * g.B_local[1, j] * link
        return row

    def beam_coupling(self) -> _Array:
        """The taper's share (6, 6) of the beam strains' plane-section stiffness, right-handed.

        The Resal coupling of the walls' tilt out of their own plane. A wall whose points only
        slide along it has the same surface, so it adds nothing here; ``taper.section_taper``
        counts that wall's fibres as inclined.
        """
        cm = self.modes
        rate = (self._ends_of(self.stations[3]) - self._ends_of(self.stations[1])) / (2.0 * self.step)
        links = self._link_rates()
        index = {id(e): k for k, e in enumerate(cm._elements)}
        K = np.zeros((6, 6))
        rows = [0, 1, 2, 4]
        for g in cm.analysis._gauss_points:
            e, xi = cm._locate(g.wall_id, g.position)
            k = index[id(e)]
            row = self._beam_row(e, g, (1.0 - xi) * rate[k, 0] + xi * rate[k, 1], links.get(k, ()))
            law = cm._laws[e["wall"].laminate_id]
            KZ = law[0][rows] @ g.Z
            K += g.weight * (np.outer(row, KZ) + np.outer(KZ, row) + law[0, 0] * np.outer(row, row))
        return 0.5 * (K + K.T)
