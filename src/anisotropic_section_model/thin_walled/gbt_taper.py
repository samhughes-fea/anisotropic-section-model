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
                +  (dOmega_j/dx - tau dOmega_j/ds) b_j
    gamma_xs += g_k a_k,      g_k = r' . dd_k/ds + t . dd_k/dx + dY_k/ds

with ``w`` the in-plane part of the beam strains' field ``(gamma_xy - z phi, gamma_xz + y
phi)``. ``Y_k`` is the warping, linear in each frame element, that relieves the membrane
shear ``g_k``: a distorted tapered section would otherwise be held by its walls' membrane
shear stiffness. What it cannot relieve is one constant shear flow per closed cell, through
which a torque drives distortion. ``g_k`` is each frame element's mean, as the walls have
one warping rate per element (a varying ``g_k`` would lock them).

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
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.junctions import shared_joints, trimmed_walls
from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
from anisotropic_section_model.thin_walled.taper import SectionTaper, _tapered, section_taper

__all__ = ["TaperedCrossSectionModes"]

log = logging.getLogger(__name__)

_Array = npt.NDArray[np.float64]
_GAUSS = np.polynomial.legendre.leggauss(3)


class _Station:
    """One station's modes on the frame DOFs, turned to continue the middle station's."""

    def __init__(self, modes: CrossSectionModes, X: _Array, Om: _Array, match: float = 1.0) -> None:
        self.modes, self.X, self.Om, self.match = modes, X, Om, match

    def in_plane(self, element: int, xi: float) -> _Array:
        """``d_k`` (2, m) at ``xi`` on a frame element."""
        e = self.modes._elements[element]
        f = self.modes._fields(e, xi)
        q = self.X[self.modes._element_dofs(e)]
        return np.outer(e["t"], f["v"] @ q) + np.outer(e["n"], f["w"] @ q)

    def warping(self, element: int, xi: float) -> _Array:
        """``u_k`` (m,) at ``xi`` on a frame element."""
        e = self.modes._elements[element]
        return self.modes._fields(e, xi)["u"] @ self.X[self.modes._element_dofs(e)]

    def joint(self, element: int, side: int) -> _Array:
        """``d_k`` (2, m) of the joint that end ``side`` of a frame element hangs from."""
        first = 4 * self.modes._elements[element]["j" if side else "i"]
        return self.X[first:first + 2]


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
                out.append(_Station(s, X0, Om0))
                continue
            X, match = s._check(n_modes), 1.0
            D = s._motion_map @ X
            A, match = metric_turn(D0.T, D.T)
            X = X @ A.T
            # a section may lose a Saint-Venant warping field (a circle has none in torsion): there
            # the field is held along the step
            Om = s._warping_basis[0][:, :s.n_sv_warping + min(n_shear, s.n_shear_modes)]
            if Om.shape == Om0.shape:
                A, cos = metric_turn(Om0.T, Om.T)
                Om, match = Om @ A.T, min(match, cos)
            else:
                Om = Om0
            out.append(_Station(s, X, Om, match))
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
        first, second = (s.modes.alignment_fields(s.X, s.Om, s.match) for s in (at[1], at[3]))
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

    def _relief(self, before: _Station, at: _Station, after: _Station, distance: float
                ) -> Tuple[_Array, _Array, _Array]:
        """``(g, Y, slip)``: the mean membrane shear of each frame element per unit ``a_k`` (n_elements, m)
        after the warping that relieves it, that warping at the elements' ends (n_elements, 2, m), and
        the slips of the walls' buried ends (n_slips, m), in the order of the analysis's.

        An end that hangs off a joint by the arm ``v`` follows it without shear along the arm,
        ``Y_end = Y_joint - (r' . (d_end - d_joint) + v . dd/dx) + slip``."""
        cm = at.modes
        m, n = at.X.shape[1], cm.n_nodes
        slips = {key: n + i for i, key in enumerate(cm.analysis._slip_dofs)}
        size = n + len(slips)
        rate = (self._ends_of(after.modes) - self._ends_of(before.modes)) / distance
        joint_rate = (after.modes.node_xy - before.modes.node_xy) / distance
        # each element end's warping: rows on the unknowns (joints, then slips), and a given part
        rows = np.zeros((len(cm._elements), 2, size))
        given = np.zeros((len(cm._elements), 2, m))
        for k, e in enumerate(cm._elements):
            rows[k, 0, e["i"]] = rows[k, 1, e["j"]] = 1.0
        for k, side, v, key in self._arms(cm):
            joint = cm._elements[k]["j" if side else "i"]
            xi = float(side)
            move = at.in_plane(k, xi) - at.joint(k, side)
            dd = 0.5 * (after.in_plane(k, xi) - before.in_plane(k, xi) + after.joint(k, side) - before.joint(k, side))
            given[k, side] = -(0.5 * (rate[k, side] + joint_rate[joint]) @ move + v @ dd / distance)
            if key in slips:
                rows[k, side, slips[key]] = 1.0
        g = np.zeros((len(cm._elements), m))
        G, A, F = np.zeros((size, size)), np.zeros((size, size)), np.zeros((size, m))
        for k, e in enumerate(cm._elements):
            q = at.X[cm._element_dofs(e)]
            le = e["le"]
            for x, w in zip(*_GAUSS):
                xi = 0.5 * (1.0 + x)
                r = (1.0 - xi) * rate[k, 0] + xi * rate[k, 1]
                dd = (after.in_plane(k, xi) - before.in_plane(k, xi)) / distance
                g[k] += 0.5 * w * ((r @ e["n"]) * (cm._fields(e, xi)["w_s"] @ q) + e["t"] @ dd)
            g[k] += (given[k, 1] - given[k, 0]) / le
            K = cm._laws[e["wall"].laminate_id]
            b = (rows[k, 1] - rows[k, 0]) / le
            G += K[1, 1] * le * np.outer(b, b)
            F -= K[1, 1] * le * np.outer(b, g[k])
            A += K[0, 0] * le / 6.0 * rows[k].T @ np.array([[2.0, 1.0], [1.0, 2.0]]) @ rows[k]
        for (wall_id, end), i in slips.items():
            G[i, i] += float(cm.analysis._ends[wall_id][end].shear)
        Y = np.linalg.lstsq(G, F, rcond=1e-12)[0]
        # the beam strains carry the plane part
        R = np.zeros((size, 3))
        R[:n] = np.column_stack([np.ones(n), cm.node_xy])
        Y -= R @ np.linalg.solve(R.T @ A @ R, R.T @ A @ Y)
        ends = rows @ Y + given
        for k, e in enumerate(cm._elements):
            g[k] += (rows[k, 1] - rows[k, 0]) @ Y / e["le"]
        return g, ends, Y[n:]

    # ------------------------------------------------------------------ #
    # Stiffness
    # ------------------------------------------------------------------ #
    def stiffness(self, n_modes: int, n_shear: int = 0) -> _Array:
        """Right-handed GBT stiffness of the tapered station, in the order of ``CrossSectionModes.stiffness``.

        The leading 6 x 6 block carries the beam strains' own taper coupling
        (``beam_coupling``), and with it a uniform axial force or bending moment twists the section as the
        walls' own solution says (D6 GB-030): do not add a ``SectionTaper`` to it. Ply angles are measured from the beam
        axis in the plane of each wall, by ``section_taper`` from the lines that the section points follow.
        """
        cm, d = self.modes, 2.0 * self.step
        first, before, at, after, last = self._aligned(n_modes, n_shear)
        X, Om = at.X, at.Om
        m, p = X.shape[1], Om.shape[1]
        n = 6 + 2 * p + 3 * m
        o_a = 6 + 2 * p
        g_k, Y, slip = self._relief(before, at, after, d)
        dY = (self._relief(at, after, last, d)[1] - self._relief(first, before, at, d)[1]) / d
        rate = (self._ends_of(after.modes) - self._ends_of(before.modes)) / d
        dOm = (after.Om - before.Om) / d
        # the twist rate that the warping amplitudes stand for changes with the warping modes too
        d_twist = (after.modes._twist_carried[0] @ after.Om - before.modes._twist_carried[0] @ before.Om) / d
        turn = cm._twist_carried[1]
        links = self._link_rates()
        index = {id(e): k for k, e in enumerate(cm._elements)}
        K, first_order = np.zeros((n, n)), np.zeros((n, n))
        for g in cm.analysis._gauss_points:
            H, _ = cm._strain_map(g, X, Om)
            straight = H.copy()
            e, xi = cm._locate(g.wall_id, g.position)
            k = index[id(e)]
            r = (1.0 - xi) * rate[k, 0] + xi * rate[k, 1]
            tau = float(r @ e["t"])
            H[0, :6] += self._beam_row(e, g, r, links.get(k, ()))
            H[0, 6 + p:o_a] += g.Nx_local[0] @ dOm[g.dofs] - tau * H[1, 6 + p:o_a]
            H[2, 6 + p:o_a] += (g.Y[2, 3:6] @ turn) * d_twist
            du = (after.warping(k, xi) - before.warping(k, xi)) / d
            H[0, o_a + m:o_a + 2 * m] += r @ at.in_plane(k, xi) + du + (1.0 - xi) * Y[k, 0] + xi * Y[k, 1]
            dd = (after.in_plane(k, xi) - before.in_plane(k, xi)) / d
            H[0, o_a + 2 * m:] += r @ dd + (1.0 - xi) * dY[k, 0] + xi * dY[k, 1] - tau * g_k[k]
            H[1, o_a + 2 * m:] += g_k[k]
            lid = e["wall"].laminate_id
            K += g.weight * H.T @ cm._laws[lid] @ H
            change = g.weight * straight.T @ cm._laws[lid] @ (H - straight)
            first_order += change + change.T
            if cm._shear[lid] > 0.0:
                gam = cm._fields(e, xi)["gam"] @ X[cm._element_dofs(e)]
                K[o_a + 2 * m:, o_a + 2 * m:] += g.weight * cm._shear[lid] * np.outer(gam, gam)
        for ((wall_id, end), dof), s in zip(cm.analysis._slip_dofs.items(), slip):
            row = np.zeros(n)
            row[6 + p:o_a], row[o_a + 2 * m:] = Om[dof], s
            K += float(cm.analysis._ends[wall_id][end].shear) * np.outer(row, row)
        if self._still():
            return 0.5 * (K + K.T)
        # How far a uniform axial force or bending moment twists the section. These rows keep the section from contracting
        # sideways, and so miss a part where its width changes (D6 GB-030): it comes from the walls' own solve
        steady = np.r_[6 + p:o_a, o_a + 2 * m:n]
        K0 = cm.stiffness(n_modes, n_shear)
        Z = np.zeros((n, 6))
        Z[:6] = np.eye(6)
        Z[steady] = -np.linalg.solve(K0[np.ix_(steady, steady)], K0[steady, :6]) if len(steady) else 0.0
        F0 = np.linalg.inv(K0[:6] @ Z)
        # with the plies along the beam axis, as the rows above have them: a wall that slides along itself is the same wall
        F1 = _tapered(self.stations[1].analysis._drawn, self.stations[3].analysis._drawn, cm.analysis.laminates,
                      d).flexibility_change(plies_along_axis=True)
        missing = np.zeros((6, 6))
        missing[:3, 5] = F1[:3, 5] + (F0.T @ Z.T @ first_order @ Z @ F0)[:3, 5]
        # as a change of the beam strains, which leaves the stiffness positive: F' = (1 + X) F (1 + X)^T
        X = missing @ np.linalg.inv(F0)
        L = np.eye(n)
        L[:6, :6] = np.linalg.inv(np.eye(6) + X)
        K = L.T @ K @ L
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

        reach = np.eye(6)
        reach[3:, 3:] = self.modes._shear_reach      # the walls' shear strains per beam strain
        before, here, after = (links(self.stations[k]) for k in (1, 2, 3))
        out: Dict[int, List[Tuple[int, _Array, _Array]]] = {}
        for (wall_id, end), link in here.items():
            rate = (after[wall_id, end] - before[wall_id, end]) / (2.0 * self.step)
            if np.any(link) or np.any(rate):
                out.setdefault(self.modes._wall_elements[wall_id][-end], []).append((3 * end, link @ reach, rate @ reach))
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
        slide along it has the same surface, so it adds nothing here; ``SectionTaper.coupling``
        counts that wall's fibres as inclined.
        ``stiffness`` adds how far extension and bending twist the section where that leaves out a part of it.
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

    def section_taper(self) -> SectionTaper:
        """The taper coupling of the beam strains with no modes at all (``taper.section_taper``), of the stations either
        side on the middle one's laminates: for the section stiffnesses beside the GBT one."""
        if self._still():
            return SectionTaper.zero()
        return section_taper(self.stations[1].analysis._drawn, self.stations[3].analysis._drawn,
                             self.modes.analysis.laminates, 2.0 * self.step)

    def _still(self) -> bool:
        """Whether the walls keep their place from the station before to the one after."""
        before, after = (s.analysis._drawn.points for s in (self.stations[1], self.stations[3]))
        return all(np.array_equal(at, after[p]) for p, at in before.items())
