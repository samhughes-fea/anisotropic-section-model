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

The rates come from the section at four neighbouring stations, not from a tangent at one:
two on each side, ``step`` apart, with the same points and walls. For a beam element take
``step`` as half its length. The outer stations of one element are then the inner ones of
the next, and a kink of the blade's surface between two elements is carried by both.

Public API
----------
TaperedCrossSectionModes.
"""

from __future__ import annotations

from typing import List, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

__all__ = ["TaperedCrossSectionModes"]

_Array = npt.NDArray[np.float64]
_GAUSS = np.polynomial.legendre.leggauss(3)


class _Station:
    """One station's modes on the frame DOFs, turned to continue the middle station's."""

    def __init__(self, modes: CrossSectionModes, X: _Array, Om: _Array) -> None:
        self.modes, self.X, self.Om = modes, X, Om

    def in_plane(self, element: int, xi: float) -> _Array:
        """``d_k`` (2, m) at ``xi`` on a frame element."""
        e = self.modes._elements[element]
        f = self.modes._fields(e, xi)
        q = self.X[self.modes._element_dofs(e)]
        return np.outer(e["t"], f["v"] @ q) + np.outer(e["n"], f["w"] @ q)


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
        if any(getattr(s.analysis, "junctions", "points") != "points" for s in stations):
            raise NotImplementedError('GBT modes of a tapered section are not built for junctions="faces" yet: '
                                      "the faces the walls end at change along the beam with the layups")
        self.stations: Tuple[CrossSectionModes, ...] = tuple(stations)
        self.step = float(step)
        self.modes = self.stations[2]
        walls = self._topology(self.modes)
        for s in self.stations:
            if self._topology(s) != walls:
                raise ValueError("the five stations must have the same points, walls and n_sub")

    @staticmethod
    def _topology(modes: CrossSectionModes):
        sec = modes.section
        return (tuple(sorted(sec.points)), tuple((w.wall_id, w.start, w.end) for w in sec.walls), modes.n_sub)

    # ------------------------------------------------------------------ #
    # The neighbours' modes, and the rates
    # ------------------------------------------------------------------ #
    def _aligned(self, n_modes: int, n_shear: int) -> List[_Station]:
        mid = self.modes
        X0, Om0 = mid._check(n_modes), mid._check_warping(n_shear)
        in_plane = np.ones(mid.n_frame_dof)
        in_plane[2::4] = 0.0        # the rotations have other units; the corners' movement says enough
        in_plane[3::4] = 0.0
        out = []
        for s in self.stations:
            if s is mid:
                out.append(_Station(s, X0, Om0))
                continue
            X = s._check(n_modes)
            X = X @ _polar(X.T @ (in_plane[:, None] * X0))
            # a section may lose a Saint-Venant warping field (a circle has none in torsion): there
            # the field is held along the step
            Om = s._warping_basis[0][:, :s.n_sv_warping + min(n_shear, s.n_shear_modes)]
            Om = Om @ _polar(Om.T @ Om0) if Om.shape == Om0.shape else Om0
            out.append(_Station(s, X, Om))
        return out

    def _relief(self, before: _Station, at: _Station, after: _Station, distance: float) -> Tuple[_Array, _Array]:
        """``(g, Y)``: the mean membrane shear of each frame element per unit ``a_k`` (n_elements, m),
        after the warping ``Y`` (n_nodes, m) that relieves it."""
        cm = at.modes
        m, n = at.X.shape[1], cm.n_nodes
        rate = (after.modes.node_xy - before.modes.node_xy) / distance
        g = np.zeros((len(cm._elements), m))
        G, A, F = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, m))
        for k, e in enumerate(cm._elements):
            q = at.X[cm._element_dofs(e)]
            i, j, le = e["i"], e["j"], e["le"]
            for x, w in zip(*_GAUSS):
                xi = 0.5 * (1.0 + x)
                r = (1.0 - xi) * rate[i] + xi * rate[j]
                dd = (after.in_plane(k, xi) - before.in_plane(k, xi)) / distance
                g[k] += 0.5 * w * ((r @ e["n"]) * (cm._fields(e, xi)["w_s"] @ q) + e["t"] @ dd)
            K = cm._laws[e["wall"].laminate_id]
            ij, b = [i, j], np.array([-1.0, 1.0]) / le
            G[np.ix_(ij, ij)] += K[1, 1] * le * np.outer(b, b)
            F[ij] -= K[1, 1] * le * np.outer(b, g[k])
            A[np.ix_(ij, ij)] += K[0, 0] * le / 6.0 * np.array([[2.0, 1.0], [1.0, 2.0]])
        Y = np.linalg.lstsq(G, F, rcond=1e-12)[0]
        # the beam strains carry the plane part
        R = np.column_stack([np.ones(n), cm.node_xy])
        Y -= R @ np.linalg.solve(R.T @ A @ R, R.T @ A @ Y)
        for k, e in enumerate(cm._elements):
            g[k] += (Y[e["j"]] - Y[e["i"]]) / e["le"]
        return g, Y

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
        g_k, Y = self._relief(before, at, after, d)
        dY = (self._relief(at, after, last, d)[1] - self._relief(first, before, at, d)[1]) / d
        rate = (after.modes.node_xy - before.modes.node_xy) / d
        dX, dOm = (after.X - before.X) / d, (after.Om - before.Om) / d
        index = {id(e): k for k, e in enumerate(cm._elements)}
        K = np.zeros((n, n))
        for g in cm.analysis._gauss_points:
            H, _ = cm._strain_map(g, X, Om)
            e, xi = cm._locate(g.wall_id, g.position)
            k, i, j = index[id(e)], e["i"], e["j"]
            r = (1.0 - xi) * rate[i] + xi * rate[j]
            tau = float(r @ e["t"])
            H[0, :6] += self._beam_row(e, g.position, r)
            H[0, 6 + p:o_a] += g.Nx_local[0] @ dOm[g.dofs] - tau * H[1, 6 + p:o_a]
            u = dX[3::4] + Y
            H[0, o_a + m:o_a + 2 * m] += r @ at.in_plane(k, xi) + (1.0 - xi) * u[i] + xi * u[j]
            dd = (after.in_plane(k, xi) - before.in_plane(k, xi)) / d
            H[0, o_a + 2 * m:] += r @ dd + (1.0 - xi) * dY[i] + xi * dY[j] - tau * g_k[k]
            H[1, o_a + 2 * m:] += g_k[k]
            lid = e["wall"].laminate_id
            K += g.weight * H.T @ cm._laws[lid] @ H
            if cm._shear[lid] > 0.0:
                gam = cm._fields(e, xi)["gam"] @ X[cm._element_dofs(e)]
                K[o_a + 2 * m:, o_a + 2 * m:] += g.weight * cm._shear[lid] * np.outer(gam, gam)
        return 0.5 * (K + K.T)

    @staticmethod
    def _beam_row(e, position, r) -> _Array:
        """``rho n . w`` per beam strain ``[eps_x, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``."""
        n = e["n"]
        y, z = position
        return float(r @ n) * np.array([0.0, 0.0, 0.0, n[0], n[1], n[1] * y - n[0] * z])

    def beam_coupling(self) -> _Array:
        """The taper's share (6, 6) of the beam strains' plane-section stiffness, right-handed.

        The Resal coupling of the walls' tilt out of their own plane. A wall whose points only
        slide along it has the same surface, so it adds nothing here; ``taper.section_taper``
        counts that wall's fibres as inclined.
        """
        cm = self.modes
        rate = (self.stations[3].node_xy - self.stations[1].node_xy) / (2.0 * self.step)
        K = np.zeros((6, 6))
        rows = [0, 1, 2, 4]
        for g in cm.analysis._gauss_points:
            e, xi = cm._locate(g.wall_id, g.position)
            row = self._beam_row(e, g.position, (1.0 - xi) * rate[e["i"]] + xi * rate[e["j"]])
            law = cm._laws[e["wall"].laminate_id]
            KZ = law[0][rows] @ g.Z
            K += g.weight * (np.outer(row, KZ) + np.outer(KZ, row) + law[0, 0] * np.outer(row, row))
        return 0.5 * (K + K.T)


def _polar(A: _Array) -> _Array:
    """The orthogonal matrix nearest to ``A``."""
    if A.shape[0] == 0:
        return A
    U, _, Vt = np.linalg.svd(A)
    return U @ Vt
