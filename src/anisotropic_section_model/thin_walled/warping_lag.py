# anisotropic_section_model/thin_walled/warping_lag.py
"""Warping fields of a thin-walled section, and what the section strains when they lag behind the beam.

In a uniform beam the warping follows the section forces ``F``. Near a clamp, or where the section
changes, it does not: a field's amplitude ``b`` differs from the force it goes with by the lag
``d = b - F``, and its growth by ``g = b' - T F`` (``T`` the rates of the forces, ``My' = Vz``,
``Mz' = -Vy``). ``WarpingLag`` gives the wall strains ``l d + e g`` of those lags at fixed beam
strains (theory: ``docs/r/R5_gbt.md`` section 3.15).

The axial displacement of a uniform beam at the height ``n`` in a wall is written as

    u = v F + (Y_0 + n Y_2 - A) kin,        v = W0 + A P0,

``kin`` the shears and the twist of the section. The lag takes the place of ``F`` in ``v F`` only: the
rest, the turning of the walls' normals and of their rigid arms, belongs to the beam's own strains.
``A`` makes ``v`` continuous over the section and constant through each wall, with a slope as near as it
can be, in the walls' shear stiffness, to that of the walls' layers (at ``B_66 / A_66`` from the line,
where a shear flow does not twist the wall).

The section's shears and twist change where the lag does, and that rest follows them
(``following``): equilibrium with the forces the beam carries says how far.

The beam's displacement is the average that the stress of a uniform beam takes, so that stress does no
work on a lag. It holds by equilibrium, because ``v`` is one of the fields the section's warping
equation is solved in.

Every step is a product or a solve, so the class takes complex laws and solutions: a layup derivative
is the imaginary part over the step (``layup_sensitivity``).
"""

from __future__ import annotations

from functools import cached_property
from typing import Dict, Optional, Tuple

import numpy as np
import numpy.typing as npt
from scipy.linalg import eigh, null_space

from anisotropic_section_model._mode_sign import mode_signs

__all__ = ["WarpingLag", "force_rates"]

_Array = npt.NDArray[np.float64]

#: a field is kept when its lag stores more shear energy in the walls' layers than this, for section forces of unit energy
FIELD_TOL = 1e-10
#: a section force the section cannot carry (a strip's), by its share of the compliance
_FORCE_TOL = 1e-12


def force_rates() -> _Array:
    """``T`` (6, 6): the rates along the beam of the section forces, ``F' = T F``: ``My' = Vz``, ``Mz' = -Vy``."""
    T = np.zeros((6, 6))
    T[1, 4], T[2, 3] = 1.0, -1.0
    return T


def _inverse(N: _Array, scale: Optional[_Array] = None) -> _Array:
    """``N^-1``, on the directions that ``N`` does not send to zero (a strip has some). ``scale``: the unknowns' units."""
    s = np.ones(len(N)) if scale is None else scale
    M = N * s[:, None] / s
    U, sv, Vh = np.linalg.svd(M.real)
    k = sv > 1e-9 * max(sv[0], 1e-300)
    X = Vh[k].T @ np.linalg.solve(U[:, k].T @ M @ Vh[k].T, U[:, k].T)
    return X / s[:, None] * s


class WarpingLag:
    """The warping fields of a section per unit section force, and the wall strains of their lags.

    Parameters
    ----------
    analysis : ThinWalledSectionAnalysis
        The section, rigid in its plane (``hoop`` ``"free"`` or ``"restrained"``).
    laws : dict, optional
        Wall laws (4, 4) by laminate id in place of the section's (a layup derivative's).
    solution : dict, optional
        ``flexibility``, ``P0``, ``P1``, ``W0`` and ``W1`` in place of the section's.
    like : WarpingLag, optional
        Keep the force directions and the kept fields of this one, so that the two compare.
    """

    def __init__(self, analysis, laws: Optional[Dict[int, _Array]] = None,
                 solution: Optional[Dict[str, _Array]] = None, like: Optional["WarpingLag"] = None) -> None:
        self.analysis = analysis
        self._laminate_of = {w.wall_id: w.laminate_id for w in analysis.section.walls}
        self._laws = laws or {}
        self.solution = sol = analysis._solution if solution is None else solution
        self.flexibility = np.asarray(sol["flexibility"])
        #: the walls' shear strains, their warping and what is left to ``kin``
        self.shears = self._layer_fit()
        self._average()
        self._forces(like)
        self._kept(like)

    def law(self, g) -> _Array:
        """The wall law (4, 4) at a wall point, or the stiffness of a buried end."""
        own = self._laws.get(self._laminate_of[g.wall_id]) if g.thickness else None
        return g.K if own is None else own

    def _uniform(self, g) -> _Array:
        """Wall strains (4, 6) of a uniform beam per unit section force."""
        s = self.solution
        return g.strains(s["P0"], s["P1"], s["W0"], s["W1"])

    @staticmethod
    def _arm(g) -> _Array:
        """The shear strain (3,) that the rigid arms of the element's ends make, per ``[gamma_xy, gamma_xz, phi]``."""
        return np.zeros(3) if g.arm_shear is None else g.arm_shear

    def _layer_fit(self) -> _Array:
        """``A`` (n_dof, 3): ``min int A_66 (A_s - arm + (B_66 / A_66) [0, 0, 1])^2 ds``, with the slip of the buried ends."""
        from anisotropic_section_model.thin_walled.section_analysis import _scatter, _solve

        an, blocks = self.analysis, []
        rhs = np.zeros((an.n_dof, 3), dtype=np.result_type(float, *self._laws.values()))
        for g in an._gauss_points:
            K, B = self.law(g), g.B_local[1]
            blocks.append((g.dofs, g.weight * K[1, 1] * np.outer(B, B)))
            rhs[g.dofs] += g.weight * np.outer(B, K[1, 1] * self._arm(g) - K[1, 3] * np.array([0.0, 0.0, 1.0]))
        for g in an._foot_points:
            blocks.append((g.dofs, g.weight * g.K[1, 1] * np.outer(g.B_local[1], g.B_local[1])))
        A = np.zeros_like(rhs)
        if np.any(rhs):                    # a constant shears no wall: one value is held
            G = _scatter(an.n_dof, blocks)[1:, 1:]
            A[1:] = _solve(G.real, rhs[1:].real)
            if np.iscomplexobj(rhs):       # an infinitesimal step
                A[1:] += 1j * _solve(G.real, rhs[1:].imag - G.imag @ A[1:].real)
        return A

    def _average(self) -> None:
        """The fields, and the averages of the displacement that the uniform beam's stress takes."""
        an, sol, A = self.analysis, self.solution, self.shears
        W0 = np.asarray(sol["W0"])[:an.n_dof]
        P0 = np.asarray(sol["P0"])
        dtype = np.result_type(W0, P0, A)
        #: the averages (6, n_dof) of a warping field: how far it moves and turns the section
        self.average = np.zeros((6, an.n_dof), dtype=dtype)
        rest = np.zeros((6, 6), dtype=dtype)
        for g in an._gauss_points:
            stress = g.weight * self._uniform(g).T @ self.law(g)
            np.add.at(self.average.T, g.dofs, (stress @ g.Nx_local).T)
            rest += stress @ g.Y
        rest[:, 3:] -= self.average @ A
        # The solver may put a plane field in W0 or in P0's shear strains. v is the one that does not
        # move the section along the beam or turn it on average.
        plane = an._rigid_warping
        turned = self.average @ (plane - np.column_stack([np.zeros(an.n_dof), A[:, :2]]))
        c = -_inverse(turned[:3]) @ (self.average @ (W0 + A @ P0[3:]))[:3]
        #: beam strains (3, 6) that go with the fields: ``gamma_xy``, ``gamma_xz``, ``phi`` per unit force
        self.kin = P0[3:] - np.vstack([c[1:], np.zeros((1, 6))])
        #: ``v`` (n_dof, 6)
        self.fields = W0 + plane @ c + A @ self.kin
        #: averages (6, 3) of what is left to ``kin``
        self.rest = rest[:, 3:]
        T = force_rates()
        size = float(np.linalg.norm(np.ptp([g.position for g in an._gauss_points], axis=0)))
        N = np.eye(6) + T.T @ rest
        #: the beam strains (6, 6) that answer an average displacement growing along the beam
        self.answer = -_inverse(N, np.array([1.0, 1.0, 1.0, 1.0, 1.0, size]))
        #: how the section answers a lag: strains ``lag_shear Om d + lag_growth Om g`` for the fields ``Om``
        self.lag_growth = self.answer @ self.average
        self.lag_shear = self.answer @ T.T @ self.average

    def _forces(self, like: Optional["WarpingLag"]) -> None:
        """The section forces the section carries, and its stiffness on them."""
        C = self.flexibility
        if like is None:
            d = np.sqrt(np.diag(C))
            d[1:3], d[3:5] = np.linalg.norm(d[1:3]), np.linalg.norm(d[3:5])        # no axis of its own: a strip carries one shear force
            w, V = np.linalg.eigh(C / np.outer(d, d))
            k = w > _FORCE_TOL
            self._axes = V[:, k] / np.sqrt(w[k]) / d[:, None]          # forces (6, r) of unit energy
        else:
            self._axes = like._axes
        self.stiffness = self._axes @ np.linalg.solve(self._axes.T @ C @ self._axes, self._axes.T)

    def answer_strains(self, g) -> _Array:
        """Wall strains (4, 6) of the beam strains that answer a lag: ``Z``, less the shear that is in the fields already."""
        Z = g.Z.astype(np.result_type(self.shears, float))
        Z[1, 3:] -= g.B_local[1] @ self.shears[g.dofs]
        return Z

    def lags(self, g, Om: _Array) -> Tuple[_Array, _Array]:
        """``(l, e)`` (4, p) at a wall point: the wall strains of the lag of each warping field ``Om`` (n_dof, p) and of its growth."""
        Z = self.answer_strains(g)
        return g.B_local @ Om[g.dofs] + Z @ (self.lag_shear @ Om), g.Nx_local @ Om[g.dofs] + Z @ (self.lag_growth @ Om)

    def slips(self, g, Om: _Array) -> Tuple[_Array, _Array]:
        """``(l, e)`` (p,) at a buried end: the slip of each field's lag and of its growth."""
        A = g.B_local[1] @ self.shears[g.dofs]
        return (g.B_local[1] @ Om[g.dofs] - A @ (self.lag_shear @ Om)[3:], -A @ (self.lag_growth @ Om)[3:])

    def _layer_shears(self, Om: _Array) -> _Array:
        """The shear of the walls' layers in the lag of each field, times the root of its stiffness (n_points, p)."""
        rows = []
        for g in self.analysis._gauss_points:
            K = self.law(g)
            l = self.lags(g, Om)[0]
            rows.append(np.sqrt(g.weight * K[1, 1]) * (l[1] + K[1, 3] / K[1, 1] * l[3]) if K[1, 1] else 0.0 * l[1])
        rows += [np.sqrt(g.weight * g.K[1, 1]) * self.slips(g, Om)[0] for g in self.analysis._foot_points]
        return np.array(rows)

    def _kept(self, like: Optional["WarpingLag"]) -> None:
        """The combinations ``V`` (6, p) of the section forces whose fields can lag, and the amplitudes
        ``carried`` (p, 6) of a uniform beam per section force. A force that is in no ``V`` brings its warping with no lag."""
        shears = self._layer_shears(self.fields)
        if like is None:
            Y = shears @ self._axes
            _, sv, Yt = np.linalg.svd(np.vstack([Y, np.zeros((Y.shape[1], Y.shape[1]))]), full_matrices=False)
            Y = Yt.T
            keep = np.zeros(Y.shape[1], dtype=bool)
            keep[:len(sv)] = sv**2 > FIELD_TOL
            V, self._idle = self._axes @ Y[:, keep], self._axes @ Y[:, ~keep]
            # the slowest to fade first; unit largest warping, positive
            stretch = np.zeros((V.shape[1],) * 2)
            for g in self.analysis._gauss_points:
                e = self.lags(g, self.fields @ V)[1]
                stretch += g.weight * e.T @ g.K @ e
            S = shears @ V
            #: shear over stretch stiffness of each field's lag [1/m^2]
            self.eigenvalues: _Array = np.zeros(0)
            self.eigenvalues, Q = eigh(S.T @ S, 0.5 * (stretch + stretch.T)) if V.shape[1] else (np.zeros(0), np.zeros((0, 0)))
            V = V @ Q
            if V.shape[1]:
                Om = self.fields @ V
                V = V * mode_signs(Om) / np.abs(Om).max(axis=0)
            self.forces = V
        else:
            self.forces, self._idle, self.eigenvalues = like.forces, like._idle, like.eigenvalues
        V, idle = self.forces, self._idle
        if V.shape[1] and idle.shape[1]:   # the forces that bring no lag, at these laws
            S = shears @ V
            idle = idle - V @ np.linalg.solve(S.T @ S, S.T @ (shears @ idle))
        both = np.hstack([V, idle])
        self.carried = np.linalg.solve(both.T @ self.flexibility @ both, both.T @ self.flexibility)[:V.shape[1]]

    def _lag_energies(self) -> Tuple[_Array, _Array, _Array]:
        """``(S, E, held)``: the energies (n_dof, n_dof) of the layers' shear in the lags of all warping fields and
        of the stretch in their growth, and the rows (3 + p, n_dof) that are zero on what is orthogonal in
        stretching to the plane fields and to ``modes``."""
        an, A = self.analysis, self.shears
        n = an.n_dof
        dtype = np.result_type(A, self.lag_growth)
        # on the fields' own unknowns and the six strains of the beam that go with them
        S, E = np.zeros((n + 6, n + 6), dtype=dtype), np.zeros((n + 6, n + 6), dtype=dtype)
        k = np.arange(n, n + 6)
        held = np.zeros((3 + self.forces.shape[1], n), dtype=dtype)
        modes = self.modes
        for g in an._gauss_points:
            K, d = self.law(g), np.concatenate([g.dofs, k])
            Z = self.answer_strains(g)
            l = np.hstack([g.B_local, Z])
            e = np.hstack([g.Nx_local, Z])
            row = l[1] + (K[1, 3] / K[1, 1] if K[1, 1] else 0.0) * l[3]
            S[np.ix_(d, d)] += g.weight * K[1, 1] * np.outer(row, row)
            E[np.ix_(d, d)] += g.weight * e.T @ K @ e
            plane = g.Nx_local @ an._rigid_warping[g.dofs]
            plane[:, 1:] -= g.Y[:, 3:5]                    # the arms and the normals of a plane field
            fields = np.hstack([plane, g.Nx_local @ modes[g.dofs]])
            np.add.at(held.T, g.dofs, g.weight * (fields.T @ K @ g.Nx_local).T)
        for g in an._foot_points:
            d = np.concatenate([g.dofs, k])
            row = np.concatenate([g.B_local[1], np.zeros(3), -g.B_local[1] @ A[g.dofs]])
            S[np.ix_(d, d)] += g.weight * g.K[1, 1] * np.outer(row, row)
        to_l = np.vstack([np.eye(n), self.lag_shear])
        to_e = np.vstack([np.eye(n), self.lag_growth])
        E = to_e.T @ E @ to_e
        return to_l.T @ S @ to_l, 0.5 * (E + E.T), held

    @cached_property
    def shear_lag_modes(self) -> Tuple[_Array, _Array]:
        """``(X, mu)``: the other warping fields (n_dof, k), the slowest to fade first, and the shear over the
        stretch stiffness [1/m^2] of their lags. In stretching they are orthogonal to the plane fields and to ``modes``."""
        S, E, held = self._lag_energies()
        size = np.linalg.norm(held, axis=1)
        N = null_space((held / size[:, None])[size > 1e-12 * size.max()], rcond=1e-9)
        if not N.shape[1]:
            return np.zeros((len(S), 0)), np.zeros(0)
        mu, Y = eigh(N.T @ S @ N, N.T @ E @ N)
        X = N @ Y
        return X * mode_signs(X) / np.abs(X).max(axis=0), mu

    def shear_lag_rates(self, moved: "WarpingLag", step: float, n: int) -> _Array:
        """The rates (n_dof, n) of the first ``n`` shear-lag modes, up to a change of basis among them. ``moved``: this
        section with laws and solution an imaginary ``step`` away.

        A mode solves ``S x = mu E x + H^T nu`` with ``H x = 0``. The other modes, and one field that keeps
        ``H x = 0``, complete the space; the part of ``dx`` on them follows from the rates of these equations."""
        X, mu = self.shear_lag_modes
        S, E, H = self._lag_energies()
        dS, dE, dH = (a.imag / step for a in moved._lag_energies())
        size = np.linalg.norm(H, axis=1)
        k = size > 1e-12 * size.max()
        H, dH = (H / size[:, None])[k], (dH / size[:, None])[k]
        rest = X[:, n:]
        a = np.einsum("ik,ij,jk->k", rest, E, rest)
        out = np.zeros((len(S), n))
        for i in range(n):
            x, A = X[:, i], S - mu[i] * E
            y = -np.linalg.lstsq(H, dH @ x, rcond=1e-9)[0]
            nu = np.linalg.lstsq(H.T, A @ x, rcond=1e-9)[0]
            force = rest.T @ ((dS - mu[i] * dE) @ x + A @ y - dH.T @ nu)
            out[:, i] = y - rest @ (force / ((mu[n:] - mu[i]) * a))
        return out

    def along(self, g) -> Tuple[_Array, ...]:
        """``(u, rest, turn, u_s, rest_s, turn_s)`` at a wall point: the axial displacement ``u`` (6,) of a uniform beam per
        unit section force, what of it is left to ``kin`` (3,) and the slopes of both along the wall; ``turn`` (6,)
        is the displacement's slope through the wall, ``turn_s`` its change along it (a wall is straight)."""
        W0, P0 = self.solution["W0"], self.solution["P0"]
        N, B, arm = g.Nx_local[0], g.B_local[1], self._arm(g)
        return (N @ W0[g.dofs] + g.Y[0] @ P0, g.Y[0, 3:] - N @ self.shears[g.dofs], g.Y[2, 3:] @ P0[3:],
                B @ W0[g.dofs] + arm @ P0[3:], arm - B @ self.shears[g.dofs], -P0[5])

    @cached_property
    def uniform_average(self) -> _Array:
        """The averages (6, 6) of the axial displacement of a uniform beam, per unit section force."""
        out = np.zeros((6, 6))
        W0, P0 = self.solution["W0"], self.solution["P0"]
        for g in self.analysis._gauss_points:
            out += g.weight * self._uniform(g).T @ self.law(g) @ (g.Nx_local @ W0[g.dofs] + g.Y @ P0)
        return out

    @property
    def modes(self) -> _Array:
        """The kept fields (n_dof, p) at unit amplitude."""
        return self.fields @ self.forces

    def beam_amplitudes(self, p: int) -> Tuple[_Array, _Array]:
        """``(b, b')`` (p, 6) of a uniform beam per beam strain, zero for the fields beyond the section's own."""
        b = np.zeros((2, p, 6), dtype=self.stiffness.dtype)
        n = self.carried.shape[0]
        b[0, :n], b[1, :n] = self.carried @ self.stiffness, self.carried @ force_rates() @ self.stiffness
        return b[0], b[1]

    @cached_property
    def following(self) -> Tuple[_Array, _Array]:
        """``(k_d, k_g)`` (3, p): the rates of ``kin`` along the beam, beyond a uniform beam's, that the lag of the kept
        fields and its growth bring. By equilibrium with constant ``Q``, ``C F + S (F - b) = C Q``."""
        V, Vi, C, K6, T = self.forces, self.carried, self.flexibility, self.stiffness, force_rates()
        Om = self.modes
        n = V.shape[1]
        Sv = np.zeros((n, n), dtype=np.result_type(Om, self.lag_shear))
        for g in self.analysis._gauss_points:
            l = self.lags(g, Om)[0]
            Sv += g.weight * l.T @ self.law(g) @ l
        for g in self.analysis._foot_points:
            l = self.slips(g, Om)[0]
            Sv += g.weight * g.K[1, 1] * np.outer(l, l)
        hold = Vi.T @ Sv                                     # (6, p): the forces that a lag puts on the section
        share = K6 @ np.linalg.inv(np.eye(6) + hold @ Vi @ K6)
        r_g, r_d = share @ hold, -share @ C @ T @ K6 @ hold
        turn = (self.lag_shear @ Om)[3:]
        rest = self.kin - turn @ Vi
        return rest @ r_d, turn + rest @ r_g

    def _follow(self, g, Om: _Array) -> Tuple[_Array, _Array]:
        """``lags`` with the walls' normals and arms that follow the section's own shears and twist."""
        l, e = self.lags(g, Om)
        n = self.forces.shape[1]
        E = self._following_strains(g)
        l[:, :n] += E @ self.following[0]
        e[:, :n] += E @ self.following[1]
        return l, e

    def _following_strains(self, g) -> _Array:
        """Wall strains (4, 3) of a rate of ``kin`` at fixed beam strains."""
        E = g.Y[:, 3:].astype(np.result_type(self.shears, self.answer))
        E[0] -= g.Nx_local[0] @ self.shears[g.dofs]
        return E + self.answer_strains(g) @ self.answer @ self.rest

    def wall_strains(self, g, Om: _Array) -> _Array:
        """Wall strains (4, 6 + 2p) per ``[psi, b', b]`` at a wall point; the first columns of ``Om`` are ``modes``."""
        l, e = self._follow(g, Om)
        b, rate = self.beam_amplitudes(Om.shape[1])
        return np.hstack([self._uniform(g) @ self.stiffness - l @ b - e @ rate, e, l])

    def end_slip(self, g, Om: _Array) -> _Array:
        """The slip (6 + 2p,) of a buried end per ``[psi, b', b]``."""
        l, e = self.slips(g, Om)
        n = self.forces.shape[1]
        slip = -g.B_local[1] @ self.shears[g.dofs] @ (self.answer @ self.rest)[3:]
        l[:n] += slip @ self.following[0]
        e[:n] += slip @ self.following[1]
        b, rate = self.beam_amplitudes(Om.shape[1])
        uniform = g.B_local[1] @ np.asarray(self.solution["W0"])[g.dofs] @ self.stiffness
        return np.concatenate([uniform - l @ b - e @ rate, e, l])

    def turns(self, p: int) -> _Array:
        """``kin`` (3, p) that goes with each field in a uniform beam, zero beyond the section's own."""
        out = np.zeros((3, p), dtype=np.result_type(self.kin, float))
        out[:, :self.forces.shape[1]] = self.kin @ self.forces
        return out

    def displacement(self, g, Om: _Array) -> _Array:
        """Wall displacement ``(u_x, u_y, u_z)`` (3, p) per amplitude, at fixed displacement of the beam."""
        turns = self.turns(Om.shape[1])
        q = self.average @ Om + self.rest @ turns              # the average that is taken off
        y, z = g.position
        axial = g.Nx_local[0] @ Om[g.dofs] + (g.Y[0, 3:] - g.Nx_local[0] @ self.shears[g.dofs]) @ turns
        return np.array([axial - (q[0] + z * q[1] - y * q[2]), -(q[3] - z * q[5]), -(q[4] + y * q[5])])
