# anisotropic_section_model/thin_walled/wall_buckling.py
"""Local buckling of a section's walls under one load, by finite strips (R19). Optional: nothing else reads it.

``Strips`` is the core, on plain arrays: flat strips joined at nodes, each with its wall
stiffness and wall forces, displaced as one wave along the beam. Strips carry membrane,
bending and transverse shear together, so the core of a sandwich wall shears and a laminate off its
reference line couples. ``Strips.at`` solves one half-wavelength and ``Strips.lowest`` searches a range. ``wall_buckling``
fills the strips from a ``ThinWalledSectionAnalysis`` under section forces.

It says at what multiple of the load the walls buckle. Whether that is enough is the caller's:
there are no limits, safety factors or knock-downs here.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Callable, Dict, List, Mapping, Optional, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from laminate_constitutive_model import FSDTModel
from scipy.optimize import minimize_scalar

from anisotropic_section_model.thin_walled.junctions import webs_on_foam
from anisotropic_section_model.thin_walled.laminate import WallLaminate
from anisotropic_section_model.thin_walled.stress_recovery import mid_surface_strains, wall_resultants

if TYPE_CHECKING:
    from anisotropic_section_model.thin_walled.pressure import PressureResponse
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

Array = npt.NDArray[np.float64]
Spring = Union[npt.ArrayLike, Callable[[float], npt.ArrayLike]]

#: what ``held`` can hold at a node: warping ``u``, ``y`` and ``z`` displacement, the turn about ``x``, the wall's turn along the beam
HELD: Tuple[str, ...] = ("u", "y", "z", "turn", "lean")

#: walls that meet within this angle [deg] run on into each other: one lean along the beam
RUN_ON = 15.0

#: where springs were tested against a real foam core (R19 section 3.5): the least depth of the section over the thickness of a wall
#: with springs, and the longest half-wave over the depth
SPRING_DEPTH, SPRING_WAVE = 15.0, 8.0

_XG, _WG = np.polynomial.legendre.leggauss(4)
_XI, _WT = 0.5 * (1.0 + _XG), 0.5 * _WG
_NODES3 = np.array([0.0, 1.0, 1.0 / 3.0, 2.0 / 3.0])      # ends first, then the inside
_NODES2 = np.array([0.0, 1.0, 0.5])
_DENSE = 250
_N = 19                                                   # 5 at each end, 4 at each inner point, the turn at the middle


def _lagrange(nodes: Array, x: Array) -> Tuple[Array, Array]:
    """Values and slopes (points, nodes) of the Lagrange polynomials on ``nodes``."""
    V = np.linalg.inv(np.vander(nodes, increasing=True))
    p = np.arange(len(nodes))
    dx = np.where(p > 0, p * x[:, None] ** np.maximum(p - 1, 0), 0.0)
    return x[:, None] ** p @ V, dx @ V


_L3, _D3 = _lagrange(_NODES3, _XI)
_L2, _D2 = _lagrange(_NODES2, _XI)


@dataclass(frozen=True)
class StripBuckling:
    """The lowest buckling load of strips.

    Attributes
    ----------
    load_factor : float
        Multiple of the wall forces given at which the walls buckle; ``inf`` where they never do.
    half_wavelength : float
        Along the beam.
    wall : int
        The wall whose forces do the most work on the mode; -1 where nothing buckles.
    work : ndarray (n_strips,)
        Each strip's share of that work (sum 1). Negative where a wall's tension holds the mode back.
    mode : ndarray (n_strips, 4, 3), complex
        ``[u_x, u_y, u_z]`` at 0, 1/3, 2/3 and 1 of each strip, the largest in-plane displacement 1. The
        displacement is ``Re(mode exp(i pi x / half_wavelength))``: a phase that varies over the
        section is a skewed buckle.
    at_longest : bool
        The lowest load is at the longest half-wave searched, so a longer one may buckle earlier.
    at_shortest : bool
        The lowest load is at the shortest one: the walls' cores shear over (crimping), or the search starts too long.
    half_waves, load_factors : ndarray
        The search's own points.
    """

    load_factor: float
    half_wavelength: float
    wall: int
    work: Array
    mode: npt.NDArray[np.complex128]
    at_longest: bool = False
    at_shortest: bool = False
    half_waves: Array = field(default_factory=lambda: np.empty(0))
    load_factors: Array = field(default_factory=lambda: np.empty(0))


class Strips:
    """Flat strips joined at nodes (R19 section 3).

    Parameters
    ----------
    nodes : array (n, 2)
        ``(y, z)``.
    strips : array (m, 2)
        Node numbers at each strip's ends. ``s`` runs from the first to the second and the normal is ``x`` cross ``s``.
    stiffness : array (m, 6, 6)
        Wall stiffness, order ``[N_xx, N_ss, N_xs, M_xx, M_ss, M_xs]``, about the line between the nodes.
    shear : array (m, 2, 2)
        Transverse shear stiffness, order ``[Q_x, Q_s]``, with the shear correction of the wall's own
        layers: 5/6 is far too stiff for a sandwich wall.
    forces : array (m, 3) or (m, 4, 3)
        ``[N_xx, N_ss, N_xs]``, tension positive, one for a strip or one at each of ``gauss()``.
    held : array (n, 5), optional
        True for the motions held at each node, order ``HELD``.
    springs : array (m,) or callable, optional
        Stiffness per area against the strips' normal displacement [N/m^3], or a function of the half-wavelength.
    pressure : array (m,), optional
        Fluid pressure that pushes each strip along its normal [Pa] and turns with it (R19 section 3.7). Its hoop
        forces belong in ``forces``.
    walls : array (m,), optional
        The wall each strip belongs to; the strip's own number if left out.
    """

    def __init__(self, nodes: npt.ArrayLike, strips: npt.ArrayLike, stiffness: npt.ArrayLike, shear: npt.ArrayLike,
                 forces: npt.ArrayLike, held: Optional[npt.ArrayLike] = None, springs: Optional[Spring] = None,
                 walls: Optional[npt.ArrayLike] = None, pressure: Optional[npt.ArrayLike] = None) -> None:
        self.nodes = np.asarray(nodes, dtype=np.float64).reshape(-1, 2)
        self.strips = np.asarray(strips, dtype=np.int64).reshape(-1, 2)
        n, m = len(self.nodes), len(self.strips)
        C, H = np.asarray(stiffness, dtype=np.float64), np.asarray(shear, dtype=np.float64)
        N = np.asarray(forces, dtype=np.float64)
        if C.shape != (m, 6, 6) or H.shape != (m, 2, 2):
            raise ValueError(f"{m} strips need stiffness ({m}, 6, 6) and shear ({m}, 2, 2), got {C.shape} and {H.shape}")
        if N.shape == (m, 3):
            N = np.repeat(N[:, None], len(_XI), axis=1)
        if N.shape != (m, len(_XI), 3):
            raise ValueError(f"forces must be ({m}, 3) or ({m}, {len(_XI)}, 3), got {N.shape}")
        if m and np.min(np.linalg.eigvalsh(H)) <= 0.0:
            raise ValueError("every strip needs a positive transverse shear stiffness")
        self.walls = np.arange(m) if walls is None else np.asarray(walls, dtype=np.int64)
        self._springs = springs
        d = self.nodes[self.strips[:, 1]] - self.nodes[self.strips[:, 0]]
        self.widths = np.linalg.norm(d, axis=1)
        if np.any(self.widths <= 0.0):
            raise ValueError("a strip has no width")
        self._t = d / self.widths[:, None]
        self._n = np.column_stack([-self._t[:, 1], self._t[:, 0]])
        #: 1 / load factor at which a wall would strain by 1: less is round-off, not buckling
        self._least = float(np.max(np.abs(N)) / np.max(C[:, 0, 0]))
        self._number(n, np.zeros((n, 5), bool) if held is None else np.asarray(held, dtype=bool))
        P = np.zeros(m) if pressure is None else np.asarray(pressure, dtype=np.float64)
        if P.shape != (m,):
            raise ValueError(f"pressure must be ({m},), got {P.shape}")
        self._assemble(C, H, N, P)

    def gauss(self) -> Array:
        """Where along each strip, as parts of its width, ``forces`` are read when given at points (4,)."""
        return _XI.copy()

    # ------------------------------------------------------------------ #
    def _number(self, n: int, held: npt.NDArray[np.bool_]) -> None:
        """Global numbers and signs of every strip's motions; -1 where held."""
        if held.shape != (n, 5):
            raise ValueError(f"held must be ({n}, 5), got {held.shape}")
        m = len(self.strips)
        dof, sign, count = np.full((m, _N), -1), np.ones((m, _N)), 0
        shared = np.full((n, 4), -1)
        used = np.zeros(n, bool)
        used[self.strips.ravel()] = True
        for i in range(n):
            for c in range(4):
                if used[i] and not held[i, c]:
                    shared[i, c], count = count, count + 1
        leans: List[List[Tuple[int, int]]] = [[] for _ in range(n)]      # per node: (first strip, number) of each run
        for e, ends in enumerate(self.strips):
            for k, i in enumerate(ends):
                dof[e, 5 * k:5 * k + 4] = shared[i]
                if not held[i, 4]:
                    for first, number in leans[i]:
                        along = float(self._t[first] @ self._t[e])
                        if abs(along) > np.cos(np.radians(RUN_ON)):
                            dof[e, 5 * k + 4], sign[e, 5 * k + 4] = number, np.sign(along)
                            break
                    else:
                        leans[i].append((e, count))
                        dof[e, 5 * k + 4], count = count, count + 1
            dof[e, 10:] = np.arange(count, count + 9)
            count += 9
        self._dof, self._sign, self._size = dof, sign, count

    def _assemble(self, C: Array, H: Array, N: Array, P: Array) -> None:
        m, g = len(self.strips), len(_XI)
        le = self.widths[:, None, None]
        # shapes of the wall's own fields (m, g, 19): u, v, w, the lean b_x and the turn b_s, then their slopes along s
        f = np.zeros((5, m, g, _N))
        fs = np.zeros((5, m, g, _N))
        ends, inner = ((0, 0), (5, 1)), ((10, 2), (14, 3))
        for out, S3, S2 in ((f, _L3, _L2), (fs, _D3, _D2)):
            for at, j in ends:
                out[0, :, :, at] = S3[:, j]
                for c, axis in ((1, self._t), (2, self._n)):
                    out[c, :, :, at + 1] = axis[:, 0, None] * S3[:, j]
                    out[c, :, :, at + 2] = axis[:, 1, None] * S3[:, j]
                out[3, :, :, at + 4] = S3[:, j]
                out[4, :, :, at + 3] = -S2[:, j]
            for at, j in inner:
                for c in range(4):
                    out[c, :, :, at + c] = S3[:, j]
            out[4, :, :, 18] = S2[:, 2]
        fs /= le
        self._f = f
        u, v, w, bx, bs = f
        zero = np.zeros_like(u)
        # strains = (B0 + i k B1) q, order [e_x, e_s, g_xs, k_x, k_s, k_xs, g_xn, g_sn]
        B0 = np.stack([zero, fs[1], fs[0], zero, fs[4], fs[3], bx, fs[2] + bs], axis=2)
        B1 = np.stack([u, zero, v, bx, zero, bs, w, zero], axis=2)
        law = np.zeros((m, 8, 8))
        law[:, :6, :6], law[:, 6:, 6:] = C, H
        wt = _WT * self.widths[:, None]

        def form(P: Array, D: Array, Q: Array) -> Array:
            return np.einsum("g,mgai,mab,mgbj->mij", np.ones(g), P * wt[:, :, None, None], D, Q, optimize=True)

        cross = form(B0, law, B1)
        self._K0, self._K2 = form(B0, law, B0), form(B1, law, B1)
        self._K1 = cross - cross.transpose(0, 2, 1)
        # work of the wall forces: N_xx |d'|^2 + N_ss |d_s|^2 + 2 N_xs d' . d_s, d in the section plane
        G = [np.zeros((m, _N, _N)) for _ in range(3)]
        for c in (1, 2):
            G[0] += np.einsum("mg,mgi,mgj->mij", wt * N[..., 1], fs[c], fs[c], optimize=True)
            G[2] += np.einsum("mg,mgi,mgj->mij", wt * N[..., 0], f[c], f[c], optimize=True)
            half = np.einsum("mg,mgi,mgj->mij", wt * N[..., 2], fs[c], f[c], optimize=True)
            G[1] += half - half.transpose(0, 2, 1)
        # and of the pressure, which stays normal to the wall: -P Re[w* (u_x + v_s) - u* w_x - v* w_s]
        push = wt * P[:, None]
        turn = np.einsum("mg,mgi,mgj->mij", push, w, fs[1], optimize=True) - np.einsum("mg,mgi,mgj->mij", push, v, fs[2], optimize=True)
        G[0] -= 0.5 * (turn + turn.transpose(0, 2, 1))
        lean = np.einsum("mg,mgi,mgj->mij", push, w, u, optimize=True)
        G[1] -= lean - lean.transpose(0, 2, 1)
        self._G0, self._G1, self._G2 = G
        self._W = np.einsum("mg,mgi,mgj->mij", wt, w, w, optimize=True)
        for M in (self._K0, self._K1, self._K2, self._G0, self._G1, self._G2, self._W):
            M *= self._sign[:, :, None] * self._sign[:, None, :]
        live = (self._dof[:, :, None] >= 0) & (self._dof[:, None, :] >= 0)
        self._live = live
        self._rows = np.broadcast_to(self._dof[:, :, None], live.shape)[live]
        self._cols = np.broadcast_to(self._dof[:, None, :], live.shape)[live]

    def _matrix(self, M: npt.NDArray[np.inexact]) -> sp.csc_matrix:
        return sp.coo_matrix((M[self._live], (self._rows, self._cols)), shape=(self._size, self._size)).tocsc()

    # ------------------------------------------------------------------ #
    def _solve(self, half_wave: float) -> Tuple[float, npt.NDArray[np.inexact], npt.NDArray[np.inexact]]:
        """``1 / load factor`` (0: nothing buckles), the mode and the strips' geometric matrices."""
        if not half_wave > 0.0:
            raise ValueError(f"a half-wavelength must be positive, got {half_wave}")
        k = np.pi / half_wave
        K = self._K0 + 1j * k * self._K1 + k**2 * self._K2
        if self._springs is not None:
            springs = self._springs(half_wave) if callable(self._springs) else self._springs
            K = K + np.broadcast_to(np.asarray(springs, dtype=np.float64), len(self.strips))[:, None, None] * self._W
        G = -(self._G0 + 1j * k * self._G1 + k**2 * self._G2)
        Ks, Gs = self._matrix(K), self._matrix(G)
        n = self._size
        if n <= _DENSE:
            mu, q = sla.eigh(Gs.toarray(), Ks.toarray(), subset_by_index=[n - 1, n - 1])
        else:
            lu = spla.splu(Ks)
            inverse = spla.LinearOperator((n, n), matvec=lu.solve, dtype=complex)
            start = np.random.default_rng(0).standard_normal(n).astype(complex)
            mu, q = spla.eigsh(Gs, k=1, M=Ks, Minv=inverse, which="LA", v0=start, tol=1e-9)
        full = np.where(self._dof >= 0, q[:, 0][self._dof], 0.0) * self._sign
        return (float(mu[0]) if mu[0] > self._least else 0.0), full, G * (self._sign[:, :, None] * self._sign[:, None, :])

    def load_factor(self, half_wave: float) -> float:
        """The lowest positive load factor at one half-wavelength; ``inf`` where nothing buckles."""
        mu = self._solve(half_wave)[0]
        return 1.0 / mu if mu > 0.0 else np.inf

    def at(self, half_wave: float) -> StripBuckling:
        """The lowest buckling load at one half-wavelength, with its wall and mode."""
        mu, q, G = self._solve(half_wave)
        m = len(self.strips)
        if mu <= 0.0:
            return StripBuckling(np.inf, float(half_wave), -1, np.zeros(m), np.zeros((m, 4, 3), complex))
        work = np.einsum("mi,mij,mj->m", q.conj(), G, q).real
        work = work / work.sum()
        ids = np.unique(self.walls)
        wall = int(ids[np.argmax([work[self.walls == i].sum() for i in ids])])
        mode = np.empty((m, 4, 3), complex)
        mode[:, [0, 3], 0], mode[:, [1, 2], 0] = q[:, [0, 5]], q[:, [10, 14]]
        mode[:, 0, 1:], mode[:, 3, 1:] = q[:, 1:3], q[:, 6:8]
        for j, at in ((1, 11), (2, 15)):
            mode[:, j, 1:] = q[:, at, None] * self._t + q[:, at + 1, None] * self._n
        plane = mode[..., 1:].reshape(-1)
        mode = mode / plane[np.argmax(np.abs(plane))]
        return StripBuckling(1.0 / mu, float(half_wave), wall, work, mode)

    def lowest(self, longest: float, shortest: float, per_decade: int = 16) -> StripBuckling:
        """The lowest buckling load over half-wavelengths from ``shortest`` to ``longest``.

        ``longest`` has no default. The load of a whole section goes on falling with the half-wave, from
        its walls to its distortion to the beam as a whole, so a free search has no answer (R19 section 3.6)."""
        if not 0.0 < shortest < longest:
            raise ValueError(f"need 0 < shortest < longest, got {shortest} and {longest}")
        a = np.geomspace(shortest, longest, max(3, int(np.ceil(per_decade * np.log10(longest / shortest))) + 1))
        mu = np.array([self._solve(x)[0] for x in a])
        i = int(np.argmax(mu))
        best = float(a[i])
        if mu[i] > 0.0:
            lo, hi = a[max(i - 1, 0)], a[min(i + 1, len(a) - 1)]
            fine = minimize_scalar(lambda x: -self._solve(float(np.exp(x)))[0], bounds=(np.log(lo), np.log(hi)),
                                   method="bounded", options={"xatol": 1e-4})
            if -fine.fun > mu[i]:
                best = float(np.exp(fine.x))
        found = self.at(best)
        factors = np.array([1.0 / x if x > 0.0 else np.inf for x in mu])
        real = np.isfinite(found.load_factor)
        return replace(found, at_longest=bool(real and best > 0.999 * longest),
                       at_shortest=bool(real and best < 1.001 * shortest), half_waves=a, load_factors=factors)


def core_shear(laminate: WallLaminate) -> Array:
    """A wall's transverse shear stiffness (2, 2), order ``[Q_x, Q_s]``, from the shear stress that balances its own plies' stresses.

    Not ``WallLaminate.H``, whose constant 5/6 makes a sandwich wall many times too stiff in shear."""
    H = np.asarray(FSDTModel("equilibrium").transverse_shear_matrix(laminate.laminate), dtype=np.float64)
    return H[::-1, ::-1].copy()


def _joints(section) -> List[int]:
    """Section points where walls meet and do not just run on into each other."""
    out = []
    for pid in section.points:
        away = [(1.0 if w.start == pid else -1.0) * section.tangent(w) for w in section.walls if pid in (w.start, w.end)]
        if len(away) > 2 or (len(away) == 2 and away[0] @ away[1] > -np.cos(np.radians(RUN_ON))):
            out.append(pid)
    return out


def _depth(section) -> float:
    """The section's least extent over all directions."""
    P = np.array(list(section.points.values()), dtype=np.float64)
    i, j = np.triu_indices(len(P), 1)
    d = P[j] - P[i]                                       # the least extent is square to a line through two points
    d = d[np.linalg.norm(d, axis=1) > 0.0]
    n = np.column_stack([-d[:, 1], d[:, 0]]) / np.linalg.norm(d, axis=1)[:, None]
    return float(min(np.ptp(P @ x) for x in n))


def wall_buckling(analysis: "ThinWalledSectionAnalysis", forces: npt.ArrayLike, longest: Optional[float] = None,
                  shortest: Optional[float] = None, hold_joints: bool = False,
                  springs: Optional[Mapping[int, Union[float, Callable[[float], float]]]] = None,
                  strips_per_wall: int = 4, pressure: Optional["PressureResponse"] = None) -> StripBuckling:
    """When the walls of a thin-walled section buckle under section forces (R19).

    Parameters
    ----------
    analysis : ThinWalledSectionAnalysis
        With ``junctions="points"``. Nothing in it changes.
    forces : array (6,)
        Section forces of one load, order ``thin_walled.FORCES`` about the section's origin. The result is a multiple of it.
    longest : float, optional
        The longest half-wave along the beam, the rib spacing for example. Needed unless ``hold_joints``: a section
        without ribs buckles as a whole beam at a long enough wave, which is not a question of one section.
    shortest : float, optional
        Twice the thinnest wall's thickness if left out.
    hold_joints : bool, optional
        Keep the points where walls meet from moving in the section plane, for the walls' own buckling only. This
        leaves out distortion of the section, so its load is never the lower one. ``longest`` is then three times
        the section's size if left out.
    springs : mapping wall id -> float or callable, optional
        What fills the section behind a wall, as a stiffness per area [N/m^3] or a function of the half-wavelength
        (R19 section 3.5). Not for a core that is in the wall's laminate already: that would count it twice.
        A spring holds a wall to the ground, which foam between two walls does not, so the load can come out far too
        high. An error where the section is less deep than ``SPRING_DEPTH`` thicknesses of a wall with springs, or, unless
        ``hold_joints``, where ``longest`` is over ``SPRING_WAVE`` depths. A warning where the half-wave found is longer than the depth.
    strips_per_wall : int, optional
    pressure : PressureResponse, optional
        Fluid pressure on this section (``ThinWalledSectionAnalysis.pressure``). It grows with the section forces: the load
        factor multiplies both. Its hoop forces count, and so does its turning with the walls.
    """
    section, laminates = analysis.section, analysis.laminates
    if pressure is not None and pressure.analysis is not analysis:
        raise ValueError("pressure is the response of another section analysis")
    if pressure is not None and pressure._solved is not analysis:
        raise NotImplementedError("wall_buckling cannot take a pressure with foam in the cells (fill=): the foam carries part of it across "
                                  "the section, which this check does not know (R19 section 3.7). Give the pressure without fill")
    if analysis.junctions != "points":
        raise NotImplementedError('wall_buckling needs a section with junctions="points"')
    if longest is None:
        if not hold_joints:
            raise ValueError("give the longest half-wave (the rib spacing), or hold_joints=True for the walls' own buckling: "
                             "at longer and longer waves a section buckles as a whole beam")
        longest = 3.0 * float(np.linalg.norm(np.ptp(np.array(list(section.points.values())), axis=0)))
    if shortest is None:
        shortest = 2.0 * min(laminates[w.laminate_id].thickness for w in section.walls)
    springs = dict(springs or {})
    unknown = sorted(set(springs) - {w.wall_id for w in section.walls})
    if unknown:
        raise ValueError(f"springs given for walls that are not in the section: {unknown}")
    depth = _depth(section) if springs else np.inf
    if springs:
        thickest = max(laminates[w.laminate_id].thickness for w in section.walls if w.wall_id in springs)
        if depth < SPRING_DEPTH * thickest * (1.0 - 1e-9):
            raise ValueError(f"the section is {depth / thickest:.3g} wall thicknesses deep, and springs are too stiff for the foam in a section "
                             f"under {SPRING_DEPTH:g}: the buckling load can be several times too high (R19 section 3.5). Leave the springs "
                             "out, which is safe, or model the foam")
        if not hold_joints and longest > SPRING_WAVE * depth * (1.0 + 1e-9):
            raise ValueError(f"longest is {longest / depth:.3g} times the section's depth: over {SPRING_WAVE:g}, springs hold a filled section "
                             "that would bend as a whole, and the buckling load can be several times too high (R19 section 3.5). Search up to "
                             f"{SPRING_WAVE * depth:.4g} with springs, and longer half-waves without them, which is safe")

    f = np.asarray(forces, dtype=np.float64)
    number: Dict[int, int] = {pid: i for i, pid in enumerate(section.points)}
    nodes = [section.points[pid] for pid in number]
    ends, stiffness, shear, wall_forces, ids, push = [], [], [], [], [], []
    laws = {i: (laminates[i].ABD(), core_shear(laminates[i])) for i in {w.laminate_id for w in section.walls}}
    twice = []
    for w in section.walls:
        lam = laminates[w.laminate_id]
        C, H = laws[w.laminate_id]
        if w.wall_id in springs and np.linalg.eigvalsh(H)[0] < 0.5 * np.linalg.eigvalsh(lam.H())[0]:
            twice.append(w.wall_id)
        a, b = (np.asarray(p) for p in section.endpoints(w))
        length = section.length(w)
        run = [number[w.start]] + list(range(len(nodes), len(nodes) + strips_per_wall - 1)) + [number[w.end]]
        nodes += [a + (b - a) * j / strips_per_wall for j in range(1, strips_per_wall)]
        for j in range(strips_per_wall):
            ends.append((run[j], run[j + 1]))
            stiffness.append(C)
            shear.append(H)
            ids.append(w.wall_id)
            at = [length * (j + x) / strips_per_wall for x in _XI]
            strains = [mid_surface_strains(lam, analysis.law_strains_at(w.wall_id, s, f), analysis.hoop) for s in at]
            if pressure is not None:
                strains = [e + pressure.law_strains_at(w.wall_id, s) for e, s in zip(strains, at)]
            push.append(0.0 if pressure is None else float(_WT @ [pressure.pressure_at(w.wall_id, s) for s in at]))
            wall_forces.append([wall_resultants(lam, e)[:3] for e in strains])
    if twice:
        warnings.warn(f"walls {twice} have a soft core in their laminate and springs behind them: if both are the same "
                      "foam it is counted twice and the buckling load is too high", UserWarning, stacklevel=2)
    soft = webs_on_foam(section, laminates)
    if soft:
        warnings.warn(f"webs {sorted(soft)} stand on foam with most of the skin's glass beyond it: the section is too stiff in "
                      "shear there (D6 TW-016), so the shear forces this check loads the walls with are wrong", UserWarning, stacklevel=2)
    held = np.zeros((len(nodes), 5), dtype=bool)
    if hold_joints:
        held[np.ix_([number[pid] for pid in _joints(section)], [1, 2])] = True
    behind = None
    if springs:
        def behind(half_wave: float) -> Array:
            got = {i: float(k(half_wave)) if callable(k) else float(k) for i, k in springs.items()}
            return np.array([got.get(i, 0.0) for i in ids])
    found = Strips(nodes, ends, stiffness, shear, wall_forces, held, behind, ids, push).lowest(longest, shortest)
    if np.isfinite(found.load_factor) and found.half_wavelength > depth * (1.0 + 1e-3):
        warnings.warn(f"the half-wave found is {found.half_wavelength / depth:.3g} times the section's depth: opposite walls can then buckle the "
                      "same way, which springs do not know, and the buckling load can be too high (R19 section 3.5)", UserWarning, stacklevel=2)
    return found
