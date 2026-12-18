# anisotropic_section_model/solid/spectrum.py
"""The exact decaying spectrum of a section meshed in 2D: ``SectionSpectrum``.

The Saint-Venant (central) solutions of ``SolidSectionAnalysis`` are one part of the linear
response of a prismatic section. The rest is the decaying (end-effect) solutions: every
restrained mode of a beam theory (restrained torsional warping, shear lag, distortion,
restrained in-plane warping, wall-level end effects) is a kinematic approximation of part
of this spectrum, so the spectrum is the reference those approximations are measured
against.

Formulation
-----------
With the section's whole displacement as the field ``g(y, z, x)`` (rigid motions
included) the 3D strains are ``eps = B g + N_x g'`` (``section_analysis``), and stationary
energy gives the equilibrium equations along the beam::

    E g + G g' - M g'' = 0,     E = int B^T C B,  G = Cx - Cx^T,  M = int N_x^T C N_x

with ``Cx = int B^T C N_x``. Solutions ``g = phi e^{lambda x}`` solve the quadratic
eigenproblem ``Q(lambda) phi = (E + lambda G - lambda^2 M) phi = 0``. ``G`` is skew and
``E``, ``M`` symmetric, so ``Q(lambda)^T = Q(-lambda)``: the eigenvalues come in pairs
``+-lambda`` (one decays from each end), and in conjugate pairs, since the matrices are
real. The left eigenvector at ``lambda`` is the right one at ``-lambda``.

- ``lambda = 0`` carries the six rigid motions and their Jordan chains (algebraic
  multiplicity 12: extension and torsion chains of length 2, the two bending chains of
  length 4). These are Giavotto's two solution sets: the central space, whose section
  forces are any constant (or, for the shears, linearly varying) force state, and whose
  energy per unit length is ``F^T S F / 2`` with ``S`` the 6 x 6 flexibility.
- ``lambda != 0``: the decaying solutions. In an anisotropic section ``lambda`` is
  generally complex, so the decay oscillates. ``1 / |Re lambda|`` is how far the end effect
  reaches, ``2 pi / |Im lambda|`` its wavelength.

Method
------
The quadratic problem is linearised to the first-order pencil ``A z = lambda B_ z`` with
``z = (phi, lambda phi)``, ``A = [[0, I], [E, G]]`` and ``B_ = [[I, 0], [0, M]]``,
nondimensionalised by a section length ``L`` (``mu = lambda L``). The central space at
``lambda = 0`` is read off the section's own Saint-Venant solution: the states
``[R, W] y`` and ``[R, W] A y`` of the rigid motions ``R`` and the warping per unit force
``W``, with ``A`` the generator of the central solutions (nilpotent for a straight section,
``central_generator`` for a curved one), 12 columns by construction (SM-017). Its left
space follows from the pairing above: ``S_ = [[G, -M], [I, 0]]`` maps the right central
space to the left one. The decaying spectrum is then found by shift-and-invert Arnoldi
(ARPACK) on ``(A - sigma B_)^{-1} B_`` with the central space projected out
(``P = I - V (Y^T B_ V)^{-1} Y^T B_``), so the defective ``lambda = 0`` never enters the
iteration. Each solve with ``A - sigma B_`` costs one sparse solve with ``Q(sigma)``, of the
size of the section's own problem.

Scope
-----
Straight, curved and twisted sections. A uniformly curved or twisted section
(``initial_curvature``) is invariant along its axis in its turning frame, so its spectrum
is exact too; its central eigenvalues are 0 and the frame's rates ``+-i |k|``, and its
central space is built exactly from the beam's kinematics in the turning frame
(``central_generator``, R13 section 6b).

A tapered section (``taper_rates``, P6e) changes along its axis and has no
``e^{lambda x}`` solutions. To leading order in the taper (WKB) a restrained mode is
``g ~ a(x) phi(x) exp(int lambda(x) dx)``, with ``lambda(x)``, ``phi(x)`` those of the
frozen station at ``x``: the prismatic section of the same mesh and rates. The spectrum of
a tapered analysis is that station's (``analysis`` is the station, ``tapered`` the tapered
analysis), and each mode carries ``lam_rate = d lambda / dx`` along the beam, from the
operators' rates at fixed material point (``E_x``, ``G_x``, ``M_x``)::

    lam_rate = -psi^T (E_x + lambda G_x - lambda^2 M_x) phi / psi^T (G - 2 lambda M) phi

with ``psi`` the eigenvector at ``-lambda`` (the left eigenvector of the pencil).

At first order in the taper (R13 section 6d) the mode is
``g ~ phi^(x) exp(int (lambda + lam_shift + transport) dx)``, with ``phi^`` normalised by
``int g . g dA = 1`` (bilinear, so it stays analytic along the beam):

- ``lam_shift``: the shift of ``lambda`` by the station's own first-order terms, the fibre
  tilt (a ply that follows a sloping wall turns with it) and the warping's in-plane drift
  (``B~ = B - R_t``), ``-psi^T dQ(lambda) phi / psi^T Q_lambda phi``;
- ``transport``: ``a' / a`` of the amplitude, from the solvability of the first-order
  equation: the change of ``phi^`` along the beam, ``lambda'`` and the gradients of the
  coefficients that the integration by parts leaves (``-Cx_x^T g - Mx_x g'``).

Checked against the tapered body solved along the span (a Kantorovich model on the moved
station meshes): the first order removes 40 to 400 times the leading order's error in the
local decay rate (40 at the largest taper of example 52, 100 to 400 at the smaller ones),
and what is left falls 5 to 9 times as the taper halves, at least as the square of the taper.

Classification
--------------
Each mode carries two fractions:

- ``in_plane_fraction``: the share of the mode's strain energy (averaged over the
  oscillation) in the hoop strain ``eps_ss`` of each element's wall axes (``s`` at the
  element's wall angle ``alpha``): the in-plane bending and stretching of the walls round
  the section. Restrained torsional warping and shear lag (axial stress and membrane
  shear ``eps_xx``, ``gamma_xs``) score near 0; distortion, whose transverse wall bending
  balances its longitudinal bending, near one half;
- ``wall_fraction``: the share in the through-thickness components ``eps_nn``,
  ``gamma_sn`` and ``gamma_xn``.

and a label from them (``wall_fraction > 0.5`` first, then ``in_plane_fraction > IN_PLANE_SHARE = 0.25``),
after the Ch6 taxonomy: ``"out-of-plane warping"`` (restrained
torsional, extension and bending warping, shear lag), ``"in-plane deformation"``
(distortion, transverse wall extension, restrained in-plane warping) or
``"through-thickness"`` (wall-level end effects).

Beam bases against the spectrum (P3)
-----------------------------------
A beam theory's restrained modes have decay rates of their own: the exponential solutions
``X e^{lambda x}`` of its section matrices, a polynomial eigenproblem in ``lambda`` of the
section stiffness alone (no span, no mesh along it). ``gbt_decay_rates`` solves it for a
GBT stiffness (thin-walled or 2D, strains ``[psi6, b', b, a'', a', a]``) and
``benscoter_decay_rates`` for Benscoter's 8 x 8; ``SectionSpectrum.compare`` matches them
with the exact spectrum, so the error of each restrained mode, and how many GBT modes a
section needs, are measured instead of chosen by hand.

Public API
----------
SectionSpectrum, SpectralMode, CoupledModes, gbt_decay_rates, benscoter_decay_rates.

References
----------
Giavotto et al. (1983); Dong, Kosmatka and Lin (2001), Saint-Venant's problem for
anisotropic cylinders. Theory and checks: docs/r/R13_section_spectrum.md.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from functools import cached_property
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.linalg as sla
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.stage_log import stage

from anisotropic_section_model.solid.section_analysis import _rate_map  # noqa: E402

#: largest relative difference allowed between ``central_flexibility`` and the section's
#: flexibility before the spectrum refuses to run (SM-017)
_CENTRAL_FLEXIBILITY_RTOL = 1e-6

__all__ = ["CoupledModes", "SectionSpectrum", "SpectralMode", "benscoter_decay_rates", "gbt_decay_rates"]

#: labels of the three classes of decaying mode
OUT_OF_PLANE = "out-of-plane warping"
IN_PLANE = "in-plane deformation"
THROUGH_THICKNESS = "through-thickness"

#: share of the energy in hoop strain (``eps_ss``) above which a mode is in-plane deformation
IN_PLANE_SHARE = 0.25

#: ``omega^2`` below which a cut-on frequency is a zero of ``E`` (a rigid motion), relative to
#: the largest ``omega^2`` the mesh holds (``|E|_inf / |M_rho|_inf``): a zero sits at round-off
#: of that scale, ~1e-16
_ZERO = 1e-12

#: largest ``|Re lambda| / |lambda|`` of a propagating wave at a frequency (round-off of the
#: Arnoldi residual; an evanescent or decaying mode is many decades above)
_PROPAGATING = 1e-7

#: a tapered section's modes are carried together (``SectionSpectrum.coupled``) when one
#: picks up more than this share of another along the beam within its own decay length
#: (the single-mode first order mixes them as ``lam_rate``-like rates over the gap)
TURNING = 0.1
#: modes tried for a turning point: those within this share of ``|lambda|`` (the coupling
#: falls as the inverse of the gap)
_TURNING_WINDOW = 0.25

_XX, _YY, _ZZ, _YZ, _XZ, _XY = range(6)


@dataclass(frozen=True)
class SpectralMode:
    """One decaying solution ``g = phi e^{lambda x}`` of a prismatic section.

    Attributes
    ----------
    lam : complex
        ``lambda`` [1/m], with ``Re lambda < 0``: the solution decays into ``x > 0`` from an
        end at ``x = 0``. Its partner ``-lambda`` decays from the other end.
    phi : array (n_nodes, 3), complex
        Nodal displacement ``(g_x, g_y, g_z)`` (``x`` the beam axis, engine frame), unit
        ``int |g|^2 dA``.
    decay_length : float
        ``1 / |Re lambda|`` [m]: the distance in which the mode falls by ``e`` (``inf`` for
        a propagating wave).
    wavelength : float
        ``2 pi / |Im lambda|`` [m], ``inf`` for a real ``lambda``.
    in_plane_fraction, wall_fraction : float
        See the module notes.
    label : str
        ``"out-of-plane warping"``, ``"in-plane deformation"`` or ``"through-thickness"``.
    residual : float
        ``|Q(lambda) phi| / (|E| |phi|)``, the relative residual of the eigenpair.
    lam_rate : complex
        ``d lambda / dx`` [1/m^2] along a tapered beam (zero for a prismatic section): the
        rate at which the frozen station's ``lambda`` changes (module notes).
    lam_shift, transport : complex
        First order in the taper [1/m] (zero for a prismatic section): the shift of
        ``lambda`` by the fibre tilt and the warping's drift, and the amplitude's rate
        ``a'/a`` for ``phi`` normalised by ``int g . g dA = 1`` (module notes).
        At a repeated eigenvalue the modes are turned to the taper's branches (R13 section
        6e); a term that has no single-mode value there (the transport of a pair the taper
        splits, for one) is NaN, with a ``RuntimeWarning``.
    propagating : bool
        At a frequency (``SectionSpectrum(omega=)``): ``lambda`` is imaginary, a wave that
        travels along the beam without decay. Its ``lam`` is the member of the pair with
        ``Im lambda > 0``. Always ``False`` at ``omega = 0``.
    coupled : int or None
        On a tapered section, the index into ``SectionSpectrum.coupled`` of the group of
        modes this one turns into along the beam (a turning point: its branch meets or
        nearly meets another's), or ``None``. Its own ``lam_rate``, ``lam_shift`` and
        ``transport`` then hold only right at the station; carry the group's amplitudes
        (``CoupledModes``) instead (R13 section 6f).
    """

    lam: complex
    phi: npt.NDArray[np.complex128]
    decay_length: float
    wavelength: float
    in_plane_fraction: float
    wall_fraction: float
    label: str
    residual: float
    lam_rate: complex = 0j
    lam_shift: complex = 0j
    transport: complex = 0j
    propagating: bool = False
    coupled: Optional[int] = None

    @property
    def local_rate(self) -> complex:
        """``lambda + lam_shift + transport`` [1/m]: the local ``d ln a / dx`` of a mode
        along a tapered beam to first order in the taper (``lambda`` when prismatic)."""
        return self.lam + self.lam_shift + self.transport


@dataclass
class CoupledModes:
    """Modes of a tapered section that turn into one another along the beam (R13 section
    6f): near a turning point two (or more) branches of the spectrum meet or nearly meet,
    where a single mode's first-order terms fail (its ``lam_rate`` and ``transport`` grow
    as the gap closes). The group is carried together, in a basis of the span of its
    modes, ``g ~ sum_j basis_j(x) a_j(x)`` with

        a' = (generator + (x - x_s) generator_rate) a,  g ~ (basis + (x - x_s) basis_rate) a

    to first order in the taper, through the turning point: the generator's eigenvalues
    are the branches' local rates on either side, real pairs that merge into a complex
    pair (or the reverse) included.

    Attributes
    ----------
    modes : tuple of int
        Indices into ``SectionSpectrum.modes`` of the group's members found among the
        kept modes.
    lam : ndarray (k,)
        The station's eigenvalues [1/m] of the whole group (members beyond ``n_modes``
        included).
    basis : ndarray (k, n_nodes, 3)
        A basis of the span of the group's modes (nodal displacements, the material
        points' own), in which the amplitudes ``a`` are given: orthonormal in
        ``int g_i . g_j dA`` (bilinear), as a single mode is normalised.
    basis_rate : ndarray (k, n_nodes, 3)
        Its rate along the beam [1/m] at fixed material point: the basis at ``x`` is
        ``basis + (x - x_s) basis_rate``, transported without turning within the span
        (``Phi^T A Phi'`` is the symmetric ``-Phi^T A_x Phi / 2``).
    lam_matrix : ndarray (k, k)
        The station's ``lambda``s in the basis [1/m] (its eigenvalues are ``lam``):
        ``E Phi + G Phi S - M Phi S^2 = 0``.
    generator : ndarray (k, k)
        ``a'`` per ``a`` at the station [1/m]: ``lam_matrix`` plus the tilt and drift
        shift and the span's transport (the matrix forms of ``lam_shift`` and
        ``transport``). Its eigenvalues depend on the basis' gauge; the field
        ``g = Phi a`` does not.
    generator_rate : ndarray (k, k)
        Its rate along the beam [1/m^2] (the matrix form of ``lam_rate``).
    """

    modes: Tuple[int, ...]
    lam: npt.NDArray[np.complex128]
    basis: npt.NDArray[np.complex128]
    basis_rate: npt.NDArray[np.complex128]
    lam_matrix: npt.NDArray[np.complex128]
    generator: npt.NDArray[np.complex128]
    generator_rate: npt.NDArray[np.complex128]

    def branches(self, x: float = 0.0) -> npt.NDArray[np.complex128]:
        """The group's ``lambda`` [1/m] a distance ``x`` [m] along the beam from the station,
        to first order: the eigenvalues of ``lam_matrix + x generator_rate``, sorted by real
        part. They follow the frozen stations' branches through the turning point, where a
        single mode's ``lam + x lam_rate`` cannot."""
        lam = np.linalg.eigvals(self.lam_matrix + x * self.generator_rate)
        return lam[np.lexsort((lam.imag, lam.real))]

    def amplitudes(self, a0: npt.ArrayLike, x: float, x0: float = 0.0, steps: int = 64) -> npt.NDArray[np.complex128]:
        """The amplitudes ``a(x)`` from ``a(x0) = a0`` (distances from the station [m]),
        integrating ``a' = (generator + x generator_rate) a`` (midpoint exponentials)."""
        a = np.asarray(a0, dtype=np.complex128).copy()
        xs = np.linspace(x0, x, int(steps) + 1)
        for p, q in zip(xs[:-1], xs[1:]):
            a = sla.expm((q - p) * (self.generator + 0.5 * (p + q) * self.generator_rate)) @ a
        return a


class SectionSpectrum:
    """Central space and slowest decaying solutions of a prismatic ``SolidSectionAnalysis``.

    Parameters
    ----------
    analysis : SolidSectionAnalysis
        The section, straight, curved or twisted. A tapered one (``taper_rates``) gives the
        spectrum of its frozen station with each eigenvalue's rate along the beam
        (``SpectralMode.lam_rate``); ``analysis`` is then the station and ``tapered`` the
        tapered analysis.
    n_modes : int
        How many decaying eigenvalues with ``Re lambda < 0`` to find, slowest first (each
        complex conjugate counts once). Their ``-lambda`` partners are found with them.
    shift : complex, optional
        Look for the eigenvalues nearest ``shift`` [1/m] instead of the slowest ones (a
        complex shift solves in complex arithmetic). The default sits just off zero.
    omega : float
        Angular frequency [rad/s] of a harmonic motion ``g e^{i omega t}`` (R17 section 3.6).
        The pencil gains the section's inertia, ``E - omega^2 M_rho``; ``lambda = 0`` is then
        no longer an eigenvalue (below the first cut-on frequency the 12 central solutions
        become the beam's waves: two travelling, extension and torsion, and the bending pair,
        travelling and evanescent), so nothing is projected out and ``modes`` lists the
        propagating waves first (``SpectralMode.propagating``), then the decaying modes.
        ``central_basis`` and ``central_flexibility`` stay those of ``omega = 0``.
    spin : (float, 3-vector), optional
        ``(Omega, axis)``: the section is in a frame spinning at ``Omega`` [rad/s] about
        ``axis`` (section axes, ``x`` along the beam; R17 section 3.8). The pencil gains the
        spin softening ``K_soft`` and, at ``omega > 0``, the Coriolis term
        ``i omega G_c``: it is then complex, its eigenvalues no longer pair as
        ``+-lambda``, and ``modes`` lists the waves travelling both ways. The steady
        stresses of the spin are not added: pass them as ``prestress``.
    prestress : array (m, 6), optional
        A steady stress state at the analysis' quadrature points (section axes, Voigt
        ``[xx, yy, zz, yz, xz, xy]``, or ``LoadResponse.stresses`` as it comes; scale a
        load's by its amplitude, a centrifugal one by ``Omega^2``): its geometric stiffness joins
        the pencil (R17.2). On a tapered section it is the station's, frozen.

    turning : float
        On a tapered section: a mode that picks up more than this share of another mode
        along the beam within its own decay length (by the single-mode first order) is
        carried with it as a group (``coupled``, R13 section 6f). Default ``TURNING``.

    With ``spin`` or ``prestress`` the rigid motions are no longer all free, so the
    spectrum is solved as at a frequency (nothing projected out, Newton-refined), and
    eigenvalues at zero (a motion the prestress and spin leave free) are left out of
    ``modes``.

    Notes
    -----
    ``modes`` lists the decaying modes sorted by ``|Re lambda|`` (then ``Im lambda``);
    ``central_basis`` the 12-dimensional central space; ``central_flexibility`` the 6 x 6
    flexibility read off the central space alone, which reproduces
    ``analysis.flexibility()`` to round-off.
    """

    def __init__(self, analysis, n_modes: int = 12, shift: Optional[complex] = None, *,
                 omega: float = 0.0, spin: Optional[Tuple[float, Sequence[float]]] = None,
                 prestress: Optional[npt.ArrayLike] = None, turning: float = TURNING) -> None:
        if n_modes < 1:
            raise ValueError("n_modes must be at least 1")
        if not np.isfinite(turning) or turning < 0.0:
            raise ValueError("turning must be a finite share >= 0")
        #: share of another mode picked up within a decay length above which modes are coupled
        self.turning = float(turning)
        omega = float(omega)
        if not np.isfinite(omega) or omega < 0.0:
            raise ValueError("omega must be a finite angular frequency >= 0 [rad/s]")
        #: angular frequency [rad/s] of the harmonic motion (0: the static spectrum)
        self.omega = omega
        #: the tapered analysis, or ``None`` for a prismatic section
        self.tapered = None
        if getattr(analysis, "taper_rates", None) is not None:
            self.tapered = analysis
            analysis = analysis._straight
        self.analysis = analysis
        self.n_modes = int(n_modes)
        nodes = analysis.mesh.nodes
        span = nodes.max(axis=0) - nodes.min(axis=0)
        #: the length [m] that nondimensionalises lambda (the larger extent of the section)
        self.length = float(max(span.max(), 1e-300))
        self.shift = None if shift is None else complex(shift)
        #: ``(Omega, unit axis)`` of the spinning frame, or ``None``
        self.spin: Optional[Tuple[float, npt.NDArray[np.float64]]] = None
        if spin is not None:
            from anisotropic_section_model.solid.section_dynamics import _axis

            rate, axis = spin
            if not np.isfinite(float(rate)):
                raise ValueError("spin rate must be finite [rad/s]")
            self.spin = (float(rate), _axis(axis))
        #: the steady stresses (m, 6), or ``None``
        self.prestress = None
        if prestress is not None:
            if isinstance(prestress, list) and prestress and isinstance(prestress[0], tuple):
                prestress = [row[-1] for row in prestress]        # LoadResponse.stresses
            S = np.asarray(prestress, dtype=np.float64)
            if S.shape != (len(analysis._points), 6):
                raise ValueError(f"prestress must be (m, 6) with m = {len(analysis._points)} quadrature points of "
                                 f"the {'station' if self.tapered is not None else 'section'}, got {S.shape}")
            self.prestress = S

    @property
    def _plain(self) -> bool:
        """The static pencil of R13: no frequency, spin or prestress (the central space is
        projected out)."""
        return self.omega == 0.0 and self.spin is None and self.prestress is None

    @property
    def _paired(self) -> bool:
        """``Q(lambda)^T = Q(-lambda)``: false only with the Coriolis term."""
        return self.spin is None or self.omega == 0.0 or self.spin[0] == 0.0

    # ------------------------------------------------------------------ #
    # Operators (free warping coordinates, nondimensional: mu = lambda L)
    # ------------------------------------------------------------------ #
    @cached_property
    def _ops(self) -> Tuple[sp.csr_matrix, sp.csr_matrix, sp.csr_matrix]:
        """``(E, G, M)`` of the pencil, nondimensional, with the frequency, spin and prestress
        terms (``_base_ops`` without them)."""
        E, G, M = self._base_ops
        if self._plain:
            return E, G, M
        L = self.length
        T = self.analysis.T
        if self.prestress is not None:
            from anisotropic_section_model.solid.section_dynamics import prestress_operators

            ps = prestress_operators(self.analysis, self.prestress)
            xx, xs, ss = (T.T @ ps[k] @ T for k in ("xx", "xs", "ss"))
            E = (E + 0.5 * (ss + ss.T)).tocsr()
            G = (G + (xs.T - xs) / L).tocsr()
            M = (M + 0.5 * (xx + xx.T) / L ** 2).tocsr()
        if self.omega > 0.0:
            E = (E - self.omega ** 2 * self._inertia).tocsr()
        if self.spin is not None:
            soft, cor = self._spin_ops
            E = (E + soft).tocsr()
            if self.omega > 0.0 and self.spin[0] != 0.0:
                E = (E + 1j * self.omega * cor).tocsr()
        return E, G, M

    @cached_property
    def _spin_ops(self) -> Tuple[sp.csr_matrix, sp.csr_matrix]:
        """``(K_soft, G_c)`` on the free coordinates (dimensional)."""
        from anisotropic_section_model.solid.mode_basis import _Operators
        from anisotropic_section_model.solid.section_dynamics import spin_operators

        assert self.spin is not None
        T = self.analysis.T
        soft, cor = spin_operators(_Operators(self.analysis).full["M"], *self.spin)
        soft = T.T @ soft @ T
        return (0.5 * (soft + soft.T)).tocsr(), (T.T @ cor @ T).tocsr()

    @cached_property
    def _base_ops(self) -> Tuple[sp.csr_matrix, sp.csr_matrix, sp.csr_matrix]:
        """R13's static pencil ``(E, G, M)``, nondimensional."""
        an = self.analysis
        m = an._matrices
        E, Cx = m["E"], m["Cx"]
        if "Mx" in m:
            Mx = m["Mx"]
        else:
            nf = an.n_full
            rows, cols, vals = [], [], []
            for p in an._points:
                k = p.weight * p.Nx.T @ p.C @ p.Nx
                rr, cc = np.meshgrid(p.dofs, p.dofs, indexing="ij")
                rows.append(rr.ravel())
                cols.append(cc.ravel())
                vals.append(k.ravel())
            Mf = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nf, nf))
            Mx = (an.T.T @ Mf @ an.T).tocsr()
        L = self.length
        G = ((Cx - Cx.T) / L).tocsr()
        M = (0.5 * (Mx + Mx.T) / L ** 2).tocsr()
        E = (0.5 * (E + E.T)).tocsr()
        return E, G, M

    @cached_property
    def _inertia(self) -> sp.csr_matrix:
        """``M_rho = int rho N^T N dA`` on the free coordinates (the station's)."""
        from anisotropic_section_model.solid.mode_basis import _Operators

        T = self.analysis.T
        M = T.T @ _Operators(self.analysis).full["M"] @ T
        return (0.5 * (M + M.T)).tocsr()

    def cut_on_frequencies(self, count: int = 6) -> npt.NDArray[np.float64]:
        """The section's lowest ``count`` cut-on frequencies [rad/s], ascending: the
        ``omega`` at which ``lambda = 0`` is an eigenvalue, ``E phi = omega^2 M_rho phi``
        (a motion uniform along the beam, the section's own in-plane and warping
        resonances; R17 section 3.7). The zero frequencies of ``E``'s null space (the plane
        rigid motions of a straight section) are left out. Above the first cut-on a section
        deformation travels along the beam as a wave of its own: a beam model without it
        is valid only below (``ModeBasis.frequency_limit``)."""
        if count < 1:
            raise ValueError("count must be at least 1")
        if self.spin is None and self.prestress is None:
            return _cut_on(self.analysis, int(count))
        # spinning or prestressed (R17 section 3.8): K = E + K_sigma + K_soft, and the
        # Coriolis term makes it gyroscopic, (K + i omega G_c - omega^2 M_rho) phi = 0
        E = self._base_ops[0]
        if self.prestress is not None:
            from anisotropic_section_model.solid.section_dynamics import prestress_operators

            T = self.analysis.T
            ss = T.T @ prestress_operators(self.analysis, self.prestress)["ss"] @ T
            E = E + 0.5 * (ss + ss.T)
        cor = None
        if self.spin is not None:
            soft, cor = self._spin_ops
            E = E + soft
            if self.spin[0] == 0.0:
                cor = None
        return _cut_on_gyroscopic(E.tocsc(), self._inertia.tocsc(), cor, int(count))

    @property
    def n(self) -> int:
        """Warping unknowns (three per free node)."""
        return self.analysis.n_dof

    @cached_property
    def _kernel_parts(self) -> None:
        if _n_parts(self.analysis.mesh) > 1:
            raise ValueError("the mesh is in more than one part (walls that share no nodes and no ties); "
                             "each part moves rigidly on its own, which a section's spectrum cannot hold")

    @cached_property
    def _kernel(self) -> npt.NDArray[np.float64]:
        """The four rigid null vectors of ``E`` (three translations and the in-plane rotation)."""
        an = self.analysis
        if _n_parts(an.mesh) > 1:
            raise ValueError("the mesh is in more than one part (walls that share no nodes and no ties); "
                             "each part moves rigidly on its own, which a section's spectrum cannot hold")
        free = an._free_nodes
        full = an._full_modes[:, :4]
        rows = (3 * free[:, None] + np.arange(3)[None, :]).ravel()
        K = full[rows]
        Q, _ = np.linalg.qr(K)
        E = self._ops[0]
        scale = abs(E).sum(axis=1).max()
        if np.abs(E @ Q).max() > 1e-8 * scale:
            raise ValueError("the section's in-plane stiffness has a null space other than the rigid motions "
                             "(a mesh of disconnected parts?)")
        return Q

    @staticmethod
    def _orth(V: npt.NDArray[np.float64], tol: float = 1e-9) -> npt.NDArray[np.float64]:
        U, s, _ = np.linalg.svd(V, full_matrices=False)
        return U[:, s > tol * s[0]] if s.size and s[0] > 0 else U[:, :0]

    @cached_property
    def central_generator(self) -> Optional[npt.NDArray[np.float64]]:
        """The 12 x 12 ``A`` of the central solutions of a curved or twisted section,
        ``y' = A y`` for ``y = [u, theta, F]`` (engine frame), or ``None`` when straight.

        A central solution is a rigid motion of the section plus the Saint-Venant warping of
        its forces, ``g = [R, W] y`` with ``R`` the six rigid motions and ``W`` the warping
        per unit force. The forces turn with the frame, ``F' = T_k F``, and the rigid part
        follows the beam's kinematics in the turning frame,
        ``u' = -k x u - e_1 x theta + gamma``, ``theta' = -k x theta + kappa``, with the beam
        strains ``(gamma, kappa)`` of ``psi = P F``. Its eigenvalues are 0 and the frame's
        rates ``+-i |k|``: the central eigenvalues of a curved or twisted section."""
        if getattr(self.analysis, "_rates", None) is None:
            return None
        return self._generator

    @cached_property
    def _generator(self) -> npt.NDArray[np.float64]:
        """``central_generator`` at the section's rates, zero rates for a straight section
        (then nilpotent: the Jordan chains of ``lambda = 0``)."""
        an = self.analysis
        rates = getattr(an, "_rates", None)
        k1, k2, k3 = (0.0, 0.0, 0.0) if rates is None else rates
        K = np.array([[0.0, -k3, k2], [k3, 0.0, -k1], [-k2, k1, 0.0]])
        e1x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])
        P = np.asarray(an._solution["P0"])
        gamma, kappa = P[[0, 3, 4]], P[[5, 1, 2]]          # psi = [eps, k_y, k_z, g_xy, g_xz, phi]
        A = np.zeros((12, 12))
        A[0:3, 0:3], A[0:3, 3:6], A[0:3, 6:] = -K, -e1x, gamma
        A[3:6, 3:6], A[3:6, 6:] = -K, kappa
        A[6:, 6:] = _rate_map(rates)
        return A

    @cached_property
    def central_basis(self) -> npt.NDArray[np.float64]:
        """Orthonormal basis (2n, 12) of the central invariant space of the pencil: states
        ``(g, L g')`` of the Saint-Venant solutions, ``[R, W] y`` and ``[R, W] A y`` with
        ``A`` the generator of the central solutions (``central_generator``; for a straight
        section its zero-rate form, whose eigenvalue 0 carries the Jordan chains).

        The states are read off the section's own Saint-Venant solution, so the space is
        12-dimensional by construction. (Before SM-017 a straight section's space was grown
        chain by chain from the rigid motions with a rank tolerance, which over-counted it on
        sections of high stiffness contrast.) Raises if the 12 states are not independent or
        do not carry the section's flexibility."""
        an = self.analysis
        if self.central_generator is None:
            _ = self._kernel              # one part, and no in-plane mechanism besides the rigid motions
        else:
            _ = self._kernel_parts        # curved or twisted: E's null space is not the plane rigid motions
        A = self._generator
        free = an._free_nodes
        rows = (3 * free[:, None] + np.arange(3)[None, :]).ravel()
        Phi = np.hstack([an._full_modes[rows], an._solution["W0_free"]])
        V = np.vstack([Phi, self.length * Phi @ A])
        # the warping per unit force is many decades below the rigid motions
        V = self._orth(V / np.linalg.norm(V, axis=0))
        with stage("anisotropic_section_model", "section_spectrum") as rec:
            rec.set("central_dimension", int(V.shape[1]))
        if V.shape[1] != 12:
            raise ValueError(f"the section's central space has {V.shape[1]} independent states, not 12")
        return V

    @cached_property
    def _left_central(self) -> npt.NDArray[np.float64]:
        E, G, M = self._ops
        n = self.n
        V = self.central_basis
        return np.vstack([G @ V[:n] - M @ V[n:], V[:n]])

    def _B(self, z: npt.NDArray) -> npt.NDArray:
        n = self.n
        M = self._ops[2]
        return np.concatenate([z[:n], M @ z[n:]]) if z.ndim == 1 else np.vstack([z[:n], M @ z[n:]])

    @cached_property
    def _projector(self):
        V, Y = self.central_basis, self._left_central
        YB = np.ascontiguousarray(self._B(Y).T)          # Y^T B_ (B_ is symmetric)
        W = np.ascontiguousarray(V @ np.linalg.inv(YB @ V))

        def project(z):
            return z - W @ (YB @ z)

        return project

    @cached_property
    def central_flexibility(self) -> npt.NDArray[np.float64]:
        """The 6 x 6 flexibility from the central space alone: on every central state the
        energy per unit length ``e^T C e / 2`` (``e = B g + N_x g'``) equals ``F^T S F / 2``
        with ``F`` its section forces. Matches ``analysis.flexibility()`` to round-off."""
        an = self.analysis
        n = self.n
        V = self.central_basis
        Vf = an.T @ V[:n]
        Vd = an.T @ V[n:] / self.length
        F = np.zeros((6, V.shape[1]))
        U = np.zeros((V.shape[1], V.shape[1]))
        for p in an._points:
            eps = p.B @ Vf[p.dofs] + p.Nx @ Vd[p.dofs]
            sig = p.C @ eps
            F += p.weight * p.Z.T @ sig
            U += p.weight * eps.T @ sig
        Fp = np.linalg.pinv(F, rcond=1e-10)
        S = Fp.T @ U @ Fp
        return 0.5 * (S + S.T)

    # ------------------------------------------------------------------ #
    # Decaying spectrum
    # ------------------------------------------------------------------ #
    def _solve_pencil(self, sigma: complex):
        E, G, M = self._ops
        n = self.n
        Q = (E + sigma * G - sigma ** 2 * M).tocsc()
        if isinstance(sigma, complex) and sigma.imag != 0.0:
            Q = Q.astype(np.complex128)
        else:
            sigma = float(np.real(sigma))
            if np.iscomplexobj(Q.data):
                Q = Q.astype(np.complex128)
        lu = spla.splu(Q)
        GmM = (G - sigma * M).tocsr()

        def apply(z):
            b = self._B(z)
            b1, b2 = b[:n], b[n:]
            x1 = lu.solve(np.asarray(b2 - GmM @ b1))
            return np.concatenate([x1, b1 + sigma * x1])

        return apply

    @cached_property
    def _eigen(self) -> Tuple[npt.NDArray[np.complex128], npt.NDArray[np.complex128]]:
        n = self.n
        L = self.length
        sigma: complex = 1e-3 if self.shift is None else self.shift * L
        complex_shift = isinstance(sigma, complex) and sigma.imag != 0.0
        apply = self._solve_pencil(sigma)
        dtype = np.complex128 if complex_shift or np.iscomplexobj(self._ops[0].data) else np.float64
        if not self._plain:
            # no defective eigenvalue at zero: the central solutions are found with the rest
            def project(z):
                return z

            n_central = 0
            k = min(2 * n - 2, 4 * self.n_modes + 32)
        else:
            project = self._projector
            n_central = self.central_basis.shape[1]
            F, S = self.central_flexibility, np.asarray(self.analysis.flexibility)
            err = float(np.abs(F - S).max() / np.abs(S).max())
            if err > _CENTRAL_FLEXIBILITY_RTOL:
                raise ValueError(f"the central space does not carry the section's flexibility (relative "
                                 f"difference {err:.2e}); its spectrum would be wrong")
            k = min(2 * n - n_central - 2, 4 * self.n_modes + 8)

        def matvec(v):
            v = np.asarray(v).ravel()
            return project(apply(project(v)))

        op = spla.LinearOperator((2 * n, 2 * n), matvec=matvec, dtype=dtype)
        v0 = project(np.random.default_rng(0).standard_normal(2 * n)).astype(dtype)
        with stage("anisotropic_section_model", "section_spectrum") as rec:
            nu, Z = spla.eigs(op, k=k, which="LM", v0=v0, ncv=min(2 * n - n_central - 1, max(2 * k + 1, 20)))
            rec.set("eigenvalues", int(k))
        mu = sigma + 1.0 / nu
        if not self._plain:
            mu, Z = self._refine(mu, Z)
        return mu / L, Z

    def _refine(self, mu: npt.NDArray[np.complex128], Z: npt.NDArray[np.complex128]
                ) -> Tuple[npt.NDArray[np.complex128], npt.NDArray[np.complex128]]:
        """Newton (nonlinear inverse iteration) on ``Q(mu) phi = 0`` for each eigenvalue that
        does not grow into ``x > 0``. At a frequency the 12 central solutions sit close to zero
        as a cluster of near-defective eigenvalues (the Jordan chains of ``omega = 0``
        split), which costs the Arnoldi run digits on the rest (relative residuals up to
        1e-6 at ``omega`` of 1 rad/s); two or three steps restore round-off."""
        E, G, M = self._ops
        n = self.n
        mu = np.array(mu, dtype=np.complex128)
        Z = np.array(Z, dtype=np.complex128)
        for i in np.flatnonzero(mu.real <= 1e-4 * np.abs(mu)):
            m = complex(mu[i])
            phi = Z[:n, i] / np.linalg.norm(Z[:n, i])
            for _ in range(4):
                try:
                    lu = spla.splu((E + m * G - m ** 2 * M).astype(np.complex128).tocsc())
                except RuntimeError:                # Q(m) exactly singular: m is already exact
                    break
                u = lu.solve(np.asarray((G - 2.0 * m * M) @ phi, dtype=np.complex128))
                step = complex(np.vdot(phi, phi) / np.vdot(phi, u))
                m -= step
                phi = u / np.linalg.norm(u)
                if abs(step) <= 1e-14 * abs(m):
                    break
            mu[i] = m
            Z[:, i] = np.concatenate([phi, m * phi])
        return mu, Z

    @cached_property
    def modes(self) -> List[SpectralMode]:
        """The decaying modes with ``Re lambda < 0``, slowest first (see ``SpectralMode``)."""
        lam, Z = self._eigen
        n = self.n
        an = self.analysis
        E, G, M = self._ops
        Escale = float(abs(E).sum(axis=1).max())
        tol = 1e-6 * np.abs(lam).max()
        travelling = set()
        zero = set()
        if not self._plain:
            # a motion the prestress and spin leave free: an eigenvalue at zero
            zero = {i for i in range(lam.size) if abs(lam[i]) <= 1e-9 * np.abs(lam).max()}
            # a wave: |Re lambda| at round-off of |lambda| (Q(i k) is Hermitian, so a
            # travelling wave's k is real up to the Arnoldi residual); a paired pencil
            # lists one of +-i k, a gyroscopic one both directions
            travelling = {i for i in range(lam.size)
                          if i not in zero and abs(lam[i].real) <= _PROPAGATING * abs(lam[i])
                          and (lam[i].imag > 0.0 or not self._paired)}
        keep = [i for i in range(lam.size) if lam[i].real < -tol and i not in travelling and i not in zero]
        keep.sort(key=lambda i: (round(abs(lam[i].real) / tol), lam[i].imag))
        keep = sorted(travelling, key=lambda i: lam[i].imag) + keep
        if not keep:
            raise ValueError("no decaying eigenvalue was found: every eigenvalue returned is the shift, so the "
                             "central space was not projected out")
        kept = keep[:self.n_modes]
        self._kept = kept
        firsts = self._first_orders(kept) if self.tapered is not None else {}
        group_of = {i: g for g, members in enumerate(self._groups) for i in members}
        out: List[SpectralMode] = []
        for i in kept:
            phi = Z[:n, i]
            first: Tuple[complex, complex, complex] = (0j, 0j, 0j)
            if i in firsts:
                first, adapted = firsts[i]
                if adapted is not None:
                    phi = adapted
            mu = lam[i] * self.length
            res = np.linalg.norm((E @ phi) + mu * (G @ phi) - mu ** 2 * (M @ phi)) / (Escale * np.linalg.norm(phi))
            full = an.T @ phi
            inp, wall, norm = self._fractions(full, lam[i])
            full = full / np.sqrt(norm)
            wave = i in travelling
            lam_i = complex(0.0, lam[i].imag) if wave else complex(lam[i])
            re = 0.0 if wave else abs(lam[i].real)
            im = abs(lam[i].imag)
            if wall > 0.5:
                label = THROUGH_THICKNESS
            elif inp > IN_PLANE_SHARE:
                label = IN_PLANE
            else:
                label = OUT_OF_PLANE
            out.append(SpectralMode(lam_i, full.reshape(-1, 3), 1.0 / re if re > 0.0 else np.inf,
                                    2.0 * np.pi / im if im > 1e-9 * re else np.inf, inp, wall, label, float(res),
                                    *first, propagating=wave, coupled=group_of.get(i)))
        return out

    @cached_property
    def _taper_ops(self) -> Tuple[sp.csr_matrix, sp.csr_matrix, sp.csr_matrix]:
        """``(E_x, G_x, M_x)``: the rates along the tapered beam of the station's pencil
        ``E + lambda G - lambda^2 M`` (dimensional), at fixed material point and with the
        station's own (untilted) material stiffness."""
        assert self.tapered is not None
        t = self.tapered._taper_matrices(untilted=True)
        Cx_x = t["Cx_x"]
        E_x = t["E_x"]
        if self.omega > 0.0 or self.spin is not None:
            from anisotropic_section_model.solid.mode_basis import _Operators
            from anisotropic_section_model.solid.section_dynamics import spin_operators

            T = self.tapered.T
            mass_x = _Operators(self.tapered).rates["M"]
            if self.omega > 0.0:
                E_x = (E_x - self.omega ** 2 * (T.T @ mass_x @ T)).tocsr()
            if self.spin is not None:                  # the spin terms follow the mass; the prestress is frozen
                soft_x, cor_x = spin_operators(mass_x, *self.spin)
                E_x = (E_x + T.T @ soft_x @ T).tocsr()
                if self.omega > 0.0 and self.spin[0] != 0.0:
                    E_x = (E_x + 1j * self.omega * (T.T @ cor_x @ T)).tocsr()
        return E_x, (Cx_x - Cx_x.T).tocsr(), t["Mx_x"]

    @cached_property
    def _taper_terms(self):
        """The station's first-order pencil change ``(dE, dG, dM)`` (fibre tilt and drift: the
        tapered analysis' operators less the station's), the coefficient rates ``Cx_x``,
        ``Mx_x``, the area operator ``A`` and its rate ``A_x`` (free coordinates)."""
        assert self.tapered is not None
        st, tp = self.analysis, self.tapered
        T = st.T
        mt = tp._matrices
        # the tilt and drift change only R13's static pencil: the inertia and the spin have
        # none, and the prestress is the station's
        E, G, M = self._base_ops
        L = self.length
        G0, M0 = G * L, M * L ** 2
        dE = (mt["E"] - E).tocsr()
        dG = ((mt["Cx"] - mt["Cx"].T) - G0).tocsr()
        dM = (mt["Mx"] - M0).tocsr()
        t = tp._taper_matrices(untilted=True)
        A = (T.T @ st._mass_matrix @ T).tocsr()
        return dE, dG, dM, t["Cx_x"], t["Mx_x"], A, t["area_x"]

    def _left_space(self, lam: complex, k: int) -> npt.NDArray[np.complex128]:
        """``k`` left eigenvectors at ``lam`` (columns, ``psi^T Q(lambda) = 0``): the right
        ones at ``-lam`` when the pencil pairs (``Q(lambda)^T = Q(-lambda)``), else by block
        inverse iteration on ``Q(lambda)^T`` (the Coriolis term breaks the pairing)."""
        from anisotropic_section_model.solid.mode_basis import _eigenspace

        if self._paired:
            return _eigenspace(self, -lam, k)
        E, G, M = self._ops
        mu = complex(lam) * self.length
        sigma = mu * (1.0 + 1e-9) + 1e-9j * abs(mu)
        lu = spla.splu((E + sigma * G - sigma ** 2 * M).T.astype(np.complex128).tocsc())
        X = np.random.default_rng(1).standard_normal((E.shape[0], k)).astype(np.complex128)
        for _ in range(3):
            X = lu.solve(X)
            X = X / np.linalg.norm(X, axis=0) if k == 1 else np.linalg.qr(X)[0]
        return X

    def _first_orders(self, kept: List[int]) -> Dict[int, Tuple[Tuple[complex, complex, complex],
                                                             Optional[npt.NDArray[np.complex128]]]]:
        """The first-order terms of the kept modes, by index into ``_eigen``: for each, the
        ``(lam_rate, lam_shift, transport)`` and the mode's vector if a repeated eigenvalue
        turned it (``None`` otherwise). A simple eigenvalue goes through ``_first_order``;
        the modes of a repeated one together through ``_first_order_repeated`` (SM-012)."""
        from anisotropic_section_model.solid.mode_basis import _SAME, _eigenspace

        lam_all, Z = self._eigen
        n = self.n
        out: Dict[int, Tuple[Tuple[complex, complex, complex], Optional[npt.NDArray[np.complex128]]]] = {}
        for i in kept:
            if i in out:
                continue
            lam = complex(lam_all[i])
            group = [j for j in kept if abs(lam_all[j] - lam) <= _SAME * abs(lam)]
            k = max(len(group), int(np.sum(np.abs(lam_all - lam) <= _SAME * abs(lam))))
            if k == 1:
                out[i] = (self._first_order(lam, Z[:n, i]), None)
                continue
            Phi = Z[:n, group] if len(group) == k else _eigenspace(self, lam, k)
            for j, (terms, phi) in zip(group, self._first_order_repeated(lam, Phi)):
                out[j] = (terms, phi)
        return out

    def _first_order_repeated(self, lam: complex, Phi: npt.NDArray[np.complex128]
                              ) -> List[Tuple[Tuple[complex, complex, complex], npt.NDArray[np.complex128]]]:
        """``(lam_rate, lam_shift, transport)`` and the vector (free coordinates) of each mode
        of an eigenvalue of multiplicity ``k`` with eigenspace ``Phi`` (n, k): degenerate
        perturbation on the eigenspace (R13 section 6e). With ``D = Psi^T Q_lambda Phi``
        (``Psi`` the eigenspace at ``-lambda``), the rates of the branches are the
        eigenvalues of ``-D^-1 Psi^T Q_x Phi`` and the shifts of ``-D^-1 Psi^T dQ Phi``; the
        modes are turned to the basis that makes them diagonal. The transport is the
        diagonal of the amplitudes' first-order system, turned diagonal the same way.

        Where the first order of a single mode does not hold, its terms are NaN with a
        ``RuntimeWarning``: a defective eigenvalue (``D`` singular), shifts that couple the
        branches, a repeated eigenvalue that the taper splits (the branches cross at the
        station: their transport is not first order), a transport system that does not
        turn diagonal, or a vector with ``phi^T A phi`` near zero (the bilinear
        normalisation of the transport fails)."""
        E, G, M = self._ops
        L = self.length
        G0, M0 = G * L, M * L ** 2
        E_x, G_x, M_x = self._taper_ops
        dE, dG, dM, Cx_x, Mx_x, A, A_x = self._taper_terms
        n, k = Phi.shape
        nan = complex(np.nan, np.nan)

        def ql(X):
            return G0 @ X - 2.0 * lam * (M0 @ X)

        def qx(X):
            return E_x @ X + lam * (G_x @ X) - lam ** 2 * (M_x @ X)

        def dq(X):
            return dE @ X + lam * (dG @ X) - lam ** 2 * (dM @ X)

        def scalar(X):
            return np.linalg.norm(X - np.trace(X) / k * np.eye(k)) <= 1e-6 * max(np.linalg.norm(X), 1e-300)

        def offdiag(X):
            return np.linalg.norm(X - np.diag(np.diag(X))) > 1e-6 * max(np.abs(np.diag(X)).max(), 1e-300)

        def fail(why):
            warnings.warn(f"SectionSpectrum: lambda = {lam:.6g} [1/m] is repeated {k} times and {why}; its "
                          "first-order taper terms are NaN (SM-012)", RuntimeWarning, stacklevel=4)

        Psi = self._left_space(lam, k)
        D = Psi.T @ ql(Phi)
        if np.linalg.cond(D) > 1e10:
            fail("defective (its left and right eigenvectors do not pair)")
            return [((nan, nan, nan), Phi[:, j]) for j in range(k)]
        Rm = -np.linalg.solve(D, Psi.T @ qx(Phi))
        Sm = -np.linalg.solve(D, Psi.T @ dq(Phi))
        split = not scalar(Rm)
        if split:
            W = np.linalg.eig(Rm)[1]
        elif not scalar(Sm):
            W = np.linalg.eig(Sm)[1]
        else:
            W = np.eye(k, dtype=np.complex128)
        Q = (E + lam * G0 - lam ** 2 * M0).tocsc()
        for _ in range(4):
            Phi = Phi @ W
            nrm = np.einsum("ij,ij->j", Phi, A @ Phi)
            herm = np.einsum("ij,ij->j", Phi.conj(), A @ Phi).real
            Psit = Psi @ np.linalg.inv(Psi.T @ ql(Phi)).T             # Psit^T Q_lambda Phi = I
            rate = np.diag(-Psit.T @ qx(Phi))
            Sr = -Psit.T @ dq(Phi)
            shift = np.diag(Sr)
            if split or offdiag(Sr) or np.any(np.abs(nrm) <= 1e-8 * herm):
                break
            Phi = Phi / np.sqrt(nrm)
            Psit = Psit * np.sqrt(nrm)
            Qlp = ql(Phi)
            Tm = np.zeros((k, k), dtype=np.complex128)
            for j in range(k):
                rows = np.vstack([(G0.T @ Psit[:, i] - 2.0 * lam * (M0 @ Psit[:, i])) if i != j else A @ Phi[:, j]
                                  for i in range(k)])
                bordered = sp.bmat([[Q, sp.csc_matrix(Qlp)], [sp.csc_matrix(rows), None]], format="csc")
                b = np.zeros(k, dtype=np.complex128)
                b[j] = -0.5 * (Phi[:, j] @ (A_x @ Phi[:, j]))
                dphi = spla.spsolve(bordered.astype(np.complex128), np.concatenate([-qx(Phi[:, [j]])[:, 0], b]))[:n]
                Tm[:, j] = -(Psit.T @ ql(dphi) - rate[j] * (Psit.T @ (M0 @ Phi[:, j]))
                             - Psit.T @ (Cx_x.T @ Phi[:, j] + lam * (Mx_x @ Phi[:, j])))
            if not offdiag(Tm):
                return [((complex(rate[j]), complex(shift[j]), complex(Tm[j, j])), Phi[:, j]) for j in range(k)]
            W = np.linalg.eig(Tm)[1]
        if split:
            fail("the taper splits it (the branches cross at the station)")
        elif offdiag(Sr):
            fail("the taper's tilt and drift couple its modes")
        elif np.any(np.abs(nrm) <= 1e-8 * herm):
            fail("a mode has phi^T A phi near zero")
        else:
            fail("its amplitudes stay coupled along the beam")
        bad_shift = (not split) and offdiag(Sr)
        return [((complex(rate[j]), nan if bad_shift else complex(shift[j]), nan), Phi[:, j]) for j in range(k)]

    def _first_order(self, lam: complex, phi: npt.NDArray[np.complex128]) -> Tuple[complex, complex, complex]:
        """``(lam_rate, lam_shift, transport)`` of the eigenpair ``(lam, phi)`` (free
        coordinates; module notes, R13 sections 6c and 6d). The left eigenvector is the
        eigenvector at ``-lam`` (``Q(lambda)^T = Q(-lambda)``: ``E``, ``M`` symmetric, ``G``
        skew); ``phi'`` solves the station's pencil differentiated along the beam, bordered
        by the normalisation ``phi^T A phi = 1``."""
        E, G, M = self._ops
        L = self.length
        G0, M0 = G * L, M * L ** 2
        E_x, G_x, M_x = self._taper_ops
        dE, dG, dM, Cx_x, Mx_x, A, A_x = self._taper_terms
        phi = phi / np.sqrt(phi @ (A @ phi))
        psi = self._left_space(lam, 1)[:, 0]
        Ql = G0 @ phi - 2.0 * lam * (M0 @ phi)
        den = psi @ Ql
        Qx = E_x @ phi + lam * (G_x @ phi) - lam ** 2 * (M_x @ phi)
        rate = -(psi @ Qx) / den
        Q = (E + lam * G0 - lam ** 2 * M0).tocsc()
        n = phi.size
        bordered = sp.bmat([[Q, sp.csc_matrix(Ql[:, None])], [sp.csc_matrix((A @ phi)[None, :]), None]], format="csc")
        sol = spla.spsolve(bordered.astype(np.complex128), np.concatenate([-Qx, [-0.5 * (phi @ (A_x @ phi))]]))
        dphi = sol[:n]
        shift = -(psi @ (dE @ phi + lam * (dG @ phi) - lam ** 2 * (dM @ phi))) / den
        transport = -(psi @ (G0 @ dphi - 2.0 * lam * (M0 @ dphi)) - rate * (psi @ (M0 @ phi))
                      - psi @ (Cx_x.T @ phi + lam * (Mx_x @ phi))) / den
        return complex(rate), complex(shift), complex(transport)

    # ------------------------------------------------------------------ #
    # Turning points: modes carried together (R13 section 6f)
    # ------------------------------------------------------------------ #
    @cached_property
    def _groups(self) -> List[List[int]]:
        """Groups (indices into ``_eigen``) of the kept modes that turn into one another
        along the beam. Mode ``i`` picks up ``c_ij = psi_j^T Q_x(lambda_i) phi_i /
        (psi_j^T Q_lambda(lambda_j) phi_j (lambda_i - lambda_j))`` of mode ``j`` per metre
        (unit vectors), so ``|c_ij| / |Re lambda_i|`` of it within its decay length; above
        ``turning`` the two are linked. Eigenvalues repeated to ``_SAME`` stay together (they
        are the repeated path's, R13 section 6e). A group links at least two distinct
        eigenvalues. Only decaying modes found by the Arnoldi run within ``_TURNING_WINDOW``
        of ``|lambda_i|`` are tried."""
        from anisotropic_section_model.solid.mode_basis import _SAME, _eigenvector

        if self.tapered is None or self.omega > 0.0:
            return []
        lam, Z = self._eigen
        n = self.n
        kept = list(self._kept)
        E_x, G_x, M_x = self._taper_ops
        E, G, M = self._ops
        L = self.length
        G0, M0 = G * L, M * L ** 2
        tol = 1e-6 * np.abs(lam).max()
        decaying = [j for j in range(lam.size) if lam[j].real < -tol]
        left: Dict[int, npt.NDArray[np.complex128]] = {}

        def psi(j):
            if j not in left:
                v = _eigenvector(self, -lam[j])
                left[j] = v / np.linalg.norm(v)
            return left[j]

        parent = {i: i for i in decaying}

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        linked: set = set()
        for i in kept:
            if i not in parent:
                continue
            li = complex(lam[i])
            phi = Z[:n, i] / np.linalg.norm(Z[:n, i])
            qx = E_x @ phi + li * (G_x @ phi) - li ** 2 * (M_x @ phi)
            for j in decaying:
                gap = complex(lam[j]) - li
                if j == i or abs(gap) > _TURNING_WINDOW * abs(li):
                    continue
                if abs(gap) <= _SAME * abs(li):
                    parent[find(j)] = find(i)
                    continue
                pj = psi(j)
                phj = Z[:n, j] / np.linalg.norm(Z[:n, j])
                den = pj @ (G0 @ phj - 2.0 * lam[j] * (M0 @ phj))
                c = abs(pj @ qx) / max(abs(den * gap), 1e-300)
                if c / abs(li.real) > self.turning:
                    parent[find(j)] = find(i)
                    linked.update((i, j))
        out: Dict[int, List[int]] = {}
        for i in decaying:
            out.setdefault(find(i), []).append(i)
        groups = []
        for members in out.values():
            if len(members) > 1 and linked & set(members) and set(members) & set(kept):
                groups.append(sorted(members, key=lambda j: (lam[j].real, lam[j].imag)))
        return groups

    @cached_property
    def coupled(self) -> List[CoupledModes]:
        """The groups of modes that turn into one another along a tapered beam (empty on a
        prismatic section or one whose modes stay apart), see ``CoupledModes``; a member's
        ``SpectralMode.coupled`` is its group's index here."""
        modes = self.modes
        lam = self._eigen[0]
        out = []
        for members in self._groups:
            idx = tuple(k for k, m in enumerate(modes) if any(abs(m.lam - lam[j]) <= 1e-12 * abs(lam[j])
                                                             for j in members))
            out.append(CoupledModes(idx, lam[members].astype(np.complex128), *self._group_terms(members)))
        return out

    def _group_terms(self, members: List[int]):
        """``(basis, basis_rate, lam_matrix, generator, generator_rate)`` of a group (R13 section 6f).
        With ``Phi`` a basis of the group's span, ``Phi^T A Phi = I`` (``E Phi + G Phi S - M Phi S^2 = 0``,
        ``S`` the station's ``lambda``s in that basis) and ``Psi`` the left span:

        - ``Phi'`` and ``S'`` from the pencil's rate along the beam,
          ``E_x Phi + G_x Phi S - M_x Phi S^2 + E Phi' + G (Phi' S + Phi S')
          - M (Phi' S^2 + Phi (S' S + S S')) = 0``, gauged by ``Phi^T A Phi' =
          -Phi^T A_x Phi / 2`` (the matrix form of ``int g . g dA`` held);
        - the shift ``dS``: one Newton step from ``S`` toward the solvent of the station's
          tilted and drifted pencil projected on the spans (first order);
        - the transport ``T`` from the first-order equation's solvability,
          ``Psi^T (G Phi T - M Phi (S T + T S)) = -Psi^T (G Phi' - 2 M Phi' S - M Phi S'
          - Cx_x^T Phi - Mx_x Phi S)``.
        """
        from anisotropic_section_model.solid.mode_basis import _eigenvector

        lam_all, Z = self._eigen
        n = self.n
        k = len(members)
        lam = lam_all[members].astype(np.complex128)
        E, G, M = self._ops
        L = self.length
        G0, M0 = G * L, M * L ** 2
        E_x, G_x, M_x = self._taper_ops
        dE, dG, dM, Cx_x, Mx_x, A, A_x = self._taper_terms
        Pe = Z[:n, members].astype(np.complex128)
        Phi, R = np.linalg.qr(Pe)
        W = sla.sqrtm(Phi.T @ (A @ Phi))                    # Phi^T A Phi = I (bilinear)
        Phi, R = Phi @ np.linalg.inv(W), W @ R
        Psi = np.linalg.qr(np.column_stack([_eigenvector(self, -lj) for lj in lam]))[0]
        S = R @ np.diag(lam) @ np.linalg.inv(R)
        I = np.eye(k)
        # Phi' and S': one sparse bordered system, unknowns vec(Phi') (n k) and vec(S') (k^2)
        S2 = S @ S
        blocks = [[(E if i == j else None) for j in range(k)] for i in range(k)]
        for i in range(k):                     # column i of the equation, column j of Phi'
            for j in range(k):
                b = S[j, i] * G0 - S2[j, i] * M0
                blocks[i][j] = b if blocks[i][j] is None else blocks[i][j] + b
        GP, MP, MPS = G0 @ Phi, M0 @ Phi, M0 @ (Phi @ S)
        Ccols = np.zeros((n * k, k * k), dtype=np.complex128)
        for p in range(k):
            for q in range(k):
                col = np.zeros((n, k), dtype=np.complex128)   # d(equation)/dS'_pq, by column
                col[:, q] += GP[:, p] - MPS[:, p]
                col -= np.outer(MP[:, p], S[q, :])
                Ccols[:, p + k * q] = col.reshape(-1, order="F")
        gauge = sp.block_diag([sp.csr_matrix(Phi.T @ A)] * k)
        Kb = sp.bmat([[sp.bmat(blocks), sp.csr_matrix(Ccols)], [gauge, None]], format="csc")
        rhs_eq = -(E_x @ Phi + G_x @ (Phi @ S) - M_x @ (Phi @ S2))
        rhs_g = -0.5 * (Phi.T @ (A_x @ Phi))
        sol = spla.spsolve(Kb.astype(np.complex128), np.concatenate([rhs_eq.reshape(-1, order="F"),
                                                                     rhs_g.reshape(-1, order="F")]))
        dPhi = sol[:n * k].reshape(n, k, order="F")
        dS = sol[n * k:].reshape(k, k, order="F")
        # the shift: the solvent of the tilted, drifted station pencil on the spans
        A0, A1, A2 = (Psi.T @ (X @ Phi) for X in (E + dE, G0 + dG, M0 + dM))
        res = A0 + A1 @ S - A2 @ S @ S                    # first order: one Newton step
        J = np.kron(I, A1) - np.kron(I, A2 @ S) - np.kron(S.T, A2)
        St = S + np.linalg.solve(J, -res.reshape(-1, order="F")).reshape(k, k, order="F")
        # the transport
        lhs = (np.kron(I, Psi.T @ GP) - np.kron(I, Psi.T @ (M0 @ (Phi @ S))) - np.kron(S.T, Psi.T @ MP))
        r = Psi.T @ (G0 @ dPhi - 2.0 * (M0 @ (dPhi @ S)) - MP @ dS - Cx_x.T @ Phi - Mx_x @ (Phi @ S))
        T = np.linalg.solve(lhs, -r.reshape(-1, order="F")).reshape(k, k, order="F")
        an = self.analysis
        basis = np.stack([(an.T @ Phi[:, j]).reshape(-1, 3) for j in range(k)])
        basis_rate = np.stack([(an.T @ dPhi[:, j]).reshape(-1, 3) for j in range(k)])
        return basis, basis_rate, S, St + T, dS

    @property
    def eigenvalues(self) -> npt.NDArray[np.complex128]:
        """``lambda`` [1/m] of ``modes``."""
        return np.array([m.lam for m in self.modes])

    @cached_property
    def all_eigenvalues(self) -> npt.NDArray[np.complex128]:
        """Every eigenvalue the Arnoldi run found [1/m], both signs, unsorted."""
        return self._eigen[0]

    def _fractions(self, full: npt.NDArray[np.complex128], lam: complex) -> Tuple[float, float, float]:
        """``(in_plane_fraction, wall_fraction, int |g|^2 dA)`` of a mode (module notes)."""
        an = self.analysis
        mesh = an.mesh
        norm = e_ss = e_wall = e_tot = 0.0
        for p in an._points:
            d = p.dofs
            u = p.N @ full[d].reshape(-1, 3)
            norm += p.weight * float(np.sum(np.abs(u) ** 2))
            eps = p.B @ full[d] + lam * (p.Nx @ full[d])
            sig = p.C @ eps
            al = np.deg2rad(mesh.alpha[p.element])
            cs, sn = np.cos(al), np.sin(al)
            R = np.array([[1.0, 0.0, 0.0], [0.0, cs, sn], [0.0, -sn, cs]])
            e = R @ _tensor(eps, engineering=True) @ R.T
            t = R @ _tensor(sig, engineering=False) @ R.T
            w = np.real(t * np.conj(e))
            e_tot += p.weight * float(np.sum(w))
            e_ss += p.weight * float(w[1, 1])
            e_wall += p.weight * float(w[2, 2] + 2.0 * w[1, 2] + 2.0 * w[0, 2])
        if e_tot <= 0.0:
            return 0.0, 0.0, norm
        return e_ss / e_tot, e_wall / e_tot, norm

    def biorthogonality(self) -> npt.NDArray[np.complex128]:
        """``Y^T B Z`` between the left and right vectors of every eigenvalue found, each
        left vector taken from the ``-lambda`` partner (``S_`` above); off-diagonal terms
        vanish for distinct eigenvalues. Unpaired eigenvalues are left out."""
        lam, Z = self._eigen
        n = self.n
        E, G, M = self._ops
        idx, partner = [], []
        for i in range(lam.size):
            j = int(np.argmin(np.abs(lam + lam[i])))
            if abs(lam[j] + lam[i]) < 1e-6 * abs(lam[i]):
                idx.append(i)
                partner.append(j)
        R = Z[:, idx]
        Zp = Z[:, partner]
        Y = np.vstack([G @ Zp[:n] - M @ Zp[n:], Zp[:n]])
        H = Y.T @ self._B(R)
        d = np.sqrt(np.abs(np.diag(H)))
        return H / np.outer(d, d)

    def compare(self, rates: npt.ArrayLike) -> List[Tuple[complex, Optional[complex], float]]:
        """Match a beam model's decay rates ``rates`` [1/m] (``gbt_decay_rates``,
        ``benscoter_decay_rates``) with the exact modes: for each exact mode, slowest first,
        ``(lambda_exact, lambda_model, |lambda_model - lambda_exact| / |lambda_exact|)`` with the
        nearest model rate, or ``(lambda_exact, None, inf)`` if the model has none."""
        r = np.asarray(rates, dtype=np.complex128).ravel()
        out: List[Tuple[complex, Optional[complex], float]] = []
        for lam in self.eigenvalues:
            if r.size == 0:
                out.append((complex(lam), None, float("inf")))
                continue
            k = int(np.argmin(np.abs(r - lam)))
            out.append((complex(lam), complex(r[k]), float(abs(r[k] - lam) / abs(lam))))
        return out


def _decay_rates(K: npt.NDArray[np.float64], L0: npt.NDArray[np.float64], L1: npt.NDArray[np.float64],
                 L2: npt.NDArray[np.float64], scale: float) -> npt.NDArray[np.complex128]:
    """Decaying exponential solutions ``X e^{lambda x}`` of the 1D model with energy
    ``int e^T K e dx / 2``, ``e = L0 X + L1 X' + L2 X''``: the roots of
    ``sum_ij (-1)^i L_i^T K L_j lambda^(i+j) X = 0`` (Euler-Lagrange), by companion
    linearisation in ``mu = lambda scale``. Returns ``Re lambda < 0``, slowest first; the
    roots at ``lambda = 0`` (the rigid motions and their chains) are left out."""
    nd = L0.shape[1]
    Ls = [L0, L1 / scale, L2 / scale ** 2]
    P = [np.zeros((nd, nd)) for _ in range(5)]
    for i in range(3):
        for j in range(3):
            P[i + j] += (-1) ** i * (Ls[i].T @ K @ Ls[j])
    deg = 4
    while deg > 0 and not np.any(P[deg]):
        deg -= 1
    N = nd * deg
    A = np.zeros((N, N))
    B = np.eye(N)
    for k in range(deg - 1):
        A[k * nd:(k + 1) * nd, (k + 1) * nd:(k + 2) * nd] = np.eye(nd)
    for k in range(deg):
        A[(deg - 1) * nd:, k * nd:(k + 1) * nd] = -P[k]
    B[(deg - 1) * nd:, (deg - 1) * nd:] = P[deg]
    mu = sla.eig(A, B, right=False)
    mu = mu[np.isfinite(mu)]
    mu = mu[(mu.real < -1e-4 * np.abs(mu)) & (np.abs(mu) > 1e-3)]
    mu = mu[np.lexsort((mu.imag, -mu.real))]
    return mu / scale


def _beam_rows(ne: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """``L0, L1`` rows of the six beam strains ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz,
    phi]`` from ``(u, v, w, theta_x, theta_y, theta_z)`` (engine frame), padded to ``ne``."""
    L0 = np.zeros((ne, 6))
    L1 = np.zeros((ne, 6))
    L1[0, 0] = L1[1, 4] = L1[2, 5] = L1[3, 1] = L1[4, 2] = L1[5, 3] = 1.0
    L0[3, 5] = -1.0
    L0[4, 4] = 1.0
    return L0, L1, np.zeros((ne, 6))


def _turning_rows(ne: int, rates: Sequence[float]) -> npt.NDArray[np.float64]:
    """The turning frame's part ``k x u``, ``k x theta`` of the six beam strains (rows as
    ``_beam_rows``: ``gamma = (eps, gamma_xy, gamma_xz)`` in rows 0, 3, 4 and
    ``kappa = (phi, kappa_y, kappa_z)`` in rows 5, 1, 2), padded to ``ne``."""
    k1, k2, k3 = (float(v) for v in rates)
    kx = np.array([[0.0, -k3, k2], [k3, 0.0, -k1], [-k2, k1, 0.0]])
    L0 = np.zeros((ne, 6))
    L0[np.ix_([0, 3, 4], [0, 1, 2])] = kx
    L0[np.ix_([5, 1, 2], [3, 4, 5])] = kx
    return L0


def gbt_decay_rates(stiffness: npt.ArrayLike, n_modes: int, scale: float = 1.0,
                    initial_curvature: Optional[Sequence[float]] = None) -> npt.NDArray[np.complex128]:
    """Decay rates ``lambda`` [1/m] (``Re lambda < 0``, slowest first) of a GBT beam with
    section stiffness ``stiffness`` on the strains ``[psi6, b'(p), b(p), a''(m), a'(m), a(m)]``
    (``CrossSectionModes.stiffness`` or ``SolidCrossSectionModes.stiffness``, ``m = n_modes``).
    ``scale`` [m] only conditions the eigenproblem (use the section's size, e.g.
    ``SectionSpectrum.length``). On a curved or twisted beam give its ``initial_curvature``
    ``(k1, k2, k3)`` (engine frame, as the section was solved): the beam strains are then
    those of the turning frame, ``u' + k x u + e1 x theta`` and ``theta' + k x theta``, and
    the cross-section amplitudes are their fields' own (R5 section 3.10); the central roots
    ``+-i |k|`` are left out with the rigid motions (any root with ``|Re lambda| < 1e-4 |lambda|``)."""
    K = np.asarray(stiffness, dtype=np.float64)
    m = int(n_modes)
    ne = K.shape[0]
    p = (ne - 6 - 3 * m) // 2
    if 6 + 2 * p + 3 * m != ne or p < 0:
        raise ValueError(f"a GBT stiffness of size {ne} does not have {m} cross-section modes")
    nd = 6 + p + m
    b0, b1, _ = _beam_rows(ne)
    if initial_curvature is not None and any(initial_curvature):
        b0 = b0 + _turning_rows(ne, initial_curvature)
    L0 = np.zeros((ne, nd))
    L1 = np.zeros((ne, nd))
    L2 = np.zeros((ne, nd))
    L0[:, :6], L1[:, :6] = b0, b1
    for j in range(p):
        L1[6 + j, 6 + j] = 1.0                       # b'
        L0[6 + p + j, 6 + j] = 1.0                   # b
    r = 6 + 2 * p
    for k in range(m):
        L2[r + k, 6 + p + k] = 1.0                   # a''
        L1[r + m + k, 6 + p + k] = 1.0               # a'
        L0[r + 2 * m + k, 6 + p + k] = 1.0           # a
    return _decay_rates(K, L0, L1, L2, scale)


def benscoter_decay_rates(benscoter_stiffness: npt.ArrayLike, scale: float = 1.0) -> npt.NDArray[np.complex128]:
    """Decay rates ``lambda`` [1/m] (``Re lambda < 0``, slowest first) of Benscoter's beam with
    the 8 x 8 section stiffness on ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi, d, psi']``
    (``benscoter_stiffness`` of either engine): the twist rate ``phi = theta_x'``, the warping
    amplitude ``psi`` and its deviation ``d = psi - theta_x'``. ``scale`` [m] as in
    ``gbt_decay_rates``."""
    K = np.asarray(benscoter_stiffness, dtype=np.float64)
    if K.shape != (8, 8):
        raise ValueError("benscoter_stiffness must be 8 x 8")
    b0, b1, _ = _beam_rows(8)
    L0 = np.zeros((8, 7))
    L1 = np.zeros((8, 7))
    L0[:, :6], L1[:, :6] = b0, b1
    L0[6, 6] = 1.0
    L1[6, 3] = -1.0
    L1[7, 6] = 1.0
    return _decay_rates(K, L0, L1, np.zeros((8, 7)), scale)


def _tensor(v: npt.ArrayLike, engineering: bool) -> npt.NDArray[np.complex128]:
    """3 x 3 tensor of a Voigt vector ``[xx, yy, zz, yz, xz, xy]`` (halving engineering shears)."""
    v = np.asarray(v)
    f = 0.5 if engineering else 1.0
    return np.array([[v[_XX], f * v[_XY], f * v[_XZ]],
                     [f * v[_XY], v[_YY], f * v[_YZ]],
                     [f * v[_XZ], f * v[_YZ], v[_ZZ]]])


def _n_parts(mesh) -> int:
    """Connected parts of a mesh, elements joined by shared nodes and by ties."""
    parent = list(range(mesh.nodes.shape[0]))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def join(a: int, b: int) -> None:
        ra, rb = root(int(a)), root(int(b))
        if ra != rb:
            parent[ra] = rb

    used: set[int] = set()
    for conn in mesh.elements:
        used.update(int(v) for v in conn)
        for v in conn[1:]:
            join(conn[0], v)
    for node, row in mesh.ties.items():
        for m, _ in row:
            join(node, m)
    return len({root(i) for i in used})


def _cut_on(analysis, count: int) -> npt.NDArray[np.float64]:
    """The ``count`` lowest nonzero ``omega`` [rad/s] of ``E phi = omega^2 M_rho phi`` on
    the free coordinates of ``analysis`` (``SectionSpectrum.cut_on_frequencies``)."""
    from anisotropic_section_model.solid.mode_basis import _Operators

    an = analysis
    if getattr(an, "taper_rates", None) is not None:
        an = an._straight
    T = an.T
    E = an._matrices["E"]
    E = (0.5 * (E + E.T)).tocsc()
    M = T.T @ _Operators(an).full["M"] @ T
    M = (0.5 * (M + M.T)).tocsc()
    if M.diagonal().max() <= 0.0:
        raise ValueError("the section has no mass (rho = 0), so it has no cut-on frequencies")
    n = E.shape[0]
    zeros = 6                                    # at most the six rigid motions sit at zero
    k = min(n - 2, count + zeros)
    # shift-invert just below zero: E - sigma M is positive definite
    scale = float(abs(E).sum(axis=1).max() / abs(M).sum(axis=1).max())
    sigma = -1e-6 * scale
    if n <= 400:
        w = sla.eigh(E.toarray(), M.toarray(), eigvals_only=True)
    else:
        w = spla.eigsh(E, k=k, M=M, sigma=sigma, which="LM", return_eigenvectors=False)
    w = np.sort(np.real(w))
    w = w[w > _ZERO * scale]
    if w.size < count and n > 400:
        k = min(n - 2, 2 * k)
        w = spla.eigsh(E, k=k, M=M, sigma=sigma, which="LM", return_eigenvectors=False)
        w = np.sort(np.real(w))
        w = w[w > _ZERO * scale]
    return np.sqrt(w[:count])


def _cut_on_gyroscopic(K: sp.csc_matrix, M: sp.csc_matrix, Gc: Optional[sp.csr_matrix], count: int
                       ) -> npt.NDArray[np.float64]:
    """The ``count`` lowest positive real ``omega`` [rad/s] of
    ``(K + i omega Gc - omega^2 M) phi = 0`` (``Gc`` skew, or ``None``), by shift-and-invert
    Arnoldi on the first-order form ``[[0, I], [K, i Gc]] z = omega [[I, 0], [0, M]] z``.
    A motion the spin leaves free (zero) and unstable roots (complex ``omega``) are left
    out; with ``Gc`` the roots of either sign are distinct (forward and backward whirl),
    so the list holds the positive ones of both."""
    n = K.shape[0]
    scale = float(abs(K).sum(axis=1).max() / abs(M).sum(axis=1).max())
    if Gc is None:
        Gc = sp.csr_matrix((n, n))
    Gi = (1j * Gc).tocsc()
    sigma = 1e-7 * np.sqrt(scale)
    Q = (K + sigma * Gi - sigma ** 2 * M).astype(np.complex128).tocsc()
    lu = spla.splu(Q)
    GmM = (Gi - sigma * M).tocsr()

    def apply(z):
        b1, b2 = z[:n], M @ z[n:]
        x1 = lu.solve(np.asarray(b2 - GmM @ b1, dtype=np.complex128))
        return np.concatenate([x1, b1 + sigma * x1])

    k = min(2 * n - 2, 4 * count + 16)
    op = spla.LinearOperator((2 * n, 2 * n), matvec=apply, dtype=np.complex128)
    v0 = np.random.default_rng(0).standard_normal(2 * n).astype(np.complex128)
    nu = spla.eigs(op, k=k, which="LM", v0=v0, return_eigenvectors=False)
    w = sigma + 1.0 / nu
    tiny = np.sqrt(_ZERO * scale)
    # a double root (the rigid whirl at omega = Omega is a Jordan pair) splits by the square
    # root of round-off into a near-real pair, so ``real`` is read loosely
    w = np.sort(w[(np.abs(w.imag) <= 1e-3 * np.abs(w)) & (w.real > tiny)].real)
    return w[:count]

