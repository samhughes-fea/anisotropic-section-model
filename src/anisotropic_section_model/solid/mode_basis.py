# anisotropic_section_model/solid/mode_basis.py
"""A basis of section fields for a beam whose nodes carry any field amplitudes.

On the 2D mesh of a ``SolidSectionAnalysis`` the section displacement is
``U(x) = Phi q(x)``: ``Phi`` (n_full, n) holds ``n`` nodal fields and ``q`` their
amplitudes along the beam. The 3D strain at a point is ``B U + N_x U'``, so the energy per
unit length is a quadratic form in the generalised strains ``[q', q]``::

    1/2 [q'; q]^T [[A, B], [B^T, C]] [q'; q]
    A = Phi^T K_xx Phi,  B = Phi^T K_xs Phi,  C = Phi^T K_ss Phi
    K_xx = int N_x^T C N_x dA,  K_xs = int N_x^T C B dA,  K_ss = int B^T C B dA

and the mass per unit length is ``Phi^T M Phi`` on ``q``. Only first derivatives of ``q``
appear: no field is slaved to another, and a field that mixes axial and in-plane motion
(as a decaying eigenvector of the section does) is one field. With ``q = c e^{lambda x}``
the beam's equation ``A q'' + (B - B^T) q' - C q = 0`` gives
``(lambda^2 A + lambda (B - B^T) - C) c = 0``, whose roots are exactly the ``lambda`` of the
section eigenvectors that ``Phi`` spans.

The first six fields are the plane-section motions ``[u, v, w, theta_x, theta_y, theta_z]``
(engine frame, ``u_x = u + z theta_y - y theta_z``, ``(u_y, u_z) = (v - z theta_x,
w + y theta_x)``); every other field is mass-orthogonal to them and the others are
mass-orthonormal among themselves (the area metric when the section has no mass).

Bases (``kind``):

- ``"beam"``: the plane-section motions and the Saint-Venant warping of the six beam
  strains and of their rates (Giavotto's ``W0`` and ``W1``, axial and in-plane parts
  together), less what they share with the plane-section motions.
- ``"solid_gbt"``: the fields of ``SolidCrossSectionModes`` with nothing slaved: the axial
  warping ``Omega_j``, the in-plane (Poisson) Saint-Venant warping per unit beam strain, the
  distortional fields ``d_k`` and their axial warping ``u_k``, each with its own amplitude;
  plus, for each axial field, its Poisson companion (the in-plane field that a unit axial
  gradient of it drives, ``K_ss s = -K_sx omega``), which lets walls thin and stretch round
  where the slaved GBT imposes ``sigma_nn = 0`` and ``N_ss = 0``.
- ``"spectral"``: the ``"beam"`` fields plus the real and imaginary parts of the
  ``n_modes`` slowest decaying eigenvectors of ``SectionSpectrum`` and of their ``-lambda``
  partners (the same mode decaying from the other end), each conjugate pair once. Every
  kept ``lambda`` (with ``-lambda`` and the conjugates) is then an exact root of the
  projected equation; the labels carry ``lam``, ``decay_length``, ``wavelength`` and the
  index of each field's real or imaginary ``partner``.

On a section solved with ``initial_curvature`` (a curved or twisted beam, P6d) the same
energy holds with the curved operators (``B`` carries the frame's turning, the metric is in
the weight): ``q`` are amplitudes in the turning frame and ``q'`` their derivative along the
reference axis in that frame, so the frame's turning is already in ``B`` and ``C`` and a
mode-basis beam on these matrices must not turn its fields again. The plane-section fields
then strain as the curved beam does, ``gamma = u' + k x u + e_1 x theta``,
``kappa = theta' + k x theta`` (``beam_strain_map``), the central roots of the projected
equation are 0 and the frame's rates ``+-i |k|``, and the ``"spectral"`` basis keeps the
curved section's decaying roots exactly. The section contract carries it from 3.6.

On a section solved with ``taper_rates`` (straight or curved) the fields ``Phi`` are the
station's, nodal values that follow the material points as the section moves along the
beam, and ``stiffness`` and ``mass`` are the tapered station's (the fibre tilt and the
drift ``B~`` in). ``stiffness_rate`` and ``mass_rate`` are their rates along the beam at
fixed material point (per unit length of the reference axis, from ``_taper_rates``), so a
beam on ``K(x) = K + (x - x_s) K_x`` meets the first-order tapered equation of R13 section
6d, ``x_s`` the station. The first six fields keep their meaning at the station; away from
it a rigid rotation held by constant ``q`` strains through the drift, which the rates carry.
``reach`` ``= |K| / |K_x|`` is the distance over which the first-order change stays small.
With the ``"spectral"`` basis the projected equation keeps each kept mode's ``lam_shift``
and ``lam_rate`` exactly (it holds both members of each ``+-lambda`` pair).

That is the ``"carried"`` description, a local one: carried fields are plane-section motions
at the station only, so along a span ``K + (x - x_s) K_x`` strains a rigid rotation. A beam
code that takes a basis at each station and shares the amplitudes between them
(``align_mode_basis``) rebuilds the fields along the beam, and needs
``description="rebuilt"``: ``U(x) = Phi(x) q(x)`` with ``U' = Phi q' + Phi_x q``, ``Phi_x``
(``fields_rate``) the rate of the station's own fields at fixed material point, so::

    B = Phi^T K_xs Phi + Phi^T K_xx Phi_x
    C = Phi^T K_ss Phi + Phi_x^T K_xs Phi + Phi^T K_xs^T Phi_x + Phi_x^T K_xx Phi_x

(R5 section 3.16). Its first six fields are plane-section motions everywhere: a rigid motion
of the beam strains nothing.

Public API
----------
ModeBasis, ModeLabel, solid_mode_basis, BASIS_KINDS, DESCRIPTIONS, SUPPORT_KINDS.
"""

from __future__ import annotations

import dataclasses
import warnings
from dataclasses import dataclass
from dataclasses import field as dc_field
from functools import cached_property
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.linalg as sla
import scipy.sparse.linalg as spla

from anisotropic_section_model.solid import section_dynamics as dyn

__all__ = ["ModeBasis", "ModeLabel", "solid_mode_basis", "BASIS_KINDS", "DESCRIPTIONS", "SUPPORT_KINDS"]

#: the bases ``solid_mode_basis`` builds
BASIS_KINDS: Tuple[str, ...] = ("beam", "solid_gbt", "spectral")
#: how the fields of a basis go along a tapered beam (``ModeBasis.description``)
DESCRIPTIONS: Tuple[str, ...] = ("carried", "rebuilt")
#: the support kinds ``ModeBasis.support_rows`` answers
SUPPORT_KINDS: Tuple[str, ...] = ("clamp", "warping_free", "diaphragm", "fork")
#: relative size below which a field is taken as dependent on the ones before it
_RANK_TOL = 1e-9
#: rows of the bending rotations in each frame's amplitudes (their derivatives are the
#: bending curvatures: engine ``(kappa_y, kappa_z)``, B ``(kappa_X, kappa_Y)``)
_BENDING = {"engine": [4, 5], "B": [3, 4]}
#: size [bytes] of a geometric tensor above which ``solid_mode_basis`` warns
TENSOR_WARN_BYTES = 100 * 2 ** 20
#: two decaying eigenvalues closer than this (relative) are one repeated eigenvalue
_SAME = 1e-6
#: lowest cosine between a station's fields and those a step along the beam (``_fields_rate``):
#: the angle is of the order of the step (1e-3), so anything lower is a field that left the basis
_MIN_COSINE = 0.99


@dataclass(frozen=True)
class ModeLabel:
    """What one field of a ``ModeBasis`` is.

    ``kind``: ``"plane_section"``, ``"central"`` (Saint-Venant), ``"gbt_warping"``,
    ``"gbt_poisson"``, ``"gbt_distortion"``, ``"gbt_distortional_warping"`` or
    ``"poisson_companion"``. ``lam`` (complex), ``decay_length`` (``1/|Re lambda|``) and
    ``wavelength`` (``2 pi/|Im lambda|``) are set only for an eigenvector of the section
    (``None`` here). ``axial_fraction`` is the share of the field's mass norm in the axial
    displacement; ``taxonomy`` a short name; ``partner`` the index of its real or imaginary
    partner (``None``); ``source`` the basis it came from.
    """

    kind: str
    taxonomy: str
    axial_fraction: float
    source: str
    lam: Optional[complex] = None
    decay_length: Optional[float] = None
    wavelength: Optional[float] = None
    partner: Optional[int] = None


@dataclass(frozen=True, eq=False)
class ModeBasis:
    """Generalised section matrices of a basis of ``n`` fields (see the module docstring).

    ``stiffness`` (2n, 2n) on ``[q', q]``, ``mass`` (n, n) on ``q``, ``labels`` one per
    field, ``supports`` the rows ``R`` (k, n) with ``R q = 0`` per support kind. ``frame``
    is ``"engine"`` (first six fields ``[u, v, w, theta_x, theta_y, theta_z]``) or ``"B"``
    (first six on ``axes.DISPLACEMENTS``); the other amplitudes are scalars in either.
    ``rates`` are the rates of a section solved on a curved or twisted beam, in the basis'
    frame: engine ``(k1, k2, k3)`` (twist, curvatures) or B ``(k_X, k_Y, k_Z)`` (the
    analysis' ``initial_curvature``); zero when straight. ``mapped`` turns them as it turns
    the rotation amplitudes. With rates the amplitudes are in the turning frame and the
    frame's turning is in ``stiffness`` already (module docstring).

    ``loads`` holds load vectors (2n,) on ``[q'; q]`` by name: a load that is the same at
    every station adds ``-[q'; q]^T f`` to the energy per unit length, so the beam's
    equations gain ``f`` (``solid_mode_basis(loads=)``; thermal, hygral and residual
    strains, R14 section 3c).

    ``damping`` is the loss stiffness (2n, 2n) on ``[q', q]``: ``stiffness`` with each
    point's ``C''`` in place of ``C`` (R16 section 3.4), or ``None`` when no material of the
    section is damped.

    ``fields`` (n_full, n), when set, are the nodal fields ``Phi`` on the analysis' full
    nodal vector (engine axes, 3 per node), so that ``U = fields @ q`` in this basis' frame
    (``mapped`` keeps that true). ``section_strength.SectionStrength.from_solid(mode_basis=)``
    recovers stresses from ``[q'; q]`` with them. Not part of the section contract.

    On a section solved with ``taper_rates``, ``stiffness_rate`` (2n, 2n) and ``mass_rate``
    (n, n) are the rates of ``stiffness`` and ``mass`` along the beam at fixed material
    point, about the solved station, per unit length of the reference axis;
    ``load_rates`` the rates of ``loads``; ``reach`` the length ``|K| / |K_x|`` (2-norms)
    over which the first-order change stays small (module docstring). All are ``None`` (or
    empty) on a prismatic section. ``support_rows`` hold at the station.

    ``description`` says how the fields go along a tapered beam (module docstring).
    ``"carried"``: the station's nodal values follow the material points, a local description
    about the station, with the rates above. ``"rebuilt"``: each station has its own fields,
    as when a beam code takes one basis per element and continues it with
    ``align_mode_basis``; ``fields_rate`` (n_full, n) is their rate ``Phi_x`` and every
    matrix, load vector and geometric term on ``[q'; q]`` counts ``U' = Phi q' + Phi_x q``.
    The rates above are then ``None`` (or empty). On a prismatic section the two are the same
    and ``fields_rate`` is ``None``.

    Section dynamics (``solid.section_dynamics``, R17), each ``None`` (or empty) unless
    asked for (``solid_mode_basis(geometric=, prestress_loads=)``):

    - ``geometric`` (6, 2n, 2n): the geometric stiffness ``K_sigma`` per unit section force,
      the force index in the frame's force order (engine ``FORCES``, B ``axes.FORCES``,
      the order of the 6 x 6). A prestress of section forces ``F`` adds
      ``1/2 [q'; q]^T (sum_i F_i geometric[i]) [q'; q]`` to the energy per unit length;
      each matrix is symmetric on the rows of ``stiffness``.
    - ``load_geometric`` (2n, 2n) by name: ``K_sigma`` of a load's own stresses at zero
      section force (R15), per unit amplitude of the load as given; a centrifugal load
      built with ``omega = 1`` gives the term per ``omega^2``.
    - ``mass_blocks`` (3, 3, n, n): ``J_kl = int rho Phi_k^T Phi_l dA``, the mass split by
      displacement direction (``k, l`` the frame's translation axes: engine ``x, y, z``,
      B ``X, Y, Z``), from which ``spin_softening`` and ``gyroscopic`` form the rotating
      frame's terms for any rotor axis. ``sum_k J_kk = mass``. Always filled.
    - ``mass_blocks_rate``: on a tapered section, the rate of ``mass_blocks`` along the
      beam (as ``mass_rate``). ``geometric`` and ``load_geometric`` are the tapered
      station's own values; their rates along the beam are not computed (R17 section 6).

    General prestress and Brazier flattening (P2c of the response-mode plan, R17 section
    3.9), each ``None`` unless asked for (``solid_mode_basis(geometric_tensor=, brazier=)``):

    - ``geometric_tensor`` (2n, 2n, 2n): ``T[i]`` is ``K_sigma`` of the unit state ``i`` of
      ``[q'; q]``, so a prebuckling state ``E = [q0'; q0]`` of the beam in this basis adds
      ``1/2 [q'; q]^T (sum_i E_i T[i]) [q'; q]`` to the energy per unit length. It holds
      ``geometric`` wherever the basis spans the Saint-Venant states (``beam`` and
      ``spectral`` kinds), and adds the stresses of warping, distortion and decaying fields.
    - ``brazier`` ``(T, Q)``: ``T`` (m, 2, 2n) and ``Q`` (m, m, 2, 2) over the ``m = n - 6``
      non-rigid fields, the curvature index the frame's bending curvatures (engine
      ``(kappa_y, kappa_z)``, B ``(kappa_X, kappa_Y)``), as ``SectionAnalysis.gbt_brazier``
      for the GBT modes (``solid.section_dynamics.brazier_terms``).

    On a tapered section both are the station's values (no rates).

    ``moments`` (n, 63): each field's signature, the moments of its displacement (engine
    components ``x, y, z``) against the monomials of degree up to 5 in the section
    coordinates scaled to the section's bounding box (``mode_moments``). They continue from
    one section to a similar one, so ``align_mode_basis`` can match two stations' bases
    without their meshes. ``mapped`` and ``rotated`` turn the rows; the columns stay in the
    engine components.

    Frequency limits (R17 section 3.7), set when the section has mass:

    - ``cut_on`` (k,): the section's own lowest cut-on frequencies [rad/s], ascending, the
      ``omega`` at which a motion uniform along the beam resonates (``lambda = 0`` of the
      section's pencil at ``omega``; ``SectionSpectrum.cut_on_frequencies``), at least one
      more than the basis can hold. The plane rigid motions' zeros are left out.
    - ``frequency_limit`` [rad/s]: the first of ``cut_on`` that the basis misses, the one
      where the basis' own cut-on (``basis_cut_on``, an upper bound of the exact one in
      order) is more than ``CUT_ON_TOL`` above it, or that the basis has no field for.
      Above it a section deformation travels along the beam that the basis cannot carry:
      a modal or transient run on this basis is valid only below it.

    On a tapered section both are the station's.
    """

    kind: str
    stiffness: npt.NDArray[np.float64]
    mass: npt.NDArray[np.float64]
    labels: Tuple[ModeLabel, ...]
    supports: Dict[str, npt.NDArray[np.float64]]
    frame: str = "engine"
    rates: Tuple[float, float, float] = (0.0, 0.0, 0.0)
    loads: Dict[str, npt.NDArray[np.float64]] = dc_field(default_factory=dict)
    damping: Optional[npt.NDArray[np.float64]] = None
    fields: Optional[npt.NDArray[np.float64]] = dc_field(default=None, repr=False, compare=False)
    stiffness_rate: Optional[npt.NDArray[np.float64]] = None
    mass_rate: Optional[npt.NDArray[np.float64]] = None
    load_rates: Dict[str, npt.NDArray[np.float64]] = dc_field(default_factory=dict)
    reach: Optional[float] = None
    geometric: Optional[npt.NDArray[np.float64]] = None
    load_geometric: Dict[str, npt.NDArray[np.float64]] = dc_field(default_factory=dict)
    mass_blocks: Optional[npt.NDArray[np.float64]] = None
    mass_blocks_rate: Optional[npt.NDArray[np.float64]] = None
    cut_on: Optional[npt.NDArray[np.float64]] = None
    frequency_limit: Optional[float] = None
    geometric_tensor: Optional[npt.NDArray[np.float64]] = dc_field(default=None, repr=False)
    brazier: Optional[Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]] = dc_field(default=None, repr=False)
    moments: Optional[npt.NDArray[np.float64]] = dc_field(default=None, repr=False)
    description: str = "carried"
    fields_rate: Optional[npt.NDArray[np.float64]] = dc_field(default=None, repr=False, compare=False)

    @property
    def n(self) -> int:
        return int(self.mass.shape[0])

    def support_rows(self, kind: str) -> npt.NDArray[np.float64]:
        """Rows ``R`` (k, n) with ``R q = 0`` at a support of this ``kind``.

        ``"clamp"`` holds every field. ``"warping_free"`` holds the six plane-section motions
        and leaves every other field free. ``"diaphragm"`` holds the section's in-plane
        shape (its in-plane motion is a rigid one), as a rib does. ``"fork"`` holds all
        in-plane motion and leaves the axial motion free.
        """
        if kind not in self.supports:
            raise ValueError(f"unknown support kind {kind!r}; expected one of {SUPPORT_KINDS}")
        return self.supports[kind].copy()

    @property
    def projected_coefficients(self) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """``(A, B, C)``: the blocks of ``stiffness`` on ``q'q'``, ``q'q`` and ``qq``."""
        n = self.n
        K = self.stiffness
        return K[:n, :n].copy(), K[:n, n:].copy(), K[n:, n:].copy()

    def beam_strain_map(self) -> npt.NDArray[np.float64]:
        """``S`` (6, 2n), engine frame: the beam strains ``[eps, kappa_y, kappa_z, gamma_xy,
        gamma_xz, phi]`` of the plane-section motions, ``e = S [q'; q]``. On a curved or
        twisted section (``rates``) the frame's turning adds ``k x u`` and ``k x theta``:
        ``gamma = u' + k x u + e_1 x theta``, ``kappa = theta' + k x theta``."""
        if self.frame != "engine":
            raise ValueError("beam_strain_map is defined in the engine frame")
        n = self.n
        S = np.zeros((6, 2 * n))
        S[0, 0] = 1.0                       # eps = u'
        S[1, 4] = 1.0                       # kappa_y = theta_y'
        S[2, 5] = 1.0                       # kappa_z = theta_z'
        S[3, 1], S[3, n + 5] = 1.0, -1.0    # gamma_xy = v' - theta_z
        S[4, 2], S[4, n + 4] = 1.0, 1.0     # gamma_xz = w' + theta_y
        S[5, 3] = 1.0                       # phi = theta_x'
        k1, k2, k3 = (float(r) for r in self.rates)
        if k1 or k2 or k3:
            K = np.array([[0.0, -k3, k2], [k3, 0.0, -k1], [-k2, k1, 0.0]])
            gam, kap = [0, 3, 4], [5, 1, 2]           # rows of (gamma_x, _y, _z), (kappa_x, _y, _z)
            for i in range(3):
                S[gam[i], n + 0:n + 3] += K[i]       # k x u
                S[kap[i], n + 3:n + 6] += K[i]       # k x theta
        return S

    def with_beam_stiffness_added(self, dK: npt.NDArray[np.float64]) -> "ModeBasis":
        """This basis with ``dK`` (6, 6, engine beam strains) added through the plane-section
        motions: ``stiffness + S^T dK S`` (a station modifier's coupling). ``damping`` is
        unchanged: the station modifiers refuse a damped section (``SectionAnalysis``)."""
        S = self.beam_strain_map()
        return dataclasses.replace(self, stiffness=self.stiffness + S.T @ np.asarray(dK, dtype=np.float64) @ S)

    def spin_softening(self, omega: float, axis) -> npt.NDArray[np.float64]:
        """``K_soft`` (n, n) on ``q`` of a spin ``omega`` [rad/s] about ``axis``: ``int rho
        Phi^T W^2 Phi dA``, negative semi-definite (``solid.section_dynamics.spin_softening``).

        ``axis`` is the spin's direction as a rotation vector in this basis' frame (the
        turning frame on a curved section): it maps between frames as the rotation
        amplitudes ``q[3:6]`` do, so in frame B it is the right-hand rule about B's axes."""
        return dyn.spin_softening(self._blocks(), omega, axis)

    def gyroscopic(self, omega: float, axis) -> npt.NDArray[np.float64]:
        """The Coriolis matrix ``G`` (n, n, skew) on ``q_dot`` of a spin ``omega`` [rad/s]
        about ``axis``, a rotation vector in this basis' frame as for ``spin_softening``
        (``solid.section_dynamics.gyroscopic``)."""
        return dyn.gyroscopic(self._blocks(), omega, axis)

    def prestress_stiffness(self, forces=None, loads: Optional[Mapping[str, float]] = None,
                            state=None) -> npt.NDArray[np.float64]:
        """``K_sigma`` (2n, 2n) of section forces ``forces`` (6,), in this basis' force
        order, plus ``amplitude * load_geometric[name]`` for each named load in ``loads``,
        plus ``sum_i state_i geometric_tensor[i]`` for a prebuckling state ``state`` (2n,)
        ``= [q0'; q0]`` of the beam in this basis. Give a state's stresses once: either as
        its forces (the Saint-Venant share) or as its amplitudes, not both."""
        n = self.n
        out = np.zeros((2 * n, 2 * n))
        if state is not None:
            if self.geometric_tensor is None:
                raise ValueError("this basis has no geometric tensor: build it with geometric_tensor=True")
            E = np.asarray(state, dtype=np.float64)
            if E.shape != (2 * n,):
                raise ValueError(f"state must be [q'; q] with {2 * n} amplitudes, got shape {E.shape}")
            out += np.einsum("i,iab->ab", E, self.geometric_tensor)
        if forces is not None:
            if self.geometric is None:
                raise ValueError("this basis has no geometric stiffness: build it with geometric=True")
            out += np.einsum("f,fab->ab", np.asarray(forces, dtype=np.float64), self.geometric)
        for name, amp in (loads or {}).items():
            if name not in self.load_geometric:
                raise KeyError(f"no prestress load {name!r}; have {sorted(self.load_geometric)}")
            out += float(amp) * self.load_geometric[name]
        return out

    def basis_cut_on(self) -> npt.NDArray[np.float64]:
        """The basis' own cut-on frequencies [rad/s], ascending, zeros left out: ``omega``
        of ``C q = omega^2 M q`` (``C`` the ``qq`` block of ``stiffness``), a motion uniform
        along the beam. By the minimax principle each is at or above the section's
        ``cut_on`` of the same order."""
        return _basis_cut_on(self.stiffness, self.mass)

    def brazier_energy(self, curvature, amplitudes, state) -> float:
        """The Brazier energy per unit length, ``a_k kappa_c T[k, c] E + 1/2 Q[k, l, c, d]
        a_k a_l kappa_c kappa_d``, of the bending curvatures ``curvature`` (2,), the
        non-rigid amplitudes ``amplitudes`` (n - 6,) and the state ``state`` = ``[q'; q]``
        (2n,) whose axial stress the lever arm changes."""
        if self.brazier is None:
            raise ValueError("this basis has no Brazier terms: build it with brazier=True")
        T, Q = self.brazier
        k = np.asarray(curvature, dtype=np.float64)
        a = np.asarray(amplitudes, dtype=np.float64)
        E = np.asarray(state, dtype=np.float64)
        return float(np.einsum("k,c,kce,e->", a, k, T, E) + 0.5 * np.einsum("klcd,k,l,c,d->", Q, a, a, k, k))

    def _blocks(self) -> npt.NDArray[np.float64]:
        if self.mass_blocks is None:
            raise ValueError("this basis has no mass blocks")
        return self.mass_blocks

    def mapped(self, L: npt.NDArray[np.float64], frame: str,
               force_map: Optional[npt.NDArray[np.float64]] = None) -> "ModeBasis":
        """The same basis in ``frame``, its first six amplitudes mapped by the orthogonal
        ``L`` (6, 6): ``q_new = blockdiag(L, I) q``; ``rates`` turn with the rotations,
        ``L[3:, 3:] rates``. ``mass_blocks`` turn their direction indices by ``L[:3, :3]``.
        ``force_map`` (6, 6, orthogonal) takes the section forces to the new frame's
        (``F_new = force_map F``) and turns ``geometric``'s force index; it is needed only
        when ``geometric`` is set. ``brazier``'s curvature index turns as the bending
        rotations do."""
        L = np.asarray(L, dtype=np.float64)
        Lq = np.eye(self.n)
        Lq[:6, :6] = L
        if self.geometric is not None and force_map is None:
            raise ValueError("mapping a basis with geometric stiffness needs force_map")
        K2 = L[np.ix_(_BENDING[frame], _BENDING[self.frame])]
        out = self._transformed(Lq, L[:3, :3], K2, np.eye(6) if force_map is None else force_map)
        return dataclasses.replace(out, frame=frame,
                                   rates=_triple(L[3:, 3:] @ np.asarray(self.rates, dtype=np.float64)))

    def rotated(self, R: npt.NDArray[np.float64]) -> "ModeBasis":
        """The same span with its non-rigid fields turned by the orthogonal ``R``
        (n - 6, n - 6): new fields ``Phi_new = Phi blockdiag(I, R)^T``, so the amplitudes are
        ``q_new = blockdiag(I, R) q`` and every matrix follows (a beam on the basis has the
        same response). The first six fields stay. Each new field takes the label of the old
        field it draws most on. Used by ``align_mode_basis``."""
        n = self.n
        R = np.asarray(R, dtype=np.float64)
        if R.shape != (n - 6, n - 6):
            raise ValueError(f"R must be ({n - 6}, {n - 6}), got {R.shape}")
        if not np.allclose(R @ R.T, np.eye(n - 6), atol=1e-10):
            raise ValueError("R must be orthogonal")
        Lq = np.eye(n)
        Lq[6:, 6:] = R
        out = self._transformed(Lq, np.eye(3), np.eye(2), np.eye(6))
        pick = [int(k) for k in np.argmax(np.abs(R), axis=1)]
        labels = list(self.labels[:6])
        inverse = {old: new for new, old in enumerate(pick)} if len(set(pick)) == len(pick) else None
        for new, old in enumerate(pick):
            lab = self.labels[6 + old]
            partner = lab.partner
            if partner is not None:
                partner = None if inverse is None or partner - 6 not in inverse else 6 + inverse[partner - 6]
            labels.append(dataclasses.replace(lab, partner=partner))
        return dataclasses.replace(out, labels=tuple(labels))

    def _transformed(self, Lq, L3, K2, force_map) -> "ModeBasis":
        """Every field with the amplitudes mapped by the orthogonal ``Lq`` (n, n), the mass
        blocks' direction indices by ``L3``, the Brazier curvature index by ``K2`` and the
        geometric stiffness' force index by ``force_map``."""
        n = self.n
        L2 = np.zeros((2 * n, 2 * n))
        L2[:n, :n], L2[n:, n:] = Lq, Lq
        Ln = Lq[6:, 6:]
        geo = self.geometric
        if geo is not None:
            geo = np.einsum("gf,ab,fbc,dc->gad", np.asarray(force_map, dtype=np.float64), L2, geo, L2)

        def turn(J):
            return None if J is None else np.einsum("ka,lb,ij,abjm,nm->klin", L3, L3, Lq, J, Lq)

        tensor = self.geometric_tensor
        if tensor is not None:
            tensor = np.einsum("ij,ak,jkl,bl->iab", L2, L2, tensor, L2)
        brazier = self.brazier
        if brazier is not None:
            Tb, Qb = brazier
            brazier = (np.einsum("ik,cd,kde,fe->icf", Ln, K2, Tb, L2),
                       np.einsum("ik,jl,ac,klcd,bd->ijab", Ln, Ln, K2, Qb, K2))
        return dataclasses.replace(
            self,
            stiffness=L2 @ self.stiffness @ L2.T,
            mass=Lq @ self.mass @ Lq.T,
            damping=None if self.damping is None else L2 @ self.damping @ L2.T,
            supports={k: R @ Lq.T for k, R in self.supports.items()},
            loads={k: L2 @ f for k, f in self.loads.items()},
            fields=None if self.fields is None else self.fields @ Lq.T,
            fields_rate=None if self.fields_rate is None else self.fields_rate @ Lq.T,
            stiffness_rate=None if self.stiffness_rate is None else L2 @ self.stiffness_rate @ L2.T,
            mass_rate=None if self.mass_rate is None else Lq @ self.mass_rate @ Lq.T,
            load_rates={k: L2 @ f for k, f in self.load_rates.items()},
            geometric=geo,
            load_geometric={k: L2 @ X @ L2.T for k, X in self.load_geometric.items()},
            mass_blocks=turn(self.mass_blocks),
            mass_blocks_rate=turn(self.mass_blocks_rate),
            geometric_tensor=tensor,
            brazier=brazier,
            moments=None if self.moments is None else Lq @ self.moments,
        )


# ---------------------------------------------------------------------- #
# Section operators on the full nodal vector (3 per node: g_x, g_y, g_z)
# ---------------------------------------------------------------------- #
class _Operators:
    def __init__(self, analysis) -> None:
        self.analysis = analysis
        self.tapered = getattr(analysis, "taper_rates", None) is not None

    @cached_property
    def rates(self) -> Dict[str, sp.csr_matrix]:
        """On a tapered section, the rates along the beam at fixed material point of ``xx``,
        ``xs``, ``ss`` and ``M`` (the station's material stiffness, ``B`` before the drift,
        as ``SolidSectionAnalysis._taper_matrices``, with the material's own rate ``C0_x``)."""
        from anisotropic_section_model.solid.section_analysis import _taper_rates

        an = self.analysis
        nf = an.n_full
        mesh = an.mesh
        keys = ("xx", "xs", "ss", "M")
        rows, cols = [], []
        vals: Dict[str, list] = {k: [] for k in keys}
        by_el: Dict[int, list] = {}
        for p in an._energy_points:
            by_el.setdefault(p.element, []).append(p)
        for pts in by_el.values():
            d = pts[0].dofs
            nd = d.size
            blk = {k: np.zeros((nd, nd)) for k in keys}
            e = pts[0].element
            rho = float(mesh.density(e)) if e < len(mesh.elements) else 0.0
            for p in pts:
                _, B_x, Nx_x, w_x = _taper_rates(p)
                w, C, B, Nx = p.weight, p.C0, p.B0, p.Nx
                CB, CN = C @ B, C @ Nx
                blk["xx"] += w_x * Nx.T @ CN + w * (Nx_x.T @ CN + CN.T @ Nx_x)
                blk["xs"] += w_x * Nx.T @ CB + w * (Nx_x.T @ CB + CN.T @ B_x)
                blk["ss"] += w_x * B.T @ CB + w * (B_x.T @ CB + CB.T @ B_x)
                if rho:
                    NN = rho * np.kron(np.outer(p.N, p.N), np.eye(3))
                    blk["M"] += w_x * NN
                    if p.S is not None:                  # the unknowns' map changes along the beam
                        blk["M"] += w * (NN @ p.S + p.S.T @ NN)
                if p.C0_x is not None:                   # the material's own change
                    CrB, CrN = p.C0_x @ B, p.C0_x @ Nx
                    blk["xx"] += w * Nx.T @ CrN
                    blk["xs"] += w * Nx.T @ CrB
                    blk["ss"] += w * B.T @ CrB
            r, c = np.meshgrid(d, d, indexing="ij")
            rows.append(r.ravel())
            cols.append(c.ravel())
            for k in keys:
                vals[k].append(blk[k].ravel())
        r, c = np.concatenate(rows), np.concatenate(cols)
        return {k: sp.csr_matrix((np.concatenate(v), (r, c)), shape=(nf, nf)) for k, v in vals.items()}

    @cached_property
    def full(self) -> Dict[str, sp.csr_matrix]:
        an = self.analysis
        nf = an.n_full
        mesh = an.mesh
        walls = an._loss_neighbours if mesh.has_damping else None
        damped = bool(mesh.has_damping) and walls is None
        keys = ("xx", "xs", "ss", "M", "A") + (("xx_d", "xs_d", "ss_d") if damped else ())
        rows, cols = [], []
        vals: Dict[str, list] = {k: [] for k in keys}
        by_el: Dict[int, list] = {}
        for p in an._energy_points:
            by_el.setdefault(p.element, []).append(p)
        for pts in by_el.values():
            d = pts[0].dofs
            nd = d.size
            blk = {k: np.zeros((nd, nd)) for k in keys}
            e = pts[0].element
            rho = float(mesh.density(e)) if e < len(mesh.elements) else 0.0
            for p in pts:
                w, C, B, Nx = p.weight, p.C, p.B, p.Nx
                blk["xx"] += w * Nx.T @ C @ Nx
                blk["xs"] += w * Nx.T @ C @ B
                blk["ss"] += w * B.T @ C @ B
                if damped and p.Cd is not None:
                    Cd = p.Cd
                    blk["xx_d"] += w * Nx.T @ Cd @ Nx
                    blk["xs_d"] += w * Nx.T @ Cd @ B
                    blk["ss_d"] += w * B.T @ Cd @ B
                NN = np.kron(np.outer(p.N, p.N), np.eye(3))
                blk["M"] += w * rho * NN
                blk["A"] += w * NN
            r, c = np.meshgrid(d, d, indexing="ij")
            rows.append(r.ravel())
            cols.append(c.ravel())
            for k in keys:
                vals[k].append(blk[k].ravel())
        r, c = np.concatenate(rows), np.concatenate(cols)
        out = {k: sp.csr_matrix((np.concatenate(v), (r, c)), shape=(nf, nf)) for k, v in vals.items()}
        if walls is not None:
            h = walls[0]
            plus, minus = (_Operators(x).full for x in walls[1:])
            out.update({f"{k}_d": (plus[k] - minus[k]) / (2.0 * h) for k in ("xx", "xs", "ss")})
        return out

    @cached_property
    def metric(self) -> sp.csr_matrix:
        """The mass operator, or the area one for a section without mass."""
        M = self.full["M"]
        return M if M.sum() > 0.0 else self.full["A"]

    @cached_property
    def plane(self) -> npt.NDArray[np.float64]:
        """The six rigid motions of the section, on the full nodal vector."""
        return self.analysis._full_modes


def _station(analysis):
    """The prismatic station of a tapered section (the analysis itself otherwise)."""
    return analysis._straight if getattr(analysis, "taper_rates", None) is not None else analysis


def _triple(v) -> Tuple[float, float, float]:
    a, b, c = (float(x) for x in v)
    return a, b, c


def _project_out(F: np.ndarray, Q: np.ndarray, G: sp.csr_matrix) -> np.ndarray:
    """``F`` less its ``G``-orthogonal projection on the columns of ``Q``."""
    if Q.shape[1] == 0:
        return F
    c = np.linalg.solve(Q.T @ (G @ Q), Q.T @ (G @ F))
    return F - Q @ c


def _orthonormal_columns(F: np.ndarray, G: sp.csr_matrix, scale: float) -> np.ndarray:
    """A ``G``-orthonormal basis of the span of ``F``'s columns, in their order; a column
    whose new part is below ``_RANK_TOL`` of ``scale`` is dropped."""
    out: list = []
    for j in range(F.shape[1]):
        f = F[:, j].copy()
        for _ in range(2):                              # twice: Gram-Schmidt with re-orthogonalisation
            for q in out:
                f -= q * float(q @ (G @ f))
        nrm = float(np.sqrt(max(f @ (G @ f), 0.0)))
        if nrm > _RANK_TOL * scale:
            out.append(f / nrm)
    return np.column_stack(out) if out else np.zeros((F.shape[0], 0))


def _norm_scale(F: np.ndarray, G: sp.csr_matrix) -> float:
    if F.shape[1] == 0:
        return 1.0
    return float(np.sqrt(max(np.max(np.einsum("ij,ij->j", F, G @ F)), 1e-300)))


def _companions(ops: _Operators, Fx: np.ndarray) -> np.ndarray:
    """In-plane fields driven by a unit axial gradient of each axial field (full nodal)."""
    an = ops.analysis
    T = an.T
    Kss = (T.T @ ops.full["ss"] @ T).tocsc()
    Kxs = T.T @ ops.full["xs"] @ T
    yz = an.node_map.in_plane
    G = (T.T @ ops.metric @ T).tocsr()
    # in-plane rigid motions on the free DOFs
    Pf = an.node_map.restrict(ops.plane)[:, [1, 2, 3]]
    Rr = Pf[yz]
    K = Kss[yz][:, yz]
    Gy = G[yz][:, yz]
    C = sp.csr_matrix(Gy @ Rr)
    S = sp.bmat([[K, C], [C.T, None]], format="csc")
    # the axial fields as free-DOF vectors
    Ff = an.node_map.restrict(Fx)
    rhs = -(Kxs.T @ Ff)[yz]
    sol = spla.splu(S).solve(np.vstack([rhs, np.zeros((3, rhs.shape[1]))]))
    out = np.zeros((an.n_dof, Fx.shape[1]))
    out[yz] = sol[:yz.size]
    return np.asarray(T @ out)


def _labels(Phi: np.ndarray, G: sp.csr_matrix, kinds, taxa, source: str) -> Tuple[ModeLabel, ...]:
    out: list = []
    for j in range(Phi.shape[1]):
        f = Phi[:, j]
        fx = np.zeros_like(f)
        fx[0::3] = f[0::3]
        tot = float(f @ (G @ f))
        out.append(ModeLabel(kind=kinds[j], taxonomy=taxa[j],
                             axial_fraction=float(fx @ (G @ fx)) / tot if tot > 0 else 0.0, source=source))
    return tuple(out)


def _supports(Phi: np.ndarray, G: sp.csr_matrix, plane: np.ndarray) -> Dict[str, np.ndarray]:
    n = Phi.shape[1]
    inplane = Phi.copy()
    inplane[0::3] = 0.0
    Gin = inplane.T @ (G @ inplane)
    # in-plane rigid motions (v, w, theta_x) and the in-plane part of each field less them
    Rr = plane[:, [1, 2, 3]].copy()
    Rr[0::3] = 0.0
    dev = _project_out(inplane, Rr, G)
    Gdev = dev.T @ (G @ dev)

    def rows(Gm: np.ndarray) -> np.ndarray:
        Gm = 0.5 * (Gm + Gm.T)
        lam, V = np.linalg.eigh(Gm)
        keep = lam > _RANK_TOL * max(float(lam.max()), 1e-300)
        return V[:, keep].T.copy()

    warp = np.zeros((6, n))
    warp[:, :6] = np.eye(6)
    return {"clamp": np.eye(n), "warping_free": warp, "diaphragm": rows(Gdev), "fork": rows(Gin)}


def _projected(Kxx, Kxs, Kss, Phi: npt.NDArray[np.float64],
               Phi_x: Optional[npt.NDArray[np.float64]] = None) -> npt.NDArray[np.float64]:
    """The matrix (2n, 2n) on ``[q'; q]`` of the section operators under ``U = Phi q`` and
    ``U' = Phi q' + Phi_x q`` (``Phi_x`` zero when ``None``)."""
    X = Kxx @ Phi
    A, B, C = Phi.T @ X, Phi.T @ (Kxs @ Phi), Phi.T @ (Kss @ Phi)
    if Phi_x is not None:
        D = Phi_x.T @ (Kxs @ Phi)
        B = B + X.T @ Phi_x
        C = C + D + D.T + Phi_x.T @ (Kxx @ Phi_x)
    K = np.block([[A, B], [B.T, C]])
    return 0.5 * (K + K.T)


def _fields(analysis, ops: _Operators, kind: str, n_modes: int, n_warping: Optional[int] = None):
    """The non-rigid fields of a basis (n_full, n - 6), the kinds and taxonomy names of all
    its fields and, for the ``"spectral"`` basis, the eigenvalue data of each decaying field
    by its index among the non-rigid ones. ``n_warping`` keeps that many of the
    ``"solid_gbt"`` basis' axial warping fields at most, the best determined ones."""
    extra: Dict[int, dict] = {}
    G = ops.metric
    P = ops.plane
    T = analysis.T
    kinds = ["plane_section"] * 6
    taxa = ["plane section"] * 6
    if kind == "beam":
        if n_modes:
            raise ValueError("the beam basis has no distortional modes (n_modes must be 0)")
        sol = _station(analysis)._solution  # a tapered section's fields are its station's
        W = np.hstack([sol["W0"], sol["W1"]])
        W = _project_out(W, P, G)
        E = _orthonormal_columns(W, G, _norm_scale(W, G))
        kinds += ["central"] * E.shape[1]
        taxa += ["saint-venant warping"] * E.shape[1]
    elif kind == "spectral":
        E, k_out, t_out, extra = _spectral_fields(analysis, ops, int(n_modes))
        kinds += k_out
        taxa += t_out
    else:
        from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes

        modes = SolidCrossSectionModes(_station(analysis), max_modes=max(int(n_modes), 1))
        if not 0 <= n_modes <= modes.n_modes:
            raise ValueError(f"asked for {n_modes} distortional modes; the section has {modes.n_modes}")
        Om = np.asarray(T @ modes._warping)
        if n_warping is not None:                       # they come in rising order of their share
            Om = Om[:, max(Om.shape[1] - int(n_warping), 0):]
        S = np.asarray(modes._poisson)
        D = np.asarray(T @ modes._modes[1][:, :n_modes])
        U = np.asarray(T @ modes._modes[2][:, :n_modes])
        axial = np.hstack([Om, U])
        comp = (_companions(_Operators(_station(analysis)) if ops.tapered else ops, axial) if axial.shape[1]
                else np.zeros((P.shape[0], 0)))
        groups = [(Om, "gbt_warping", "axial warping"), (S, "gbt_poisson", "poisson warping"),
                  (D, "gbt_distortion", "distortion"), (U, "gbt_distortional_warping", "distortional warping"),
                  (comp, "poisson_companion", "poisson companion")]
        cols, gk, gt = [], [], []
        for F, k, t in groups:
            cols.append(F)
            gk += [k] * F.shape[1]
            gt += [t] * F.shape[1]
        F = _project_out(np.hstack(cols), P, G)
        scale = _norm_scale(F, G)
        k_out, t_out = [], []
        basis = np.zeros((F.shape[0], 0))
        for j in range(F.shape[1]):
            f = F[:, [j]].copy()
            for _ in range(2):                          # Gram-Schmidt with re-orthogonalisation
                f -= basis @ (basis.T @ (G @ f))
            nrm = float(np.sqrt(max(float(f[:, 0] @ (G @ f[:, 0])), 0.0)))
            if nrm > _RANK_TOL * scale:
                basis = np.hstack([basis, f / nrm])
                k_out.append(gk[j])
                t_out.append(gt[j])
        E = basis
        kinds += k_out
        taxa += t_out
    return E, kinds, taxa, extra


def _fields_rate(analysis, ops: _Operators, kind: str, n_modes: int, E: npt.NDArray[np.float64],
                 n_warping: Optional[int] = None) -> npt.NDArray[np.float64]:
    """``Phi_x`` (n_full, n): the rate along a tapered beam, at fixed material point, of the
    fields each station's own basis has (R5 section 3.16).

    The plane-section motions follow the nodes. The others are a central difference of the
    bases of the stations a small step either side, each first turned onto ``E`` by the
    orthogonal matrix nearest to it (their sign, order and phase are the eigensolver's), then
    given the turn along the beam that ``align_mode_basis`` gives neighbouring stations: it
    makes ``S_ref S^T + eps I`` symmetric (``S`` the fields' ``mode_moments``), so with ``S_x``
    their rate the turn ``W`` (skew) solves ``W P + P W = S S_x^T - S_x S^T``,
    ``P = S S^T + eps I``. ``n_warping`` is the number of axial warping fields in ``E``: a
    station that has more of them gives as many (D6 SM-028)."""
    from anisotropic_section_model.gbt_alignment import _REG

    V = analysis.taper_rates
    P_x = np.zeros((analysis.n_full, 6))
    P_x[1::3, 3], P_x[2::3, 3] = -V[:, 1], V[:, 0]
    P_x[0::3, 4] = V[:, 1]
    P_x[0::3, 5] = -V[:, 0]
    if E.shape[1] == 0:
        return P_x
    h = analysis._rate_step()
    moved, moments = [], []
    GE = ops.metric @ E
    for step in (h, -h):
        there = analysis._moved(step)
        station = _station(there)
        F = _fields(station, _Operators(station), kind, n_modes, n_warping)[0]
        cosine = 0.0
        if F.shape[1] == E.shape[1]:
            U, c, Vt = np.linalg.svd(GE.T @ F)
            cosine = float(c.min())
        if cosine < _MIN_COSINE:
            raise ValueError(
                f"the {kind!r} basis does not continue along the taper: a step of {step:.3g} along the beam gives "
                f"{F.shape[1]} non-rigid fields for this station's {E.shape[1]}, with a lowest cosine of "
                f"{cosine:.2f} between them; change the number of modes or of warping fields (n_warping) or use "
                "the 'beam' basis")
        F = F @ (U @ Vt).T
        moved.append(F)
        moments.append(mode_moments(station, F))
    E_x = (moved[0] - moved[1]) / (2.0 * h)
    S, S_x = mode_moments(analysis, E), (moments[0] - moments[1]) / (2.0 * h)
    p, Q = np.linalg.eigh(S @ S.T)
    p = np.maximum(p, 0.0) + _REG * max(float(np.linalg.norm(p)), 1e-300)
    N = Q.T @ (S @ S_x.T) @ Q
    W = Q @ ((N - N.T) / (p[:, None] + p[None, :])) @ Q.T
    return np.hstack([P_x, E_x - E @ W])


def _exact_translations(A: npt.ArrayLike, rates: Sequence[float], axes: Tuple[int, ...]) -> npt.NDArray[np.float64]:
    """``A`` with its entries on the three translation amplitudes set from those on their
    derivatives, on each of ``axes`` (axes over ``[q'; q]``; R5 section 3.7).

    A translation ``t`` of the whole section has one displacement gradient, ``k x t`` along the
    beam (``k`` the frame's ``rates``), which is that of ``u' = k x t``. The products of the
    operators give the same up to round-off, which on a straight section, where the entries
    are zero, is an elastic foundation under a long beam (D6 SM-032)."""
    out = np.array(A, dtype=np.float64)
    k1, k2, k3 = (float(k) for k in rates)
    W = np.array([[0.0, -k3, k2], [k3, 0.0, -k1], [-k2, k1, 0.0]])
    for axis in axes:
        X = np.moveaxis(out, axis, -1)
        n = X.shape[-1] // 2
        X[..., n:n + 3] = X[..., :3] @ W
    return out


def solid_mode_basis(analysis, kind: str = "beam", n_modes: int = 0,
                     loads: Optional[Mapping[str, Any]] = None, *, geometric: bool = False,
                     prestress_loads: Optional[Mapping[str, Any]] = None, geometric_tensor: bool = False,
                     brazier: bool = False, description: str = "carried",
                     n_warping: Optional[int] = None) -> ModeBasis:
    """The ``ModeBasis`` of a ``SolidSectionAnalysis`` (engine frame); see the module docstring.

    ``n_modes`` is the number of distortional modes of the ``"solid_gbt"`` basis (0 to
    ``SolidCrossSectionModes``' maximum) or of decaying modes of the ``"spectral"`` basis
    (at least 1, as ``SectionSpectrum(n_modes=)``); the ``"beam"`` basis takes none.

    ``loads`` maps names to thermal, hygral or residual loads, each anything
    ``SolidSectionAnalysis.hygrothermal`` takes; ``ModeBasis.loads`` then holds each one's
    vector ``f = [Phi^T r_x; Phi^T r_s]`` on ``[q'; q]``, with ``r_x = int N_x^T tau_T dA``
    and ``r_s = int B^T tau_T dA`` the work of its eigenstress ``tau_T = C eps_T``
    (``solid.hygrothermal.eigenstress_load``). On a tapered section the eigenstress is the
    tilted one and ``ModeBasis.load_rates`` holds each vector's rate along the beam (the
    free strain follows the material, R14 section 3f).

    ``geometric=True`` fills ``ModeBasis.geometric``, the geometric stiffness per unit
    section force (R17); ``prestress_loads`` maps names to ``solid.SectionLoad``s (built on
    this analysis' mesh, with its ``initial_curvature`` or ``taper_rates``) and fills
    ``ModeBasis.load_geometric`` with the geometric stiffness of each one's stresses at zero
    section force (``SectionLoads.response``). ``mass_blocks`` are always filled.

    ``geometric_tensor=True`` fills ``ModeBasis.geometric_tensor`` (2n, 2n, 2n), the
    geometric stiffness of every unit state of ``[q'; q]`` (a ``ResourceWarning`` above
    ``TENSOR_WARN_BYTES``); ``brazier=True`` fills ``ModeBasis.brazier`` (R17 section 3.9).

    ``description="rebuilt"`` gives a tapered section's basis for a beam that takes one basis
    per station (``ModeBasis.description``); ``"carried"`` (the default) keeps the station's
    fields on the material points, with the rates of the matrices. It changes nothing on a
    prismatic section.

    ``n_warping`` keeps that many of the ``"solid_gbt"`` basis' axial warping fields, the best
    determined ones; ``None`` (the default) keeps all the section has. A section's number can
    change along a beam where one of them vanishes, and ``align_mode_basis`` joins bases of
    one number only: give every section the smallest number any of them has (R5 section 3.6).
    """
    if kind not in BASIS_KINDS:
        raise ValueError(f"unknown basis kind {kind!r}; expected one of {BASIS_KINDS}")
    if description not in DESCRIPTIONS:
        raise ValueError(f"unknown description {description!r}; expected one of {DESCRIPTIONS}")
    if kind != "beam" and analysis.taper_rates is not None:
        analysis.mesh.require("a mode basis with decaying modes on a tapered section")
    if n_warping is not None and (kind != "solid_gbt" or n_warping < 0):
        raise ValueError("n_warping is a number of axial warping fields (0 or more) of the 'solid_gbt' basis")
    ops = _Operators(analysis)
    G = ops.metric
    P = ops.plane
    E, kinds, taxa, extra = _fields(analysis, ops, kind, n_modes, n_warping)
    warping = kinds.count("gbt_warping")
    if n_warping is not None and warping < n_warping:
        raise ValueError(f"asked for {n_warping} axial warping fields; the section has {warping}")
    Phi = np.hstack([P, E])
    rebuilt = ops.tapered and description == "rebuilt"
    Phi_x = _fields_rate(analysis, ops, kind, n_modes, E, warping) if rebuilt else None
    full = ops.full
    K = _projected(full["xx"], full["xs"], full["ss"], Phi, Phi_x)
    M = Phi.T @ (full["M"] @ Phi)
    M = 0.5 * (M + M.T)
    Kd = None
    if "ss_d" in full:
        Kd = _projected(full["xx_d"], full["xs_d"], full["ss_d"], Phi, Phi_x)
    labels = _labels(Phi, G, kinds, taxa, kind)
    if kind == "spectral":
        labels = tuple(dataclasses.replace(lab, **extra[j - 6]) if j - 6 in extra else lab
                       for j, lab in enumerate(labels))
    kr = getattr(analysis, "_rates", None)
    rates = (0.0, 0.0, 0.0) if kr is None else _triple(kr)
    vectors: Dict[str, npt.NDArray[np.float64]] = {}
    vector_rates: Dict[str, npt.NDArray[np.float64]] = {}
    if loads:
        from anisotropic_section_model.solid.hygrothermal import _tapered_load, eigenstress_load

        for name, load in loads.items():
            if ops.tapered:
                _, _, _, (rx, rs, _), (rx1, rs1, _) = _tapered_load(analysis, load)
                if not rebuilt:
                    vector_rates[str(name)] = np.concatenate([Phi.T @ rx1, Phi.T @ rs1])
            else:
                rx, rs = eigenstress_load(analysis, load)
            fs = Phi.T @ rs
            if Phi_x is not None:
                fs = fs + Phi_x.T @ rx
            vectors[str(name)] = np.concatenate([Phi.T @ rx, fs])
    K_x = M_x = None
    reach = None
    if ops.tapered and not rebuilt:
        dr = ops.rates
        K_x = _projected(dr["xx"], dr["xs"], dr["ss"], Phi)
        M_x = Phi.T @ (dr["M"] @ Phi)
        M_x = 0.5 * (M_x + M_x.T)
        nx = float(np.linalg.norm(K_x, 2))
        reach = float(np.linalg.norm(K, 2)) / nx if nx > 0.0 else float("inf")
    J = dyn.mass_blocks(full["M"], Phi)
    J_x = dyn.mass_blocks(ops.rates["M"], Phi) if ops.tapered and not rebuilt else None
    geo = None
    if geometric:
        sol = analysis._solution
        S = np.array([np.real(p.C @ analysis._phi(p, sol["P0"], sol["W0"], sol["W1"])) for p in analysis._points])
        geo = dyn.prestress_stiffness(analysis, Phi, S, Phi_x)
    load_geo: Dict[str, npt.NDArray[np.float64]] = {}
    if prestress_loads:
        from anisotropic_section_model.solid.section_loads import SectionLoads

        solver = SectionLoads(analysis)
        for name, load in prestress_loads.items():
            r = solver.response(load)
            S = np.array([np.real(st[3]) for st in r.stresses])
            load_geo[str(name)] = dyn.prestress_stiffness(analysis, Phi, S, Phi_x)[0]
            load_geo[str(name)][Phi.shape[1]:, Phi.shape[1]:] += Phi.T @ dyn.load_operator(analysis.mesh, load.force) @ Phi
    tensor = brazier_terms = None
    if geometric_tensor:
        size = (2 * Phi.shape[1]) ** 3 * 8
        if size > TENSOR_WARN_BYTES:
            warnings.warn(f"the geometric tensor of {Phi.shape[1]} fields takes {size / 2 ** 20:.0f} MB",
                          ResourceWarning, stacklevel=2)
        tensor = dyn.geometric_tensor(analysis, Phi, Phi_x)
    if brazier:
        brazier_terms = dyn.brazier_terms(analysis, Phi, fields_rate=Phi_x)
    K = _exact_translations(K, rates, (0, 1))
    Kd = None if Kd is None else _exact_translations(Kd, rates, (0, 1))
    K_x = None if K_x is None else _exact_translations(K_x, rates, (0, 1))
    vectors = {k: _exact_translations(v, rates, (0,)) for k, v in vectors.items()}
    vector_rates = {k: _exact_translations(v, rates, (0,)) for k, v in vector_rates.items()}
    geo = None if geo is None else _exact_translations(geo, rates, (1, 2))
    load_geo = {k: _exact_translations(v, rates, (0, 1)) for k, v in load_geo.items()}
    tensor = None if tensor is None else _exact_translations(tensor, rates, (0, 1, 2))
    if brazier_terms is not None:
        brazier_terms = (_exact_translations(brazier_terms[0], rates, (2,)), brazier_terms[1])
    cut_on, limit = _frequency_limit(analysis, K, M)
    moments = mode_moments(analysis, Phi)
    return ModeBasis(kind=kind, stiffness=K, mass=M, labels=labels, supports=_supports(Phi, G, P), rates=rates,
                     loads=vectors, damping=Kd, fields=np.asarray(Phi, dtype=np.float64),
                     stiffness_rate=K_x, mass_rate=M_x, load_rates=vector_rates, reach=reach,
                     geometric=geo, load_geometric=load_geo, mass_blocks=J, mass_blocks_rate=J_x,
                     cut_on=cut_on, frequency_limit=limit, geometric_tensor=tensor, brazier=brazier_terms,
                     moments=moments, description=description, fields_rate=Phi_x)


#: degree of the monomials of ``mode_moments``
MOMENT_DEGREE = 5


def _monomials(y: float, z: float) -> npt.NDArray[np.float64]:
    return np.array([y ** (d - k) * z ** k for d in range(MOMENT_DEGREE + 1) for k in range(d + 1)])


def mode_moments(analysis, fields: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """``W`` (n, 3 k): the moments ``int u_c(y, z) m_j(Y, Z) dA`` of each field's
    displacement components ``c = x, y, z`` (engine) against the ``k`` monomials ``m_j`` of
    degree up to ``MOMENT_DEGREE`` in ``(Y, Z)``, the section coordinates moved to the
    centre of the section's bounding box and scaled by its half-sizes. Column ``c k + j``."""
    Phi = np.asarray(fields, dtype=np.float64)
    pts = analysis._points
    yz = np.array([[float(np.real(p.y)), float(np.real(p.z))] for p in pts])
    lo, hi = yz.min(axis=0), yz.max(axis=0)
    c = 0.5 * (lo + hi)
    h = np.maximum(0.5 * (hi - lo), 1e-300)
    k = (MOMENT_DEGREE + 1) * (MOMENT_DEGREE + 2) // 2
    out = np.zeros((Phi.shape[1], 3 * k))
    for (y, z), p in zip(yz, pts):
        mono = _monomials((y - c[0]) / h[0], (z - c[1]) / h[1])
        w = float(np.real(p.weight))
        d = p.dofs
        for comp in range(3):
            out[:, comp * k:(comp + 1) * k] += w * np.outer(p.N @ Phi[d[comp::3]], mono)
    return out


#: relative excess of a basis' cut-on frequency over the section's above which the basis
#: misses that cut-on (``ModeBasis.frequency_limit``)
CUT_ON_TOL = 0.02


def _basis_cut_on(K: npt.NDArray[np.float64], M: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    n = M.shape[0]
    C = 0.5 * (K[n:, n:] + K[n:, n:].T)
    w = sla.eigh(C, 0.5 * (M + M.T), eigvals_only=True)
    scale = float(np.abs(C).sum(axis=1).max() / np.abs(M).sum(axis=1).max())
    w = np.sort(w[w > 1e-12 * scale])           # zeros (rigid motions) sit at round-off of scale
    return np.sqrt(w)


def _frequency_limit(analysis, K: npt.NDArray[np.float64], M: npt.NDArray[np.float64]
                     ) -> Tuple[Optional[npt.NDArray[np.float64]], Optional[float]]:
    """``(cut_on, frequency_limit)`` of a basis (``ModeBasis``), ``(None, None)`` for a
    section without mass."""
    from anisotropic_section_model.solid.spectrum import _cut_on

    if not np.any(np.diag(M) > 0.0):
        return None, None
    own = _basis_cut_on(K, M)
    exact = _cut_on(analysis, own.size + 1)
    limit = float(exact[-1])
    for j, w in enumerate(exact):
        if j >= own.size or own[j] > (1.0 + CUT_ON_TOL) * w:
            limit = float(w)
            break
    return exact, limit


def _eigenvector(spec, lam: complex) -> npt.NDArray[np.complex128]:
    """The eigenvector (free coordinates) of the section at a known eigenvalue ``lam``, by
    inverse iteration with ``Q`` shifted just off it (the Arnoldi run need not return both
    members of a ``+-lambda`` pair). At a repeated eigenvalue use ``_eigenspace``: this
    returns one vector of the eigenspace."""
    return _eigenspace(spec, lam, 1)[:, 0]


def _eigenspace(spec, lam: complex, k: int) -> npt.NDArray[np.complex128]:
    """``k`` independent eigenvectors (free coordinates, columns) of the section at a known
    eigenvalue ``lam`` of multiplicity ``k``, by block inverse iteration with ``Q`` shifted
    just off it. One starting vector would give one vector of a repeated eigenvalue's
    eigenspace, the same one for every mode that shares it."""
    E, G, M = spec._ops
    mu = complex(lam) * spec.length
    # ``Q`` is not linear in lambda, so the vectors are those of ``Q(sigma)``: the shift stays
    # 1e-9 off. A real eigenvalue is iterated in real arithmetic, so its vectors are real
    # and a conjugate adds nothing new (with an imaginary shift the near-singular solve's
    # round-off, ~1e-7 with a random phase, made a conjugate look like a new vector).
    # a complex pencil (the Coriolis term of a spinning section) has no real eigenvectors
    real = abs(mu.imag) <= 1e-12 * abs(mu) and not np.iscomplexobj(E.data)
    if real:
        sigma: complex = mu.real * (1.0 + 1e-9)
        dtype: type = np.float64
    else:
        sigma = mu * (1.0 + 1e-9) + 1e-9j * abs(mu)
        dtype = np.complex128
    lu = spla.splu((E + sigma * G - sigma ** 2 * M).astype(dtype).tocsc())
    X: npt.NDArray = np.random.default_rng(1).standard_normal((E.shape[0], k)).astype(dtype)
    for _ in range(3):
        X = lu.solve(X)
        if k == 1:
            X /= np.linalg.norm(X)
        else:
            X = np.linalg.qr(X)[0]
    return X.astype(np.complex128)


def _in_span(v: npt.NDArray, V: List[npt.NDArray], tol: float = 1e-4) -> bool:
    """Whether ``v`` lies in the span of the vectors ``V`` (relative residual of the least
    squares fit below ``tol``). Vectors from ``_eigenspace`` carry the round-off of a
    near-singular solve (up to ~1e-6), and independent vectors of one eigenspace differ by
    order one, so the test sits well between them."""
    if not V:
        return False
    A = np.column_stack(V)
    c = np.linalg.lstsq(A, v, rcond=None)[0]
    return bool(np.linalg.norm(v - A @ c) <= tol * np.linalg.norm(v))


def _spectral_fields(analysis, ops: _Operators, n_modes: int):
    """The fields of the ``"spectral"`` basis beyond the plane-section motions: the
    Saint-Venant warping (as in ``"beam"``), then the real and imaginary parts of the
    ``n_modes`` slowest decaying modes of ``SectionSpectrum`` and of their ``-lambda``
    partners (the same modes decaying from the other end), each conjugate pair once.
    Returns the orthonormalised fields, their kinds and taxonomy names, and the eigenvalue
    data of each decaying field by its index among them."""
    from anisotropic_section_model.solid.spectrum import SectionSpectrum

    if n_modes < 1:
        raise ValueError("the spectral basis needs n_modes >= 1 decaying modes")
    G, P, T = ops.metric, ops.plane, analysis.T
    spec = SectionSpectrum(analysis, n_modes=n_modes)
    sol = _station(analysis)._solution  # a tapered section's fields are its station's
    cols = [np.hstack([sol["W0"], sol["W1"]])]
    meta: list = [("central", "saint-venant warping", None)] * cols[0].shape[1]
    lam_all, Z = spec._eigen
    n = spec.n
    seen: list = []
    partners: Dict[int, npt.NDArray] = {}
    for m in spec.modes:
        if abs(m.lam.imag) > _SAME * abs(m.lam) and any(abs(m.lam - np.conj(l)) <= _SAME * abs(l) for l in seen):
            continue                                    # its conjugate gives the same two fields
        seen.append(m.lam)
        # the partners decaying from the other end: the whole eigenspace at -lambda, one
        # vector per mode sharing lambda (a repeated eigenvalue has several)
        key = next((i for i, l in enumerate(seen) if abs(m.lam - l) <= _SAME * abs(l)), len(seen) - 1)
        if key not in partners:
            k = sum(1 for o in spec.modes if abs(o.lam - m.lam) <= _SAME * abs(m.lam))
            js = np.where(np.abs(lam_all + m.lam) <= 1e-8 * abs(m.lam))[0]
            if js.size >= k:
                V = Z[:n, js]
            else:
                V = _eigenspace(spec, -m.lam, k)
            partners[key] = np.asarray(T @ V)
        partner = partners[key]
        fields = [(m.lam, m.phi.reshape(-1))] + [(complex(-m.lam), partner[:, i]) for i in range(partner.shape[1])]
        for lam, field in fields:
            parts = [field.real] + ([field.imag] if abs(lam.imag) > 1e-9 * abs(lam) else [])
            for part in parts:
                cols.append(part[:, None])
                meta.append(("decaying", m.label, lam))
    F = _project_out(np.hstack(cols), P, G)
    # each column to unit norm first: the eigenvectors' scale is arbitrary, and a large one
    # must not push the Saint-Venant warping (per unit strain) below the rank tolerance
    norms = np.sqrt(np.maximum(np.einsum("ij,ij->j", F, G @ F), 1e-300))
    F = F / norms
    scale = 1.0
    basis = np.zeros((F.shape[0], 0))
    kinds: list = []
    taxa: list = []
    extra: Dict[int, dict] = {}
    for j in range(F.shape[1]):
        f = F[:, [j]].copy()
        for _ in range(2):                              # Gram-Schmidt with re-orthogonalisation
            f -= basis @ (basis.T @ (G @ f))
        nrm = float(np.sqrt(max(float(f[:, 0] @ (G @ f[:, 0])), 0.0)))
        if nrm <= _RANK_TOL * scale:
            continue
        k, t, lam = meta[j]
        if lam is not None:
            re, im = abs(lam.real), abs(lam.imag)
            extra[basis.shape[1]] = {"lam": complex(lam), "decay_length": 1.0 / re,
                                     "wavelength": 2.0 * np.pi / im if im > 1e-9 * re else float("inf")}
        basis = np.hstack([basis, f / nrm])
        kinds.append(k)
        taxa.append(t)
    # real and imaginary parts of one eigenvector are each other's partner
    idx = sorted(extra)
    for a, b in zip(idx, idx[1:]):
        if extra[a]["lam"] == extra[b]["lam"] and "partner" not in extra[a]:
            extra[a]["partner"], extra[b]["partner"] = 6 + b, 6 + a
    return basis, kinds, taxa, extra
