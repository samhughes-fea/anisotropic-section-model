# anisotropic_section_model/thin_walled/laminate.py
"""Classical laminate theory for the walls of a thin-walled beam section.

Each wall of a section is a laminate. This module builds its membrane,
coupling and bending stiffness (the ABD matrix) and its transverse shear
stiffness from the plies.

Wall axes
---------
- ``x``: the beam axis.
- ``s``: along the wall mid-line, from its start point to its end point.
- ``n``: through the thickness, ``n = x cross s`` (right handed).

Ply angle ``theta`` is measured from ``x`` toward ``s``. Plies are listed
from the bottom (``n = -h/2``) to the top (``n = +h/2``); the reference
surface is the wall mid-surface.

Voigt order
-----------
- Membrane strains ``[eps_xx, eps_ss, gamma_xs]``, forces ``[N_xx, N_ss, N_xs]``.
- Curvatures ``[kappa_xx, kappa_ss, kappa_xs]``, moments ``[M_xx, M_ss, M_xs]``.
- Transverse shear strains ``[gamma_xn, gamma_sn]``, forces ``[Q_x, Q_s]``.

The full wall law is ``[N; M] = ABD @ [eps; kappa]`` with
``ABD = [[A, B], [B, D]]`` and ``[Q_x, Q_s] = H @ [gamma_xn, gamma_sn]``.

Public API
----------
WallLaminate, card_from_constants, make_ply.

The laminate theory is laminate-constitutive-model's (LCM): a wall's plies are LCM
``Ply`` objects (a ``MaterialCard``, a thickness and an angle), ``A``, ``B`` and ``D`` come
from ``integrate_abd`` and ``H`` from ``FSDTModel.transverse_shear_matrix``. This module
keeps only the wall's view of them. LCM's shell axes ``(x, y, z)`` are the wall's
``(x, s, n)`` and ply angles are measured the same way, so ``A``, ``B`` and ``D`` carry over
unchanged; LCM's transverse shear order is ``[gamma_yz, gamma_xz] = [gamma_sn, gamma_xn]``,
the reverse of this module's, so ``H`` is swapped.

See Also
--------
docs/element_library/thin_walled_section_walls.md
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence, Tuple

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model import (ElasticProperties3D, FSDTModel, Laminate, MaterialCard, Ply as LcmPly,
                                         integrate_abd, shear_transformation, strain_transformation)

#: how a laminate's ``offset`` moves per unit thickness of any of its plies, by the surface that
#: stays in place (laminate-constitutive-model's names, ``interface_derivatives``)
_OFFSET_RATE = {"mid-plane": 0.0, "bottom": 0.5, "top": -0.5}

DEFAULT_SHEAR_CORRECTION = 5.0 / 6.0
_SWAP = np.array([[0.0, 1.0], [1.0, 0.0]])


def _interface_derivative(n_plies: int, ply: int, fixed_surface: str = "mid-plane") -> np.ndarray:
    """``d n_j / d t_ply`` of every interface of a stack that keeps ``fixed_surface`` in place."""
    return np.array([(1.0 if j > ply else 0.0) - 0.5 for j in range(n_plies + 1)]) + _OFFSET_RATE[fixed_surface]


def card_from_constants(E1: float, E2: float, G12: float, nu12: float, G13: float, G23: float,
                        rho: float = 0.0, name: str = "ply", hygrothermal: Any = None) -> MaterialCard:
    """An LCM ``MaterialCard`` from the in-plane and transverse shear constants of a ply.

    The 3D constants are laminate-constitutive-model's ``ElasticProperties3D.from_ply_constants``:
    the out-of-plane constants a wall laminate does not use are those of a transversely
    isotropic ply (``E3 = E2``, ``nu13 = nu12``, ``nu23 = E2 / (2 G23) - 1``, with LCM's
    fallbacks where those are not admissible); the wall's ``A``, ``B``, ``D`` and ``H`` do not
    depend on them. The card has no strengths. ``hygrothermal`` (LCM's
    ``HygrothermalProperties``) gives its thermal and moisture expansion, for
    ``ThinWalledSection.hygrothermal``; without it the ply does not expand.
    """
    elastic = ElasticProperties3D.from_ply_constants(E1, E2, nu12, G12, G13, G23)
    return MaterialCard(name, elastic, None, hygrothermal=hygrothermal, density=float(rho))


def make_ply(material: Any, thickness: float, angle: float = 0.0) -> LcmPly:
    """A laminate-constitutive-model ``Ply(material, thickness, angle)``, angle in degrees from
    the beam axis ``x`` toward the wall direction ``s``. For callers that take the section
    code through a section provider and do not import LCM themselves."""
    return LcmPly(material, float(thickness), float(angle))


def material_lookup(mapping, material: Any, default: Any = None) -> Any:
    """``mapping[material]``, or ``default`` where the mapping is empty or lacks it."""
    return mapping.get(material, default) if mapping else default


def strain_rotation(theta_rad: float) -> npt.NDArray[np.float64]:
    """Engineering in-plane strain transform ``T_eps`` with ``eps_ply = T_eps @ eps_wall``.

    ``eps_wall = [eps_xx, eps_ss, gamma_xs]`` and ``eps_ply = [eps_11, eps_22, gamma_12]``,
    with fibre direction 1 at angle ``theta`` from ``x`` toward ``s``: laminate-constitutive-model's
    ``strain_transformation`` with ``(x, s)`` for its ``(x, y)``.
    """
    return np.asarray(strain_transformation(float(np.rad2deg(theta_rad))), dtype=np.float64)


def shear_rotation(theta_rad: float) -> npt.NDArray[np.float64]:
    """Transverse shear strain transform with ``[gamma_13, gamma_23] = R @ [gamma_xn, gamma_sn]``:
    laminate-constitutive-model's ``shear_transformation`` (``[g23, g13]`` from ``[g_yz, g_xz]``),
    reordered."""
    return np.asarray(_SWAP @ shear_transformation(float(np.rad2deg(theta_rad))) @ _SWAP, dtype=np.float64)


def ply_angle_rad(ply) -> float:
    """Fibre angle of an LCM ply in radians, from ``x`` toward ``s``."""
    return float(np.deg2rad(ply.angle))


def ply_density(ply) -> float:
    return float(ply.material.density)


def _lcm_ply(ply) -> LcmPly:
    if isinstance(ply, LcmPly):
        return ply
    raise TypeError(f"a WallLaminate ply must be laminate-constitutive-model's Ply, not {type(ply).__name__}")


def _ply_key(p: LcmPly) -> Tuple[Any, float, float]:
    return (p.material, p.thickness, p.angle)


@dataclass(frozen=True, eq=False)
class WallLaminate:
    """A wall laminate: plies stacked from bottom to top about the mid-surface.

    Parameters
    ----------
    plies : sequence
        laminate-constitutive-model plies, bottom ply first; angles from the beam axis
        ``x`` toward the wall direction ``s``.
        ``lcm_plies`` is the same tuple.
    shear_correction : float, optional
        Factor applied to the transverse shear stiffness ``H`` (default 5/6).
    offset : float, optional
        Height of the laminate mid-plane above the wall's reference line, along the
        wall normal. Zero (default) puts the reference line on the mid-surface. A
        stack laid on the inside of a skin whose mid-surface is the reference line
        has a negative offset. ``A``, ``B`` and ``D`` are taken about the reference
        line, so the eccentricity enters through ``B`` and ``D``.

    Notes
    -----
    With ply ``k`` between ``n_{k-1}`` and ``n_k`` (reference line at ``n = 0``), LCM's
    ``integrate_abd`` and ``FSDTModel`` give::

        A = sum Q_bar_k (n_k - n_{k-1})
        B = sum Q_bar_k (n_k^2 - n_{k-1}^2) / 2
        D = sum Q_bar_k (n_k^3 - n_{k-1}^3) / 3
        H = shear_correction * sum Qs_bar_k (n_k - n_{k-1})
    """

    plies: Tuple[Any, ...]
    shear_correction: float = DEFAULT_SHEAR_CORRECTION
    offset: float = 0.0
    _interfaces: npt.NDArray[np.float64] = field(init=False, repr=False, compare=False)
    lcm_plies: Tuple[LcmPly, ...] = field(init=False, repr=False, compare=False)

    def __init__(self, plies: Sequence[Any], shear_correction: float = DEFAULT_SHEAR_CORRECTION,
                 offset: float = 0.0):
        plies_t = tuple(_lcm_ply(p) for p in plies)
        if not plies_t:
            raise ValueError("WallLaminate needs at least one ply")
        if not shear_correction > 0.0:
            raise ValueError(f"shear_correction must be positive, got {shear_correction}")
        object.__setattr__(self, "plies", plies_t)
        object.__setattr__(self, "lcm_plies", plies_t)
        object.__setattr__(self, "shear_correction", float(shear_correction))
        h = sum(p.thickness for p in plies_t)
        if not np.isfinite(offset):
            raise ValueError("offset must be finite")
        object.__setattr__(self, "offset", float(offset))
        z = np.concatenate([[0.0], np.cumsum([p.thickness for p in plies_t])]) - 0.5 * h + float(offset)
        object.__setattr__(self, "_interfaces", z)

    def with_ply_change(self, ply: int, kind: str, step: float, fixed_surface: str = "mid-plane") -> "WallLaminate":
        """The laminate with the angle [degrees] or the thickness [m] (``kind``) of ply ``ply`` changed by
        ``step``. A thickness holds the offset, or with ``fixed_surface`` ``"top"`` or ``"bottom"`` that
        face of the laminate."""
        plies = list(self.lcm_plies)
        p = plies[ply]
        plies[ply] = LcmPly(p.material, p.thickness + (step if kind == "thickness" else 0.0),
                            p.angle + (step if kind == "angle" else 0.0))
        shift = _OFFSET_RATE[fixed_surface] * step if kind == "thickness" else 0.0
        return WallLaminate(plies, self.shear_correction, self.offset + shift)

    def _key(self):
        return (tuple(_ply_key(p) for p in self.lcm_plies), self.shear_correction, self.offset)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, WallLaminate):
            return NotImplemented
        return self._key() == other._key()

    def __hash__(self) -> int:
        return hash(self._key())

    @classmethod
    def isotropic(cls, E: float, nu: float, thickness: float, rho: float = 0.0,
                  shear_correction: float = DEFAULT_SHEAR_CORRECTION, alpha: float = 0.0,
                  beta: float = 0.0) -> "WallLaminate":
        """Single isotropic ply of the given thickness; ``alpha`` [1/K] and ``beta`` [-] are its
        thermal and moisture expansion coefficients (default none)."""
        from laminate_constitutive_model import HygrothermalProperties

        G = E / (2.0 * (1.0 + nu))
        ht = HygrothermalProperties(alpha, alpha, beta1=beta, beta2=beta) if (alpha or beta) else None
        card = card_from_constants(E, E, G, nu, G, G, rho, name="isotropic", hygrothermal=ht)
        return cls([LcmPly(card, thickness, 0.0)], shear_correction)

    @classmethod
    def from_laminate(cls, laminate, shear_correction: float = DEFAULT_SHEAR_CORRECTION) -> "WallLaminate":
        """From laminate-constitutive-model's ``Laminate`` (plies bottom to top), its plies as
        they are. The laminate's ``offset`` (its mid-plane above the reference surface) is
        kept, so the wall law is about the same reference surface as the shell's."""
        return cls(list(laminate.plies), shear_correction, offset=float(getattr(laminate, "offset", 0.0)))

    @property
    def laminate(self) -> Laminate:
        """The wall as laminate-constitutive-model's ``Laminate`` (same plies and offset)."""
        cache = self.__dict__.setdefault("_lcm", {})
        if "laminate" not in cache:
            cache["laminate"] = Laminate(list(self.lcm_plies), offset=self.offset)
        return cache["laminate"]

    @property
    def thickness(self) -> float:
        return float(self._interfaces[-1] - self._interfaces[0])

    @property
    def interfaces(self) -> npt.NDArray[np.float64]:
        """Ply interface coordinates ``n_0 .. n_N`` from the reference line (``offset -/+ h/2`` at the faces)."""
        return self._interfaces.copy()

    @property
    def mass_per_area(self) -> float:
        return float(sum(ply_density(p) * p.thickness for p in self.lcm_plies))

    def _abd(self) -> npt.NDArray[np.float64]:
        # the laminate is immutable, so its ABD is computed once (stress recovery asks often)
        cache = self.__dict__.setdefault("_lcm", {})
        if "abd" not in cache:
            cache["abd"] = np.array(integrate_abd(self.laminate), dtype=np.float64)
        return cache["abd"]

    def A(self) -> npt.NDArray[np.float64]:
        """Membrane stiffness (3, 3)."""
        return self._abd()[:3, :3].copy()

    def B(self) -> npt.NDArray[np.float64]:
        """Membrane-bending coupling stiffness (3, 3); zero for a symmetric layup."""
        return self._abd()[:3, 3:].copy()

    def D(self) -> npt.NDArray[np.float64]:
        """Bending stiffness (3, 3)."""
        return self._abd()[3:, 3:].copy()

    def ABD(self) -> npt.NDArray[np.float64]:
        """Full wall stiffness (6, 6), order ``[N_xx, N_ss, N_xs, M_xx, M_ss, M_xs]``."""
        return self._abd().copy()

    def H(self) -> npt.NDArray[np.float64]:
        """Transverse shear stiffness (2, 2), order ``[Q_x, Q_s]`` against ``[gamma_xn, gamma_sn]``."""
        cache = self.__dict__.setdefault("_lcm", {})
        if "H" not in cache:
            H = FSDTModel(self.shear_correction).transverse_shear_matrix(self.laminate)
            cache["H"] = _SWAP @ np.array(H, dtype=np.float64) @ _SWAP
        return cache["H"].copy()
