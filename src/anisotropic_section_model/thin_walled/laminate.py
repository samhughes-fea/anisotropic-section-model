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
WallLaminate; ``PlyMaterial`` and ``Ply`` are deprecated (0.17.0).

The laminate theory is laminate-constitutive-model's (LCM): a wall's plies are LCM
``Ply`` objects (a ``MaterialCard``, a thickness and an angle), ``A``, ``B`` and ``D`` come
from ``integrate_abd`` and ``H`` from ``FSDTModel.transverse_shear_matrix``. This module
keeps only the wall's view of them. LCM's shell axes ``(x, y, z)`` are the wall's
``(x, s, n)`` and ply angles are measured the same way, so ``A``, ``B`` and ``D`` carry over
unchanged; LCM's transverse shear order is ``[gamma_yz, gamma_xz] = [gamma_sn, gamma_xn]``,
the reverse of this module's, so ``H`` is swapped.

``PlyMaterial`` and ``Ply`` still work, with a ``DeprecationWarning``: a ``WallLaminate``
turns them into LCM plies (``PlyMaterial.to_material_card``: ``E3 = E2``, ``nu13 = nu12``
and ``nu23 = E2 / (2 G23) - 1``, as ``SolidMaterial.from_ply`` assumes, and no strengths).
They will be removed in 0.21.0; use LCM's ``MaterialCard`` and ``Ply``.

See Also
--------
docs/element_library/thin_walled_section_walls.md
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any, Sequence, Tuple

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model.laminate_kinematics import FSDTModel, integrate_abd
from laminate_constitutive_model.laminate_materials import MaterialCard
from laminate_constitutive_model.laminate_materials_3d import ElasticProperties3D
from laminate_constitutive_model.laminate_mechanics import Laminate, shear_transformation, strain_transformation
from laminate_constitutive_model.laminate_mechanics import Ply as LcmPly

DEFAULT_SHEAR_CORRECTION = 5.0 / 6.0
_SWAP = np.array([[0.0, 1.0], [1.0, 0.0]])
_REMOVAL = "0.21.0"


def _deprecated(name: str, use: str) -> None:
    warnings.warn(f"thin_walled.{name} is deprecated and will be removed in {_REMOVAL}: use "
                  f"laminate-constitutive-model's {use}", DeprecationWarning, stacklevel=4)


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


@lru_cache(maxsize=None)
def _card_of(material: "PlyMaterial") -> MaterialCard:
    return card_from_constants(material.E1, material.E2, material.G12, material.nu12, material.G13,
                               material.G23, material.rho, name="PlyMaterial")


_SOURCE: dict = {}


def source_material(card: Any) -> Any:
    """The deprecated ``PlyMaterial`` a card was made from, else ``None``. Lookups keyed by
    ``PlyMaterial`` (``materials=``, ``strengths=``) still find a ply converted from one."""
    return _SOURCE.get(id(card))


def material_lookup(mapping, material: Any, default: Any = None) -> Any:
    """``mapping[material]``, or the entry of the ``PlyMaterial`` it was made from."""
    if not mapping:
        return default
    if material in mapping:
        return mapping[material]
    src = source_material(material)
    if src is not None and src in mapping:
        return mapping[src]
    return default


@dataclass(frozen=True)
class PlyMaterial:
    """Deprecated: use laminate-constitutive-model's ``MaterialCard``.

    Orthotropic ply material in its own axes (1 = fibre, 2 = transverse, 3 = normal).

    Parameters
    ----------
    E1, E2 : float
        Young's moduli along and across the fibre.
    G12 : float
        In-plane shear modulus.
    nu12 : float
        Major Poisson's ratio.
    G13, G23 : float
        Transverse shear moduli.
    rho : float, optional
        Density (only used for mass properties).
    """

    E1: float
    E2: float
    G12: float
    nu12: float
    G13: float
    G23: float
    rho: float = 0.0

    def __post_init__(self) -> None:
        _deprecated("PlyMaterial", "MaterialCard")
        for name in ("E1", "E2", "G12", "G13", "G23"):
            if not getattr(self, name) > 0.0:
                raise ValueError(f"PlyMaterial.{name} must be positive, got {getattr(self, name)}")
        if self.rho < 0.0:
            raise ValueError(f"PlyMaterial.rho must be non-negative, got {self.rho}")
        # Positive definite plane-stress compliance needs nu12 * nu21 < 1.
        if not self.nu12**2 * self.E2 / self.E1 < 1.0:
            raise ValueError(
                f"PlyMaterial with nu12={self.nu12}, E1={self.E1}, E2={self.E2} "
                "is not positive definite (needs nu12**2 * E2 / E1 < 1)"
            )

    @classmethod
    def isotropic(cls, E: float, nu: float, rho: float = 0.0) -> "PlyMaterial":
        """Isotropic material with ``G = E / (2 (1 + nu))`` in every plane."""
        G = E / (2.0 * (1.0 + nu))
        return cls(E1=E, E2=E, G12=G, nu12=nu, G13=G, G23=G, rho=rho)

    @classmethod
    def from_elastic(cls, elastic, rho: float = 0.0) -> "PlyMaterial":
        """From laminate-constitutive-model's ``ElasticProperties3D`` (``E3``, ``v13``, ``v23``
        are not used by a wall laminate)."""
        return cls(E1=elastic.E1, E2=elastic.E2, G12=elastic.G12, nu12=elastic.v12,
                   G13=elastic.G13, G23=elastic.G23, rho=rho)

    @classmethod
    def from_material_card(cls, card) -> "PlyMaterial":
        """From laminate-constitutive-model's ``MaterialCard``, with its density."""
        return cls.from_elastic(card.elastic, card.density)

    def to_material_card(self) -> MaterialCard:
        """The LCM ``MaterialCard`` a wall laminate uses for this material (one per material)."""
        card = _card_of(self)
        _SOURCE[id(card)] = self
        return card

    @property
    def nu21(self) -> float:
        return self.nu12 * self.E2 / self.E1

    def reduced_stiffness(self) -> npt.NDArray[np.float64]:
        """Plane-stress reduced stiffness ``Q`` (3, 3) in ply axes, order ``[eps_11, eps_22, gamma_12]``."""
        return np.array(self.to_material_card().elastic.reduced_stiffness(), dtype=np.float64)

    def transverse_shear_stiffness(self) -> npt.NDArray[np.float64]:
        """Transverse shear stiffness (2, 2) in ply axes, order ``[gamma_13, gamma_23]``."""
        return np.diag([self.G13, self.G23]).astype(np.float64)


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
    """Fibre angle of an LCM ply (or a deprecated ``Ply``) in radians, from ``x`` toward ``s``."""
    return float(np.deg2rad(getattr(ply, "angle", getattr(ply, "angle_deg", 0.0))))


def ply_density(ply) -> float:
    m = ply.material
    return float(getattr(m, "density", getattr(m, "rho", 0.0)))


@dataclass(frozen=True)
class Ply:
    """Deprecated: use laminate-constitutive-model's ``Ply(material, thickness, angle)``.

    One ply of a wall laminate.

    Parameters
    ----------
    material : PlyMaterial
    angle_deg : float
        Fibre angle in degrees, from the beam axis ``x`` toward the wall direction ``s``.
    thickness : float
        Ply thickness (positive).
    """

    material: PlyMaterial
    angle_deg: float
    thickness: float

    def __post_init__(self) -> None:
        _deprecated("Ply", "Ply(material, thickness, angle)")
        if not self.thickness > 0.0:
            raise ValueError(f"Ply thickness must be positive, got {self.thickness}")

    @property
    def angle_rad(self) -> float:
        return float(np.deg2rad(self.angle_deg))

    def to_lcm(self) -> LcmPly:
        """The LCM ply a wall laminate uses for this ply."""
        m = self.material
        card = m.to_material_card() if isinstance(m, PlyMaterial) else m
        return LcmPly(card, self.thickness, self.angle_deg)

    def rotated_stiffness(self) -> npt.NDArray[np.float64]:
        """``Q_bar`` (3, 3) in wall axes ``[eps_xx, eps_ss, gamma_xs]`` (LCM's ``Ply.Q_bar``)."""
        return np.array(self.to_lcm().Q_bar, dtype=np.float64)

    def rotated_transverse_shear_stiffness(self) -> npt.NDArray[np.float64]:
        """Transverse shear stiffness (2, 2) in wall axes ``[gamma_xn, gamma_sn]``."""
        return _SWAP @ np.array(self.to_lcm().Q_bar_s, dtype=np.float64) @ _SWAP


def _lcm_ply(ply) -> LcmPly:
    if isinstance(ply, LcmPly):
        return ply
    if isinstance(ply, Ply):
        return ply.to_lcm()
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
        Deprecated ``thin_walled.Ply`` objects are accepted: ``plies`` keeps them as given
        and ``lcm_plies`` holds their LCM equivalents, which all the laminate theory uses.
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
        given = tuple(plies)
        plies_t = tuple(_lcm_ply(p) for p in given)
        if not plies_t:
            raise ValueError("WallLaminate needs at least one ply")
        if not shear_correction > 0.0:
            raise ValueError(f"shear_correction must be positive, got {shear_correction}")
        object.__setattr__(self, "plies", given)
        object.__setattr__(self, "lcm_plies", plies_t)
        object.__setattr__(self, "shear_correction", float(shear_correction))
        h = sum(p.thickness for p in plies_t)
        if not np.isfinite(offset):
            raise ValueError("offset must be finite")
        object.__setattr__(self, "offset", float(offset))
        z = np.concatenate([[0.0], np.cumsum([p.thickness for p in plies_t])]) - 0.5 * h + float(offset)
        object.__setattr__(self, "_interfaces", z)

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
        from laminate_constitutive_model.laminate_hygrothermal import HygrothermalProperties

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
