# anisotropic_section_model/solid/material.py
"""Three-dimensional materials for 2D section meshes, and their rotation to section axes.

Axes
----
Section axes are the beam's: ``x`` along the beam, ``(y, z)`` in the section. A material
point has its own axes ``1`` (fibre), ``2`` and ``3``. In a laminated wall, ``s`` is the
wall direction in the section plane at angle ``alpha`` from ``y`` toward ``z``, and
``n = x cross s`` is the wall normal (the thin-walled convention, see
``thin_walled/laminate.py``). A ply at angle ``theta`` has::

    e1 = cos(theta) x + sin(theta) s,   e2 = -sin(theta) x + cos(theta) s,   e3 = n

so ``theta`` is measured from ``x`` toward ``s``, as in ``laminate.txt``.

A third angle, the tilt ``phi``, turns the ply's plane out of the wall plane about ``s``:
the 0-degree direction becomes ``d1 = cos(phi) x + sin(phi) n``, so::

    e1 = cos(theta) d1 + sin(theta) s,   e2 = -sin(theta) d1 + cos(theta) s,   e3 = d1 x s

A fibre that follows a helical skin, or a ramp, is tilted. ``phi = 0`` is the wall plane,
and gives the same axes, bit for bit, as the two-angle form.

Materials
---------
``SolidMaterial`` is orthotropic (nine engineering constants). ``GeneralSolidMaterial``
takes any symmetric positive-definite 6 x 6 stiffness in its own axes (21 constants,
laminate-constitutive-model's ``AnisotropicProperties3D``) and the full 6-component
expansion tensor; an orthotropic material is one way to build it
(``GeneralSolidMaterial.from_orthotropic`` gives the same stiffness bit for bit). Both
turn to section axes the same way (``stiffness_in_section``, ``free_strain_in_section``).

Voigt order
-----------
Stresses and engineering strains in the order ``VOIGT``::

    [xx, yy, zz, yz, xz, xy]

The 6 x 6 stiffness in section axes is ``C = T C_123 T^T`` with ``T`` the stress
transformation (Bond) matrix of the rotation from material to section axes. The rotation
is laminate-constitutive-model's (``ply_axes_3d``, ``bond_matrix_3d``,
``rotate_stiffness_to_axes``); this module only names the wall's directions ``x`` and ``s``.

Public API
----------
VOIGT, SolidMaterial, GeneralSolidMaterial, material_from_card, material_axes, bond_matrix
(deprecated: LCM's ``bond_matrix_3d``).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Optional, Tuple, Union

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model.laminate_damping import DampingProperties
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalProperties
from laminate_constitutive_model.laminate_materials_3d import (AnisotropicProperties3D, ElasticProperties3D,
                                                              bond_matrix_3d, ply_axes_3d, rotate_stiffness_to_axes)

VOIGT: Tuple[str, ...] = ("xx", "yy", "zz", "yz", "xz", "xy")
_PAIRS = ((0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1))


def _free_strain_in_section(mat, delta_temperature: float, delta_moisture: float, theta_deg: float,
                            alpha_deg: float, eigenstrain: Optional[npt.ArrayLike],
                            tilt_deg: float) -> npt.NDArray[np.float64]:
    """``free_strain_in_section`` of either material (``stiffness`` and ``hygrothermal``)."""
    m = np.zeros(6)
    h = mat.hygrothermal
    if h is not None and (delta_temperature != 0.0 or delta_moisture != 0.0):
        m += (np.asarray(h.alpha_vector(), dtype=np.float64) * delta_temperature
              + np.asarray(h.beta_vector(), dtype=np.float64) * delta_moisture)
    if eigenstrain is not None:
        m += np.asarray(eigenstrain, dtype=np.float64).reshape(6)
    if not m.any():
        return np.zeros(6)
    R = material_axes(theta_deg, alpha_deg, tilt_deg)
    tm = np.array([[m[0], 0.5 * m[5], 0.5 * m[4]],
                   [0.5 * m[5], m[1], 0.5 * m[3]],
                   [0.5 * m[4], 0.5 * m[3], m[2]]])
    t = R @ tm @ R.T
    return np.array([t[0, 0], t[1, 1], t[2, 2], 2.0 * t[1, 2], 2.0 * t[0, 2], 2.0 * t[0, 1]])


_FREE_STRAIN_DOC = """Free strain (6,) in section axes, order ``VOIGT`` (engineering shear), for a
        temperature and moisture change and an eigenstrain, ply angle ``theta``, wall
        angle ``alpha`` and tilt ``phi``.

        In material axes it is ``alpha dT + beta dC + eps*`` (laminate-constitutive-model's
        ``material_free_strain`` with the full expansion vectors, shear terms included, plus
        the eigenstrain ``eps*``, Voigt order ``[11, 22, 33, 23, 13, 12]``, engineering
        shear). Turned to section axes as a strain tensor: ``R t R^T`` with ``R`` the
        columns of ``material_axes``.
        """

_STIFFNESS_DOC = """``C`` (6, 6) in section axes for ply angle ``theta`` in a wall at angle ``alpha``,
        tilted by ``phi`` out of the wall plane (laminate-constitutive-model's
        ``rotate_stiffness_to_axes`` with ``material_axes``)."""


@dataclass(frozen=True)
class SolidMaterial:
    """Orthotropic material in its own axes ``1, 2, 3`` (engineering constants).

    ``hygrothermal`` holds the expansion coefficients in the same axes
    (laminate-constitutive-model's ``HygrothermalProperties``) for thermal and moisture
    loads (``SolidSectionAnalysis.hygrothermal``); ``None`` means no expansion.
    ``damping`` holds the loss factors in the same axes (laminate-constitutive-model's
    ``DampingProperties``) for the section damping matrix
    (``SolidSectionAnalysis.damping_matrix``, R16); ``None`` means undamped.
    """

    E1: float
    E2: float
    E3: float
    G12: float
    G13: float
    G23: float
    nu12: float
    nu13: float
    nu23: float
    rho: float = 0.0
    hygrothermal: Optional[HygrothermalProperties] = None
    damping: Optional[DampingProperties] = None

    def __post_init__(self) -> None:
        for name in ("E1", "E2", "E3", "G12", "G13", "G23"):
            if not getattr(self, name) > 0.0:
                raise ValueError(f"SolidMaterial.{name} must be positive, got {getattr(self, name)}")
        try:
            elastic = ElasticProperties3D(E1=self.E1, E2=self.E2, E3=self.E3, v12=self.nu12, v13=self.nu13,
                                          v23=self.nu23, G12=self.G12, G13=self.G13, G23=self.G23)
        except ValueError as exc:
            raise ValueError("SolidMaterial constants are not positive definite") from exc
        object.__setattr__(self, "_elastic", elastic)

    @property
    def elastic(self) -> ElasticProperties3D:
        """The same constants as laminate-constitutive-model's ``ElasticProperties3D``."""
        return self._elastic  # type: ignore[attr-defined]

    @classmethod
    def isotropic(cls, E: float, nu: float, rho: float = 0.0, alpha: float = 0.0,
                  beta: float = 0.0) -> "SolidMaterial":
        """Isotropic, with thermal and moisture expansion ``alpha`` [1/K] and ``beta`` [-] if given."""
        G = E / (2.0 * (1.0 + nu))
        ht = HygrothermalProperties(alpha, alpha, alpha, beta, beta, beta) if (alpha or beta) else None
        return cls(E, E, E, G, G, G, nu, nu, nu, rho, ht)

    @classmethod
    def transversely_isotropic(cls, E1: float, E2: float, G12: float, nu12: float, G23: float,
                               rho: float = 0.0, nu23: Optional[float] = None) -> "SolidMaterial":
        """Isotropic in the 2-3 plane: ``E3 = E2``, ``G13 = G12``, ``nu13 = nu12`` and
        ``nu23 = E2 / (2 G23) - 1`` unless given."""
        if nu23 is None:
            nu23 = E2 / (2.0 * G23) - 1.0
        return cls(E1, E2, E2, G12, G12, G23, nu12, nu12, nu23, rho)

    @classmethod
    def from_ply(cls, ply_material, nu23: Optional[float] = None) -> "SolidMaterial":
        """From a thin-walled ``PlyMaterial`` (``E1, E2, G12, nu12, G13, G23``), with ``E3 = E2``
        and ``nu13 = nu12``. ``nu23`` defaults to ``E2 / (2 G23) - 1`` (transverse isotropy).
        An LCM ``MaterialCard`` (a wall laminate's ply material) gives ``from_material_card``."""
        if hasattr(ply_material, "elastic") and nu23 is None:
            return cls.from_material_card(ply_material)
        m = ply_material
        if nu23 is None:
            nu23 = m.E2 / (2.0 * m.G23) - 1.0
        return cls(m.E1, m.E2, m.E2, m.G12, m.G13, m.G23, m.nu12, m.nu12, nu23, getattr(m, "rho", 0.0))

    @classmethod
    def from_elastic(cls, elastic, rho: float = 0.0,
                     hygrothermal: Optional[HygrothermalProperties] = None,
                     damping: Optional[DampingProperties] = None) -> "SolidMaterial":
        """From laminate-constitutive-model's ``ElasticProperties3D`` (same constants, with
        ``v12, v13, v23`` as ``nu12, nu13, nu23``)."""
        e = elastic
        return cls(e.E1, e.E2, e.E3, e.G12, e.G13, e.G23, e.v12, e.v13, e.v23, rho, hygrothermal, damping)

    @classmethod
    def from_material_card(cls, card) -> "SolidMaterial":
        """From laminate-constitutive-model's ``MaterialCard``, with its density, expansion
        coefficients (``card.hygrothermal``) and loss factors (``card.damping``). The card's
        ``elastic`` must be orthotropic engineering constants; ``material_from_card`` takes any
        card."""
        if not isinstance(card.elastic, ElasticProperties3D):
            raise TypeError(f"card {getattr(card, 'name', '')!r} has a general elastic law "
                            f"({type(card.elastic).__name__}): use GeneralSolidMaterial.from_material_card "
                            "or material_from_card")
        return cls.from_elastic(card.elastic, card.density, getattr(card, "hygrothermal", None),
                                getattr(card, "damping", None))

    def compliance(self) -> npt.NDArray[np.float64]:
        """``S`` (6, 6) in material axes, Voigt order ``[11, 22, 33, 23, 13, 12]`` (LCM's)."""
        return np.array(self.elastic.compliance_matrix(), dtype=np.float64)

    def stiffness(self) -> npt.NDArray[np.float64]:
        """``C`` (6, 6) in material axes (LCM's ``stiffness_matrix``)."""
        C = np.array(self.elastic.stiffness_matrix(), dtype=np.float64)
        return 0.5 * (C + C.T)

    def loss_stiffness(self) -> npt.NDArray[np.float64]:
        """Loss stiffness ``C''`` (6, 6) in material axes (LCM's ``DampingProperties.loss_stiffness``,
        R1.27); zeros when undamped."""
        if self.damping is None:
            return np.zeros((6, 6))
        return np.array(self.damping.loss_stiffness(self.elastic), dtype=np.float64)

    def loss_stiffness_in_section(self, theta_deg: float = 0.0, alpha_deg: float = 0.0,
                                  tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
        """``C''`` (6, 6) in section axes, turned exactly as ``stiffness_in_section`` turns ``C``."""
        return rotate_stiffness_to_axes(self.loss_stiffness(), material_axes(theta_deg, alpha_deg, tilt_deg))

    def free_strain_in_section(self, delta_temperature: float, delta_moisture: float = 0.0,
                               theta_deg: float = 0.0, alpha_deg: float = 0.0,
                               eigenstrain: Optional[npt.ArrayLike] = None,
                               tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
        return _free_strain_in_section(self, delta_temperature, delta_moisture, theta_deg, alpha_deg, eigenstrain,
                                       tilt_deg)

    free_strain_in_section.__doc__ = _FREE_STRAIN_DOC

    def stiffness_in_section(self, theta_deg: float = 0.0, alpha_deg: float = 0.0,
                             tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
        return rotate_stiffness_to_axes(self.stiffness(), material_axes(theta_deg, alpha_deg, tilt_deg))

    stiffness_in_section.__doc__ = _STIFFNESS_DOC


@dataclass(frozen=True, eq=False)
class GeneralSolidMaterial:
    """General anisotropic material: any symmetric positive-definite stiffness ``C`` (6, 6)
    in its own axes ``1, 2, 3`` (21 constants), Voigt order ``[11, 22, 33, 23, 13, 12]`` with
    engineering shear strains (laminate-constitutive-model's).

    ``C`` is checked and stored by laminate-constitutive-model's ``AnisotropicProperties3D``
    (symmetric to 1e-10, positive definite) and kept read-only. ``hygrothermal`` holds the
    full expansion tensor in the same axes (``HygrothermalProperties``, shear terms
    included; ``HygrothermalProperties.from_vectors``). Strengths, where a failure check
    needs them, are read in these axes: give a material in its fibre axes and turn the
    element (its angles), not the material.
    """

    C: npt.NDArray[np.float64]
    rho: float = 0.0
    hygrothermal: Optional[HygrothermalProperties] = None
    damping: Optional[DampingProperties] = None

    def __post_init__(self) -> None:
        elastic = AnisotropicProperties3D(np.asarray(self.C, dtype=np.float64))
        object.__setattr__(self, "C", elastic.C)
        object.__setattr__(self, "_elastic", elastic)

    def __eq__(self, other: object) -> bool:
        if not isinstance(other, GeneralSolidMaterial):
            return NotImplemented
        return (self.elastic == other.elastic and self.rho == other.rho and self.hygrothermal == other.hygrothermal
                and self.damping == other.damping)

    def __hash__(self) -> int:
        return hash((self.elastic, self.rho, self.hygrothermal, self.damping))

    @property
    def elastic(self) -> AnisotropicProperties3D:
        """The same law as laminate-constitutive-model's ``AnisotropicProperties3D``."""
        return self._elastic  # type: ignore[attr-defined]

    @classmethod
    def from_compliance(cls, S: npt.ArrayLike, rho: float = 0.0,
                        hygrothermal: Optional[HygrothermalProperties] = None,
                        damping: Optional[DampingProperties] = None) -> "GeneralSolidMaterial":
        """From a compliance ``S`` (6, 6) in material axes."""
        return cls(AnisotropicProperties3D.from_compliance(S).C, rho, hygrothermal, damping)

    @classmethod
    def from_elastic(cls, elastic, rho: float = 0.0,
                     hygrothermal: Optional[HygrothermalProperties] = None,
                     damping: Optional[DampingProperties] = None) -> "GeneralSolidMaterial":
        """From any of laminate-constitutive-model's elastic laws (``ElasticMaterial3D``:
        ``AnisotropicProperties3D`` or ``ElasticProperties3D``), by its ``stiffness_matrix``."""
        return cls(np.asarray(elastic.stiffness_matrix(), dtype=np.float64), rho, hygrothermal, damping)

    @classmethod
    def from_orthotropic(cls, material: SolidMaterial) -> "GeneralSolidMaterial":
        """The same material as a 6 x 6: its stiffness, and so every result, bit for bit."""
        return cls(material.stiffness(), material.rho, material.hygrothermal, material.damping)

    @classmethod
    def from_material_card(cls, card) -> "GeneralSolidMaterial":
        """From laminate-constitutive-model's ``MaterialCard``, with its density, expansion
        coefficients (``card.hygrothermal``) and loss factors (``card.damping``)."""
        return cls.from_elastic(card.elastic, card.density, getattr(card, "hygrothermal", None),
                                getattr(card, "damping", None))

    def compliance(self) -> npt.NDArray[np.float64]:
        """``S`` (6, 6) in material axes, Voigt order ``[11, 22, 33, 23, 13, 12]`` (LCM's)."""
        return np.array(self.elastic.compliance_matrix(), dtype=np.float64)

    def stiffness(self) -> npt.NDArray[np.float64]:
        """``C`` (6, 6) in material axes (a writable copy)."""
        C = np.array(self.C, dtype=np.float64)
        return 0.5 * (C + C.T)

    def free_strain_in_section(self, delta_temperature: float, delta_moisture: float = 0.0,
                               theta_deg: float = 0.0, alpha_deg: float = 0.0,
                               eigenstrain: Optional[npt.ArrayLike] = None,
                               tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
        return _free_strain_in_section(self, delta_temperature, delta_moisture, theta_deg, alpha_deg, eigenstrain,
                                       tilt_deg)

    free_strain_in_section.__doc__ = _FREE_STRAIN_DOC

    def stiffness_in_section(self, theta_deg: float = 0.0, alpha_deg: float = 0.0,
                             tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
        return rotate_stiffness_to_axes(self.stiffness(), material_axes(theta_deg, alpha_deg, tilt_deg))

    stiffness_in_section.__doc__ = _STIFFNESS_DOC

    def loss_stiffness(self) -> npt.NDArray[np.float64]:
        """Loss stiffness ``C''`` (6, 6) in material axes (LCM's ``DampingProperties.loss_stiffness``
        of ``elastic``, R1.27); zeros when undamped."""
        if self.damping is None:
            return np.zeros((6, 6))
        return np.array(self.damping.loss_stiffness(self.elastic), dtype=np.float64)

    def loss_stiffness_in_section(self, theta_deg: float = 0.0, alpha_deg: float = 0.0,
                                  tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
        """``C''`` (6, 6) in section axes, turned exactly as ``stiffness_in_section`` turns ``C``."""
        return rotate_stiffness_to_axes(self.loss_stiffness(), material_axes(theta_deg, alpha_deg, tilt_deg))


#: Either material: what a ``SectionMesh`` holds per material id.
AnySolidMaterial = Union[SolidMaterial, GeneralSolidMaterial]


def material_from_card(card) -> AnySolidMaterial:
    """The 3D material of laminate-constitutive-model's ``MaterialCard``: a ``SolidMaterial``
    for orthotropic constants (``ElasticProperties3D``), a ``GeneralSolidMaterial`` for any
    other elastic law (``AnisotropicProperties3D``), with the card's density, expansion and
    loss factors."""
    if isinstance(card.elastic, ElasticProperties3D):
        return SolidMaterial.from_material_card(card)
    return GeneralSolidMaterial.from_material_card(card)


def material_axes(theta_deg: float, alpha_deg: float, tilt_deg: float = 0.0) -> npt.NDArray[np.float64]:
    """Columns ``e1, e2, e3`` in section axes ``(x, y, z)`` (see the module notes): LCM's
    ``ply_axes_3d`` in the plane of ``d1`` and the wall direction ``s`` at angle ``alpha``,
    with ``d1 = cos(phi) x + sin(phi) n`` turned by the tilt ``phi`` toward the wall
    normal ``n = x cross s`` (``d1 = x`` at no tilt)."""
    al = np.deg2rad(alpha_deg)
    s = [0.0, np.cos(al), np.sin(al)]
    if tilt_deg == 0.0:
        return ply_axes_3d(float(theta_deg), [1.0, 0.0, 0.0], s)
    ph = np.deg2rad(tilt_deg)
    d1 = [np.cos(ph), -np.sin(ph) * np.sin(al), np.sin(ph) * np.cos(al)]
    return ply_axes_3d(float(theta_deg), d1, s)


def bond_matrix(R: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Deprecated: use laminate-constitutive-model's ``bond_matrix_3d``; removal in 0.22.0.

    Stress transformation ``sigma_section = T sigma_material`` for the rotation ``R``
    (columns: material axes in section axes), Voigt order ``VOIGT``.
    """
    warnings.warn("solid.bond_matrix is deprecated and will be removed in 0.22.0: use "
                  "laminate-constitutive-model's bond_matrix_3d", DeprecationWarning, stacklevel=2)
    return bond_matrix_3d(R)
