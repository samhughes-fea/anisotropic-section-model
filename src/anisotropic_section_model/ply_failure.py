# anisotropic_section_model/ply_failure.py
"""Ply failure criteria: maximum stress, Tsai-Wu, Hashin and Puck, as exposures.

Every criterion gives an **exposure** ``f`` for a ply stress state: the factor by which
the stresses are past (``f > 1``) or short of (``f < 1``) the failure surface along a
proportional load path. The reserve factor is ``RF = 1 / f`` and the margin of safety
``MS = RF - 1``. For a criterion that is homogeneous of degree one in the stresses
(maximum stress, Hashin fibre compression, Puck) ``f`` is the criterion itself; for a
quadratic one (Tsai-Wu, the other Hashin modes) it is the root of ``a RF^2 + b RF = 1``,
so ``f`` always scales linearly with the load.

Stresses are in ply axes (1 fibre, 2 transverse in the ply plane, 3 normal), Voigt order
``[sigma_11, sigma_22, sigma_33, tau_23, tau_13, tau_12]``, shape ``(..., 6)``.

- **Maximum stress:** each stress against its strength.
- **Tsai-Wu** (3D) with the interaction ``F_ij = F_star sqrt(F_ii F_jj)`` (default
  ``F_star = -1/2``).
- **Hashin** (1980, 3D): fibre tension / compression and matrix tension / compression.
- **Puck** (Puck and Schuermann 2002; VDI 2014): fibre failure ``sigma_11 / X``, and
  inter-fibre failure on the most stressed action plane, found by a search over the
  plane angle ``theta``. In plane stress it reduces to Puck's modes A, B and C.

The criteria themselves are laminate-constitutive-model's array exposures
(``ply_exposures`` and friends), and so are the strengths: every function takes LCM's
``StrengthProperties3D``, with the Tsai-Wu interaction (``tsai_wu_interaction``, LCM's
``"tsai-wu"`` by default, which is ``F_star = -1/2``) and Puck's inclinations (``puck``, LCM's
``PuckParameters``) as keywords, or LCM's ``MaterialStrength``, one ply material's strengths
with its own Tsai-Wu interaction and Puck inclinations, which keeps its own settings.
``material_strength`` builds one with this package's defaults (``S13 = S12``, ``S23`` from
Puck's ``R_TT``) for callers that do not import LCM. ``PlyStrength``, the same bundle as
this package's own type, is deprecated (``PlyStrength.material_strength`` converts it).

The stress gradients ``d f / d stress`` of every criterion (``GRADIENT_CRITERIA``) are
laminate-constitutive-model's too (``ply_exposure_gradients``); ``exposure_gradients``
takes the same strengths and keywords as ``exposures``. Tsai-Wu is smooth; maximum
stress, Hashin and Puck are smooth between switches of their governing component, mode,
stress sign or (Puck) fracture plane, and give a ``mode_gap``, the relative distance in
exposure to the nearest switch, where the gradient jumps. ``DEFAULT_GRADIENT_CRITERIA``
(maximum stress and Tsai-Wu) is what the derivative methods use unless told otherwise.

Public API
----------
Strength, is_strength, CRITERIA, GRADIENT_CRITERIA, DEFAULT_GRADIENT_CRITERIA, max_stress, tsai_wu, hashin, puck,
exposures, exposure_gradients, material_strength, PlyStrength (deprecated).
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, replace
from typing import Any, Dict, Optional, Tuple, Union

import numpy as np
import numpy.typing as npt
from laminate_constitutive_model.laminate_materials_3d import StrengthProperties3D
from laminate_constitutive_model.laminate_ply_exposure import MaterialStrength, PuckParameters

__all__ = ["Strength", "is_strength", "material_strength", "PlyStrength", "CRITERIA", "GRADIENT_CRITERIA", "DEFAULT_GRADIENT_CRITERIA", "max_stress", "tsai_wu", "hashin", "puck", "exposures",
           "exposure_gradients"]

#: criteria in output order
CRITERIA = ("max_stress", "tsai_wu", "hashin", "puck")

#: criteria whose stress gradient laminate-constitutive-model gives (``exposure_gradients``):
#: all of them since laminate-constitutive-model 0.5.0
GRADIENT_CRITERIA = ("max_stress", "tsai_wu", "hashin", "puck")

#: the criteria ``exposure_gradients`` and the ``SectionStrength`` derivative methods use by
#: default (Hashin and Puck cost more and are asked for by name)
DEFAULT_GRADIENT_CRITERIA = ("max_stress", "tsai_wu")


@dataclass(frozen=True)
class PlyStrength:
    """Deprecated: use laminate-constitutive-model's ``MaterialStrength`` (``material_strength``
    builds one with the same arguments and defaults); removal in 0.22.0.

    Ply strengths (all positive, compressive ones as magnitudes) and criterion parameters,
    per ply material.

    Parameters
    ----------
    Xt, Xc : float
        Fibre-direction tensile and compressive strengths.
    Yt, Yc : float
        Transverse tensile and compressive strengths.
    S12 : float
        In-plane (and 1-3) shear strength.
    S23 : float, optional
        Transverse (2-3) shear strength. Default Puck's ``R_TT^A = Yc / (2 (1 + p_TT))``.
    Zt, Zc : float, optional
        Through-thickness strengths. Default ``Yt``, ``Yc`` (transversely isotropic ply).
    F_star : float
        Normalised Tsai-Wu interaction, ``-1/2`` by default.
    p_TL_t, p_TL_c, p_TT : float
        Puck inclination parameters ``p_perp_par^+``, ``p_perp_par^-`` and
        ``p_perp_perp^{+,-}``. Defaults 0.30, 0.25 and 0.25 (glass-epoxy values; carbon-epoxy
        is about 0.35, 0.30 and 0.25-0.30).
    """

    Xt: float
    Xc: float
    Yt: float
    Yc: float
    S12: float
    S23: Optional[float] = None
    Zt: Optional[float] = None
    Zc: Optional[float] = None
    F_star: float = -0.5
    p_TL_t: float = 0.30
    p_TL_c: float = 0.25
    p_TT: float = 0.25

    def __post_init__(self) -> None:
        for name in ("Xt", "Xc", "Yt", "Yc", "S12"):
            if not getattr(self, name) > 0.0:
                raise ValueError(f"PlyStrength.{name} must be positive, got {getattr(self, name)}")
        for name in ("S23", "Zt", "Zc"):
            v = getattr(self, name)
            if v is not None and not v > 0.0:
                raise ValueError(f"PlyStrength.{name} must be positive, got {v}")
        if not -1.0 < self.F_star < 1.0:
            raise ValueError(f"PlyStrength.F_star must lie in (-1, 1), got {self.F_star}")
        warnings.warn("ply_failure.PlyStrength is deprecated and will be removed in 0.22.0: use "
                      "laminate-constitutive-model's MaterialStrength (ply_failure.material_strength "
                      "builds one; PlyStrength.material_strength converts)", DeprecationWarning, stacklevel=3)

    @classmethod
    def from_strength_properties(cls, strength, **parameters) -> "PlyStrength":
        """From laminate-constitutive-model's ``StrengthProperties3D``; ``parameters`` sets
        ``F_star`` and the Puck inclinations. Its ``S13`` is not used (this package takes
        ``S12`` for ``tau_13``)."""
        return cls(Xt=strength.Xt, Xc=strength.Xc, Yt=strength.Yt, Yc=strength.Yc, S12=strength.S12,
                   S23=strength.S23, Zt=strength.Zt, Zc=strength.Zc, **parameters)

    @property
    def R_TT(self) -> float:
        """Puck's fracture resistance of the action plane against transverse shear, ``R_perp_perp^A``."""
        return PuckParameters(p_TT=self.p_TT).R_TT(
            StrengthProperties3D(Xt=self.Xt, Xc=self.Xc, Yt=self.Yt, Yc=self.Yc, S12=self.S12))

    @property
    def s23(self) -> float:
        return self.S23 if self.S23 is not None else self.R_TT

    @property
    def zt(self) -> float:
        return self.Zt if self.Zt is not None else self.Yt

    @property
    def zc(self) -> float:
        return self.Zc if self.Zc is not None else self.Yc


    def strength_properties(self) -> StrengthProperties3D:
        """The strengths as laminate-constitutive-model's ``StrengthProperties3D``
        (``S13 = S12``, ``S23``, ``Zt`` and ``Zc`` with this class's defaults)."""
        return StrengthProperties3D(Xt=self.Xt, Xc=self.Xc, Yt=self.Yt, Yc=self.Yc, S12=self.S12,
                                    Zt=self.zt, Zc=self.zc, S13=self.S12, S23=self.s23)

    def material_strength(self) -> MaterialStrength:
        """The same strengths and criterion parameters as laminate-constitutive-model's
        ``MaterialStrength``."""
        return MaterialStrength(self.strength_properties(), _interaction(self.F_star),
                                PuckParameters(self.p_TL_t, self.p_TL_c, self.p_TT))


def _interaction(F_star: float) -> Union[str, float]:
    return "tsai-wu" if F_star == -0.5 else float(F_star)


def material_strength(Xt: float, Xc: float, Yt: float, Yc: float, S12: float, S23: Optional[float] = None,
                      Zt: Optional[float] = None, Zc: Optional[float] = None, F_star: float = -0.5,
                      p_TL_t: float = 0.30, p_TL_c: float = 0.25, p_TT: float = 0.25,
                      S13: Optional[float] = None) -> MaterialStrength:
    """laminate-constitutive-model's ``MaterialStrength``: one ply material's strengths with its
    own Tsai-Wu interaction and Puck inclinations, for callers that do not import LCM.

    Parameters
    ----------
    Xt, Xc : float
        Fibre-direction tensile and compressive strengths (positive).
    Yt, Yc : float
        Transverse tensile and compressive strengths.
    S12 : float
        In-plane shear strength.
    S23 : float, optional
        Transverse (2-3) shear strength. Default Puck's ``R_TT^A = Yc / (2 (1 + p_TT))``.
    Zt, Zc : float, optional
        Through-thickness strengths. Default ``Yt``, ``Yc``.
    F_star : float
        Normalised Tsai-Wu interaction in (-1, 1); ``-1/2`` (LCM's ``"tsai-wu"``) by default.
    p_TL_t, p_TL_c, p_TT : float
        Puck inclination parameters; defaults 0.30, 0.25 and 0.25 (glass-epoxy).
    S13 : float, optional
        The 1-3 shear strength. Default ``S12``.

    Returns
    -------
    laminate_constitutive_model.MaterialStrength
        The bundle every function here, and ``SectionStrength``, takes as a strength.
    """
    if not -1.0 < F_star < 1.0:
        raise ValueError(f"F_star must lie in (-1, 1), got {F_star}")
    puck_parameters = PuckParameters(p_TL_t, p_TL_c, p_TT)
    st = StrengthProperties3D(Xt=Xt, Xc=Xc, Yt=Yt, Yc=Yc, S12=S12, Zt=Zt, Zc=Zc, S13=S13, S23=S23)
    if S23 is None:
        st = replace(st, S23=puck_parameters.R_TT(st))
    return MaterialStrength(st, _interaction(F_star), puck_parameters)


#: a ply strength: laminate-constitutive-model's ``StrengthProperties3D``, or its
#: ``MaterialStrength`` with criterion parameters of its own (or the deprecated ``PlyStrength``)
Strength = Union[StrengthProperties3D, MaterialStrength, PlyStrength]


def is_strength(value: Any) -> bool:
    """Whether ``value`` is a ply strength (``StrengthProperties3D``, ``MaterialStrength`` or a
    deprecated ``PlyStrength``)."""
    return isinstance(value, (StrengthProperties3D, MaterialStrength, PlyStrength))


def _lcm(st: Strength, tsai_wu_interaction: Union[str, float, None] = None,
         puck: Optional[PuckParameters] = None):
    """``(strength, interaction, puck)`` in laminate-constitutive-model's terms. A
    ``MaterialStrength`` (or ``PlyStrength``) carries its own parameters; an LCM strength takes the keywords, or
    LCM's defaults."""
    if isinstance(st, PlyStrength):
        st = st.material_strength()
    if isinstance(st, MaterialStrength):
        return st.strength, st.tsai_wu_interaction, st.puck
    if isinstance(st, StrengthProperties3D):
        return (st, "tsai-wu" if tsai_wu_interaction is None else tsai_wu_interaction,
                PuckParameters() if puck is None else puck)
    raise TypeError(f"a ply strength must be laminate-constitutive-model's StrengthProperties3D, got {type(st).__name__}")


def max_stress(s, st: Strength) -> Tuple[np.ndarray, np.ndarray]:
    """Maximum-stress exposure and its governing component (``"s11t"``, ``"s22c"``, ``"t12"`` ...)."""
    from laminate_constitutive_model.laminate_ply_exposure import max_stress_exposure

    return max_stress_exposure(s, _lcm(st)[0])


def tsai_wu(s, st: Strength, *, tsai_wu_interaction: Union[str, float, None] = None) -> np.ndarray:
    """Tsai-Wu exposure (3D, ``F_ij = F_star sqrt(F_ii F_jj)`` for the normal-stress pairs;
    ``tsai_wu_interaction`` as LCM's ``tsai_wu_exposure`` takes it)."""
    from laminate_constitutive_model.laminate_ply_exposure import tsai_wu_exposure

    strength, interaction, _ = _lcm(st, tsai_wu_interaction)
    return tsai_wu_exposure(s, strength, interaction)


def hashin(s, st: Strength) -> Tuple[np.ndarray, np.ndarray]:
    """Hashin (1980) exposure and mode: ``"FT"``, ``"FC"``, ``"MT"`` or ``"MC"``."""
    from laminate_constitutive_model.laminate_ply_exposure import hashin_exposure

    return hashin_exposure(s, _lcm(st)[0])


def puck(s, st: Strength, *, puck: Optional[PuckParameters] = None) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Puck exposure, mode (``"FFT"``, ``"FFC"``, ``"IFF-A"``, ``"IFF-B"``, ``"IFF-C"``) and
    the fracture-plane angle in degrees (for inter-fibre failure).

    The action plane is searched in 1-degree steps over [-90, 90) and refined by a
    parabola through the best step and its neighbours. Modes A, B and C are named as in
    plane stress: A for a tensile normal stress on the fracture plane, B for a compressive
    one on the plane at 0 degrees, C on an inclined plane.
    """
    from laminate_constitutive_model.laminate_ply_exposure import puck_exposure

    strength, _, params = _lcm(st, puck=puck)
    return puck_exposure(s, strength, params)


def exposures(s, st: Strength, *, tsai_wu_interaction: Union[str, float, None] = None,
              puck: Optional[PuckParameters] = None) -> Dict[str, np.ndarray]:
    """Every criterion's exposure and mode: ``{"max_stress": f, "max_stress_mode": ..., ...,
    "puck_angle": degrees, "exposure": max over criteria, "margin": 1 / exposure - 1}``."""
    from laminate_constitutive_model.laminate_ply_exposure import ply_exposures

    strength, interaction, params = _lcm(st, tsai_wu_interaction, puck)
    return ply_exposures(s, strength, interaction, params)


def exposure_gradients(s, st: Strength, criteria=DEFAULT_GRADIENT_CRITERIA, *,
                       tsai_wu_interaction: Union[str, float, None] = None,
                       puck: Optional[PuckParameters] = None) -> Dict[str, np.ndarray]:
    """Exposures and their stress gradients (1/Pa) for ``criteria`` (from ``GRADIENT_CRITERIA``):
    ``{"tsai_wu": f, "tsai_wu_gradient": (..., 6), "max_stress": f, "max_stress_gradient": ...,
    "max_stress_mode": ..., "max_stress_mode_gap": (f - f_2) / f, ...}``. Maximum stress,
    Hashin and Puck also give ``c + "_mode"`` and ``c + "_mode_gap"`` (0 at a switch of
    component, mode, stress sign or fracture plane, where the gradient jumps), and Puck
    ``"puck_angle"`` (degrees).

    Needs laminate-constitutive-model 0.5.0 or later.
    """
    from laminate_constitutive_model.laminate_ply_exposure import ply_exposure_gradients

    strength, interaction, params = _lcm(st, tsai_wu_interaction, puck)
    return ply_exposure_gradients(s, strength, tuple(criteria), interaction, params)


def ply_stress_from_wall(sigma_11, sigma_22, tau_12, tau_xn, tau_sn, sigma_nn, angle_deg) -> npt.NDArray[np.float64]:
    """Ply-axis 3D stresses ``(..., 6)`` from a thin-walled recovery: in-plane ply stresses,
    and the transverse shears turned from wall to ply axes (``tau_13, tau_23``)."""
    from anisotropic_section_model.thin_walled.laminate import shear_rotation

    R = shear_rotation(np.radians(angle_deg))
    t13 = R[0, 0] * np.asarray(tau_xn) + R[0, 1] * np.asarray(tau_sn)
    t23 = R[1, 0] * np.asarray(tau_xn) + R[1, 1] * np.asarray(tau_sn)
    return np.stack(np.broadcast_arrays(sigma_11, sigma_22, sigma_nn, t23, t13, tau_12), axis=-1).astype(np.float64)
