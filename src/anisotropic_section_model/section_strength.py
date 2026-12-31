"""Ply stresses and failure exposures of one beam section under its section forces.

``SectionStrength`` takes a section (thin-walled or meshed in 2D), the strength of every
ply material, and a set of section forces, and gives the 3D ply stresses at sampling
points over the section, every failure criterion of ``ply_failure`` (maximum stress,
Tsai-Wu, Hashin, Puck) at each point, and the critical point: which wall or element, which
ply, where in the section and through the thickness, by which criterion and mode.

It is a section-level check only: it knows nothing about where the forces come from.
Running it along a beam (forces from a beam solve, envelopes over load cases) is 1d-fem's.

Forces
------
Section forces are in this package's beam order in the public frame B (``axes``,
``ThinWalledSection.timoshenko_stiffness``, BeamDyn): ``[F_X, F_Y, N, M_X, M_Y, M_Z]``,
beam axis ``Z``, about ``reference`` (X, Y) (the section origin by default).
``influence`` maps B forces about the origin to the ply stresses, and every result's
``forces`` are B forces about the origin (section contract v3). ``order="analysis"``, the
section analyses' own (engine) order ``[N, M_y, M_z, V_y, V_z, T]``, is deprecated and goes
in 1.0. Positions are B's ``(X, Y)``.

Recovery
--------
- **Thin-walled** (``from_thin_walled``): the coupled Saint-Venant wall strains of
  ``thin_walled.ThinWalledSectionAnalysis``, the released wall resultants set to zero, and
  the ply stresses of each wall laminate through the thickness
  (``thin_walled.stress_recovery``), with the interlaminar stresses from 3D equilibrium.
  ``points_per_wall`` points along every wall (ends included) and ``points_per_ply``
  heights through every ply (bottom, ..., top).
- **Solid** (``from_solid``): the 3D stresses of ``solid.SolidSectionAnalysis`` in material
  axes at every quadrature point of the mesh.

Both are Saint-Venant states: the forces vary along the beam as with no distributed load
(``M_x' = -F_y``, ``M_y' = F_x``), which sets the transverse shear and the interlaminar
stresses.

Stresses are linear in the forces, so each section is solved once for six unit forces and
any number of load cases cost a matrix product; only the failure criteria are evaluated
per case. Ply stresses are in ply axes, ``ply_failure`` order
``[sigma_11, sigma_22, sigma_33, tau_23, tau_13, tau_12]``.

Superposed loads
----------------
One stress state per point goes through the criteria (R7 section 8, gap G13). ``loads``
(name -> load) at build time adds one column block per load to the influence matrices,
``load_influence[name]`` (m, 6): the load's ply stresses at zero section force. A load case
is then ``stress = influence @ F + sum_k a_k load_influence[k]``, still a matrix product,
with ``F`` the section forces the beam carries and ``a_k`` each load's amplitude
(``evaluate(F, loads={name: a})``).

- A **thermal, moisture or residual load** (R14; both engines): anything the engine's
  ``hygrothermal`` takes, or its response (``ThinWalledSection.hygrothermal``,
  ``SolidSection.hygrothermal``, the analyses' ``hygrothermal``). Its block is the free
  beam's residual stress, net of each ply's free strain. The beam law under the load is
  ``F = K (psi - a psi_T)`` (contract 3.7), and ``F`` here is that beam force. The stresses
  are linear in the load state, so ``a`` scales the temperature, moisture and eigenstrain
  together.
- A **pressure on thin walls** (R2 section 3.22): what ``ThinWalledSection.pressure`` returns. Its block is
  the walls' stretching and bending round the section, at zero section force. The thrust on a closed end is part
  of ``F``.
- A **distributed load** (R15; 2D sections): a ``solid.SectionLoad`` (pressure, body force,
  gravity, centrifugal). Its block is ``SectionLoads.response(load).stresses``, the
  load-dependent solution at zero section force, which holds what the Saint-Venant state
  does not: the stress a pressure puts through a wall and the ``V'`` part of the
  interlaminar stresses.

A **mode-basis beam** (``from_solid(mode_basis=)``, a ``solid.ModeBasis`` with its
``fields``) gives its state as amplitudes ``z = [q'; q]`` (2n) rather than as forces:
``mode_influence`` (m, 6, 2n) maps them to the ply stresses, ``C (N_x Phi q' + B Phi q)``
with the section's own (curved, if so) operators, and ``evaluate(None, modes=z, loads={name: a})``
adds each thermal load's eigenstress ``-C eps_T`` (``eigenstress[name]``): the beam's
amplitudes already hold the free beam's deformation and, to the basis' extent, a
distributed load's. A mode-basis state takes no section forces and no distributed load.

The criteria stay laminate-constitutive-model's; envelopes over load cases and stations
are the beam solver's (1d-fem). Layup derivatives (``influence_derivative``,
``derivative``) are of the Saint-Venant block only.

Layup derivatives
-----------------
``influence_derivative(param)`` is the exact derivative of the influence matrices for one
ply angle or thickness (``thin_walled.layup_sensitivity.LayupParameter``) with the section
forces held fixed (``thin_walled.stress_derivative``, ``solid.layup_sensitivity.point_stress_derivative``);
``stress_derivative`` applies it to a set of forces. How the forces change with the layup
along a beam is the beam solver's part (1d-fem).

``derivative(param, forces)`` (``derivatives`` for several) goes on to the exposures of the
criteria asked for (any of ``ply_failure.GRADIENT_CRITERIA``; maximum stress and Tsai-Wu by
default, Hashin and Puck by name), with each criterion's stress gradient from
laminate-constitutive-model, and ``SectionStrengthDerivative.critical`` gives the derivative
at the most exposed point with a ``near_tie`` flag where another point, criterion or mode
(a max-stress component, a Hashin mode, a Puck mode or fracture plane) is within a
tolerance of it. The
derivatives are per point, exact away from such ties; aggregating them over points,
stations and load cases (a KS function, say) is the beam solver's.

Public API
----------
SectionStrength, SectionStrengthResult, CriticalPoint, SectionStrengthDerivative,
CriticalDerivative.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt

from laminate_constitutive_model import PuckParameters

from anisotropic_section_model.ply_failure import (CRITERIA, DEFAULT_GRADIENT_CRITERIA, GRADIENT_CRITERIA, Strength,
                                                   exposure_gradients, exposures, is_strength)

__all__ = ["SectionStrength", "SectionStrengthResult", "CriticalPoint", "SectionStrengthDerivative",
           "CriticalDerivative", "ANALYSIS_FROM_BEAM", "to_analysis_forces"]

Array = npt.NDArray[np.float64]

#: positions of the section analyses' forces [N, M_y, M_z, V_y, V_z, T] in the swapped-order
#: beam forces [Fx, Fy, N, Mx, My, Mz] (``axes.TO_ENGINE``); B forces go through
#: ``to_analysis_forces`` (``axes.to_engine``), which also changes the moments' signs
ANALYSIS_FROM_BEAM = [2, 3, 4, 0, 1, 5]

StrengthSpec = Union[Strength, Mapping, Callable, None]


def to_analysis_forces(forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0)) -> Array:
    """B beam-order section forces ``(..., 6)`` about ``reference`` (X, Y) to the analysis
    (engine) order about the origin."""
    from anisotropic_section_model import axes

    f = np.array(forces, dtype=np.float64, copy=True)
    x, y = float(reference[0]), float(reference[1])
    if x or y:  # moments about the origin: M + r x F (B is right-handed)
        f[..., 3] += y * f[..., 2]
        f[..., 4] -= x * f[..., 2]
        f[..., 5] += x * f[..., 1] - y * f[..., 0]
    return f @ axes._engine_to_b_matrix(6)


@dataclass(frozen=True)
class CriticalPoint:
    """The most exposed sampling point of a section for one criterion (or all of them).

    ``wall`` is the wall index (thin-walled) or ``None``; ``element`` the mesh element
    (solid) or ``None``. ``name`` is the wall's name, when it has one. ``position`` is
    ``(X, Y)`` in B, ``n`` the height through the wall (thin-walled).
    ``criterion`` is the governing criterion and ``mode`` its mode. ``stress`` is the ply
    stress there, ply axes.
    """

    exposure: float
    criterion: str
    mode: str
    index: int
    ply: int
    wall: Optional[int]
    element: Optional[int]
    name: str
    position: Tuple[float, float]
    n: float
    stress: Array

    @property
    def reserve_factor(self) -> float:
        return float(1.0 / self.exposure) if self.exposure > 0 else float("inf")

    @property
    def margin(self) -> float:
        return self.reserve_factor - 1.0

    def as_dict(self) -> Dict[str, object]:
        return {"exposure": self.exposure, "reserve_factor": self.reserve_factor, "criterion": self.criterion,
                "mode": self.mode, "ply": self.ply, "wall": self.wall, "element": self.element, "name": self.name,
                "position": list(self.position), "n": self.n, "stress": self.stress.tolist()}


@dataclass
class SectionStrengthResult:
    """Ply stresses and exposures at every sampling point of a section for one load case.

    Attributes
    ----------
    stress : ndarray (m, 6)
        Ply-axis stresses at the sampling points.
    exposures : dict
        ``ply_failure.exposures`` output per point: ``"max_stress"``, ``"tsai_wu"``,
        ``"hashin"``, ``"puck"`` exposures, their ``*_mode`` and ``"exposure"`` (the largest).
    """

    check: "SectionStrength"
    forces: Array
    stress: Array
    exposures: Dict[str, np.ndarray]
    #: amplitudes of the superposed loads of this case, by name
    loads: Dict[str, float] = field(default_factory=dict)
    #: the mode-basis state ``[q'; q]`` of this case, if given in place of forces
    modes: Optional[Array] = None

    def exposure(self, criterion: str = "exposure") -> Array:
        """Exposure per point for ``criterion`` (one of ``ply_failure.CRITERIA``, or the envelope)."""
        return np.asarray(self.exposures[criterion], dtype=np.float64)

    def critical(self, criterion: str = "exposure", where: Optional[np.ndarray] = None) -> CriticalPoint:
        """The most exposed point, over all points or the boolean selection ``where``."""
        f = self.exposure(criterion).copy()
        if where is not None:
            f[~np.asarray(where, dtype=bool)] = -np.inf
        i = int(np.argmax(f))
        if criterion == "exposure":
            governing = max(CRITERIA, key=lambda c: float(self.exposures[c][i]))
        else:
            governing = criterion
        mode_key = f"{governing}_mode"
        mode = str(self.exposures[mode_key][i]) if mode_key in self.exposures else ""
        c = self.check
        wall = None if c.wall[i] < 0 else int(c.wall[i])
        element = None if c.element[i] < 0 else int(c.element[i])
        return CriticalPoint(float(f[i]), governing, mode, i, int(c.ply[i]), wall, element, c.names[i],
                             (float(c.position[i, 0]), float(c.position[i, 1])), float(c.n[i]),
                             self.stress[i].copy())

    def by_wall(self, criterion: str = "exposure") -> Dict[int, float]:
        """Largest exposure on every wall (thin-walled)."""
        f = self.exposure(criterion)
        return {int(w): float(f[self.check.wall == w].max()) for w in np.unique(self.check.wall) if w >= 0}

    def by_name(self, criterion: str = "exposure") -> Dict[str, float]:
        """Largest exposure on every named part (wall names such as ``spar_cap_ss``)."""
        f = self.exposure(criterion)
        names = np.asarray(self.check.names)
        return {str(k): float(f[names == k].max()) for k in dict.fromkeys(self.check.names)}


@dataclass(frozen=True)
class CriticalDerivative:
    """The most exposed point of a section for one criterion (or the envelope of the
    gradient criteria) and the exposure's derivative there for one layup parameter.

    ``near_tie`` warns that the maximum is about to move, so ``d_exposure`` is one-sided:
    another point is within ``gap_point`` (relative) of it, or another criterion within
    ``gap_criterion``, or the criterion's own mode within ``gap_mode`` (maximum stress: its
    governing component; Hashin: its mode or a stress sign; Puck: its mode or fracture plane), each below the tolerance the derivative was taken with. Away
    from a tie the derivative is exact.
    """

    exposure: float
    d_exposure: float
    criterion: str
    index: int
    near_tie: bool
    gap_point: float
    gap_criterion: float
    gap_mode: float

    @property
    def d_margin(self) -> float:
        """Derivative of the margin ``1 / f - 1``."""
        return -self.d_exposure / self.exposure ** 2 if self.exposure > 0 else 0.0


def _relative_gap(f: np.ndarray, i: int) -> float:
    """``(f_i - max of the others) / f_i``: how far point ``i`` leads (inf alone or at zero)."""
    if f.size < 2 or f[i] <= 0:
        return float("inf")
    rest = np.delete(f, i)
    return float((f[i] - rest.max()) / f[i])


@dataclass(frozen=True)
class SectionStrengthDerivative:
    """Exposures of a section under one set of forces and their derivative for one ply
    angle (per degree) or thickness (per metre), the forces held fixed.

    Attributes
    ----------
    parameter : LayupParameter
    stress, d_stress : ndarray (m, 6)
        Ply-axis stresses at the sampling points and their derivative.
    exposures, d_exposures : dict of ndarray (m,)
        Per criterion used (from ``ply_failure.GRADIENT_CRITERIA``).
    gradients : dict of ndarray (m, 6)
        ``d f / d stress`` per criterion (1/Pa), for reuse with other ``d stress``.
    mode_gaps : dict of ndarray (m,)
        Relative gap to the nearest mode switch, where the criterion has modes (maximum
        stress, Hashin, Puck).
    """

    check: "SectionStrength"
    parameter: Any
    forces: Array
    stress: Array
    d_stress: Array
    exposures: Dict[str, Array]
    d_exposures: Dict[str, Array]
    gradients: Dict[str, Array]
    mode_gaps: Dict[str, Array]
    tol: float

    def critical(self, criterion: str = "exposure", where: Optional[np.ndarray] = None) -> CriticalDerivative:
        """The most exposed point and its exposure derivative: one criterion, or ``"exposure"``
        for the largest of the criteria used."""
        crits = list(self.exposures) if criterion == "exposure" else [criterion]
        F = np.stack([self.exposures[c] for c in crits])
        sel = np.ones(F.shape[1], dtype=bool) if where is None else np.asarray(where, dtype=bool)
        env = np.where(sel, F.max(axis=0), -np.inf)
        i = int(np.argmax(env))
        k = int(np.argmax(F[:, i]))
        c = crits[k]
        f = float(F[k, i])
        g_point = _relative_gap(env[sel], int(np.flatnonzero(sel).tolist().index(i)))
        g_crit = _relative_gap(F[:, i], k)
        g_mode = float(self.mode_gaps[c][i]) if c in self.mode_gaps else float("inf")
        tie = min(g_point, g_crit, g_mode) < self.tol
        return CriticalDerivative(f, float(self.d_exposures[c][i]), c, i, bool(tie), g_point, g_crit, g_mode)


def _strength_lookup(spec: StrengthSpec, default: Callable[[object], Optional[Strength]]):
    if spec is None:
        return default
    if is_strength(spec):
        return lambda key: spec
    if isinstance(spec, Mapping):
        return lambda key: spec.get(key)
    if callable(spec):
        return spec
    raise TypeError("strengths must be a StrengthProperties3D, a mapping, a callable or None")


def _strength_of_card(material) -> Optional[Strength]:
    """The laminate-constitutive-model material card's ``StrengthProperties3D``, if any."""
    return getattr(material, "strength", None)


def _is_section_load(load) -> bool:
    from anisotropic_section_model.solid import SectionLoad

    return isinstance(load, SectionLoad)


def _ply_rows(st) -> Array:
    """A wall point's ply stresses (points through the wall, 6), in the checks' order."""
    return np.array([[p.stress_ply[0], p.stress_ply[1], p.sigma_nn, p.tau_23, p.tau_13, p.stress_ply[2]]
                     for p in st.plies])


def _pressure_response(load):
    """The engine response of a pressure on thin walls (``ThinWalledSection.pressure`` or the analysis' own), or
    ``None`` for another load."""
    from anisotropic_section_model.thin_walled import BeamPressure, PressureResponse

    load = load.response if isinstance(load, BeamPressure) else load
    return load if isinstance(load, PressureResponse) else None


def _hygro_response(analysis, load, convert: Optional[Callable[[Any], Any]] = None):
    """The engine response of a thermal load: given (``HygrothermalBeamLoad`` or the
    analysis' own response) or solved here."""
    resp = getattr(load, "response", None)
    if resp is not None and hasattr(load, "free_strains"):
        load = resp
    if hasattr(load, "free_strains") and hasattr(load, "analysis"):
        if load.analysis is not analysis:
            raise ValueError("a superposed thermal load is the response of another section analysis")
        return load
    return analysis.hygrothermal(convert(load) if convert is not None else load)


def _check_load_names(loads: Mapping[str, Any]) -> None:
    if len({str(k) for k in loads}) != len(loads):
        raise ValueError("superposed load names must be distinct as strings")


def _thin_responses(section, analysis, loads: Optional[Mapping[str, Any]]) -> Dict[str, Any]:
    """Each named thermal or pressure load's engine response on a thin-walled analysis."""
    if not loads:
        return {}
    _check_load_names(loads)
    convert = None
    if hasattr(section, "analysis"):
        from anisotropic_section_model.thin_walled.hygrothermal import load_to_engine

        names: Dict[str, List[int]] = {}
        for k, w in enumerate(section.walls):
            if w.name:
                names.setdefault(w.name, []).append(k)
        convert = lambda load: load_to_engine(load, names)  # noqa: E731
    out = {}
    for key, load in loads.items():
        if _is_section_load(load):
            raise NotImplementedError(f"load {key!r}: distributed loads need a section meshed in 2D "
                                      "(SectionStrength.from_solid); thin walls take a pressure only "
                                      "(ThinWalledSection.pressure)")
        pressure = _pressure_response(load)
        if pressure is not None:
            if pressure.analysis is not analysis:
                raise ValueError(f"load {key!r} is the response of another section analysis")
            out[str(key)] = pressure
            continue
        out[str(key)] = _hygro_response(analysis, load, convert)
    return out


def _solid_superposed(out: "SectionStrength", analysis, keep: Sequence[int], loads: Optional[Mapping[str, Any]],
                      mode_basis: Any) -> None:
    """Fill the superposed-load and mode-basis blocks of a solid check (``from_solid``)."""
    pts = analysis._points
    if loads:
        _check_load_names(loads)
        section_loads = None
        for key, load in loads.items():
            key = str(key)
            if _is_section_load(load):
                if section_loads is None:
                    from anisotropic_section_model.solid import SectionLoads

                    section_loads = SectionLoads(analysis)
                stresses = section_loads.response(load).stresses
                out._load_influence[key] = np.array([analysis._to_ply(pts[r], stresses[r][3])
                                                     for r in keep])
                out._load_kind[key] = "distributed"
                out._load_of[key] = load
                continue
            resp = _hygro_response(analysis, load)
            states = analysis.point_stresses(hygrothermal=resp)
            out._load_influence[key] = np.array([states[r].stress_material for r in keep])
            out._load_kind[key] = "hygrothermal"
            out._load_of[key] = resp.load
            eps_T = resp.free_strain_points
            out._eigenstress[key] = np.array([analysis._to_ply(pts[r], -pts[r].C @ eps_T[r])
                                              for r in keep])
    if mode_basis is not None:
        Phi = getattr(mode_basis, "fields", None)
        if Phi is None:
            raise ValueError("mode_basis carries no nodal fields: build it with solid_mode_basis or "
                             "SectionAnalysis.from_solid(mode_basis=)")
        Phi = np.asarray(Phi, dtype=np.float64)
        if Phi.shape[0] != analysis.n_full:
            raise ValueError(f"mode_basis fields have {Phi.shape[0]} rows; the analysis has {analysis.n_full} "
                             "nodal values: it is the basis of another section")
        Phi_x = getattr(mode_basis, "fields_rate", None)
        blocks = []
        for r in keep:
            p = pts[r]
            Pp = Phi[p.dofs]
            on_q = p.B @ Pp
            if Phi_x is not None:                                # fields rebuilt along a taper
                on_q = on_q + p.Nx @ Phi_x[p.dofs]
            sig = p.C @ np.hstack([p.Nx @ Pp, on_q])             # (6, 2n) section axes
            blocks.append(analysis._to_ply(p, sig))
        out._mode_influence = np.array(blocks)


class SectionStrength:
    """Ply stresses and failure exposures of one section (build with ``from_thin_walled``
    or ``from_solid``; then ``evaluate`` a load case). The attributes hold one entry per
    sampling point.

    Attributes
    ----------
    wall, element : ndarray of int
        Wall index (thin-walled) or mesh element (solid); -1 where not applicable.
    ply : ndarray of int
        Ply index from the bottom of its laminate (-1 for an untagged solid element).
    position : ndarray (m, 2)
        ``(X, Y)`` in B (given to the constructor as the analyses' engine ``(y, z)``).
    n : ndarray
        Height through the wall from its reference line (thin-walled; 0 for solid).
    names : list of str
        Wall names (thin-walled) or ``"material <id>"`` (solid).
    """

    def __init__(self, influence: Array, strengths: Sequence[Strength], wall, element, ply, position, n, names,
                 kind: str, tsai_wu_interaction: Union[str, float, None] = None,
                 puck: Optional[PuckParameters] = None):
        # (m, 6 stresses, 6 analysis (engine) forces); ``influence`` hands it out on B forces
        self._influence = np.asarray(influence, dtype=np.float64)
        self.wall = np.asarray(wall, dtype=np.int64)
        self.element = np.asarray(element, dtype=np.int64)
        self.ply = np.asarray(ply, dtype=np.int64)
        self.position = np.asarray(position, dtype=np.float64).reshape(-1, 2)[:, ::-1].copy()
        self.n = np.asarray(n, dtype=np.float64)
        self.names = list(names)
        self.kind = kind
        #: (analysis, sampling plan, points_per_ply) of a thin-walled check, for layup derivatives
        self._recovery: Optional[Tuple[Any, list, int]] = None
        self._tapered = False
        #: (analysis, kept quadrature points) of a solid check, for layup derivatives
        self._solid: Optional[Tuple[Any, np.ndarray]] = None
        #: superposed loads: name -> (m, 6) stresses at zero section force, and their kind
        self._load_influence: Dict[str, Array] = {}
        self._load_kind: Dict[str, str] = {}
        #: name -> (m, 6) eigenstress -C eps_T of a thermal load, for mode-basis states
        self._eigenstress: Dict[str, Array] = {}
        #: name -> the load of a superposed thermal load of a solid check, for its layup derivative
        self._load_of: Dict[str, Any] = {}
        #: (m, 6, 2n) ply stresses per mode-basis amplitude [q'; q], or None
        self._mode_influence: Optional[Array] = None
        self._strengths = list(strengths)
        #: the criteria parameters for laminate-constitutive-model strengths
        self._criterion_parameters: Dict[str, Any] = {"tsai_wu_interaction": tsai_wu_interaction, "puck": puck}
        # group the points by strength so each criterion runs once per material
        groups: Dict[int, List[int]] = {}
        uniq: List[Strength] = []
        for i, st in enumerate(self._strengths):
            for k, u in enumerate(uniq):
                if u is st or u == st:
                    break
            else:
                k = len(uniq)
                uniq.append(st)
            groups.setdefault(k, []).append(i)
        self._groups = [(uniq[k], np.asarray(idx, dtype=np.int64)) for k, idx in groups.items()]

    @property
    def influence(self) -> Array:
        """Ply stresses per unit section force, shape ``(m, 6, 6)``.

        ``stress = influence @ F``, with ``F`` the B forces ``[F_X, F_Y, N, M_X, M_Y, M_Z]``
        about the section origin."""
        from anisotropic_section_model import axes

        return self._influence @ axes._engine_to_b_matrix(6).T

    @property
    def n_points(self) -> int:
        return self._influence.shape[0]

    @property
    def load_names(self) -> Tuple[str, ...]:
        """Names of the superposed loads (``loads`` at build time)."""
        return tuple(self._load_influence)

    @property
    def load_influence(self) -> Dict[str, Array]:
        """Ply stresses (m, 6) of each superposed load at unit amplitude and zero section force."""
        return {k: v.copy() for k, v in self._load_influence.items()}

    @property
    def load_kinds(self) -> Dict[str, str]:
        """``"hygrothermal"``, ``"pressure"`` or ``"distributed"`` per superposed load."""
        return dict(self._load_kind)

    @property
    def eigenstress(self) -> Dict[str, Array]:
        """``-C eps_T`` (m, 6, ply axes) of each thermal load, for mode-basis states (2D sections)."""
        return {k: v.copy() for k, v in self._eigenstress.items()}

    @property
    def mode_influence(self) -> Optional[Array]:
        """Ply stresses per mode-basis amplitude, (m, 6, 2n) on ``[q'; q]``, or ``None``."""
        return None if self._mode_influence is None else self._mode_influence.copy()

    # ------------------------------------------------------------------ builders
    @classmethod
    def from_thin_walled(cls, section, strengths: StrengthSpec = None, points_per_wall: int = 5,
                         points_per_ply: int = 3, walls: Optional[Sequence[int]] = None,
                         laminates: Optional[Mapping[int, object]] = None, *,
                         tsai_wu_interaction: Union[str, float, None] = None,
                         puck: Optional[PuckParameters] = None,
                         loads: Optional[Mapping[str, Any]] = None,
                         slopes: Optional[Mapping[int, Sequence[float]]] = None,
                         ply_slopes: Optional[Mapping[int, Sequence[float]]] = None) -> "SectionStrength":
        """Sampling points over the walls of a thin-walled section.

        Parameters
        ----------
        section : ThinWalledSection or thin_walled.ThinWalledSectionAnalysis
            A ``ThinWalledSection`` (its coupled ``analysis`` is used; wall ``k`` is wall
            index ``k`` and keeps its name) or a section analysis.
        strengths : laminate_constitutive_model.StrengthProperties3D, mapping, callable or None
            The strength of each ply (laminate-constitutive-model's ``StrengthProperties3D``,
            or its ``MaterialStrength`` with criterion parameters of its own). ``None`` takes it from the laminate-constitutive-model
            ply material's ``strength`` (``ThinWalledSection`` walls are LCM laminates). A
            mapping or callable is keyed by the ply's material: the LCM material card.
            Plies with no strength are left out.
        points_per_wall : int
            Points along each wall, both ends included.
        points_per_ply : int
            Heights through each ply, bottom and top included.
        walls : sequence of int, optional
            Only these walls.
        laminates : optional
            Deprecated: it never had an effect, and warns. The laminates are the section's own.
        tsai_wu_interaction, puck : optional
            The Tsai-Wu interaction and Puck's ``PuckParameters`` for the
            laminate-constitutive-model strengths (LCM's defaults if not given); a
            ``MaterialStrength`` keeps its own.
        loads : dict, optional
            Thermal, moisture or residual loads to superpose, by name (module docstring):
            a ``HygrothermalBeamLoad`` (``ThinWalledSection.hygrothermal``), a
            ``HygrothermalSectionResponse`` of the analysis, or any load the section's
            ``hygrothermal`` takes (in B for a ``ThinWalledSection``, in the engine's axes
            for an analysis), or a fluid pressure on the walls (what ``ThinWalledSection.pressure`` or the
            analysis' ``pressure`` returns). Other distributed loads need a 2D section (``from_solid``).
        slopes : dict, optional
            On a tapered beam, how far each section point moves sideways per metre along the beam:
            ``{point: (dX/dZ, dY/dZ)}`` for a ``ThinWalledSection`` (its ``slopes_to``),
            ``{point id: (dy/dx, dz/dx)}`` for an analysis (``thin_walled.wall_slopes``). The section forces'
            stresses are then those of the tapered walls (``thin_walled.TaperedWalls``, R9 section 3.10), with ply
            angles from the points' own lines. Layup derivatives are not available with it.
        ply_slopes : dict, optional
            With ``slopes``, where laminates get thinner or thicker along the beam: ``{wall: slopes of its ply surfaces}``
            (``thin_walled.ply_slopes``). ``ThinWalledSection.taper_to`` gives both:
            ``from_thin_walled(section, **inboard.taper_to(outboard, distance))``. A cap that thins sheds its axial force
            into the shear flows beside it, which ``slopes`` alone leave out.
        """
        from anisotropic_section_model.thin_walled import TaperedWalls, wall_point_stress
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        if laminates is not None:
            warnings.warn("SectionStrength.from_thin_walled(laminates=) has no effect and will be removed: the check takes the "
                          "section's own laminates. Build the section with the laminates to check", DeprecationWarning, stacklevel=2)
        analysis = getattr(section, "analysis", section)
        cards: Dict[int, Sequence] = {}
        names: Dict[int, str] = {}
        if hasattr(section, "analysis"):
            for k, w in enumerate(section.walls):
                cards[k] = [p.material for p in w.laminate.plies]
                names[k] = w.name
        tapered = None
        if slopes is not None:
            if hasattr(section, "analysis"):          # B's (X, Y) are the engine's (z, y)
                slopes = {p: (v[1], v[0]) for p, v in slopes.items()}
            tapered = TaperedWalls(analysis, slopes, ply_slopes)
        elif ply_slopes is not None:
            raise ValueError("ply_slopes need slopes, the section points' own (zero where they do not move)")
        responses = _thin_responses(section, analysis, loads)
        load_rows: Dict[str, List[Array]] = {k: [] for k in responses}
        lookup = _strength_lookup(strengths, _strength_of_card)
        geometry = analysis.section
        wall_ids = [w.wall_id for w in geometry.walls] if walls is None else list(walls)
        npw = max(int(points_per_wall), 1)
        # each point's strains under all six unit forces at once, kept for the points the stresses share
        kept: Dict[Tuple[int, float], Tuple[Array, Array]] = {}

        def unit_field(wid: int, i: int):
            def field(ss: float) -> Tuple[Array, Array]:
                key = (wid, float(ss))
                if key not in kept:
                    analysis._require_straight("a strength check")
                    e = analysis._law_strains(analysis.point_at(wid, ss), np.eye(6))
                    kept[key] = (e, e @ T_RATE)
                return kept[key][0][:, i], kept[key][1][:, i]

            return field

        rows: List[Array] = []
        plan: List[Tuple[int, float, Tuple[float, float], List[int]]] = []
        meta: Dict[str, list] = {"wall": [], "ply": [], "position": [], "n": [], "names": [], "strength": []}
        for wid in wall_ids:
            w = geometry.wall(wid)
            lam = analysis.laminates[w.laminate_id]
            ends = analysis.element_ends(wid)
            ply_strength = []
            for k, ply in enumerate(lam.plies):
                key = cards[wid][k] if wid in cards else ply.material
                ply_strength.append(lookup(key))
            if all(st is None for st in ply_strength):
                continue
            span = analysis.wall_span(wid)
            s_values = [0.5 * sum(span)] if npw == 1 else np.linspace(span[0], span[1], npw)
            sloping = None if tapered is None else tapered.ply_slopes_at(wid)
            for s in s_values:
                j = int(np.clip(np.searchsorted(ends, s, side="right") - 1, 0, len(ends) - 2))
                span = (float(ends[j]), float(ends[j + 1]))
                pos = analysis.point_at(wid, float(s)).position
                cols = []
                for i in range(6):
                    field = unit_field(wid, i) if tapered is None else tapered.unit_field(wid, i)
                    st = wall_point_stress(lam, field, wid, float(s), pos, span, analysis.hoop, points_per_ply,
                                           ply_slopes=sloping)
                    cols.append(np.array([[p.stress_ply[0], p.stress_ply[1], p.sigma_nn, p.tau_23, p.tau_13,
                                           p.stress_ply[2]] for p in st.plies]))
                    plies = st.plies
                block = np.stack(cols, axis=-1)  # (points through the wall, 6, 6)
                load_blocks = {}
                for key, resp in responses.items():
                    a, _ = geometry.endpoints(w)
                    t = geometry.tangent(w)
                    if hasattr(resp, "pressure_at"):
                        pressed, on = resp._field_about(wid, float(s))
                        st = wall_point_stress(lam, pressed, wid, float(s), pos, on, analysis.hoop, points_per_ply,
                                               faces=resp.faces_at(wid, float(s)))
                        load_blocks[key] = _ply_rows(st)
                        continue

                    def load_field(ss, resp=resp):
                        e = resp.law_strains_at(wid, ss)
                        return e, np.zeros_like(e)

                    def state(si, resp=resp, a=a, t=t):
                        return resp.state_at(wid, a + si * t)

                    st = wall_point_stress(lam, load_field, wid, float(s), pos, span, analysis.hoop, points_per_ply,
                                           state)
                    load_blocks[key] = np.array([[p.stress_ply[0], p.stress_ply[1], p.sigma_nn, p.tau_23, p.tau_13,
                                                  p.stress_ply[2]] for p in st.plies])
                kept_rows: List[int] = []
                for r, p in enumerate(plies):
                    if ply_strength[p.ply] is None:
                        continue
                    kept_rows.append(r)
                    rows.append(block[r])
                    for key, lb in load_blocks.items():
                        load_rows[key].append(lb[r])
                    meta["wall"].append(wid)
                    meta["ply"].append(p.ply)
                    meta["position"].append(pos)
                    meta["n"].append(p.n)
                    meta["names"].append(names.get(wid, f"wall {wid}"))
                    meta["strength"].append(ply_strength[p.ply])
                plan.append((wid, float(s), span, kept_rows))
        if not rows:
            raise ValueError("no ply of the section has a strength")
        m = len(rows)
        out = cls(np.array(rows), meta["strength"], meta["wall"], -np.ones(m, dtype=np.int64), meta["ply"],
                  np.array(meta["position"]), meta["n"], meta["names"], "thin_walled", tsai_wu_interaction, puck)
        out._recovery = (analysis, plan, int(points_per_ply))
        out._tapered = tapered is not None
        for key, lr in load_rows.items():
            out._load_influence[key] = np.array(lr, dtype=np.float64)
            out._load_kind[key] = "pressure" if hasattr(responses[key], "pressure_at") else "hygrothermal"
            out._load_of[key] = responses[key]
        return out

    @classmethod
    def from_solid(cls, analysis, strengths: StrengthSpec, *, tsai_wu_interaction: Union[str, float, None] = None,
                   puck: Optional[PuckParameters] = None, loads: Optional[Mapping[str, Any]] = None,
                   mode_basis: Any = None) -> "SectionStrength":
        """Sampling points at the quadrature points of a ``solid.SolidSectionAnalysis``.

        ``strengths`` is one of:

        - a ``StrengthProperties3D`` or ``MaterialStrength`` (laminate-constitutive-model's) for
          every element;
        - a mapping from the mesh material id to a strength, or, on a mesh whose
          elements are tagged with their ply (``SectionMesh.from_thin_walled``), from
          ``(laminate_id, ply)`` (``ply_strengths`` builds it for a ``ThinWalledSection``);
          elements it does not cover, such as a core, are left out;
        - a callable ``(element) -> strength or None``.

        ``tsai_wu_interaction`` and ``puck`` are as in ``from_thin_walled``. The analysis'
        section ``(y, z)`` are ``(x, y)`` here.

        ``loads`` (name -> load) superposes loads (module docstring): a thermal, moisture or
        residual load (a ``HygrothermalBeamLoad`` from ``SolidSection.hygrothermal``, a
        ``SolidHygrothermalResponse`` of this analysis, or anything
        ``SolidSectionAnalysis.hygrothermal`` takes, in its axes), or a distributed load
        (``solid.SectionLoad``, in the mesh's axes). ``mode_basis`` (a ``solid.ModeBasis``
        of this analysis, with its ``fields``) adds ``mode_influence`` for mode-basis states.
        """
        mesh = analysis.mesh
        tags = mesh.plies

        def key_of(e):
            return tags[e] if tags is not None and tags[e] is not None else None

        if is_strength(strengths):
            per_element = lambda e: strengths  # noqa: E731
        elif isinstance(strengths, Mapping):
            def per_element(e):
                tag = key_of(e)
                if tag is not None and tag in strengths:
                    return strengths[tag]
                return strengths.get(mesh.material_ids[e])
        elif callable(strengths):
            per_element = strengths
        else:
            raise TypeError("strengths must be a StrengthProperties3D, a mapping or a callable")
        cols = []
        for i in range(6):
            f = np.zeros(6)
            f[i] = 1.0
            pts = analysis.point_stresses(forces=f)
            cols.append(np.array([p.stress_material for p in pts]))
        block = np.stack(cols, axis=-1)
        keep, st_list, elem, ply, pos, names = [], [], [], [], [], []
        for r, p in enumerate(pts):
            st = per_element(p.element)
            if st is None:
                continue
            tag = key_of(p.element)
            keep.append(r)
            st_list.append(st)
            elem.append(p.element)
            ply.append(-1 if tag is None else tag[1])
            pos.append((p.y, p.z))
            names.append(f"laminate {tag[0]}" if tag is not None else f"material {mesh.material_ids[p.element]}")
        if not keep:
            raise ValueError("no element of the mesh has a strength")
        m = len(keep)
        out = cls(block[keep], st_list, -np.ones(m, dtype=np.int64), elem, ply, pos, np.zeros(m), names, "solid", tsai_wu_interaction,
                  puck)
        out._solid = (analysis, np.asarray(keep, dtype=np.int64))
        _solid_superposed(out, analysis, keep, loads, mode_basis)
        return out

    @staticmethod
    def ply_strengths(section) -> Dict[Tuple[int, int], Strength]:
        """``{(laminate_id, ply): StrengthProperties3D}`` of a ``ThinWalledSection``'s coupled analysis,
        from the strengths of its laminate-constitutive-model plies: the keys of the ply tags
        of ``SectionMesh.from_thin_walled(section.analysis.section, section.analysis.laminates)``."""
        geometry = section.analysis.section
        out: Dict[Tuple[int, int], Strength] = {}
        for k, w in enumerate(section.walls):
            lid = geometry.wall(k).laminate_id
            for j, p in enumerate(w.laminate.plies):
                st = _strength_of_card(p.material)
                if st is not None:
                    out[(lid, j)] = st
        return out

    # ------------------------------------------------------------------ layup derivatives
    def influence_derivative(self, param) -> Array:
        """Exact derivative of ``influence`` (m, 6, 6, on B forces about the origin) for one ply
        angle (per degree) or thickness (per metre), ``thin_walled.layup_sensitivity.LayupParameter``.

        The section forces are held fixed: ``d stress = influence_derivative(p) @ F``. A
        thickness keeps every sampling point at its fraction through its ply, so the point
        moves with the ply (``n`` changes; ``position`` does not, the mid-lines being held).
        The parameter's ``fixed_surface`` says which surface of the laminate stays in place.
        On a solid check (``from_solid``) each quadrature point moves with its element
        (``solid.layup_sensitivity.point_stress_derivative``); a thickness needs the mesh's
        node velocities, as ``solid_section_derivative`` does.
        """
        from anisotropic_section_model import axes

        return self._engine_influence_derivative(param) @ axes._engine_to_b_matrix(6).T

    def _engine_influence_derivative(self, param) -> Array:
        if self._solid is not None:
            from anisotropic_section_model.solid import point_stress_derivative

            an_s, keep = self._solid
            return point_stress_derivative(an_s, param)[keep]
        if self._tapered:
            raise NotImplementedError("the layup derivative of a check with slopes is not available")
        if self._recovery is None:
            raise NotImplementedError("influence_derivative needs a check built by from_thin_walled or from_solid")
        from anisotropic_section_model.thin_walled.layup_sensitivity import _engine_section_derivative
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE
        from anisotropic_section_model.thin_walled import wall_point_stress_derivative

        an, plan, ppp = self._recovery
        faces = getattr(an, "junctions", "points") != "points"
        d = _engine_section_derivative(an, param, ends=not faces)     # the ends' share: _ends_share
        nd = an.n_law_dof
        if d.warping_fields is None or d.beam_strains is None:  # a laminate the section does not use
            dW0 = dW1 = np.zeros((nd, 6))
            dP0 = dP1 = np.zeros((6, 6))
        else:
            dW0, dW1 = d.warping_fields
            dP0, dP1 = d.beam_strains
        geometry = an.section
        out = np.empty_like(self._influence)
        row = 0
        for wid, s, span, kept_rows in plan:
            w = geometry.wall(wid)
            lam = an.laminates[w.laminate_id]
            own = w.laminate_id == param.laminate_id
            cols = []
            for i in range(6):
                f = np.zeros(6)
                f[i] = 1.0
                fx = T_RATE @ f
                field = (lambda ss, f=f, fx=fx: (an.law_strains_at(wid, ss, f), an.law_strains_at(wid, ss, fx)))

                def dfield(ss, f=f, fx=fx):
                    D = an.point_at(wid, ss).law.strains(dP0, dP1, dW0, dW1)
                    return D @ f, D @ fx

                _, ds, _, _ = wall_point_stress_derivative(lam, field, dfield, s, span, an.hoop, ppp,
                                                           ply=param.ply if own else None,
                                                           kind=param.kind if own else None,
                                                           fixed_surface=param.fixed_surface if own else "mid-plane")
                cols.append(ds)
            block = np.stack(cols, axis=-1)
            for r in kept_rows:
                out[row] = block[r]
                row += 1
        return out + self._ends_share(param) if faces and d.warping_fields is not None else out

    def _ends_share(self, param, key: Optional[str] = None) -> Array:
        """The share of a layup derivative that comes from the faces the walls end at
        (``junctions="faces"``, R8 section 3.20): the difference of the stresses of the section
        with its laws held and its ends moved (``layup_sensitivity._moved_ends``). Each sampling
        point keeps its fraction of its wall's own span, as it keeps its fraction through its
        ply, so a point at a wall's end stays at the end. Under the section forces, or under
        the superposed load ``key``."""
        from anisotropic_section_model.thin_walled.layup_sensitivity import _moved_ends, _rate
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE
        from anisotropic_section_model.thin_walled import wall_point_stress

        assert self._recovery is not None
        an, plan, ppp = self._recovery
        geometry = an.section

        def stresses(c) -> Array:
            resp = None if key is None else c.hygrothermal(self._load_of[key].load)
            rows: List[Array] = []
            for wid, s, _, kept_rows in plan:
                w = geometry.wall(wid)
                lam = an.laminates[w.laminate_id]
                s0, s1 = an.wall_span(wid)
                c0, c1 = c.wall_span(wid)
                sc = c0 + (s - s0) / (s1 - s0) * (c1 - c0)
                ends = c.element_ends(wid)
                j = int(np.clip(np.searchsorted(ends, sc, side="right") - 1, 0, len(ends) - 2))
                span = (float(ends[j]), float(ends[j + 1]))
                pos = c.point_at(wid, float(sc)).position
                if resp is None:
                    cols = []
                    for i in range(6):
                        f = np.zeros(6)
                        f[i] = 1.0
                        fx = T_RATE @ f
                        field = (lambda ss, f=f, fx=fx: (c.law_strains_at(wid, ss, f), c.law_strains_at(wid, ss, fx)))
                        st = wall_point_stress(lam, field, wid, float(sc), pos, span, c.hoop, ppp)
                        cols.append(_ply_rows(st))
                    block = np.stack(cols, axis=-1)
                else:
                    a, _ = geometry.endpoints(w)
                    t = geometry.tangent(w)

                    def load_field(ss):
                        e = resp.law_strains_at(wid, ss)
                        return e, np.zeros_like(e)

                    st = wall_point_stress(lam, load_field, wid, float(sc), pos, span, c.hoop, ppp,
                                           lambda si: resp.state_at(wid, a + si * t))
                    block = _ply_rows(st)
                rows.extend(block[r] for r in kept_rows)
            return np.array(rows)

        return _rate(_moved_ends(an, param), stresses)

    def load_influence_derivative(self, param, names: Optional[Sequence[str]] = None) -> Dict[str, Array]:
        """Exact derivative of ``load_influence`` (name -> (m, 6)) for one layup parameter, the
        loads held: the thermal, moisture or residual loads of a solid check
        (``solid.hygrothermal_derivative``, R8 section 3.11) and its distributed loads, their
        nodal forces held (``solid.section_loads_derivative``, R8 section 3.14), on every
        geometry, and a thin-walled check's thermal loads (``thin_walled.hygrothermal_derivative``
        and ``wall_point_stress_derivative(state_field=)``, R8 section 3.18) on a straight
        section. ``names`` picks the loads (default all)."""
        out: Dict[str, Array] = {}
        for key in (self._load_influence if names is None else [str(k) for k in names]):
            if key not in self._load_influence:
                raise KeyError(f"no superposed load named {key!r}; built with {list(self._load_influence)}")
            if self._load_kind[key] == "pressure":
                raise NotImplementedError(f"load {key!r}: the layup derivative of a pressure on thin walls is not "
                                          "built; mesh the section in 2D (SectionStrength.from_solid)")
            if self._solid is None:
                out[key] = self._thin_load_influence_derivative(key, param)
                continue
            an_s, keep = self._solid
            if self._load_kind[key] == "distributed":
                from anisotropic_section_model.solid import section_load_derivative

                out[key] = section_load_derivative(an_s, self._load_of[key], param).stresses_material[keep]
                continue
            from anisotropic_section_model.solid import hygrothermal_derivative

            out[key] = hygrothermal_derivative(an_s, self._load_of[key], param).stresses_material[keep]
        return out

    def _thin_load_influence_derivative(self, key: str, param) -> Array:
        """``d load_influence[key]`` of a thin-walled check: the free beam's strains move by
        ``hygrothermal_derivative`` (the section's tangent solve), the wall's free resultants and
        free strains with the ply (``wall_point_stress_derivative(state_field=)``)."""
        from anisotropic_section_model.thin_walled import hygrothermal_derivative
        from anisotropic_section_model.thin_walled import wall_point_stress_derivative

        assert self._recovery is not None
        an, plan, ppp = self._recovery
        resp = self._load_of[key]
        faces = getattr(an, "junctions", "points") != "points"
        used = any(w.laminate_id == param.laminate_id for w in an.section.walls)
        dr = hygrothermal_derivative(an, resp.load, param, ends=not faces)
        geometry = an.section
        out = np.empty_like(self._load_influence[key])
        row = 0
        for wid, s, span, kept_rows in plan:
            w = geometry.wall(wid)
            lam = an.laminates[w.laminate_id]
            own = w.laminate_id == param.laminate_id
            a, _ = geometry.endpoints(w)
            t = geometry.tangent(w)

            def field(ss, wid=wid):
                e = resp.law_strains_at(wid, ss)
                return e, np.zeros_like(e)

            def dfield(ss, wid=wid):
                g = an.point_at(wid, ss).law
                e = g.Z @ dr.free_strains + g.warping_strains(dr.warping[g.dofs])
                return e, np.zeros_like(e)

            def state(si, wid=wid, a=a, t=t):
                return resp.state_at(wid, a + si * t)

            _, ds, _, _ = wall_point_stress_derivative(lam, field, dfield, s, span, an.hoop, ppp,
                                                       ply=param.ply if own else None,
                                                       kind=param.kind if own else None, state_field=state,
                                                       fixed_surface=param.fixed_surface if own else "mid-plane")
            for r in kept_rows:
                out[row] = ds[r]
                row += 1
        return out + self._ends_share(param, key) if faces and used else out

    def stress_derivative(self, param, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                          order: str = "beam", *, loads: Optional[Mapping[str, float]] = None) -> Array:
        """Derivative of ``stresses(forces, loads=loads)`` (m, 6) for one layup parameter, the
        forces and the load amplitudes held fixed."""
        f = self._analysis_forces(forces, reference, order)
        return self._engine_influence_derivative(param) @ f + self._load_stress_derivative(param, loads)

    def _load_stress_derivative(self, param, loads: Optional[Mapping[str, float]]):
        """``sum_k a_k d load_influence[k]`` (m, 6), or 0 without loads."""
        amps = {} if loads is None else {str(k): float(v) for k, v in dict(loads).items()}
        amps = {k: a for k, a in amps.items() if a != 0.0}
        if not amps:
            return 0.0
        d = self.load_influence_derivative(param, list(amps))
        return sum(a * d[k] for k, a in amps.items())

    def gradients(self, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                  order: str = "beam", criteria: Sequence[str] = DEFAULT_GRADIENT_CRITERIA, *,
                  loads: Optional[Mapping[str, float]] = None, modes: Optional[npt.ArrayLike] = None
                  ) -> Tuple[Array, Dict[str, Array], Dict[str, Array], Dict[str, Array]]:
        """Stresses (m, 6), and per criterion (from ``GRADIENT_CRITERIA``) the exposures (m,), their
        stress gradients ``d f / d stress`` (m, 6, 1/Pa) and, where the criterion has modes, the
        relative gap to the runner-up mode (m,).

        With ``influence`` they give the exposures' gradient with respect to the section
        forces, ``d f_i / d F = influence[i].T @ gradient[i]``: what a beam solver needs for
        the force part of a layup derivative (``d F / d p``, its adjoint). With superposed
        ``loads`` and ``modes`` (as ``evaluate``) the stresses are the superposed ones, and
        ``d f_i / d a_k = load_influence[k][i] @ gradient[i]``,
        ``d f_i / d z = mode_influence[i].T @ gradient[i]``.
        """
        s = self._superposed(forces, reference, order, loads, modes)[1]
        return self._gradients_of(s, criteria)

    def _gradients_engine(self, f: Array, criteria: Sequence[str]):
        return self._gradients_of(self._influence @ f, criteria)

    def _gradients_of(self, s: Array, criteria: Sequence[str]):
        unknown = [c for c in criteria if c not in GRADIENT_CRITERIA]
        if unknown:
            raise ValueError(f"no exposure gradient for {unknown}; available: {list(GRADIENT_CRITERIA)}")
        m = self.n_points
        ex = {c: np.empty(m) for c in criteria}
        grad = {c: np.empty((m, 6)) for c in criteria}
        gaps: Dict[str, Array] = {}
        for st, idx in self._groups:
            out = exposure_gradients(s[idx], st, criteria, **self._criterion_parameters)
            for c in criteria:
                ex[c][idx] = out[c]
                grad[c][idx] = out[f"{c}_gradient"]
                gap = out.get(f"{c}_mode_gap")
                if gap is not None:
                    gaps.setdefault(c, np.full(m, np.inf))[idx] = gap
        return s, ex, grad, gaps

    def derivative(self, param, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                   order: str = "beam", criteria: Sequence[str] = DEFAULT_GRADIENT_CRITERIA,
                   tol: float = 1e-3, *, loads: Optional[Mapping[str, float]] = None) -> SectionStrengthDerivative:
        """Exposures under ``forces`` and their exact derivative for one layup parameter,
        the forces held fixed: ``d f = (d f / d stress) . (influence_derivative(param) f)``.

        ``criteria`` are from ``ply_failure.GRADIENT_CRITERIA``: maximum stress and Tsai-Wu
        by default, ``"hashin"`` and ``"puck"`` by name;
        ``tol`` sets when ``SectionStrengthDerivative.critical`` reports a near tie.
        ``loads`` superposes named thermal loads at their amplitudes, as ``evaluate`` does,
        and adds their stresses' derivative (``load_influence_derivative``).
        """
        return self.derivatives([param], forces, reference, order, criteria, tol, loads=loads)[0]

    def derivatives(self, params: Sequence[Any], forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                    order: str = "beam", criteria: Sequence[str] = DEFAULT_GRADIENT_CRITERIA,
                    tol: float = 1e-3, *, loads: Optional[Mapping[str, float]] = None
                    ) -> List[SectionStrengthDerivative]:
        """``derivative`` for several parameters: the stresses and the criterion gradients are
        evaluated once."""
        from anisotropic_section_model import axes

        f, s = self._superposed(forces, reference, order, loads, None)
        assert f is not None                    # forces, not a mode-basis state
        s, ex, grad, gaps = self._gradients_of(s, criteria)
        result = []
        for p in params:
            ds = self._engine_influence_derivative(p) @ f + self._load_stress_derivative(p, loads)
            dex = {c: np.einsum("ij,ij->i", grad[c], ds) for c in criteria}
            result.append(SectionStrengthDerivative(self, p, axes.from_engine(f), s, ds, ex, dex, grad, gaps,
                                                    float(tol)))
        return result

    # ------------------------------------------------------------------ evaluation
    def stresses(self, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                 order: str = "beam", *, loads: Optional[Mapping[str, float]] = None,
                 modes: Optional[npt.ArrayLike] = None) -> Array:
        """Ply-axis stresses (m, 6) at every sampling point for one load case (as ``evaluate``)."""
        return self._superposed(forces, reference, order, loads, modes)[1]

    def _superposed(self, forces, reference, order, loads, modes) -> Tuple[Optional[Array], Array]:
        """``(engine forces or None, stresses (m, 6))`` of one load case: the Saint-Venant
        block (or the mode-basis block) plus each named load's block times its amplitude."""
        loads = {} if loads is None else {str(k): float(v) for k, v in dict(loads).items()}
        unknown = [k for k in loads if k not in self._load_influence]
        if unknown:
            raise KeyError(f"no superposed load named {unknown}; built with {list(self._load_influence)}")
        if modes is not None:
            if forces is not None:
                raise ValueError("a mode-basis state carries the whole section state: give forces or modes, not both")
            if self._mode_influence is None:
                raise ValueError("no mode basis: build the check with from_solid(mode_basis=)")
            z = np.asarray(modes, dtype=np.float64).ravel()
            if z.size != self._mode_influence.shape[-1]:
                raise ValueError(f"modes must have {self._mode_influence.shape[-1]} amplitudes [q'; q], got {z.size}")
            s = self._mode_influence @ z
            for k, a in loads.items():
                if k not in self._eigenstress:
                    raise ValueError(f"load {k!r} is a distributed load: a mode-basis state holds it to the "
                                     "basis' extent already, so it is not superposed")
                s = s + a * self._eigenstress[k]
            return None, s
        f = self._analysis_forces(np.zeros(6) if forces is None else forces, reference, order)
        s = self._influence @ f
        for k, a in loads.items():
            s = s + a * self._load_influence[k]
        return f, s

    def evaluate(self, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                 order: str = "beam", *, loads: Optional[Mapping[str, float]] = None,
                 modes: Optional[npt.ArrayLike] = None) -> SectionStrengthResult:
        """Stresses and every criterion's exposure for one load case.

        ``forces`` (6,) are the section forces the beam carries (``None`` for zero, and
        for a mode-basis state);
        ``loads`` maps superposed load names to amplitudes (1 for the load as built);
        ``modes`` is a mode-basis state ``[q'; q]`` (2n,), in place of ``forces``. See
        the module docstring. The result's ``forces`` are NaN for a mode-basis state.
        """
        from anisotropic_section_model import axes

        f, s = self._superposed(forces, reference, order, loads, modes)
        out: Dict[str, np.ndarray] = {}
        for st, idx in self._groups:
            ex = exposures(s[idx], st, **self._criterion_parameters)
            for key, val in ex.items():
                val = np.asarray(val)
                if key not in out:
                    out[key] = np.empty(self.n_points, dtype=val.dtype if val.dtype.kind != "U" else object)
                out[key][idx] = val
        F = np.full(6, np.nan) if f is None else axes.from_engine(f)
        used = {} if loads is None else {str(k): float(v) for k, v in dict(loads).items()}
        z = None if modes is None else np.asarray(modes, dtype=np.float64).ravel().copy()
        return SectionStrengthResult(self, F, s, out, used, z)

    @staticmethod
    def _analysis_forces(forces, reference, order) -> Array:
        f = np.asarray(forces, dtype=np.float64)
        if f.shape != (6,):
            raise ValueError(f"section forces must have 6 entries, got shape {f.shape}")
        if order == "beam":
            return to_analysis_forces(f, reference)
        if order == "analysis":
            import warnings

            warnings.warn("order='analysis' (engine-frame forces) is deprecated (section contract v3): pass B "
                          "forces (order='beam'); 'analysis' goes in 1.0", DeprecationWarning, stacklevel=3)
            if tuple(reference) != (0.0, 0.0):
                raise ValueError("order='analysis' forces are about the section origin")
            return f.copy()
        raise ValueError(f"order must be 'beam' or 'analysis', got {order!r}")
