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
stresses. A distributed load adds only the small ``V'`` part of the interlaminar stresses.

Stresses are linear in the forces, so each section is solved once for six unit forces and
any number of load cases cost a matrix product; only the failure criteria are evaluated
per case. Ply stresses are in ply axes, ``ply_failure`` order
``[sigma_11, sigma_22, sigma_33, tau_23, tau_13, tau_12]``.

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

from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt

from laminate_constitutive_model.laminate_ply_exposure import PuckParameters

from anisotropic_section_model.ply_failure import (CRITERIA, DEFAULT_GRADIENT_CRITERIA, GRADIENT_CRITERIA, Strength,
                                                   exposure_gradients, exposures, is_strength)
from anisotropic_section_model.thin_walled.laminate import source_material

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
        #: (analysis, kept quadrature points) of a solid check, for layup derivatives
        self._solid: Optional[Tuple[Any, np.ndarray]] = None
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

    # ------------------------------------------------------------------ builders
    @classmethod
    def from_thin_walled(cls, section, strengths: StrengthSpec = None, points_per_wall: int = 5,
                         points_per_ply: int = 3, walls: Optional[Sequence[int]] = None,
                         laminates: Optional[Mapping[int, object]] = None, *,
                         tsai_wu_interaction: Union[str, float, None] = None,
                         puck: Optional[PuckParameters] = None) -> "SectionStrength":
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
            mapping or callable is keyed by the ply's material: the LCM material card for a
            ``ThinWalledSection``, the ``PlyMaterial`` for an analysis. Plies with no
            strength are left out.
        points_per_wall : int
            Points along each wall, both ends included.
        points_per_ply : int
            Heights through each ply, bottom and top included.
        walls : sequence of int, optional
            Only these walls.
        tsai_wu_interaction, puck : optional
            The Tsai-Wu interaction and Puck's ``PuckParameters`` for the
            laminate-constitutive-model strengths (LCM's defaults if not given); a
            ``MaterialStrength`` keeps its own.
        """
        from anisotropic_section_model.thin_walled.stress_recovery import wall_point_stress
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        analysis = getattr(section, "analysis", section)
        cards: Dict[int, Sequence] = {}
        names: Dict[int, str] = {}
        if hasattr(section, "analysis"):
            for k, w in enumerate(section.walls):
                cards[k] = [p.material for p in w.laminate.plies]
                names[k] = w.name
        lookup = _strength_lookup(strengths, _strength_of_card)
        geometry = analysis.section
        wall_ids = [w.wall_id for w in geometry.walls] if walls is None else list(walls)
        npw = max(int(points_per_wall), 1)

        rows: List[Array] = []
        plan: List[Tuple[int, float, Tuple[float, float], List[int]]] = []
        meta: Dict[str, list] = {"wall": [], "ply": [], "position": [], "n": [], "names": [], "strength": []}
        for wid in wall_ids:
            w = geometry.wall(wid)
            lam = analysis.laminates[w.laminate_id]
            L = geometry.length(w)
            ends = analysis.element_ends(wid)
            ply_strength = []
            for k, ply in enumerate(lam.plies):
                key = cards[wid][k] if wid in cards else (source_material(ply.material) or ply.material)
                ply_strength.append(lookup(key))
            if all(st is None for st in ply_strength):
                continue
            s_values = [0.5 * L] if npw == 1 else np.linspace(0.0, L, npw)
            for s in s_values:
                j = int(np.clip(np.searchsorted(ends, s, side="right") - 1, 0, len(ends) - 2))
                span = (float(ends[j]), float(ends[j + 1]))
                pos = analysis.point_at(wid, float(s)).position
                cols = []
                for i in range(6):
                    f = np.zeros(6)
                    f[i] = 1.0
                    fx = T_RATE @ f
                    field = (lambda ss, f=f, fx=fx: (analysis.wall_strains_at(wid, ss, f),
                                                     analysis.wall_strains_at(wid, ss, fx)))
                    st = wall_point_stress(lam, field, wid, float(s), pos, span, analysis.hoop, points_per_ply)
                    cols.append(np.array([[p.stress_ply[0], p.stress_ply[1], p.sigma_nn, p.tau_23, p.tau_13,
                                           p.stress_ply[2]] for p in st.plies]))
                    plies = st.plies
                block = np.stack(cols, axis=-1)  # (points through the wall, 6, 6)
                kept_rows: List[int] = []
                for r, p in enumerate(plies):
                    if ply_strength[p.ply] is None:
                        continue
                    kept_rows.append(r)
                    rows.append(block[r])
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
        return out

    @classmethod
    def from_solid(cls, analysis, strengths: StrengthSpec, *, tsai_wu_interaction: Union[str, float, None] = None,
                   puck: Optional[PuckParameters] = None) -> "SectionStrength":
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
        On a solid check (``from_solid``) each quadrature point moves with its element
        (``solid.layup_sensitivity.point_stress_derivative``); a thickness needs the mesh's
        node velocities, as ``solid_section_derivative`` does.
        """
        from anisotropic_section_model import axes

        return self._engine_influence_derivative(param) @ axes._engine_to_b_matrix(6).T

    def _engine_influence_derivative(self, param) -> Array:
        if self._solid is not None:
            from anisotropic_section_model.solid.layup_sensitivity import point_stress_derivative

            an_s, keep = self._solid
            return point_stress_derivative(an_s, param)[keep]
        if self._recovery is None:
            raise NotImplementedError("influence_derivative needs a check built by from_thin_walled or from_solid")
        from anisotropic_section_model.thin_walled.layup_sensitivity import _engine_section_derivative, _phi
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE
        from anisotropic_section_model.thin_walled.stress_derivative import wall_point_stress_derivative

        an, plan, ppp = self._recovery
        d = _engine_section_derivative(an, param)
        nd = an.n_dof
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
                field = (lambda ss, f=f, fx=fx: (an.wall_strains_at(wid, ss, f), an.wall_strains_at(wid, ss, fx)))

                def dfield(ss, f=f, fx=fx):
                    D = _phi(an.point_at(wid, ss), dP0, dP1, dW0, dW1)
                    return D @ f, D @ fx

                _, ds, _, _ = wall_point_stress_derivative(lam, field, dfield, s, span, an.hoop, ppp,
                                                           ply=param.ply if own else None,
                                                           kind=param.kind if own else None)
                cols.append(ds)
            block = np.stack(cols, axis=-1)
            for r in kept_rows:
                out[row] = block[r]
                row += 1
        return out

    def stress_derivative(self, param, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                          order: str = "beam") -> Array:
        """Derivative of ``stresses(forces)`` (m, 6) for one layup parameter, forces held fixed."""
        f = self._analysis_forces(forces, reference, order)
        return self._engine_influence_derivative(param) @ f

    def gradients(self, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0), order: str = "beam",
                  criteria: Sequence[str] = DEFAULT_GRADIENT_CRITERIA
                  ) -> Tuple[Array, Dict[str, Array], Dict[str, Array], Dict[str, Array]]:
        """Stresses (m, 6), and per criterion (from ``GRADIENT_CRITERIA``) the exposures (m,), their
        stress gradients ``d f / d stress`` (m, 6, 1/Pa) and, where the criterion has modes, the
        relative gap to the runner-up mode (m,).

        With ``influence`` they give the exposures' gradient with respect to the section
        forces, ``d f_i / d F = influence[i].T @ gradient[i]``: what a beam solver needs for
        the force part of a layup derivative (``d F / d p``, its adjoint).
        """
        return self._gradients_engine(self._analysis_forces(forces, reference, order), criteria)

    def _gradients_engine(self, f: Array, criteria: Sequence[str]):
        unknown = [c for c in criteria if c not in GRADIENT_CRITERIA]
        if unknown:
            raise ValueError(f"no exposure gradient for {unknown}; available: {list(GRADIENT_CRITERIA)}")
        s = self._influence @ f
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
                   tol: float = 1e-3) -> SectionStrengthDerivative:
        """Exposures under ``forces`` and their exact derivative for one layup parameter,
        the forces held fixed: ``d f = (d f / d stress) . (influence_derivative(param) f)``.

        ``criteria`` are from ``ply_failure.GRADIENT_CRITERIA``: maximum stress and Tsai-Wu
        by default, ``"hashin"`` and ``"puck"`` by name;
        ``tol`` sets when ``SectionStrengthDerivative.critical`` reports a near tie.
        """
        return self.derivatives([param], forces, reference, order, criteria, tol)[0]

    def derivatives(self, params: Sequence[Any], forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                    order: str = "beam", criteria: Sequence[str] = DEFAULT_GRADIENT_CRITERIA,
                    tol: float = 1e-3) -> List[SectionStrengthDerivative]:
        """``derivative`` for several parameters: the stresses and the criterion gradients are
        evaluated once."""
        from anisotropic_section_model import axes

        f = self._analysis_forces(forces, reference, order)
        s, ex, grad, gaps = self._gradients_engine(f, criteria)
        result = []
        for p in params:
            ds = self._engine_influence_derivative(p) @ f
            dex = {c: np.einsum("ij,ij->i", grad[c], ds) for c in criteria}
            result.append(SectionStrengthDerivative(self, p, axes.from_engine(f), s, ds, ex, dex, grad, gaps,
                                                    float(tol)))
        return result

    # ------------------------------------------------------------------ evaluation
    def stresses(self, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                 order: str = "beam") -> Array:
        """Ply-axis stresses (m, 6) at every sampling point for one set of section forces."""
        f = self._analysis_forces(forces, reference, order)
        return self._influence @ f

    def evaluate(self, forces: npt.ArrayLike, reference: Sequence[float] = (0.0, 0.0),
                 order: str = "beam") -> SectionStrengthResult:
        """Stresses and every criterion's exposure for section forces (6,)."""
        from anisotropic_section_model import axes

        f = self._analysis_forces(forces, reference, order)
        s = self._influence @ f
        out: Dict[str, np.ndarray] = {}
        for st, idx in self._groups:
            ex = exposures(s[idx], st, **self._criterion_parameters)
            for key, val in ex.items():
                val = np.asarray(val)
                if key not in out:
                    out[key] = np.empty(self.n_points, dtype=val.dtype if val.dtype.kind != "U" else object)
                out[key][idx] = val
        return SectionStrengthResult(self, axes.from_engine(f), s, out)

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
