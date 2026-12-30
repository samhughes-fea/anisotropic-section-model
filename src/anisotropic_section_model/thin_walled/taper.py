# anisotropic_section_model/thin_walled/taper.py
"""Taper coupling of a thin-walled section: how a tapered beam's section differs from a uniform one's.

In a tapered beam the walls are not parallel to the beam axis. A wall point at ``r(x) =
(y(x), z(x))`` in the section frame runs along a fibre inclined at ``r' = dr/dx``. When the
section translates and rotates rigidly, that fibre stretches by the shear strains and the twist rate too::

    eps_fibre = eps_x + z kappa_y - y kappa_z + y' gamma_xy + z' gamma_xz + (y z' - z y') phi

(right-handed section strains, ``thin_walled.section_analysis``). The inclined caps of a tapered
beam so carry part of the shear force, the webs carry less, and the beam deflects less in shear than a
prismatic beam of the same local section: the Resal effect. Shear-rigid (Euler-Bernoulli) elements do not see it.
In the same way they carry part of the torque, and a bending moment twists the beam where the section is not
symmetric. On top of that the section does not stay rigid: its warping and its sideways contraction change along the
beam with it, and shear the walls (D6 SA-006, GB-030).

``section_taper`` has all of that to first order in ``r'``. It solves the walls on the tapered beam
(``tapered_walls.TaperedWalls``), takes the change ``F_1`` of the section's flexibility, and gives the change of its
stiffness (``SectionTaper.full``, R9 section 3.11)::

    K_1 = -K_0 F_1 K_0,        K_2 = C^T A^-1 C  on the shear strains and the twist rate

with ``C`` the block of ``K_1`` that couples ``(eps_x, kappa_y, kappa_z)`` with ``(gamma_xy, gamma_xz, phi)`` and ``A``
the block of ``K_0`` of the first three. ``K_2`` is of second order: it completes the square, so the tapered section
stays stable however steep the taper.

For a box whose depth ``h`` changes at ``h'`` and whose webs carry no bending the coupling of ``kappa_y`` with ``gamma_xz`` is
``(h'/h) EI_y`` and ``K_2`` is ``(h'/h)^2 EI_y``, and the webs' shear strain is the classical tapered-beam result
``gamma_xz = (V_z - M_y h'/h) / GA``.

``SectionTaper.coupling`` and ``shear`` are the rigid section's share alone, without the twist::

    C[a, g] = int A f_a r'_g ds,     f = (1, z, -y)   for a in (eps_x, kappa_y, kappa_z)
    Q[g, h] = int A r'_g r'_h ds                      for g, h in (gamma_xy, gamma_xz)

with the wall's axial membrane stiffness ``A`` (hoop free, ``beam_wall_stiffness``). They are what a taper given as
nine numbers holds, and all it holds.

``section_taper`` takes two sections of the same topology (point ids and walls) a distance
apart, such as cuts close either side of an element's mid-point; ``section_taper_from_geometry``
cuts them from an implicit-geometry-kernel ``BladeGeometry``.

**Pretwist.** The rates are those of the material fibres in fixed axes. A section that turns along the beam at ``k`` adds
``k (-z, y)``, and with it the stretch of the helical fibres under a twist rate, which ``SectionAnalysis.with_pretwist``
adds as well. Say what the beam does with ``pretwist=``: the rate that ``with_pretwist`` is given, and it is counted once; or
``0.0`` for two sections turned back into the same axes, which hold no pretwist. Without it ``with_pretwist`` is refused.

On steep thin tubes whose sections keep their shape (ribs), a beam's deflections with this coupling are within about 4 %
of a shell model's, except where a deep section flattens very fast (R9 section 3.11). A tube with
nothing to hold its shape deflects more than this says, 1.5 times edgewise at a chord slope of 0.68.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.linalg

from anisotropic_section_model.taper_stiffness import stiffness_change, stiffness_change_rate
from anisotropic_section_model.thin_walled.laminate import WallLaminate
from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineGeometry
from anisotropic_section_model.thin_walled.wall_stiffness import beam_wall_stiffness

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter
    from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls

__all__ = ["SectionTaper", "section_taper", "section_taper_from_geometry", "taper_derivative"]


@dataclass(frozen=True)
class SectionTaper:
    """Taper coupling of one section: stored in the engine frame (the rows of
    ``section_taper.txt``), handed out in frame B by ``matrix()``.

    Without ``full`` the coupling is the rigid section's nine numbers, ``coupling`` and ``shear``: no bending moment
    twists the section (D6 SA-006).

    Attributes
    ----------
    coupling : ndarray (3, 2)
        ``C``: rows ``(eps_x, kappa_y, kappa_z)``, columns ``(gamma_xy, gamma_xz)``.
    shear : ndarray (2, 2)
        ``Q`` added to the shear block.
    parts : dict or None
        ``{laminate_id: row}``: each laminate's walls' share of ``C`` and ``Q`` per unit
        axial wall stiffness ``A`` (nine values, ``C`` then ``Q``), so ``C, Q = sum A_l parts[l]``. Layup
        sensitivities of a coupling without ``full`` differentiate it through them.
    ply_rates : dict or None
        ``{(laminate_id, ply, kind): row}``: the derivative of ``C`` and ``Q`` (as ``as_row``)
        or of ``full``, as the taper has it, per unit angle (degree) or thickness (metre) of one ply, ``kind`` ``"angle"`` or
        ``"thickness"``, with ply ids of another numbering than ``parts`` (a 2D mesh's ply
        tags, whose laminates are the layers of the walls' stacks). Set by
        ``section_taper_from_geometry(ply_laminates=)``; ``taper_derivative`` reads it first.
    full : ndarray (6, 6) or None
        The whole change of the section's stiffness on the tapered beam, symmetric, strains
        ``[eps_x, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]`` (contract v3.26). It replaces ``coupling`` and ``shear``.
    pretwist : float or None
        The pretwist rate that ``full`` holds and ``SectionAnalysis.with_pretwist`` adds as well, in rad/m about ``+Z``
        of B as there: ``with_taper`` takes it out once. ``0.0``: ``full`` holds no pretwist. ``None``: not known.
    """

    coupling: npt.NDArray[np.float64]
    shear: npt.NDArray[np.float64]
    parts: Optional[Dict[int, npt.NDArray[np.float64]]] = field(default=None, compare=False)
    #: ``(start, end, distance)``: the two ``SectionMesh`` es of ``solid.taper.solid_section_taper``
    #: (``None`` for a thin-walled taper), for its layup derivatives
    source: Optional[tuple] = field(default=None, compare=False, repr=False)
    ply_rates: Optional[Dict[Tuple[int, int, str], npt.NDArray[np.float64]]] = field(
        default=None, compare=False, repr=False)
    full: Optional[npt.NDArray[np.float64]] = None
    pretwist: Optional[float] = None
    #: ``(start, end, laminates, distance)`` of ``section_taper``, for the layup derivatives of ``full``
    _walls: Optional[tuple] = field(default=None, init=False, compare=False, repr=False)

    @staticmethod
    def zero() -> "SectionTaper":
        return SectionTaper(np.zeros((3, 2)), np.zeros((2, 2)))

    def matrix(self) -> npt.NDArray[np.float64]:
        """The 6 x 6 stiffness to add, in frame B on ``axes.STRAINS`` (contract v3): ``full``, or without it the
        coupling of the axial and bending strains with the shear strains, and the shear block.
        The fields keep the engine order (``section_taper.txt``)."""
        from anisotropic_section_model.axes import from_engine

        return from_engine(self._engine_matrix())

    def _engine_matrix(self) -> npt.NDArray[np.float64]:
        """``matrix`` in the engine frame (strains ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``)."""
        if self.full is not None:
            return np.array(self.full, dtype=np.float64)
        K = np.zeros((6, 6))
        K[0:3, 3:5] = self.coupling
        K[3:5, 0:3] = self.coupling.T
        K[3:5, 3:5] = self.shear
        return K

    def as_row(self)-> npt.NDArray[np.float64]:
        """The columns of ``section_taper.txt``: the upper triangle of ``full`` row by row (21 values) and
        ``pretwist`` (``nan`` where it is not known), or without ``full`` the nine values
        ``[C (row major, 6), Q_yy, Q_yz, Q_zz]``."""
        if self.full is not None:
            return np.append(self.full[_UPPER], np.nan if self.pretwist is None else self.pretwist)
        return np.concatenate([self.coupling.ravel(), [self.shear[0, 0], self.shear[0, 1], self.shear[1, 1]]])

    @staticmethod
    def from_row(row) -> "SectionTaper":
        """The taper of an ``as_row`` row. One of nine values warns: it was written before contract v3.26, or by hand,
        and does not say how the taper couples extension and bending with twist."""
        v = np.asarray(row, dtype=np.float64).ravel()
        if v.size == 9:
            warnings.warn(
                "a taper row of nine values leaves out how the taper couples extension and bending with twist, so a "
                "moment twists the tapered section wrongly, on some sections far too little (D6 SA-006). Write the row again "
                "from section_taper, which gives 22 values", stacklevel=2)
        return _from_row(v)


#: the 21 values of a symmetric 6 x 6
_UPPER = np.triu_indices(6)


def _from_row(v: npt.NDArray[np.float64]) -> SectionTaper:
    if v.size == 9:
        return SectionTaper(v[:6].reshape(3, 2), np.array([[v[6], v[7]], [v[7], v[8]]]))
    if v.size != 22:
        raise ValueError(f"a taper row has 22 values (or 9, without the twist), got {v.size}")
    K = np.zeros((6, 6))
    K[_UPPER] = v[:21]
    K = K + np.triu(K, 1).T
    return SectionTaper(K[0:3, 3:5].copy(), K[3:5, 3:5].copy(), full=K, pretwist=None if np.isnan(v[21]) else float(v[21]))


def section_taper(
    start: MidlineGeometry,
    end: MidlineGeometry,
    laminates: Mapping[int, WallLaminate],
    distance: float,
    n_gauss: int = 3,
    *,
    pretwist: Optional[float] = None,
) -> SectionTaper:
    """Taper coupling of the section midway between ``start`` and ``end``.

    Parameters
    ----------
    start, end : MidlineGeometry
        The section at two positions along the beam, ``distance`` apart (``end`` further
        along ``x``), with the same point ids and walls. Each point is the same material
        point at the two positions.
    laminates : mapping int -> WallLaminate
        Wall laminates by id (those of ``start``).
    distance : float
    n_gauss : int
        Gauss points per wall of ``coupling`` and ``shear`` (the integrand is cubic in the wall coordinate).
    pretwist : float, optional
        The rate that ``SectionAnalysis.with_pretwist`` is given on this beam (rad/m about ``+Z`` of B), where the two
        sections are in the same fixed axes and so turn with it; ``0.0`` where they have been turned back.

    Raises
    ------
    ValueError
        The two sections differ in topology.
    """
    if distance <= 0.0:
        raise ValueError("distance must be positive")
    if set(start.points) != set(end.points) or len(start.walls) != len(end.walls):
        raise ValueError("the two sections must have the same points and walls")
    xg, wg = np.polynomial.legendre.leggauss(n_gauss)
    C = np.zeros((3, 2))
    Q = np.zeros((2, 2))
    parts: Dict[int, npt.NDArray[np.float64]] = {}
    for wa, wb in zip(start.walls, end.walls):
        if (wa.start, wa.end) != (wb.start, wb.end):
            raise ValueError(f"wall {wa.wall_id} joins different points in the two sections")
        A = float(beam_wall_stiffness(laminates[wa.laminate_id]).matrix[0, 0])
        Cw = np.zeros((3, 2))
        Qw = np.zeros((2, 2))
        a0, a1 = start.points[wa.start], start.points[wa.end]
        b0, b1 = end.points[wb.start], end.points[wb.end]
        r0, r1 = 0.5 * (a0 + b0), 0.5 * (a1 + b1)
        d0, d1 = (b0 - a0) / distance, (b1 - a1) / distance
        half = 0.5 * float(np.linalg.norm(r1 - r0))
        for x, w in zip(xg, wg):
            t = 0.5 * (1.0 + x)
            y, z = (1.0 - t) * r0 + t * r1
            rp = (1.0 - t) * d0 + t * d1
            Cw += w * half * np.outer((1.0, z, -y), rp)
            Qw += w * half * np.outer(rp, rp)
        C += A * Cw
        Q += A * Qw
        row = np.concatenate([Cw.ravel(), [Qw[0, 0], 0.5 * (Qw[0, 1] + Qw[1, 0]), Qw[1, 1]]])
        parts[wa.laminate_id] = parts.get(wa.laminate_id, 0.0) + row
    taper = SectionTaper(C, 0.5 * (Q + Q.T), parts, full=_solved(start, end, laminates, distance),
                         pretwist=None if pretwist is None else float(pretwist))
    object.__setattr__(taper, "_walls", (start, end, dict(laminates), float(distance)))
    return taper


def _solved(start: MidlineGeometry, end: MidlineGeometry, laminates: Mapping[int, WallLaminate],
            distance: float) -> npt.NDArray[np.float64]:
    """``SectionTaper.full`` of the section midway between two (R9 section 3.11)."""
    return stiffness_change(*_first_order(start, end, laminates, distance))


def _first_order(start: MidlineGeometry, end: MidlineGeometry, laminates: Mapping[int, WallLaminate], distance: float
                 ) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """The stiffness of the uniform section midway between two, and the first-order change of its flexibility."""
    walls = _tapered(start, end, laminates, distance)
    return walls.analysis.stiffness, walls.flexibility_change()


def _tapered(start: MidlineGeometry, end: MidlineGeometry, laminates: Mapping[int, WallLaminate], distance: float
             ) -> "TaperedWalls":
    """The tapered walls of the section midway between two."""
    from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis
    from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls

    middle = MidlineGeometry({p: tuple(0.5 * (np.asarray(a) + np.asarray(end.points[p]))) for p, a in start.points.items()},
                             start.walls)
    slopes = {p: tuple((np.asarray(end.points[p]) - np.asarray(a)) / distance) for p, a in start.points.items()}
    return TaperedWalls(ThinWalledSectionAnalysis(middle, laminates), slopes)


def section_taper_from_geometry(
    geometry,
    z: float,
    laminates,
    step: float,
    library: Optional[Mapping[int, WallLaminate]] = None,
    thickness_tol: float = 0.01,
    ply_laminates: Optional[Mapping[int, WallLaminate]] = None,
    *,
    pretwist: Optional[float] = None,
) -> SectionTaper:
    """Taper coupling at span ``z`` of an implicit-geometry-kernel blade, from cuts at ``z -+ step``.

    ``laminates`` and ``library`` are as for ``thin_walled_from_cut``. The two cuts must have
    the same wall topology, which a small ``step`` gives; if they do not the step is halved,
    up to four times. The cuts are in the blade's fixed axes, so they turn with its pretwist: ``pretwist`` as for
    ``section_taper``.

    The coupling is split by wall stack (``parts``: a cap on a skin is one stack). With
    ``ply_laminates``, the ``{laminate_id: WallLaminate}`` of a 2D mesh of the same cut
    (``solid.from_geometry.section_mesh_from_cut``'s ``laminates``: the walls' layers, the
    same laminate objects), it also gives ``ply_rates``: the coupling's derivative for each
    ply of those laminates, ``sum_s dA_s / dp parts[s]`` over the stacks holding the ply, so a
    2D section with this taper has exact layup derivatives in its own ply numbering.
    """
    from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut

    h = float(step)
    for _ in range(5):
        a = thin_walled_from_cut(geometry.section_at(z - h), laminates, library, thickness_tol=thickness_tol)
        b = thin_walled_from_cut(geometry.section_at(z + h), laminates, library, thickness_tol=thickness_tol)
        try:
            taper = section_taper(a.section, b.section, a.laminates, 2.0 * h, pretwist=pretwist)
        except ValueError:
            h *= 0.5
            continue
        if ply_laminates is None:
            return taper
        from dataclasses import replace

        rates = _ply_rates(taper, a, geometry.section_at(z - h), laminates, library, ply_laminates)
        out = replace(taper, ply_rates=rates)
        object.__setattr__(out, "_walls", taper._walls)
        return out
    raise ValueError(f"cuts either side of z = {z} differ in topology; no taper coupling")


def _ply_rates(taper: SectionTaper, cut_section, cut, laminates, library,
               ply_laminates: Mapping[int, WallLaminate]) -> Dict[Tuple[int, int, str], npt.NDArray[np.float64]]:
    """``{(laminate_id, ply, kind): d as_row}`` in ``ply_laminates``' numbering: stack ``s``'s ply
    ``j`` is ply ``k`` of one layer, so the derivative for that stack ply adds to the layer ply's rate."""
    from anisotropic_section_model.thin_walled.from_geometry import laminate_lookup
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    if taper._walls is None:
        raise ValueError("only a taper of section_taper has the walls to differentiate")
    mesh_id = {id(lam): int(lid) for lid, lam in ply_laminates.items()}
    layers_of: Dict[int, Tuple[str, ...]] = {}
    for w in cut_section.section.walls:
        layers_of.setdefault(w.laminate_id, cut_section.wall_layers[w.wall_id])
    params: List[LayupParameter] = []
    keys: List[Tuple[int, int, str]] = []
    for s, labels in layers_of.items():
        j = 0
        for label in labels:
            layer = laminate_lookup(cut.wall(label), laminates, library)
            lid = mesh_id.get(id(layer))
            if lid is None:
                raise ValueError(f"wall layer '{label}' has a laminate the 2D mesh does not name (ply_laminates)")
            for k in range(len(layer.plies)):
                for kind in ("angle", "thickness"):
                    params.append(LayupParameter(s, j, kind, cut_section.fixed_surfaces.get(s, "mid-plane")))
                    keys.append((lid, k, kind))
                j += 1
        if j != len(cut_section.laminates[s].plies):
            raise ValueError(f"stack {s} has {len(cut_section.laminates[s].plies)} plies, its layers {j}")
    rates: Dict[Tuple[int, int, str], npt.NDArray[np.float64]] = {}
    for key, d in zip(keys, _derivatives(taper, params)):
        rates[key] = rates.get(key, 0.0) + d.as_row()
    return rates


def _derivatives(taper: SectionTaper, params: Sequence["LayupParameter"]) -> List[SectionTaper]:
    """``d`` of a ``section_taper`` for each ply parameter, the mid-lines held (``tapered_walls_derivative``)."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import (_wall_axial_derivative, laminate_derivative,
                                                                         wall_law_derivative)
    from anisotropic_section_model.thin_walled.tapered_walls_derivative import FlexibilityDerivative

    assert taper._walls is not None and taper.parts is not None
    laminates = taper._walls[2]
    walls = _tapered(*taper._walls)
    K0, F1, rate = walls.analysis.stiffness, walls.flexibility_change(), FlexibilityDerivative(walls)
    out: List[SectionTaper] = [SectionTaper(np.zeros((3, 2)), np.zeros((2, 2)), full=np.zeros((6, 6)), pretwist=0.0)] * len(params)
    for lid in {p.laminate_id for p in params} & set(taper.parts):
        mine, lam = [i for i, p in enumerate(params) if p.laminate_id == lid], laminates[lid]
        laws = np.array([wall_law_derivative(lam, laminate_derivative(lam, params[i])[0], "deformable") for i in mine])
        thicker = np.array([float(params[i].kind == "thickness") for i in mine])
        # the answer is linear in these, and a wall of many plies has few that differ in more than size
        size = np.sqrt(np.abs(laws).max(axis=(0, 2))) + 1e-300
        change = np.column_stack([(laws / np.outer(size, size)).reshape(len(mine), -1), thicker])
        length = np.maximum(np.linalg.norm(change, axis=1), 1e-300)
        _, r, order = scipy.linalg.qr((change / length[:, None]).T, mode="economic", pivoting=True)
        own = order[:int(np.sum(np.abs(np.diag(r)) > 1e-9))]
        share = np.linalg.lstsq(change[own].T / length[own], change.T, rcond=None)[0]
        solved = np.array([rate(lid, laws[k], thicker[k]) for k in own]) / length[own, None, None, None]
        for k, i in enumerate(mine):
            rigid = _from_row(_wall_axial_derivative(lam, params[i]) * np.asarray(taper.parts[lid]))
            dF0, dF1 = np.tensordot(share[:, k], solved, 1)
            out[i] = SectionTaper(rigid.coupling, rigid.shear, pretwist=0.0,
                                  full=stiffness_change_rate(K0, F1, -K0 @ dF0 @ K0, dF1))
    return out


def taper_derivative(taper: SectionTaper, d) -> SectionTaper:
    """``d`` of the taper coupling for the layup parameter of a ``SectionDerivative`` ``d``.

    That of a ``section_taper`` holds the mid-lines (``tapered_walls_derivative``). A ``solid.taper.solid_section_taper`` one is differentiated through its meshes (``solid_taper_derivative``). A taper with
    ``ply_rates`` (split by wall stack, with the rates of a 2D mesh's plies) takes the parameter's rate. A coupling
    without ``full`` is ``sum A_l parts[l]``, so its derivative is ``dA parts[l]`` of the parameter's laminate
    (``d.wall_axial``).
    """
    if taper.ply_rates is not None:
        p = d.parameter
        row = taper.ply_rates.get((int(p.laminate_id), int(p.ply), str(p.kind)))
        return SectionTaper.zero() if row is None else _from_row(np.asarray(row, dtype=np.float64))
    if taper.source is not None:
        from anisotropic_section_model.solid import solid_taper_derivative

        return solid_taper_derivative(taper, d.parameter)
    if taper._walls is not None:
        return _derivatives(taper, [d.parameter])[0]
    if taper.full is not None:
        raise ValueError("a taper read from numbers alone (SectionTaper.full) does not say which walls carry it, so its "
                         "layup derivative is unknown: give its ply_rates, or the taper of section_taper itself")
    if taper.parts is None:
        raise ValueError("the taper is not split by laminate (SectionTaper.parts); its derivative is unknown")
    row = taper.parts.get(d.parameter.laminate_id)
    if row is None:
        return SectionTaper.zero()
    T = _from_row(np.asarray(row, dtype=np.float64))
    return SectionTaper(d.wall_axial * T.coupling, d.wall_axial * T.shear)
