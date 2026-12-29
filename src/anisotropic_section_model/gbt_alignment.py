"""Consistent GBT bases on a beam whose sections change along it.

``LinearGBTBeamElement3D`` shares the warping amplitudes ``b_j`` and the mode amplitudes
``a_k`` between neighbouring elements, so on a beam with a different section per element
(a tapered blade, cut at every element's mid-point) the ``j``-th warping field and the
``k``-th distortional mode of one section must be the continuation of those of the next.
Each section builds its own bases: the warping modes are an orthonormal basis of the
Saint-Venant warping, found by an eigen-decomposition, and the distortional modes are
eigenmodes ordered by eigenvalue with a sign convention. Between two close sections a
basis can come out rotated within its span, two modes can swap places, or a mode can
change sign.

``align_gbt_pair`` turns one section's bases to those of a reference section (a
neighbour along the beam). Which section is whose neighbour is the beam code's business:
1d-fem walks its elements and calls the pair function (section contract,
``docs/d/D10_package_boundary.md``). Both sections must be in the same frame (B, as built:
the turn acts on the mode amplitudes only, which no frame change re-signs). A turn within a
block (warping modes, distortional modes) changes the basis, not the span, so each section's
own model is unchanged; only the meaning of the shared amplitudes is made the same on both
sides of a node.

The turn, ``metric_turn``
    A section scales each distortional mode to a unit largest displacement, so its modes are
    not orthonormal: the two modes of a round tube's pair come out with different sizes and
    at any angle, and the neighbour's pair is a turn *and a re-scaling* of them, which no
    orthogonal matrix is. The turn is orthogonal in the fields' own metric instead. Where two
    sets of fields span one space it is the exact change of basis.

Where the two sections are compared
    The stiffness of a section that changes shape along its element (``gbt_neighbours``) holds
    the rates of its fields along the beam. They are the rates of *one* continuation of the
    modes, the one ``TaperedCrossSectionModes`` takes from the middle of the element to its
    ends. The amplitudes two elements share have to follow that same continuation: any other
    turn between them leaves out a term ``Phi W a`` of the strains, and the error does not
    shrink with the elements (D6 GB-012, R5 section 3.17). So such sections carry their fields at the
    element's two ends (``SectionAnalysis.gbt_ends``) and are joined at the station they share, where both hold the
    same modes: the join is exact and nothing is left over. A section that does not change
    along its element has one set of fields, and is compared by it.

    Fields on the same wall points are compared point by point; others (cuts drawn on
    different walls) by their moments over the section (``gbt_signature``).

A match below ``MIN_MATCH`` (the cosine between a turned field and the neighbour's) is
reported: the two sections' bases then do not continue each other, and the element mesh
should be refined or the number of modes changed. A turn is bounded there, but it joins
fields that are not the same.

Public API
----------
GBTFields, align_gbt_pair, gbt_signature, mass_transform, metric_turn, rotate_gbt_basis
"""

from __future__ import annotations

import logging
import warnings
from dataclasses import dataclass
from typing import Optional, Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["GBTFields", "MIN_MATCH", "align_gbt_pair", "gbt_signature", "mass_transform", "metric_turn", "rotate_gbt_basis"]

log = logging.getLogger(__name__)

#: lowest cosine between a turned signature row and the neighbour's before it is reported
MIN_MATCH = 0.9
_REG = 1e-9
#: share of the identity in the fields' Gram matrix (rows of unit length): bounds the turn of
#: fields that are nearly alike in what they are compared by
_GRAM_REG = 1e-12
#: a field smaller than this fraction of the largest is none (a padded warping field, say)
_NULL = 1e-6
#: two frames whose nodes differ by less than this fraction of the section are the same points
_SAME_POINTS = 1e-9
#: two outlines closer than this (``GBTFields.distance``) are one section's
_SAME_OUTLINE = 1e-6


@dataclass(frozen=True)
class GBTFields:
    """The GBT fields of a section at one station, for ``align_gbt_pair`` only (opaque to a beam code).

    Attributes
    ----------
    nodes : ndarray (n, 2)
        The wall points, about their mean.
    motion : ndarray (k, M)
        In-plane displacement of the distortional modes at points along the walls, weighted
        so that the sum of squares is the mean square over the walls.
    warping : ndarray (q, P)
        The warping modes on the section's warping unknowns.
    moments : ndarray (6 + P + 2M, c)
        Moments of the fields (``CrossSectionModes.shape_moments``).
    match : float
        How well the fields here continue those of the section's own middle (the lowest cosine).
    open_walls : bool
        The walls close no cell (D6 GB-023).
    """

    nodes: npt.NDArray[np.float64]
    motion: npt.NDArray[np.float64]
    warping: npt.NDArray[np.float64]
    moments: npt.NDArray[np.float64]
    match: float = 1.0
    open_walls: bool = False

    def turned(self, Rw: np.ndarray, Rm: np.ndarray) -> "GBTFields":
        """With the warping modes turned by ``Rw`` and the distortional ones by ``Rm`` (rows)."""
        p, m = Rw.shape[0], Rm.shape[0]
        if self.moments.shape[0] != 6 + p + 2 * m:
            raise ValueError("the turns do not fit the fields")
        W = self.moments.copy()
        for start, R in ((6, Rw), (6 + p, Rm), (6 + p + m, Rm)):
            stop = start + R.shape[0]
            W[start:stop] = R @ W[start:stop]
        return GBTFields(self.nodes, self.motion @ Rm.T, self.warping @ Rw.T, W, self.match, self.open_walls)

    def with_warping_fields(self, p: int, n_shear: int) -> "GBTFields":
        """With ``p`` warping fields: the ones missing displace nothing and stand after the
        Saint-Venant ones, before the ``n_shear`` shear-lag ones, where a beam code puts the fields
        it gives a section that has fewer than its neighbours (a circular tube)."""
        have = self.warping.shape[1]
        if have == p:
            return self
        at = have - n_shear
        W = np.insert(self.warping, [at] * (p - have), 0.0, axis=1)
        return GBTFields(self.nodes, self.motion, W, np.insert(self.moments, [6 + at] * (p - have), 0.0, axis=0),
                         self.match, self.open_walls)

    def distance(self, other: "GBTFields") -> float:
        """How far apart the two sections' outlines are (size and second moments of the wall points)."""
        def outline(f: "GBTFields") -> np.ndarray:
            C = f.moments[0, : f.moments.shape[1] // 3]
            c = np.cov(f.nodes.T, bias=True)
            return np.array([C[0], np.sqrt(c[0, 0]), np.sqrt(c[1, 1]), c[0, 1] / np.sqrt(np.trace(c))])
        a, b = outline(self), outline(other)
        return float(np.abs(a - b).max() / max(np.abs(a).max(), 1e-300))

    def same_points(self, other: "GBTFields") -> bool:
        """Whether the two are on the same wall points, so that their fields compare point by point."""
        return (self.nodes.shape == other.nodes.shape and self.motion.shape == other.motion.shape
                and self.warping.shape == other.warping.shape
                and bool(np.abs(self.nodes - other.nodes).max() < _SAME_POINTS * np.ptp(self.nodes, axis=0).max()))


def _warn_open_taper() -> None:
    warnings.warn("an open thin-walled section changes along the beam and its GBT matrices leave out the change of its "
                  "warping: deflections and twist can be up to twice too large, or 14 % too small with with_taper, however short the "
                  "elements (D6 GB-023). Give from_thin_walled gbt_neighbours and gbt_step", UserWarning, stacklevel=3)


def _blocks(sa) -> Tuple[int, int]:
    p = sa.gbt_sv_modes + sa.gbt_shear_modes
    return p, sa.gbt_modes


def _moment_rows(W: np.ndarray, p: int, m: int) -> Tuple[np.ndarray, np.ndarray]:
    """``(S_w, S_m)`` of fields with the moments ``W``, per unit of the section's size: mean values
    over the walls (or the area), which do not change when the section only changes its size."""
    W = W / (float(abs(W[1, W.shape[1] // 3])) or 1.0)
    return W[6:6 + p], np.hstack([W[6 + p:6 + p + m], W[6 + p + m:6 + p + 2 * m]])


def gbt_signature(sa) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """``(S_w, S_m)``: one row per warping mode and per distortional mode of ``sa``.

    The rows are the field's moments over the section (``gbt_moments``: its displacement
    against the monomials of degree up to 3 in the section coordinates scaled to the
    section's bounding box, and the harmonics of the angle about its centre), so they continue from one section to a similar one. A section
    without moments falls back to the field's couplings with the beam strains and the
    rigid-section motions in the stiffness and the mass.
    """
    p, m = _blocks(sa)
    W = getattr(sa, "gbt_moments", None)
    if W is not None:
        return _moment_rows(W, p, m)
    K, M = sa.gbt_stiffness, sa.gbt_mass
    k6 = np.linalg.norm(K[:6, :6])
    m6 = max(np.linalg.norm(M[:6, :6]), 1e-300)
    oa = 6 + 2 * p
    Sw = np.hstack([K[6:6 + p, :6], K[6 + p:oa, :6], M[6:6 + p, :6] * (k6 / m6)]) / k6
    Sm = np.hstack([K[oa:oa + m, :6], K[oa + m:oa + 2 * m, :6], K[oa + 2 * m:oa + 3 * m, :6],
                    M[6 + p:6 + p + m, :6] * (k6 / m6), M[6 + p + m:6 + p + 2 * m, :6] * (k6 / m6)]) / k6
    return Sw, Sm


def metric_turn(S_ref: np.ndarray, S: np.ndarray) -> Tuple[np.ndarray, float]:
    """``A`` with ``A S ~ S_ref`` for two sets of fields (rows), and how well the worst field is met.

    With ``S S^T = L L^T`` and ``S_ref S_ref^T = L_r L_r^T``, ``A = L_r R L^-1`` where ``R`` is the
    orthogonal matrix nearest to ``(L_r^-1 S_ref)(L^-1 S)^T``. Where the two sets span one space
    ``A`` is the exact change of basis, whatever the fields' sizes; where they do not it is the
    nearest one that keeps every field's size, so it stays bounded. Towards the identity where the
    fields do not say. The second value is the lowest cosine between the rows of ``A S`` and ``S_ref``.
    """
    n = S.shape[0]
    if n == 0:
        return np.eye(0), 1.0

    def root(F):
        size = np.linalg.norm(F, axis=1)
        top = max(float(size.max()), 1e-300)
        null = size <= _NULL * top
        size = np.where(null, top, size)               # a field of nothing stays a field of its own
        N = np.where(null[:, None], 0.0, F / size[:, None])
        G = N @ N.T + _GRAM_REG * np.eye(n)
        G[null, null] = 1.0
        return size[:, None] * np.linalg.cholesky(G)

    L_ref, L = root(S_ref), root(S)
    C = np.linalg.solve(L_ref, S_ref) @ np.linalg.solve(L, S).T
    U, _, Vt = np.linalg.svd(C + _REG * max(float(np.linalg.norm(C)), 1e-300) * np.eye(n))
    A = L_ref @ (U @ Vt) @ np.linalg.inv(L)
    return A, _worst_cosine(S_ref, A @ S)


def _worst_cosine(S_ref: np.ndarray, S: np.ndarray) -> float:
    """The lowest cosine between the rows of ``S`` and ``S_ref`` that carry something."""
    nr = np.linalg.norm(S_ref, axis=1) * np.linalg.norm(S, axis=1)
    big = nr > 1e-6 * max(nr.max(), 1e-300)
    cos = np.einsum("ij,ij->i", S, S_ref)[big] / nr[big]
    return float(cos.min()) if cos.size else 1.0


def _procrustes(S_ref: np.ndarray, S: np.ndarray) -> Tuple[np.ndarray, float]:
    """Orthogonal ``R`` with ``R S ~ S_ref`` (towards the identity where undetermined), and the
    lowest cosine between the rows of ``R S`` and ``S_ref`` that carry a signature. For fields that
    are orthonormal in a metric of their own (``mode_basis_alignment``)."""
    n = S.shape[0]
    if n == 0:
        return np.eye(0), 1.0
    A = S_ref @ S.T
    scale = max(np.linalg.norm(A), 1e-300)
    U, _, Vt = np.linalg.svd(A + _REG * scale * np.eye(n))
    R = U @ Vt
    return R, _worst_cosine(S_ref, R @ S)


def mass_transform(sa, Rw: np.ndarray, Rm: np.ndarray) -> np.ndarray:
    """``T`` on the GBT mass order: a generalised load ``f`` of the old basis is ``T^T f`` in the new."""
    p, m = _blocks(sa)
    Tm = np.eye(sa.gbt_mass.shape[0])
    Tm[6:6 + p, 6:6 + p] = Rw.T
    for start in (6 + p, 6 + p + m):
        Tm[start:start + m, start:start + m] = Rm.T
    return Tm


def rotate_gbt_basis(sa, Rw: np.ndarray, Rm: np.ndarray):
    """``sa`` with its warping basis turned by ``Rw`` and its mode basis by ``Rm``.

    New fields ``phi_new = R phi`` (rows), so the old amplitudes are ``R^T`` times the new:
    every GBT matrix becomes ``T^T K T`` with ``T`` the block-diagonal of ``R^T``.
    """
    import dataclasses

    p, m = _blocks(sa)
    nE = sa.gbt_stiffness.shape[0]
    T = np.eye(nE)
    oa = 6 + 2 * p
    for start in (6, 6 + p):
        T[start:start + p, start:start + p] = Rw.T
    for start in (oa, oa + m, oa + 2 * m):
        T[start:start + m, start:start + m] = Rm.T
    Tm = mass_transform(sa, Rw, Rm)
    K = T.T @ sa.gbt_stiffness @ T
    M = Tm.T @ sa.gbt_mass @ Tm
    G = sa.gbt_geometric
    if G is not None:
        Tq = np.eye(3 + m)
        Tq[3:, 3:] = Rm.T
        G = tuple(np.einsum("ai,bj,ije,ef->abf", Tq.T, Tq.T, X, T) for X in G)
    W = sa.gbt_moments
    W = None if W is None else Tm.T @ W
    Bz = getattr(sa, "gbt_brazier", None)
    if Bz is not None:
        # new mode amplitudes a_new = Rm a_old (old = Rm^T new)
        Tb, Qb = Bz
        Tb = np.einsum("ik,kce,ef->icf", Rm, Tb, T)
        Qb = np.einsum("ik,jl,klcd->ijcd", Rm, Rm, Qb)
        Bz = (Tb, Qb)
    ends = _ends(sa)
    if ends is not None:
        first = ends[0].turned(Rw, Rm)
        ends = (first, first if ends[1] is ends[0] else ends[1].turned(Rw, Rm))
    return dataclasses.replace(sa, gbt_stiffness=0.5 * (K + K.T), gbt_mass=0.5 * (M + M.T), gbt_geometric=G,
                               gbt_moments=W, gbt_brazier=Bz, gbt_ends=ends)


def _ends(sa) -> Optional[Tuple[GBTFields, GBTFields]]:
    """``sa.gbt_ends`` with as many warping fields as the section's matrices."""
    ends = getattr(sa, "gbt_ends", None)
    p, m = _blocks(sa)
    if ends is None or ends[0].motion.shape[1] != m or ends[0].warping.shape[1] > p:
        return None
    first = ends[0].with_warping_fields(p, sa.gbt_shear_modes)
    return first, first if ends[1] is ends[0] else ends[1].with_warping_fields(p, sa.gbt_shear_modes)


def _shared_ends(reference, section) -> Optional[Tuple[GBTFields, GBTFields]]:
    """The two sections' fields at the station they share: the reference's end that faces the
    section and the section's that faces the reference. The section follows the reference along the
    beam, unless its last end is plainly the reference's first."""
    ref, sec = _ends(reference), _ends(section)
    if ref is None or sec is None:
        return None
    (r0, r1), (s0, s1) = ref, sec
    return (r0, s1) if r0.distance(s1) < 0.5 * r1.distance(s0) - _SAME_POINTS else (r1, s0)


def align_gbt_pair(reference, section, signatures=None) -> Tuple[object, dict]:
    """``section`` with its GBT bases turned to continue those of ``reference``.

    Both are ``SectionAnalysis`` objects with GBT matrices of the same sizes. Returns the
    turned section (``section`` itself when no turn is needed) and ``{"Rw", "Rm", "match"}``:
    the turns of the warping fields and of the modes (new fields ``R`` times the old; they
    re-scale as well, see the module) and the worst cosine between the turned and the
    reference's fields, or between a section's middle and its shared end where that is lower. A
    match below ``MIN_MATCH`` is logged. ``signatures`` may pass
    ``(gbt_signature(reference), gbt_signature(section))`` already computed; sections that carry
    ``gbt_ends`` do not need them. Two open sections without distortional modes that differ at the
    station they share leave out the change of the warping and warn (D6 GB-023).
    """
    if _blocks(reference) != _blocks(section):
        raise ValueError("the two sections carry different numbers of GBT warping or distortional modes")
    shared = _shared_ends(reference, section)
    if shared is None:
        (Sw_r, Sm_r), (Sw, Sm) = signatures if signatures is not None else (gbt_signature(reference),
                                                                            gbt_signature(section))
    elif shared[0].same_points(shared[1]):
        (Sw_r, Sm_r), (Sw, Sm) = ((f.warping.T, f.motion.T) for f in shared)
    else:
        (Sw_r, Sm_r), (Sw, Sm) = (_moment_rows(f.moments, *_blocks(reference)) for f in shared)
    if (shared is not None and not section.gbt_modes and shared[0].open_walls and shared[1].open_walls
            and shared[0].distance(shared[1]) > _SAME_OUTLINE):
        _warn_open_taper()
    Rw, cw = metric_turn(Sw_r, Sw)
    Rm, cm = metric_turn(Sm_r, Sm)
    match = min(cw, cm, *(f.match for f in shared or ()))
    if match < MIN_MATCH:
        log.warning("GBT bases do not continue those of the reference section (match %.2f): the two "
                    "sections' fields differ. Where a web or another wall starts or ends, put a node "
                    "there and expect this; elsewhere refine the elements or change the number of modes",
                    match)
    out = section
    if not (np.allclose(Rw, np.eye(Rw.shape[0]), atol=1e-12) and np.allclose(Rm, np.eye(Rm.shape[0]), atol=1e-12)):
        out = rotate_gbt_basis(section, Rw, Rm)
    return out, {"Rw": Rw, "Rm": Rm, "match": match}
