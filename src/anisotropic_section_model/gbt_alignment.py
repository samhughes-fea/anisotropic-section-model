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
the turn acts on the mode amplitudes only, which no frame change re-signs).

Within each block (warping fields, distortional modes) the turned fields of the section are
fitted to the neighbour's at the same points of the walls (``_shape_turn``, from
``SectionAnalysis.gbt_shapes``). A section built with its neighbours along the beam holds
the neighbour's place in its own points, so the two elements' fields are joined at material
points, as the taper joins its stations. The fit is not a rotation: a section scales each
mode to a unit largest displacement, so a neighbour's modes are the section's turned and
re-scaled. It keeps the inner products of the neighbour's fields, which is the exact change
of basis where the two sets span one space and leaves a field with no counterpart (where a
web starts or ends) its size. Each section's own model is unchanged; only the meaning of the
shared amplitudes is made the same on both sides of a node.

A section without fields at points (a 2D section) is turned by the orthogonal matrix that
best maps its signature onto the neighbour's, ``R = polar(S_ref S^T)``. A signature row
holds the moments of one basis field over its section (``gbt_signature``). Moments weigh
each wall by its length in an outline scaled to its own extent, so where the walls'
proportions change along the beam they do not compare the same material points; ``R`` is
regularised towards the identity, so a field whose signature vanishes keeps its own basis.

A match below ``MIN_MATCH`` (the cosine between the turned and the neighbour's fields) is
reported: the two sections' bases then do not continue each other, and the element mesh
should be refined or the number of modes changed.

Public API
----------
align_gbt_pair, gbt_signature, mass_transform, rotate_gbt_basis
"""

from __future__ import annotations

import logging
from typing import Optional, Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["MIN_MATCH", "align_gbt_pair", "gbt_signature", "mass_transform", "rotate_gbt_basis"]

log = logging.getLogger(__name__)

#: lowest cosine between a turned signature row and the neighbour's before it is reported
MIN_MATCH = 0.9
_REG = 1e-9
#: a point further than this share of the reference's size from its walls has no partner there
_NEAR = 0.02
#: smallest eigenvalue kept of the fields' inner products, as a share of the largest
_FLOOR = 1.0e-8


def _blocks(sa) -> Tuple[int, int]:
    p = sa.gbt_sv_modes + sa.gbt_shear_modes
    return p, sa.gbt_modes


def gbt_signature(sa) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """``(S_w, S_m)``: one row per warping mode and per distortional mode of ``sa``.

    The rows are the field's moments over the section (``gbt_moments``: its displacement
    against the monomials of degree up to 3 in the section coordinates scaled to the
    section's bounding box), so they continue from one section to a similar one. A section
    without moments falls back to the field's couplings with the beam strains and the
    rigid-section motions in the stiffness and the mass.
    """
    p, m = _blocks(sa)
    W = getattr(sa, "gbt_moments", None)
    if W is not None:
        return W[6:6 + p], np.hstack([W[6 + p:6 + p + m], W[6 + p + m:6 + p + 2 * m]])
    K, M = sa.gbt_stiffness, sa.gbt_mass
    k6 = np.linalg.norm(K[:6, :6])
    m6 = max(np.linalg.norm(M[:6, :6]), 1e-300)
    oa = 6 + 2 * p
    Sw = np.hstack([K[6:6 + p, :6], K[6 + p:oa, :6], M[6:6 + p, :6] * (k6 / m6)]) / k6
    Sm = np.hstack([K[oa:oa + m, :6], K[oa + m:oa + 2 * m, :6], K[oa + 2 * m:oa + 3 * m, :6],
                    M[6 + p:6 + p + m, :6] * (k6 / m6), M[6 + p + m:6 + p + 2 * m, :6] * (k6 / m6)]) / k6
    return Sw, Sm


def _procrustes(S_ref: np.ndarray, S: np.ndarray) -> Tuple[np.ndarray, float]:
    """Orthogonal ``R`` with ``R S ~ S_ref`` (towards the identity where undetermined), and the
    lowest cosine between the rows of ``R S`` and ``S_ref`` that carry a signature."""
    n = S.shape[0]
    if n == 0:
        return np.eye(0), 1.0
    A = S_ref @ S.T
    scale = max(np.linalg.norm(A), 1e-300)
    U, _, Vt = np.linalg.svd(A + _REG * scale * np.eye(n))
    R = U @ Vt
    RS = R @ S
    nr = np.linalg.norm(S_ref, axis=1) * np.linalg.norm(RS, axis=1)
    big = nr > 1e-6 * max(nr.max(), 1e-300)
    cos = np.einsum("ij,ij->i", RS, S_ref)[big] / nr[big]
    return R, float(cos.min()) if cos.size else 1.0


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
    shapes = getattr(sa, "gbt_shapes", None)
    if shapes is not None:
        shapes = {name: {**view, "values": view["values"] @ Rm.T,
                         "warping": view["warping"] @ Rw.T if view["warping"].shape[1] == Rw.shape[0]
                         else view["warping"]} for name, view in shapes.items()}
    return dataclasses.replace(sa, gbt_stiffness=0.5 * (K + K.T), gbt_mass=0.5 * (M + M.T), gbt_geometric=G,
                               gbt_moments=W, gbt_brazier=Bz, gbt_shapes=shapes)


def _read_modes(view, points: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The modes of ``view`` (``gbt_shapes``) at ``points``: ``(len(points), 2 m)`` at the nearest
    point of its walls, and the distance to that point."""
    P, seg, V = view["points"], view["segments"], view["values"]
    a, b = P[seg[:, 0]], P[seg[:, 1]]
    d = b - a
    ll = np.maximum(np.einsum("ej,ej->e", d, d), 1e-300)
    xi = np.clip(np.einsum("pej,ej->pe", points[:, None, :] - a[None], d) / ll, 0.0, 1.0)
    gap = np.linalg.norm(points[:, None, :] - (a[None] + xi[:, :, None] * d[None]), axis=2)
    e = gap.argmin(axis=1)
    k = np.arange(len(points))
    x = xi[k, e][:, None, None]
    return (1.0 - x) * V[seg[e, 0]] + x * V[seg[e, 1]], gap[k, e]


def _read_warping(view, points: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """The warping fields of ``view`` at ``points``: at its nearest integration point."""
    gap = np.linalg.norm(points[:, None, :] - view["warping_points"][None], axis=2)
    e = gap.argmin(axis=1)
    return view["warping"][e], gap[np.arange(len(points)), e]


def _extent(points: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    lo, hi = points.min(axis=0), points.max(axis=0)
    return 0.5 * (lo + hi), np.maximum(0.5 * (hi - lo), 1e-300)


def _isometry(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """``X`` whose fields ``A X`` are nearest ``B`` among those with the inner products of ``B``.

    Where the columns of ``A`` and ``B`` span one space this is the exact change of basis
    (which least squares also gives). Where they do not, least squares shrinks the fields it
    cannot fit, and a turn by a shrunk field softens the section; this keeps each turned field
    the size of the one it stands for. It is the orthogonal Procrustes turn between the two
    sets once each is made orthonormal.
    """
    def roots(G):
        w, V = np.linalg.eigh(0.5 * (G + G.T))
        w = np.maximum(w, _FLOOR * w.max())
        return (V * np.sqrt(w)) @ V.T, (V / np.sqrt(w)) @ V.T

    _, Ai = roots(A.T @ A)
    Bh, Bi = roots(B.T @ B)
    U, _, Vt = np.linalg.svd(Ai @ (A.T @ B) @ Bi)
    return Ai @ (U @ Vt) @ Bh


def _shape_turn(reference, section, warping: bool, n: int, first: int = 0,
                last: Optional[int] = None) -> Optional[Tuple[np.ndarray, float]]:
    """The turn of the ``n`` modes (or warping fields) of ``section`` and its match, from the
    fields at the walls' points, or ``None`` when either section has none (``gbt_shapes``) or
    not ``n`` of them (a section given a field it does not have). ``first`` and ``last`` keep
    the turn to those of the ``n`` fields, among themselves.

    The turned fields of ``section`` are fitted to those of ``reference`` at the same points of
    the walls. A section built with its neighbours along the beam holds the reference's place
    in its own points (``"before"`` or ``"after"``, whichever lies on the reference's outline),
    turned as its matrices assume, so the fit joins the two elements' fields at material points
    and agrees with the taper's own turns. A section without neighbours is compared at its own
    points, scaled to the reference's extent. Points with no wall of the reference near them
    (a web the reference does not have) are left out.

    The fit (``_isometry``) is not a rotation: the modes are scaled to a unit largest
    displacement, so the modes of a pair with one eigenvalue (a round tube's) are a turn and a
    re-scaling of their neighbour's.
    """
    ours, theirs = getattr(section, "gbt_shapes", None), getattr(reference, "gbt_shapes", None)
    if not ours or not theirs or n == 0:
        return None
    at, values, read = ("warping_points", "warping", _read_warping) if warping else ("points", "values", _read_modes)
    target = theirs["at"]

    def columns(view):
        A = view[values].reshape(len(view[at]), -1, view[values].shape[-1])
        return A if A.shape[2] == n and np.linalg.norm(A, axis=(0, 1)).min() > 0.0 else None

    if columns(target) is None or columns(ours["at"]) is None:
        return None
    c_ref, h_ref = _extent(theirs["at"]["points"])
    near = _NEAR * float(2.0 * h_ref.max())
    best = None
    for name in ("before", "after"):
        if name in ours and columns(ours[name]) is not None:
            B, gap = read(target, ours[name][at])
            if best is None or np.median(gap) < np.median(best[2]):
                best = (columns(ours[name]), B, gap)
    if best is None or np.median(best[2]) > near:
        c, h = _extent(ours["at"]["points"])
        B, gap = read(target, c_ref + (ours["at"][at] - c) / h * h_ref)
        best = (columns(ours["at"]), B, gap)
    A, B, gap = best
    keep = gap <= near
    if A.shape[1] * int(keep.sum()) < 2 * n:
        return None
    A, B = A[keep].reshape(-1, n)[:, first:last], B[keep].reshape(-1, n)[:, first:last]
    X = _isometry(A, B)                                  # the turned fields are A X
    fit = A @ X
    size = np.linalg.norm(fit, axis=0) * np.linalg.norm(B, axis=0)
    big = size > 1e-6 * max(float(size.max()), 1e-300)
    cos = np.einsum("ij,ij->j", fit, B)[big] / size[big]
    return X.T, float(cos.min()) if cos.size else 1.0


def align_gbt_pair(reference, section, signatures=None) -> Tuple[object, dict]:
    """``section`` with its GBT bases turned to continue those of ``reference``.

    Both are ``SectionAnalysis`` objects with GBT matrices of the same sizes. Returns the
    turned section (``section`` itself when no turn is needed) and ``{"Rw", "Rm", "match"}``:
    the turns of the warping fields and of the modes (invertible, not orthogonal: use
    ``mass_transform``, never a transpose as the inverse) and the worst cosine between the
    turned and the reference fields. A match below ``MIN_MATCH`` is logged. ``signatures`` may pass
    ``(gbt_signature(reference), gbt_signature(section))`` already computed.
    """
    if _blocks(reference) != _blocks(section):
        raise ValueError("the two sections carry different numbers of GBT warping or distortional modes")
    (Sw_r, Sm_r), (Sw, Sm) = signatures if signatures is not None else (gbt_signature(reference),
                                                                        gbt_signature(section))
    p, m = _blocks(section)
    Rw, cw = _shape_turn(reference, section, True, p) or _procrustes(Sw_r, Sw)
    # cell shear-flow modes (contract 3.24) continue cell modes: a share of one in a shear-free mode
    # would shear the walls where two elements meet
    # Where a web starts or ends the two differ in their cell modes: those both have are turned
    # among themselves, the rest with the shear-free modes.
    c = min(int(getattr(section, "gbt_cell_modes", 0) or 0), int(getattr(reference, "gbt_cell_modes", 0) or 0))
    Rm, cm = np.zeros((m, m)), 1.0
    for a, b in ((0, c), (c, m)):
        if b > a:
            Rm[a:b, a:b], cos = (_shape_turn(reference, section, False, m, a, b)
                                 or _procrustes(Sm_r[a:b], Sm[a:b]))
            cm = min(cm, cos)
    match = min(cw, cm)
    if match < MIN_MATCH:
        log.warning("GBT bases do not continue those of the reference section (match %.2f): "
                    "refine the elements or change the number of modes", match)
    out = section
    if not (np.allclose(Rw, np.eye(Rw.shape[0]), atol=1e-12) and np.allclose(Rm, np.eye(Rm.shape[0]), atol=1e-12)):
        out = rotate_gbt_basis(section, Rw, Rm)
    return out, {"Rw": Rw, "Rm": Rm, "match": match}
