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
the turn acts on the mode amplitudes only, which no frame change re-signs). Within each block (warping
modes, distortional modes) the turn is the matrix ``A`` that best maps the section's
signature onto the neighbour's and is orthogonal in the signatures' own metric
(``_metric_procrustes``). A signature row holds the moments of one basis field over its section
(``gbt_signature``): its displacement against the monomials of degree up to 3 and the
harmonics of the angle about the section's centre, per unit of the section's size, which
are continuous along a smoothly varying beam. A turn within a block changes the basis,
not the span, so each section's own model is unchanged; only the meaning of the shared
amplitudes is made the same on both sides of a node.

The turn is not a rotation of the amplitudes: a section scales each distortional mode to
a unit largest displacement, so the neighbour's fields are the section's turned and
re-scaled (the two modes of a round tube's pair come out with different sizes and at
any angle). An orthogonal matrix left such modes 3 % apart in stiffness (GB-012).

``A`` is regularised towards the identity, so a field whose signature vanishes (a mode
that does not couple with the beam, as on a doubly symmetric section) keeps its own
basis. A match below ``MIN_MATCH`` (the cosine between the turned and the neighbour's
signature) is reported: the two sections' bases then do not continue each other, and
the element mesh should be refined or the number of modes changed.

Public API
----------
align_gbt_pair, gbt_signature, mass_transform, rotate_gbt_basis
"""

from __future__ import annotations

import logging
from typing import Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["MIN_MATCH", "align_gbt_pair", "gbt_signature", "mass_transform", "rotate_gbt_basis"]

log = logging.getLogger(__name__)

#: lowest cosine between a turned signature row and the neighbour's before it is reported
MIN_MATCH = 0.9
_REG = 1e-9
#: a field whose signature is below this fraction of the largest (squared) has none
_NULL = 1e-12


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


def _size(sa) -> float:
    """The measure the moments of ``sa`` are integrals over (its walls' length, or its area): the
    moment of a unit translation against 1. Moments over it are mean values, which do not change
    when the section only changes its size."""
    W = getattr(sa, "gbt_moments", None)
    if W is None:
        return 1.0
    return float(abs(W[1, W.shape[1] // 3])) or 1.0


def _metric_root(S: np.ndarray) -> np.ndarray:
    """Lower-triangular ``L`` with ``L L^T`` the Gram matrix of the signature rows ``S``. A field
    without a signature (a padded warping field, which displaces nothing) takes the size of the
    largest, so that it stays a field of its own."""
    n = S.shape[0]
    G = S @ S.T
    d = np.diag(G)
    typical = float(d.max()) if n and d.max() > 0.0 else 1.0
    G = G + _REG * typical * np.eye(n)
    null = d < _NULL * typical
    G[null, null] += typical
    return np.linalg.cholesky(G)


def _procrustes(S_ref: np.ndarray, S: np.ndarray) -> Tuple[np.ndarray, float]:
    """Orthogonal ``R`` with ``R S ~ S_ref`` (towards the identity where undetermined), and the
    lowest cosine between the rows of ``R S`` and ``S_ref`` that carry a signature. For fields
    that are orthonormal in a metric of their own (``mode_basis_alignment``)."""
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


def _metric_procrustes(S_ref: np.ndarray, S: np.ndarray) -> Tuple[np.ndarray, float]:
    """``A`` with ``A S ~ S_ref``, and the lowest cosine between the rows of ``A S`` and ``S_ref``
    that carry a signature.

    The rows of a signature are not orthonormal: a section scales each mode to a unit largest
    displacement, and two modes of a pair with equal eigenvalues (every pair of a round tube)
    come out with different sizes. So the turn is orthogonal in the signatures' own metric,
    not in the amplitudes: with ``S S^T = L L^T`` and ``S_ref S_ref^T = L_r L_r^T``,
    ``A = L_r R L^-1`` with ``R = polar((L_r^-1 S_ref)(L^-1 S)^T)``. Where the two sets of
    fields span the same space this is the exact change of basis, whatever their scaling; where
    they do not it is the nearest that keeps every field. Towards the identity where undetermined.
    """
    n = S.shape[0]
    if n == 0:
        return np.eye(0), 1.0
    L_ref, L = _metric_root(S_ref), _metric_root(S)
    A = np.linalg.solve(L_ref, S_ref) @ np.linalg.solve(L, S).T
    U, _, Vt = np.linalg.svd(A + _REG * max(np.linalg.norm(A), 1e-300) * np.eye(n))
    turn = L_ref @ (U @ Vt) @ np.linalg.inv(L)
    turned = turn @ S
    nr = np.linalg.norm(S_ref, axis=1) * np.linalg.norm(turned, axis=1)
    big = nr > 1e-6 * max(nr.max(), 1e-300)
    cos = np.einsum("ij,ij->i", turned, S_ref)[big] / nr[big]
    return turn, float(cos.min()) if cos.size else 1.0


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
    return dataclasses.replace(sa, gbt_stiffness=0.5 * (K + K.T), gbt_mass=0.5 * (M + M.T), gbt_geometric=G,
                               gbt_moments=W, gbt_brazier=Bz)


def align_gbt_pair(reference, section, signatures=None) -> Tuple[object, dict]:
    """``section`` with its GBT bases turned to continue those of ``reference``.

    Both are ``SectionAnalysis`` objects with GBT matrices of the same sizes. Returns the
    turned section (``section`` itself when no turn is needed) and ``{"Rw", "Rm", "match"}``:
    the turns of the warping fields and of the modes (new fields ``A`` times the old; not
    rotations, see the module) and the worst cosine between the turned and the reference
    signatures. A match below ``MIN_MATCH`` is logged. ``signatures`` may pass
    ``(gbt_signature(reference), gbt_signature(section))`` already computed.
    """
    if _blocks(reference) != _blocks(section):
        raise ValueError("the two sections carry different numbers of GBT warping or distortional modes")
    (Sw_r, Sm_r), (Sw, Sm) = signatures if signatures is not None else (gbt_signature(reference),
                                                                        gbt_signature(section))
    size_r, size = _size(reference), _size(section)
    Rw, cw = _metric_procrustes(Sw_r / size_r, Sw / size)
    Rm, cm = _metric_procrustes(Sm_r / size_r, Sm / size)
    match = min(cw, cm)
    if match < MIN_MATCH:
        log.warning("GBT bases do not continue those of the reference section (match %.2f): "
                    "refine the elements or change the number of modes", match)
    out = section
    if not (np.allclose(Rw, np.eye(Rw.shape[0]), atol=1e-12) and np.allclose(Rm, np.eye(Rm.shape[0]), atol=1e-12)):
        out = rotate_gbt_basis(section, Rw, Rm)
    return out, {"Rw": Rw, "Rm": Rm, "match": match}
