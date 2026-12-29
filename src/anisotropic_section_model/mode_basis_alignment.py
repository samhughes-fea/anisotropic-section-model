"""Consistent mode bases on a beam whose sections change along it.

``LinearGeneralisedModeBeamElement3D`` (1d-fem) shares the amplitudes ``q`` of a mode basis
(``solid.mode_basis``) between neighbouring elements, so on a beam with a different section
per element (a tapered blade, a section per element) the ``k``-th field of one section must
be the continuation of the ``k``-th field of the next. Each section builds its own basis:
the Saint-Venant warping fields come from an orthonormalisation, the spectral fields are
eigenvectors in order of decay with arbitrary sign (and, for a complex pair, an arbitrary
phase within their plane), and the solid-GBT modes are eigenmodes in order. Between two
close sections a field can change sign, two can swap places where their decay rates cross,
and a pair can turn within its plane.

``align_mode_basis`` turns one section's basis to continue a reference section's (its
neighbour along the beam). Which section is whose neighbour is the beam code's business:
1d-fem walks its elements and calls the pair function (section contract,
``docs/d/D10_package_boundary.md``). The first six fields, the plane-section motions, are
already continuous and stay. The non-rigid fields are turned by the orthogonal matrix ``R``
that best maps the section's signatures onto the reference's, ``R = polar(S_ref S^T)``
(orthogonal Procrustes), as ``gbt_alignment.align_gbt_pair`` does for the GBT modes. A
signature row holds the moments of one field over its section (``ModeBasis.moments``), which
are continuous along a smoothly varying beam and need no common mesh. A rotation changes the
basis, not its span, so each section's own model is unchanged; only the meaning of the
shared amplitudes is made the same on both sides of a node.

``R`` is regularised towards the identity, so a field whose signature vanishes keeps its own
place. A match below ``MIN_MATCH`` (the cosine between a turned and the reference's
signature) is reported: the two bases then do not continue each other (a mode that leaves
the kept set between the two stations, say), and the element mesh should be refined or the
number of modes changed.

The public functions are ``align_mode_basis`` and ``mode_basis_signature``.
"""

from __future__ import annotations

import dataclasses
import logging
from typing import Any, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.gbt_alignment import _procrustes

__all__ = ["MIN_MATCH", "align_mode_basis", "mode_basis_signature"]

log = logging.getLogger(__name__)

#: lowest cosine between a turned signature row and the reference's before it is reported
MIN_MATCH = 0.9


def _basis(obj) -> Any:
    mb = getattr(obj, "mode_basis", obj)
    if mb is None or not hasattr(mb, "rotated"):
        raise ValueError("expected a ModeBasis or a SectionAnalysis that carries one (mode_basis=)")
    return mb


def mode_basis_signature(basis) -> npt.NDArray[np.float64]:
    """``S`` (n - 6, k): one row per non-rigid field of ``basis`` (a ``ModeBasis`` or a
    ``SectionAnalysis`` with one). The rows are the fields' ``moments`` when the basis carries
    them; otherwise the fields' couplings with the plane-section motions in the stiffness
    and the mass, which continue along a smooth beam too but say less: they pin the
    Saint-Venant warping fields of a beam basis, not decaying fields, whose couplings with
    the rigid motions are near zero. ``solid_mode_basis`` always fills ``moments``."""
    mb = _basis(basis)
    if mb.moments is not None:
        return np.asarray(mb.moments, dtype=np.float64)[6:]
    n = mb.n
    K, M = mb.stiffness, mb.mass
    k6 = max(float(np.linalg.norm(K[:6, :6])), 1e-300)
    m6 = max(float(np.linalg.norm(M[:6, :6])), 1e-300)
    return np.hstack([K[6:n, :6], K[6:n, n:n + 6], K[n + 6:, :6], K[n + 6:, n:n + 6],
                      M[6:, :6] * (k6 / m6)]) / k6


def align_mode_basis(reference, section) -> Tuple[Any, dict]:
    """``section`` with its mode basis turned to continue ``reference``'s.

    Both are ``ModeBasis`` objects, or ``SectionAnalysis`` objects carrying one
    (``mode_basis``), with the same number of fields, in the same frame. Returns the turned
    ``section`` (the same type; ``section`` itself when no turn is needed) and
    ``{"R", "transform", "match"}``: the turn of the non-rigid fields, the map of the
    amplitudes ``q_new = transform q`` (``blockdiag(I_6, R)``) and the worst cosine between
    the turned and the reference signatures. A match below ``MIN_MATCH`` is logged.
    """
    ref, mb = _basis(reference), _basis(section)
    if ref.n != mb.n:
        warping = [sum(lab.kind == "gbt_warping" for lab in b.labels) for b in (ref, mb)]
        hint = (f": they have {warping[0]} and {warping[1]} axial warping fields, so build both with "
                f"n_warping={min(warping)} (mode_basis_warping= of SectionAnalysis.from_solid)"
                if warping[0] != warping[1] else "")
        raise ValueError(f"the two bases carry different numbers of fields ({ref.n} and {mb.n}){hint}")
    if ref.frame != mb.frame:
        raise ValueError(f"the two bases are in different frames ({ref.frame} and {mb.frame})")
    S_ref, S = mode_basis_signature(ref), mode_basis_signature(mb)
    if S_ref.shape != S.shape:
        raise ValueError("the two bases carry signatures of different kinds (moments on one only)")
    R, match = _procrustes(S_ref, S)
    if match < MIN_MATCH:
        log.warning("mode bases do not continue that of the reference section (match %.2f): "
                    "refine the elements or change the number of modes", match)
    transform = np.eye(mb.n)
    transform[6:, 6:] = R
    out = section
    if not np.allclose(R, np.eye(R.shape[0]), atol=1e-12):
        turned = mb.rotated(R)
        out = turned if section is mb else dataclasses.replace(section, mode_basis=turned)
    return out, {"R": R, "transform": transform, "match": match}
