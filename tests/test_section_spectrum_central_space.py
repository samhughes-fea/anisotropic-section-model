"""The central space of ``SectionSpectrum`` on sections where the Jordan-chain build failed (SM-017).

A thin composite box meshed through its plies, four elements along each wall: the old
build grew the central space chain by chain from the rigid motions with a rank tolerance
and found 29 to 39 dimensions instead of 12, so the projected pencil was zero and no
decaying mode came out. The space is now read off the section's own Saint-Venant solution.
"""

from __future__ import annotations

import numpy as np
import pytest
import scipy.linalg as sla

from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from laminate_constitutive_model import Laminate, create_default_library


def _box(angles, along=4, w=0.4, h=0.2):
    pts = {1: (0.0, 0.0), 2: (w, 0.0), 3: (w, h), 4: (0.0, h)}
    walls = [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]
    ply = create_default_library().get("T300/5208")
    lam = WallLaminate.from_laminate(Laminate.from_angles(ply, angles, 0.25e-3))
    mesh = SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=along, rows_per_ply=1)
    return SolidSectionAnalysis(mesh)


def _dense_decaying(s):
    """Every decaying eigenvalue of the section, from the dense pencil (no central space removed)."""
    E, G, M = (m.toarray() for m in s._ops)
    c = np.abs(E).sum(axis=1).max()                     # scaled, or round-off swamps the slow roots
    E, G, M = E / c, G / c, M / c
    n = s.n
    I, Z = np.eye(n), np.zeros((n, n))
    mu = sla.eigvals(np.block([[Z, I], [E, G]]), np.block([[I, Z], [Z, M]]))
    mu = mu[np.isfinite(mu)]
    mu = mu[(np.abs(mu) > 5e-2) & (mu.real < 0)]          # the 12 central ones scatter within 1e-2 of 0
    return mu / s.length


@pytest.mark.parametrize("angles", [[45, -45, -45, 45], [30, 30, 30, 30]], ids=["balanced", "CUS"])
def test_central_space_of_a_thin_composite_box_is_twelve_dimensional(angles):
    an = _box(angles)
    s = SectionSpectrum(an, n_modes=6)
    assert s.central_basis.shape[1] == 12
    F = an.flexibility
    assert np.abs(s.central_flexibility - F).max() <= 1e-10 * np.abs(F).max()
    lam = s.eigenvalues
    assert lam.size == 6
    dense = _dense_decaying(s)
    slowest = dense[np.argsort(np.abs(dense.real))][:6]
    # the slow distortion pair (Re ~ Im, a beam on an elastic foundation) to 1e-5: the root is
    # conditioned at about 1e-6 here (ARPACK, the dense solve and a Newton polish of either
    # differ by 3e-7 to 9e-7, and by 2e-6 on another BLAS), so 1e-6 sat on its round-off; a
    # faster real root converges in ARPACK to 1e-4
    assert np.min(np.abs(dense - lam[0])) <= 1e-5 * abs(lam[0])
    for x in lam:
        assert np.min(np.abs(dense - x)) <= 1e-3 * abs(x)
    assert np.abs(np.sort(np.abs(lam.real)) - np.sort(np.abs(slowest.real))).max() <= 1e-3 * np.abs(lam).max()


def test_straight_central_space_is_spanned_by_the_zero_rate_generator():
    """The straight section's central states ``[R, W] y`` and ``[R, W] A y`` with ``A`` nilpotent."""
    s = SectionSpectrum(_box([45, -45, -45, 45], along=1), n_modes=2)
    assert s.central_generator is None
    A = s._generator
    assert np.abs(np.linalg.matrix_power(A, 4)).max() <= 1e-12 * np.abs(A).max() ** 4
