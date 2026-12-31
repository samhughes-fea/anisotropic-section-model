"""The signs of the GBT modes and warping fields do not depend on round-off."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model._mode_sign import leading_entry, mode_signs
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import (CrossSectionModes, MidlineGeometry, MidlineWall,
                                                   ThinWalledSectionAnalysis, WallLaminate)

LAMINATES = {1: WallLaminate.isotropic(70e9, 0.3, 2e-3)}


def _box(noise: float, seed: int) -> MidlineGeometry:
    """A box whose modes hold their largest value at several corners, with opposite signs."""
    shift = noise * np.random.default_rng(seed).standard_normal((4, 2))
    corners = np.array([(-0.15, -0.06), (0.15, -0.06), (0.15, 0.06), (-0.15, 0.06)]) + shift
    return MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(corners)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % 4 + 1, 1) for i in range(4)])


def _thin(g):
    cm = CrossSectionModes(ThinWalledSectionAnalysis(g, LAMINATES))
    return cm._modes[1][:, :5], cm._check_warping(7 - cm.n_sv_warping)


def _solid(g):
    mesh = SectionMesh.from_thin_walled(g, LAMINATES, elements_along=8)
    return (SolidCrossSectionModes(SolidSectionAnalysis(mesh), max_modes=6)._modes[1],)


@pytest.mark.parametrize("fields", [_thin, _solid])
def test_moving_a_symmetric_section_by_round_off_turns_no_mode_round(fields):
    still = fields(_box(0.0, 0))
    for seed in range(1, 5):
        for X, Y in zip(still, fields(_box(1e-14, seed))):
            cosine = np.einsum("ik,ik->k", X, Y) / np.linalg.norm(X, axis=0) / np.linalg.norm(Y, axis=0)
            assert np.all(cosine > 0.999), cosine


def test_the_largest_entry_decides_where_there_is_no_tie():
    x = np.array([[0.5, -0.9, 1.0], [-1.0, 0.99999, 0.2]]).T
    assert [leading_entry(np.abs(c)) for c in x.T] == [2, 0]
    np.testing.assert_array_equal(mode_signs(x), [1.0, -1.0])


def test_the_first_of_the_tied_entries_decides():
    for noise in (-1e-12, 0.0, 1e-12):
        np.testing.assert_array_equal(mode_signs(np.array([[0.1], [-1.0], [1.0 + noise]])), [-1.0])
