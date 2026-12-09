"""Warping modes of a thin circular tube: the Saint-Venant basis keeps no round-off (GB-004)."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

E, NU, T, R = 70e9, 0.3, 2e-3, 0.1


def tube(n):
    th = 2 * np.pi * np.arange(n) / n
    pts = {k + 1: (R * np.cos(a), R * np.sin(a)) for k, a in enumerate(th)}
    walls = [MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 1) for k in range(n)]
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: WallLaminate.isotropic(E, NU, T)})


@pytest.mark.parametrize("n", [32, 64, 128])
def test_tube_shear_lag_pair_stays_whole(n):
    """A tube has no torsional warping and (as the polygon refines) no shear warping, so
    the Saint-Venant basis is the two flexural fields at every segment count, and the
    n = 2 shear-lag modes come out as an equal pair at (A66 / A11) (2 / R)^2 (hoop force
    released: A11 = E t, A66 = G t)."""
    m = CrossSectionModes(tube(n))
    assert m.n_sv_warping == 2
    mu = m.warping_eigenvalues[m.n_sv_warping:m.n_sv_warping + 2]
    exact = 1.0 / (2.0 * (1.0 + NU)) * (2.0 / R) ** 2
    assert mu == pytest.approx([exact, exact], rel=5e-3)
