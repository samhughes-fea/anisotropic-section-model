"""Decay rates of beam bases against the exact spectrum (``gbt_decay_rates``,
``benscoter_decay_rates``, ``SectionSpectrum.compare``; P3, #212)."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import (SectionMesh, SectionSpectrum, SolidSectionAnalysis,
                                             benscoter_decay_rates, gbt_decay_rates)
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from laminate_constitutive_model import Laminate, create_default_library

BEAM = np.diag([2e9, 5e6, 3e6, 4e8, 4e8, 1e5])         # EA, EIy, EIz, GA, GA, GJ


def test_benscoter_rate_of_a_decoupled_section():
    """GJ theta'^2 + K_d (psi - theta')^2 + EI_w psi'^2: lambda^2 = GJ K_d / (EI_w (GJ + K_d))."""
    GJ, Kd, EIw = 1e5, 3e5, 2e3
    K = np.zeros((8, 8))
    K[:6, :6] = BEAM
    K[5, 5], K[6, 6], K[7, 7] = GJ, Kd, EIw
    rates = benscoter_decay_rates(K, scale=0.3)
    assert rates.size == 1
    assert rates[0] == pytest.approx(-np.sqrt(GJ * Kd / (EIw * (GJ + Kd))), rel=1e-10)


def test_gbt_rates_of_one_decoupled_mode():
    """C a''^2 + D a'^2 + B a^2: C lambda^4 - D lambda^2 + B = 0."""
    C, D, B = 2.0, 3.0, 50.0
    m, p = 1, 1
    K = np.zeros((6 + 2 * p + 3 * m,) * 2)
    K[:6, :6] = BEAM
    K[6, 6], K[7, 7] = 1e6, 1e8                    # b' and b of one warping mode
    K[8, 8], K[9, 9], K[10, 10] = C, D, B
    rates = gbt_decay_rates(K, m, scale=0.5)
    exact = np.roots([C, 0.0, -D, 0.0, B])
    exact = exact[exact.real < 0]
    warp = -np.sqrt(1e8 / 1e6)
    assert np.min(np.abs(rates - warp)) < 1e-10 * abs(warp)
    for lam in exact:
        assert np.min(np.abs(rates - lam)) < 1e-10 * abs(lam)
    assert rates.size == 3
    assert np.all(np.diff(rates.real) <= 1e-12)    # slowest first


def test_gbt_rates_refuse_a_wrong_mode_count():
    with pytest.raises(ValueError):
        gbt_decay_rates(np.eye(11), 2)
    with pytest.raises(ValueError):
        benscoter_decay_rates(np.eye(7))


def test_benscoter_gives_the_slowest_mode_of_an_i_section():
    """Vlasov's restrained torsion: Benscoter from the 2D section within 1e-3 of the exact mode."""
    pts = {1: (-0.05, -0.1), 2: (0.0, -0.1), 3: (0.05, -0.1), 4: (-0.05, 0.1), 5: (0.0, 0.1), 6: (0.05, 0.1)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1),
             MidlineWall(5, 2, 5, 1)]
    al = WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("Al-6061-T6"), [0], 2e-3))
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: al},
                                                           elements_along=8, rows_per_ply=1))
    s = SectionSpectrum(an, n_modes=2)
    cmp = s.compare(benscoter_decay_rates(an.benscoter_stiffness, s.length))
    assert len(cmp) == len(s.eigenvalues)
    lam, model, err = cmp[0]
    assert lam == s.eigenvalues[0] and model is not None
    assert err < 1e-3
    assert s.compare([])[0][1] is None
