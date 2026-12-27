"""GBT bases along a beam of changing sections, and taper and pretwist on GBT sections."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.gbt_alignment import (
    align_gbt_pair,
    gbt_signature,
    rotate_gbt_basis,
)
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, ThinWalledSectionAnalysis, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.taper import SectionTaper

E, NU = 70e9, 0.3


def box(b=0.3, h=0.3, t=2e-3, rho=0.0, n_sub=1):
    """Isotropic square box (as in 1d-fem's tests/test_gbt_cross_section_modes.py)."""
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: WallLaminate.isotropic(E, NU, t, rho=rho)},
                                     n_sub=n_sub)


def _orthogonal(n, seed):
    q, _ = np.linalg.qr(np.random.default_rng(seed).normal(size=(n, n)))
    return q


@pytest.fixture(scope="module")
def channel():
    """An unsymmetric section (no doubly symmetric modes): a box with one wall thicker."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, ThinWalledSectionAnalysis, MidlineWall
    from anisotropic_section_model.thin_walled.laminate import WallLaminate

    pts = {1: (-0.15, -0.06), 2: (0.15, -0.06), 3: (0.15, 0.06), 4: (-0.12, 0.06)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    lams = {1: WallLaminate.isotropic(70e9, 0.3, 2e-3), 2: WallLaminate.isotropic(70e9, 0.3, 3e-3)}
    tw = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), lams, hoop="restrained", n_sub=2)
    return SectionAnalysis.from_thin_walled(tw, gbt_modes=4)


def test_turning_the_bases_keeps_the_section_model(channel):
    p = channel.gbt_sv_modes
    r = rotate_gbt_basis(channel, _orthogonal(p, 1), _orthogonal(4, 2))
    np.testing.assert_allclose(np.linalg.eigvalsh(r.gbt_stiffness), np.linalg.eigvalsh(channel.gbt_stiffness),
                               rtol=1e-9, atol=1e-9 * np.abs(channel.gbt_stiffness).max())
    np.testing.assert_allclose(r.gbt_stiffness[:6, :6], channel.gbt_stiffness[:6, :6], rtol=1e-12)
    np.testing.assert_allclose(r.gbt_mass[:6, :6], channel.gbt_mass[:6, :6], rtol=1e-12)


def test_alignment_undoes_a_turn_swap_and_sign_flip(channel):
    p = channel.gbt_sv_modes
    Rm = np.eye(4)[[1, 0, 2, 3]]
    Rm[2] *= -1.0                                       # modes 1 and 2 swapped, mode 3 flipped
    turned = rotate_gbt_basis(channel, _orthogonal(p, 3), Rm)
    out, info = align_gbt_pair(channel, turned)
    np.testing.assert_allclose(out.gbt_stiffness, channel.gbt_stiffness, atol=1e-6 * np.abs(channel.gbt_stiffness).max())
    np.testing.assert_allclose(out.gbt_mass, channel.gbt_mass, atol=1e-6 * np.abs(channel.gbt_mass).max())
    assert info["match"] > 0.999
    Sw, Sm = gbt_signature(out)
    Sw0, Sm0 = gbt_signature(channel)
    np.testing.assert_allclose(Sm, Sm0, atol=1e-6)


def test_pair_alignment_of_a_section_with_itself_and_of_unlike_sections(channel):
    same, info = align_gbt_pair(channel, channel)
    assert same is channel and info["match"] > 0.999999
    with pytest.raises(ValueError, match="different numbers"):
        align_gbt_pair(channel, SectionAnalysis.from_thin_walled(box(), gbt_modes=2))


def test_alignment_is_the_same_in_any_consistent_sign_convention(channel):
    """Re-signing kappa_y on both sections (as a beam code does for its elements) gives the same turn."""
    import dataclasses

    p = channel.gbt_sv_modes
    turned = rotate_gbt_basis(channel, _orthogonal(p, 5), _orthogonal(4, 6))

    def flip(sa):
        s = np.ones(sa.gbt_stiffness.shape[0])
        s[1] = -1.0
        return dataclasses.replace(sa, gbt_stiffness=s[:, None] * sa.gbt_stiffness * s[None, :], gbt_moments=None)

    _, info = align_gbt_pair(dataclasses.replace(channel, gbt_moments=None),
                             dataclasses.replace(turned, gbt_moments=None))
    _, info_f = align_gbt_pair(flip(channel), flip(turned))
    np.testing.assert_allclose(info_f["Rm"], info["Rm"], atol=1e-10)
    np.testing.assert_allclose(info_f["Rw"], info["Rw"], atol=1e-10)


def test_taper_and_pretwist_reach_the_gbt_stiffness(channel):
    t = SectionTaper(np.array([[1e6, 2e5], [3e4, -1e4], [5e3, 2e4]]), np.array([[4e5, 1e4], [1e4, 3e5]]))
    for new in (channel.with_taper(t), channel.with_pretwist(0.05)):
        dg = new.gbt_stiffness - channel.gbt_stiffness
        ds = new.stiffness - channel.stiffness
        np.testing.assert_allclose(dg[:6, :6], ds, rtol=1e-12, atol=1e-9 * np.abs(ds).max())
        assert not np.any(dg[6:, :]) and not np.any(dg[:, 6:])


def test_prismatic_beam_needs_no_turn():
    sa = SectionAnalysis.from_thin_walled(box(0.3, 0.2, 2e-3, n_sub=2), gbt_modes=2)
    out, info = align_gbt_pair(sa, sa)
    assert out is sa and np.allclose(info["Rm"], np.eye(2))


def _tube(a, b, n=16, t=4e-3, radius=0.5):
    """A polygon tube on an ellipse of half-axes ``a`` and ``b`` times ``radius``."""
    phi = 2.0 * np.pi * np.arange(n) / n
    pts = {k + 1: (a * radius * np.cos(p), b * radius * np.sin(p)) for k, p in enumerate(phi)}
    walls = [MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 1) for k in range(n)]
    tw = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: WallLaminate.isotropic(E, NU, t, rho=2700.0)})
    return SectionAnalysis.from_thin_walled(tw, gbt_modes=2)


def test_modes_of_unequal_size_are_turned_exactly():
    """The two ovalising modes of a round tube have one eigenvalue, and each is scaled to a unit
    largest displacement, so on an ellipse 0.1 % out of round they are the round tube's turned by
    an angle and of other sizes. Turned to the round tube's they are the same fields again: the
    mode blocks of the stiffness and the mass agree. An orthogonal turn left them 3 % apart
    (GB-012)."""
    round_tube, ellipse = _tube(1.0, 1.0), _tube(1.001, 0.999)
    assert round_tube.gbt_sv_modes == 2 and ellipse.gbt_sv_modes == 3
    Sm0 = gbt_signature(round_tube)[1]
    K0, _ = round_tube.gbt_matrices(2)
    own = ellipse.gbt_matrices(2)[0][-2:, -2:]
    assert np.abs(np.diag(own) / np.diag(K0[-2:, -2:]) - 1.0).max() > 0.02      # other sizes, as built
    # the mode block alone: the two sections have different numbers of warping fields
    from anisotropic_section_model.gbt_alignment import _metric_procrustes, _size

    Rm, match = _metric_procrustes(Sm0 / _size(round_tube), gbt_signature(ellipse)[1] / _size(ellipse))
    assert match > 0.999
    assert not np.allclose(Rm @ Rm.T, np.eye(2), atol=1e-3)                     # not a rotation
    turned = rotate_gbt_basis(ellipse, np.eye(3), Rm)
    np.testing.assert_allclose(turned.gbt_matrices(2)[0][-2:, -2:], K0[-2:, -2:], rtol=5e-3,
                               atol=1e-4 * K0[-1, -1])
    np.testing.assert_allclose(gbt_signature(turned)[1] / _size(ellipse), Sm0 / _size(round_tube), atol=5e-3)


def test_fields_with_many_waves_have_a_signature():
    """A mode with several waves round the section has few moments of degree up to 3; the
    harmonics of the angle about the centre tell it from its neighbours."""
    tube = _tube(1.0, 1.0)
    tw_modes = SectionAnalysis.from_thin_walled(
        ThinWalledSectionAnalysis(
            MidlineGeometry({k + 1: (0.5 * np.cos(p), 0.5 * np.sin(p)) for k, p in
                             enumerate(2.0 * np.pi * np.arange(16) / 16)},
                            [MidlineWall(k + 1, k + 1, (k + 1) % 16 + 1, 1) for k in range(16)]),
            {1: WallLaminate.isotropic(E, NU, 4e-3)}), gbt_modes=6)
    assert tube.gbt_moments.shape[1] == 120
    Sm = gbt_signature(tw_modes)[1][:, :120]            # the modes' displacements
    low = np.linalg.norm(Sm.reshape(6, 3, 40)[:, :, :10], axis=(1, 2))
    full = np.linalg.norm(Sm, axis=1)
    assert (low[2:] < 0.6 * full[2:]).all()             # the n = 3 and n = 4 pairs
    gram = Sm @ Sm.T
    d = np.sqrt(np.diag(gram))
    assert np.linalg.cond(gram / np.outer(d, d)) < 50.0
