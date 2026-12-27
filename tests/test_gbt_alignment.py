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


def _tube(oval=0.0, towards=0.0, n=16, t=4e-3, radius=0.5):
    """A polygon tube, a share ``oval`` out of round with its long axis at the angle ``towards``."""
    phi = 2.0 * np.pi * np.arange(n) / n
    r = radius * (1.0 + oval * np.cos(2.0 * (phi - towards)))
    pts = {k + 1: (r[k] * np.cos(p), r[k] * np.sin(p)) for k, p in enumerate(phi)}
    walls = [MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 1) for k in range(n)]
    tw = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: WallLaminate.isotropic(E, NU, t, rho=2700.0)})
    return SectionAnalysis.from_thin_walled(tw, gbt_modes=2)


def test_modes_of_unequal_size_are_turned_exactly():
    """The two ovalising modes of a nearly round tube have nearly one eigenvalue, and each is scaled
    to a unit largest displacement, so on a tube 0.1 % out of round towards another angle they are
    the first tube's turned by an angle and of other sizes. Turned to the first tube's they are the
    same fields again: the mode blocks of the stiffness agree and the modes agree at the walls'
    points. A rotation fitted to moments left them 3 % apart (GB-012)."""
    one, other = _tube(0.001, 0.0), _tube(0.001, 0.5)
    K0 = one.gbt_matrices(2)[0][-2:, -2:]
    own = other.gbt_matrices(2)[0][-2:, -2:]
    assert np.abs(np.diag(own) / np.diag(K0) - 1.0).max() > 0.01              # other sizes, as built
    turned, info = align_gbt_pair(one, other)
    assert not np.allclose(info["Rm"] @ info["Rm"].T, np.eye(2), atol=1e-3)     # not a rotation
    np.testing.assert_allclose(turned.gbt_matrices(2)[0][-2:, -2:], K0, rtol=5e-3, atol=2e-3 * K0[-1, -1])
    np.testing.assert_allclose(turned.gbt_shapes["at"]["values"], one.gbt_shapes["at"]["values"], atol=5e-3)


def test_a_section_without_shapes_is_turned_by_its_moments(channel):
    """A section that carries no fields at wall points (a 2D section, or one built before them)
    falls back to the rotation fitted to moments."""
    import dataclasses

    bare = dataclasses.replace(channel, gbt_shapes=None)
    Rm = np.eye(4)[[1, 0, 2, 3]]
    out, info = align_gbt_pair(bare, rotate_gbt_basis(bare, np.eye(bare.gbt_sv_modes), Rm))
    np.testing.assert_allclose(info["Rm"] @ info["Rm"].T, np.eye(4), atol=1e-9)
    np.testing.assert_allclose(out.gbt_stiffness, bare.gbt_stiffness, atol=1e-6 * np.abs(bare.gbt_stiffness).max())


def test_turning_a_basis_turns_its_shapes(channel):
    R = _orthogonal(4, 5)
    r = rotate_gbt_basis(channel, np.eye(channel.gbt_sv_modes), R)
    np.testing.assert_allclose(r.gbt_shapes["at"]["values"], channel.gbt_shapes["at"]["values"] @ R.T)
    np.testing.assert_array_equal(r.gbt_shapes["at"]["points"], channel.gbt_shapes["at"]["points"])


def test_a_field_with_no_counterpart_keeps_its_size():
    """Where a web ends, a field of the reference has no counterpart in the section. Least squares
    shrinks the field fitted to it, and a section turned by a shrunk field is softer than it is: a
    blade then had a vibration mode a shell model does not have (GB-012). The fit keeps the inner
    products of the reference's fields, and is the exact change of basis where there is one."""
    from anisotropic_section_model.gbt_alignment import _isometry

    rng = np.random.default_rng(4)
    A, X0 = rng.normal(size=(60, 3)), rng.normal(size=(3, 3))
    np.testing.assert_allclose(_isometry(A, A @ X0), X0, atol=1e-10)
    B = np.column_stack([(A @ X0)[:, :2], rng.normal(size=60)])          # the third has no counterpart
    X = _isometry(A, B)
    np.testing.assert_allclose((A @ X).T @ (A @ X), B.T @ B, rtol=1e-9)
    shrunk = A @ np.linalg.lstsq(A, B, rcond=None)[0]
    assert np.linalg.norm(shrunk[:, 2]) < 0.5 * np.linalg.norm(B[:, 2])


def test_elements_of_a_tapered_box_join_at_the_station_they_share():
    """Two elements of a box whose depth falls along it, each built with its neighbours. The second
    holds the first's middle in its own points, turned as its matrices assume, and its modes are
    fitted to the first's there: at the same points of the walls, whatever the walls' proportions.
    Moments of the two outlines, each scaled to its own extent, weigh the walls differently."""
    step = 0.25

    def section(x):
        cuts = [box(0.3, 0.3 - 0.1 * (x + k * step)) for k in (-2, -1, 0, 1, 2)]
        return SectionAnalysis.from_thin_walled(cuts[2], gbt_modes=3, gbt_step=step,
                                                gbt_neighbours=[cuts[k] for k in (0, 1, 3, 4)])

    first, second = section(0.5), section(1.0)
    assert set(second.gbt_shapes) == {"at", "before", "after"}
    np.testing.assert_allclose(second.gbt_shapes["before"]["points"], first.gbt_shapes["at"]["points"], atol=1e-12)
    turned, info = align_gbt_pair(first, second)
    assert info["match"] > 0.99
    here = turned.gbt_shapes["before"]["values"]
    np.testing.assert_allclose(here, first.gbt_shapes["at"]["values"], atol=0.05 * np.abs(here).max())
