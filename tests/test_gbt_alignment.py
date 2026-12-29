"""GBT bases along a beam of changing sections, and taper and pretwist on GBT sections."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from anisotropic_section_model.gbt_alignment import align_gbt_pair, gbt_signature, metric_turn, rotate_gbt_basis
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, ThinWalledSectionAnalysis, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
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


# ---------------------------------------------------------------- modes of unequal size (D6 GB-012)
def _tube(out_of_round=1e-3, axis=0.0, radius=0.5, n=16):
    """A polygon tube on an ellipse whose long axis stands at ``axis``."""
    phi = 2.0 * np.pi * np.arange(n) / n
    turn = np.array([[np.cos(axis), -np.sin(axis)], [np.sin(axis), np.cos(axis)]])
    xy = radius * turn @ np.diag([1.0 + out_of_round, 1.0 - out_of_round]) @ turn.T @ np.array([np.cos(phi), np.sin(phi)])
    walls = [MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 1) for k in range(n)]
    return ThinWalledSectionAnalysis(MidlineGeometry({k + 1: tuple(xy[:, k]) for k in range(n)}, walls),
                                     {1: WallLaminate.isotropic(E, NU, 4e-3, rho=2700.0)}, hoop="restrained")


def test_the_turn_is_the_exact_change_of_basis_where_two_sets_of_fields_span_one_space():
    rng = np.random.default_rng(3)
    S = rng.normal(size=(4, 30))
    B = rng.normal(size=(4, 4)) + 2.0 * np.eye(4)
    A, match = metric_turn(S, B @ S)
    np.testing.assert_allclose(A @ B, np.eye(4), atol=1e-7)
    assert match > 1.0 - 1e-9
    # a field of nothing stays one of its own, and a field the neighbour lacks does not blow up
    S0 = np.vstack([S, np.zeros(30)])
    A, match = metric_turn(S0, S0[[1, 0, 2, 3, 4]])
    np.testing.assert_allclose(A, np.eye(5)[[1, 0, 2, 3, 4]], atol=1e-7)
    Q = np.linalg.qr(rng.normal(size=(30, 5)))[0].T
    A, match = metric_turn(Q[:4], Q[[0, 1, 2, 4]])
    assert np.linalg.norm(A, 2) < 1.001 and match < 0.1


def test_modes_of_unequal_size_are_turned_exactly():
    """The ovalising pair of a tube hardly out of round, its long axis at 0 and at 37 degrees: the same two
    fields, at another angle and in other sizes. Turned, the pair has the reference's stiffness; an
    orthogonal turn left it 3 % off."""
    a, b = (SectionAnalysis.from_thin_walled(_tube(axis=x), gbt_modes=2) for x in (0.0, np.radians(37.0)))
    out, info = align_gbt_pair(a, b)
    Rm = info["Rm"]
    assert np.abs(Rm @ Rm.T - np.eye(2)).max() > 5e-3                       # it re-scales
    K0, K1 = a.gbt_stiffness[-2:, -2:], out.gbt_stiffness[-2:, -2:]
    np.testing.assert_allclose(K1, K0, atol=5e-3 * np.abs(K0).max())
    U, _, Vt = np.linalg.svd(a.gbt_ends[1].motion.T @ b.gbt_ends[0].motion)
    orthogonal = U @ Vt @ b.gbt_stiffness[-2:, -2:] @ (U @ Vt).T
    assert np.abs(orthogonal - K0).max() > 1e-2 * np.abs(K0).max()


def test_fields_with_many_waves_have_a_signature():
    """The pairs of three and four waves have few moments of degree up to 3; the harmonics of the angle
    tell them apart, so sections drawn on different walls can be compared."""
    sa = SectionAnalysis.from_thin_walled(_tube(), gbt_modes=6)
    Sm = gbt_signature(sa)[1][:, :120]
    size = np.linalg.norm(Sm, axis=1)
    low = np.linalg.norm(Sm.reshape(6, 3, 40)[:, :, :10], axis=(1, 2))
    assert (low[2:] < 0.6 * size[2:]).all()
    assert np.linalg.cond(Sm @ Sm.T / np.outer(size, size)) < 50.0


def _laminated_box(s, split=False, web=True):
    """Two-cell laminated box at ``s`` in 0..1 along a beam: the depth goes down by 75 %, the width stays.
    ``split`` draws one cap as two walls, with a point at its middle; without ``web`` it has one cell."""
    from laminate_constitutive_model import Ply

    from anisotropic_section_model.thin_walled.laminate import card_from_constants

    card = card_from_constants(130e9, 9e9, 5e9, 0.3, 5e9, 3.5e9, 1600.0)
    cap = [20, 20, 0, 0, 0, 0, 20, 20]
    lams = {1: WallLaminate([Ply(card, 1.25e-3, a) for a in cap]), 2: WallLaminate([Ply(card, 1.25e-3, -a) for a in cap]),
            3: WallLaminate([Ply(card, 1.25e-3, a) for a in (45, -45, -45, 45)])}
    s, points = min(max(s, 0.0), 1.0), [(-0.6, -0.15), (-0.12, -0.3), (0.6, -0.24), (0.6, 0.24), (-0.12, 0.3), (-0.6, 0.15)]
    pts = {i + 1: (y, z * (1.0 - 0.75 * s)) for i, (y, z) in enumerate(points)}
    walls = [MidlineWall(*w) for w in ((1, 1, 2, 2), (2, 2, 3, 2), (3, 3, 4, 3), (4, 4, 5, 1), (5, 5, 6, 1), (6, 6, 1, 3),
                                       (7, 2, 5, 3))]
    if not web:
        walls = walls[:6]
    if split:
        pts[7] = (0.5 * (pts[4][0] + pts[5][0]), 0.5 * (pts[4][1] + pts[5][1]))
        walls[3:4] = [MidlineWall(4, 4, 7, 1), MidlineWall(8, 7, 5, 1)]
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), lams, hoop="restrained", n_sub=2)


def _elements(n, length=10.0, modes=6, split=False, web=True):
    cuts = [_laminated_box(k / (2 * n), split, web) for k in range(2 * n + 1)]
    at = lambda k: cuts[min(max(k, 0), 2 * n)]                                            # noqa: E731
    return [SectionAnalysis.from_thin_walled(at(k), gbt_modes=modes, gbt_neighbours=[at(k + o) for o in (-2, -1, 1, 2)],
                                             gbt_step=0.5 * length / n) for k in range(1, 2 * n, 2)]


@pytest.fixture(scope="module")
def box_elements():
    return _elements(8)


@pytest.mark.parametrize("backwards", [False, True])
def test_tapered_elements_are_joined_without_drift(box_elements, backwards):
    """At every node of a tapered beam the two elements' fields are one field, whichever way the
    beam code walks: no part of a mode is lost over the span (0.2 of one with a re-scaling turn between
    the middles of the elements)."""
    walk = box_elements[::-1] if backwards else box_elements
    turned = [walk[0]]
    for s in walk[1:]:
        out, info = align_gbt_pair(turned[-1], s)
        assert info["match"] > 0.99
        turned.append(out)
    for a, b in zip(turned[:-1], turned[1:]):
        a, b = (b, a) if backwards else (a, b)
        np.testing.assert_allclose(b.gbt_ends[0].motion, a.gbt_ends[1].motion, atol=1e-7)
        np.testing.assert_allclose(b.gbt_ends[0].warping, a.gbt_ends[1].warping, atol=1e-7)


def test_elements_drawn_on_different_walls_are_joined_by_their_moments():
    """Two elements of the tapered box, the second with one cap drawn as two walls. At the station they
    share the two hold the same section on different points, so their fields cannot be compared point
    by point and are compared by their moments there. The second element comes out as it does when it
    is drawn on the first one's walls and joined point by point: the warping fields within 2 %, the
    modes within 6 % (untouched, its modes are 50 % off: other signs and sizes)."""
    plain, split = _elements(8, modes=3), _elements(8, modes=3, split=True)
    for k in (0, 5):
        assert not plain[k].gbt_ends[1].same_points(split[k + 1].gbt_ends[0])
        by_points, _ = align_gbt_pair(plain[k], plain[k + 1])
        by_moments, info = align_gbt_pair(plain[k], split[k + 1])
        assert info["match"] > 0.99
        n = 6 + 2 * by_points.gbt_sv_modes
        d = np.sqrt(np.abs(np.diag(by_points.gbt_stiffness)))
        off = np.abs(by_moments.gbt_stiffness - by_points.gbt_stiffness) / np.outer(d, d)
        assert off[:6, :6].max() < 1e-3 and off[6:n, 6:n].max() < 0.02 and off[n:, n:].max() < 0.06
        assert (np.abs(split[k + 1].gbt_stiffness - by_points.gbt_stiffness) / np.outer(d, d))[n:, n:].max() > 0.3


@pytest.mark.parametrize("starts, met", [(True, 3), (False, 4)])
def test_where_a_web_starts_or_ends_the_fields_that_continue_are_joined(starts, met, caplog):
    """Two elements of the tapered box, one with its web and one without: the walls truly differ, as
    where a blade's web starts or ends. The six modes of the two do not span each other, so no turn
    joins them all and the match is low, which is reported. The turn stays bounded, each turned field
    has the size of the one it stands for, and the modes that do continue (three where the web starts,
    four where it ends) are joined to their own."""
    from anisotropic_section_model.gbt_alignment import MIN_MATCH, _blocks, _moment_rows

    webbed, plain = _elements(8), _elements(8, web=False)
    reference, section = (plain[3], webbed[4]) if starts else (webbed[3], plain[4])
    assert reference.gbt_sv_modes == section.gbt_sv_modes
    with caplog.at_level("WARNING"):
        turned, info = align_gbt_pair(reference, section)
    assert info["match"] < MIN_MATCH and "starts or ends" in caplog.text
    assert np.linalg.cond(info["Rm"]) < 10.0 and np.linalg.cond(info["Rw"]) < 10.0
    theirs = _moment_rows(reference.gbt_ends[1].moments, *_blocks(reference))[1]
    ours = _moment_rows(turned.gbt_ends[0].moments, *_blocks(reference))[1]
    size = np.linalg.norm(ours, axis=1) / np.linalg.norm(theirs, axis=1)
    cosine = np.einsum("ij,ij->i", ours, theirs) / (np.linalg.norm(ours, axis=1) * np.linalg.norm(theirs, axis=1))
    np.testing.assert_allclose(size, 1.0, atol=0.05)
    assert (cosine > 0.98).sum() >= met


def test_a_beam_does_not_depend_on_the_bases_its_sections_were_built_with(box_elements):
    rng = np.random.default_rng(11)
    p = box_elements[0].gbt_sv_modes
    mixed = [box_elements[0]] + [rotate_gbt_basis(s, rng.normal(size=(p, p)) + 3.0 * np.eye(p),
                                                  rng.normal(size=(6, 6)) + 3.0 * np.eye(6)) for s in box_elements[1:]]
    a, b = box_elements[0], mixed[0]
    for s, t in zip(box_elements[1:], mixed[1:]):
        a, b = align_gbt_pair(a, s)[0], align_gbt_pair(b, t)[0]
        d = np.sqrt(np.abs(np.diag(a.gbt_stiffness)))
        np.testing.assert_allclose(b.gbt_stiffness / np.outer(d, d), a.gbt_stiffness / np.outer(d, d), atol=1e-6)


def test_a_section_given_an_empty_warping_field_is_joined_like_the_others():
    """A round tube has one Saint-Venant warping field fewer than one out of round; a beam code gives it
    a field that displaces nothing. The modes are joined as without it, and the real fields too."""
    import dataclasses

    oval, round_ = (SectionAnalysis.from_thin_walled(_tube(x), gbt_modes=2) for x in (1e-3, 0.0))
    p = round_.gbt_sv_modes
    assert oval.gbt_sv_modes == p + 1

    def pad(A, at):
        return np.insert(np.insert(A, at, 0.0, axis=0), at, 0.0, axis=1)

    X, Y = round_.gbt_geometric
    T, Q = round_.gbt_brazier
    at = [6 + p, 6 + 2 * p]
    padded = dataclasses.replace(
        round_, gbt_sv_modes=p + 1, gbt_stiffness=pad(round_.gbt_stiffness, at), gbt_mass=pad(round_.gbt_mass, [6 + p]),
        gbt_moments=np.insert(round_.gbt_moments, 6 + p, 0.0, axis=0),
        gbt_geometric=(np.insert(X, at, 0.0, axis=2), np.insert(Y, at, 0.0, axis=2)), gbt_brazier=(np.insert(T, at, 0.0, axis=2), Q))
    out, info = align_gbt_pair(oval, padded)
    np.testing.assert_allclose(out.gbt_stiffness[-2:, -2:], oval.gbt_stiffness[-2:, -2:],
                               atol=5e-3 * np.abs(oval.gbt_stiffness[-2:, -2:]).max())
    assert out.gbt_ends[0].warping.shape[1] == p + 1
    back, _ = align_gbt_pair(out, oval)                                       # and on from there
    np.testing.assert_allclose(back.gbt_stiffness[-2:, -2:], oval.gbt_stiffness[-2:, -2:],
                               atol=5e-3 * np.abs(oval.gbt_stiffness[-2:, -2:]).max())


@pytest.mark.parametrize("off, warned", [(0.0, False), (0.09, False), (0.11, True), (-0.5, True)])
def test_modes_of_walls_off_their_lines_warn(off, warned):
    """D6 GB-025: such modes give local buckling loads that are too high, by 5 % a tenth of the thickness off the line and by more
    than twice on a face. A section without distortional modes is right and says nothing."""
    ply = make_ply(card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0), 0.012, 0.0)
    box = MidlineGeometry({1: (-0.3, -0.2), 2: (0.3, -0.2), 3: (0.3, 0.2), 4: (-0.3, 0.2)}, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    an = ThinWalledSectionAnalysis(box, {1: WallLaminate([ply], offset=off * 0.012)}, hoop="restrained")
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        SectionAnalysis.from_thin_walled(an, gbt=True)
        assert not seen
        SectionAnalysis.from_thin_walled(an, gbt_modes=2)
    assert any("GB-025" in str(w.message) for w in seen) == warned
