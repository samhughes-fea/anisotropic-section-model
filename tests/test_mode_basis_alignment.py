"""Mode bases continued from one station to the next (P2c part 2 of the response-mode plan).

- ``ModeBasis.rotated`` changes the basis, not the span: energies, displacements, Brazier
  and load terms are the same for the turned amplitudes; a permutation carries the labels;
- ``align_mode_basis`` undoes a scrambled basis (any orthogonal turn of the non-rigid
  fields) to round-off, from the moments or, without them, from the rigid couplings;
- two neighbouring stations (a box and the box 3 % larger, same mesh topology): after
  scrambling one, the aligned fields continue the other's node by node;
- the section contract route in frame B, and the refusals and the weak-match warning;
- a box whose depth passes the one at which a warping field of its solid-GBT basis vanishes
  keeps its number of fields with ``n_warping`` (D6 SM-028).
"""

from __future__ import annotations

import dataclasses
import logging

import numpy as np
import pytest

from laminate_constitutive_model import Ply
from anisotropic_section_model.mode_basis_alignment import MIN_MATCH, align_mode_basis, mode_basis_signature
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants


def _box(b: float, h: float, angle: float = 30.0, elements_along: int = 3) -> SolidSectionAnalysis:
    E, nu = 70e9, 0.3
    G = E / (2.0 * (1.0 + nu))
    mat = card_from_constants(E1=E, E2=0.1 * E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
    lam = WallLaminate([Ply(mat, 1e-3, angle), Ply(mat, 1e-3, angle)])
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam},
                                                             elements_along=elements_along))


def _orthogonal(m: int, seed: int) -> np.ndarray:
    Q, R = np.linalg.qr(np.random.default_rng(seed).standard_normal((m, m)))
    return Q * np.sign(np.diag(R))


@pytest.fixture(scope="module")
def stations():
    return _box(0.3, 0.12), _box(0.309, 0.1236)


@pytest.fixture(scope="module", params=[("beam", 0), ("spectral", 4)], ids=["beam", "spectral"])
def bases(request, stations):
    kind, n_modes = request.param
    return tuple(solid_mode_basis(an, kind, n_modes, geometric_tensor=True, brazier=True, loads=None)
                 for an in stations)


def _rel(X, Y):
    return float(np.linalg.norm(np.asarray(X) - np.asarray(Y)) / np.linalg.norm(np.asarray(Y)))


def test_rotated_changes_the_basis_not_the_span(bases):
    mb = bases[0]
    n = mb.n
    R = _orthogonal(n - 6, 3)
    turned = mb.rotated(R)
    T = np.eye(n)
    T[6:, 6:] = R
    T2 = np.kron(np.eye(2), T)
    rng = np.random.default_rng(4)
    z = rng.standard_normal(2 * n)
    z_new = T2 @ z
    assert np.isclose(z_new @ turned.stiffness @ z_new, z @ mb.stiffness @ z, rtol=1e-10)
    assert np.isclose(z_new[n:] @ turned.mass @ z_new[n:], z[n:] @ mb.mass @ z[n:], rtol=1e-10)
    assert np.allclose(turned.fields @ z_new[n:], mb.fields @ z[n:], rtol=0.0,
                       atol=1e-10 * np.abs(mb.fields @ z[n:]).max())
    E = rng.standard_normal(2 * n)
    assert np.isclose(z_new @ turned.prestress_stiffness(state=T2 @ E) @ z_new,
                      z @ mb.prestress_stiffness(state=E) @ z, rtol=1e-9)
    a, k = z[n + 6:], np.array([0.3, -0.7])
    assert np.isclose(turned.brazier_energy(k, R @ a, T2 @ E), mb.brazier_energy(k, a, E), rtol=1e-9)
    for kind in ("clamp", "warping_free", "diaphragm", "fork"):
        assert np.allclose(turned.support_rows(kind) @ z_new[n:], mb.support_rows(kind) @ z[n:], atol=1e-9)
    # a permutation carries the labels with the fields
    P = np.eye(n - 6)[::-1]
    perm = mb.rotated(P)
    assert [lab.kind for lab in perm.labels[6:]] == [lab.kind for lab in mb.labels[6:]][::-1]
    assert perm.labels[:6] == mb.labels[:6]
    with pytest.raises(ValueError):
        mb.rotated(2.0 * np.eye(n - 6))


@pytest.mark.parametrize("with_moments", [True, False], ids=["moments", "rigid couplings"])
def test_align_undoes_a_scrambled_basis(bases, with_moments):
    mb = bases[1]
    if not with_moments:
        if mb.kind != "beam":
            pytest.skip("the rigid couplings of decaying fields are too small to tell them apart")
        mb = dataclasses.replace(mb, moments=None)
    scrambled = mb.rotated(_orthogonal(mb.n - 6, 11))
    back, info = align_mode_basis(mb, scrambled)
    tol = 1e-6 if with_moments else 1e-4      # the couplings are a weaker signature
    assert info["match"] > (1.0 - 1e-8 if with_moments else 0.999)
    assert _rel(back.stiffness, mb.stiffness) <= tol
    assert _rel(back.fields, mb.fields) <= tol
    assert _rel(back.geometric_tensor, mb.geometric_tensor) <= tol
    assert np.allclose(info["transform"][:6, :6], np.eye(6))
    same, info = align_mode_basis(mb, mb)
    assert same is mb and np.allclose(info["R"], np.eye(mb.n - 6))


def test_neighbouring_stations_continue_each_other(bases):
    """Same mesh topology, so the fields of corresponding nodes can be compared directly."""
    a, b = bases
    assert a.n == b.n
    scrambled = b.rotated(_orthogonal(b.n - 6, 7))
    aligned, info = align_mode_basis(a, scrambled)
    assert info["match"] >= MIN_MATCH
    Fa, Fb = a.fields[:, 6:], aligned.fields[:, 6:]
    cos = np.einsum("ij,ij->j", Fa, Fb) / (np.linalg.norm(Fa, axis=0) * np.linalg.norm(Fb, axis=0))
    assert cos.min() > 0.99
    assert _rel(aligned.stiffness, a.stiffness) < 0.1        # the 3 % larger box, continued
    assert _rel(scrambled.stiffness, a.stiffness) > 0.5      # what an unaligned node would join


def test_the_contract_route_in_b(stations):
    sa, sb = (SectionAnalysis.from_solid(an, mode_basis="spectral", mode_basis_modes=4) for an in stations)
    assert sa.mode_basis.frame == "B" and sa.mode_basis.moments is not None
    scrambled = dataclasses.replace(sb, mode_basis=sb.mode_basis.rotated(_orthogonal(sb.mode_basis.n - 6, 2)))
    out, info = align_mode_basis(sa, scrambled)
    assert isinstance(out, SectionAnalysis)
    assert out.stiffness is scrambled.stiffness
    assert info["match"] >= MIN_MATCH
    assert _rel(out.mode_basis.stiffness, sa.mode_basis.stiffness) < 0.1
    back, _ = align_mode_basis(sb, scrambled)
    assert _rel(back.mode_basis.stiffness, sb.mode_basis.stiffness) <= 1e-6
    assert mode_basis_signature(sa).shape == (sa.mode_basis.n - 6, 63)


def test_refusals_and_a_weak_match(stations, caplog):
    a = solid_mode_basis(stations[0], "beam")
    b = solid_mode_basis(stations[1], "spectral", 2)
    with pytest.raises(ValueError):
        align_mode_basis(a, b)
    with pytest.raises(ValueError):
        align_mode_basis(a, a.mapped(np.eye(6), "B"))
    with pytest.raises(ValueError):
        align_mode_basis(a, dataclasses.replace(a, moments=None))
    with pytest.raises(ValueError):
        align_mode_basis(stations[0], a)
    noise = dataclasses.replace(a, moments=np.random.default_rng(0).standard_normal(a.moments.shape))
    with caplog.at_level(logging.WARNING, logger="anisotropic_section_model.mode_basis_alignment"):
        _, info = align_mode_basis(a, noise)
    assert info["match"] < MIN_MATCH
    assert "do not continue" in caplog.text


# ----------------------------------------------------------------- SM-028: a vanishing field
@pytest.fixture(scope="module")
def deep_boxes():
    """The box of D6 SM-028 at depths about the one, 1.0, where a warping field vanishes: the
    nodes move, so its flanges are as thick as its webs at that depth only."""
    mesh = _box(0.3, 0.12, elements_along=4).mesh
    return [SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes * [1.0, s]))
            for s in (0.96, 0.98, 0.99, 0.999, 1.0, 1.001, 1.01, 1.02, 1.04)]


def _n_warping(mb):
    return sum(lab.kind == "gbt_warping" for lab in mb.labels)


def test_a_vanishing_warping_field_leaves_the_number_of_fields(deep_boxes):
    bases = [solid_mode_basis(an, "solid_gbt", 2) for an in deep_boxes]
    fewest = min(map(_n_warping, bases))
    # the sections differ in their number of fields, and the refusal says what to build
    assert {_n_warping(mb) for mb in bases} == {fewest, fewest + 1}
    with pytest.raises(ValueError, match=f"build both with n_warping={fewest}"):
        align_mode_basis(bases[3], bases[4])
    kept = [solid_mode_basis(an, "solid_gbt", 2, n_warping=fewest) for an in deep_boxes]
    assert len({mb.n for mb in kept}) == 1
    for mb, one in zip(bases, kept):
        if _n_warping(mb) == fewest:                    # nothing to leave out: the same basis
            assert np.array_equal(mb.stiffness, one.stiffness)
    # the fields kept go on smoothly over the depth where the other one vanishes
    for a, b in zip(kept[3:5], kept[4:6]):
        assert align_mode_basis(a, b)[1]["match"] > 0.999


def test_a_vanishing_warping_field_on_a_rebuilt_basis(deep_boxes):
    """The rate of the fields (R5 section 3.16) looks at the stations either side, which have
    one field more: they give as many as this one has (refused before, D6 SM-028)."""
    an = deep_boxes[4]
    V = an.mesh.nodes * [0.0, -0.05]
    mb = solid_mode_basis(SolidSectionAnalysis(an.mesh, taper_rates=V), "solid_gbt", 2, description="rebuilt")
    plain = solid_mode_basis(an, "solid_gbt", 2)
    assert mb.n == plain.n


def test_number_of_warping_fields_in_the_contract_and_its_refusals(deep_boxes):
    an = deep_boxes[0]
    sa = SectionAnalysis.from_solid(an, mode_basis="solid_gbt", mode_basis_modes=2, mode_basis_warping=5)
    assert _n_warping(sa.mode_basis) == 5
    with pytest.raises(ValueError, match="asked for 7 axial warping fields; the section has 6"):
        solid_mode_basis(an, "solid_gbt", 2, n_warping=7)
    for kind, n in (("beam", 5), ("spectral", 5), ("solid_gbt", -1)):
        with pytest.raises(ValueError, match="n_warping"):
            solid_mode_basis(an, kind, 2 if kind != "beam" else 0, n_warping=n)
    with pytest.raises(ValueError, match="need a mode_basis"):
        SectionAnalysis.from_solid(an, mode_basis_warping=5)


# ------------------------------------------------------------ SM-034: a tube's torsion warping
def _tube(radius: float, angles=(0.0,), n: int = 48) -> SolidSectionAnalysis:
    E, nu, t = 70e9, 0.3, 2e-3
    G = E / (2.0 * (1.0 + nu))
    mat = card_from_constants(E1=E, E2=0.1 * E if any(angles) else E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
    th = 2.0 * np.pi * np.arange(n) / n
    pts = {k + 1: (radius * np.cos(a), radius * np.sin(a)) for k, a in enumerate(th)}
    walls = [MidlineWall(k, k, k % n + 1, 1) for k in pts]
    lam = WallLaminate([Ply(mat, t / len(angles), a) for a in angles])
    # one element per wall: with more, the flat walls of the polygon do warp under a torque
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=1))


def test_round_off_is_no_warping_field_of_a_tube():
    """A round tube has no torsional warping. Of the radii here, 0.09 to 0.101 and 0.12 m took
    its round-off as a third field."""
    tubes = [_tube(r) for r in (0.08, 0.09, 0.1, 0.101, 0.102, 0.12)]
    bases = [solid_mode_basis(an, "solid_gbt", 2) for an in tubes]
    assert [_n_warping(mb) for mb in bases] == [2] * len(tubes)
    assert align_mode_basis(bases[3], bases[4])[1]["match"] > 0.99
    # plies off the axis couple bending and shear, so two more; still none from the torque
    assert _n_warping(solid_mode_basis(_tube(0.1, (30.0,), 24), "solid_gbt", 2)) == 4


@pytest.mark.parametrize("angle, fields", [(0.0, 3), (0.1, 5)])
def test_a_small_warping_field_is_kept(angle, fields):
    """Plies 0.1 degrees off the axis warp the box by 1e-8 of its torsional warping."""
    assert _n_warping(solid_mode_basis(_box(0.3, 0.12, angle), "solid_gbt", 2)) == fields
