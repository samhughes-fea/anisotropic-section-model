"""Mode bases continued from one station to the next (P2c part 2 of the response-mode plan).

- ``ModeBasis.rotated`` changes the basis, not the span: energies, displacements, Brazier
  and load terms are the same for the turned amplitudes; a permutation carries the labels;
- ``align_mode_basis`` undoes a scrambled basis (any orthogonal turn of the non-rigid
  fields) to round-off, from the moments or, without them, from the rigid couplings;
- two neighbouring stations (a box and the box 3 % larger, same mesh topology): after
  scrambling one, the aligned fields continue the other's node by node;
- the section contract route in frame B, and the refusals and the weak-match warning.
"""

from __future__ import annotations

import dataclasses
import logging
import warnings

import numpy as np
import pytest

from anisotropic_section_model.mode_basis_alignment import MIN_MATCH, align_mode_basis, mode_basis_signature
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import Ply, PlyMaterial


def _box(b: float, h: float, angle: float = 30.0) -> SolidSectionAnalysis:
    E, nu = 70e9, 0.3
    G = E / (2.0 * (1.0 + nu))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        mat = PlyMaterial(E1=E, E2=0.1 * E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
        lam = WallLaminate([Ply(mat, angle, 1e-3), Ply(mat, angle, 1e-3)])
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=3))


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
