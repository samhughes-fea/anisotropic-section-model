"""Mode bases of 2D sections (contract 3.5): generalised stiffness on ``[q', q]``, mass, supports."""

from __future__ import annotations

import warnings

import numpy as np
import pytest
import scipy.linalg as sla

from anisotropic_section_model import SECTION_API_VERSION
from anisotropic_section_model.section_analysis import SectionAnalysis, _D6
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.mode_basis import SUPPORT_KINDS, solid_mode_basis
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import Ply, PlyMaterial

N_MODES = 4


def _box_analysis(angle: float = 0.0) -> SolidSectionAnalysis:
    E, nu = 70e9, 0.3
    G = E / (2.0 * (1.0 + nu))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        mat = PlyMaterial(E1=E, E2=0.1 * E if angle else E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
        lam = WallLaminate([Ply(mat, angle, 1e-3), Ply(mat, angle, 1e-3)])
    b, h = 0.3, 0.12
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    mesh = SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=6)
    return SolidSectionAnalysis(mesh)


@pytest.fixture(scope="module")
def box():
    return _box_analysis()


@pytest.fixture(scope="module")
def coupled_box():
    return _box_analysis(30.0)


def _bases(an):
    return [solid_mode_basis(an, "beam"), solid_mode_basis(an, "solid_gbt", N_MODES),
            solid_mode_basis(an, "spectral", N_MODES)]


def _condensed_classical(mb) -> np.ndarray:
    """Uniform extension, bending and twist with every other generalised strain free:
    ``[eps, kappa_y, kappa_z, phi]`` (engine)."""
    n, K = mb.n, mb.stiffness
    fix = [0, 4, 5, 3]                                     # q' of u, theta_y, theta_z, theta_x
    free = [1, 2, n + 4, n + 5] + [n + j for j in range(6, n)]
    Kff, Kfx = K[np.ix_(free, free)], K[np.ix_(free, fix)]
    return K[np.ix_(fix, fix)] - Kfx.T @ np.linalg.pinv(Kff) @ Kfx


@pytest.mark.parametrize("which", ["box", "coupled_box"])
def test_classical_stiffness_from_uniform_states(which, request):
    """Each basis holds the Saint-Venant warping of the uniform states, so condensing the
    other strains gives the section's classical stiffness to round-off."""
    an = request.getfixturevalue(which)
    ref = np.asarray(an.classical_stiffness)
    for mb in _bases(an):
        K4 = _condensed_classical(mb)
        assert np.abs(K4 - ref).max() <= 1e-9 * np.abs(ref).max(), mb.kind


def test_matrices_symmetric_and_semidefinite(box):
    for mb in _bases(box):
        K, M = mb.stiffness, mb.mass
        assert np.allclose(K, K.T, rtol=0, atol=1e-12 * np.abs(K).max())
        lam = np.linalg.eigvalsh(K / np.abs(K).max())
        assert lam.min() > -1e-10
        assert np.sum(lam < 1e-12) == 6                      # the six rigid motions of the beam
        assert np.linalg.eigvalsh(M).min() > 0.0


def test_rigid_motions_of_the_beam_carry_no_energy(box):
    """Translations and the axial twist (``q`` constant) and the rotations about the section
    axes (``theta_y`` with ``w' = -theta_y``, ``theta_z`` with ``v' = theta_z``) strain nothing."""
    for mb in _bases(box):
        n, K = mb.n, mb.stiffness
        states = []
        for j in range(4):
            x = np.zeros(2 * n)
            x[n + j] = 1.0
            states.append(x)
        x = np.zeros(2 * n)
        x[n + 4], x[2] = 1.0, -1.0
        states.append(x)
        x = np.zeros(2 * n)
        x[n + 5], x[1] = 1.0, 1.0
        states.append(x)
        for x in states:
            assert abs(x @ K @ x) <= 1e-12 * np.abs(K).max()


def test_fields_after_the_first_six_are_mass_orthonormal(box):
    for mb in _bases(box):
        M = mb.mass
        assert np.abs(M[:6, 6:]).max() <= 1e-9 * np.abs(M).max()
        assert np.allclose(M[6:, 6:], np.eye(mb.n - 6), atol=1e-9)


def test_plane_section_mass_is_the_rigid_section_mass(box):
    sa = SectionAnalysis.from_solid(box)
    M6 = _D6.T @ sa.mass_matrix() @ _D6                      # engine order
    for mb in _bases(box):
        assert np.allclose(mb.mass[:6, :6], M6, rtol=1e-10, atol=1e-12 * np.abs(M6).max())


def test_beam_basis_has_the_twelve_central_roots(box):
    """The projected equation ``(lambda^2 A + lambda (B - B^T) - C) c = 0`` of the beam basis
    has the 12 roots at zero of the Saint-Venant solutions and no slow decaying one."""
    mb = solid_mode_basis(box, "beam")
    A, B, C = mb.projected_coefficients
    n = mb.n
    L = np.block([[np.zeros((n, n)), np.eye(n)], [np.linalg.solve(A, C), -np.linalg.solve(A, B - B.T)]])
    lam = np.sort(np.abs(sla.eigvals(L)))
    assert n == 12
    assert lam[11] < 1e-2 * lam[12]


def test_support_rows(box):
    for mb in _bases(box):
        n = mb.n
        assert set(SUPPORT_KINDS) == set(mb.supports)
        assert np.allclose(mb.support_rows("clamp"), np.eye(n))
        assert np.allclose(mb.support_rows("warping_free")[:, :6], np.eye(6))
        D, F = mb.support_rows("diaphragm"), mb.support_rows("fork")
        # a rigid in-plane motion passes a diaphragm, not a fork; an axial field passes both
        for j, passes in ((1, True), (2, True), (3, True), (0, True)):
            e = np.zeros(n)
            e[j] = 1.0
            assert (np.abs(D @ e).max() < 1e-9) == passes
            assert (np.abs(F @ e).max() < 1e-9) == (j == 0)
        with pytest.raises(ValueError):
            mb.support_rows("hinge")


def test_labels(box):
    mb = solid_mode_basis(box, "solid_gbt", N_MODES)
    kinds = [lab.kind for lab in mb.labels]
    assert kinds[:6] == ["plane_section"] * 6
    assert kinds.count("gbt_distortion") == N_MODES
    assert all(lab.lam is None for lab in mb.labels)
    d = [lab for lab in mb.labels if lab.kind == "gbt_distortion"]
    assert all(lab.axial_fraction < 1e-9 for lab in d)


def test_contract_field_in_b_round_trips(box):
    sa = SectionAnalysis.from_solid(box, mode_basis="beam")
    assert SECTION_API_VERSION >= (3, 5)
    mb = sa.mode_basis
    assert mb is not None and mb.frame == "B"
    ref = solid_mode_basis(box, "beam")
    back = mb.mapped(_D6.T, "engine")
    assert np.allclose(back.stiffness, ref.stiffness, rtol=0, atol=1e-9 * np.abs(ref.stiffness).max())
    assert np.allclose(back.mass, ref.mass)
    assert SectionAnalysis.from_solid(box).mode_basis is None
    # the first six amplitudes are the B displacements: the plane-section mass is the section's
    assert np.allclose(mb.mass[:6, :6], sa.mass_matrix(), rtol=1e-10, atol=1e-12 * np.abs(mb.mass).max())


def test_station_modifiers_carry_the_basis(box):
    """``with_pretwist`` adds its coupling to the basis through the plane-section motions: the
    condensed classical stiffness moves exactly as the section's own does."""
    sa = SectionAnalysis.from_solid(box, mode_basis="beam")
    tw = sa.with_pretwist(0.5)
    mb = tw.mode_basis.mapped(_D6.T, "engine")
    from anisotropic_section_model.section_analysis import _convert

    ref = np.asarray(_convert(tw, False).classical_stiffness)
    K4 = _condensed_classical(mb)
    assert np.abs(K4 - ref).max() <= 1e-9 * np.abs(ref).max()


def test_with_curvature_carries_the_basis(box):
    """``with_curvature`` adds its Winkler block to the basis through the plane-section motions:
    the condensed classical stiffness moves exactly as the section's own does."""
    sa = SectionAnalysis.from_solid(box, mode_basis="beam")
    cv = sa.with_curvature(0.8, -0.5)
    mb = cv.mode_basis.mapped(_D6.T, "engine")
    from anisotropic_section_model.section_analysis import _convert

    ref = np.asarray(_convert(cv, False).classical_stiffness)
    K4 = _condensed_classical(mb)
    assert np.abs(K4 - ref).max() <= 1e-9 * np.abs(ref).max()


def test_refuses_unknown_kinds_and_curved_sections(box):
    with pytest.raises(ValueError):
        solid_mode_basis(box, "warping")
    with pytest.raises(ValueError):
        solid_mode_basis(box, "beam", 2)
