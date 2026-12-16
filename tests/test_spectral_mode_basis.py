"""The ``"spectral"`` mode basis (P2b): fields cut from the exact decaying spectrum."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.spectrum import SectionSpectrum

from test_solid_mode_basis import _box_analysis

N_MODES = 3


@pytest.fixture(scope="module")
def box():
    return _box_analysis()


@pytest.fixture(scope="module")
def basis(box):
    return solid_mode_basis(box, "spectral", N_MODES)


def _pencil(mb, lam: complex) -> np.ndarray:
    A, B, C = mb.projected_coefficients
    return lam ** 2 * A + lam * (B - B.T) - C


def test_kept_roots_are_exact_roots_of_the_projected_equation(basis):
    """A basis holding both members of each ``+-lambda`` pair and both parts of each complex
    eigenvector reproduces every kept eigenvalue exactly (the projected pencil is singular)."""
    lams = {lab.lam for lab in basis.labels if lab.lam is not None}
    assert len(lams) >= 2 * N_MODES // 2
    for lam in lams:
        for root in (lam, np.conj(lam), -lam, -np.conj(lam)):
            s = np.linalg.svd(_pencil(basis, root), compute_uv=False)
            assert s[-1] <= 1e-9 * s[0], root


def test_kept_roots_are_the_section_spectrum(box, basis):
    spec = SectionSpectrum(box, n_modes=N_MODES)
    exact = [s * e for m in spec.modes for e in (m.lam, np.conj(m.lam)) for s in (1, -1)]
    for lab in basis.labels:
        if lab.lam is not None:
            assert min(abs(lab.lam - e) for e in exact) <= 1e-8 * abs(lab.lam)


def test_labels_carry_decay_length_wavelength_and_partners(basis):
    kinds = [lab.kind for lab in basis.labels]
    assert kinds[:6] == ["plane_section"] * 6
    assert kinds.count("central") == 6
    decaying = [(j, lab) for j, lab in enumerate(basis.labels) if lab.kind == "decaying"]
    assert decaying
    for j, lab in decaying:
        assert lab.decay_length == pytest.approx(1.0 / abs(lab.lam.real))
        if abs(lab.lam.imag) > 1e-9 * abs(lab.lam):
            assert lab.wavelength == pytest.approx(2.0 * np.pi / abs(lab.lam.imag))
            p = lab.partner
            assert p is not None and basis.labels[p].partner == j and basis.labels[p].lam == lab.lam
        else:
            assert lab.wavelength == float("inf")
    # both ends: each decay rate appears with both signs
    rates = sorted(lab.lam.real for _, lab in decaying)
    assert np.allclose(rates, sorted(-r for r in rates), rtol=1e-8)


def test_spectral_basis_needs_decaying_modes(box):
    with pytest.raises(ValueError):
        solid_mode_basis(box, "spectral", 0)


def test_a_repeated_eigenvalue_keeps_every_partner():
    """SM-011: on an orthotropic square the real decaying roots come in pairs that share
    their eigenvalue. Both modes of a pair are kept, and each mode's partner decaying from
    the other end is the whole eigenspace at ``-lambda``, so the projected pencil is as
    singular at ``+-lambda`` as the section's (one null vector per shared mode)."""
    from anisotropic_section_model.solid.material import SolidMaterial
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    carbon = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
    sq = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.1, 4, 4, carbon))
    spec = SectionSpectrum(sq, n_modes=8)
    lams = np.array([m.lam for m in spec.modes])
    mult = {i: int(np.sum(np.abs(lams - lams[i]) <= 1e-6 * abs(lams[i]))) for i in range(lams.size)}
    assert max(mult.values()) == 2                       # the square has repeated real roots
    mb = solid_mode_basis(sq, "spectral", 8)
    for i, k in mult.items():
        for root in (lams[i], np.conj(lams[i]), -lams[i], -np.conj(lams[i])):
            s = np.linalg.svd(_pencil(mb, root), compute_uv=False)
            assert s[-k] <= 1e-9 * s[0], (root, k, s[-3:] / s[0])
