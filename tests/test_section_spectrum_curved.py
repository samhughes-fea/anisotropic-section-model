"""The exact spectrum of a section on a curved or twisted beam (P6b).

A uniformly curved or twisted section is invariant along its axis in its turning frame, so
``g = phi e^{lambda x}`` still solves its equations exactly. Its central space is no longer
a twelvefold root at zero: the forces and the rigid motions turn with the frame, so the
central eigenvalues are 0 and the frame's rates ``+-i |k|`` (``central_generator``).

- The central space gives the section's 6 x 6 to round-off, curved, twisted or both.
- A tube with a pretwist is the same body as without it: every decaying mode of the twisted
  description is an untwisted one with its wavenumber shifted by a whole multiple of the
  twist (``lambda = lambda_0 + i m k``), to the mesh's axisymmetry.
- Rates tending to zero give the straight spectrum.
"""

import numpy as np
import pytest

from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.structured import Patch, structured_mesh

CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)


@pytest.mark.parametrize("rates", [(0.0, 0.0, 0.5), (0.0, 0.8, 0.0), (0.3, -0.4, 0.5)],
                         ids=["twisted", "curved", "both"])
def test_central_space_gives_the_sections_flexibility(block, rates):
    an = SolidSectionAnalysis(block, initial_curvature=rates)
    s = SectionSpectrum(an, n_modes=4)
    assert s.central_basis.shape[1] == 12
    F = an.flexibility
    assert np.abs(s.central_flexibility - F).max() <= 1e-10 * np.abs(F).max()
    # the central eigenvalues: zero and the frame's rates
    mu = np.linalg.eigvals(s.central_generator)
    k = np.linalg.norm(rates)
    assert np.all(np.minimum(np.abs(mu), np.abs(np.abs(mu.imag) - k)) < 1e-6 * k)
    assert np.abs(mu.real).max() < 1e-6 * k
    assert all(m.residual < 1e-10 and m.lam.real < 0 for m in s.modes)


def test_small_rates_give_the_straight_spectrum(block):
    straight = SectionSpectrum(SolidSectionAnalysis(block), n_modes=6).eigenvalues
    nearly = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=(1e-7, -1e-7, 1e-7)), n_modes=6).eigenvalues
    assert np.abs(nearly - straight).max() < 1e-5 * np.abs(straight).max()


def _annulus(a, b, mat, n_theta=32, n_r=3):
    patch = Patch(lambda u, v: ((a + v * (b - a)) * np.cos(-2 * np.pi * u), (a + v * (b - a)) * np.sin(-2 * np.pi * u)),
                  n_theta, n_r, lambda u, v: (1, 0.0))
    return structured_mesh([patch], {1: mat}, "Q8")


@pytest.mark.parametrize("material", [
    SolidMaterial.isotropic(1.0, 0.3),
    SolidMaterial(10.0, 1.0, 1.0, 0.4, 0.4, 0.4, 0.25, 0.25, 0.25),       # fibres along the axis
], ids=["isotropic", "axial fibres"])
def test_pretwisted_tube_has_the_untwisted_modes_shifted_in_wavenumber(material):
    mesh = _annulus(0.8, 1.0, material)
    k = 0.3
    untwisted = SectionSpectrum(SolidSectionAnalysis(mesh), n_modes=10).all_eigenvalues
    untwisted = untwisted[untwisted.real < 0]
    twisted = SectionSpectrum(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, k)), n_modes=10)
    for lam in twisted.eigenvalues:
        d = min(abs(lam - (l0 + 1j * m * k)) for l0 in untwisted for m in range(-8, 9))
        assert d < 1e-3 * abs(lam)
