"""The spectrum of a tapered section (P6e).

A tapered section has no ``e^{lambda x}`` solutions. To leading order in the taper (WKB) a
restrained mode follows the frozen station's ``lambda(x)``: ``SectionSpectrum`` of a tapered
analysis gives the station's spectrum and each eigenvalue's rate ``d lambda / dx`` from the
operators' rates at fixed material point.

- The rate matches a central difference of the spectra of the moved stations, straight and
  curved and twisted, to the difference's truncation.
- A uniformly scaled section (a cone of similar sections) has ``lambda`` inversely
  proportional to its size, so ``d lambda / dx = -lambda s'`` exactly.
- A prismatic section has rate zero; taper rates tending to zero give the station.
"""

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.spectrum import SectionSpectrum

CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
N_MODES = 4


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)


def _rates(mesh):
    """A taper that narrows the width and deepens the section at different rates."""
    return np.column_stack([0.05 * mesh.nodes[:, 0], -0.08 * mesh.nodes[:, 1]])


def _station(mesh, V, x, curvature):
    moved = dataclasses.replace(mesh, nodes=mesh.nodes + x * V)
    return SectionSpectrum(SolidSectionAnalysis(moved, initial_curvature=curvature), n_modes=N_MODES).eigenvalues


@pytest.mark.parametrize("curvature", [None, (0.3, -0.4, 0.5)], ids=["straight", "curved and twisted"])
def test_rate_matches_the_moved_stations(block, curvature):
    V = _rates(block)
    spec = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=curvature, taper_rates=V), n_modes=N_MODES)
    assert spec.tapered is not None and spec.analysis.taper_rates is None
    h = 1e-3
    plus, minus = _station(block, V, h, curvature), _station(block, V, -h, curvature)
    for m in spec.modes:
        fd = (plus[np.argmin(abs(plus - m.lam))] - minus[np.argmin(abs(minus - m.lam))]) / (2 * h)
        assert abs(m.lam_rate - fd) <= 1e-5 * abs(fd), (m.lam, m.lam_rate, fd)
    # the frozen station is the prismatic section of the same mesh
    station = _station(block, V, 0.0, curvature)
    assert np.abs(spec.eigenvalues - station).max() <= 1e-10 * np.abs(station).max()


def test_similar_sections_scale_lambda_exactly(block):
    """Sections scaled by ``s(x) = 1 + s' x`` about the origin: ``lambda`` scales as ``1/s``."""
    s_rate = -0.2
    V = s_rate * block.nodes
    spec = SectionSpectrum(SolidSectionAnalysis(block, taper_rates=V), n_modes=N_MODES)
    for m in spec.modes:
        assert abs(m.lam_rate + m.lam * s_rate) <= 1e-8 * abs(m.lam * s_rate)


def test_prismatic_sections_have_no_rate(block):
    spec = SectionSpectrum(SolidSectionAnalysis(block), n_modes=2)
    assert spec.tapered is None
    assert all(m.lam_rate == 0 for m in spec.modes)
