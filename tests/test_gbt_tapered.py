"""GBT modes of tapered sections (A2 of the parity plan, R5 section 3.9).

On a section solved with ``taper_rates`` the GBT matrices keep the station's fields (the
warping, Poisson and distortional fields of the prismatic station, which follow the
material points), with the tapered station's stiffness (fibre tilt and drift in) and their
rates along the beam, so a GBT beam on ``K(x) = K + (x - x_s) K_x`` meets the first-order
tapered equation, as the tapered mode basis does (R5 section 3.8):

- a nearly prismatic taper gives the prismatic matrices and no rates;
- ``stiffness_rate`` and ``mass_rate`` are the change of the station's GBT matrices with
  its fields carried on the meshes moved along the beam (first order in the taper);
- the section contract carries them in frame B (v3.15).

A distortional mode's sign is not fixed between two solves (a symmetric section's largest
entries tie), so matrices of two solves are compared entry by entry in magnitude.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
M_MODES = 3


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)


def _rates(mesh, scale):
    return scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def test_a_nearly_prismatic_taper_gives_the_prismatic_matrices(block):
    straight = SolidCrossSectionModes(SolidSectionAnalysis(block))
    tapered = SolidCrossSectionModes(SolidSectionAnalysis(block, taper_rates=_rates(block, 1e-7)))
    assert tapered.n_modes == straight.n_modes and tapered.n_sv_warping == straight.n_sv_warping
    np.testing.assert_allclose(tapered.eigenvalues, straight.eigenvalues, rtol=1e-10)
    K0, M0 = straight.stiffness(M_MODES), straight.mass(M_MODES)
    assert np.abs(np.abs(tapered.stiffness(M_MODES)) - np.abs(K0)).max() < 1e-5 * np.abs(K0).max()
    assert np.abs(np.abs(tapered.mass(M_MODES)) - np.abs(M0)).max() < 1e-5 * np.abs(M0).max()
    assert np.abs(tapered.stiffness_rate(M_MODES)).max() < 1e-5 * np.abs(K0).max()
    with pytest.raises(ValueError, match="taper_rates"):
        straight.stiffness_rate(M_MODES)


def test_the_rates_are_the_change_along_the_beam(block):
    """The station's GBT matrices with its fields on the meshes moved at the node rates:
    their central difference is ``stiffness_rate`` up to the rate of the tilt and drift,
    which is second order (the gap falls with the taper); the mass has neither."""
    gaps = []
    for s in (0.1, 0.02):
        V = _rates(block, s)
        modes = SolidCrossSectionModes(SolidSectionAnalysis(block, taper_rates=V))
        Kx, Mx = modes.stiffness_rate(M_MODES), modes.mass_rate(M_MODES)
        assert np.allclose(Kx, Kx.T) and np.allclose(Mx, Mx.T)
        h = 1e-3
        moved = []
        for d in (h, -h):
            m = SolidCrossSectionModes(SolidSectionAnalysis(dataclasses.replace(block, nodes=block.nodes + d * V),
                                                            taper_rates=V))
            m._station = modes._station                     # the same fields, carried by the points
            moved.append((m.stiffness(M_MODES), m.mass(M_MODES)))
        (Kp, Mp), (Km, Mm) = moved
        gaps.append(np.abs((Kp - Km) / (2 * h) - Kx).max() / np.abs(Kx).max())
        assert np.abs((Mp - Mm) / (2 * h) - Mx).max() < 1e-8 * np.abs(Mx).max()
    assert gaps[0] < 1e-3
    assert gaps[1] < 0.3 * gaps[0]


def test_the_contract_carries_the_rates_in_b(block):
    from anisotropic_section_model.section_analysis import _convert

    an = SolidSectionAnalysis(block, taper_rates=_rates(block, 0.05))
    sec = SectionAnalysis.from_solid(an, gbt_modes=M_MODES)
    straight = SectionAnalysis.from_solid(SolidSectionAnalysis(block), gbt_modes=M_MODES)
    assert straight.gbt_stiffness_rate is None and straight.gbt_mass_rate is None
    assert sec.taper_solved
    assert sec.gbt_stiffness_rate.shape == sec.gbt_stiffness.shape
    assert sec.gbt_mass_rate.shape == sec.gbt_mass.shape
    # back in the engine frame they are the section's own rates (mapped like the matrices)
    engine = _convert(sec, False)
    modes = SolidCrossSectionModes(an, max_modes=M_MODES)
    Kx, Mx = modes.stiffness_rate(M_MODES), modes.mass_rate(M_MODES)
    assert np.abs(np.abs(engine.gbt_stiffness_rate) - np.abs(Kx)).max() < 1e-8 * np.abs(Kx).max()
    assert np.abs(np.abs(engine.gbt_mass_rate) - np.abs(Mx)).max() < 1e-8 * np.abs(Mx).max()
