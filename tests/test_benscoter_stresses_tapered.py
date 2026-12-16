"""Stresses from Benscoter strains on tapered sections (A2 of the parity plan, R11 section 5).

On a section solved with ``taper_rates`` the Benscoter section is the prismatic station's
restrained warping with the tapered 6 x 6 (``benscoter_stiffness``). Its stresses follow it:
the six beam strains give the tapered Saint-Venant state (the state of the section forces
``K psi6``), and ``d`` and ``psi'`` the station's warping strains at the same material
point, both through the point's own (tilted) material stiffness.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
ALU = SolidMaterial.isotropic(70e9, 0.33, 2700.0)
CURVED = (0.5, -1.0, 0.8)
STRAINS = np.array([1e-4, 2e-4, -1e-4, 3e-4, -2e-4, 1e-4, 5e-4, -3e-3])


def _rates(mesh, scale):
    return scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def _stresses(analysis, **kw):
    return np.array([s.stress for s in analysis.point_stresses(**kw)])


@pytest.mark.parametrize("curvature", [None, CURVED])
def test_a_nearly_prismatic_taper_gives_the_prismatic_stresses(curvature):
    mesh = SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)
    straight = SolidSectionAnalysis(mesh, initial_curvature=curvature)
    tapered = SolidSectionAnalysis(mesh, taper_rates=_rates(mesh, 1e-7), initial_curvature=curvature)
    s0 = _stresses(straight, benscoter=STRAINS)
    s1 = _stresses(tapered, benscoter=STRAINS)
    assert np.abs(s1 - s0).max() < 1e-5 * np.abs(s0).max()


def test_the_beam_strains_give_the_tapered_saint_venant_state():
    mesh = SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)
    an = SolidSectionAnalysis(mesh, taper_rates=_rates(mesh, 0.2))
    psi = STRAINS[:6]
    by_strain = _stresses(an, benscoter=np.r_[psi, 0.0, 0.0])
    by_force = _stresses(an, forces=an.stiffness @ psi)
    assert np.abs(by_strain - by_force).max() < 1e-10 * np.abs(by_force).max()
    # and with restrained warping the stress differs from the free-warping state
    assert np.abs(_stresses(an, benscoter=STRAINS) - by_force).max() > 1e-3 * np.abs(by_force).max()


def test_the_warping_stresses_do_the_work_of_the_benscoter_block():
    """With an isotropic material the tilt leaves the stiffness alone, so the warping part's
    stresses do the work of the station's restrained-warping block ``K[6:, 6:]``."""
    mesh = SectionMesh.rectangle(0.2, 0.1, 8, 4, ALU)
    an = SolidSectionAnalysis(mesh, taper_rates=_rates(mesh, 0.2))
    K8 = an.benscoter_stiffness
    for j, b in enumerate(np.eye(2)):
        sig = [s.stress for s in an.point_stresses(benscoter=np.r_[np.zeros(6), b])]
        work = np.zeros(2)
        for p, s in zip(an._points, sig):
            work += p.weight * an._benscoter_operator(p)[:, 6:].T @ s
        np.testing.assert_allclose(work, K8[6:, 6 + j], rtol=1e-8, atol=1e-8 * np.abs(K8[6:, 6:]).max())
