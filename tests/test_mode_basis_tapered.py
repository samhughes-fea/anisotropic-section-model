"""Mode bases of tapered sections (A2 of the parity plan, R5 section 3.8).

On a section solved with ``taper_rates`` the basis keeps the station's fields, which follow
the material points, with the tapered station's stiffness (fibre tilt and drift in) and its
rates along the beam, so a beam on ``K(x) = K + (x - x_s) K_x`` meets the first-order
tapered equation (R13 section 6d):

- a nearly prismatic taper gives the prismatic basis;
- ``stiffness_rate`` and ``mass_rate`` are the change of the station basis' matrices with
  the fields carried on the moved meshes (first order in the taper);
- on the spectral basis the projected pencil gives each kept mode's ``lam_rate`` and,
  from the station's matrices on the same fields, its ``lam_shift``;
- load vectors and their rates, and the section contract in frame B.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis
from anisotropic_section_model.solid.spectrum import SectionSpectrum

CARBON = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0),
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
CURVED = (0.5, -1.0, 0.8)


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)


def _rates(mesh, scale):
    return scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def _matrices(analysis, Phi):
    o = _Operators(analysis).full
    A, B, C = (Phi.T @ o[k] @ Phi for k in ("xx", "xs", "ss"))
    K = np.block([[A, B], [B.T, C]])
    return 0.5 * (K + K.T), Phi.T @ o["M"] @ Phi


@pytest.mark.parametrize("curvature", [None, CURVED])
def test_a_nearly_prismatic_taper_gives_the_prismatic_basis(block, curvature):
    tapered = solid_mode_basis(SolidSectionAnalysis(block, taper_rates=_rates(block, 1e-7), initial_curvature=curvature))
    straight = solid_mode_basis(SolidSectionAnalysis(block, initial_curvature=curvature))
    assert straight.stiffness_rate is None and straight.mass_rate is None and straight.reach is None
    K0 = np.abs(straight.stiffness).max()
    assert np.abs(tapered.stiffness - straight.stiffness).max() < 1e-5 * K0
    assert np.abs(tapered.stiffness_rate).max() < 1e-5 * K0
    assert tapered.reach > 1e5


@pytest.mark.parametrize("curvature", [None, CURVED])
def test_the_rates_are_the_change_along_the_beam(block, curvature):
    """The station basis' matrices with its fields on the meshes moved at the node rates:
    their central difference is ``stiffness_rate`` up to the rate of the tilt and drift,
    which is second order (the gap falls with the taper)."""
    gaps = []
    for s in (0.1, 0.02):
        V = _rates(block, s)
        mb = solid_mode_basis(SolidSectionAnalysis(block, taper_rates=V, initial_curvature=curvature))
        h = 1e-3
        (Kp, Mp), (Km, Mm) = (_matrices(SolidSectionAnalysis(dataclasses.replace(block, nodes=block.nodes + d * V),
                                                             taper_rates=V, initial_curvature=curvature), mb.fields)
                              for d in (h, -h))
        gaps.append(np.abs((Kp - Km) / (2 * h) - mb.stiffness_rate).max() / np.abs(mb.stiffness_rate).max())
        assert np.abs((Mp - Mm) / (2 * h) - mb.mass_rate).max() < 1e-8 * np.abs(mb.mass_rate).max()
        assert mb.reach == pytest.approx(np.linalg.norm(mb.stiffness, 2) / np.linalg.norm(mb.stiffness_rate, 2))
    assert gaps[0] < 2e-3
    assert gaps[1] < 0.3 * gaps[0]


def _pencil(K, n, lam, derivative=False):
    A, B, C = K[:n, :n], K[:n, n:], K[n:, n:]
    if derivative:
        return 2 * lam * A + (B - B.T)
    return lam ** 2 * A + lam * (B - B.T) - C


def test_the_spectral_basis_keeps_the_first_order_rates(block):
    """With both members of each ``+-lambda`` pair in the basis, the projected pencil's
    first-order quantities are the section's: ``lam_rate`` from ``stiffness_rate`` and
    ``lam_shift`` from the tilt and drift in ``stiffness`` (against the station's own
    matrices on the same fields)."""
    an = SolidSectionAnalysis(block, taper_rates=_rates(block, 0.05))
    mb = solid_mode_basis(an, "spectral", 4)
    spec = SectionSpectrum(an, n_modes=4)
    n, K, Kx = mb.n, mb.stiffness, mb.stiffness_rate
    K0, _ = _matrices(spec.analysis, mb.fields)
    for m in spec.modes:
        _, _, vh = np.linalg.svd(_pencil(K0, n, m.lam))
        c = vh[-1].conj()
        _, _, vh = np.linalg.svd(_pencil(K0, n, m.lam).T)
        psi = vh[-1].conj()
        den = psi @ _pencil(K0, n, m.lam, derivative=True) @ c
        rate = -(psi @ _pencil(Kx, n, m.lam) @ c) / den
        shift = -(psi @ _pencil(K - K0, n, m.lam) @ c) / den
        assert rate == pytest.approx(m.lam_rate, rel=1e-3)
        assert shift == pytest.approx(m.lam_shift, rel=1e-5)


def test_load_vectors_and_their_rates(block):
    hot = HygrothermalState(delta_temperature=100.0)
    tiny = solid_mode_basis(SolidSectionAnalysis(block, taper_rates=_rates(block, 1e-7)), loads={"hot": hot})
    straight = solid_mode_basis(SolidSectionAnalysis(block), loads={"hot": hot})
    f0 = straight.loads["hot"]
    assert np.abs(tiny.loads["hot"] - f0).max() < 1e-5 * np.abs(f0).max()
    assert straight.load_rates == {}
    V = _rates(block, 0.1)
    mb = solid_mode_basis(SolidSectionAnalysis(block, taper_rates=V), loads={"hot": hot})
    assert set(mb.load_rates) == {"hot"} and mb.load_rates["hot"].shape == f0.shape
    assert np.abs(mb.load_rates["hot"]).max() > 0.0


def test_the_contract_carries_a_tapered_basis_in_frame_b(block):
    an = SolidSectionAnalysis(block, taper_rates=_rates(block, 0.1))
    engine = solid_mode_basis(an, "beam")
    sa = SectionAnalysis.from_solid(an, mode_basis="beam")
    mb = sa.mode_basis
    assert mb.frame == "B" and mb.stiffness_rate is not None
    # the frame map is orthogonal: norms and eigenvalues are kept
    assert np.linalg.norm(mb.stiffness_rate) == pytest.approx(np.linalg.norm(engine.stiffness_rate), rel=1e-12)
    assert np.linalg.eigvalsh(mb.mass_rate) == pytest.approx(np.linalg.eigvalsh(engine.mass_rate), rel=1e-9, abs=1e-12)
    assert mb.reach == engine.reach


def test_the_gbt_basis_of_a_tapered_section_takes_the_station_s_fields(block):
    V = _rates(block, 1e-7)
    tapered = solid_mode_basis(SolidSectionAnalysis(block, taper_rates=V), "solid_gbt", 2)
    straight = solid_mode_basis(SolidSectionAnalysis(block), "solid_gbt", 2)
    assert tapered.n == straight.n
    # the same fields up to each one's sign (an eigenvector's)
    assert np.abs(np.abs(tapered.stiffness) - np.abs(straight.stiffness)).max() < 1e-5 * np.abs(straight.stiffness).max()
    assert tapered.stiffness_rate is not None
