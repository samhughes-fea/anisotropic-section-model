"""Section damping matrix from ply loss factors (package A4, R16, contract 3.9).

- One material with one loss factor gives ``eta * stiffness`` exactly, straight, curved and
  twisted, and tapered, and the mode basis' loss stiffness is ``eta`` times its stiffness.
- A sandwich of two isotropic materials with one Poisson ratio: the axial and bending loss
  stiffness are the closed forms ``sum eta_i E_i A_i`` and ``sum eta_i E_i I_i``.
- Anisotropic loss factors: ``Im K(C + i C'')`` against the directional derivative of the
  elastic stiffness along ``C''``, to second order in the loss factors.
- Undamped sections are unchanged and carry no damping; LCM's card carries its loss
  factors through; the contract field in B; the station modifiers refuse it.
- BeamDyn's stiffness-proportional coefficients from the loss stiffness.
- Mesh convergence on a box cut from a thin-walled section.
"""

from __future__ import annotations

import dataclasses
import warnings

import numpy as np
import pytest
from laminate_constitutive_model import DampingProperties, ElasticProperties3D, MaterialCard

from anisotropic_section_model import SECTION_API_VERSION
from anisotropic_section_model.beamdyn import BeamDynBlade, stiffness_proportional_damping
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import Ply

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
UD_LOSS = DampingProperties.transversely_isotropic(0.002, 0.010, 0.015)
B, H = 0.1, 0.02


def _strip(material, theta=30.0):
    return SectionMesh.rectangle(B, H, 8, 3, material, theta=theta)


def _taper_rates(mesh):
    V = np.zeros_like(mesh.nodes)
    V[:, 0] = 0.05 * mesh.nodes[:, 0]
    V[:, 1] = -0.03 * mesh.nodes[:, 1]
    return V


def _variants(mesh):
    return {"straight": {}, "curved": {"initial_curvature": (0.5, 0.3, 2.0)}, "tapered": {"taper_rates": _taper_rates(mesh)},
            "tapered to second order": {"taper_rates": _taper_rates(mesh), "taper_order": 2,
                                        "initial_curvature": (0.5, 0.3, 2.0)}}


@pytest.mark.parametrize("variant", ["straight", "curved", "tapered", "tapered to second order"])
def test_one_loss_factor_gives_eta_times_stiffness(variant):
    mesh = _strip(dataclasses.replace(CARBON, damping=DampingProperties.uniform(0.01)))
    an = SolidSectionAnalysis(mesh, **_variants(mesh)[variant])
    K = an.stiffness
    assert an.has_damping
    assert np.abs(an.damping_matrix - 0.01 * K).max() <= 1e-12 * np.abs(K).max()


def test_undamped_section_is_unchanged_and_carries_no_damping():
    plain = SolidSectionAnalysis(_strip(CARBON))
    damped = SolidSectionAnalysis(_strip(dataclasses.replace(CARBON, damping=UD_LOSS)))
    assert not plain.has_damping
    np.testing.assert_array_equal(plain.damping_matrix, np.zeros((6, 6)))
    np.testing.assert_array_equal(damped.stiffness, plain.stiffness)
    sa = SectionAnalysis.from_solid(plain, mode_basis="beam")
    assert sa.damping is None and sa.mode_basis.damping is None


def test_sandwich_axial_and_bending_loss_match_the_closed_form():
    """Faces and core of one Poisson ratio: no interlayer stress in extension and bending, so
    ``EA* = sum E_i (1 + i eta_i) A_i`` and ``EI*`` likewise, exactly."""
    nu, b = 0.3, 0.2
    layers = [(-0.03, -0.02, 70e9, 0.004), (-0.02, 0.02, 2e9, 0.05), (0.02, 0.03, 70e9, 0.004)]
    materials, patches = {}, []
    for k, (z0, z1, E, eta) in enumerate(layers, start=1):
        materials[k] = dataclasses.replace(SolidMaterial.isotropic(E, nu), damping=DampingProperties.uniform(eta))
        patches.append(rectangle_patch(-b / 2, z0, b, z1 - z0, 6, 2, lambda u, v, k=k: (k, 0.0)))
    an = SolidSectionAnalysis(structured_mesh(patches, materials))
    D = an.damping_matrix
    EA = sum(eta * E * b * (z1 - z0) for z0, z1, E, eta in layers)
    EI = sum(eta * E * b * (z1 ** 3 - z0 ** 3) / 3.0 for z0, z1, E, eta in layers)
    assert D[0, 0] == pytest.approx(EA, rel=1e-10)
    assert D[1, 1] == pytest.approx(EI, rel=1e-10)


@pytest.mark.parametrize("variant", ["straight", "curved", "tapered"])
def test_anisotropic_loss_is_the_stiffness_derivative_along_the_loss_stiffness(variant):
    """``Im K(C + i C'')`` is the derivative of ``K`` along ``C''`` up to third order in the loss
    factors (odd terms only): checked by a forward difference with ``C + h C''``."""
    mesh = _strip(dataclasses.replace(CARBON, damping=UD_LOSS))
    kw = _variants(mesh)[variant]
    an = SolidSectionAnalysis(mesh, **kw)
    h = 1e-6
    shifted = dataclasses.replace(mesh)

    class Shifted(SectionMesh):
        has_damping = False

        def element_stiffness(self, e):
            return SectionMesh.element_stiffness(mesh, e) + h * SectionMesh.element_loss_stiffness(mesh, e)

    shifted.__class__ = Shifted
    fd = (SolidSectionAnalysis(shifted, **kw).stiffness - an.stiffness) / h
    D = an.damping_matrix
    assert np.abs(fd - D).max() <= 1e-4 * np.abs(D).max()
    # anisotropic loss: not a multiple of the stiffness
    K = an.stiffness
    assert np.abs(D / np.max(np.abs(D)) - K / np.max(np.abs(K))).max() > 1e-2


def test_contract_field_in_b_and_mode_basis():
    eta = 0.02
    an = SolidSectionAnalysis(_strip(dataclasses.replace(CARBON, damping=DampingProperties.uniform(eta))))
    sa = SectionAnalysis.from_solid(an, mode_basis="beam")
    assert SECTION_API_VERSION >= (3, 9)
    assert sa.frame == "B"
    assert np.abs(sa.damping - eta * sa.stiffness).max() <= 1e-12 * np.abs(sa.stiffness).max()
    mb = sa.mode_basis
    assert np.abs(mb.damping - eta * mb.stiffness).max() <= 1e-12 * np.abs(mb.stiffness).max()


def test_mode_basis_loss_is_the_basis_energy_with_the_loss_stiffness():
    an = SolidSectionAnalysis(_strip(dataclasses.replace(CARBON, damping=UD_LOSS)))
    mb = SectionAnalysis.from_solid(an, mode_basis="beam").mode_basis
    w = np.linalg.eigvalsh(mb.damping)
    assert w.min() >= -1e-10 * w.max()                   # dissipative
    assert np.allclose(mb.damping, mb.damping.T)


def test_station_modifiers_refuse_a_damped_section():
    an = SolidSectionAnalysis(_strip(dataclasses.replace(CARBON, damping=UD_LOSS)))
    sa = SectionAnalysis.from_solid(an)
    with pytest.raises(NotImplementedError, match="damping"):
        sa.with_pretwist(0.1)

    class Taper:
        def matrix(self):
            m = np.zeros((6, 6))
            m[0, 3] = m[3, 0] = 1.0
            return m

    with pytest.raises(NotImplementedError, match="damping"):
        sa.with_taper(Taper())


def test_lcm_card_carries_its_loss_factors():
    elastic = ElasticProperties3D.transversely_isotropic(140e9, 10e9, 0.3, 5e9, 0.4)
    card = MaterialCard("cfrp", elastic, None, density=1500.0, damping=UD_LOSS)
    mat = SolidMaterial.from_material_card(card)
    assert mat.damping == UD_LOSS
    np.testing.assert_allclose(mat.loss_stiffness(), card.loss_stiffness(), rtol=1e-14)
    # C'' turns exactly as C does
    R_C = mat.stiffness_in_section(25.0, 40.0)
    uni = dataclasses.replace(mat, damping=DampingProperties.uniform(0.01))
    np.testing.assert_allclose(uni.loss_stiffness_in_section(25.0, 40.0), 0.01 * R_C, rtol=1e-12,
                               atol=1e-12 * np.abs(R_C).max())


def _box(elements_along):
    elastic = ElasticProperties3D.transversely_isotropic(140e9, 10e9, 0.3, 5e9, 0.4)
    card = MaterialCard("cfrp", elastic, None, density=1500.0, damping=UD_LOSS)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        lam = WallLaminate([Ply(card, 30.0, 1e-3), Ply(card, -30.0, 1e-3), Ply(card, 0.0, 2e-3)])
    b, h = 0.3, 0.12
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    mesh = SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=elements_along)
    return SolidSectionAnalysis(mesh)


def test_box_loss_stiffness_converges_with_the_mesh():
    """Refining along the walls: extension and bending are settled to 1e-3 at once; the shear
    and torsion terms, which carry the warping, halve their change at each refinement."""
    D = [_box(n).damping_matrix for n in (4, 8, 16)]
    scale = np.abs(np.diag(D[-1]))
    e1 = np.abs(np.diag(D[1] - D[0])) / scale
    e2 = np.abs(np.diag(D[2] - D[1])) / scale
    assert e1[:3].max() < 1e-3 and e2[:3].max() < 1e-3
    assert np.all(e2[3:] <= 0.5 * e1[3:])
    assert e2.max() < 1e-2


def test_beamdyn_mu_from_the_loss_stiffness():
    eta, f = 0.01, 0.5
    K = np.stack([np.diag([1.0, 2.0, 3.0, 4.0, 5.0, 6.0]) * s for s in (3.0, 2.0, 1.0)])
    mu = stiffness_proportional_damping(K, eta * K, f)
    np.testing.assert_allclose(mu, eta / (2.0 * np.pi * f), rtol=1e-14)
    # a damping ratio zeta = eta / 2 gives BeamDyn's mu = zeta / (pi f)
    np.testing.assert_allclose(mu, (eta / 2.0) / (np.pi * f), rtol=1e-14)
    blade = BeamDynBlade([0.0, 0.5, 1.0], K, np.stack([np.eye(6)] * 3), [[0, 0, 0], [0, 0, 1], [0, 0, 2]],
                         loss_stiffness=eta * K)
    np.testing.assert_allclose(blade.stiffness_proportional_damping(f), mu, rtol=1e-14)
    with pytest.raises(ValueError):
        BeamDynBlade([0.0, 0.5, 1.0], K, np.stack([np.eye(6)] * 3),
                     [[0, 0, 0], [0, 0, 1], [0, 0, 2]]).stiffness_proportional_damping(f)
    with pytest.raises(ValueError):
        stiffness_proportional_damping(K, eta * K, 0.0)


def test_general_material_with_tilt_gives_eta_times_stiffness():
    """A general 6x6 material on a tilted mesh (A1) turns its loss stiffness with the elastic one."""
    from anisotropic_section_model.solid.material import GeneralSolidMaterial

    general = GeneralSolidMaterial.from_orthotropic(dataclasses.replace(CARBON, damping=DampingProperties.uniform(0.02)))
    mesh = _strip(general).with_tilt([12.0] * 24)
    an = SolidSectionAnalysis(mesh)
    K = an.stiffness
    assert an.has_damping
    assert np.abs(an.damping_matrix - 0.02 * K).max() <= 1e-12 * np.abs(K).max()
    anis = dataclasses.replace(CARBON, damping=UD_LOSS)
    tilted = SolidSectionAnalysis(_strip(anis).with_tilt([12.0] * 24))
    as_general = SolidSectionAnalysis(_strip(GeneralSolidMaterial.from_orthotropic(anis)).with_tilt([12.0] * 24))
    np.testing.assert_allclose(as_general.damping_matrix, tilted.damping_matrix, rtol=0, atol=1e-10 * np.abs(K).max())
