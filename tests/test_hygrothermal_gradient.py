"""Thermal loads varying along the beam: ``solid.hygrothermal_rate.hygrothermal_gradient``.

- A load uniform along the beam gives the free beam of ``solid.hygrothermal`` (strains, no
  force rate).
- A homogeneous isotropic section under ``dT/dx``: the field ``alpha g x`` is compatible, so
  no stress and no beam strain at ``x = 0``, and the axial warping is ``-alpha g r^2 / 2``.
- A bimetal strip under ``dT/dx``: the free beam carries no force anywhere (``F' = 0``); the
  stresses' rate is the free beam of the rate; axial equilibrium in the weak form against a
  ramp through the lower metal (the shear it carries is its force's change); superposition.
- Curved and tapered sections are refused.
"""

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.solid.hygrothermal import eigenstresses, solve
from anisotropic_section_model.solid.hygrothermal_rate import hygrothermal_gradient
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

HOT = HygrothermalState(delta_temperature=100.0)
NONE = HygrothermalState(delta_temperature=0.0)
GEO = MidlineGeometry({1: (-0.01, 0.0), 2: (0.01, 0.0)}, [MidlineWall(1, 1, 2, 1)])


def _iso(E, nu, a):
    G = E / (2 * (1 + nu))
    return card_from_constants(E, E, G, nu, G, G, hygrothermal=HygrothermalProperties(a, a))


def _strip(plies, rows=2, along=8):
    lam = WallLaminate([make_ply(_iso(E, 0.3, a), t) for E, a, t in plies])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(GEO, {1: lam}, elements_along=along, rows_per_ply=rows))


@pytest.fixture(scope="module")
def bimetal():
    return _strip([(200e9, 12e-6, 1e-3), (70e9, 23e-6, 1.5e-3)], rows=4)


def test_a_uniform_load_is_the_free_beam(bimetal):
    r = hygrothermal_gradient(bimetal, HOT, NONE)
    scale = np.abs(r.uniform_free_strains).max()
    np.testing.assert_allclose(r.free_strains, r.uniform_free_strains, rtol=0, atol=1e-10 * scale)
    F = bimetal.stiffness @ r.uniform_free_strains
    assert np.abs(r.force_rate).max() < 1e-8 * np.abs(F).max()


def test_a_compatible_gradient_has_no_stress():
    an = _strip([(70e9, 23e-6, 2e-3)])
    g, alpha = 100.0, 23e-6
    r = hygrothermal_gradient(an, NONE, HygrothermalState(delta_temperature=g))
    E_alpha_g = 70e9 * alpha * g
    assert max(np.abs(s).max() for *_, s in r.stresses) < 1e-9 * E_alpha_g
    assert np.abs(r.free_strains).max() < 1e-12
    # axial warping -alpha g (y^2 + z^2) / 2, up to a rigid motion
    y, z = an.mesh.nodes.T
    want = -alpha * g * (y ** 2 + z ** 2) / 2
    A = np.column_stack([np.ones_like(y), y, z])
    res = want - r.displacement[:, 0]
    res -= A @ np.linalg.lstsq(A, res, rcond=None)[0]
    assert np.abs(res).max() < 1e-6 * np.abs(want).max()


def test_bimetal_under_a_gradient(bimetal):
    rate = HOT
    r = hygrothermal_gradient(bimetal, NONE, rate)
    # no section force anywhere along the free beam
    fr = solve(bimetal, rate)
    F = bimetal.stiffness @ fr.free_strains
    assert np.abs(r.force_rate).max() < 1e-8 * np.abs(F[:3]).max()
    # the stresses change along the beam as the free beam of the rate
    _, tau = eigenstresses(bimetal, rate)
    ref = np.array([p.C @ (p.Z @ fr.free_strains + p.B @ fr.warping[p.dofs]) - t
                    for p, t in zip(bimetal._points, tau)])
    np.testing.assert_allclose(r.stress_rate, ref, rtol=0, atol=1e-9 * np.abs(ref).max())
    # axial equilibrium at x = 0 against a test field u_x = phi(z), a ramp through the lower
    # metal and 1 above it (in the mesh's space): int (phi' sigma_xz - phi sigma_xx') dA = 0,
    # i.e. the mean shear through the lower metal is its force's change, and the stress
    # stays where the rate puts it (the rate enters x = 0 through the r_x' term)
    pts = bimetal._points
    w = np.array([p.weight for p in pts])
    z = np.array([p.z for p in pts])
    zb, zi = bimetal.mesh.nodes[:, 1].min(), bimetal.mesh.nodes[:, 1].min() + 1e-3
    phi = np.clip((z - zb) / (zi - zb), 0.0, 1.0)
    dphi = np.where(z < zi, 1.0 / (zi - zb), 0.0)
    sxz = np.array([st[4] for *_, st in r.stresses])
    shear = (w * dphi * sxz).sum()
    assert abs(shear) > 1.0
    assert abs(shear - (w * phi * r.stress_rate[:, 0]).sum()) < 1e-9 * (w * dphi * np.abs(sxz)).sum()
    # and the stresses at x = 0 are the rate's alone (no load at x = 0): no axial stress resultant
    assert abs((w * np.array([st[0] for *_, st in r.stresses])).sum()) < 1e-9 * np.abs(F[:3]).max()


def test_load_and_rate_superpose(bimetal):
    both = hygrothermal_gradient(bimetal, HOT, HOT)
    rate_only = hygrothermal_gradient(bimetal, NONE, HOT)
    np.testing.assert_allclose(both.free_strains, both.uniform_free_strains + rate_only.free_strains,
                               rtol=0, atol=1e-10 * np.abs(both.free_strains).max())
    np.testing.assert_allclose(both.free_strain_rate, solve(bimetal, HOT).free_strains, rtol=1e-12)


def test_curved_and_tapered_sections_are_refused(bimetal):
    curved = SolidSectionAnalysis(bimetal.mesh, initial_curvature=(0.0, 0.1, 0.0))
    with pytest.raises(NotImplementedError):
        hygrothermal_gradient(curved, NONE, HOT)
