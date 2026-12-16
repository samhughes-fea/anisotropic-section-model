"""``SectionAnalysis.with_curvature``: the Winkler-Bach correction of a station's axial and
bending stiffness on a curved beam (contract 3.11).

- The added block is ``int E a a^T (1/g - 1)`` with ``a = (1, Y, -X)``, ``g = 1 + Y k_X - X k_Y``
  on the section's axial points, in B.
- A ``from_isotropic`` rectangle has the closed-form Winkler axial stiffness (its 3 x 3 points
  are rebuilt on 5 x 5).
- Its first-order extension-bending coupling, sign included, is that of the section solved on
  the curved beam (``SolidSectionAnalysis(initial_curvature=)``), in either plane.
- Shear, torsion and mass are unchanged; the tension centre follows the corrected 6 x 6, and
  the section records the curvature applied (``curvature``).
- Zero curvature returns the section; a converted section, a section solved with its
  curvature, a section already corrected, a section carrying loads or damping and a centre of
  curvature inside the section are refused.
"""

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model import SECTION_API_VERSION
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

E = 70e9
AX = slice(2, 5)        # B rows eps, kappa_X, kappa_Y


@pytest.fixture(scope="module")
def mesh():
    return SectionMesh.rectangle(0.1, 0.03, 24, 6, SolidMaterial.isotropic(E, 0.0, 2700.0))


@pytest.fixture(scope="module")
def straight(mesh):
    return SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))


def test_contract_minor_is_3_11():
    assert SECTION_API_VERSION >= (3, 11)


@pytest.mark.parametrize("k", [(1.5, 0.0), (0.0, -4.0), (0.8, 2.5)])
def test_added_block_is_the_winkler_integral_in_b(straight, k):
    k_X, k_Y = k
    X, Y, wE = straight.axial_points.T
    g = 1.0 + Y * k_X - X * k_Y
    a = np.stack([np.ones_like(X), Y, -X])
    expect = (a * (wE * (1.0 / g - 1.0))) @ a.T
    curved = straight.with_curvature(k_X, k_Y)
    for name in ("stiffness", "benscoter_stiffness", "third_order_stiffness"):
        K0, K1 = getattr(straight, name), getattr(curved, name)
        if K0 is None:
            continue
        dK = K1 - K0
        np.testing.assert_allclose(dK[AX, AX], expect, rtol=1e-12, atol=1e-12 * np.abs(expect).max())
        dK[AX, AX] = 0.0
        assert not np.any(dK), name
    # the classical stiffness (eps, kappa_X, kappa_Y, kappa_Z) gains the same block
    np.testing.assert_allclose(curved.classical_stiffness[:3, :3] - straight.classical_stiffness[:3, :3], expect,
                               rtol=1e-12, atol=1e-12 * np.abs(expect).max())


def test_isotropic_rectangle_has_the_closed_form_axial_stiffness():
    b, h = 0.03, 0.1                       # extent along X, along Y
    A, I_XX, I_YY = b * h, b * h ** 3 / 12, h * b ** 3 / 12
    sa = SectionAnalysis.from_isotropic(E=E, G=27e9, A=A, J_t=1e-6, I_XX=I_XX, I_YY=I_YY)
    k = 4.0                                # k h = 0.4
    exact = E * b / k * np.log((1 + k * h / 2) / (1 - k * h / 2))   # int E / (1 + Y k) dA
    assert sa.with_curvature(k, 0.0).stiffness[2, 2] == pytest.approx(exact, rel=1e-9)
    exact_Y = E * h / k * np.log((1 + k * b / 2) / (1 - k * b / 2))
    assert sa.with_curvature(0.0, k).stiffness[2, 2] == pytest.approx(exact_Y, rel=1e-9)


@pytest.mark.parametrize("k", [(0.2, 0.0), (-0.2, 0.0), (0.0, 0.5), (0.0, -0.5)])
def test_first_order_coupling_is_the_solved_curved_sections(mesh, straight, k):
    """The extension-bending coupling (first order in k) and its sign, against the section
    solved on the curved beam; the second-order terms differ (the solve also has the
    radial stress), so only the coupling is compared."""
    solved = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(k[0], k[1], 0.0)))
    j = 3 if k[0] else 4
    d_winkler = straight.with_curvature(*k).stiffness[2, j] - straight.stiffness[2, j]
    d_solved = solved.stiffness[2, j] - straight.stiffness[2, j]
    assert abs(d_solved) > 0
    assert d_winkler == pytest.approx(d_solved, rel=1e-4)


def test_shear_torsion_and_mass_are_unchanged(straight):
    curved = straight.with_curvature(1.0, -2.0)
    K0, K1 = straight.stiffness, curved.stiffness
    for i, j in [(0, 0), (1, 1), (5, 5), (0, 5), (1, 5)]:
        assert K1[i, j] == K0[i, j]
    np.testing.assert_array_equal(curved.mass_matrix(), straight.mass_matrix())
    assert straight.with_curvature(0.0, 0.0) is straight


def test_refusals(mesh, straight):
    with pytest.raises(ValueError, match="frame B"):
        dataclasses.replace(straight, frame="element").with_curvature(0.1, 0.0)
    solved = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.1, 0.0, 0.0)))
    with pytest.raises(ValueError, match="twice"):
        solved.with_curvature(0.1, 0.0)
    twisted = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, 0.1)))
    assert twisted.with_curvature(0.1, 0.0).stiffness[2, 3] != twisted.stiffness[2, 3]
    with pytest.raises(ValueError, match="centre of curvature"):
        straight.with_curvature(25.0, 0.0)            # radius 4 cm inside a 10 cm deep section
    with pytest.raises(ValueError, match="axial_points"):
        dataclasses.replace(straight, axial_points=None).with_curvature(0.1, 0.0)


@pytest.mark.parametrize("k", [(2.0, 0.0), (0.0, -3.0), (0.8, 2.5)])
def test_tension_centre_follows_the_corrected_stiffness(straight, k):
    """The tension centre is the point where an axial force gives no curvature: that of the
    corrected 6 x 6, as ``from_matrices`` finds it (it stayed at the origin before; at
    ``k_X = 2/m`` the 0.1 x 0.03 rectangle's moves to ``Y = -1.67 mm``)."""
    curved = straight.with_curvature(*k)
    ref = SectionAnalysis.from_matrices(curved.stiffness, frame="public")
    np.testing.assert_allclose(curved.tension_centre, ref.tension_centre, rtol=1e-9, atol=1e-12)
    assert curved.curvature == (float(k[0]), float(k[1]))
    assert straight.curvature is None
    assert curved.shear_centre == straight.shear_centre
    if k == (2.0, 0.0):
        assert curved.tension_centre[1] == pytest.approx(-1.671e-3, rel=2e-3)


def test_applying_twice_is_refused(straight):
    """A second ``with_curvature`` would add the correction again (K[eps, kappa_X] doubled)."""
    once = straight.with_curvature(2.0, 0.0)
    with pytest.raises(ValueError, match="already applied"):
        once.with_curvature(2.0, 0.0)
    assert once.with_curvature(0.0, 0.0) is once


def test_sections_with_loads_or_damping_are_refused(mesh, straight):
    from laminate_constitutive_model import HygrothermalState

    hot = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), hygrothermal={"hot": HygrothermalState(delta_temperature=10.0)})
    with pytest.raises(NotImplementedError, match="with_curvature"):
        hot.with_curvature(1.0, 0.0)
    damped = dataclasses.replace(straight, damping=0.01 * straight.stiffness)
    with pytest.raises(NotImplementedError, match="with_curvature"):
        damped.with_curvature(1.0, 0.0)
