"""``SolidSection``: the 2D finite-element section in the public frame (``axes``)."""

import numpy as np
import pytest

from anisotropic_section_model import SolidSection, axes
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate

E, NU, RHO = 70e9, 0.3, 2700.0
# the section mesh is in the kernel's swapped order (x, y) = (Y, X), like every kernel mesh;
# SolidSection's results are in B (X, Y)
XC, YC = 0.05, 0.02  # the box's centre in the mesh's (x, y), so (X, Y) = (YC, XC) in B
B, H, T = 0.20, 0.10, 2e-3  # wider along the mesh's x (B's Y) than along its y (B's X)
CENTRE = (YC, XC)  # in B


@pytest.fixture(scope="module")
def section():
    pts = {1: (XC - B / 2, YC - H / 2), 2: (XC + B / 2, YC - H / 2),
           3: (XC + B / 2, YC + H / 2), 4: (XC - B / 2, YC + H / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    lams = {1: WallLaminate.isotropic(E, NU, T, rho=RHO)}
    return SolidSection(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), lams, elements_along=4))


def test_stiffness_is_the_engine_stiffness_reordered(section):
    np.testing.assert_allclose(section.timoshenko_stiffness(), axes.from_engine(section.analysis.stiffness))


def test_public_axes_of_an_offset_box(section):
    K = section.timoshenko_stiffness(CENTRE)
    scale = np.abs(K).max()
    # about its centre an isotropic box has no couplings (to discretisation precision)
    off = K - np.diag(np.diag(K))
    assert np.abs(off).max() < 1e-6 * scale
    EA = E * 2 * (B + H) * T
    assert K[2, 2] == pytest.approx(EA, rel=0.02)
    # kappa_Y bends about Y: EI_YY = int E X^2, smaller than EI_XX = int E Y^2 for a box
    # wider along Y
    EI_YY = E * T * (2 * B * (H / 2) ** 2 + 2 * H ** 3 / 12)
    assert K[4, 4] == pytest.approx(EI_YY, rel=0.03)
    assert K[3, 3] > 2.0 * K[4, 4]
    assert section.tension_centre == pytest.approx(CENTRE, abs=1e-9)
    assert section.shear_centre == pytest.approx(CENTRE, abs=1e-9)


def test_mass_matrix_about_the_origin(section):
    M = section.mass_matrix()
    m = RHO * 2 * (B + H) * T
    assert M[0, 0] == pytest.approx(m, rel=0.02)
    assert M[2, 3] == pytest.approx(m * CENTRE[1], rel=0.02)  # m Y_c
    assert M[2, 4] == pytest.approx(-m * CENTRE[0], rel=0.02)  # -m X_c
    np.testing.assert_allclose(section.mass_matrix(CENTRE)[2, 3:5], 0.0, atol=1e-9 * m)


def test_strain_response_inverts_the_stiffness(section):
    f = np.array([1.0, -2.0, 3e3, 40.0, -50.0, 6.0])
    e = section.strain_response(f)
    np.testing.assert_allclose(section.timoshenko_stiffness() @ e, f, rtol=1e-8, atol=1e-8)
    assert section.GJ_free == pytest.approx(1.0 / np.linalg.inv(section.timoshenko_stiffness())[5, 5])
