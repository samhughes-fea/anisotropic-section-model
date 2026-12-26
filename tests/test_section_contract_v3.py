"""Section-provider contract v3: sections in frame B, plain derivatives, torsion and polar constants."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from laminate_constitutive_model.laminate_mechanics import Ply
from anisotropic_section_model import SECTION_API_VERSION, axes
from anisotropic_section_model.section_analysis import MASS_KEYS, SECTION_CONSTANTS, SectionAnalysis, _convert
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, ThinWalledSectionAnalysis, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, SectionAnalysisDerivative,
                                                                     section_analysis_derivative, section_derivative)

CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)


def _box(d_angle=0.0, d_thickness=0.0):
    """An off-centre, unbalanced CFRP box: every coupling is non-zero, kappa_y included."""
    pts = {1: (-0.08, -0.03), 2: (0.12, -0.03), 3: (0.12, 0.07), 4: (-0.08, 0.07)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 2)]
    lams = {1: WallLaminate([Ply(CFRP, 1e-3 + d_thickness, 30.0 + d_angle), Ply(CFRP, 1e-3, 0.0)]),
            2: WallLaminate([Ply(CFRP, 1.5e-3, 45.0), Ply(CFRP, 1.5e-3, -45.0)])}
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), lams)


def test_package_declares_contract_3_x():
    assert SECTION_API_VERSION == (3, 22)


T4 = axes._engine_to_b_matrix(6)[np.ix_((2, 3, 4, 5), (0, 1, 2, 5))]


def test_thin_walled_and_solid_sections_are_the_engine_matrices_in_b():
    tw = _box()
    sa = SectionAnalysis.from_thin_walled(tw)
    assert sa.frame == "B"
    np.testing.assert_array_equal(sa.stiffness, axes.from_engine(tw.stiffness))
    np.testing.assert_array_equal(sa.classical_stiffness, T4 @ tw.classical_stiffness @ T4.T)
    np.testing.assert_array_equal(sa.shear_centre, tw.shear_centre[::-1])
    np.testing.assert_array_equal(sa.axial_points[:, :2], np.asarray(tw.axial_points)[:, 1::-1])
    assert set(sa.mass) == set(MASS_KEYS)
    assert sa.mass["X_m"] == tw.mass_properties["z_m"] and sa.mass["I_XX"] == tw.mass_properties["I_zz"]
    mesh = SectionMesh.from_thin_walled(tw.section, tw.laminates, elements_along=2)
    so = SolidSectionAnalysis(mesh)
    ss = SectionAnalysis.from_solid(so)
    np.testing.assert_array_equal(ss.stiffness, axes.from_engine(so.stiffness))


def test_mass_matrix_is_beamdyns_form_in_b():
    sa = SectionAnalysis.from_thin_walled(_box())
    props = _convert(sa, False).mass
    expected = axes.mass_matrix(props)
    expected[5, 5] = props["I_p"]
    np.testing.assert_allclose(sa.mass_matrix(), expected, rtol=0, atol=1e-15 * np.abs(expected).max())
    m = sa.mass
    assert sa.mass_matrix()[2, 3] == pytest.approx(m["m"] * m["Y_m"])
    assert sa.mass_matrix()[2, 4] == pytest.approx(-m["m"] * m["X_m"])


def test_conversion_to_the_engine_and_back_is_exact_for_every_field():
    sa = SectionAnalysis.from_thin_walled(_box(), gbt_modes=2, gbt_shear_modes=1)
    back = _convert(_convert(sa, False), True)
    for f in dataclasses.fields(sa):
        a, b = getattr(sa, f.name), getattr(back, f.name)
        if isinstance(a, tuple) and a and isinstance(a[0], np.ndarray):
            for x, y in zip(a, b):
                np.testing.assert_array_equal(x, y, err_msg=f.name)
        elif isinstance(a, np.ndarray):
            np.testing.assert_array_equal(a, b, err_msg=f.name)
        else:
            assert a == b, f.name


def test_bending_in_b_couples_x_with_kappa_y():
    """The fibre strain is eps + Y kappa_X - X kappa_Y: a section whose tension centre sits at
    X_t > 0 has C[eps, kappa_Y] = -EA X_t about the origin."""
    sa = SectionAnalysis.from_thin_walled(_box())
    X_t, Y_t = sa.tension_centre
    assert X_t > 0.0
    C = sa.classical_stiffness
    assert C[0, 2] == pytest.approx(-C[0, 0] * X_t, rel=1e-6)
    assert C[0, 1] == pytest.approx(C[0, 0] * Y_t, rel=1e-6)


def test_pretwist_about_plus_z_uses_the_b_fibre_strain():
    sa = SectionAnalysis.from_thin_walled(_box())
    k = 0.2
    X, Y, wE = sa.axial_points.T
    r2 = X * X + Y * Y
    dD = sa.with_pretwist(k).stiffness - sa.stiffness
    np.testing.assert_allclose(dD[2:5, 5], k * np.array([wE @ r2, wE @ (Y * r2), -(wE @ (X * r2))]), rtol=1e-12)
    assert dD[5, 5] == pytest.approx(k * k * wE @ (r2 * r2), rel=1e-12)


def test_station_modifiers_refuse_a_converted_section():
    sa = dataclasses.replace(SectionAnalysis.from_thin_walled(_box()), frame="element")
    with pytest.raises(ValueError, match="frame B"):
        sa.with_pretwist(0.1)


def test_from_matrices_takes_b_by_default():
    sa = SectionAnalysis.from_thin_walled(_box())
    t = SectionAnalysis.from_matrices(sa.stiffness, sa.mass_matrix())
    np.testing.assert_allclose(t.stiffness, sa.stiffness, rtol=1e-12, atol=1e-9 * np.abs(sa.stiffness).max())
    np.testing.assert_allclose(t.shear_centre, sa.shear_centre, rtol=1e-6, atol=1e-12)
    np.testing.assert_allclose(t.tension_centre, sa.tension_centre, rtol=1e-6, atol=1e-12)
    np.testing.assert_allclose(t.mass_matrix(), sa.mass_matrix(), rtol=1e-12, atol=1e-15)
    with pytest.warns(DeprecationWarning, match="engine"):
        e = SectionAnalysis.from_matrices(axes.to_engine(sa.stiffness), frame="engine")
    np.testing.assert_allclose(e.stiffness, sa.stiffness, rtol=1e-12, atol=1e-9 * np.abs(sa.stiffness).max())


def test_isotropic_constants_and_the_polar_moment():
    kw = dict(E=70e9, G=26e9, A=0.01, I_XX=5e-6, I_YY=2e-5, J_t=1e-5, rho=2700.0, Gamma=3e-9)
    sa = SectionAnalysis.from_isotropic(**kw, I_p=3e-5)
    c = sa.section_constants
    assert set(c) == set(SECTION_CONSTANTS)
    assert c["I_p"] == 3e-5 and c["J_t"] == 1e-5
    assert sa.stiffness[5, 5] == pytest.approx(26e9 * 1e-5)          # G J_t: stiffness only
    assert sa.mass_matrix()[5, 5] == pytest.approx(2700.0 * 3e-5)     # rho I_p: mass only
    assert sa.stiffness[3, 3] == pytest.approx(70e9 * 5e-6)           # EI_XX against kappa_X
    assert sa.stiffness[4, 4] == pytest.approx(70e9 * 2e-5)           # EI_YY against kappa_Y
    assert sa.mass["I_XX"] == pytest.approx(2700.0 * 5e-6)
    assert SectionAnalysis.from_isotropic(**kw).section_constants["I_p"] == pytest.approx(2.5e-5)
    assert SectionAnalysis.from_thin_walled(_box()).section_constants is None


def test_isotropic_contract_v2_names_warn_and_agree():
    new = SectionAnalysis.from_isotropic(E=70e9, G=26e9, A=0.01, I_XX=5e-6, I_YY=2e-5, J_t=1e-5, X_sc=0.01,
                                         Y_sc=-0.02)
    with pytest.warns(DeprecationWarning):
        old = SectionAnalysis.from_isotropic(E=70e9, G=26e9, A=0.01, I_z=5e-6, I_y=2e-5, J_t=1e-5, z_sc=0.01,
                                             y_sc=-0.02)
    np.testing.assert_array_equal(old.stiffness, new.stiffness)
    np.testing.assert_allclose(SectionAnalysis.from_matrices(new.stiffness).shear_centre, (0.01, -0.02), rtol=1e-9)
    with pytest.raises(TypeError):
        SectionAnalysis.from_isotropic(E=70e9, G=26e9, A=0.01, I_XX=5e-6, I_z=5e-6, I_YY=2e-5, J_t=1e-5)


@pytest.mark.parametrize("kind", ["angle", "thickness"])
def test_section_analysis_derivative_matches_central_differences(kind):
    p = LayupParameter(1, 0, kind)
    tw = _box()
    sa = SectionAnalysis.from_thin_walled(tw)
    d = section_analysis_derivative(sa, section_derivative(tw, p, benscoter=True))
    assert isinstance(d, SectionAnalysisDerivative)
    h = 1e-2 if kind == "angle" else 1e-7
    key = "d_angle" if kind == "angle" else "d_thickness"
    plus, minus = (SectionAnalysis.from_thin_walled(_box(**{key: s})) for s in (h, -h))
    for name in ("stiffness", "classical_stiffness", "benscoter_stiffness"):
        fd = (getattr(plus, name) - getattr(minus, name)) / (2 * h)
        np.testing.assert_allclose(getattr(d, name), fd, rtol=1e-4, atol=1e-6 * np.abs(fd).max(), err_msg=name)
    fd = (plus.mass_matrix() - minus.mass_matrix()) / (2 * h)
    np.testing.assert_allclose(d.mass_matrix, fd, rtol=1e-4, atol=1e-8 * max(np.abs(fd).max(), 1e-30))
