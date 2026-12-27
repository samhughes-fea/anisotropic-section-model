"""Geometric integrals become a reduced beam section, with no wall graph."""

import math

import pytest

from anisotropic_section_model.geometry_to_properties import (
    principal_axes_from_mass,
    principal_axes_from_moments,
    reduced_section_from_integrals,
)
from anisotropic_section_model.section_analysis import SectionAnalysis


def _rotated_product(ixx, iyy, ixy, theta):
    c, s = math.cos(theta), math.sin(theta)
    ixy2 = s * c * (ixx - iyy) + (c * c - s * s) * ixy
    ixx2 = c * c * ixx + s * s * iyy - 2.0 * s * c * ixy
    return ixx2, ixy2


def test_centres_follow_the_centroid_and_warping_is_zero():
    section = reduced_section_from_integrals({
        "area": 0.02,
        "centroid": (0.10, -0.04),
        "ixx": 4.0e-4,
        "iyy": 1.0e-4,
        "ixy": 0.0,
    }, density=1500.0)
    assert section.elastic_centre == (0.10, -0.04)
    assert section.shear_centre == section.elastic_centre
    assert section.mass_centre == section.centroid
    assert section.mass == 1500.0 * 0.02
    assert section.warping_constant == 0.0
    assert section.torsion_constant == 0.0
    assert section.principal_angle == 0.0
    assert math.isclose(section.principal_moments[0], 4.0e-4)
    assert math.isclose(section.principal_moments[1], 1.0e-4)


def test_a_product_moment_sets_the_principal_axes():
    ixx = iyy = 2.0
    ixy = 1.0
    section = reduced_section_from_integrals({
        "area": 1.0, "centroid_x": 0.0, "centroid_y": 0.0,
        "ixx": ixx, "iyy": iyy, "ixy": ixy,
    })
    assert math.isclose(section.principal_angle, -math.pi / 4.0)
    assert math.isclose(section.principal_moments[0], 3.0)
    assert math.isclose(section.principal_moments[1], 1.0)
    ixx2, ixy2 = _rotated_product(ixx, iyy, ixy, section.principal_angle)
    assert abs(ixy2) < 1e-12
    assert abs(ixx2 - section.principal_moments[0]) < 1e-12


def test_origin_moments_keep_a_cap_offset():
    # A strip of area 0.02 whose mid-line sits 0.05 m off the axis. The
    # centroidal second moment is the strip's own; the offset is the centroid.
    area = 0.02
    e = 0.05
    section = reduced_section_from_integrals({
        "area": area,
        "centroid": (0.0, e),
        "ixx_origin": area * e * e,
        "iyy_origin": 0.02 / 12.0,
        "ixy_origin": 0.0,
    })
    assert section.centroid == (0.0, e)
    assert abs(section.ixx) < 1e-15
    assert section.elastic_centre[1] == e
    assert section.shear_centre[1] == e


def test_principal_axes_helper_matches_the_reduced_section():
    ixx, iyy, ixy = 4.0, 1.0, 0.5
    theta, moments = principal_axes_from_moments(ixx, iyy, ixy)
    section = reduced_section_from_integrals({
        "area": 1.0, "centroid": (0.0, 0.0), "ixx": ixx, "iyy": iyy, "ixy": ixy,
    })
    assert math.isclose(theta, section.principal_angle)
    assert math.isclose(moments[0], section.principal_moments[0])
    assert math.isclose(moments[1], section.principal_moments[1])
    ixx2, ixy2 = _rotated_product(ixx, iyy, ixy, theta)
    assert abs(ixy2) < 1e-12
    assert abs(ixx2 - moments[0]) < 1e-12


def test_full_section_exports_principal_axes():
    rho, A, I_y, I_z = 1000.0, 1.0e-3, 1.0e-7, 4.0e-7
    sa = SectionAnalysis.from_isotropic(E=70e9, G=27e9, A=A, I_YY=I_y, I_XX=I_z, J_t=I_y + I_z, rho=rho)
    theta, moments = principal_axes_from_mass(sa.mass)
    assert sa.principal_angle == theta
    assert sa.principal_moments == moments
    assert math.isclose(theta, 0.0, abs_tol=1e-12)    # the larger moment, I_XX, is about X
    assert math.isclose(moments[0], rho * I_z)
    assert math.isclose(moments[1], rho * I_y)


@pytest.mark.parametrize("degrees", [0, 20, 45, 70, 90, -20, -45])
@pytest.mark.parametrize("frame", ["B", "engine"])
def test_mass_principal_axis_of_a_turned_strip_is_across_it(degrees, frame):
    """The larger moment of a strip turned by any angle is about the axis across it (#430)."""
    a, m, long, thin, x0, y0 = math.radians(degrees), 2.0, 0.3, 0.001, 0.4, -0.7
    c, s = math.cos(a), math.sin(a)
    xx = m * (long * c * c + thin * s * s + x0 * x0)
    yy = m * (long * s * s + thin * c * c + y0 * y0)
    xy = m * ((long - thin) * c * s + x0 * y0)
    mass = ({"m": m, "X_m": x0, "Y_m": y0, "I_YY": xx, "I_XX": yy, "I_XY": xy} if frame == "B" else
            {"m": m, "y_m": x0, "z_m": y0, "I_zz": xx, "I_yy": yy, "I_yz": xy})
    theta, moments = principal_axes_from_mass(mass)
    assert math.isclose(math.cos(theta - a), 0.0, abs_tol=1e-12)
    assert math.isclose(moments[0], m * long)
    assert math.isclose(moments[1], m * thin, rel_tol=1e-9)
