"""Closed-form section properties against meshed rectangles and the thin-walled analysis."""

import pytest

from anisotropic_section_model.closed_form import channel_properties, i_section_properties, rectangle_properties
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.section_analysis import stiffness_about

MAT = SolidMaterial.isotropic(1.0, 0.3)


def _moments(rectangles):
    """A, int z^2 and int y^2 of (b along y, h along z, centre) rectangles, about the origin."""
    out = dict(A=0.0, I_yy=0.0, I_zz=0.0)
    for b, h, centre in rectangles:
        p = SectionMesh.rectangle(b, h, 2, 2, MAT, centre=centre).properties()
        for k in out:
            out[k] += p[k]
    return out


def _check_constants(c):
    assert c["I_p"] == pytest.approx(c["I_y"] + c["I_z"])
    assert c["I_x"] == c["I_p"]          # section.txt's name for I_p
    assert c["J_t"] < c["I_p"]


def test_rectangle_axes():
    c = rectangle_properties(0.04, 0.1)          # width along y, height along z
    m = _moments([(0.04, 0.1, (0.0, 0.0))])
    assert c["I_y"] == pytest.approx(m["I_yy"])  # int z^2
    assert c["I_z"] == pytest.approx(m["I_zz"])  # int y^2
    _check_constants(c)


def test_i_section_strong_axis_is_i_y():
    b, h_w, t_f, t_w = 0.1, 0.2, 0.01, 0.006
    c = i_section_properties(b, h_w, t_f, t_w)
    z_f = (h_w + t_f) / 2
    m = _moments([(b, t_f, (0.0, z_f)), (b, t_f, (0.0, -z_f)), (t_w, h_w, (0.0, 0.0))])
    assert c["A"] == pytest.approx(m["A"])
    assert c["I_y"] == pytest.approx(m["I_yy"])  # flanges far out in z: the strong axis
    assert c["I_z"] == pytest.approx(m["I_zz"])
    assert c["I_y"] > 10 * c["I_z"]
    _check_constants(c)


def test_channel_matches_the_thin_walled_analysis():
    b, h, t_f, t_w = 0.1, 0.2, 0.002, 0.003
    c = channel_properties(b, h, t_f, t_w)
    pts = {1: (b, h / 2), 2: (0.0, h / 2), 3: (0.0, -h / 2), 4: (b, -h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1)]
    lams = {1: WallLaminate.isotropic(1.0, 0.3, t_f), 2: WallLaminate.isotropic(1.0, 0.3, t_w)}
    a = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), lams, hoop="free")
    yc, zc = a.tension_centre
    K = stiffness_about(a.stiffness, yc, zc)
    assert yc == pytest.approx(b * b * t_f / c["A"], rel=1e-9)
    assert K[1, 1] == pytest.approx(c["I_y"], rel=1e-6)    # E = 1: EI_y = int z^2
    assert K[2, 2] == pytest.approx(c["I_z"], rel=1e-6)
    # the shear centre is outside the web, on the side away from the flanges
    assert a.shear_centre[0] - yc == pytest.approx(c["y_sc"], rel=1e-3)
    assert yc + c["y_sc"] < 0.0
    _check_constants(c)


@pytest.mark.parametrize("b, h", [(0.05, 0.05), (0.02, 0.1), (0.1, 0.01)])
def test_rectangle_torsion_constant_matches_the_solid_section(b, h):
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    E, nu = 1.0, 0.3
    G = E / (2 * (1 + nu))
    mesh = SectionMesh.rectangle(b, h, max(4, round(12 * b / min(b, h))), max(4, round(12 * h / min(b, h))),
                                 SolidMaterial.isotropic(E, nu))
    J_fe = SolidSectionAnalysis(mesh).stiffness[5, 5] / G
    assert rectangle_properties(b, h)["J_t"] == pytest.approx(J_fe, rel=5e-3)
