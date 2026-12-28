"""Curved wall elements (``solid.WallMesh.from_thin_walled(curves=)``, R2 section 3.14)."""

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalState, Laminate, ThroughThicknessProfile
from test_wall_corner import BOX, LAYUPS, curved, loop, pressed
from test_wall_corner import lam as corner_lam
from test_wall_mesh_curved import ALU, COLD, T300, lam

from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.hygrothermal import PlyCoordinates
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.wall_line import WallLine
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate

R, T = 0.1, 8e-3


def oval(n, inner, a=R, b=R, web=False):
    """An ellipse in ``n`` walls with ``inner`` points on each, with a straight web or without."""
    at = 2.0 * np.pi * np.arange(n) / n
    points = {i + 1: (a * np.cos(x), b * np.sin(x)) for i, x in enumerate(at)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]
    if web:
        walls.append(MidlineWall(n + 1, n // 4 + 1, 3 * n // 4 + 1, 1))
    steps = 2.0 * np.pi / n * np.arange(1, inner + 1) / (inner + 1)
    return MidlineGeometry(points, walls), {i + 1: [(a * np.cos(x + s), b * np.sin(x + s)) for s in steps] for i, x in enumerate(at)}


def test_a_line_through_points_is_measured_by_its_length():
    x = np.linspace(0.0, 0.5 * np.pi, 9)
    arc = R * np.column_stack([np.cos(x), np.sin(x)])
    line = WallLine(arc[0], arc[-1], arc[1:-1])
    assert line.length == pytest.approx(0.5 * np.pi * R, rel=1e-4)
    for u in (0.0, 0.2, 0.5, 0.9, 1.0):
        a = 0.5 * np.pi * u
        assert line.at(u) == pytest.approx(R * np.array([np.cos(a), np.sin(a)]), abs=1e-3 * T)
        assert line.normal(u) == pytest.approx([-np.cos(a), -np.sin(a)], abs=2e-3)
    with pytest.raises(ValueError, match="coincide"):
        WallLine((0.0, 0.0), (1.0, 0.0), [(0.0, 0.0)])


@pytest.mark.parametrize("n, tol", [(4, 1e-3), (8, 6e-5)])
def test_a_tube_of_a_few_curved_walls_is_the_exact_ring(n, tol):
    """``EA`` and ``EI`` of the ring; 64 straight walls are 3e-3 off in ``EI``."""
    geo, curves = oval(n, 3)
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, {1: lam(ALU, T, 0)}, corners="straining", curves=curves))
    out, inn = R + T / 2.0, R - T / 2.0
    K = an.stiffness
    assert K[0, 0] == pytest.approx(70e9 * np.pi * (out**2 - inn**2), rel=tol)
    assert K[1, 1] == pytest.approx(70e9 * np.pi / 4.0 * (out**4 - inn**4), rel=tol)
    assert K[5, 5] == pytest.approx(70e9 / 2.6 * np.pi / 2.0 * (out**4 - inn**4), rel=tol)


@pytest.mark.parametrize("angles", [(45, -45, -45, 45), (20, 20), (20, -20)], ids=str)
def test_a_laminated_tube_of_eight_curved_walls(angles):
    """Every flexibility against a 2D mesh of 128 sides."""
    laminates = {1: lam(T300, T / len(angles), *angles)}
    geo, curves = oval(8, 3)
    got, ref = (np.linalg.inv(SolidSectionAnalysis(m).stiffness) for m in (
        WallMesh.from_thin_walled(geo, laminates, corners="straining", curves=curves),
        SectionMesh.from_thin_walled(oval(128, 0)[0], laminates, elements_along=1)))
    assert np.diag(got) == pytest.approx(np.diag(ref), rel=5e-3)


@pytest.mark.parametrize("twist", [None, (0.0, 0.0, 0.1)], ids=["straight", "twisted"])
@pytest.mark.parametrize("junctions", ["points", "faces"])
@pytest.mark.parametrize("corners", ["rigid", "straining"])
def test_a_cooled_oval_with_a_web_shrinks_as_one_body(corners, junctions, twist):
    """Aluminium has no stress in it, wherever the web stands and the reference line is. (A web that
    ends at a face does not follow the thickening of the wall it stands on: 2 % of the twist's change.)"""
    geo, curves = oval(8, 3, a=0.2, web=True)
    laminates = {1: WallLaminate([lam(ALU, 2e-3, 0).lcm_plies[0]] * 2, offset=2e-3)}
    mesh = WallMesh.from_thin_walled(geo, laminates, corners=corners, junctions=junctions, curves=curves)
    an = SolidSectionAnalysis(mesh, initial_curvature=twist)
    r = an.hygrothermal(COLD)
    assert r.free_strains == pytest.approx([-2.3e-3, 0, 0, 0, 0, 0], abs=6e-6 if junctions == "faces" else 1e-6)
    assert max(np.abs(s.stress).max() for s in an.point_stresses(hygrothermal=r)) < 2e-3 * 70e9 * 2.3e-3


@pytest.mark.parametrize("name", ["20/-20", "one ply", "30/-10"])
def test_one_curved_wall_per_corner_of_a_box_under_pressure(name):
    """Corners of 30 mm radius against a fine 2D mesh: twist and the strain along the beam."""
    r, points, curves = 0.03, [], {}
    for i, (y, z) in enumerate(BOX):
        a = np.pi + 0.5 * np.pi * (i + np.arange(5) / 4)
        arc = np.array([y - np.sign(y) * r, z - np.sign(z) * r]) + r * np.column_stack([np.cos(a), np.sin(a)])
        points += [arc[0], arc[4]]
        curves[2 * i + 1] = arc[1:4]
    laminates, fine = {1: corner_lam(LAYUPS[name])}, curved(n=24)
    _, ref = pressed(SectionMesh.from_thin_walled(loop(fine), laminates, elements_along=2, rows_per_ply=1), fine)
    _, got = pressed(WallMesh.from_thin_walled(loop(points), laminates, corners="straining", curves=curves), curved(n=48))
    assert got[5] == pytest.approx(ref[5], rel=0.04 if name == "30/-10" else 0.015)
    assert got[0] == pytest.approx(ref[0], abs=1e-6)


def test_a_gradient_through_a_curved_wall_is_read_at_the_points_height():
    """The ply coordinate of every point, and with it a gradient's free strain, is the one of a
    tube of many straight walls."""
    laminates = {1: WallLaminate(lam(T300, T / 2, 0, 90).lcm_plies, offset=1e-3)}
    profile = ThroughThicknessProfile.from_state(HygrothermalState(delta_temperature=-60.0, temperature_gradient=5.0e3),
                                                 Laminate(list(laminates[1].lcm_plies), offset=1e-3))
    geo, curves = oval(8, 3)
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates, corners="straining", curves=curves))
    coords = PlyCoordinates(an.mesh)
    for p in an._points[::7]:
        lo, hi = an.mesh.heights[p.element]
        height = R - np.hypot(p.y, p.z)                       # normals point to the centre
        assert coords.zeta(p.element, p.y, p.z) == pytest.approx((2.0 * height - lo - hi) / (hi - lo), abs=0.01)
    many = SolidSectionAnalysis(WallMesh.from_thin_walled(oval(96, 0)[0], laminates, corners="straining"))
    a, b = (x.hygrothermal(profile).free_strains[0] for x in (an, many))
    assert a == pytest.approx(b, rel=2e-3)


def test_what_curves_refuse():
    geo, curves = oval(8, 1)
    with pytest.raises(ValueError, match="does not have"):
        WallMesh.from_thin_walled(geo, {1: lam(ALU, T, 0)}, curves={99: [(0.0, 0.0)]})
    with pytest.raises(NotImplementedError, match="curved"):
        WallMesh.from_thin_walled(geo, {1: lam(ALU, T, 0)}, curves=curves).taper_rates(geo, {1: 0.0})


def test_a_strength_check_reads_the_plies_axes_along_a_curved_wall():
    """A pressurised tube's hoop stress is all across the fibres of plies along the beam."""
    geo, curves = oval(8, 3)
    mesh = WallMesh.from_thin_walled(geo, {1: lam(ALU, T, 0)}, corners="straining", curves=curves)
    an, load = SolidSectionAnalysis(mesh), SectionLoad.pressure(mesh, 1e5, where=lambda y, z: np.hypot(y, z) < R)
    strength = material_strength(Xt=300e6, Xc=300e6, Yt=300e6, Yc=300e6, S12=170e6)
    s = SectionStrength.from_solid(an, strength, loads={"p": load}).stresses(np.zeros(6), loads={"p": 1.0})
    hoop, w = 1e5 * (R - T / 2.0) / T, np.array([p.weight for p in an._points])
    assert w @ s[:, 1] / w.sum() == pytest.approx(hoop, rel=5e-3)
    assert np.abs(s[:, 5]).max() < 0.01 * hoop


def test_decaying_modes_of_a_laminated_tube():
    """Ovalisation and the next modes within 1 % of a 2D mesh of 48 sides."""
    laminates = {1: lam(T300, T / 8, 45, -45, -45, 45)}
    geo, curves = oval(8, 3)
    a, b = (np.sort([abs(m.lam.real) for m in SectionSpectrum(SolidSectionAnalysis(mesh), n_modes=8).modes]) for mesh in (
        WallMesh.from_thin_walled(geo, laminates, corners="straining", curves=curves),
        SectionMesh.from_thin_walled(oval(48, 0)[0], laminates, elements_along=1)))
    assert a == pytest.approx(b, rel=0.01)
