"""Loads along the beam, thermal end zones and superposed strength checks on shear-deformable
walls (``solid.WallMesh``, R2 section 3.12), against closed forms and the 2D mesh."""

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalState, create_default_library

from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.section_loads import SectionLoads
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

T300 = create_default_library().get("T300/5208")
ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
COLD = HygrothermalState(delta_temperature=-100.0)
RATES = (0.02, 0.03, 0.05)
P, R, T = 1e5, 0.1, 4e-3
BOX = [(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)]


def lam(*plies):
    return WallLaminate([make_ply(m, t, a) for m, t, a in plies])


def loop(points, ids=(1,)):
    n = len(points)
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, ids[i % len(ids)]) for i in range(n)])


SECTIONS = {
    "aluminium": (loop(BOX), {1: lam((ALU, T, 0))}),
    "coupled": (loop(BOX, (1, 2, 3, 2)), {1: lam((T300, 4e-3, -20)), 3: lam((T300, 4e-3, 20)),
                                          2: lam((T300, 1e-3, 20), (T300, 2e-3, -20), (T300, 1e-3, 20))}),
}


def walls(name, **kw):
    return SolidSectionAnalysis(WallMesh.from_thin_walled(*SECTIONS[name], elements_along=2), **kw)


def solid(name, **kw):
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(*SECTIONS[name], elements_along=24, rows_per_ply=2), **kw)


def tube(n):
    points = [(R * np.cos(a), R * np.sin(a)) for a in np.linspace(0.0, 2.0 * np.pi, n + 1)[:-1]]
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(loop(points), {1: lam((ALU, T, 0))}))
    inside = R * np.cos(np.pi / n)
    return an, SectionLoad.pressure(an.mesh, P, where=lambda y, z: np.hypot(y, z) < inside)


def membrane(n):
    """The n-sided tube's mean hoop stress: the pressure acts on its inner faces."""
    return P * (R * np.cos(np.pi / n) - T / 2.0) / T


def inside(y, z):
    return abs(y) < 0.1999 and abs(z) < 0.0999


def hoop_and_weight(an, stresses):
    """The stress along the wall at each point, and the point's area."""
    a = np.radians([an.mesh.alpha[p.element] for p in an._points])
    c, s = np.cos(a), np.sin(a)
    return stresses[:, 1] * c * c + stresses[:, 2] * s * s + 2.0 * c * s * stresses[:, 3], np.array([p.weight for p in an._points])


@pytest.mark.parametrize("n, tol", [(16, 0.025), (64, 0.002)])
def test_pressurised_tube_reaches_lames_membrane_limit(n, tol):
    """``p R_i / t`` round the wall, ``R_i`` the inner radius: Lame's mean hoop stress. The
    n-sided tube is ``cos(pi / n)`` of the circle's radius across its flats."""
    an, load = tube(n)
    r = SectionLoads(an).response(load)
    assert np.abs(load.resultant(an.mesh)).max() < 1e-9 * P * R
    hoop, w = hoop_and_weight(an, np.array([s[3] for s in r.stresses]))
    assert hoop @ w / w.sum() == pytest.approx(membrane(n), rel=tol)
    # no section force, so the tube shortens by Poisson's ratio times the hoop strain
    assert r.strain_offset[0] == pytest.approx(-0.3 * membrane(n) / 70e9, rel=tol)


def test_outline_is_both_faces_and_the_free_ends():
    """The pressure all round one wall has no resultant, and on one face it is ``p b``."""
    b, alpha = 0.3, np.radians(30.0)
    e = np.array([np.cos(alpha), np.sin(alpha)])
    geo = MidlineGeometry({1: (0.0, 0.0), 2: tuple(b * e)}, [MidlineWall(1, 1, 2, 1)])
    mesh = WallMesh.from_thin_walled(geo, {1: lam((ALU, T, 0), (ALU, 2 * T, 0))}, elements_along=3)
    assert np.abs(SectionLoad.pressure(mesh, P).resultant(mesh)).max() < 1e-9 * P * b
    n = np.array([-e[1], e[0]])
    top = SectionLoad.pressure(mesh, P, where=lambda y, z: n @ (y, z) > 1.4 * T).resultant(mesh)
    assert top[3:5] == pytest.approx(-P * b * n, rel=1e-12)
    assert top[5] == pytest.approx(-P * b * b / 2.0, rel=1e-12)
    # an end face carries the pressure over the wall's thickness
    end = SectionLoad.pressure(mesh, P, where=lambda y, z: e @ (y, z) > b * (1.0 - 1e-9)).resultant(mesh)
    assert end[3:5] == pytest.approx(-P * 3 * T * e, rel=1e-12)


@pytest.mark.parametrize("curvature", [None, RATES], ids=["straight", "curved and twisted"])
@pytest.mark.parametrize("name", list(SECTIONS))
def test_weight_and_spin_on_a_box_are_the_solid_sections(name, curvature):
    a, b = walls(name, initial_curvature=curvature), solid(name, initial_curvature=curvature)
    got, ref = [], []
    for an, out in ((a, got), (b, ref)):
        for load in (SectionLoad.gravity(an.mesh, (1.0, 2.0, -9.81), initial_curvature=curvature),
                     SectionLoad.centrifugal(an.mesh, 10.0, (0.0, 0.0, 1.0), 20.0, initial_curvature=curvature)):
            r = SectionLoads(an).response(load)
            assert np.abs(r.force_rate + r.resultant).max() < 1e-6 * np.abs(r.resultant).max()
            out.append(r)
    for r, s in zip(got, ref):
        assert np.abs(r.resultant - s.resultant).max() < 1e-3 * np.abs(s.resultant).max()
        assert np.abs(r.strain_offset - s.strain_offset).max() < 0.08 * np.abs(s.strain_offset).max()


@pytest.mark.parametrize("curvature", [None, RATES], ids=["straight", "curved and twisted"])
def test_pressurised_aluminium_box_is_the_solid_section(curvature):
    out = []
    for an in (walls("aluminium", initial_curvature=curvature), solid("aluminium", initial_curvature=curvature)):
        load = SectionLoad.pressure(an.mesh, P, where=inside, initial_curvature=curvature)
        out.append(SectionLoads(an).response(load).strain_offset)
    assert np.abs(out[0] - out[1]).max() < 0.05 * np.abs(out[1]).max()


def test_pressure_on_off_axis_corners_is_a_listed_limit():
    """R2 section 6: a wall's twisting moment stops at a corner that is a point, so the twist a
    pressure gives a [20/-20]s box is lost; the solid corner passes it on."""
    laminates = {1: lam(*[(T300, 1e-3, a) for a in (20, -20, -20, 20)])}
    points = []                                  # a point 12 mm from each corner: small 2D elements there
    for p, q in zip(np.array(BOX), np.roll(BOX, -1, axis=0)):
        t = 0.012 * (q - p) / np.linalg.norm(q - p)
        points += [p, p + t, q - t]
    geo = loop([tuple(p) for p in points])
    twist = []
    for mesh in (WallMesh.from_thin_walled(geo, laminates, elements_along=2),
                 SectionMesh.from_thin_walled(geo, laminates, elements_along=12)):
        an = SolidSectionAnalysis(mesh)
        twist.append(SectionLoads(an).response(SectionLoad.pressure(mesh, P, where=inside)).strain_offset[5])
    assert twist[1] == pytest.approx(-1.34e-4, rel=0.05)
    assert abs(twist[0]) < 0.1 * abs(twist[1])


@pytest.mark.parametrize("end, curvature", [("free", None), ("clamped", RATES)],
                         ids=["free, straight", "clamped, curved and twisted"])
def test_thermal_end_zone_of_the_coupled_box(end, curvature):
    """The axial force the upper wall builds up from the end of a cooled beam: within 4 % of
    its value far from the end, from one wall depth (0.2 m) on."""
    force = []
    for an in (walls("coupled", initial_curvature=curvature), solid("coupled", initial_curvature=curvature)):
        z = HygrothermalEndZone(an, COLD, end=end, n_modes=40)
        top = [e for e, (laminate, _) in enumerate(an.mesh.plies) if laminate == 3]
        force.append(np.array([z.section_force_of(top, x) for x in (0.2, 0.4, 20.0)]))
    assert np.abs(force[0] - force[1]).max() < 0.04 * abs(force[1][-1])


def test_strength_check_superposes_pressure_and_axial_force():
    """The tube under ``p`` and ``N``: hoop ``p R_i / t`` and axial ``N / A``."""
    an, load = tube(64)
    strength = material_strength(Xt=300e6, Xc=300e6, Yt=300e6, Yc=300e6, S12=170e6)
    check = SectionStrength.from_solid(an, strength, loads={"pressure": load})
    assert check.load_kinds == {"pressure": "distributed"}
    N = 1e5
    F = np.array([0.0, 0.0, N, 0.0, 0.0, 0.0])           # frame B
    s = check.stresses(F, loads={"pressure": 2.0})
    both = check.stresses(F) + 2.0 * check.stresses(0.0 * F, loads={"pressure": 1.0})
    assert np.abs(s - both).max() < 1e-9 * np.abs(s).max()
    w = np.array([p.weight for p in an._points])
    assert w @ s[:, 0] == pytest.approx(N, rel=1e-6)
    # a 0 degree ply: its 2 axis runs round the tube
    assert w @ s[:, 1] / w.sum() == pytest.approx(2.0 * membrane(64), rel=2e-3)
