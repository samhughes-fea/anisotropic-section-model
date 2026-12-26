"""Shear-deformable walls on curved and twisted beams, and their thermal response
(``solid.WallMesh``, R2 section 3.12)."""

import numpy as np
import pytest
from laminate_constitutive_model import (HygrothermalProperties, HygrothermalState, Laminate, PlyProfile,
                                         ThroughThicknessProfile, create_default_library)

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.hygrothermal import PlyCoordinates
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

T300 = create_default_library().get("T300/5208")
G_ALU = 70e9 / 2.6
ALU = card_from_constants(70e9, 70e9, G_ALU, 0.3, G_ALU, G_ALU, 2700.0, hygrothermal=HygrothermalProperties(23e-6, 23e-6))
COLD = HygrothermalState(delta_temperature=-100.0)
BOX = [(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)]
CHANNEL = [(0.1, -0.1), (0.0, -0.1), (0.0, 0.1), (0.1, 0.1)]
#: (k_X, k_Y, k_Z) in 1/m: a twist, a curvature, and both
RATES = {"twisted": (0.0, 0.0, 0.05), "curved": (0.05, 0.0, 0.0), "curved and twisted": (0.02, 0.03, 0.05)}


def lam(card, thickness, *angles):
    return WallLaminate([make_ply(card, thickness, a) for a in angles])


def loop(points, ids=(1,), closed=True):
    n = len(points)
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, ids[i % len(ids)])
                            for i in range(n if closed else n - 1)])


SECTIONS = {
    "aluminium box": (loop(BOX), {1: lam(ALU, 4e-3, 0)}),
    "coupled box": (loop(BOX, (1, 2, 3, 2)), {1: lam(T300, 2e-3, -20, -20), 3: lam(T300, 2e-3, 20, 20),
                                              2: lam(T300, 1e-3, 20, -20, -20, 20)}),
    "channel": (loop(CHANNEL, closed=False), {1: lam(ALU, 4e-3, 0)}),
}


def walls(name, **kw):
    geo, laminates = SECTIONS[name]
    return SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates), **kw)


def solid(name, **kw):
    geo, laminates = SECTIONS[name]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, laminates, elements_along=24, rows_per_ply=2), **kw)


@pytest.mark.parametrize("name", list(SECTIONS))
@pytest.mark.parametrize("geometry", list(RATES))
def test_curvature_and_twist_change_the_stiffness_as_on_the_solid_section(name, geometry):
    """What an initial curvature and twist do to the 6 x 6, against the 2D mesh of the same walls."""
    rates = RATES[geometry]
    ws, ss = walls(name).stiffness, solid(name).stiffness
    scale = np.sqrt(np.outer(np.diag(ss), np.diag(ss)))
    dw = (walls(name, initial_curvature=rates).stiffness - ws) / scale
    ds = (solid(name, initial_curvature=rates).stiffness - ss) / scale
    assert np.abs(ds).max() > 0.05
    assert np.abs(dw - ds).max() < 0.07 * np.abs(ds).max()


def test_curved_section_gives_mass_restrained_warping_stresses_and_the_contract():
    an = walls("coupled box", initial_curvature=RATES["curved and twisted"])
    ref = solid("coupled box", initial_curvature=RATES["curved and twisted"])
    for a, b in zip(an.mass_properties.values(), ref.mass_properties.values()):
        assert np.allclose(a, b, rtol=2e-2, atol=2e-2 * np.abs(np.asarray(b)).max() + 1e-12)
    B, Bs = an.benscoter_stiffness, ref.benscoter_stiffness
    assert np.abs(B - Bs).max() < 2e-2 * np.abs(Bs).max()
    F = np.array([1e4, 2e3, -3e3, 500.0, -800.0, 300.0])
    got = sum(p.weight * p.Z.T @ s.stress for p, s in zip(an._points, an.point_stresses(forces=F)))
    assert np.allclose(got, F, rtol=1e-8, atol=1e-6)
    record = SectionAnalysis.from_solid(an)
    assert record.initial_curvature == pytest.approx(RATES["curved and twisted"])


@pytest.mark.parametrize("angles, state", [
    ((0, 90, 90, 0), COLD),
    ((30, 30, 30, 30), HygrothermalState(delta_temperature=-100.0, delta_moisture=0.005)),
    ((0, 90), COLD),
    ((45, 0), COLD),
])
def test_free_strains_of_a_straight_section_are_the_thin_walled_engines(angles, state):
    for points, closed in ((BOX, True), (CHANNEL, False)):
        geo, laminates = loop(points, closed=closed), {1: lam(T300, 0.5e-3, *angles)}
        thin = ThinWalledSectionAnalysis(geo, laminates).hygrothermal(state)
        an = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates))
        r = an.hygrothermal(state)
        assert np.abs(r.free_strains - thin.free_strains).max() < 1e-4 * np.abs(thin.free_strains).max()
        # the residual state carries no section force
        F = sum(p.weight * p.Z.T @ s.stress for p, s in zip(an._points, an.point_stresses(hygrothermal=r)))
        assert np.abs(F).max() < 1e-8 * (np.abs(r.forces).max() + 1.0)


@pytest.mark.parametrize("offset", [0.0, 1.5e-3])
@pytest.mark.parametrize("angles", [(0, 90, 90, 0), (0, 90), (30, 30)])
def test_a_temperature_gradient_through_the_walls_is_read_at_each_plys_own_height(angles, offset):
    """The plies' profile is read at the points' heights above the reference line (SM-025), so the free strains
    are the thin-walled engine's, as for a uniform temperature."""
    wall = WallLaminate([make_ply(T300, 1e-3, a) for a in angles], offset=offset)
    profile = ThroughThicknessProfile.from_state(HygrothermalState(delta_temperature=-60.0, temperature_gradient=2.0e4),
                                                 Laminate(list(wall.lcm_plies), offset=offset))
    geo = loop(BOX)
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, {1: wall}))
    coords = PlyCoordinates(an.mesh)
    for p in an._points:
        origin, normal = an.mesh.nodes[an.mesh.elements[p.element][:2]]
        lo, hi = an.mesh.heights[p.element]
        height = (np.array([p.y, p.z]) - origin) @ normal
        assert coords.zeta(p.element, p.y, p.z) == pytest.approx((2.0 * height - lo - hi) / (hi - lo), abs=1e-9)
    thin = ThinWalledSectionAnalysis(geo, {1: wall}).hygrothermal(profile).free_strains
    assert np.abs(an.hygrothermal(profile).free_strains - thin).max() < 1e-4 * np.abs(thin).max()


@pytest.mark.parametrize("offset", [0.0, 2e-3])
def test_one_leg_warmed_on_one_face_and_cooled_on_the_other_bows_an_angle(offset):
    """As it does Kirchhoff walls, with a profile that is linear in one ply and constant in the next (SM-025)."""
    section = MidlineGeometry({1: (0.0, 0.0), 2: (0.1, 0.0), 3: (0.1, 0.06)},
                              [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2)])
    laminates = {k: WallLaminate([make_ply(ALU, 2e-3, 0)] * 2, offset=offset) for k in (1, 2)}
    load = {1: ThroughThicknessProfile((PlyProfile(temperature=(-15.0, 15.0)), PlyProfile(temperature=(15.0, 15.0))))}
    on_walls = SolidSectionAnalysis(WallMesh.from_thin_walled(section, laminates)).hygrothermal(load).free_strains
    thin = ThinWalledSectionAnalysis(section, laminates).hygrothermal(load).free_strains
    assert thin[1] > 1e-3
    assert np.abs(on_walls - thin).max() < 1e-6 * thin[1]


@pytest.mark.parametrize("card, strain", [(ALU, 23e-6 * -100.0), (T300, 2e-8 * -100.0)])
def test_a_twisted_section_that_shrinks_as_one_body_stays_twisted(card, strain):
    """Aluminium, and plies along the beam whose two transverse expansions are equal: the free
    state is the body's own uniform strain, with no twist and no stress. The walls' thickening
    is part of it (``WallMesh.free_stretch``); without it the axial strain is 11 % out."""
    geo, laminates = loop(BOX), {1: lam(card, 2e-3, 0)}
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates), initial_curvature=(0.0, 0.0, 0.1))
    r = an.hygrothermal(COLD)
    assert r.free_strains[0] == pytest.approx(strain, rel=1e-6)
    assert np.abs(r.free_strains[1:]).max() < 1e-6 * abs(strain)
    peak = max(np.abs(s.stress).max() for s in an.point_stresses(hygrothermal=r))
    assert peak < 1e-6 * 70e9 * 2.3e-3


def test_curved_free_strains_follow_the_solid_section():
    name, rates = "coupled box", (0.0, -0.1, 0.0)
    r, ref = walls(name, initial_curvature=rates).hygrothermal(COLD), solid(name, initial_curvature=rates).hygrothermal(COLD)
    assert np.abs(r.free_strains - ref.free_strains).max() < 0.03 * np.abs(ref.free_strains).max()


def test_what_is_still_refused_by_name():
    mesh = walls("aluminium box").mesh
    an = SolidSectionAnalysis(mesh, taper_rates=0.01 * mesh.nodes)
    for name, call in (("thermal load", lambda: an.hygrothermal(COLD)), ("spectrum", lambda: SectionSpectrum(an))):
        with pytest.raises(NotImplementedError, match=f"{name}.* on a tapered section is not available for shear-def"):
            call()



def ellipse(n, web=False, flip=(), a=0.2, b=0.1):
    """An elliptical tube of ``n`` straight walls, with a web across it if asked; walls in ``flip``
    run the other way round."""
    at = 2.0 * np.pi * np.arange(n) / n
    ends = [(i + 1, (i + 1) % n + 1) for i in range(n)]
    ring = [MidlineWall(i + 1, *(ends[i][::-1] if i in flip else ends[i]), 1) for i in range(n)]
    return MidlineGeometry({i + 1: (a * np.cos(t), b * np.sin(t)) for i, t in enumerate(at)},
                           ring + ([MidlineWall(n + 1, n // 4 + 1, 3 * n // 4 + 1, 1)] if web else []))


@pytest.mark.parametrize("angles", [(45, -45, -45, 45), (20, 20, 20, 20)])
def test_a_pretwisted_curve_drawn_as_straight_walls_converges_to_the_solid_section(angles):
    """D6 SM-026: with each wall's own normals the walls' twisting moment was lost at every
    vertex, and the twist flexibility grew with the number of walls (37 % and 13 % out at 128)."""
    laminates, k = {1: lam(T300, 2e-3, *angles)}, (0.0, 0.0, np.radians(15.0))

    def flexibility(mesh):
        return np.diag(np.linalg.inv(SolidSectionAnalysis(mesh, initial_curvature=k).stiffness))

    w32, w64, w128 = (flexibility(WallMesh.from_thin_walled(ellipse(n), laminates)) for n in (32, 64, 128))
    ref = flexibility(SectionMesh.from_thin_walled(ellipse(128), laminates, elements_along=1))
    # second order in the walls' length, in every term
    assert np.all(np.abs(w128 - w64) < 0.35 * np.abs(w64 - w32))
    assert np.abs(w128 / ref - 1.0).max() < 0.01


@pytest.mark.parametrize("thickness", [(4e-3, 4e-3), (30e-3, 30e-3), (10e-3, 30e-3)])
@pytest.mark.parametrize("face", [0.5, -0.5])
def test_a_round_tube_drawn_by_a_face_is_the_solid_tube(thickness, face):
    """D6 SM-026: walls whose laminates stand off their reference lines meet without a gap. With
    each wall's own normals the tube of 30 mm walls had a third of its shear stiffness. The tube's
    quarters have the two thicknesses in turn."""
    n, R = 32, 0.2

    def diagonal(mesh):
        return np.diag(SolidSectionAnalysis(mesh).stiffness)

    def tube(radius):
        at = 2.0 * np.pi * np.arange(n) / n
        return MidlineGeometry({i + 1: (radius * np.cos(t), radius * np.sin(t)) for i, t in enumerate(at)},
                               [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1 + (4 * i // n) % 2) for i in range(n)])

    laminates = {k + 1: WallLaminate(lam(T300, t / 2, 20, 20).lcm_plies, offset=face * t) for k, t in enumerate(thickness)}
    got = diagonal(WallMesh.from_thin_walled(tube(R), laminates))
    ref = diagonal(SectionMesh.from_thin_walled(tube(R), laminates, elements_along=4))
    assert got == pytest.approx(ref, rel=0.015)


def test_the_direction_walls_are_drawn_in_does_not_matter_on_a_smooth_curve():
    laminates, k = {1: lam(ALU, 4e-3, 0)}, (0.0, 0.0, 0.2)
    A, B = (SolidSectionAnalysis(WallMesh.from_thin_walled(ellipse(32, web=True, flip=f), laminates),
                                 initial_curvature=k).stiffness for f in ((), (3, 4, 9)))
    assert np.abs(A - B).max() < 1e-9 * np.abs(A).max()


@pytest.mark.parametrize("twist", [None, (0.0, 0.0, 0.1)])
@pytest.mark.parametrize("offset", [0.0, 2e-3])
def test_a_curved_section_that_shrinks_as_one_body_has_no_stress(twist, offset):
    """The thickening follows the tilted directors, straight or twisted, with a web on the curve."""
    laminates = {1: WallLaminate([make_ply(ALU, 2e-3, 0)] * 2, offset=offset)}
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(ellipse(32, web=True), laminates), initial_curvature=twist)
    r = an.hygrothermal(COLD)
    assert r.free_strains[0] == pytest.approx(-23e-4, rel=1e-6)
    assert np.abs(r.free_strains[1:]).max() < 1e-6 * 23e-4
    assert max(np.abs(s.stress).max() for s in an.point_stresses(hygrothermal=r)) < 1e-6 * 70e9 * 23e-4


def test_walls_share_a_director_only_on_a_smooth_curve():
    def tilts(points, thickness):
        mesh = WallMesh.from_thin_walled(loop(points), {1: lam(ALU, thickness, 0)})
        return np.linalg.norm(mesh.nodes[1::2], axis=1) - 1.0

    ring = [(0.1 * np.cos(t), 0.1 * np.sin(t)) for t in 2.0 * np.pi * np.arange(24) / 24]
    assert tilts(ring, 4e-3).max() == pytest.approx(1.0 / np.cos(np.pi / 24) - 1.0, rel=1e-9)
    assert np.abs(tilts(BOX, 4e-3)).max() < 1e-12                        # corners
    # walls thicker than the curve lets them be: the inner face would fold over
    assert np.abs(tilts(ring, 0.18)).max() < 1e-12
