"""Ply and wall axes of the stresses of a tapered section lean with the fibre (D6 SM-047, R9 section 3.5).

- A straight laminated bar cut obliquely: every fibre leans alike, so the tapered solve must give the
  stresses of the straight bar cut square, component by component, in ply and wall axes and on the ply
  interfaces. The reference is a prismatic analysis; the taper's second order leaves an error of the third.
- A pull along a bar of one ply is one uniform stress, exact at second order, with its ply failure.
- On a box whose fibres all lean differently, every way to a ply stress agrees with the stress tensor
  taken along axes turned here by hand: forces, heat, a distributed load, walls and a corner.
- The layup derivatives of a distributed load's ply stresses on a curved and tapered box, where a
  thickness changes the lean, against differences of the rebuilt section.
"""

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState, Ply
from scipy.spatial.transform import Rotation

from anisotropic_section_model.axes import from_engine
from anisotropic_section_model.ply_failure import exposures, material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.corner import corner_field
from anisotropic_section_model.solid.layup_sensitivity import point_stress_derivative
from anisotropic_section_model.solid.material import material_axes
from anisotropic_section_model.solid.section_loads import SectionLoads
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from anisotropic_section_model.thin_walled.section_analysis import T_RATE
from test_coverage_grid import _BASE, _EXPANSION, _STRENGTH, _TAPER, _box, _twin, LayupParameter

PLY = dataclasses.replace(SolidMaterial.transversely_isotropic(135e9, 10e9, 5e9, 0.3, 3.8e9),
                          hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
B, H = 0.08, 0.04
FORCES = np.array([2e4, 300.0, -500.0, 2e3, 3e3, 200.0])        # [N, M_y, M_z, V_y, V_z, T]


def tensor(s):
    xx, yy, zz, yz, xz, xy = s
    return np.array([[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]])


def voigt(S):
    return np.array([S[0, 0], S[1, 1], S[2, 2], S[1, 2], S[0, 2], S[0, 1]])


def lean(rate):
    """The smallest rotation taking ``x`` to the fibre ``(1, y', z')``."""
    t = np.array([1.0, *rate]) / np.linalg.norm([1.0, *rate])
    axis = np.cross([1.0, 0.0, 0.0], t)
    s = np.linalg.norm(axis)
    return np.eye(3) if s == 0.0 else Rotation.from_rotvec(axis * np.arcsin(s) / s).as_matrix()


def laminate(squash=1.0):
    """A bar of four plies, two rows of elements each, its depth times ``squash``."""
    mesh = SectionMesh.rectangle(B, H * squash, 6, 8, PLY)
    row = [int((mesh.nodes[c, 1].mean() / (H * squash) + 0.5) * 4) for c in mesh.elements]
    return dataclasses.replace(mesh, theta=[(45.0, -45.0, 0.0, 30.0)[r] for r in row])


@pytest.mark.parametrize("slope", [0.03, -0.06])
def test_a_bar_cut_obliquely_has_the_stresses_of_the_bar_cut_square(slope):
    mesh = laminate()
    cut = SolidSectionAnalysis(mesh, taper_rates=np.tile((0.0, slope), (len(mesh.nodes), 1)), taper_order=2)
    square = SolidSectionAnalysis(laminate(1.0 / np.hypot(1.0, slope)))
    R = lean((0.0, slope))
    P, M = R.T @ FORCES[[0, 3, 4]], R.T @ FORCES[[5, 1, 2]]        # force and moment along the bar's axes
    own = np.array([P[0], M[1], M[2], P[1], P[2], M[0]])

    def at(z):                                                     # the cut's point stands along the bar
        return own + R[2, 0] * z * (T_RATE @ own)

    def off(got, ref):
        # each component against its own largest value, or a tenth of the largest shear where it is small
        got, ref = np.array(got), np.array(ref)
        size = np.maximum(np.abs(ref).max(axis=0), 0.1 * np.abs(ref[:, 3:]).max() if ref.shape[1] == 6 else 0.0)
        return (np.abs(got - ref).max(axis=0) / size).max()

    places = [(e, *xi) for e in range(len(mesh.elements)) for xi in mesh.element_quadrature(e)[0]]
    got = cut.point_stresses(forces=FORCES)
    ref = [square.stress_at(*place, forces=at(p.z)) for place, p in zip(places, got)]
    tol = 20.0 * abs(slope) ** 3
    assert off([p.stress_material for p in got], [p.stress_material for p in ref]) < tol
    assert off([p.stress_wall for p in got], [p.stress_wall for p in ref]) < tol
    faces = cut.interface_stresses(forces=FORCES)
    assert len(faces) == 3 * 6
    assert off([s for *_, s in faces],
               [square.interface_stress(e, f, forces=at(z))[2] for e, f, _, z, _ in faces]) < tol


@pytest.mark.parametrize("slopes", [(0.05, 0.0), (0.0, 0.08), (0.1, -0.05)])
def test_a_pull_along_leaning_plies_is_one_uniform_stress(slopes):
    mesh = SectionMesh.rectangle(B, H, 3, 3, PLY, theta=30.0)
    an = SolidSectionAnalysis(mesh, taper_rates=np.tile(slopes, (len(mesh.nodes), 1)), taper_order=2)
    pull, c, s = 1e8, np.cos(np.pi / 6), np.sin(np.pi / 6)
    t = lean(slopes)[:, 0]
    N, Vy, Vz = pull * t[0] * t * B * H
    exact = pull * np.array([c * c, s * s, 0.0, 0.0, 0.0, -s * c])       # [11, 22, 33, 23, 13, 12]
    F = [N, 0.0, 0.0, Vy, Vz, 0.0]
    for p in an.point_stresses(forces=F):
        np.testing.assert_allclose(p.stress_material, exact, rtol=0, atol=1e-9 * pull)
        np.testing.assert_allclose(p.stress_wall, [pull, 0, 0, 0, 0, 0], rtol=0, atol=1e-9 * pull)
    check = SectionStrength.from_solid(an, STRENGTH)
    got = check.evaluate(from_engine(F))
    np.testing.assert_allclose(got.exposure(), exposures(exact, STRENGTH)["exposure"], rtol=1e-8)


HEAT = HygrothermalState(delta_temperature=-80.0)


def _hand_turned(an, p, stress, theta=None):
    m, e = an.mesh, p.element
    R = lean(p.rate / p.sqrt_g) @ material_axes(m.theta[e] if theta is None else theta, p.alpha, m.tilt_of(e))
    return voigt(R.T @ tensor(stress) @ R)


@pytest.mark.parametrize("walls", [False, pytest.param(True, marks=pytest.mark.slow)])
def test_every_way_to_a_ply_stress_follows_its_own_fibre(walls):
    """On the coverage grid's box, straight and on ``WallMesh``, each point leaning its own way."""
    if walls:
        from test_wall_layup_derivative import drawn

        an = drawn("tapered")
        an = SolidSectionAnalysis(dataclasses.replace(an.mesh, materials={
            k: dataclasses.replace(m, hygrothermal=_EXPANSION) for k, m in an.mesh.materials.items()}),
            taper_rates=an.taper_rates)
    else:
        an = _twin(_box("tapered, curved and twisted"), hygrothermal=_EXPANSION)
    heated = an.hygrothermal(HEAT)
    for states in (an.point_stresses(forces=FORCES), an.point_stresses(hygrothermal=heated)):
        top = max(np.abs(q.stress).max() for q in states)
        assert max(np.abs(q.stress_material - _hand_turned(an, p, q.stress)).max()
                   for p, q in zip(an._points, states)) < 1e-9 * top
        assert max(np.abs(q.stress_wall - _hand_turned(an, p, q.stress, 0.0)).max()
                   for p, q in zip(an._points, states)) < 1e-9 * top
    load = SectionLoad.gravity(an.mesh, (0.0, 0.0, -9.81), initial_curvature=an.initial_curvature,
                               taper_rates=an.taper_rates)
    check = SectionStrength.from_solid(an, _STRENGTH, loads={"weight": load, "heat": HEAT})
    response = SectionLoads(an).response(load)
    for got, ref in ((check.load_influence["weight"], [row[3] for row in response.stresses]),
                     (check._eigenstress["heat"], [-p.C @ e for p, e in zip(an._points, heated.free_strain_points)])):
        want = np.array([_hand_turned(an, p, s) for p, s in zip(an._points, ref)])
        np.testing.assert_allclose(got, want, rtol=0, atol=1e-9 * np.abs(want).max())


def test_a_corner_s_averaged_stress_follows_the_fibre():
    mesh = SectionMesh.rectangle(B, H, 8, 4, PLY, theta=30.0)
    an = SolidSectionAnalysis(mesh, taper_rates=mesh.nodes * np.array([0.8, -1.5]))
    node = int(np.argmin(np.linalg.norm(mesh.nodes - np.array([-B / 2, -H / 2]), axis=1)))
    d, angle = 0.2 * H, np.pi / 4
    got = corner_field(an, node, FORCES).averaged_stress(d, angle)
    rate = np.array([-B / 2 + d * np.cos(angle), -H / 2 + d * np.sin(angle)]) * np.array([0.8, -1.5])
    R = lean(rate) @ material_axes(30.0, 0.0)
    want = voigt(R.T @ tensor(got.stress) @ R)
    np.testing.assert_allclose(got.stress_material, want, rtol=0, atol=1e-6 * np.abs(want).max())


@pytest.mark.slow
@pytest.mark.parametrize("kind, step", [("angle", 0.5), ("thickness", 1.2e-5)])
def test_derivatives_of_a_load_s_ply_stresses_follow_the_fibre(kind, step):
    param = LayupParameter(1, 1, kind)
    force = SectionLoad.gravity(_BASE, (0.0, 0.0, -9.81), taper_rates=_TAPER)     # held as the ply changes

    def check(h=0.0):
        an = _box("tapered, curved and twisted", param, h)
        return SectionStrength.from_solid(an, _STRENGTH, loads={"weight": force})

    fd = sum(w * check(k * step).load_influence["weight"] for k, w in
             ((-2, 1 / 12), (-1, -2 / 3), (1, 2 / 3), (2, -1 / 12))) / step
    got = check().load_influence_derivative(param)["weight"]
    # the differences of a load's first order in the taper carry round-off of 1e-5 (as in section axes)
    np.testing.assert_allclose(got, fd, rtol=0, atol=2e-5 * np.abs(fd).max())


@pytest.mark.filterwarnings("ignore:.*taper")
def test_a_ply_stress_derivative_holds_the_change_of_the_lean():
    """Thick plies on a curved, steeply tapered bar: a thickness moves the points across the metric of the
    curved axis, so the fibres' lean changes. Leaving that out is off by 18 times the tolerance."""
    box = MidlineGeometry({1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)},
                          [MidlineWall(w, w, w % 4 + 1, 1) for w in range(1, 5)])
    card = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9)

    def section(h=0.0):
        plies = [Ply(card, 6e-3 + h, 30.0), Ply(card, 6e-3, -45.0)]
        return SectionMesh.from_thin_walled(box, {1: WallLaminate(plies)}, elements_along=2)

    rates = section().nodes * np.array([2.0, -4.0])

    def solve(h=0.0):
        return SolidSectionAnalysis(section(h), initial_curvature=(0.3, -2.0, 3.0), taper_rates=rates)

    def values(h):
        an = solve(h)
        return np.stack([[p.stress_material for p in an.point_stresses(forces=f)] for f in np.eye(6)], axis=-1)

    step = 2e-5
    fd = sum(w * values(k * step) for k, w in ((-2, 1 / 12), (-1, -2 / 3), (1, 2 / 3), (2, -1 / 12))) / step
    got = point_stress_derivative(solve(), LayupParameter(1, 0, "thickness"))
    off = np.abs(got - fd).max(axis=(0, 1)) / np.abs(fd).max(axis=(0, 1))
    assert off.max() < 1e-5, off
