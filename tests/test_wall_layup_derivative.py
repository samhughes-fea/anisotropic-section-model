"""Layup derivatives on thin walls (``solid.wall_layup_derivative``, R8 section 3.21): against the
exact ones of the solid section, and against sections drawn anew with the ply changed."""

import dataclasses

import numpy as np
import pytest
from test_wall_corner import BOX, LAYUPS, T, lam, loop, sharp
from test_wall_joint import two_cells
from test_wall_mesh_curves import oval

from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionLoad, SectionLoads, SectionMesh, SectionSpectrum, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.end_zone_derivative import end_zone_derivative
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.solid.layup_sensitivity import TiltParameter, point_stress_derivative, solid_section_derivative
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.mode_basis_derivative import mode_basis_derivative
from anisotropic_section_model.solid.section_loads_derivative import section_load_derivative
from anisotropic_section_model.solid.spectrum_derivative import spectrum_derivative
from anisotropic_section_model.thin_walled import WallLaminate
from anisotropic_section_model.thin_walled.laminate import make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter
from laminate_constitutive_model import DampingProperties, HygrothermalState

COLD = HygrothermalState(delta_temperature=-100.0)
ANGLES = LAYUPS["20/-20"]
FORCES = np.array([1e5, 0.0, 0.0, 1e4, 0.0, 5e3])
ANGLE, THICKNESS, TILT = LayupParameter(1, 0, "angle"), LayupParameter(1, 3, "thickness"), TiltParameter(1, 0)


@pytest.fixture(scope="module")
def box():
    return SolidSectionAnalysis(WallMesh.from_thin_walled(loop(BOX), {1: lam(ANGLES)}, elements_along=4, corners="straining"))


@pytest.fixture(scope="module")
def solid_box():
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(loop(sharp((3 * T, 8 * T))), {1: lam(ANGLES)}, elements_along=6))


def ply_mean(an, param, values):
    """The mean of the points' ``values`` over a ply."""
    w = np.array([p.weight * (an.mesh.plies[p.element][1] == param.ply) for p in an._points])
    return np.tensordot(w, values, axes=1) / w.sum()


@pytest.mark.parametrize("param, tol", [(ANGLE, 0.02), (THICKNESS, 0.006)], ids=["angle", "thickness"])
def test_a_box_against_the_exact_derivatives_of_the_solid_section(box, solid_box, param, tol):
    K = np.sqrt(np.diag(SectionAnalysis.from_solid(solid_box).stiffness))
    got, ref = (solid_section_derivative(an, param) for an in (box, solid_box))
    scaled = [d.stiffness / np.outer(K, K) for d in (got, ref)]
    assert scaled[0] == pytest.approx(scaled[1], abs=tol * np.abs(scaled[1]).max())
    assert [got.mass[k] for k in ref.mass] == pytest.approx([ref.mass[k] for k in ref.mass], rel=2e-3, abs=1e-6)
    # a cooled box: the coupled twist, the stiff direction
    twist = [hygrothermal_derivative(an, COLD, param).free_strains[5] for an in (box, solid_box)]
    assert twist[0] == pytest.approx(twist[1], rel=0.01)
    # its slowest pair of modes
    modes = [spectrum_derivative(SectionSpectrum(an, n_modes=2), param).lam for an in (box, solid_box)]
    assert np.sort_complex(modes[0]) == pytest.approx(np.sort_complex(modes[1]), rel=0.02)
    # what a ply carries of the section's forces
    s = [ply_mean(an, param, point_stress_derivative(an, param) @ FORCES) for an in (box, solid_box)]
    assert s[0] == pytest.approx(s[1], abs=0.02 * np.abs(s[1]).max())


def test_the_bow_under_weight_against_the_solid_section(box, solid_box):
    rates = [section_load_derivative(an, SectionLoad.gravity(an.mesh, (0.0, 0.0, -9.81)), ANGLE).strain_offset
             for an in (box, solid_box)]
    # 1 % on a solid mesh with a third more elements
    assert rates[0][[1, 3]] == pytest.approx(rates[1][[1, 3]], rel=0.04)


def changed(laminate, param, h):
    plies = [make_ply(p.material, p.thickness + h * (k == param.ply and param.kind == "thickness"),
                      p.angle + h * (k == param.ply and param.kind == "angle")) for k, p in enumerate(laminate.lcm_plies)]
    return WallLaminate(plies, laminate.shear_correction, laminate.offset)


def ramped(laminate):
    """Two walls of the box whose laminate thickens along them, with the plies of the box."""
    return {1: WallLaminate([make_ply(p.material, 1.5 * p.thickness, p.angle) for p in laminate.lcm_plies])}


def moving(mesh):
    """Points that move along the beam: the box grows and turns."""
    y, z = mesh.nodes.T
    return np.column_stack([-0.01 * y - 0.02 * z, 0.02 * y - 0.015 * z])


#: how a section is drawn, what its analysis takes
SECTIONS = {
    "sharp": (lambda: (loop(BOX), {}), lambda m: {}),
    "curved and twisted": (lambda: (loop(BOX), {}), lambda m: {"initial_curvature": (0.02, 0.03, 0.05)}),
    "tapered": (lambda: (loop(BOX), {}), lambda m: {"taper_rates": moving(m), "wall_rates": m.wall_rates(moving(m))}),
    "two cells, faces": (lambda: (two_cells(), {"junctions": "faces"}), lambda m: {}),
    "ramps": (lambda: (loop(BOX), {"ramps": ramped}), lambda m: {}),
    "round": (lambda: (oval(8, 3)[0], {"curves": oval(8, 3)[1]}), lambda m: {}),
}


def drawn(name, param=None, h=0.0):
    """A section, or the same drawn anew with a ply changed by ``h``."""
    geometry, options = SECTIONS[name][0]()
    base = lam(ANGLES)
    one = base if param is None else changed(base, param, h)
    if "ramps" in options:
        far = ramped(base)
        options["ramps"] = {w: far[w] if param is None else changed(far[w], param, h) for w in far}
    mesh = WallMesh.from_thin_walled(geometry, {1: one}, elements_along=1 if name in ("round", "tapered") else 2, corners="straining", **options)
    return SolidSectionAnalysis(mesh, **SECTIONS[name][1](mesh))


def weight(an):
    kw = {"taper_rates": an.taper_rates} if an.taper_rates is not None else {}
    return SectionLoad.gravity(an.mesh, (0.0, 0.0, -9.81), initial_curvature=an.initial_curvature, **kw)


def outputs(an, load):
    hot = an.hygrothermal(COLD)
    basis = solid_mode_basis(an, "beam", loads={"cold": COLD})
    return {"stiffness": SectionAnalysis.from_solid(an).stiffness, "mass": basis.mass, "free strains": hot.free_strains,
            "cold stresses": np.array([q.stress_material for q in an.point_stresses(hygrothermal=hot)]),
            "stresses": np.array([q.stress_material for q in an.point_stresses(forces=FORCES)]),
            "basis": basis.stiffness, "basis load": basis.loads["cold"], "bow under weight": SectionLoads(an).response(load).displacement,
            "modes": np.array([m.lam for m in SectionSpectrum(an, n_modes=2).modes])}


def derivatives(an, param, load):
    hot = hygrothermal_derivative(an, COLD, param)
    basis = mode_basis_derivative(an, param, "beam", loads={"cold": COLD})
    return {"stiffness": solid_section_derivative(an, param).stiffness, "mass": basis.mass, "free strains": hot.free_strains,
            "cold stresses": hot.stresses_material, "stresses": point_stress_derivative(an, param) @ FORCES, "basis": basis.stiffness,
            "basis load": basis.loads["cold"], "bow under weight": section_load_derivative(an, load, param).displacement,
            "modes": spectrum_derivative(SectionSpectrum(an, n_modes=2), param).lam}


@pytest.mark.parametrize("param, h", [(ANGLE, 0.01), (THICKNESS, 1e-7)], ids=["angle", "thickness"])
@pytest.mark.parametrize("name", list(SECTIONS))
def test_every_output_against_the_section_drawn_anew(name, param, h):
    """The faces, corners, joints, wall ends and ramps follow the ply; the load's nodal forces are held."""
    if name == "tapered" and param is THICKNESS:
        h = 1e-6                                              # at 1e-7 round-off is 5e-3 of its small twist by heat
    an = drawn(name)
    load = weight(an)
    ahead, behind = (outputs(drawn(name, param, x), load) for x in (h, -h))
    for key, got in derivatives(an, param, load).items():
        ref = (ahead[key] - behind[key]) / (2 * h)
        # a basis' fields may turn fast with a ply: the plain difference is good to a few thousandths there
        tol = 3e-3 if key == "basis" else 1e-3
        assert got == pytest.approx(ref, abs=tol * np.abs(ref).max() + 1e-9 * np.abs(ahead[key]).max() / h), key


def test_strength_of_a_ply(box):
    """The margins of a solid check on walls take the same derivatives."""
    strength = {1: material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)}
    d = SectionStrength.from_solid(box, strength).influence_derivative(ANGLE)
    assert d.shape == (len(box._points), 6, 6)
    # the six forces in the other frame's order
    sizes = [np.sort(np.abs(x).max(axis=(0, 1))) for x in (d, point_stress_derivative(box, ANGLE))]
    assert sizes[0] == pytest.approx(sizes[1])


def test_end_zone_of_a_cooled_box(box):
    """The derivative of the stresses near a free end, against zones of boxes drawn anew."""
    zone, h = HygrothermalEndZone(box, COLD, n_modes=6), 0.05
    d = end_zone_derivative(zone, ANGLE)
    ahead, behind = (HygrothermalEndZone(SolidSectionAnalysis(box.mesh.with_ply_change(ANGLE, x)), COLD, n_modes=6) for x in (h, -h))
    for x in (0.0, 0.3):
        ref = (ahead.point_stresses(x) - behind.point_stresses(x)) / (2 * h)
        assert d.point_stresses(x) == pytest.approx(ref, abs=1e-3 * np.abs(ref).max())


def test_a_tilt_and_a_changed_material_stay_on_the_mesh():
    """What was set on a mesh after it was drawn is kept: a tilt of 5 degrees and a loss factor."""
    mesh = WallMesh.from_thin_walled(loop(BOX), {1: lam(ANGLES)}, elements_along=1)
    mesh = mesh.with_tilt([5.0] * len(mesh.elements))
    mesh = mesh._with(materials={k: dataclasses.replace(m, damping=DampingProperties.transversely_isotropic(0.02, 0.02, 0.02)) for k, m in mesh.materials.items()})
    an = SolidSectionAnalysis(mesh)
    for param in (TILT, THICKNESS):
        d = solid_section_derivative(an, param)
        # one loss factor: the loss stiffness is that share of the stiffness
        assert d.damping == pytest.approx(0.02 * d.stiffness, abs=1e-6 * np.abs(d.stiffness).max())
    assert mesh.with_ply_change(TILT, 0.5).tilt_of(0) == pytest.approx(5.5)
    assert mesh.with_ply_change(THICKNESS, 1e-5).tilt_of(0) == 5.0


def test_a_ply_the_section_does_not_have_changes_nothing(box):
    d = solid_section_derivative(box, LayupParameter(7, 0, "angle"))
    assert not np.any(d.stiffness)


def test_a_mesh_made_by_hand_is_refused_by_name(box):
    mesh = box.mesh._with(made_from=None)
    with pytest.raises(ValueError, match="from_thin_walled"):
        solid_section_derivative(SolidSectionAnalysis(mesh), ANGLE)
