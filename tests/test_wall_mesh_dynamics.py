"""Spin, prestress and mode-basis dynamics on thin walls (R2 section 3.21, R17)
against the solid section and closed forms."""

import numpy as np
import pytest

import test_wall_corner as corner
import test_wall_joint as joint
import test_wall_mesh_faces as faces
from anisotropic_section_model.solid import SectionLoad, SectionLoads, SectionSpectrum, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis
from anisotropic_section_model.solid.section_dynamics import (geometric_tensor, prestress_operators, prestress_stiffness,
                                                              spin_operators, spin_softening)
from anisotropic_section_model.solid.mesh import SectionMesh

AXIS = (1.0, 0.0, 0.0)
FORCES = np.diag([1e6, 1e5, 1e5, 3e4, 3e4, 3e4])


def walls(geometry, laminates, elements_along=2, corners="straining", **kw):
    return SolidSectionAnalysis(WallMesh.from_thin_walled(geometry, laminates, elements_along=elements_along, corners=corners), **kw)


def box(kind="straining", angles=(20, -20, -20, 20), **kw):
    geometry, laminates = corner.loop(corner.BOX), {1: corner.lam(angles)}
    if kind == "solid":
        fine = corner.loop(corner.sharp((0.012, 0.04, 0.08)))                 # small elements at the corners
        return SolidSectionAnalysis(SectionMesh.from_thin_walled(fine, laminates, elements_along=8))
    return walls(geometry, laminates, corners=kind, **kw)


def tube(n=64, radius=0.5, thickness=0.02):
    points = [(radius * np.cos(a), radius * np.sin(a)) for a in 2.0 * np.pi * np.arange(n) / n]
    return walls(corner.loop(points), {1: corner.lam((0,), thickness, corner.ALU)}, 1, "rigid")


def stresses(an, forces):
    return np.array([s.stress for s in an.point_stresses(forces)])


def hoop(an):
    """The stresses of a spin of 1 rad/s about the beam's axis."""
    return np.array([row[3] for row in SectionLoads(an).response(SectionLoad.centrifugal(an.mesh, 1.0, AXIS)).stresses])


def rotation(an):
    """A rigid rotation of the section in its plane, the walls' normals with it."""
    out = np.zeros(an.n_full)
    out[1::3], out[2::3] = -an.mesh.nodes[:, 1], an.mesh.nodes[:, 0]
    return out


def test_a_thin_tube_whirls_as_the_inextensional_ring():
    an, omega = tube(), 100.0
    still = SectionSpectrum(an).cut_on_frequencies(4)
    w = SectionSpectrum(an, spin=(omega, AXIS), prestress=omega ** 2 * hoop(an)).cut_on_frequencies(6)
    assert w[:2] == pytest.approx([omega, omega], rel=1e-4)                           # the rigid whirl
    for n, w0, pair in ((2, still[0], w[2:4]), (3, still[2], w[4:6])):
        b = 2.0 * n * omega / (n ** 2 + 1)
        root = np.sqrt(b ** 2 + w0 ** 2 + omega ** 2 * ((n ** 2 - 1) ** 2 - (n ** 2 + 1)) / (n ** 2 + 1))
        assert pair == pytest.approx([root - b, root + b], rel=2e-3)
        assert (pair[1] - pair[0]) / 2.0 == pytest.approx(b, rel=3e-3)                 # Bryan


def test_a_spinning_laminated_box_has_the_solid_sections_cut_ons():
    omega, out = 150.0, []
    for an in (box(), box("solid")):
        out.append(SectionSpectrum(an, spin=(omega, AXIS), prestress=omega ** 2 * hoop(an)).cut_on_frequencies(6))
    assert out[0] == pytest.approx(out[1], rel=5e-3)


def joint_mesh(laminates, **kw):
    return WallMesh.from_thin_walled(joint.two_cells(), laminates, elements_along=2, corners="straining", **kw)


def thick_caps(laminates):
    """A box whose 70 mm caps are drawn by a face, with webs that end on them."""
    return faces._walls(faces._box(0.0), {1: faces._cap(0.07), 2: faces._web(20e-3)}, elements_along=2)


SECTIONS = {
    "sharp": lambda lam: box(),
    "gradual": lambda lam: walls(corner.loop(corner.curved()), lam, 1),
    "gradual, rigid": lambda lam: walls(corner.loop(corner.curved()), lam, 1, "rigid"),
    "web": lambda lam: SolidSectionAnalysis(joint_mesh(lam)),
    "faces": lambda lam: SolidSectionAnalysis(joint_mesh(lam, junctions="faces")),
    "thick caps": thick_caps,
    "twisted": lambda lam: box(initial_curvature=(0.0, 0.0, 0.05)),
}


@pytest.mark.parametrize("name", SECTIONS)
def test_a_rigid_rotation_is_free(name):
    """The stresses in the plane are in equilibrium, so they do no work on a rigid rotation to second
    order (R2 (R2.37)), and those of a spin about the beam's axis balance the spin's softening
    (R2 (R2.38)). At a joint of three walls the load on the normals themselves is left out of the joint's
    force, about 1e-3 of the softening."""
    an = SECTIONS[name]({1: corner.lam((20, -20, -20, 20))})
    psi = rotation(an)
    for force in FORCES[[0, 1, 5]]:
        s = stresses(an, force)
        scale = sum(p.weight * np.abs(row[1:4]).sum() for p, row in zip(an._points, s))
        assert abs(psi @ prestress_operators(an, s)["ss"] @ psi) < 1e-6 * (scale + 1.0)
    if name != "twisted":
        soft = psi @ spin_operators(_Operators(an).full["M"], 1.0, AXIS, mesh=an.mesh)[0] @ psi
        held = psi @ prestress_operators(an, hoop(an))["ss"] @ psi
        assert held == pytest.approx(-soft, rel=2e-3 if name in ("web", "faces") else 1e-9)


def test_prestress_by_a_torque_tends_to_the_solid_section():
    torque, change = FORCES[5], []
    for an in (box(elements_along=4), box("solid")):
        still = SectionSpectrum(an).cut_on_frequencies(4)
        change.append((SectionSpectrum(an, prestress=stresses(an, torque)).cut_on_frequencies(4) - still) / still)
    assert change[0] == pytest.approx(change[1], abs=5e-4)


def test_tension_shortens_the_bending_waves():
    """``EI k^4 + N k^2 = m omega^2`` in both planes, at a frequency where shear and rotary inertia are small."""
    an, omega, N = box(angles=(0,)), 2.0 * np.pi * 5.0, 1e5
    spec = SectionSpectrum(an, n_modes=6, omega=omega, prestress=stresses(an, [N, 0, 0, 0, 0, 0]))
    waves, m = np.array([s.lam.imag for s in spec.modes if s.propagating]), an.mass_properties["m"]
    for i in (1, 2):
        EI = an.classical_stiffness[i, i]
        k = np.sqrt((-N + np.sqrt(N ** 2 + 4.0 * EI * m * omega ** 2)) / (2.0 * EI))
        assert np.abs(waves - k).min() < 6e-3 * k
        assert k < 0.95 * np.sqrt(omega * np.sqrt(m / EI))                    # without the tension


def test_mode_basis_holds_the_geometric_terms():
    an, omega = box(), 30.0
    load = SectionLoad.centrifugal(an.mesh, omega, AXIS)
    basis = solid_mode_basis(an, "spectral", 2, geometric=True, prestress_loads={"spin": load},
                             geometric_tensor=True, brazier=True)
    n = basis.n
    # spinning about its own axis: a rigid rotation is free
    K = basis.load_geometric["spin"][n:, n:] + spin_softening(basis.mass_blocks, omega, AXIS)
    assert np.abs(K[3]).max() < 1e-6 * np.abs(K).max()
    # the tensor on a state of strains is the stiffness of its stresses
    unit = an._solution
    S = np.array([p.C @ an._phi(p, unit["P0"], unit["W0"], unit["W1"]) for p in an._points])
    assert basis.geometric == pytest.approx(prestress_stiffness(an, basis.fields, S), abs=1e-9)
    T = geometric_tensor(an, basis.fields)
    assert T == pytest.approx(np.swapaxes(T, 1, 2), abs=1e-6 * np.abs(T).max())
    assert basis.brazier is not None
