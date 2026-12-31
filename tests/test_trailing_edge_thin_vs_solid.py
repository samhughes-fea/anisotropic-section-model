"""The trailing edge of a blade cut: thin walls against the solid section, and a bond laminate of the caller's (issue 360).

The section is a made-up one: a NACA 0012 of 1 m chord with 9 mm glass skins and nothing
else, so that the trailing edge is the only joint and its bond is long (25 mm, 9 mm high at
its start). The solid section is the geometry kernel's mesh of the same cut, which holds the
two skins pressed into the wedge. A bond of the caller's is put into it by giving the bond's
elements another material.
"""

from __future__ import annotations

import copy
from functools import lru_cache

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402
from laminate_constitutive_model import Laminate, Ply  # noqa: E402

from anisotropic_section_model import SolidSection, ThinWalledSection  # noqa: E402
from anisotropic_section_model.axes import to_engine  # noqa: E402
from anisotropic_section_model.solid import (  # noqa: E402
    SectionMesh, SolidMaterial, SolidSectionAnalysis, solid_section_derivative)
from anisotropic_section_model.solid.from_kernel import kernel_layer_split  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter  # noqa: E402
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery  # noqa: E402
from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls, wall_slopes  # noqa: E402
from anisotropic_section_model.thin_walled.trailing_edge_bond import BOND_KIND, own_bond_laminate  # noqa: E402

GLASS = card_from_constants(38.6e9, 8.27e9, 4.14e9, 0.26, 4.14e9, 3.063e9, 1800.0, "glass")
CARBON = card_from_constants(181e9, 10.3e9, 7.17e9, 0.28, 7.17e9, 3.679e9, 1600.0, "carbon")
ADHESIVE = card_from_constants(3e9, 3e9, 3e9 / 2.7, 0.35, 3e9 / 2.7, 3e9 / 2.7, 1200.0, "adhesive")
SKIN = 0.009
ANGLES = (0, 45, -45, -45, 45, 0)


@lru_cache(maxsize=None)
def cut_of(dt=0.0, trailing_edge="medial", base=0.0):
    """``base``: how high the aerofoil's blunt end is; 0 for the NACA 0012's sharp one."""
    af = Airfoil.naca4("0012")
    if base:
        x = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 121)))
        y = 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4) + 0.5 * base * x
        af = Airfoil(np.r_[np.c_[x[::-1], y[::-1]], np.c_[x[1:], -y[1:]]])
    stations = [Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)]
    return BladeGeometry(stations, "0A-LC-0R", SKIN + dt, pitch_axis=0.3, trailing_edge=trailing_edge).section_at(3.0)


def skin(ply=0, dt=0.0):
    return Laminate([Ply(GLASS, SKIN / len(ANGLES) + (dt if j == ply else 0.0), a) for j, a in enumerate(ANGLES)])


def solid_mesh(ply=0, dt=0.0, trailing_edge="medial", base=0.0, element_size=0.02):
    cut, wall = cut_of(dt, trailing_edge, base), WallLaminate(skin(ply, dt).plies)
    source = section_solid_mesh(cut, element_size=element_size, order=2, regions="walls",
                                split=kernel_layer_split(cut, lambda w: wall))
    return SectionMesh.from_kernel(source, lambda w: wall, origin=cut.offset)


def thin(**options):
    return ThinWalledSection.from_geometry(cut_of(), lambda w: skin(), **options)


def with_bond(mesh, card, angle=0.0):
    """``mesh`` with its bond of one material, its fibres at ``angle`` from the beam axis toward the trailing edge."""
    out = copy.copy(mesh)
    out.materials = {**mesh.materials, 999: SolidMaterial.from_ply(card)}
    out.material_ids, out.theta = np.array(mesh.material_ids).copy(), np.array(mesh.theta, float).copy()
    for e in np.flatnonzero([r == BOND_KIND for r in mesh.regions]):
        aft = np.cos(np.radians(mesh.alpha[e])) > 0.0    # the pressure skin's own frame runs forward
        out.material_ids[e], out.theta[e] = 999, angle if aft else -angle
    return out


@lru_cache(maxsize=None)
def pressed():
    return thin()


def stiffnesses(s):
    """``EA`` and the bending stiffnesses about the tension centre, ``GJ``, and the chordwise centres."""
    yt = (s.tension_centre if isinstance(s, SolidSection) else s.centroid)
    F = np.linalg.inv(s.timoshenko_stiffness(yt))
    return {"EA": 1.0 / F[2, 2], "EI_chord": 1.0 / F[3, 3], "EI_flap": 1.0 / F[4, 4], "GJ": s.GJ_free,
            "shear_centre": s.shear_centre[1], "tension_centre": yt[1], "mass": s.mass_matrix()[0, 0]}


@pytest.fixture(scope="module")
def mesh():
    return solid_mesh()


@pytest.fixture(scope="module")
def solid(mesh):
    return stiffnesses(SolidSection(mesh))


# ------------------------------------------------------------------------- the reference and the default bond
def test_the_solid_mesh_holds_the_skins_area(mesh):
    """Numerics: the reference mesh first. Its area is that of the points within a skin's thickness of the
    outline, counted on a 0.5 mm grid from the closed form of the NACA 0012 with a sharp end. The grid is good to 1e-3."""
    from scipy.spatial import cKDTree

    def half(x):
        return 0.6 * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)

    s = 0.5 * (1.0 - np.cos(np.linspace(0.0, np.pi, 4001)))
    outline = cKDTree(np.vstack([np.column_stack([s, half(s)]), np.column_stack([s, -half(s)])]))
    d = 5e-4
    x, y = np.meshgrid(np.arange(0.5 * d, 1.0, d), np.arange(0.5 * d, 0.061, d))
    inside = np.abs(y) < half(x)
    near = outline.query(np.column_stack([x[inside], y[inside]]))[0] <= SKIN
    area = 2.0 * near.sum() * d * d
    assert mesh.properties()["A"] == pytest.approx(area, rel=1e-3)
    assert SolidSection(mesh).mass_matrix()[0, 0] == pytest.approx(1800.0 * area, rel=1e-3)


def test_the_pressed_bond_against_the_solid_section(solid):
    """Numerics: two models of one section. Mass, axial and bending stiffness within 0.2 % (the walls are
    straight pieces between points; measured 0.08 % at most), the tension centre within 0.5 mm."""
    s = stiffnesses(pressed())
    for key in ("EA", "EI_chord", "EI_flap", "mass"):
        assert s[key] == pytest.approx(solid[key], rel=2e-3), key
    assert s["tension_centre"] == pytest.approx(solid["tension_centre"], abs=5e-4)


@pytest.mark.parametrize("trailing_edge, base", [("medial", 0.0), ("pinch", 0.0), ("medial", 0.012)])
def test_the_torsion_and_shear_of_the_trailing_edge(trailing_edge, base):
    """Numerics (TW-011): ``GJ``, the flapwise shear stiffness and the shear centre, where the shear flow has to
    cross between the two skins. 1 % and 0.5 % of the chord, as elsewhere for closed sections of
    thin walls. Measured 0.19 %, 0.37 % and 0.8 mm; without the crossing 3.4 %, 6.2 % and 28 mm (medial),
    2.3 %, 4.3 % and 20 mm (pinched), 1.3 %, 2.6 % and 13 mm (a blunt base 12 mm high, where the skins still touch).
    The reference's area comes first, within 1e-3 of the regions': the kernel's mesher (0.9.19) needs the smaller
    elements at the blunt base (measured 0.04 %)."""""
    cut = cut_of(trailing_edge=trailing_edge, base=base)
    exact = SolidSection(solid_mesh(trailing_edge=trailing_edge, base=base, element_size=0.01 if base else 0.02))
    area = sum(r.area for r in solid_regions(cut) if r.kind != "core")
    assert exact.mass_matrix()[0, 0] == pytest.approx(1800.0 * area, rel=1e-3)
    walls = ThinWalledSection.from_geometry(cut, lambda w: skin())
    assert walls.GJ_free == pytest.approx(exact.GJ_free, rel=0.01)
    GA = [1.0 / np.linalg.inv(s.timoshenko_stiffness(s.shear_centre))[0, 0] for s in (walls, exact)]
    assert GA[0] == pytest.approx(GA[1], rel=0.01)
    assert walls.shear_centre == pytest.approx(exact.shear_centre, abs=5e-3)


def test_the_restrained_warping_of_the_trailing_edge(mesh):
    """Numerics: warping stiffness and warping shear stiffness against the solid section, which leaves the shear through the
    walls out of the second (R4 section 3.1). Measured +0.8 % and -3.6 %; -41 % and -37 % if the skins do not touch in the
    model, and 4.2 times the second if the lines across them count in it."""
    exact, walls = SolidSection(mesh).analysis.benscoter_stiffness, pressed().analysis.benscoter_stiffness
    assert walls[7, 7] == pytest.approx(exact[7, 7], rel=0.02)
    assert walls[6, 6] == pytest.approx(exact[6, 6], rel=0.05)


def test_the_wall_shear_of_a_tapered_trailing_edge():
    """Numerics: a chord that falls by 5 % per metre, against the tapered solid section: the skins' mean shear stress under a moment, a
    shear force and a torque, over its size. Measured 3 %; 13 % without the taper, 27 % if the skins do not touch in the model."""
    blade = BladeGeometry([Station(z, 1.15 - 0.05 * z, Airfoil.naca4("0012"), pitch_axis=0.3) for z in (0.0, 6.0)],
                          "0A-LC-0R", SKIN, pitch_axis=0.3)
    metal, d, forces = card_from_constants(70e9, 70e9, 27e9, 0.3, 27e9, 27e9, 2700.0, "metal"), 1e-3, np.array([0.0, 30e3, 0.0, 0.0, 10e3, 1.5e3])
    wall, lam = WallLaminate([Ply(metal, SKIN, 0.0)]), Laminate([Ply(metal, SKIN, 0.0)])
    cuts = [blade.section_at(3.0 + x) for x in (-d, 0.0, d)]
    a, b, c = (SectionMesh.from_kernel(section_solid_mesh(k, element_size=0.02, order=2, regions="walls", split=kernel_layer_split(k, lambda w: wall)),
                                       lambda w: wall, origin=k.offset) for k in cuts)
    exact = SolidSectionAnalysis(b, taper_rates=(c.nodes - a.nodes) / (2 * d))
    before, an, after = (ThinWalledSection.from_geometry(k, lambda w: lam).analysis for k in cuts)
    g, slopes = an.section, wall_slopes(before.section, after.section, 2 * d)
    tapered, sums = TaperedWalls(an, slopes), {}
    for p, q in zip(exact.point_stresses(forces), exact._points):
        near = []
        for w in g.walls:
            t, r = g.tangent(w), np.array([p.y, p.z]) - g.points[w.start]
            if 0.0 <= r @ t <= g.length(w):
                near.append((abs(r @ g.normal(w)), w.wall_id))
        if not near or min(near)[0] > 0.6 * an.laminates[g.wall(min(near)[1]).laminate_id].thickness:
            continue
        w = g.wall(min(near)[1])
        t = g.tangent(w)
        s = (np.array([p.y, p.z]) - g.points[w.start]) @ t
        lean = ((1 - s / g.length(w)) * np.array(slopes[w.start]) + s / g.length(w) * np.array(slopes[w.end])) @ t
        xx, yy, zz, yz, xz, xy = p.stress
        hoop = t[0]**2 * yy + t[1]**2 * zz + 2 * t[0] * t[1] * yz
        sums[w.wall_id] = sums.get(w.wall_id, 0.0) + q.weight * np.array([1.0, s, t[0] * xy + t[1] * xz - (xx - hoop) * lean])
    rows = []
    for k, (size, s, tau) in sums.items():
        L = an.laminates[g.wall(k).laminate_id]
        rows.append([tau / size] + [(L.ABD() @ e)[2] / L.thickness for e in (tapered.law_strains_at(k, s / size, forces), an.law_strains_at(k, s / size, forces))])
    two, thin_walls, plain = np.array(rows).T
    error, without = (np.sqrt(np.mean((v - two)**2) / np.mean(two**2)) for v in (thin_walls, plain))
    assert error < 0.04
    assert without > 0.1


# ------------------------------------------------------------------------- the caller's own bond laminate
def test_an_own_bond_of_the_pressed_stacks_is_the_default():
    """Equations: the two skins given by hand, as one laminate or per thickness, are the pressed bond."""
    both = [Ply(p.material, p.thickness, -p.angle) for p in reversed(skin().plies)] + list(skin().plies)
    whole = sum(p.thickness for p in both)
    default = pressed().timoshenko_stiffness()
    for own in (Laminate(both), WallLaminate(both),
                lambda h: Laminate([Ply(p.material, p.thickness * h / whole, p.angle) for p in both])):
        assert np.allclose(thin(bond_laminate=own).timoshenko_stiffness(), default, rtol=1e-12, atol=1e-12 * default.max())


def test_the_bonds_own_axial_stiffness_and_mass():
    """Equations: a stiffer bond adds ``dE h L`` to ``EA`` and a heavier one ``d rho h L`` to the mass. No
    Poisson's ratio, so nothing else changes; the tolerance is round-off."""
    def card(E, rho):
        return card_from_constants(E, 1e9, 1e9, 0.0, 1e9, 1e9, rho, "bar")

    light, heavy = (thin(bond_laminate=Laminate([Ply(card(E, rho), 1e-3, 0.0)])) for E, rho in ((1e9, 500.0), (3e9, 900.0)))
    area = sum(k * w.laminate.thickness for k, w in zip(light.length, light.walls) if w.name == BOND_KIND)
    assert heavy.EA - light.EA == pytest.approx(2e9 * area, rel=1e-6)
    assert heavy.mass_per_length - light.mass_per_length == pytest.approx(400.0 * area, rel=1e-9)


@pytest.mark.parametrize("card", [ADHESIVE, CARBON], ids=lambda c: c.name)
def test_an_own_bond_changes_the_section_as_it_does_the_solid(mesh, solid, card):
    """Numerics: the change from the pressed bond to the caller's, in ``EA``, the chordwise bending
    stiffness, the tension centre and the mass. Within 6 %: the bond's walls stop where the section is
    two plies thin, and the solid's bond goes on to the end (measured 4 %)."""
    s, own = stiffnesses(pressed()), stiffnesses(thin(bond_laminate=Laminate([Ply(card, 1e-3, 0.0)])))
    ref = stiffnesses(SolidSection(with_bond(mesh, card)))
    for key in ("EA", "EI_chord", "tension_centre", "mass"):
        assert own[key] - s[key] == pytest.approx(ref[key] - solid[key], rel=0.06), key


def test_the_angle_of_an_own_bond_turns_toward_the_trailing_edge(mesh):
    """Numerics: the sign convention. Fibres at 30 degrees couple chordwise shear with extension as the
    solid's do, and at -30 degrees the coupling changes sign. The size is within 20 %, loose because the solid
    bond is held at its sides, where it joins the skins, and this small coupling feels that (measured 12 %)."""
    def coupling(s):
        K = s.timoshenko_stiffness()
        return K[1, 2] / np.sqrt(K[1, 1] * K[2, 2])      # chordwise shear with extension

    own = {a: coupling(thin(bond_laminate=Laminate([Ply(CARBON, 1e-3, a)]))) for a in (30.0, -30.0)}
    ref = coupling(SolidSection(with_bond(mesh, CARBON, 30.0)))
    assert abs(ref) > 1e-4
    assert own[30.0] == pytest.approx(ref, rel=0.2)
    assert own[-30.0] == pytest.approx(-own[30.0], rel=1e-6)


def test_stresses_in_an_adhesive_bond(mesh):
    """Numerics: the axial stress half-way along the bond, under axial force and chordwise bending, within
    2 % of the solid's (measured 0.7 %)."""
    section, solid_ = thin(bond_laminate=Laminate([Ply(ADHESIVE, 1e-3, 0.0)])), SolidSection(with_bond(mesh, ADHESIVE))
    walls = [k for k, w in enumerate(section.walls) if w.name == BOND_KIND]
    k = walls[len(walls) // 2 - 1]
    wall = list(section.analysis.section.walls)[k]
    x = 0.5 * (section.points[wall_end(section, k, 0)] + section.points[wall_end(section, k, 1)])[1]
    for forces in ([0, 0, 1e6, 0, 0, 0], [0, 0, 0, 1e5, 0, 0]):
        at = SaintVenantRecovery(section.analysis).at(wall.wall_id, 0.5 * section.length[k], to_engine(np.array(forces, float)))
        own = np.mean([p.stress_wall[0] for p in at.plies])
        states = [p for p in solid_.point_stresses(forces) if solid_.mesh.regions[p.element] == BOND_KIND]
        near = sorted(states, key=lambda p: abs(p.y - x))[:6]
        assert own == pytest.approx(np.mean([p.stress[0] for p in near]), rel=0.02)


def wall_end(section, k, end):
    return section.walls[k].end if end else section.walls[k].start


def test_every_route_takes_the_bond_and_bad_ones_are_refused():
    own = WallLaminate([Ply(ADHESIVE, 1e-3, 0.0)], shear_correction=1.0)
    gs = thin_walled_from_cut(cut_of(), lambda w: WallLaminate(skin().plies), bond_laminate=own)
    bond = {gs.section.wall(k).laminate_id for k, name in gs.wall_names.items() if name == BOND_KIND}
    assert bond and all(gs.laminates[i].shear_correction == 1.0 and gs.laminates[i].plies[0].material is ADHESIVE for i in bond)
    assert gs.analysis().stiffness[0, 0] == pytest.approx(thin(bond_laminate=own).EA, rel=1e-9)

    glued = thin(bond_laminate=lambda h: Laminate([Ply(GLASS, 5e-4, 0.0), Ply(ADHESIVE, h - 1e-3, 0.0), Ply(GLASS, 5e-4, 0.0)]))
    for w in (w for w in glued.walls if w.name == BOND_KIND):
        assert [p.thickness for p in w.laminate.plies][::2] == [5e-4, 5e-4]
    with pytest.raises(ValueError, match="bond_laminate returned"):
        thin(bond_laminate=lambda h: Laminate([Ply(ADHESIVE, 5e-3, 0.0)]))
    with pytest.raises(ValueError, match="centred"):
        thin(bond_laminate=Laminate([Ply(ADHESIVE, 1e-3, 0.0)], offset=1e-3))
    with pytest.raises(ValueError, match="one of the two"):
        thin(bond_laminate=own, trailing_edge_bond="omit")
    with pytest.raises(TypeError, match="needs a Laminate"):
        thin(bond_laminate=5e-3)
    with pytest.raises(ValueError, match="positive"):
        own_bond_laminate(own, 0.0)
    with pytest.warns(UserWarning, match="has no trailing-edge bond"):
        ThinWalledSection.from_geometry(cut_of(trailing_edge="pinch"), lambda w: skin(), bond_laminate=own)


# ------------------------------------------------------------------------- thickness derivatives of the solid section
@pytest.fixture(scope="module")
def ply_rate():
    """``d K / d t`` of the first ply of both skins, by building the section again."""
    h = 2e-5
    up, down = (SolidSection(solid_mesh(0, s * h)).timoshenko_stiffness() for s in (1, -1))
    return (up - down) / (2.0 * h)


def _worst(d, fd):
    return max(abs(d[i, i] / fd[i, i] - 1.0) for i in range(6))


def _derivative(mesh):
    an = SolidSectionAnalysis(mesh)
    return sum(solid_section_derivative(an, LayupParameter(i, 0, "thickness")).stiffness for i in sorted(mesh.laminates))


def test_the_solid_derivative_with_the_nodes_of_the_section_built_again(mesh, ply_rate):
    """Numerics: with the rates its nodes have when the section is built again, the derivative at the
    trailing edge is that of the stiffness. 1 %, from the difference's own step (measured 0.4 %)."""
    h = 2e-6
    up, down = solid_mesh(0, h), solid_mesh(0, -h)
    assert all(np.array_equal(a, b) for a, b in zip(up.elements, down.elements))
    V, own = (up.nodes - down.nodes) / (2.0 * h), copy.copy(mesh)
    first = min(mesh.laminates)
    own.velocities = {k: V if k == (first, 0) else np.zeros_like(V) for k in mesh.velocities}
    assert _worst(_derivative(own), ply_rate) < 0.01


@pytest.mark.xfail(reason="SM-036: the kernel's node rates at the trailing edge do not follow the pressed skins")
def test_the_solid_derivative_with_the_kernels_node_rates(mesh, ply_rate):
    """The same with ``SectionMesh.velocities`` as the kernel gives them (measured: 39 % off in ``GA_X``, 10 % in ``GJ``,
    7 % in the chordwise bending stiffness). Not strict: it passes once the kernel is right."""
    assert _worst(_derivative(mesh), ply_rate) < 0.01
