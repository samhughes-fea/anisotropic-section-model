"""Section meshes read from the geometry kernel's own solid mesh (``solid.from_kernel``).

The kernel meshes the section; ASM binds the laminates. The mesh's area is the
kernel's regions', and its stiffness agrees with ASM's own mesher of the same cut to
the difference of their geometries (that mesher moves cap edges under the webs and
ends the trailing-edge columns on the camber line).
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402

from laminate_constitutive_model.laminate_mechanics import Ply  # noqa: E402
from anisotropic_section_model import SolidSection  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.from_geometry import section_mesh_from_cut  # noqa: E402
from anisotropic_section_model.solid.from_kernel import kernel_layer_split  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from laminate_binding import by_kind  # noqa: E402

GLASS = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = card_from_constants(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)
FOAM = SolidMaterial.isotropic(E=100e6, nu=0.3, rho=80.0)
H = 0.02


def lam(mat, angles, t=0.5e-3):
    return WallLaminate([Ply(mat, t, a) for a in angles])


LAMINATES = by_kind({"skin": lam(GLASS, [0, 45, -45, -45, 45, 0]), "web": lam(GLASS, [45, -45, -45, 45]),
                     "cap": lam(CARBON, [0] * 16)})


def cut_of(layout: str, twist: float = 0.0):
    af = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.0, af, twist=twist, pitch_axis=0.3), Station(6.0, 1.0, af, twist=twist, pitch_axis=0.3)]
    geo = BladeGeometry(stations, layout, 0.003, 0.008, 0.002, pitch_axis=0.3)
    return geo.section_at(3.0)


def kernel_mesh(cut, regions="walls", **options):
    return section_solid_mesh(cut, element_size=H, order=2, regions=regions,
                              split=kernel_layer_split(cut, LAMINATES), **options)


def numbers(mesh):
    a = SolidSectionAnalysis(mesh)
    K = a.classical_stiffness
    yt, zt = a.tension_centre
    return {"EA": K[0, 0], "EI_flap": K[1, 1] - K[0, 0] * zt**2, "EI_edge": K[2, 2] - K[0, 0] * yt**2,
            "GJ": 1.0 / a.flexibility[5, 5]}


@pytest.fixture(scope="module", params=["0A-LC-0R", "2A-F-LC-0R", "2D-F-LC-0R"])
def built(request):
    cut = cut_of(request.param)
    source = kernel_mesh(cut)
    return cut, source, SectionMesh.from_kernel(source, LAMINATES, origin=cut.offset)


def test_the_mesh_is_the_kernels_with_the_regions_area(built):
    cut, source, mesh = built
    assert mesh.nodes.shape == np.asarray(source.nodes).shape and len(mesh.elements) == len(source.elements)
    assert set(mesh.kinds) <= {"Q8", "T6"}
    exact = sum(r.area for r in solid_regions(cut) if r.kind != "core")
    assert mesh.properties()["A"] == pytest.approx(exact, rel=1e-4)


def test_each_element_has_its_plys_material_and_angle(built):
    _, source, mesh = built
    assert mesh.labels == [str(x) for x in source.layer] and mesh.regions == [str(x) for x in source.region]
    for e, (label, tag) in enumerate(zip(mesh.labels, mesh.plies)):
        laminate = LAMINATES[label.split(":")[0] if label in LAMINATES else
                             ("web" if label.startswith("shear_web") else "cap" if label.startswith("spar_cap") else "skin")]
        lam_id, ply = tag
        assert mesh.laminates[lam_id] is laminate and ply == int(source.sublayer[e])
        assert mesh.theta[e] == laminate.lcm_plies[ply].angle
        assert mesh.materials[mesh.material_ids[e]].E1 == pytest.approx(
            181e9 if label.startswith("spar_cap") else 38.6e9)


def test_the_wall_direction_has_the_stacking_direction_on_its_left(built):
    """``x cross e_s`` is the stacking direction: the kernel's ``normal``, along which its sub-layers count."""
    _, source, mesh = built
    alpha = np.radians(mesh.alpha)
    stacking = np.column_stack([-np.sin(alpha), np.cos(alpha)])
    assert np.allclose(stacking, np.asarray(source.normal), atol=1e-12)
    # on a web the plies count along that direction, from one face to the other
    centre = np.array([mesh.nodes[el[:4]].mean(axis=0) for el in mesh.elements])
    for label in {x for x in mesh.labels if x.startswith("shear_web")}:
        of = [e for e, x in enumerate(mesh.labels) if x == label]
        ply = np.array([mesh.plies[e][1] for e in of])
        along = np.einsum("ij,ij->i", centre[of], stacking[of])
        assert np.corrcoef(ply, along)[0, 1] > 0.9, label


def test_the_stiffness_agrees_with_asms_own_mesher(built):
    cut, _, mesh = built
    new = numbers(mesh)
    old = numbers(section_mesh_from_cut(cut, LAMINATES, element_size=H, velocities=False))
    for key in new:
        assert new[key] == pytest.approx(old[key], rel=0.02), key  # the two meshers' geometries differ


def test_fill_regions_take_the_fill_material():
    cut = cut_of("2A-F-LC-0R")
    source = kernel_mesh(cut, regions="all")
    with pytest.raises(ValueError, match="no fill material"):
        SectionMesh.from_kernel(source, LAMINATES)
    mesh = SectionMesh.from_kernel(source, LAMINATES, fill={"core": FOAM})
    cores = [e for e, k in enumerate(source.region_kind) if k == "core"]
    assert cores and all(mesh.plies[e] is None and mesh.materials[mesh.material_ids[e]] is FOAM for e in cores)
    hollow = SectionMesh.from_kernel(kernel_mesh(cut), LAMINATES)
    exact = sum(r.area for r in solid_regions(cut))
    assert mesh.properties()["A"] == pytest.approx(exact, rel=1e-4)
    ea, ea_hollow = (SolidSectionAnalysis(m).classical_stiffness[0, 0] for m in (mesh, hollow))
    core_area = sum(r.area for r in solid_regions(cut) if r.kind == "core")
    assert ea - ea_hollow == pytest.approx(100e6 * core_area, rel=0.05)  # the foam's own E A, less its Poisson coupling
    assert SolidSection.from_kernel_mesh(source, LAMINATES, fill=FOAM).analysis.classical_stiffness[0, 0] == pytest.approx(ea)


def test_a_mesh_that_was_not_split_by_plies_is_refused():
    cut = cut_of("0A-LC-0R")
    plain = section_solid_mesh(cut, element_size=H, order=2, regions="walls")
    with pytest.raises(ValueError, match="sub-layer"):
        SectionMesh.from_kernel(plain, LAMINATES)
    linear = section_solid_mesh(cut, element_size=H, order=1, regions="walls", split=kernel_layer_split(cut, LAMINATES))
    if "T3" in linear.kinds:
        with pytest.raises(ValueError, match="T3"):
            SectionMesh.from_kernel(linear, LAMINATES)


def test_a_laminate_of_another_thickness_is_refused():
    thick = by_kind({"skin": lam(GLASS, [0] * 8), "web": lam(GLASS, [0] * 4), "cap": lam(CARBON, [0] * 16)})
    with pytest.raises(ValueError, match="mm thick in the geometry"):
        kernel_layer_split(cut_of("0A-LC-0R"), thick)


def test_stations_are_the_kernels_columns_across_the_wall(built):
    """Each station is one column of wall elements: one run, each row of each ply once, every ply."""
    _, source, mesh = built
    assert mesh.stations is not None and len(mesh.stations) == len(mesh.elements)
    columns: dict = {}
    for e, st in enumerate(mesh.stations):
        if st is not None:
            columns.setdefault(st, []).append(e)
    assert sorted(columns) == list(range(len(columns)))
    full = walls = 0
    for els in columns.values():
        assert len({source.element_run[e] for e in els}) == 1
        rows = [(mesh.labels[e], mesh.plies[e][1], int(source.row[e])) for e in els]
        assert len(set(rows)) == len(rows)
        plies = sum(len(mesh.laminates[i].lcm_plies) for i in {mesh.plies[e][0] for e in els})
        if source.element_run[els[0]] == "trailing_edge_bond":
            continue                         # the bond joins two skins: it is not a wall's column
        walls += 1
        # a ply may take two rows of elements where a run of the skin ends inside the web's foot
        full += len({mesh.plies[e] for e in els}) == plies
    # all but the last of the pressure skin, whose inner row stands on the suction skin's nodes
    assert full > 0.95 * walls


def test_the_gbt_modes_release_the_hoop_force_on_the_kernel_mesh():
    from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes

    cut = cut_of("0A-LC-0R")
    mesh = SectionMesh.from_kernel(kernel_mesh(cut), LAMINATES)
    modes = SolidCrossSectionModes(SolidSectionAnalysis(mesh), max_modes=2)
    assert modes._hoop
    held = SolidCrossSectionModes(modes.analysis, max_modes=2)
    held.__dict__.update(_modes=modes._modes, _warping=modes._warping, _hoop={})
    point = next(iter(modes.analysis._points))
    assert np.all(np.isfinite(modes.strain_map(point, 2)))
    assert not np.allclose(modes.strain_map(point, 2), held.strain_map(point, 2))


# ---------------------------------------------------------------------- ply-thickness velocities
def _per_ply(mesh) -> bool:
    import inspect

    return "sublayer" in inspect.signature(mesh.thickness_velocities).parameters


def test_ply_thickness_derivatives_follow_the_kernels_velocities():
    """``velocities`` are the kernel's own, per ply: the exact thickness derivatives are those
    of the mesh moved along them, and a ply gains mass at the rate of its own length."""
    import dataclasses

    from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter
    from test_solid_layup_sensitivity import _check, _exact, _values

    cut = cut_of("2A-F-LC-0R")
    source = kernel_mesh(cut)
    if not _per_ply(source):
        pytest.skip("this geometry kernel gives thickness velocities per layer only (per ply from 0.9.16)")
    mesh = SectionMesh.from_kernel(source, LAMINATES, origin=cut.offset)
    assert set(mesh.velocities) == {tag for tag in mesh.plies if tag is not None}
    an = SolidSectionAnalysis(mesh)
    areas = np.asarray(source.element_areas())
    h = 1e-6
    for lid, lam_ in mesh.laminates.items():
        for ply in (0, len(lam_.lcm_plies) - 1):
            d = solid_section_derivative(an, LayupParameter(lid, ply, "thickness"), benscoter=True, geometric=True)
            V = mesh.velocities[(lid, ply)]
            plus, minus = (_values(SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + s * V)))
                           for s in (h, -h))
            _check(_exact(d), plus, minus, h, 2e-5)
            own = sum(areas[e] for e, tag in enumerate(mesh.plies) if tag == (lid, ply))
            p = lam_.lcm_plies[ply]
            length = own / p.thickness
            assert d.mass["m"] == pytest.approx(p.material.density * length, rel=0.02)  # the walls' curvature


def test_a_thicker_skin_ply_grows_inward_from_the_outer_mould_line():
    """The kernel's convention: the outline of the section does not move with a skin ply."""
    cut = cut_of("0A-LC-0R")
    source = kernel_mesh(cut)
    if not _per_ply(source):
        pytest.skip("this geometry kernel gives thickness velocities per layer only (per ply from 0.9.16)")
    mesh = SectionMesh.from_kernel(source, LAMINATES, origin=cut.offset)
    from scipy.spatial import ConvexHull

    hull = ConvexHull(mesh.nodes).vertices  # a NACA 0024 is convex: these lie on the outer mould line
    assert len(hull) > 20
    for tag, V in mesh.velocities.items():
        assert np.abs(V[hull]).max() < 1e-7
        assert np.abs(V).max() > 0.5


def test_asms_own_section_mesher_is_deprecated():
    """From 0.22.0 the kernel meshes the section: ASM's own mesher warns and names the replacement."""
    from anisotropic_section_model.solid.compare import compare_cut

    cut = cut_of("0A-LC-0R")
    with pytest.warns(DeprecationWarning, match="section_mesh_from_cut is deprecated.*not before 0.24.0.*SectionMesh.from_kernel"):
        own = section_mesh_from_cut(cut, LAMINATES, element_size=H, velocities=False)
    with pytest.warns(DeprecationWarning, match="SolidSection.from_cut is deprecated.*not before 0.24.0.*from_kernel_mesh"):
        SolidSection.from_cut(cut, LAMINATES, element_size=H, velocities=False)
    with pytest.warns(DeprecationWarning, match="compare_cut without mesh=.*not before 0.24.0"):
        old = compare_cut(cut, LAMINATES, element_size=H)
    assert len(own.elements) > 0

    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("error", DeprecationWarning)
        new = compare_cut(cut, LAMINATES, mesh=kernel_mesh(cut))
    # the same section on the two meshes: the solid 6 x 6 moves by the meshers' difference in geometry
    scale = np.abs(np.diag(old.solid_stiffness))
    assert np.all(np.abs(np.diag(new.solid_stiffness) - np.diag(old.solid_stiffness)) < 0.03 * scale)
    assert np.allclose(new.thin_walled_stiffness, old.thin_walled_stiffness)
