"""ThinWalledSection.from_geometry on cuts of the implicit geometry, checked against the
shell-mesh route: the kernel's shell mesh (curved 8-node, and 4-node) as a shell-fem model."""

import numpy as np
import pytest

from anisotropic_section_model import ThinWalledSection
from laminate_constitutive_model import FSDTModel, Laminate, create_default_library
from shell_fem import BladeBuilder
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel import SYSTEM_TYPE_LAYOUT_KEYS
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from laminate_binding import by_kind, by_label  # noqa: E402


AIRFOIL = Airfoil.naca4("0024")


def _prismatic(twist=0.0, offset=(0.0, 0.0)):
    return [Station(0.0, 1.0, AIRFOIL, twist=twist, pitch_axis=0.3, offset=offset),
            Station(4.0, 1.0, AIRFOIL, twist=twist, pitch_axis=0.3, offset=offset)]


def _cut(stations=None, z=1.0, layout="2D-F-LC-0R", **kw):
    options = dict(spar_cap_thickness=0.008, shear_web_thickness=0.002, web_positions=(0.18, 0.48),
                   trailing_edge="pinch")
    options.update(kw)
    return BladeGeometry(stations or _prismatic(), layout, 0.003, pitch_axis=0.3, **options).section_at(z)


def _geometry(stations=None, layout="2D-F-LC-0R", **kw):
    options = dict(spar_cap_thickness=0.008, shear_web_thickness=0.002, web_positions=(0.18, 0.48),
                   trailing_edge="pinch")
    options.update(kw)
    return BladeGeometry(stations or _prismatic(), layout, 0.003, pitch_axis=0.3, **options)


def _kernel_blade(geo, laminates, h=0.05, zs=(0.0, 1.0, 2.0, 3.0, 4.0), curved=True):
    """The kernel's shell mesh of ``geo`` as a shell-fem blade: curved 8-node quads, or 4-node."""
    mesh = shell_mesh(geo, h=h, zs=list(zs))
    if curved:
        mesh = quadratic_shell_mesh(mesh, geo)
    return BladeBuilder.from_shell_mesh(mesh, geo).build(by_label(mesh, laminates), FSDTModel())


@pytest.fixture(scope="module")
def cut():
    return _cut()


@pytest.fixture(scope="module")
def laminates():
    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    return by_kind({
        "skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
        "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
        "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3),
    })


@pytest.fixture(scope="module")
def sections(cut, laminates):
    from_geometry = ThinWalledSection.from_geometry(cut, laminates)
    blade = _kernel_blade(_geometry(), laminates)
    return from_geometry, ThinWalledSection.from_blade_mesh(blade, z=2.0)


def test_from_geometry_matches_the_shell_mesh_section(sections):
    geo, mesh = sections
    assert geo.n_cells == mesh.n_cells == 3
    for name in ("EA", "EI_XX", "EI_YY", "GJ"):
        assert getattr(geo, name) == pytest.approx(getattr(mesh, name), rel=0.015), name
    assert geo.EGamma == pytest.approx(mesh.EGamma, rel=0.05)
    assert np.allclose(geo.shear_centre, mesh.shear_centre, atol=0.003)


def test_from_geometry_merges_caps_into_the_skin(sections, laminates):
    geo, _ = sections
    names = {w.name for w in geo.walls}
    assert {"spar_cap_suction_surface", "spar_cap_pressure_surface", "shear_web_0", "shear_web_1"} <= names
    stack = laminates["cap"].thickness + laminates["skin"].thickness
    for w in geo.walls:
        if w.name.startswith("spar_cap"):
            assert w.laminate.thickness == pytest.approx(stack)
    # the box walls carry the stacked laminate: the spar cap length is the bonded length
    cap_length = sum(geo.length[k] for k, w in enumerate(geo.walls) if w.name == "spar_cap_suction_surface")
    assert cap_length == pytest.approx(0.30, rel=0.05)


def test_from_geometry_laminate_lookup_and_checks(cut, laminates):
    lib = create_default_library()
    thick = Laminate.from_angles(lib.get("E-glass/epoxy"), [0, 45, -45, -45, 45, 0, 0, 0], 0.5e-3)
    with pytest.raises(ValueError, match="mm thick"):
        ThinWalledSection.from_geometry(cut, by_kind(laminates, skin=thick))
    with pytest.raises(KeyError, match="shear_web_0"):
        ThinWalledSection.from_geometry(cut, by_kind(skin=laminates["skin"], cap=laminates["cap"]))
    # a callable binds each wall; a full label in it beats the kind
    stiff_web = Laminate.from_angles(lib.get("E-glass/epoxy"), [45, -45, 0, 0, -45, 45], 0.5e-3)
    base = ThinWalledSection.from_geometry(cut, laminates)
    one = ThinWalledSection.from_geometry(cut, by_kind(laminates, shear_web_1=stiff_web))
    assert any(w.laminate is stiff_web for w in one.walls if w.name == "shear_web_1")
    assert all(w.laminate is not stiff_web for w in one.walls if w.name == "shear_web_0")
    assert one.EA > base.EA


def test_laminate_lookup_takes_exact_labels_or_a_callable(cut, laminates):
    from anisotropic_section_model.thin_walled import WallLaminate
    from anisotropic_section_model.thin_walled.from_geometry import laminate_lookup

    web = cut.wall("shear_web_0")
    lam = WallLaminate.from_laminate(laminates["web"])
    other = WallLaminate.from_laminate(laminates["skin"])
    assert laminate_lookup(web, {"shear_web_0": lam, "web": other}) is lam  # exact label
    assert laminate_lookup(web, lambda wall: lam if wall.kind == "web" else other) is lam
    assert laminate_lookup(web, {"shear_web_0": 7}, {7: lam}) is lam
    for region_or_kind in ("shear_web", "web", "skin"):   # no fallback from the label
        with pytest.raises(KeyError, match="shear_web_0"):
            laminate_lookup(web, {region_or_kind: lam})


@pytest.fixture(scope="module")
def geometry_blade(laminates):
    return _kernel_blade(_geometry(), laminates)


def test_geometry_mesh_section_matches_the_thin_wall_section(geometry_blade, laminates):
    mesh_section = ThinWalledSection.from_blade_mesh(geometry_blade, z=2.0)
    direct = ThinWalledSection.from_geometry(_geometry().section_at(2.0), laminates)
    for name in ("EA", "EI_XX", "EI_YY", "GJ"):
        assert getattr(mesh_section, name) == pytest.approx(getattr(direct, name), rel=0.005), name
    assert np.allclose(mesh_section.shear_centre, direct.shear_centre, atol=1e-3)


def test_mesh_section_takes_the_kernel_region_names_and_skips_the_tip_closure(geometry_blade):
    """At the tip the tip closure lies in the section plane: it is not a wall."""
    mid = ThinWalledSection.from_blade_mesh(geometry_blade, z=2.0)
    tip = ThinWalledSection.from_blade_mesh(geometry_blade, z=4.0)
    assert tip.n_cells == mid.n_cells == 3
    assert tip.GJ == pytest.approx(mid.GJ, rel=1e-6)  # prismatic
    names = {w.name for w in tip.walls}
    assert {"spar_cap_suction_surface", "spar_cap_pressure_surface", "shear_web_0", "shear_web_1",
            "skin_suction_surface:leading_edge", "skin_pressure_surface:trailing_edge"} <= names
    assert not any(n.startswith("tip_closure") for n in names)


def test_curved_mesh_is_closer_than_the_flat_mesh(sections, laminates):
    """Curved 8-node elements follow the section; 4-node facets cut its corners."""
    direct, curved = sections
    flat = ThinWalledSection.from_blade_mesh(_kernel_blade(_geometry(), laminates, curved=False), z=2.0)
    for name in ("EI_YY", "GJ"):
        exact = getattr(direct, name)
        assert abs(getattr(curved, name) - exact) < abs(getattr(flat, name) - exact), name


@pytest.mark.parametrize("layout", SYSTEM_TYPE_LAYOUT_KEYS)
def test_every_layout_gives_a_section(layout, laminates):
    geo = BladeGeometry(_prismatic(), layout, 0.003, spar_cap_thickness=0.008, shear_web_thickness=0.002,
                        pitch_axis=0.3, trailing_edge="pinch")
    cut = geo.section_at(1.0)
    section = ThinWalledSection.from_geometry(cut, laminates)
    assert section.n_cells == len(cut.cells) >= 1
    assert section.GJ > 0.0 and section.EA > 0.0


@pytest.mark.parametrize("layout", ["0A-LC-0R", "1C-F-LC-0R", "3B-CN-LC-0R", "5D-F-LC-0R"])
def test_layouts_mesh(layout, laminates):
    geo = BladeGeometry(_prismatic(), layout, 0.003, spar_cap_thickness=0.008, shear_web_thickness=0.002,
                        pitch_axis=0.3, trailing_edge="pinch")
    blade = _kernel_blade(geo, laminates, zs=(0.0, 1.0), curved=False)
    from_mesh = ThinWalledSection.from_blade_mesh(blade, z=0.0)
    direct = ThinWalledSection.from_geometry(geo.section_at(0.0), laminates)
    assert from_mesh.n_cells == direct.n_cells
    assert from_mesh.GJ == pytest.approx(direct.GJ, rel=0.01)
    assert from_mesh.EA == pytest.approx(direct.EA, rel=0.01)
