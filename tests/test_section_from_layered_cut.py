"""ThinWalledSection.from_layered_cut: one laminate per wall segment from the kernel's layer extents."""

import dataclasses

import pytest

from anisotropic_section_model import ThinWalledSection
from anisotropic_section_model.thin_walled.from_geometry import segment_laminates
from shell_fem import Laminate, create_default_library
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

blade = pytest.importorskip("implicit_geometry_kernel.blade")
structure = pytest.importorskip("implicit_geometry_kernel.structure")
if not hasattr(blade, "cut_layer_assignment"):
    pytest.skip("needs the kernel's cut_layer_assignment", allow_module_level=True)

AIRFOIL = Airfoil.naca4("0024")
HOST = "spar_cap_suction_surface"


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.0, AIRFOIL, pitch_axis=0.3), Station(4.0, 1.0, AIRFOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                         shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")


@pytest.fixture(scope="module")
def book():
    lib = create_default_library()
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    lams = {"skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
            "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
            "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)}

    def kind(key):
        return "web" if key.startswith("shear_web") else "cap" if "cap" in key or key.startswith("uc") else "skin"

    def laminate_for(keys, thicknesses, z):
        plies = []
        for key, t in zip(keys, thicknesses):
            base = lams[kind(key)]
            plies += Laminate.from_angles(base.plies[0].material, [p.angle for p in base.plies],
                                          t / len(base.plies)).plies
        return Laminate(plies, "+".join(keys))

    return lams, laminate_for


def test_without_extents_it_is_the_wall_lookup_section(geo, book):
    lams, laminate_for = book
    cut = geo.section_at(1.0)
    empty = blade.cut_layer_assignment(cut, geo, [])
    layered = ThinWalledSection.from_layered_cut(cut, empty, laminate_for)
    walled = ThinWalledSection.from_geometry(
        cut, lambda wall: lams["web" if wall.kind == "web" else "cap" if wall.kind == "cap" else "skin"])
    for name in ("EA", "EI_XX", "EI_YY", "GJ"):
        assert getattr(layered, name) == pytest.approx(getattr(walled, name), rel=1e-9), name
    assert layered.shear_centre == pytest.approx(walled.shear_centre, abs=1e-9)


def test_extents_reach_each_segment_with_its_outer_face_on_the_mould_line(geo, book):
    _lams, laminate_for = book
    cut = geo.section_at(1.0)
    ex = [structure.LayerExtent("uc0", HOST, (0.1, 0.9), 0.004, position=0)]
    a = blade.cut_layer_assignment(cut, geo, ex)
    assert a.covered.any()
    stacks = segment_laminates(cut, a, laminate_for)
    for k, (seg, (keys, lam)) in enumerate(zip(cut.mid_surface().segments, stacks)):
        outer = cut.wall(seg.layers[-1])
        if a.covered[k]:
            # the extents are the segment's whole stack, as a layup tool places every ply
            assert keys == tuple(a.layers[k])
            assert lam.thickness == pytest.approx(sum(a.layer_thicknesses[k]), rel=1e-12)
        else:
            assert keys == tuple(seg.layers)
        if outer.kind != "web":
            # outer face: the wall's own mid-surface plus half its thickness
            assert lam.offset + 0.5 * lam.thickness == pytest.approx(0.5 * outer.thickness, abs=1e-12)
        else:
            assert lam.offset == 0.0
    base = ThinWalledSection.from_layered_cut(cut, blade.cut_layer_assignment(cut, geo, []), laminate_for)
    more = ThinWalledSection.from_layered_cut(cut, a, laminate_for)
    assert more.EA != pytest.approx(base.EA, rel=1e-3)


def test_errors(geo, book):
    _lams, laminate_for = book
    cut = geo.section_at(1.0)
    a = blade.cut_layer_assignment(cut, geo, [])

    def thick(keys, thicknesses, z):
        lam = laminate_for(keys, thicknesses, z)
        return Laminate(list(lam.plies) * 2, lam.name)

    with pytest.raises(ValueError, match="mm thick"):
        segment_laminates(cut, a, thick)
    segment_laminates(cut, a, thick, thickness_tol=None)
    with pytest.raises(TypeError, match="not a Laminate"):
        segment_laminates(cut, a, lambda *args: None)
    with pytest.raises(ValueError, match="segments"):
        segment_laminates(cut, dataclasses.replace(a, layers=a.layers[:-1]), laminate_for)
