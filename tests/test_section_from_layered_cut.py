"""ThinWalledSection.from_layered_cut: one laminate per wall segment from the kernel's layer extents."""

import dataclasses
import math
from types import SimpleNamespace

import pytest

from anisotropic_section_model import ThinWalledSection
from anisotropic_section_model.thin_walled.from_geometry import segment_laminates
from laminate_constitutive_model import Laminate, create_default_library
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station

blade = pytest.importorskip("implicit_geometry_kernel.blade")
structure = pytest.importorskip("implicit_geometry_kernel.structure")

AIRFOIL = Airfoil.naca4("0024")
HOST = "spar_cap_suction_surface"


@pytest.fixture(scope="module")
def geo():
    stations = [Station(0.0, 1.0, AIRFOIL, pitch_axis=0.3), Station(4.0, 1.0, AIRFOIL, pitch_axis=0.3)]
    return BladeGeometry(stations, "2D-F-LC-0R", 0.003, pitch_axis=0.3, spar_cap_thickness=0.008,
                         shear_web_thickness=0.002, web_positions=(0.18, 0.48), trailing_edge="pinch")


@pytest.fixture(scope="module")
def jet(geo):
    # the section jet at z = 1 (a straight axis, so s = z); its cut is the builder's
    return blade.probe(blade.BladeField(geo, refine=False), 1.0)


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


def test_without_extents_it_is_the_wall_lookup_section(jet, book):
    lams, laminate_for = book
    cut = jet.cut
    empty = jet.layer_assignment([])
    layered = ThinWalledSection.from_layered_cut(cut, empty, laminate_for)
    walled = ThinWalledSection.from_geometry(
        cut, lambda wall: lams["web" if wall.kind == "web" else "cap" if wall.kind == "cap" else "skin"])
    for name in ("EA", "EI_XX", "EI_YY", "GJ"):
        assert getattr(layered, name) == pytest.approx(getattr(walled, name), rel=1e-9), name
    assert layered.shear_centre == pytest.approx(walled.shear_centre, abs=1e-9)


def test_extents_reach_each_segment_with_its_outer_face_on_the_mould_line(jet, book):
    _lams, laminate_for = book
    cut = jet.cut
    ex = [structure.LayerExtent("uc0", HOST, (0.1, 0.9), 0.004, position=0)]
    a = jet.layer_assignment(ex)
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
    base = ThinWalledSection.from_layered_cut(cut, jet.layer_assignment([]), laminate_for)
    more = ThinWalledSection.from_layered_cut(cut, a, laminate_for)
    assert more.EA != pytest.approx(base.EA, rel=1e-3)


def test_errors(jet, book):
    _lams, laminate_for = book
    cut = jet.cut
    a = jet.layer_assignment([])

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


def test_fibre_angles_are_passed_on_where_a_layer_has_one(jet, book):
    """Kernel decision 0051: a rule's angle per layer and segment, NaN where the layer has none."""
    lams, laminate_for = book
    cut = jet.cut
    ex = [structure.LayerExtent("uc0", HOST, (0.1, 0.9), 0.004, position=0),
          structure.LayerExtent("skin0", HOST, (0.0, 1.0), 0.003, position=1)]
    a = jet.layer_assignment(ex)
    turned = math.radians(20.0)

    def report(angle):
        rows = tuple(tuple(angle if key == "uc0" else math.nan for key in keys) for keys in a.layers)
        return SimpleNamespace(z=a.z, layers=a.layers, layer_thicknesses=a.layer_thicknesses, layer_angles=rows)

    asked = []

    def with_angles(keys, thicknesses, z, angles=None):
        asked.append((keys, angles))
        plies = list(laminate_for(keys, thicknesses, z).plies)
        if angles is not None:
            for key, t, angle in zip(keys, thicknesses, angles):
                assert math.isnan(angle) == (key != "uc0")
            own = Laminate.from_angles(lams["cap"].plies[0].material, [math.degrees(angles[0])] * 16,
                                       thicknesses[0] / 16).plies
            plies = list(own) + plies[16:]
        return Laminate(plies, "+".join(keys))

    straight = ThinWalledSection.from_layered_cut(cut, a, laminate_for)
    zero = ThinWalledSection.from_layered_cut(cut, report(0.0), with_angles)
    assert zero.EA == pytest.approx(straight.EA, rel=1e-12)
    assert all((angles is not None) == ("uc0" in keys) for keys, angles in asked)
    calls = []
    segment_laminates(cut, report(turned), lambda *args, **kw: calls.append(args) or with_angles(*args, **kw))
    assert len(calls) == len(set(calls))  # NaN beside an angle does not split a stack
    turned_section = ThinWalledSection.from_layered_cut(cut, report(turned), with_angles)
    assert turned_section.EA < 0.99 * straight.EA
    # no rule anywhere: a laminate_for without the keyword still works
    ThinWalledSection.from_layered_cut(cut, report(math.nan), laminate_for)
    bad = report(turned)
    bad.layer_angles = bad.layer_angles[:-1]
    with pytest.raises(ValueError, match="angles for"):
        segment_laminates(cut, bad, with_angles)
