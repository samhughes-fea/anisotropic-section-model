"""Shear-deformable walls that end at each other's faces (``WallMesh.from_thin_walled(junctions=
"faces")``, R2 section 3.16), against the 2D solid section whose webs stand on the caps' faces."""
import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState
from test_thin_walled_junctions import CARBON, _box, _cap, _capped_box, _diagonal, _sandwich, _solid, _web

from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

RATES = (0.02, 0.03, 0.05)


def _walls(section, laminates, **kw):
    return SolidSectionAnalysis(WallMesh.from_thin_walled(section, laminates, **{"junctions": "faces", **kw}))


def _loop(points, flipped=()):
    ends = [(i + 1, (i + 1) % 4 + 1) for i in range(4)]
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, *(e[::-1] if i in flipped else e), 1) for i, e in enumerate(ends)])


@pytest.mark.parametrize("lean, cap, web, tol", [(0.0, _cap(0.02), 4e-3, 0.005), (0.0, _cap(0.07), 20e-3, 0.005),
                                                 (0.0, _cap(0.12), 20e-3, 0.016), (0.25, _cap(0.07), 20e-3, 0.02),
                                                 (0.0, _sandwich(), 4e-3, 0.02)])
def test_thick_caps_follow_the_solid_section(lean, cap, web, tol):
    section, laminates = _box(lean), {1: cap, 2: _web(web)}
    solid, walls = _solid(section, laminates), _walls(section, laminates, elements_along=2)
    np.testing.assert_allclose(_diagonal(walls.stiffness), _diagonal(solid.stiffness), rtol=tol)
    for key in ("m", "I_yy", "I_zz"):
        assert walls.mass_properties[key] == pytest.approx(solid.mass_properties[key], rel=1e-3)


def test_a_box_drawn_by_its_outer_faces_is_the_box_drawn_by_its_mid_lines():
    """Two walls at a corner end where their mid-planes meet, whichever way each is drawn, on
    straight and on curved and twisted beams, with rigid and with straining corners."""
    t = 8e-3
    angles = (30, -20, 10)
    outer = _loop([(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)])
    inner = _loop([(-0.2 + t / 2, -0.1 + t / 2), (0.2 - t / 2, -0.1 + t / 2), (0.2 - t / 2, 0.1 - t / 2),
                   (-0.2 + t / 2, 0.1 - t / 2)])
    plies = [make_ply(CARBON, t / 3, a) for a in angles]
    for corners in ("rigid", "straining"):
        for rates in (None, RATES):
            a, b = (SolidSectionAnalysis(WallMesh.from_thin_walled(s, {1: WallLaminate(plies, offset=o)}, junctions=j,
                                                                   corners=corners), initial_curvature=rates).stiffness
                    for s, o, j in ((outer, t / 2, "faces"), (inner, 0.0, "points")))
            np.testing.assert_allclose(a, b, rtol=0, atol=1e-10 * np.abs(b).max())
            np.testing.assert_allclose(_diagonal(a), _diagonal(b), rtol=1e-9)


def test_a_corner_of_a_centred_wall_and_one_off_its_line():
    """Caps drawn on their outer faces, webs on their mid-lines: the box drawn by its mid-lines (D6 TW-012)."""
    (outer, a), (mid, b) = _capped_box(True), _capped_box(False)
    for corners in ("rigid", "straining"):
        got, ref = (SolidSectionAnalysis(WallMesh.from_thin_walled(s, L, junctions=j, corners=corners)).stiffness
                    for s, L, j in ((outer, a, "faces"), (mid, b, "points")))
        d = 1.0 / np.sqrt(np.diag(ref))
        np.testing.assert_allclose(d[:, None] * got * d, d[:, None] * ref * d, rtol=0, atol=1e-9)


def test_a_leaning_web_does_not_depend_on_where_the_cap_has_its_reference_line():
    t, lean, H = 0.07, 0.25, 0.33
    outer = _box(lean)
    shift = 0.5 * t * lean / H
    points = {k: (y + (0.0 if k in (1, 4, 5, 8) else shift if z < 0 else -shift), z + (t / 2 if z < 0 else -t / 2))
              for k, (y, z) in outer.points.items()}
    a = _walls(outer, {1: _cap(t), 2: _web(20e-3)}, elements_along=2)
    b = _walls(MidlineGeometry(points, outer.walls), {1: WallLaminate([make_ply(CARBON, t, 0)]), 2: _web(20e-3)},
               elements_along=2)
    np.testing.assert_allclose(_diagonal(a.stiffness), _diagonal(b.stiffness), rtol=2e-3)
    assert a.mass_properties["m"] == pytest.approx(b.mass_properties["m"], rel=1e-9)


def test_walls_with_nothing_buried_do_not_change():
    section = _loop([(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)])
    laminates = {1: _web(8e-3)}
    np.testing.assert_allclose(_walls(section, laminates).stiffness, _walls(section, laminates, junctions="points").stiffness,
                               rtol=1e-12, atol=1.0)


def test_a_twisted_beam_follows_its_solid_section():
    section, laminates, rates = _box(), {1: _cap(0.07), 2: _web(20e-3)}, (0.0, 0.0, 0.05)
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=6), initial_curvature=rates)
    walls = SolidSectionAnalysis(WallMesh.from_thin_walled(section, laminates, elements_along=2, junctions="faces"),
                                 initial_curvature=rates)
    np.testing.assert_allclose(_diagonal(walls.stiffness), _diagonal(solid.stiffness), rtol=0.01)
    assert walls.stiffness[0, 5] == pytest.approx(solid.stiffness[0, 5], rel=0.01)     # tension untwists


def test_weight_loads_only_the_material_that_is_there():
    """The feet's material counts once."""
    section, laminates = _box(), {1: _cap(0.07), 2: _web(20e-3)}
    got = []
    for an in (_walls(section, laminates), _solid(section, laminates)):
        got.append(SectionLoad.gravity(an.mesh, (0.0, 3.0, -9.81)).resultant(an.mesh))
    np.testing.assert_allclose(got[0], got[1], rtol=0, atol=1e-3 * np.abs(got[1]).max())


def test_a_section_that_grows_freely_carries_no_stress():
    """One isotropic material warmed evenly, with webs hung from the caps' normals."""
    alu = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0,
                              hygrothermal=HygrothermalProperties(23e-6, 23e-6))
    laminates = {1: WallLaminate([make_ply(alu, 0.07, 0)], offset=0.035), 2: WallLaminate([make_ply(alu, 20e-3, 0)])}
    r = _walls(_box(0.25), laminates).hygrothermal(HygrothermalState(delta_temperature=50.0))
    np.testing.assert_allclose(r.free_strains, [50 * 23e-6, 0, 0, 0, 0, 0], atol=1e-10)


def test_tapered_sections_are_refused_by_name():
    mesh = WallMesh.from_thin_walled(_box(), {1: _cap(0.07), 2: _web(20e-3)}, junctions="faces")
    rates = {p: (0.0, 0.01) for p in _box().points}
    with pytest.raises(NotImplementedError, match="end at each other's faces"):
        mesh.taper_rates(rates)
    with pytest.raises(NotImplementedError, match="end at each other's faces"):
        SolidSectionAnalysis(mesh, taper_rates=np.full_like(mesh.nodes, 1e-3)).stiffness
    with pytest.raises(ValueError, match="junctions must be"):
        WallMesh.from_thin_walled(_box(), {1: _cap(0.07), 2: _web(20e-3)}, junctions="butt")


@pytest.mark.parametrize("t", [0.07, 0.12])
def test_straining_joints_of_thick_caps_with_ply_angles(t, monkeypatch):
    """Caps drawn by a face: a joint's law is about the caps' mid-planes, so it does not depend on
    how long the legs of its 2D section are, and it brings the shear stiffness nearer the solid's."""
    cap = WallLaminate([make_ply(CARBON, t / 4, a) for a in (0, 45, -45, 0)], offset=0.5 * t)
    section, laminates = _box(), {1: cap, 2: _web(20e-3)}
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=12))
    shear = [_diagonal(_walls(section, laminates, elements_along=2, corners=c).stiffness)[3] for c in ("rigid", "straining")]
    ref = _diagonal(solid.stiffness)[3]
    # with caps of 120 mm the joints carry nothing of it: the two are one, 2 % above
    assert max(abs(shear[0] - ref), abs(shear[1] - ref)) < 0.02 * ref
    assert abs(shear[1] - ref) < abs(shear[0] - ref) or (t == 0.12 and shear[1] == pytest.approx(shear[0], rel=2e-4))
    law = WallMesh.from_thin_walled(section, laminates, junctions="faces", corners="straining").joint_laws[2]
    monkeypatch.setattr("anisotropic_section_model.solid.wall_joints._LEG", 12.0)
    longer = WallMesh.from_thin_walled(section, laminates, junctions="faces", corners="straining").joint_laws[2]
    assert np.abs(longer.axial - law.axial).max() < 0.01
    assert np.abs(longer.compliance - law.compliance).max() < 0.03 * np.abs(law.compliance).max()
