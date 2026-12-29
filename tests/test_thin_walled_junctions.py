"""Walls that end at each other's faces in the thin-walled section (``junctions="faces"``, #228).

The mid-lines stay at the section points. Each wall counts only its own material, and the part
of a web inside the wall it stands on carries the web's shear flow with that wall's transverse
shear (``thin_walled.junctions``; R2 section 3.11). Checked against the 2D solid section, whose
webs stand on the caps' faces.
"""
import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.junctions import WallEnd, wall_ends
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _engine_section_derivative

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0)
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
A, H, YW = 0.7, 0.33, 0.3                      # half width, half height, webs' position [m]
WEBS = (7, 8)


def _box(lean=0.0):
    """Two caps over the full width (walls counter-clockwise, normals inward) and two webs."""
    points = {1: (-A, -H), 2: (-YW - lean, -H), 3: (YW - lean, -H), 4: (A, -H),
              5: (A, H), 6: (YW + lean, H), 7: (-YW + lean, H), 8: (-A, H)}
    pairs = [(1, 2, 1), (2, 3, 1), (3, 4, 1), (5, 6, 1), (6, 7, 1), (7, 8, 1), (2, 7, 2), (3, 6, 2)]
    return MidlineGeometry(points, [MidlineWall(i + 1, *p) for i, p in enumerate(pairs)])


def _cap(t):
    """A cap laid inside its reference line (the skin's side), as a cap on a skin is."""
    return WallLaminate([make_ply(CARBON, t, 0)], offset=0.5 * t)


def _web(t):
    return WallLaminate([make_ply(GLASS, t / 4, a) for a in (45, -45, -45, 45)])


def _sandwich():
    return WallLaminate([make_ply(GLASS, 2e-3, 45), make_ply(FOAM, 30e-3, 0), make_ply(GLASS, 2e-3, 45)])


def _diagonal(K):
    """Stiffnesses with the other section forces zero."""
    return 1.0 / np.diag(np.linalg.inv(K))


def _solid(section, laminates):
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=6, rows_per_ply=1))


def test_a_web_ends_at_the_face_of_the_cap_it_stands_on():
    t, lean = 0.07, 0.25
    section = _box(lean)
    ends = wall_ends(section, {1: _cap(t), 2: _web(4e-3)})
    sine = 2 * H / np.hypot(2 * H, 2 * lean)
    for wid in WEBS:
        for end in ends[wid]:
            assert end.clear == pytest.approx(t / sine, rel=1e-12)
            assert end.shear > 0.0
    for wid in range(1, 7):                                   # the caps carry on through the joints
        assert ends[wid][0].clear == ends[wid][1].clear == 0.0
        assert ends[wid][0].shear is None


@pytest.mark.parametrize("lean", [0.0, 0.25])
def test_the_mass_is_that_of_the_solid_section(lean):
    section, laminates = _box(lean), {1: _cap(0.07), 2: _web(20e-3)}
    solid = _solid(section, laminates).mass_properties
    faces = ThinWalledSectionAnalysis(section, laminates, junctions="faces").mass_properties
    points = ThinWalledSectionAnalysis(section, laminates).mass_properties
    for key in ("m", "I_yy", "I_zz"):
        assert faces[key] == pytest.approx(solid[key], rel=1e-4)
    assert points["m"] > 1.03 * solid["m"]                    # the webs' feet counted twice


@pytest.mark.parametrize("cap, web, tol", [(0.07, 4e-3, 0.01), (0.07, 20e-3, 0.01), (0.02, 4e-3, 0.01),
                                           (0.12, 20e-3, 0.025)])
def test_shear_and_torsion_under_thick_caps_follow_the_solid_section(cap, web, tol):
    section, laminates = _box(), {1: _cap(cap), 2: _web(web)}
    solid = _diagonal(_solid(section, laminates).stiffness)
    faces = _diagonal(ThinWalledSectionAnalysis(section, laminates, junctions="faces").stiffness)
    np.testing.assert_allclose(faces, solid, rtol=tol)


@pytest.mark.parametrize("lean", [0.08, 0.25])
def test_a_web_that_leans_follows_the_solid_section(lean):
    """Its shear flow enters the cap under its foot, not at the section point: carried there
    along its own line, a 20 mm web leaning 37 degrees under 70 mm caps was 6 % too soft."""
    section, laminates = _box(lean), {1: _cap(0.07), 2: _web(20e-3)}
    solid = _diagonal(_solid(section, laminates).stiffness)
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    np.testing.assert_allclose(_diagonal(an.stiffness), solid, rtol=0.02)
    # the cap has a node under each foot, so its own elements do not matter
    fine = ThinWalledSectionAnalysis(section, laminates, junctions="faces", n_sub=4)
    np.testing.assert_allclose(_diagonal(fine.stiffness), _diagonal(an.stiffness), rtol=2e-3)


def test_a_leaning_web_does_not_depend_on_where_the_cap_has_its_reference_line():
    """The same box drawn with the caps' reference lines on their outer faces and through their
    middles: the webs' section points move along the webs' lines, the material does not."""
    t, lean = 0.07, 0.25
    middle = WallLaminate([make_ply(CARBON, t, 0)])
    outer = ThinWalledSectionAnalysis(_box(lean), {1: _cap(t), 2: _web(20e-3)}, junctions="faces")
    shift = 0.5 * t * lean / H
    points = {1: (-A, -H + t / 2), 2: (-YW - lean + shift, -H + t / 2), 3: (YW - lean + shift, -H + t / 2),
              4: (A, -H + t / 2), 5: (A, H - t / 2), 6: (YW + lean - shift, H - t / 2),
              7: (-YW + lean - shift, H - t / 2), 8: (-A, H - t / 2)}
    inner = ThinWalledSectionAnalysis(MidlineGeometry(points, _box().walls), {1: middle, 2: _web(20e-3)},
                                      junctions="faces")
    np.testing.assert_allclose(_diagonal(inner.stiffness), _diagonal(outer.stiffness), rtol=2e-3)
    assert inner.mass_properties["m"] == pytest.approx(outer.mass_properties["m"], rel=1e-9)


@pytest.mark.parametrize("cap", [0.02, 0.07])
def test_the_benscoter_warping_of_caps_off_their_lines_is_the_solid_sections(cap):
    """A changing warping amplitude also bends the walls (D6 GB-011): without that a 70 mm cap inside
    its line had 0.60 of the solid section's warping stiffness and inertia."""
    section, laminates = _box(), {1: _cap(cap), 2: _web(20e-3)}
    solid = _solid(section, laminates)
    thin = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    K = thin.benscoter_stiffness
    assert K[7, 7] == pytest.approx(thin.warping_constant, rel=1e-9)
    assert K[7, 7] == pytest.approx(solid.benscoter_stiffness[7, 7], rel=0.01)
    assert thin.warping_inertia == pytest.approx(solid.warping_inertia, rel=0.03)


@pytest.mark.parametrize("laminates, lean, junctions, tol", [
    ({1: _cap(0.07), 2: _web(20e-3)}, 0.0, "points", 0.01), ({1: _cap(0.07), 2: _web(20e-3)}, 0.0, "faces", 0.05),
    ({1: _cap(0.07), 2: _web(20e-3)}, 0.25, "points", 0.02),
    ({1: WallLaminate([make_ply(CARBON, 0.03, 20)], offset=0.015), 2: _web(20e-3)}, 0.0, "points", 0.01)])
def test_the_warping_shear_of_caps_off_their_lines_is_the_solid_sections(laminates, lean, junctions, tol):
    """The warping changes along a wall and through it, so its deviation from the Saint-Venant warping twists
    the walls too (D6 GB-015): without that it was 10 to 25 % too soft here."""
    section = _box(lean)
    K = ThinWalledSectionAnalysis(section, laminates, junctions=junctions).benscoter_stiffness
    solid = _solid(section, laminates).benscoter_stiffness
    assert K[6, 6] == pytest.approx(solid[6, 6], rel=tol)
    d = 1.0 / np.sqrt(np.diag(solid)[:6] * solid[6, 6])
    np.testing.assert_allclose(K[:6, 6] * d, solid[:6, 6] * d, atol=tol)      # no work of the beam's stress on it


@pytest.mark.parametrize("hoop", ["restrained", "deformable"])
def test_the_warping_stiffness_does_not_depend_on_where_the_lines_are(hoop):
    """The same box drawn by its caps' outer faces and by its mid-lines (D6 GB-015: 28 % apart in ``[6, 6]``)."""
    (outer, a), (mid, b) = _capped_box(True), _capped_box(False)
    got, ref = ThinWalledSectionAnalysis(outer, a, junctions="faces", hoop=hoop), ThinWalledSectionAnalysis(mid, b, hoop=hoop)
    d = 1.0 / np.sqrt(np.diag(ref.benscoter_stiffness))
    np.testing.assert_allclose(d[:, None] * got.benscoter_stiffness * d, d[:, None] * ref.benscoter_stiffness * d,
                               rtol=0, atol=1e-9)


def _tube(b, n, angle=0.0, t=0.1, slit=False):
    """An ellipse of half axes 1 and ``b`` in ``n`` straight walls, closed or slit along its length."""
    a = 2.0 * np.pi * np.arange(n + 1) / n
    points = {i: (np.cos(v), b * np.sin(v)) for i, v in enumerate(a[:n + 1 if slit else n])}
    walls = [MidlineWall(i + 1, i, i + 1 if slit else (i + 1) % n, 1) for i in range(n)]
    return MidlineGeometry(points, walls), {1: WallLaminate([make_ply(GLASS, 0.6 * t, angle), make_ply(GLASS, 0.4 * t, 0)])}


@pytest.mark.parametrize("b, tol", [(0.95, 0.02), (0.8, 0.02), (0.5, 0.03)])
def test_the_warping_shear_of_a_curved_wall_in_straight_pieces(b, tol):
    """On a curve the warping through the wall changes less along it than on a straight wall, and on a round tube not at
    all. With the straight walls' twist the first tube would be 3.6 times too stiff."""
    section, laminates = _tube(b, 96)
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(section, laminates, elements_along=1, rows_per_ply=1))
    K = ThinWalledSectionAnalysis(section, laminates).benscoter_stiffness
    assert K[6, 6] == pytest.approx(solid.benscoter_stiffness[6, 6], rel=tol)


def test_a_round_tube_does_not_warp_and_a_slit_one_twists_as_a_strip():
    strip = 2.0 * np.pi * 4.0e9 * 0.1**3 / 12.0                         # the walls' twisting stiffness, once
    closed, slit = (ThinWalledSectionAnalysis(*_tube(1.0, 48, slit=s)) for s in (False, True))
    assert closed.benscoter_stiffness[6, 6] < 1e-4 * strip
    assert [1.0 - closed._curved_lag(g)[1] for g in closed._gauss_points] == pytest.approx([0.0] * len(closed._gauss_points), abs=5e-3)
    assert [1.0 - slit._curved_lag(g)[1] for g in slit._gauss_points] == pytest.approx([1.0] * len(slit._gauss_points), abs=1e-6)


def test_layup_derivatives_of_the_warping_shear_of_a_curved_wall():
    def rebuilt(step=0.0):
        return ThinWalledSectionAnalysis(*_tube(0.8, 24, angle=15.0 + step))

    h, param = 0.02, LayupParameter(1, 0, "angle")
    a, b, c, e = (rebuilt(k * h).benscoter_stiffness for k in (-2, -1, 1, 2))
    d = _engine_section_derivative(rebuilt(), param, benscoter=True).benscoter_stiffness
    scale = np.sqrt(np.diag(rebuilt().benscoter_stiffness))
    np.testing.assert_allclose(d / np.outer(scale, scale), (a - 8.0 * b + 8.0 * c - e) / (12.0 * h) / np.outer(scale, scale),
                               atol=1e-8)


@pytest.mark.parametrize("junctions", ["points", "faces", "tube"])
def test_the_gbt_section_has_the_benscoter_warping_shear(junctions):
    """With every amplitude held the twist is carried by the Saint-Venant torsion and the warping shear together."""
    section, laminates = _tube(0.8, 24) if junctions == "tube" else (_box(), {1: _cap(0.07), 2: _web(20e-3)})
    an = ThinWalledSectionAnalysis(section, laminates, junctions="points" if junctions == "tube" else junctions, hoop="restrained")
    K, B = CrossSectionModes(an).stiffness(0), an.benscoter_stiffness
    assert K[5, 5] == pytest.approx(B[5, 5] + B[6, 6], rel=1e-9)


@pytest.mark.parametrize("kind, h, size", [("angle", 1e-2, 0.01), ("thickness", 1e-5, 100.0)])
def test_layup_derivatives_of_the_benscoter_warping_of_caps_off_their_lines(kind, h, size):
    def rebuilt(step=0.0):
        angle, t = (10.0 + step, 0.02) if kind == "angle" else (10.0, 0.02 + step)
        cap = WallLaminate([make_ply(CARBON, t, angle)], offset=0.01)
        return ThinWalledSectionAnalysis(_box(), {1: cap, 2: _web(4e-3)})

    an = rebuilt()
    d = _engine_section_derivative(an, LayupParameter(1, 0, kind), benscoter=True)
    a, b, c, e = (rebuilt(k * h) for k in (-2, -1, 1, 2))

    def difference(get):
        return (get(a) - 8.0 * get(b) + 8.0 * get(c) - get(e)) / (12.0 * h)

    scale = np.sqrt(np.diag(an.benscoter_stiffness))
    scale = size * np.outer(scale, scale)
    np.testing.assert_allclose(d.benscoter_stiffness / scale, difference(lambda x: x.benscoter_stiffness) / scale,
                               atol=1e-6)
    np.testing.assert_allclose(d.warping_inertia, difference(lambda x: x.warping_inertia),
                               atol=1e-6 * size * an.warping_inertia)


def test_walls_that_run_to_the_section_points_are_too_soft_in_shear_under_thick_caps():
    section, laminates = _box(), {1: _cap(0.07), 2: _web(4e-3)}
    solid = _diagonal(_solid(section, laminates).stiffness)
    points = _diagonal(ThinWalledSectionAnalysis(section, laminates).stiffness)
    assert solid[4] / points[4] > 1.2 and solid[5] / points[5] > 1.15
    np.testing.assert_allclose(points[:3], solid[:3], rtol=2e-3)     # the caps' offset carries these


def test_a_web_on_a_sandwich_panel_slips_with_the_core():
    """A rigid foot would be 10 % too stiff: the core lets the foot slip."""
    section, laminates = _box(), {1: _sandwich(), 2: _web(4e-3)}
    solid = _diagonal(_solid(section, laminates).stiffness)
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    np.testing.assert_allclose(_diagonal(an.stiffness), solid, rtol=0.04)
    an_rigid = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    an_rigid._ends = {w: tuple(WallEnd(e.clear) for e in ends) for w, ends in an._ends.items()}
    an_rigid._build_dofs()
    assert solid[4] / _diagonal(an_rigid.stiffness)[4] < 0.92


def test_thin_walls_do_not_see_their_junctions():
    section = _box()
    for scale, least in ((1.0, 2e-3), (0.1, 2e-4)):
        laminates = {1: _cap(0.02 * scale), 2: _web(4e-3 * scale)}
        faces = _diagonal(ThinWalledSectionAnalysis(section, laminates, junctions="faces").stiffness)
        points = _diagonal(ThinWalledSectionAnalysis(section, laminates).stiffness)
        change = np.abs(faces / points - 1.0).max()
        assert change > least
        assert change < 0.06 * scale


def test_reference_lines_on_the_mid_planes_leave_a_box_as_it_is():
    points = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    section = MidlineGeometry(points, [MidlineWall(i + 1, i + 1, i % 4 + 2 if i < 3 else 1, 1) for i in range(4)])
    laminates = {1: _web(8e-3)}
    a = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    b = ThinWalledSectionAnalysis(section, laminates)
    np.testing.assert_allclose(a.stiffness, b.stiffness, rtol=1e-12, atol=1e-6)
    assert a.mass_properties == b.mass_properties


def test_walls_given_by_their_outer_faces_end_where_their_mid_planes_meet():
    """A box drawn by its outer faces: each wall loses half the other's thickness at a corner."""
    b, h, t = 0.4, 0.2, 0.02
    points = {1: (0.0, 0.0), 2: (b, 0.0), 3: (b, h), 4: (0.0, h)}
    section = MidlineGeometry(points, [MidlineWall(i + 1, i + 1, i + 2 if i < 3 else 1, 1) for i in range(4)])
    laminates = {1: WallLaminate([make_ply(GLASS, t, 0)], offset=0.5 * t)}       # the walls lie inside
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    for ends in an._ends.values():
        assert ends[0].clear == pytest.approx(0.5 * t) and ends[1].clear == pytest.approx(0.5 * t)
    area = b * h - (b - 2 * t) * (h - 2 * t)
    assert an.mass_properties["m"] == pytest.approx(1900.0 * area, rel=1e-12)
    # the same box drawn by its mid-lines
    mid = {1: (0.5 * t, 0.5 * t), 2: (b - 0.5 * t, 0.5 * t), 3: (b - 0.5 * t, h - 0.5 * t), 4: (0.5 * t, h - 0.5 * t)}
    ref = ThinWalledSectionAnalysis(MidlineGeometry(mid, section.walls), {1: WallLaminate([make_ply(GLASS, t, 0)])})
    np.testing.assert_allclose(_diagonal(an.stiffness), _diagonal(ref.stiffness), rtol=1e-9)


def _capped_box(faces):
    """A one-cell box of thick caps and thin webs. The webs are drawn on their mid-lines, the caps on their
    outer faces (``faces``) or on their mid-lines too: the same section."""
    t, b, h = 0.03, 0.5, 0.1
    z = h if faces else h - 0.5 * t
    points = {1: (-b, -z), 2: (b, -z), 3: (b, z), 4: (-b, z)}
    section = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, 2 - i % 2) for i in range(1, 5)])
    web = WallLaminate([make_ply(GLASS, 5e-3, a) for a in (45, -20)])
    return section, {1: WallLaminate([make_ply(CARBON, t, 10)], offset=0.5 * t if faces else 0.0), 2: web}


def test_a_corner_of_a_centred_wall_and_one_off_its_line():
    """Both walls hang from the point where their mid-planes meet (D6 TW-012)."""
    (outer, a), (mid, b) = _capped_box(True), _capped_box(False)
    got = ThinWalledSectionAnalysis(outer, a, junctions="faces")
    ref = ThinWalledSectionAnalysis(mid, b)
    d = 1.0 / np.sqrt(np.diag(ref.stiffness))
    np.testing.assert_allclose(d[:, None] * got.stiffness * d, d[:, None] * ref.stiffness * d, rtol=0, atol=1e-9)
    # the same beside a web a hair off its line
    a[2] = WallLaminate(a[2].plies, offset=1e-9)
    near = ThinWalledSectionAnalysis(outer, a, junctions="faces").stiffness
    np.testing.assert_allclose(_diagonal(near), _diagonal(got.stiffness), rtol=1e-6)


def test_more_elements_along_a_wall_change_nothing():
    section, laminates = _box(0.25), {1: _cap(0.07), 2: _web(20e-3)}
    one = ThinWalledSectionAnalysis(section, laminates, junctions="faces").stiffness
    three = ThinWalledSectionAnalysis(section, laminates, junctions="faces", n_sub=3).stiffness
    np.testing.assert_allclose(three, one, rtol=1e-9, atol=1e-9 * np.abs(one).max())


def test_the_shear_flow_adds_up_to_the_shear_forces():
    section, laminates = _box(0.25), {1: _cap(0.07), 2: _web(20e-3)}
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    terms = an.geometric_terms
    np.testing.assert_allclose(terms[4:6, 3:5], np.eye(2), atol=1e-9)
    np.testing.assert_allclose(terms[0, 0], 1.0, rtol=1e-12)


def test_stresses_are_recovered_on_a_walls_own_material():
    from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

    section, laminates = _box(), {1: _cap(0.07), 2: _web(4e-3)}
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    assert an.wall_span(7) == pytest.approx((0.07, 2 * H - 0.07))
    states = SaintVenantRecovery(an).along(7, [0, 0, 0, 0, 1e5, 0], n_points=5)
    assert states[0].position[1] == pytest.approx(-H + 0.07)
    # two webs carry nearly all the shear force over the height between the caps' mid-planes
    flow = np.array([s.resultants[2] for s in states])
    assert np.all(np.abs(flow) > 0.45 * 1e5 / (2 * H)) and np.all(np.abs(flow) < 0.55 * 1e5 / (2 * H - 0.07))
    with pytest.raises(ValueError, match="outside wall"):
        an.point_at(7, 0.01)


def test_what_is_not_built_yet_says_so():
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, section_derivative

    section, laminates = _box(), {1: _cap(0.07), 2: _web(4e-3)}
    with pytest.raises(NotImplementedError, match="deformable"):
        ThinWalledSectionAnalysis(section, laminates, hoop="free", junctions="faces")
    with pytest.raises(ValueError, match="junctions"):
        ThinWalledSectionAnalysis(section, laminates, junctions="mitre")
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    with pytest.raises(NotImplementedError, match="Benscoter"):
        section_derivative(an, LayupParameter(2, 0, "thickness"), benscoter=True)
    with pytest.raises(NotImplementedError, match="second-order"):
        section_derivative(an, LayupParameter(2, 0, "thickness"), geometric=True)
    curved = ThinWalledSectionAnalysis(section, laminates, junctions="faces", initial_curvature=(0.0, 0.0, 0.1))
    with pytest.raises(NotImplementedError, match="initial_curvature"):
        section_derivative(curved, LayupParameter(2, 0, "thickness"))
    with pytest.raises(NotImplementedError, match="taper"):
        section_derivative(an, LayupParameter(2, 0, "thickness"), taper=object())


@pytest.mark.parametrize("lean", [0.0, 0.15])
@pytest.mark.parametrize("laminate, ply, kind", [(1, 1, "thickness"), (1, 0, "thickness"), (1, 0, "angle"),
                                                 (2, 0, "thickness"), (2, 1, "angle")])
def test_layup_derivatives_match_rebuilt_sections(lean, laminate, ply, kind):
    """A ply changes the wall laws and moves the faces the walls end at (a cap ply the webs' ends,
    a web ply the width of its foot): the derivative carries both."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, _mass_integrals,
                                                                         _section_derivative)
    from anisotropic_section_model.thin_walled.stress_derivative import _with_ply

    cap = WallLaminate([make_ply(GLASS, 4e-3, 45), make_ply(CARBON, 0.05, 0), make_ply(GLASS, 4e-3, -45)],
                       offset=0.029)
    section, laminates = _box(lean), {1: cap, 2: _web(20e-3)}
    an = ThinWalledSectionAnalysis(section, laminates, junctions="faces")
    d = _section_derivative(an, LayupParameter(laminate, ply, kind), False, False)
    h = 1e-3 if kind == "angle" else 1e-7
    up, down = (ThinWalledSectionAnalysis(section, {**laminates, laminate: _with_ply(laminates[laminate], ply, kind, e)},
                                          junctions="faces") for e in (h, -h))
    rate = (up.stiffness - down.stiffness) / (2 * h)
    np.testing.assert_allclose(d.stiffness, rate, rtol=1e-5, atol=1e-6 * np.abs(rate).max())
    flexibility = (np.linalg.inv(up.stiffness) - np.linalg.inv(down.stiffness)) / (2 * h)
    np.testing.assert_allclose(d.flexibility, flexibility, rtol=1e-5, atol=1e-6 * np.abs(flexibility).max())
    mass = (_mass_integrals(up) - _mass_integrals(down)) / (2 * h)
    np.testing.assert_allclose([d.mass[k] for k in ("m", "my", "mz", "yy", "zz", "yz")], mass,
                               rtol=1e-6, atol=1e-8 * np.abs(mass).max())


def test_a_ply_that_moves_a_face_changes_more_than_the_wall_laws():
    """Thickening a cap shortens the webs that stand on it: with the ends held, the derivative of the
    flapwise shear stiffness to the cap's thickness misses more than half of what the cap does there."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _section_derivative

    section, laminates = _box(), {1: _cap(0.07), 2: _web(20e-3)}
    p = LayupParameter(1, 0, "thickness")
    faces = _section_derivative(ThinWalledSectionAnalysis(section, laminates, junctions="faces"), p, False, False)
    points = _section_derivative(ThinWalledSectionAnalysis(section, laminates), p, False, False)
    assert faces.stiffness[4, 4] > 2.0 * abs(points.stiffness[4, 4])


def _heated(lean, laminates=None):
    """The box with caps and webs that expand, its strength check and a uniform heating."""
    from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

    from anisotropic_section_model.ply_failure import material_strength
    from anisotropic_section_model.section_strength import SectionStrength

    if laminates is None:
        carbon = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0,
                                     hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
        glass = card_from_constants(40e9, 10e9, 4e9, 0.28, 4e9, 3.5e9, 1900.0,
                                    hygrothermal=HygrothermalProperties(7e-6, 25e-6))
        laminates = {1: WallLaminate([make_ply(glass, 4e-3, 45), make_ply(carbon, 0.05, 0),
                                      make_ply(glass, 4e-3, -45)], offset=0.029),
                     2: WallLaminate([make_ply(glass, 0.01, 45), make_ply(glass, 0.01, -45)])}
    load = HygrothermalState(delta_temperature=80.0)
    an = ThinWalledSectionAnalysis(_box(lean), laminates, junctions="faces")
    strength = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
    check = SectionStrength.from_thin_walled(an, strength, points_per_wall=4, points_per_ply=3, loads={"hot": load})
    return an, laminates, load, check


def _stepped(laminates, laminate, ply, kind, h):
    from anisotropic_section_model.thin_walled.stress_derivative import _with_ply

    return {**laminates, laminate: _with_ply(laminates[laminate], ply, kind, h)}


@pytest.mark.parametrize("laminate, ply, kind", [(1, 1, "thickness"), (1, 0, "angle"), (2, 0, "thickness"),
                                                 (2, 1, "angle")])
def test_thermal_load_derivatives_match_rebuilt_sections(laminate, ply, kind):
    from anisotropic_section_model.thin_walled.hygrothermal_derivative import hygrothermal_derivative
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    an, laminates, load, _ = _heated(0.15)
    d = hygrothermal_derivative(an, load, LayupParameter(laminate, ply, kind))
    h = 1e-3 if kind == "angle" else 1e-7
    up, down = (ThinWalledSectionAnalysis(an.section, _stepped(laminates, laminate, ply, kind, e),
                                          junctions="faces").hygrothermal(load) for e in (h, -h))
    for mine, name in ((d.free_strains, "free_strains"), (d.forces, "forces")):
        rate = (getattr(up, name) - getattr(down, name)) / (2 * h)
        np.testing.assert_allclose(mine, rate, rtol=1e-5, atol=1e-6 * np.abs(rate).max())


@pytest.mark.parametrize("laminate, ply, kind", [(1, 1, "thickness"), (2, 1, "angle")])
def test_ply_stress_derivatives_match_rebuilt_sections(laminate, ply, kind):
    """Under the section forces and under the heating. A sampling point keeps its fraction of its
    wall's own span, so the points at a web's ends move with the cap's face. The stresses in the
    walls' planes are compared closely; the interlaminar ones come from rates along the wall on
    the recovery's stencil, whose round-off in a rebuilt section needs a larger step."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    _, laminates, _, check = _heated(0.15)
    param = LayupParameter(laminate, ply, kind)
    d, d_hot = check.influence_derivative(param), check.load_influence_derivative(param)["hot"]
    steps = (1e-4, 1e-1) if kind == "angle" else (1e-6, 1e-5)
    for h, components, rtol in zip(steps, ([0, 1, 5], [2, 3, 4]), (1e-5, 2e-2)):
        up, down = (_heated(0.15, _stepped(laminates, laminate, ply, kind, e))[3] for e in (h, -h))
        rate = (up.influence - down.influence) / (2 * h)
        hot = (up.load_influence["hot"] - down.load_influence["hot"]) / (2 * h)
        for k in components:
            assert np.abs(d[:, k] - rate[:, k]).max() <= rtol * np.abs(rate[:, k]).max(), k
        assert np.abs(d_hot[:, components] - hot[:, components]).max() <= rtol * np.abs(hot).max()


@pytest.mark.parametrize("lean", [0.0, 0.15])
def test_a_curved_beam_with_no_curvature_is_the_straight_section(lean):
    """The ring model of ``initial_curvature`` ends its walls at the same faces, hangs them from
    the same joints and lets the same feet slip: at zero rates it is the straight section."""
    from anisotropic_section_model.solid.section_analysis import T_RATE
    from anisotropic_section_model.thin_walled.initial_curvature import _Model

    an = ThinWalledSectionAnalysis(_box(lean), {1: _cap(0.07), 2: _web(20e-3)}, junctions="faces")
    ring = np.linalg.inv(_Model(an, (0.0, 0.0, 0.0)).flexibility(T_RATE))
    np.testing.assert_allclose(ring, an.stiffness, rtol=0, atol=1e-11 * np.abs(an.stiffness).max())


@pytest.mark.parametrize("rates, points_off", [((0.0, 0.0, 1.0), 0.04), ((1.0, 0.0, 0.0), 0.1), ((0.0, 1.0, 0.0), 0.3)])
def test_a_curved_or_twisted_beam_follows_the_solid_section(rates, points_off):
    """What twist and curvature do to the stiffness, to first order in the rates, on the box with
    leaning webs under 70 mm caps: within 4 % of the 2D section's, where the walls run to the
    section points it is up to 39 % off."""
    section, laminates = _box(0.15), {1: _cap(0.07), 2: _web(20e-3)}
    mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=6, rows_per_ply=1)
    K0 = SolidSectionAnalysis(mesh).stiffness
    scale = np.sqrt(np.outer(np.diag(K0), np.diag(K0)))

    def first_order(make, k=1e-3):
        return (make(tuple(k * r for r in rates)) - make(tuple(-k * r for r in rates))) / (2 * k) / scale

    solid = first_order(lambda r: SolidSectionAnalysis(mesh, initial_curvature=r).stiffness)
    off = {}
    for junctions in ("faces", "points"):
        thin = first_order(lambda r, j=junctions: ThinWalledSectionAnalysis(section, laminates, junctions=j,
                                                                             initial_curvature=r).stiffness)
        off[junctions] = np.abs(thin - solid).max() / np.abs(solid).max()
    assert off["faces"] < 0.04
    assert off["points"] > points_off


def test_the_mass_of_a_curved_beam_is_the_solid_sections():
    """Per unit length of the reference axis, with the metric over each wall's own material."""
    section, laminates = _box(0.15), {1: _cap(0.07), 2: _web(20e-3)}
    mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=2, rows_per_ply=1)
    for rates in ((0.0, 0.3, 0.0), (-0.5, 0.0, 0.2)):
        thin = ThinWalledSectionAnalysis(section, laminates, junctions="faces", initial_curvature=rates).mass_properties
        solid = SolidSectionAnalysis(mesh, initial_curvature=rates).mass_properties
        for key in ("m", "I_yy", "I_zz"):
            assert thin[key] == pytest.approx(solid[key], rel=1e-4)
        for key in ("y_m", "z_m"):                # the shift of the mass centre with the metric
            assert thin[key] == pytest.approx(solid[key], rel=0.01, abs=1e-12)


@pytest.mark.parametrize("lean", [0.0, 0.15])
def test_the_section_under_the_gbt_modes_follows_the_solid_section(lean):
    """``hoop="restrained"``: the same ends, arms and slips as the deformable section."""
    section, laminates = _box(lean), {1: _cap(0.07), 2: _web(20e-3)}
    solid = _diagonal(_solid(section, laminates).stiffness)
    faces = _diagonal(ThinWalledSectionAnalysis(section, laminates, hoop="restrained", junctions="faces").stiffness)
    points = _diagonal(ThinWalledSectionAnalysis(section, laminates, hoop="restrained").stiffness)
    np.testing.assert_allclose(faces, solid, rtol=0.01)
    assert np.abs(points / solid - 1.0).max() > 0.1


def test_gbt_modes_keep_the_junctions_of_their_section():
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

    section, laminates = _box(0.15), {1: _cap(0.07), 2: _web(20e-3)}
    modes = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, junctions="faces", n_sub=2))
    assert modes.analysis.junctions == "faces" and modes.analysis.hoop == "restrained"
    plain = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, n_sub=2))
    assert modes.n_rigid == plain.n_rigid                     # the leaning feet add nodes, so modes
    # the rigid motions of the section strain no wall, hanging ends included
    B = modes._frame_matrices["B"]
    assert np.abs(modes._rigid.T @ B @ modes._rigid).max() < 1e-9 * np.abs(B).max()
    assert np.abs(modes._constraints @ modes._rigid).max() < 1e-9
    # every frame element lies on its wall's own material
    for wid, elements in modes._wall_elements.items():
        s0, s1 = modes.analysis.wall_span(wid)
        assert sum(modes._elements[i]["le"] for i in elements) == pytest.approx(s1 - s0, rel=1e-12)


@pytest.mark.parametrize("lean", [0.0, 0.15])
def test_the_slowest_end_effect_of_a_gbt_beam_follows_the_solid_section(lean):
    """The distortion that decays slowest along the beam, against the 2D section's own spectrum:
    within 6 % with the walls ending at the faces, over 12 % off with them run to the section points."""
    from anisotropic_section_model.solid import SectionSpectrum, gbt_decay_rates
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

    section, laminates = _box(lean), {1: _cap(0.07), 2: _web(20e-3)}
    spectrum = SectionSpectrum(_solid(section, laminates), n_modes=2)
    off = {}
    for junctions in ("faces", "points"):
        modes = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, junctions=junctions, n_sub=2))
        rates = gbt_decay_rates(modes.stiffness(6, 6), 6, scale=spectrum.length)
        off[junctions] = spectrum.compare(rates)[0][2]
    assert off["faces"] < 0.06
    assert off["points"] > 0.12


def _uneven_box():
    """A box without symmetry, one of its walls on its mid-line and the others off theirs."""
    points = {1: (-0.5, -0.1), 2: (0.5, -0.15), 3: (0.45, 0.12), 4: (-0.4, 0.1)}
    section = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, i) for i in range(1, 5)])
    walls = {i: (t, 0.0 if i == 2 else 0.5 * t) for i, t in enumerate((0.03, 0.01, 0.02, 0.006), 1)}
    return section, {i: WallLaminate([make_ply(CARBON, t, 10)], offset=o) for i, (t, o) in walls.items()}


@pytest.mark.parametrize("n_sub", [1, 3])
def test_gbt_keeps_both_rigid_shifts_of_a_box_without_symmetry(n_sub):
    """Lost, they came back as two modes without stiffness (D6 TW-012)."""
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

    modes = CrossSectionModes(ThinWalledSectionAnalysis(*_uneven_box(), junctions="faces", n_sub=n_sub))
    assert modes.n_rigid == 3
    assert modes._modes[0][0] > 0.01


def test_gbt_refuses_walls_that_do_not_meet():
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

    an = ThinWalledSectionAnalysis(*_uneven_box(), junctions="faces", hoop="restrained")
    an._ends = {w: tuple(e._replace(corner=e.corner and w != 2) for e in ends) for w, ends in an._ends.items()}
    an._build_dofs()
    with pytest.raises(ValueError, match="do not meet"):
        CrossSectionModes(an).n_rigid


def test_gbt_of_a_box_with_every_wall_on_its_line():
    """No wall hangs from an arm there: "faces" is "points", tapered too."""
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
    from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes

    def box(size, junctions, n_sub=1):
        points = {1: (-0.3 * size, -0.15), 2: (0.3 * size, -0.15), 3: (0.3 * size, 0.15), 4: (-0.3 * size, 0.15)}
        walls = WallLaminate([make_ply(GLASS, 2.5e-3, a) for a in (45, -45, -45, 45)])
        return ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]),
                                         {1: walls}, junctions=junctions, n_sub=n_sub)

    for n_sub in (1, 2):
        # a mode's sign is free
        faces, points = (np.abs(CrossSectionModes(box(1.0, j, n_sub)).stiffness(2)) for j in ("faces", "points"))
        np.testing.assert_allclose(faces, points, rtol=0, atol=1e-9 * points.max())
    faces, points = (np.abs(TaperedCrossSectionModes([CrossSectionModes(box(1.0 + 0.01 * k, j)) for k in range(-2, 3)], 0.1).stiffness(2))
                     for j in ("faces", "points"))
    np.testing.assert_allclose(faces, points, rtol=0, atol=1e-7 * points.max())


def test_what_gbt_does_not_build_yet_says_so():
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
    from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, _section_derivative,
                                                                         gbt_section_derivative)

    section, laminates = _box(), {1: _cap(0.07), 2: _web(20e-3)}
    modes = CrossSectionModes(ThinWalledSectionAnalysis(section, laminates, junctions="faces"))
    d = _section_derivative(modes.analysis, LayupParameter(2, 0, "thickness"), False, False)
    with pytest.raises(NotImplementedError, match="GBT"):
        gbt_section_derivative(modes, d, 2)


def test_the_contract_keeps_the_junctions_under_its_gbt_matrices():
    """A deformable section is solved again, rigid in its plane, for the GBT matrices: with the same joints."""
    from anisotropic_section_model.section_analysis import SectionAnalysis

    section, laminates = _box(), {1: _cap(0.07), 2: _web(20e-3)}
    K = {(hoop, j): SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(section, laminates, hoop=hoop, junctions=j),
                                                     gbt_modes=2).gbt_stiffness
         for hoop, j in (("deformable", "faces"), ("restrained", "faces"), ("deformable", "points"))}
    np.testing.assert_array_equal(K["deformable", "faces"], K["restrained", "faces"])
    assert np.abs(K["deformable", "faces"] / K["deformable", "points"] - 1.0)[0, 0] > 1e-3
