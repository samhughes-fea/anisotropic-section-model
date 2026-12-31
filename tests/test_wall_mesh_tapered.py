"""Shear-deformable walls whose section changes along the beam (``solid.WallMesh``, R2 section
3.15), against the 2D mesh of the same tapered section."""

import numpy as np
import pytest
from laminate_constitutive_model import create_default_library

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid import wall_joints
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

T300 = create_default_library().get("T300/5208")
ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
T = 4e-3
BOX = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
#: a box with a web: two T-junctions, where three walls meet
CELLS = {**BOX, 5: (0.05, -0.1), 6: (0.05, 0.1)}
WALLS = {4: [(1, 2), (2, 3), (3, 4), (4, 1)], 6: [(1, 5), (5, 2), (2, 3), (3, 6), (6, 4), (4, 1), (5, 6)]}
#: dy/dx, dz/dx of the section points
STRETCH = {i: (-0.0125 * p[0], 0.0) for i, p in CELLS.items()}
TWISTING = {1: (0.0, 0.0), 2: (0.0, 0.0), 3: (0.0, 0.005), 4: (0.0, -0.005), 5: (0.0, 0.0), 6: (0.0, 0.00125)}
MOVING = {1: (0.0075, 0.0025), 2: (-0.01, 0.003), 3: (-0.00875, -0.005), 4: (0.005, -0.00375),
          5: (-0.0034375, 0.0028125), 6: (-0.00359375, -0.00453125)}


def lam(card, *angles, grow=0.0):
    return WallLaminate([make_ply(card, T * (1.0 + grow) / len(angles), a) for a in angles])


def split(points, pairs):
    """Extra points near every wall end, so that a 2D mesh resolves its corners."""
    points, out = dict(points), []
    for a, b in pairs:
        p, q = np.array(points[a]), np.array(points[b])
        near = 3.0 * T / 0.2
        ids = [a]
        for u in (near, 0.2, 0.8, 1.0 - near):
            points[len(points) + 1] = tuple(p + u * (q - p))
            ids.append(len(points))
        out += list(zip(ids, ids[1:] + [b]))
    return points, out


def section(points, rates, laminate, kind, x=0.0):
    """The mesh at ``x`` along the beam."""
    at, pairs = {i: (p[0] + x * rates[i][0], p[1] + x * rates[i][1]) for i, p in points.items()}, WALLS[len(points)]
    if kind == "solid":
        at, pairs = split(at, pairs)
    geo = MidlineGeometry(at, [MidlineWall(i + 1, a, b, 1) for i, (a, b) in enumerate(pairs)])
    laminates = {1: laminate(x)}
    if kind == "solid":
        return SectionMesh.from_thin_walled(geo, laminates, elements_along=6)
    return WallMesh.from_thin_walled(geo, laminates, elements_along=2, corners=kind)


def change(points, rates, laminate, kind, scale=None):
    """The part of the 6 x 6 that is odd in the taper, over the prismatic section's diagonal, with
    the plies turning with their walls."""
    mesh, d, h = section(points, rates, laminate, kind), 1e-6, 1e-4
    V = (section(points, rates, laminate, kind, d).nodes - section(points, rates, laminate, kind, -d).nodes) / (2 * d)
    ahead, behind = (section(points, rates, laminate, kind, s * h) for s in (1.0, -1.0))
    C_x = np.array([(ahead.element_stiffness(e) - behind.element_stiffness(e)) / (2 * h)
                    for e in range(len(mesh.elements))])
    if scale is None:
        k = np.diag(SolidSectionAnalysis(mesh).stiffness)
        scale = np.sqrt(np.outer(k, k))
    one, two = (SolidSectionAnalysis(mesh, taper_rates=s * V, stiffness_rates=s * C_x).stiffness for s in (1.0, -1.0))
    return 0.5 * (one - two) / scale, scale


@pytest.mark.parametrize("name, points, rates, card, angles, tol", [
    ("alu moving", BOX, MOVING, ALU, (0,), 0.02),
    ("coupled stretch", BOX, STRETCH, T300, (20, -20, -20, 20), 0.02),
    ("coupled moving", BOX, MOVING, T300, (20, -20, -20, 20), 0.02),
    ("coupled twisting", BOX, TWISTING, T300, (45, -45, -45, 45), 0.06),
    ("two cells", CELLS, MOVING, T300, (20, -20, -20, 20), 0.05),
])
def test_what_a_taper_does_to_the_stiffness(name, points, rates, card, angles, tol):
    def laminate(x):
        return lam(card, *angles)

    ref, scale = change(points, rates, laminate, "solid")
    dK, _ = change(points, rates, laminate, "straining", scale)
    assert np.abs(ref).max() > 1e-3
    assert np.abs(dK - ref).max() < tol * np.abs(ref).max()


def test_walls_that_thicken_together_change_next_to_nothing():
    """The same relative thickening in every wall scales the section's stiffness and leaves its
    odd terms in the taper below 1e-4 of it, on both meshes."""
    def laminate(x):
        return lam(T300, 20, -20, -20, 20, grow=0.2 * x)

    still = {i: (0.0, 0.0) for i in BOX}
    ref, scale = change(BOX, still, laminate, "solid")
    # a wall mesh's normals take the thickening: ``taper_rates`` with ``thickness_rates``
    mesh = section(BOX, still, laminate, "straining")
    V = mesh.taper_rates(still, {1: 0.2})
    assert np.abs(V[0::2]).max() == 0.0 and V[1::2] == pytest.approx(0.2 * mesh.nodes[1::2])
    one, two = (SolidSectionAnalysis(mesh, taper_rates=s * V).stiffness for s in (1.0, -1.0))
    assert max(np.abs(ref).max(), np.abs(0.5 * (one - two) / scale).max()) < 1e-4


def test_point_rates_are_the_moving_meshs():
    mesh, d = section(CELLS, MOVING, lambda x: lam(ALU, 0), "straining"), 1e-6
    moved = [section(CELLS, MOVING, lambda x: lam(ALU, 0), "straining", s * d).nodes for s in (1.0, -1.0)]
    assert mesh.taper_rates(MOVING) == pytest.approx((moved[0] - moved[1]) / (2 * d), abs=1e-7)
    with pytest.raises(ValueError, match="no rate given for section points"):
        mesh.taper_rates({1: (0.0, 0.0)})


def test_an_element_of_the_given_mesh_has_the_rows_of_its_own_wall_only():
    """What a taper needs of the other walls at a joint is added to the analysis's mesh, not to the one given."""
    mesh = section(BOX, MOVING, lambda x: lam(T300, 20.0, -20.0), "rigid")
    assert not mesh.own and {conn.size for conn in mesh.elements} == {2 * (4 + 1)}
    tapered = SolidSectionAnalysis(mesh, taper_rates=mesh.taper_rates(MOVING)).mesh
    assert not mesh.own and set(tapered.own) == {10} and max(conn.size for conn in tapered.elements) > 10
    assert SolidSectionAnalysis(mesh).mesh is mesh


def test_the_stiffness_that_holds_a_corner_drops_out(monkeypatch):
    """The corner's law is held by a stiffness: a tenfold one gives the same tapered section."""
    def laminate(x):
        return lam(T300, 45, -45, -45, 45)

    steep = {i: tuple(4.0 * np.array(r)) for i, r in MOVING.items()}
    base, scale = change(BOX, steep, laminate, "straining")
    monkeypatch.setattr(wall_joints, "_HOLD_TURN", 10.0 * wall_joints._HOLD_TURN)
    assert change(BOX, steep, laminate, "straining", scale)[0] == pytest.approx(base, abs=1e-2 * np.abs(base).max())


def tapered(points, rates, kind, s, card=T300, angles=(20, -20, -20, 20)):
    """The section on a beam tapered by ``s`` times ``rates``, its plies turning with the walls."""
    mesh, V = still_and_rates(points, rates, kind, card, angles)
    return SolidSectionAnalysis(mesh, taper_rates=s * V, wall_rates=mesh.wall_rates(s * V))


def still_and_rates(points, rates, kind, card, angles, h=1e-4):
    still, ahead, behind = (section(points, rates, lambda x: lam(card, *angles), kind, x) for x in (0.0, h, -h))
    return still, (ahead.nodes - behind.nodes) / (2 * h)


def odd(response):
    """The part of ``response(s)`` that changes sign with the taper."""
    return (response(1.0) - response(-1.0)) / 2.0


def test_the_laminates_that_turn_with_their_walls():
    """``wall_rates`` gives the same tapered section as the rate of each element's stiffness, taken
    from the moved meshes."""
    turning = {i: (-0.02 * p[1], 0.02 * p[0]) for i, p in BOX.items()}
    mesh, V = still_and_rates(BOX, turning, "straining", T300, (20, -20, -20, 20))
    # one turn of 0.02 rad/m for every wall
    assert mesh.wall_rates(V) == pytest.approx(np.degrees(0.02), rel=1e-6)
    h = 1e-4
    ahead, behind = (section(BOX, turning, lambda x: lam(T300, 20, -20, -20, 20), "straining", s * h) for s in (1, -1))
    C_x = np.array([(ahead.element_stiffness(e) - behind.element_stiffness(e)) / (2 * h) for e in range(len(mesh.elements))])
    ref = SolidSectionAnalysis(mesh, taper_rates=V, stiffness_rates=C_x).stiffness
    got = SolidSectionAnalysis(mesh, taper_rates=V, wall_rates=mesh.wall_rates(V)).stiffness
    d = np.sqrt(np.diag(ref))
    assert got / np.outer(d, d) == pytest.approx(ref / np.outer(d, d), abs=1e-6)
    with pytest.raises(ValueError, match="wall_rates"):
        SolidSectionAnalysis(mesh, taper_rates=V, wall_rates=[1.0])


def test_cooling_a_tapered_box():
    """What the taper does to the free strains of a cooled box whose points all move, against the
    2D mesh (D6 SM-039). A finer mesh moves the reference by 0.001."""
    from laminate_constitutive_model import HygrothermalState
    cold = HygrothermalState(delta_temperature=-100.0)
    wall, solid = (1e6 * odd(lambda s: tapered(BOX, MOVING, k, s).hygrothermal(cold).free_strains)
                   for k in ("straining", "solid"))
    # the two curvatures [1e-6/m], of 2.5 and 4.9: 1 % of the larger
    assert wall[3:5] == pytest.approx(solid[3:5], abs=0.05)
    assert np.abs(wall[:3]).max() < 0.02 and np.abs(solid[:3]).max() < 0.02


#: a box whose upper wall slides sideways along the beam, so that its corners' angles change
SLIDING = {1: (0.0, 0.0), 2: (0.0, 0.0), 3: (0.005, 0.0), 4: (0.005, 0.0)}


def test_cooling_a_box_whose_corners_change_their_angles():
    """The twist rate that a taper gives a cooled box, against the 2D mesh: 30 % too small when the corners' laws did not
    change along the beam (D6 SM-039). The tolerance is that of the straining corners themselves (R2 section 6)."""
    from laminate_constitutive_model import HygrothermalState
    cold = HygrothermalState(delta_temperature=-100.0)
    wall, solid = (tapered(BOX, SLIDING, k, 1.0).hygrothermal(cold).free_strains[5] for k in ("straining", "solid"))
    assert wall == pytest.approx(solid, rel=0.03)


def test_free_strains_a_tapered_box_can_follow_make_no_stress(monkeypatch):
    """Equations: free strains that are those of a beam strained along its axis leave the tapered box free of stress and
    give that strain back, corners and joints and all (D6 SM-039: a false twist rate of 5e-6 beside a strain of 170e-6)."""
    from laminate_constitutive_model import HygrothermalState

    from anisotropic_section_model.solid import hygrothermal
    axial = 170e-6

    def held(an, eps0, grows=None):
        eps = np.array([p.Z[:, 0] * axial for p in an._points])
        return eps, np.array([p.C @ e for p, e in zip(an._points, eps)])

    monkeypatch.setattr(hygrothermal, "_held", held)
    monkeypatch.setattr(hygrothermal, "_corners_free", lambda an, eps0, grows=None: [
        (p, p.Z[:, 0] * axial) for p in an._energy_points[len(an._points):]])
    got = tapered(BOX, SLIDING, "straining", 1.0).hygrothermal(HygrothermalState(delta_temperature=-100.0)).free_strains
    # differences along the beam leave about 1e-5 of it in the twist rate
    assert got == pytest.approx([axial, 0, 0, 0, 0, 0], abs=1e-4 * axial)


def test_pressure_in_a_tapered_box():
    """What the taper does to the strains of a box under pressure on its inner faces."""
    from anisotropic_section_model.solid import SectionLoad, SectionLoads

    def strains(kind, s):
        an = tapered(BOX, MOVING, kind, s)
        load = SectionLoad.pressure(an.mesh, 1e5, where=lambda y, z: abs(y) < 0.1999 and abs(z) < 0.0999,
                                    taper_rates=an.taper_rates)
        return SectionLoads(an).response(load).strain_offset
    wall, solid = (odd(lambda s: strains(k, s)) for k in ("straining", "solid"))
    big = np.abs(solid).max()
    assert wall / big == pytest.approx(solid / big, abs=0.07)


def test_pressure_in_a_box_whose_stations_turn():
    """Stations that turn along a straight beam are a twisted beam: the same change of twist under
    pressure, to first order in the turn."""
    from anisotropic_section_model.solid import SectionLoad, SectionLoads
    k, inner = 0.002, lambda y, z: abs(y) < 0.1999 and abs(z) < 0.0999
    mesh = section(BOX, STRETCH, lambda x: lam(T300, 0), "rigid")
    # frame B's twist is about Z = -x
    V = -k * np.column_stack([-mesh.nodes[:, 1], mesh.nodes[:, 0]])
    twisted = SectionLoads(SolidSectionAnalysis(mesh, initial_curvature=(0, 0, k))).response(
        SectionLoad.pressure(mesh, 1e5, where=inner, initial_curvature=(0, 0, k))).strain_offset
    turned = SectionLoads(SolidSectionAnalysis(mesh, taper_rates=V, wall_rates=mesh.wall_rates(V))).response(
        SectionLoad.pressure(mesh, 1e5, where=inner, taper_rates=V)).strain_offset
    assert abs(twisted[5]) > 1e-3
    assert turned[5] == pytest.approx(twisted[5], rel=1e-3)


def test_decaying_modes_of_a_tapered_box():
    """The slowest decay rate and what the taper does to it, against the 2D mesh."""
    from anisotropic_section_model.solid import SectionSpectrum
    wall, solid = (SectionSpectrum(tapered(BOX, STRETCH, k, 1.0), n_modes=2).modes[0] for k in ("straining", "solid"))
    assert wall.lam == pytest.approx(solid.lam, rel=0.03)
    assert wall.lam_rate == pytest.approx(solid.lam_rate, rel=0.05)


def test_thermal_end_zone_of_a_tapered_box():
    """The decaying modes a cooled free end needs, on the tapered station's own operators. Several of
    this box's modes lie close to each other and mix with the taper."""
    from laminate_constitutive_model import HygrothermalState

    from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
    cold = HygrothermalState(delta_temperature=-100.0)
    wall, solid = (HygrothermalEndZone(tapered(BOX, MOVING, k, 1.0), cold) for k in ("straining", "solid"))
    assert np.abs(np.array(wall.lams) - np.array(solid.lams)).max() < 0.01 * np.abs(solid.lams).max()
    assert wall.decay_length == pytest.approx(solid.decay_length, rel=0.01)


def test_a_spectral_basis_of_tapered_walls_is_refused_by_name():
    mesh = section(BOX, STRETCH, lambda x: lam(ALU, 0), "rigid")
    an = SolidSectionAnalysis(mesh, taper_rates=0.01 * mesh.nodes)
    with pytest.raises(NotImplementedError, match="mode basis with decaying modes on a tapered section"):
        solid_mode_basis(an, "spectral", 2)
