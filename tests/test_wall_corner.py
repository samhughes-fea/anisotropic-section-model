"""Corners whose angle changes as the walls strain (``solid.wall_corner``, R2 section 3.13), on
a sharp-cornered box and on one with curved corners."""

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState, create_default_library

from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.hygrothermal_rate import hygrothermal_gradient
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_loads import SectionLoads
from anisotropic_section_model.solid.wall_corner import WallPly, turn_map
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

T300 = create_default_library().get("T300/5208")
ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
BOX = [(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)]
RATES = (0.02, 0.03, 0.05)
P, T = 1e5, 4e-3
LAYUPS = {"20/-20": (20, -20, -20, 20), "45/-45": (45, -45, -45, 45), "one ply": (20, 20, 20, 20),
          "quasi-isotropic": (0, 45, -45, 90, 90, -45, 45, 0), "30/-10": (30, 30, -10, -10)}


def lam(angles, thickness=T, card=T300):
    return WallLaminate([make_ply(card, thickness / len(angles), a) for a in angles])


def loop(points, flipped=()):
    n = len(points)
    ends = [(i + 1, (i + 1) % n + 1) for i in range(n)]
    return MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(points)},
                           [MidlineWall(i + 1, *(e[::-1] if i in flipped else e), 1) for i, e in enumerate(ends)])


def sharp(steps=()):
    """The box, with points at the distances ``steps`` from each corner."""
    out = []
    for p, q in zip(np.array(BOX), np.roll(BOX, -1, axis=0)):
        t = (q - p) / np.linalg.norm(q - p)
        out += [p, *(p + s * t for s in steps), *(q - s * t for s in steps[::-1])]
    return out


def curved(r=0.03, n=12, flat=6):
    """The box with corners of radius ``r``, each in ``n`` straight steps."""
    arcs = []
    for i, (y, z) in enumerate(BOX):
        a = np.pi + 0.5 * np.pi * (i + np.arange(n + 1) / n)
        arcs.append(np.array([y - np.sign(y) * r, z - np.sign(z) * r]) + r * np.column_stack([np.cos(a), np.sin(a)]))
    out = []
    for arc, following in zip(arcs, arcs[1:] + arcs[:1]):
        out += [*arc, *(arc[-1] + (following[0] - arc[-1]) * k / flat for k in range(1, flat))]
    return out


def pressed(mesh, points, **kw):
    """The section's strains under a pressure inside the closed line ``points``."""
    a = np.array(points)
    d = np.roll(a, -1, axis=0) - a

    def inside(y, z):
        q = np.array([y, z]) - a
        u = np.clip((q * d).sum(axis=1) / (d * d).sum(axis=1), 0.0, 1.0)
        v = q - u[:, None] * d
        k = int(np.argmin((v * v).sum(axis=1)))
        return d[k, 0] * v[k, 1] - d[k, 1] * v[k, 0] > 1e-9

    an = SolidSectionAnalysis(mesh, **kw)
    return an, SectionLoads(an).response(SectionLoad.pressure(mesh, P, where=inside, **kw)).strain_offset


def test_uniform_strains_turn_a_corner_by_their_difference():
    """``a (eps_ss - eps_nn)`` for one ply pulled along the beam, wherever its reference line is;
    and the map of a wall seen from its other end."""
    C = WallMesh.from_thin_walled(loop(BOX), {1: lam((20,))})._wall_plies([0])[0].stiffness
    e = np.linalg.solve(C, np.eye(6)[0])
    for low in (-0.5 * T, 0.0):
        G = turn_map([WallPly(C, low, low + T)])
        assert G @ e[[0, 1, 5]] == pytest.approx([e[1] - e[2], 0.0], rel=1e-9, abs=1e-9 * abs(e[0]))
    mesh = WallMesh.from_thin_walled(loop(BOX), {1: lam(LAYUPS["30/-10"])})
    plies = mesh._wall_plies([0, 1, 2, 3])
    there, back = turn_map(plies), turn_map([p.reversed() for p in plies])
    # the turn changes sign with the path twice (its angle does too); shear strains once
    assert back == pytest.approx(there * [[1, 1, -1], [-1, -1, 1]], rel=1e-9)


@pytest.mark.parametrize("name", list(LAYUPS))
def test_curved_corners_under_pressure_are_the_solid_section(name):
    """Twist within 2 % of the 2D mesh (5 % where the plies' own twisting is not balanced, less
    in thinner walls), and the strain along the beam within 5e-7 of it."""
    points, laminates = curved(), {1: lam(LAYUPS[name])}
    _, got = pressed(WallMesh.from_thin_walled(loop(points), laminates, corners="straining"), points)
    _, rigid = pressed(WallMesh.from_thin_walled(loop(points), laminates), points)
    _, ref = pressed(SectionMesh.from_thin_walled(loop(points), laminates, elements_along=3), points)
    assert got[5] == pytest.approx(ref[5], rel=0.05 if name == "30/-10" else 0.02)
    assert abs(rigid[5] - ref[5]) > 0.05 * abs(ref[5])
    assert got[0] == pytest.approx(ref[0], abs=5e-7)


@pytest.mark.parametrize("name", list(LAYUPS))
def test_sharp_corners_under_pressure_are_the_solid_section(name):
    """Twist within 6 % of the 2D mesh, where rigid corners lose up to all of it."""
    laminates = {1: lam(LAYUPS[name])}
    _, got = pressed(WallMesh.from_thin_walled(loop(BOX), laminates, elements_along=2, corners="straining"), BOX)
    _, ref = pressed(SectionMesh.from_thin_walled(loop(sharp((3 * T, 8 * T))), laminates, elements_along=8), BOX)
    assert got[5] == pytest.approx(ref[5], rel=0.06)
    assert got[0] == pytest.approx(ref[0], abs=5e-6)


@pytest.mark.parametrize("caps, sides", [(((0, 45, -45, 0), T), 10e-3), (((20, -20, -20, 20), T), 10e-3),
                                         (((0, 45, -45, 0), 10e-3), T)])
def test_sharp_corners_of_walls_of_different_thickness(caps, sides):
    """The thin wall ends inside the thick one, so the corner is stiffer than the two walls drawn to the
    point where they meet: its compliance under a moment is negative (R2 section 3.13). The answer does
    not depend on the elements beside the corner."""
    laminates = {1: lam(*caps), 2: lam((45, -45, -45, 45), sides)}

    def box(points):
        n = len(points)
        return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                               [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1 + (4 * i // n) % 2) for i in range(n)])
    _, ref = pressed(SectionMesh.from_thin_walled(box(sharp((30e-3, 80e-3))), laminates, elements_along=6), BOX)
    for elements in (1, 2, 4):
        mesh = WallMesh.from_thin_walled(box(BOX), laminates, elements_along=elements, corners="straining")
        assert mesh.corner_laws[2].compliance[0, 0] < 0.0 or caps[1] > T
        _, got = pressed(mesh, BOX)
        assert got[5] == pytest.approx(ref[5], rel=0.10)
        assert got[0] == pytest.approx(ref[0], abs=3e-6)


def test_the_way_a_wall_is_drawn_does_not_matter():
    """Walls drawn against the path, with the mirrored stack that makes them the same walls."""
    angles = LAYUPS["20/-20"]
    out = []
    for flipped, layup in (((), angles), ((0, 1, 2, 3), tuple(-a for a in angles[::-1]))):
        mesh = WallMesh.from_thin_walled(loop(BOX, flipped), {1: lam(layup)}, elements_along=2, corners="straining")
        out.append(pressed(mesh, BOX)[1])
    assert np.abs(out[0] - out[1]).max() < 1e-3 * np.abs(out[0]).max()


def test_curved_and_twisted_box():
    laminates = {1: lam(LAYUPS["45/-45"])}
    _, got = pressed(WallMesh.from_thin_walled(loop(BOX), laminates, elements_along=2, corners="straining"), BOX,
                     initial_curvature=RATES)
    _, ref = pressed(SectionMesh.from_thin_walled(loop(sharp((3 * T, 8 * T))), laminates, elements_along=8), BOX,
                     initial_curvature=RATES)
    assert np.abs(got - ref).max() < 0.05 * np.abs(ref).max()


def test_stiffness_rigid_motions_and_mode_basis():
    """The corners hold no rigid motion; an aluminium box keeps its stiffness; a mode basis holds
    the section's own uniform states."""
    alu = {1: lam((0,), card=ALU)}
    a, b = (SolidSectionAnalysis(WallMesh.from_thin_walled(loop(BOX), alu, corners=c)) for c in ("rigid", "straining"))
    assert np.abs(a.stiffness - b.stiffness).max() < 1e-3 * np.abs(a.stiffness).max()
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(loop(BOX), {1: lam(LAYUPS["45/-45"])}, corners="straining"))
    mb = solid_mode_basis(an, "beam")
    n, K = mb.n, mb.stiffness
    fix, free = [0, 4, 5, 3], [1, 2, n + 4, n + 5] + [n + j for j in range(6, n)]
    Kfx = K[np.ix_(free, fix)]
    K4 = K[np.ix_(fix, fix)] - Kfx.T @ np.linalg.pinv(K[np.ix_(free, free)]) @ Kfx
    ref = np.asarray(an.classical_stiffness)
    assert np.abs(K4 - ref).max() < 1e-6 * np.abs(ref).max()
    assert np.sum(np.linalg.eigvalsh(K / np.abs(K).max()) < 1e-12) == 6
    # the points of the section stay those of its plies
    assert len(an.point_stresses(np.eye(6)[0])) == len(an._points) < len(an._energy_points)


def test_which_corners_get_a_law():
    """Joints in one line and points of three walls stay rigid."""
    points = {1: BOX[0], 2: (0.05, -0.1), 3: BOX[1], 4: BOX[2], 5: (0.0, 0.1), 6: BOX[3]}
    geo = MidlineGeometry(points, [MidlineWall(i, i, i % 6 + 1, 1) for i in range(1, 7)] + [MidlineWall(7, 2, 5, 1)])
    mesh = WallMesh.from_thin_walled(geo, {1: lam((0,), card=ALU)}, corners="straining")
    assert sorted(mesh.corner_laws) == [1, 3, 4, 6]
    with pytest.raises(ValueError, match="'rigid' or 'straining'"):
        WallMesh.from_thin_walled(geo, {1: lam((0,), card=ALU)}, corners="soft")


COLD = HygrothermalState(delta_temperature=-100.0)
HOT_ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0,
                              hygrothermal=HygrothermalProperties(23e-6, 23e-6))


@pytest.mark.parametrize("line, along", [(BOX, 2), (curved(n=4, flat=2), 1)], ids=["sharp", "curved"])
def test_an_aluminium_box_shrinks_as_one_body(line, along):
    """Free strains that are the same in every direction turn no corner: the corner's own turn
    cancels what the shrinking walls give it. (On a curved beam to about ``k t``: the thickening
    that shears a wall there is left out at the corner.)"""
    mesh = WallMesh.from_thin_walled(loop(line), {1: lam((0, 0), card=HOT_ALU)}, elements_along=along, corners="straining")
    r = SolidSectionAnalysis(mesh, initial_curvature=RATES).hygrothermal(COLD)
    assert r.free_strains == pytest.approx([-2.3e-3, 0, 0, 0, 0, 0], abs=2e-7)


@pytest.mark.parametrize("name", ["20/-20", "45/-45"])
def test_corners_of_a_cooled_box_spring_in(name):
    """Cooling closes the corners of a laminate that shrinks more through its thickness than in
    its plane: a pretwisted box untwists, within 3 % of the 2D mesh. Rigid sharp corners give
    none, and rigid curved ones only what the plies' own thickening does."""
    laminates, twist = {1: lam(LAYUPS[name])}, (0.0, 0.0, 0.05)
    for line, fine, along, rows, tol in ((BOX, sharp((3 * T, 8 * T)), 2, 12, 0.03), (curved(), curved(), 1, 3, 0.02)):
        def rate(mesh):
            return SolidSectionAnalysis(mesh, initial_curvature=twist).hygrothermal(COLD).free_strains[5]

        ref = rate(SectionMesh.from_thin_walled(loop(fine), laminates, elements_along=rows))
        walls = rate(WallMesh.from_thin_walled(loop(line), laminates, elements_along=along, corners="straining"))
        assert walls == pytest.approx(ref, rel=tol)
        rigid = rate(WallMesh.from_thin_walled(loop(line), laminates, elements_along=along))
        assert abs(rigid) < (1e-3 if line is BOX else 0.8) * abs(ref)


def test_end_zone_of_a_cooled_box():
    """The walls bow between corners that spring in, and flatten towards the box's free end: both
    displacements within 5 % of the 2D mesh's. (120 modes: with 40 the end's displacement still moves by a tenth.)"""
    laminates, out = {1: lam(LAYUPS["45/-45"])}, []
    for mesh, step in ((WallMesh.from_thin_walled(loop(BOX), laminates, elements_along=2, corners="straining"), 2),
                       (SectionMesh.from_thin_walled(loop(sharp((3 * T, 8 * T))), laminates, elements_along=4), 1)):
        zone = HygrothermalEndZone(SolidSectionAnalysis(mesh), COLD, n_modes=120)
        fields = (zone.response.warping, zone.decaying_displacement(0.0))
        out.append([np.abs(g.reshape(-1, 3)[::step]).max() for g in fields])
    assert out[0] == pytest.approx(out[1], rel=0.05)
    assert out[0][0] > 1e-4


def test_a_uniform_temperature_as_a_gradient_of_zero():
    """The free beam from the section's pencil (``hygrothermal_gradient``) is that of the 6 x 6."""
    mesh = WallMesh.from_thin_walled(loop(BOX), {1: lam(LAYUPS["45/-45"])}, elements_along=2, corners="straining")
    an = SolidSectionAnalysis(mesh)
    flat = hygrothermal_gradient(an, COLD, HygrothermalState(delta_temperature=0.0))
    assert flat.free_strains == pytest.approx(an.hygrothermal(COLD).free_strains, rel=1e-6, abs=1e-10)
    assert np.abs(flat.force_rate).max() < 1e-3
