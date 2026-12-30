"""Joints of three or more walls that change their angles as the walls strain (``solid.wall_joint_cell.
matched_law``, R2 section 3.17), on a box with a web, against a fine 2D mesh."""
import numpy as np
import pytest
from test_wall_corner import BOX, COLD, LAYUPS, P, T, lam, loop, pressed

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.material import GeneralSolidMaterial
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall

WEB = 0.05
POINTS = {1: (-0.2, -0.1), 2: (WEB, -0.1), 3: (0.2, -0.1), 4: (0.2, 0.1), 5: (WEB, 0.1), 6: (-0.2, 0.1)}
PAIRS = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5)]
LEFT = [POINTS[i] for i in (1, 2, 5, 6)]


def two_cells(steps=(), flipped=()):
    """The box with a web, with points at the distances ``steps`` from each joint."""
    points, walls = dict(POINTS), []
    for k, (a, b) in enumerate(PAIRS):
        p, q = np.array(POINTS[a]), np.array(POINTS[b])
        length = float(np.linalg.norm(q - p))
        ids = [a]
        for d in [*steps, *(length - x for x in steps[::-1])]:
            points[len(points) + 1] = tuple(p + d / length * (q - p))
            ids.append(len(points))
        ids.append(b)
        for i, j in zip(ids, ids[1:]):
            walls.append(MidlineWall(len(walls) + 1, *((j, i) if k in flipped else (i, j)), 1))
    return MidlineGeometry(points, walls)


def walls(laminates, corners="straining", geometry=None, **kw):
    return WallMesh.from_thin_walled(geometry or two_cells(), laminates, corners=corners, **{"elements_along": 2, **kw})


@pytest.mark.parametrize("name, far", [("20/-20", 0.04), ("45/-45", 0.04), ("one ply", 0.04), ("30/-10", 0.06)])
def test_a_web_that_bends_twists_the_section(name, far):
    """One bar in one of two cells bends the web, whose foot passes its moment on."""
    laminates = {1: lam(LAYUPS[name])}
    _, ref = pressed(SectionMesh.from_thin_walled(two_cells((3 * T, 8 * T)), laminates, elements_along=8), LEFT)
    for junctions in ("points", "faces"):
        _, got = pressed(walls(laminates, junctions=junctions), LEFT)
        assert got[5] == pytest.approx(ref[5], rel=far + 0.04 * (junctions == "faces"))
        assert got[0] == pytest.approx(ref[0], abs=2e-6)
    if name in ("20/-20", "45/-45"):
        _, rigid = pressed(walls(laminates, "rigid"), LEFT)
        assert abs(rigid[5]) < 0.7 * abs(ref[5])


@pytest.mark.parametrize("cap, web, far", [(((20, -20, -20, 20), T), 10e-3, 0.06), (((0, 45, -45, 0), T), 10e-3, 0.04),
                                           (((0, 45, -45, 0), 50e-3), 10e-3, 0.18)])
def test_a_web_of_another_thickness_than_its_caps(cap, web, far):
    """A 10 mm web between 4 mm and 50 mm caps, and 4 mm sides."""
    angles = (45, -45, -45, 45)
    laminates = {1: lam(*cap), 2: lam(angles), 3: lam(angles, web)}

    def cells(steps=()):
        g = two_cells(steps)
        n = len(g.walls) // len(PAIRS)
        return MidlineGeometry(g.points, [MidlineWall(w.wall_id, w.start, w.end, (1, 1, 2, 1, 1, 2, 3)[i // n])
                                          for i, w in enumerate(g.walls)])
    steps = (12e-3, 30e-3) if cap[1] == T else (60e-3,)
    _, ref = pressed(SectionMesh.from_thin_walled(cells(steps), laminates, elements_along=8), LEFT)
    for junctions in ("points", "faces"):
        _, got = pressed(walls(laminates, geometry=cells(), junctions=junctions), LEFT)
        assert got[5] == pytest.approx(ref[5], rel=far)
    _, rigid = pressed(walls(laminates, "rigid", geometry=cells()), LEFT)
    assert abs(rigid[5] / ref[5] - 1.0) > 0.25


def test_which_way_the_web_is_drawn_does_not_matter():
    """A web turned over with its laminate is the same web: angles change sign, plies order."""
    angles = (30, -20, 10, 0)
    a = SolidSectionAnalysis(walls({1: lam(angles)}, junctions="faces")).stiffness
    turned = MidlineGeometry(POINTS, [MidlineWall(w.wall_id, *((w.end, w.start) if k == 6 else (w.start, w.end)),
                                                  2 if k == 6 else 1) for k, w in enumerate(two_cells().walls)])
    b = SolidSectionAnalysis(walls({1: lam(angles), 2: lam([-x for x in angles[::-1]])}, geometry=turned,
                                   junctions="faces")).stiffness
    np.testing.assert_allclose(a, b, rtol=0, atol=1e-10 * np.abs(a).max())


def test_shear_stiffness_and_spring_in_of_a_box_with_a_web():
    """With +-45 degree walls a rigid joint is 15 % soft in shear, and a cooled, pretwisted box
    with rigid joints does not untwist."""
    laminates, twist = {1: lam(LAYUPS["45/-45"])}, (0.0, 0.0, 0.05)
    shear, turn = [], []
    for mesh in (SectionMesh.from_thin_walled(two_cells((3 * T, 8 * T)), laminates, elements_along=4), walls(laminates),
                 walls(laminates, "rigid")):
        shear.append(1.0 / np.diag(np.linalg.inv(SolidSectionAnalysis(mesh).stiffness)))
        turn.append(SolidSectionAnalysis(mesh, initial_curvature=twist).hygrothermal(COLD).free_strains[5])
    np.testing.assert_allclose(shear[1], shear[0], rtol=0.015)
    assert shear[2][4] < 0.88 * shear[0][4]
    assert turn[1] == pytest.approx(turn[0], rel=0.08)
    assert abs(turn[2]) < 0.01 * abs(turn[0])


def test_corners_of_two_walls_are_as_before():
    mesh = WallMesh.from_thin_walled(loop(BOX), {1: lam(LAYUPS["one ply"])}, corners="straining")
    assert not mesh.joint_laws and len(mesh.corner_laws) == 4
    law = walls({1: lam(LAYUPS["one ply"])}).joint_laws
    assert sorted(law) == [2, 5] and law[2].through is not None and P > 0


def test_joints_the_small_section_cannot_mesh_stay_rigid():
    """Four walls at a point: tied meshes would give a wrong law without a warning."""
    points = {1: (0.0, 0.0), 2: (0.2, 0.0), 3: (0.0, 0.2), 4: (-0.2, 0.0), 5: (0.0, -0.2)}
    cross = MidlineGeometry(points, [MidlineWall(i, 1, i + 1, 1) for i in range(1, 5)])
    with pytest.warns(UserWarning, match=r"points \[1\] keep their angles"):
        mesh = WallMesh.from_thin_walled(cross, {1: lam(LAYUPS["20/-20"])}, corners="straining")
    rigid = WallMesh.from_thin_walled(cross, {1: lam(LAYUPS["20/-20"])})
    assert not mesh.joint_laws
    np.testing.assert_array_equal(SolidSectionAnalysis(mesh).stiffness, SolidSectionAnalysis(rigid).stiffness)


@pytest.mark.parametrize("lean", [1e-5, 5e-3])
def test_a_web_that_leans_a_little_changes_little(lean):
    """Its foot then stands beside the section point, on a wall cut in two there: both parts end
    in one node, whose unknowns take their part in the joint's law from each."""
    def stiffness(d):
        section = MidlineGeometry({**POINTS, 2: (WEB - d, -0.1), 5: (WEB + d, 0.1)}, two_cells().walls)
        return np.diag(SolidSectionAnalysis(walls({1: lam(LAYUPS["45/-45"])}, geometry=section, junctions="faces")).stiffness)

    assert stiffness(lean) == pytest.approx(stiffness(0.0), rel=1e-6 + 2.0 * lean)


@pytest.mark.parametrize("junctions", ["points", "faces"])
def test_a_section_turned_half_round_stays_symmetric(junctions):
    """The box with a web is its own image when turned by 180 degrees about ``y``, though its two joints
    list their walls in another order: it does not bend or shear out of that symmetry."""
    laminates = {1: lam(LAYUPS["20/-20"]), 2: lam((45, -45, -45, 45), 10e-3)}
    g = two_cells()
    boxed = MidlineGeometry(g.points, [MidlineWall(w.wall_id, w.start, w.end, 2 if k == 6 else 1)
                                       for k, w in enumerate(g.walls)])
    _, psi = pressed(walls(laminates, geometry=boxed, junctions=junctions), LEFT)
    assert np.abs(psi[[1, 3]]).max() < 1e-4 * np.abs(psi).max()

@pytest.mark.parametrize("along", [1, 2])
def test_a_joints_law_keeps_its_digits(along):
    """A law is the difference of the compliances of two joints, up to a thousand times itself where the walls are long. Plies three
    times as stiff round every number otherwise, and must give a third of the compliance (D6 SM-051). They do to 6e-12; before it was
    2e-7 and 2e-8."""
    mesh = WallMesh.from_thin_walled(loop(BOX), {1: lam(LAYUPS["20/-20"])}, elements_along=along, corners="straining")
    stiffer = mesh._with(materials={k: GeneralSolidMaterial(3.0 * m.stiffness()) for k, m in mesh.materials.items()})
    for point, law in mesh.corner_laws.items():
        other = stiffer.corner_laws[point]
        for name, times in (("compliance", 3.0), ("flow", 3.0), ("shear_slips", 3.0), ("axial", 1.0)):
            a, b = getattr(law, name), times * getattr(other, name)
            assert b == pytest.approx(a, abs=1e-9 * np.abs(a).max()), name
