"""Sandwich webs whose face laminate is on one side of the core only, on shear-deformable walls
(D6 SM-040, R2 section 6): the warning, and the number it gives."""
import re
import warnings

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.compare import named_stiffness
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

GLASS = card_from_constants(38.6e9, 8.27e9, 4.14e9, 0.26, 4.14e9, 3.063e9, 1800.0)
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
#: a box of 1 m by 0.5 m with a web, the last wall
POINTS = [(-0.5, -0.25), (0.125, -0.25), (0.5, -0.25), (0.5, 0.25), (0.125, 0.25), (-0.5, 0.25)]
WALLS = [(0, 1, 1), (1, 2, 1), (2, 3, 3), (3, 4, 1), (4, 5, 1), (5, 0, 3), (1, 4, 2)]


def glass(thickness, angles=(45, -45)):
    return [make_ply(GLASS, thickness / len(angles), a) for a in angles]


def laminates(one, other, core=20e-3):
    web = WallLaminate([*glass(one), make_ply(FOAM, core, 0), *(glass(other, (-45, 45)) if other else [])])
    return {1: WallLaminate(glass(9e-3, (45, 0, -45, -45, 0, 45))), 2: web, 3: WallLaminate(glass(1e-3, (45, -45, -45, 45)))}


def box(near=()):
    at, walls = {i + 1: p for i, p in enumerate(POINTS)}, []
    for a, b, laminate in WALLS:
        p, q = np.array(POINTS[a]), np.array(POINTS[b])
        length, ids = float(np.linalg.norm(q - p)), [a + 1]
        for d in (*near, *(length - x for x in near[::-1])):
            at[len(at) + 1] = tuple(p + d / length * (q - p))
            ids.append(len(at))
        walls += [MidlineWall(len(walls) + k + 1, i, j, laminate) for k, (i, j) in enumerate(zip(ids, [*ids[1:], b + 1]))]
    return MidlineGeometry(at, walls)


def named(lam, geometry=None, **kw):
    """The walls the warning names, with their numbers, and the mesh."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mesh = WallMesh.from_thin_walled(geometry or box(), lam, **{"elements_along": 2, **kw})
    said = [str(w.message) for w in caught if "SM-040" in str(w.message)]
    return {int(w): int(part) for m in said for w, part in re.findall(r"(\d+) \(about (\d+) %\)", m)}, mesh


def along_the_web(mesh):
    return named_stiffness(SolidSectionAnalysis(mesh))["GA_flap"]


@pytest.mark.parametrize("one, other, core", [(4e-3, 0.0, 20e-3), (3e-3, 1e-3, 20e-3), (4e-3, 0.0, 40e-3)],
                         ids=["one side", "3 and 1 mm", "thick core"])
def test_the_warning_says_how_much_shear_stiffness_the_web_loses(one, other, core):
    """[numerics] The box is as soft as one whose web has its faces split evenly and thinner by the part named. Reference: that box on
    the same walls, where the fault is absent. Tolerance 1 % of the box's stiffness: the number is a whole per cent, and faces at 45
    degrees also carry a little of the bending."""
    parts, mesh = named(laminates(one, other, core), elements_along=8)
    assert list(parts) == [7]
    half = 0.5 * (one + other)
    whole, thinner = (along_the_web(named(laminates(half * k, half * k, core), elements_along=8)[1]) for k in (1.0, 1.0 - parts[7] / 100.0))
    assert along_the_web(mesh) / whole == pytest.approx(thinner / whole, abs=0.01)


def test_the_loss_is_the_walls_and_not_the_sections():
    """[numerics] Against the 2D mesh of the same box: a fifth to a third too soft with the face on one side, within 1 % if split evenly."""
    kw = {"elements_along": 6}
    near = box((0.03, 0.07))
    for (one, other), low, high in (((4e-3, 0.0), -0.40, -0.20), ((2e-3, 2e-3), -0.01, 0.01)):
        lam = laminates(one, other)
        gap = along_the_web(named(lam, elements_along=8, junctions="faces")[1]) / along_the_web(SectionMesh.from_thin_walled(near, lam, **kw)) - 1.0
        assert low < gap < high


@pytest.mark.parametrize("offset, junctions, part", [(8e-3, "points", 0), (-8e-3, "points", 80), (-8e-3, "faces", 80)])
def test_the_number_is_taken_about_the_line_the_web_is_joined_at(offset, junctions, part):
    """[numerics] A web drawn off its mid-plane, against the 2D mesh of the same section. In this box a web that loses 55 % makes the box
    32 to 50 % too soft, one that loses nothing less than 3 %."""
    lam = laminates(4e-3, 0.0)
    lam[2] = WallLaminate(list(lam[2].lcm_plies), offset=offset)
    parts, mesh = named(lam, elements_along=6, junctions=junctions)
    gap = along_the_web(mesh) / along_the_web(SectionMesh.from_thin_walled(box((0.03, 0.07)), lam, elements_along=6)) - 1.0
    assert parts.get(7, 0) == pytest.approx(part, abs=1)
    assert gap < -0.3 if part else abs(gap) < 0.03


def test_solid_walls_drawn_at_their_faces():
    """[code to code] Against the Kirchhoff walls: 10 mm of aluminium joined at its faces loses 9 % in the walls named, which carry all of the
    shear (1 %, the number's rounding and the mesh's error), and nothing with `junctions="faces"`, where the walls meet at their mid-planes; there the two engines are 2 % apart, the order of thickness over width."""
    metal = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
    points = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    loop = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, 1) for i in points])
    lam = {1: WallLaminate([make_ply(metal, 5e-3, 0)] * 2, offset=5e-3)}
    thin = named_stiffness(ThinWalledSectionAnalysis(loop, lam))["GA_flap"]
    parts, mesh = named(lam, loop, elements_along=16)
    assert parts == {2: 9, 4: 9} and along_the_web(mesh) / thin == pytest.approx(0.91, abs=0.01)
    parts, mesh = named(lam, loop, elements_along=4, junctions="faces")
    assert not parts and along_the_web(mesh) / thin == pytest.approx(1.0, abs=0.03)


@pytest.mark.parametrize("offset", [None, -8e-3], ids=["mid-plane", "off its mid-plane"])
def test_straining_corners_do_not_have_the_fault(offset):
    """[numerics] The joints pass the twisting moment on, so no wall is named and the box is as stiff as its 2D mesh. Tolerance 3 %, as for
    a web that loses nothing with rigid corners."""
    lam = laminates(4e-3, 0.0)
    if offset is not None:
        lam[2] = WallLaminate(list(lam[2].lcm_plies), offset=offset)
    parts, mesh = named(lam, corners="straining")
    assert not parts
    assert along_the_web(mesh) == pytest.approx(along_the_web(SectionMesh.from_thin_walled(box((0.03, 0.07)), lam, elements_along=6)), rel=0.03)


def test_only_such_webs_are_named():
    assert list(named(laminates(4e-3, 0.0))[0]) == [7]
    assert not named(laminates(2e-3, 2e-3))[0]
    assert not named({k: WallLaminate(glass(9e-3)) for k in (1, 2, 3)})[0]


def test_a_web_drawn_in_pieces_is_one_web():
    lam = laminates(4e-3, 0.0)
    whole, pieces = named(lam)[0], named(lam, box((0.1, 0.2)))[0]
    assert set(pieces.values()) == set(whole.values()) and len(pieces) == 5
