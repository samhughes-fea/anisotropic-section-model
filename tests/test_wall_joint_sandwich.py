"""Corners and joints of sandwich walls that change their angles (R2 sections 3.13 and 3.17, D6 SM-035).

Numerics: made-up boxes against the 2D mesh of the same section, whose elements are graded towards the joints. The reference counts
each piece of material once (no ties, the walls' own mass). The tolerances are what a mid-line model leaves out: terms of the first order in the thickness over a
wall's width (12 mm over 150 mm here), which halve with every doubling of the size."""
import warnings

import numpy as np
import pytest
from laminate_constitutive_model import create_default_library

from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidSectionAnalysis, WallMesh, wall_joints
from anisotropic_section_model.solid.compare import named_stiffness
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = create_default_library().get("T300/5208")
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
#: a box with a web at a quarter of its width from the middle, for a width of 4 and a height of 2
CELLS = np.array([(-2.0, -1.0), (0.5, -1.0), (2.0, -1.0), (2.0, 1.0), (0.5, 1.0), (-2.0, 1.0)])
PAIRS = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 0), (1, 4)]


def plies(angles, thickness):
    return [make_ply(CARBON, thickness / len(angles), a) for a in angles]


def sandwich(angles, face=1e-3, core=10e-3):
    return WallLaminate([*plies(angles, face), make_ply(FOAM, core, 0), *plies(angles[::-1], face)])


#: the shear flow of this web acts 10 mm beside its mid-plane
ONE_FACE = WallLaminate([*plies((45, -45, -45, 45), 4e-3), make_ply(FOAM, 20e-3, 0)])


def cells(scale=0.1, near=(), points=CELLS, pairs=PAIRS):
    """The box, the seventh wall with laminate 2, with points at the distances ``near`` from each joint."""
    at, walls = {i + 1: tuple(scale * p) for i, p in enumerate(points)}, []
    for k, (a, b) in enumerate(pairs):
        p, q = scale * points[a], scale * points[b]
        length, ids = float(np.linalg.norm(q - p)), [a + 1]
        for d in (*near, *(length - x for x in near[::-1])):
            at[len(at) + 1] = tuple(p + d / length * (q - p))
            ids.append(len(at))
        for i, j in zip(ids, [*ids[1:], b + 1]):
            walls.append(MidlineWall(len(walls) + 1, i, j, 2 if k == 6 else 1))
    return MidlineGeometry(at, walls)


def solid(laminates, near, scale=0.1, **kw):
    mesh = SectionMesh.from_thin_walled(cells(scale, near, **kw), laminates, elements_along=6)
    assert not mesh.ties
    return SolidSectionAnalysis(mesh)


def shell(laminates, scale=0.1, junctions="faces", elements_along=2, corners="straining", **kw):
    return SolidSectionAnalysis(WallMesh.from_thin_walled(cells(scale, **kw), laminates, corners=corners, junctions=junctions,
                                                          elements_along=elements_along))


def errors(got, ref):
    a, b = named_stiffness(got), named_stiffness(ref)
    assert got.mass_properties["m"] == pytest.approx(ref.mass_properties["m"], rel=1e-9)
    return {k: a[k] / b[k] - 1.0 for k in ("EA", "EI_flap", "EI_edge", "GJ", "GA_edge", "GA_flap")}


NEAR = (13.2e-3, 30e-3, 60e-3)
ONE_CELL = {"points": CELLS[[0, 2, 3, 5]], "pairs": [(0, 1), (1, 2), (2, 3), (3, 0)]}


@pytest.mark.parametrize("angles", [(45,), (45, -45), (0,)], ids=["45", "45/-45", "0"])
def test_a_sandwich_box_of_two_cells_has_the_solid_stiffness(angles):
    """With faces at 45 degrees the edgewise shear stiffness was 58 % too high."""
    laminates = {1: sandwich(angles), 2: sandwich(angles)}
    got, ref = shell(laminates), solid(laminates, NEAR)
    for name, error in errors(got, ref).items():
        assert abs(error) < (0.02 if name.startswith("GA") else 0.01), name
    slowest = [min(abs(m.lam) for m in SectionSpectrum(an, n_modes=4).modes) for an in (got, ref)]
    assert slowest[0] == pytest.approx(slowest[1], rel=0.06)


def test_a_sandwich_box_of_one_cell_has_the_solid_stiffness():
    laminates = {1: sandwich((45,))}
    corners = {"points": CELLS[[0, 2, 3, 5]], "pairs": [(0, 1), (1, 2), (2, 3), (3, 0)]}
    for name, error in errors(shell(laminates, **corners), solid(laminates, NEAR, **corners)).items():
        assert abs(error) < 0.01, name


@pytest.mark.parametrize("skin", [sandwich((45, 0, -45), 3e-3, 20e-3), WallLaminate(plies((45, 0, -45, -45, 0, 45), 6e-3))],
                         ids=["sandwich skins", "solid skins"])
def test_a_web_with_its_face_on_one_side_of_the_core(skin):
    """The joints pass on the web's twisting moment. Without that it is 20 to 26 % too soft along the web, as with rigid corners (D6 SM-040)."""
    laminates = {1: skin, 2: ONE_FACE}
    ref = solid(laminates, (0.03, 0.07), 0.25)
    for name, error in errors(shell(laminates, 0.25), ref).items():
        assert abs(error) < 0.01, name


def test_the_error_falls_with_the_size_of_the_box():
    """So what is left is of a higher order in the thickness, not a wrong term."""
    laminates = {1: sandwich((45,)), 2: sandwich((45,))}
    small, large = (errors(shell(laminates, s), solid(laminates, NEAR, s))["GA_edge"] for s in (0.1, 0.2))
    assert abs(large) < 0.5 * abs(small)


def test_the_number_of_elements_does_not_matter():
    laminates = {1: sandwich((45,)), 2: sandwich((45,))}
    one, *more = (np.diag(shell(laminates, elements_along=n).stiffness) for n in (1, 2, 4))
    for other in more:
        assert other == pytest.approx(one, rel=2e-3)


def test_the_law_does_not_depend_on_the_length_of_the_small_section(monkeypatch):
    """Equations: beyond the joint's own stress field the 2D section and the walls give the same.
    The small mesh is graded over the length, so its numbers move by a little: 3 % of a slip that is 0.5 % of the box's compliance. (The law
    before this one more than doubled between legs of 4 to 8 and of 40 thicknesses.)"""
    laminates = {1: sandwich((45,)), 2: sandwich((45,))}

    def law():
        return WallMesh.from_thin_walled(cells(), laminates, corners="straining", junctions="faces").joint_laws[2]

    short = law()
    monkeypatch.setattr(wall_joints, "_LEG", 1.5 * wall_joints._LEG)
    long = law()
    for name in ("compliance", "shear_slips", "axial"):
        a, b = getattr(short, name), getattr(long, name)
        assert b == pytest.approx(a, abs=0.03 * np.abs(a).max()), name


@pytest.mark.parametrize("lean", [0.0, 0.4])
def test_the_bonds_let_a_joint_turn_out_of_plane(lean):
    """Equations: a displacement along the beam that is linear in y and z, with the normals following it, strains no bond (R2.24g),
    whatever angle the web stands at."""
    points = CELLS.copy()
    points[4, 0] += lean
    laminates = {1: sandwich((45,)), 2: ONE_FACE}
    mesh = WallMesh.from_thin_walled(cells(points=points), laminates, corners="straining")
    bonds = [p for p in mesh.corner_points() if p.bonds]
    assert len(bonds) == 6
    field = np.zeros(3 * len(mesh.nodes))
    field[0::3] = mesh.nodes @ [0.7, -1.3]
    for p in bonds:
        held = p.B @ field[p.dofs]
        # against the shear strains the field makes in the walls, 1.5 at most
        assert np.abs(held).max() < 1e-9


@pytest.mark.parametrize("degrees", [16.0, 25.0])
@pytest.mark.parametrize("name", ["solid", "sandwich"])
def test_a_sharp_wedge(name, degrees):
    """A closed wedge, as at a trailing edge. At 25 degrees its corner has a law. At 16 degrees the walls of the small 2D section would overlap: the
    corner keeps its angle and says so, its normals are bonded all the same, and the section is that of the 2D mesh within the 2 % that the overlap
    leaves open."""
    laminates = {1: sandwich((45,)) if name == "sandwich" else WallLaminate(plies((20, -20), 4e-3))}
    half = 6.0 * np.tan(np.radians(0.5 * degrees))
    wedge = {"points": np.array([(0.0, -half), (6.0, 0.0), (0.0, half)]), "pairs": [(0, 1), (1, 2), (2, 0)]}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        got = named_stiffness(shell(laminates, **wedge))
    said = [str(w.message) for w in caught]                   # and nothing on the points and walls of the small section
    assert len(said) == (degrees < 18.0) and all("corners at the points [2] keep their angles" in x for x in said)
    ref = named_stiffness(SolidSectionAnalysis(SectionMesh.from_thin_walled(cells(near=NEAR, **wedge), laminates, elements_along=6)))
    for key in ("EA", "EI_flap", "EI_edge", "GJ", "GA_edge", "GA_flap"):
        assert got[key] == pytest.approx(ref[key], rel=0.02), key


@pytest.mark.parametrize("angles, one_face, shear, stretch", [((45,), False, 0.01, 0.01), ((45, -45), False, 0.04, 0.015), ((45, -45), True, 0.04, 0.015)],
                         ids=["45", "+-45", "+-45, web with one face"])
def test_restrained_warping_does_not_hang_on_the_element_length(angles, one_face, shear, stretch):
    """D6 SM-043. [numerics] The shear and warping stiffness of restrained warping against the 2D mesh, on long and short elements. The warping
    stiffness is within 1 %, 1.5 % with +-45 faces. The shear part comes from the same walls with rigid corners: 1 % with 45 degree faces and 4 % with +-45 ones, where it is a tenth to
    a third of GJ and so the smaller number. The walls' share alone was up to 170 % off, the sum with the joints' up to 100 % on the web with one face."""
    web = WallLaminate([*plies(angles, 2e-3), make_ply(FOAM, 10e-3, 0)]) if one_face else sandwich(angles)
    laminates = {1: sandwich(angles), 2: web}
    long, short = (shell(laminates, elements_along=n).benscoter_stiffness for n in (2, 8))
    ref = solid(laminates, NEAR).benscoter_stiffness
    assert short[6, 6] == pytest.approx(long[6, 6], rel=1e-3)
    for K in (long, short):
        assert K[6, 6] == pytest.approx(ref[6, 6], rel=shear)
        assert K[7, 7] == pytest.approx(ref[7, 7], rel=stretch)
        np.testing.assert_array_equal(K, K.T)
        d = np.diag(K) ** -0.5
        assert np.linalg.eigvalsh(K * np.outer(d, d))[0] > 0.0
        # the warping deviation takes no part in the six beam strains' energy (1e-4 is what the foot of the web has)
        assert np.abs(K[:6, 6] * d[:6] * d[6]).max() < 1e-3


@pytest.mark.parametrize("wall, corners, slope", [(sandwich((45,)), ONE_CELL, 0.01), (sandwich((45,)), {}, 0.01),
                                                  (WallLaminate(plies((45, -45), 4e-3)), {}, 0.025)],
                         ids=["sandwich, one cell", "sandwich, two cells", "solid, two cells"])
def test_what_a_slide_does_to_a_box(wall, corners, slope):
    """D6 SM-045 and SM-050. [numerics] The whole box, of 45 degree faces on a 10 mm core or of [45/-45] walls, slides up. What that changes in the flexibility, both ways of the
    slide apart, against the 2D mesh, over its diagonal. The whole change is 1.1 to 2.4 %, and the part that is even in the slope about 0.1 %. The tolerance is
    a tenth of the smallest change. The even part was 4.4, 2.7 and 7 % off, and hung on the element length."""
    laminates = {1: wall, 2: wall}

    def change(mesh, rates):
        F = SolidSectionAnalysis(mesh).flexibility
        scale = np.sqrt(np.diag(F))
        return np.array([(SolidSectionAnalysis(mesh, taper_rates=s * rates).flexibility - F) / np.outer(scale, scale) for s in (slope, -slope)])

    ref = SectionMesh.from_thin_walled(cells(near=NEAR, **corners), laminates, elements_along=2)
    ref = change(ref, np.tile([0.0, 1.0], (len(ref.nodes), 1)))
    for elements_along in (2, 6):
        mesh = WallMesh.from_thin_walled(cells(**corners), laminates, corners="straining", elements_along=elements_along)
        rates = np.zeros_like(mesh.nodes)
        rates[::2] = [0.0, 1.0]
        assert np.abs(change(mesh, rates) - ref).max() < 1.1e-3


@pytest.mark.parametrize("moving, tol", [((2, 3), 0.0105), ((0, 1, 2, 3), 1e-3)], ids=["upper wall sideways", "all up"])
def test_what_a_slide_does(moving, tol):
    """D6 SM-044. [numerics] The upper wall of a one-cell box of solid walls slides sideways by 25 mm per metre, or the whole box slides up. What that changes in
    the whole flexibility, not only in the part that turns round with the slide, against the 2D mesh. The first adds
    21 % to a shear flexibility, and the tolerance is 5 % of that, the exit test's limit for a taper (V15). The second changes no diagonal term by more than 0.1 %,
    which is the tolerance."""
    laminates = {1: WallLaminate(plies((45,), 4e-3))}
    points, pairs = ONE_CELL["points"], ONE_CELL["pairs"]
    way = np.zeros_like(points)
    way[list(moving)] = (10.0, 0.0) if len(moving) == 2 else (0.0, 10.0)

    def change(kind, near=(), **kw):
        def mesh(x):
            section = cells(near=near, points=points + x * way, pairs=pairs)
            if kind == "solid":
                return SectionMesh.from_thin_walled(section, laminates, elements_along=6)
            return WallMesh.from_thin_walled(section, laminates, corners="straining", **kw)

        d, station = 1e-6, mesh(0.0)
        rates = 0.025 * (mesh(d).nodes - mesh(-d).nodes) / (2.0 * d)
        F = SolidSectionAnalysis(station).flexibility
        scale = np.sqrt(np.diag(F))
        return np.array([(SolidSectionAnalysis(station, taper_rates=s * rates, wall_rates=station.wall_rates(s * rates)).flexibility - F)
                         / np.outer(scale, scale) for s in (1.0, -1.0)])

    ref = change("solid", NEAR)
    for elements_along in (2, 16):
        assert np.abs(change("walls", elements_along=elements_along) - ref).max() < tol


@pytest.mark.parametrize("web, tol", [(ONE_FACE, 0.015), (sandwich((45, -45), face=2e-3, core=20e-3), 0.01)], ids=["one face", "two faces"])
def test_a_web_between_skins_of_different_plies(web, tol):
    """Its joint has no small 2D section, so it keeps its angles, but the normals are bonded: the web keeps its shear stiffness. It was 31 %
    too soft with its face on one side. The 2D mesh has ties where the skin gets thicker."""
    pairs = [(0, 1), (5, 0), (4, 5), (1, 2), (2, 3), (3, 4), (1, 4)]
    points = 2.0 * CELLS * [1.5, 1.0]

    def section(near=()):
        g = cells(near=near, points=points, pairs=pairs)
        n = len(g.walls) // 7
        return MidlineGeometry(g.points, [MidlineWall(w.wall_id, w.start, w.end, 2 if i // n == 6 else 3 if i // n > 2 else 1)
                                          for i, w in enumerate(g.walls)])

    laminates = {1: WallLaminate(plies((45, 0, -45, -45, 0, 45), 6e-3)), 2: web,
                 3: WallLaminate(plies((45, 0, 0, -45, -45, 0, 0, 45), 8e-3))}
    with pytest.warns(UserWarning, match=r"three walls at the points \[2, 5\] keep their angles"):
        got = SolidSectionAnalysis(WallMesh.from_thin_walled(section(), laminates, corners="straining", junctions="faces", elements_along=2))
    ref = SolidSectionAnalysis(SectionMesh.from_thin_walled(section((0.03, 0.07)), laminates, elements_along=6))
    a, b = named_stiffness(got), named_stiffness(ref)
    for key in ("GA_flap", "GA_edge", "GJ"):
        assert a[key] == pytest.approx(b[key], rel=tol), key
