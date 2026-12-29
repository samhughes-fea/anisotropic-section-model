"""Walls that stand on the face of another wall in ``SectionMesh.from_thin_walled`` (SM-022, #379).

- the shear stiffness of a two-cell box with a high Poisson's ratio is that of an independent
  mesh, a tensor grid cut along the walls' faces, whichever wall is listed first;
- the mesh conforms, covers the walls once and moves with every ply thickness;
- a corner whose plies turn with the wall opens by the strain difference along and through the
  wall (closed form), and a section whose walls strain alike in both directions does not see
  how its corners are made.
"""
import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

A, H, YW = 0.2, 0.1, 0.05                      # half width, half height, position of the inner web [m]
# in-plane constants of a [45/-45/-45/45] carbon laminate
CARD = card_from_constants(17.74e9, 17.74e9, 36.23e9, 0.774, 4.4e9, 4.4e9, 1600.0)
MATERIAL = SolidMaterial(17.74e9, 17.74e9, 17.74e9, 36.23e9, 4.4e9, 4.4e9, 0.774, 0.0, 0.0, 1600.0)
#: the same in the wall's plane, and straining alike along and through the wall
ALIKE = SolidMaterial(17.74e9, 17.74e9, 17.74e9, 36.23e9, 36.23e9, 17.74e9 / 1.4, 0.774, 0.774, -0.3, 1600.0)


def _wall(*thicknesses, offset=0.0):
    return WallLaminate([make_ply(CARD, t, 0) for t in thicknesses], offset=offset)


def _box(web_first=False):
    points = {1: (-A, -H), 2: (YW, -H), 3: (A, -H), 4: (A, H), 5: (YW, H), 6: (-A, H)}
    pairs = [(1, 2, 1), (2, 3, 1), (4, 5, 1), (5, 6, 1), (3, 4, 2), (6, 1, 2), (2, 5, 2)]
    if web_first:
        pairs = pairs[-1:] + pairs[:-1]
    return MidlineGeometry(points, [MidlineWall(i + 1, *p) for i, p in enumerate(pairs)])


def _grid_box(t_flange, t_web, material, n=14, r=2):
    """The box as a tensor grid: flanges over the full width, webs between their faces."""
    def across(centres, t, end):
        out = []
        for c in centres:
            out += list(np.linspace(c - t / 2, c + t / 2, r + 1))
        fine = [np.array(out[:r + 1])]
        for k in range(1, len(centres)):
            a, b = out[k * (r + 1) - 1], out[k * (r + 1)]
            fine += [a + (b - a) * 0.5 * (1 - np.cos(np.pi * np.arange(1, n) / n)), np.array(out[k * (r + 1):(k + 1) * (r + 1)])]
        return np.concatenate(fine)

    ys, zs = across([-A, YW, A], t_web, A), across([-H, H], t_flange, H)
    index, nodes, elements, alpha = {}, [], [], []

    def node(y, z):
        key = (round(y, 12), round(z, 12))
        if key not in index:
            index[key] = len(nodes)
            nodes.append((y, z))
        return index[key]

    for y0, y1 in zip(ys, ys[1:]):
        for z0, z1 in zip(zs, zs[1:]):
            y, z = 0.5 * (y0 + y1), 0.5 * (z0 + z1)
            flange = abs(abs(z) - H) < t_flange / 2
            if not flange and min(abs(y - c) for c in (-A, YW, A)) > t_web / 2:
                continue
            elements.append([node(*p) for p in ((y0, z0), (y1, z0), (y1, z1), (y0, z1), (y, z0), (y1, z), (y, z1), (y0, z))])
            alpha.append(0.0 if flange else 90.0)
    n_e = len(elements)
    return SectionMesh(np.array(nodes), elements, ["Q8"] * n_e, [1] * n_e, [0.0] * n_e, alpha, {1: material})


def _of(mesh, material):
    """The same mesh in one material."""
    return SectionMesh(mesh.nodes, mesh.elements, mesh.kinds, mesh.material_ids, mesh.theta, mesh.alpha,
                       {k: material for k in mesh.materials}, ties=mesh.ties)


def _shear(mesh):
    """``1 / F`` of both shear forces."""
    return 1.0 / np.diag(np.linalg.inv(SolidSectionAnalysis(mesh).stiffness))[[3, 4]]


def _loose_edges(mesh):
    """Length of the element edges that belong to one element."""
    count = {}
    for e in mesh.elements:
        for a, b in ((0, 1), (1, 2), (2, 3), (3, 0)):
            key = frozenset((int(e[a]), int(e[b])))
            count[key] = count.get(key, 0) + 1
    return sum(np.linalg.norm(np.subtract(*mesh.nodes[list(k)])) for k, n in count.items() if n == 1)


@pytest.mark.parametrize("t_flange, t_web", [(4e-3, 4e-3), (30e-3, 4e-3)])
def test_shear_stiffness_is_that_of_an_independent_mesh(t_flange, t_web):
    """Tied feet gave 26 % too much at 4 mm. A thick flange checks that the webs stop at its face."""
    reference = _shear(_grid_box(t_flange, t_web, MATERIAL))
    laminates = {1: _wall(t_flange), 2: _wall(t_web)}
    # the flanges are listed first, so they run on over the outer webs as in the grid
    mesh = SectionMesh.from_thin_walled(_box(), laminates, elements_along=16, rows_per_ply=2, junctions="butt")
    assert not mesh.ties
    np.testing.assert_allclose(_shear(_of(mesh, MATERIAL)), reference, rtol=0.01)


def test_the_order_of_the_walls_does_not_matter():
    """The web listed first used to give 5 % more shear stiffness than the web listed last."""
    laminates = {1: _wall(4e-3), 2: _wall(4e-3)}
    last, first = (_shear(SectionMesh.from_thin_walled(_box(f), laminates, elements_along=8)) for f in (False, True))
    np.testing.assert_allclose(first, last, rtol=1e-8)


def test_corners_matter_only_through_the_strain_difference():
    """Mitred and butted corners agree when the walls strain alike along and through them; when
    they do not, the mitred corners change the angle between the walls and the shear stiffness."""
    laminates = {1: _wall(4e-3), 2: _wall(4e-3)}
    mitred, butted = (SectionMesh.from_thin_walled(_box(), laminates, elements_along=16, rows_per_ply=2, junctions=j)
                      for j in ("auto", "butt"))
    np.testing.assert_allclose(_shear(_of(mitred, ALIKE)), _shear(_of(butted, ALIKE)), rtol=2e-3)
    assert _shear(_of(mitred, MATERIAL))[1] > 1.1 * _shear(_of(butted, MATERIAL))[1]


@pytest.mark.parametrize("turn", [90.0, 50.0])
def test_a_mitred_corner_opens_by_the_strain_difference(turn):
    """Two walls each straining by ``-nu12 e`` along and ``-nu13 e`` through them, free of stress
    but ``sigma_xx``, fit together when the angle between them changes by the closed form."""
    c, s = np.cos(np.radians(turn)), np.sin(np.radians(turn))
    section = MidlineGeometry({1: (-0.1, 0.0), 2: (0.0, 0.0), 3: (0.1 * c, 0.1 * s)}, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)])
    mesh = SectionMesh.from_thin_walled(section, {1: _wall(4e-3)}, elements_along=4)
    along, through = -0.774, -0.0
    rotation = (along - through) * s                 # of the second wall against the first
    t0, n0 = np.array([1.0, 0.0]), np.array([0.0, 1.0])
    t1, n1 = np.array([c, s]), np.array([-s, c])
    strain = [along * np.outer(t, t) + through * np.outer(n, n) for t, n in ((t0, n0), (t1, n1))]
    spin = rotation * np.array([[0.0, -1.0], [1.0, 0.0]])
    corner = [n for n in range(len(mesh.nodes)) if {0, 1} == {e // 4 for e, conn in enumerate(mesh.elements) if n in conn}]
    assert len(corner) == 3
    for x in mesh.nodes[corner]:
        np.testing.assert_allclose(strain[0] @ x, (strain[1] + spin) @ x, atol=1e-15)


def _joint(turn=0.0, lean=0.0, offset=0.0, web=(1e-3, 2e-3, 1e-3), second=1, flip=False, up=True):
    """A web on two flange walls that turn by ``turn`` at it; the web leans by ``lean`` [deg]."""
    c, s = np.cos(np.radians(turn)), np.sin(np.radians(turn))
    a = np.radians(90.0 + lean if up else -90.0 + lean)
    points = {1: (-0.1, 0.0), 2: (0.0, 0.0), 3: (0.1 * c, 0.1 * s), 4: (0.12 * np.cos(a), 0.12 * np.sin(a))}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, second), MidlineWall(3, *((4, 2) if flip else (2, 4)), 2)]
    laminates = {1: _wall(2e-3, 3e-3, offset=offset), 2: _wall(*web), 3: _wall(1e-3, 1e-3, offset=offset)}
    return MidlineGeometry(points, walls), laminates


JOINTS = {"square": {}, "from below": {"up": False}, "web towards the joint": {"flip": True}, "leaning": {"lean": 25.0},
          "turning flange": {"turn": 12.0, "lean": -10.0}, "offset flange": {"offset": 2.5e-3}, "one-ply web": {"web": (3e-3,)}}


@pytest.mark.parametrize("name", JOINTS)
def test_a_web_shares_the_nodes_of_the_face_it_stands_on(name):
    section, laminates = _joint(**JOINTS[name])
    mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=3)
    assert not mesh.ties
    # the only loose edges are the outline: both faces of each wall less the web's foot, and three ends
    foot = laminates[2].thickness / np.cos(np.radians(JOINTS[name].get("lean", 0.0) - 0.5 * JOINTS[name].get("turn", 0.0)))
    top = 2.5e-3 + JOINTS[name].get("offset", 0.0)
    ends = 2 * 5e-3 + laminates[2].thickness
    outline = 4 * 0.1 + ends + 2 * (0.12 - top) - foot
    assert _loose_edges(mesh) == pytest.approx(outline, rel=0.01)
    # and the area is that of the walls, the web counted from the face
    assert mesh.properties()["A"] == pytest.approx(0.2 * 5e-3 + (0.12 - top) * laminates[2].thickness, rel=5e-3)


def test_a_thinner_wall_ends_against_the_thicker_one_under_the_web():
    section, laminates = _joint(second=3)
    mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=3)
    # the flange runs on under the web; only the thinner wall's end is tied, where it is
    assert {n for n in mesh.ties} == {n for n in range(len(mesh.nodes)) if n in mesh.ties and mesh.nodes[n][0] == pytest.approx(2e-3)}
    assert len(mesh.ties) == 5
    for n, row in mesh.ties.items():
        np.testing.assert_allclose(sum(w * mesh.nodes[m] for m, w in row), mesh.nodes[n], atol=1e-14)
    assert mesh.properties()["A"] == pytest.approx(0.102 * 5e-3 + 0.098 * 2e-3 + (0.12 - 2.5e-3) * 4e-3, rel=1e-9)


@pytest.mark.parametrize("name", [*JOINTS, "thinner wall"])
def test_nodes_move_with_every_ply_thickness(name):
    section, laminates = _joint(**(JOINTS.get(name) or ({"second": 3} if name == "thinner wall" else {})))
    mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=2)
    h = 1e-6

    def rebuilt(lid, k, d):
        lam = laminates[lid]
        t = [p.thickness + (d if j == k else 0.0) for j, p in enumerate(lam.plies)]
        return SectionMesh.from_thin_walled(section, {**laminates, lid: _wall(*t, offset=lam.offset)}, elements_along=2)

    assert mesh.velocities
    for (lid, k), velocity in mesh.velocities.items():
        plus, minus = rebuilt(lid, k, h), rebuilt(lid, k, -h)
        assert plus.nodes.shape == mesh.nodes.shape
        np.testing.assert_allclose((plus.nodes - minus.nodes) / (2 * h), velocity, atol=1e-8)


def test_a_joint_without_room_is_tied():
    """A flange wall shorter than the web's half thickness cannot carry its foot."""
    section, laminates = _joint(web=(0.3,))
    assert SectionMesh.from_thin_walled(section, laminates, elements_along=2).ties


@pytest.mark.parametrize("offsets", [(-1, 0, 0, 0), (0, 0, 1, 0), (1, -1, 1, -1), (1e-3, 0, 0, 0)])
def test_a_corner_of_two_offsets_is_never_left_open(offsets):
    """Walls of one stack whose laminates sit at different offsets [mm]: mitred, their plies would not meet and nothing else would join
    them, so the box is refused (SM-048). Standing on each other's faces or tied, the walls make a closed box, whose torsional
    stiffness is within 2 % of thin walls'. With one offset for all it is mitred."""
    box = MidlineGeometry({1: (0.0, 0.0), 2: (1.0, 0.0), 3: (1.0, 0.4), 4: (0.0, 0.4)}, [MidlineWall(i, i, i % 4 + 1, i) for i in range(1, 5)])

    def gj(offsets, junctions):
        laminates = {i: _wall(3e-3, offset=1e-3 * o) for i, o in enumerate(offsets, 1)}
        mesh = SectionMesh.from_thin_walled(box, laminates, elements_along=6, junctions=junctions)
        assert mesh.n_parts() == 1
        return SolidSectionAnalysis(mesh).stiffness[5, 5] / ThinWalledSectionAnalysis(box, laminates).stiffness[5, 5]

    points = ", ".join(str(p) for p in range(1, 5) if offsets[p - 1] != offsets[p - 2])
    for junctions in ("auto", "mitre"):
        with pytest.raises(ValueError, match=f"section points {points} cannot be mitred"):
            gj(offsets, junctions)
        assert gj((1, 1, 1, 1), junctions) == pytest.approx(1.0, abs=0.02)
    for junctions in ("butt", "tie"):
        assert gj(offsets, junctions) == pytest.approx(1.0, abs=0.02)


@pytest.mark.parametrize("offset", [1e-3, 2e-3])
def test_offsets_that_differ_by_whole_plies_are_refused_too(offset):
    """Some of the two walls' nodes meet there, so less stiffness is lost and the fault is harder to see (SM-048). The corner law
    of straining corners is solved on such a mesh as well."""
    corner = MidlineGeometry({1: (0.0, 0.0), 2: (0.3, 0.0), 3: (0.3, 0.2)}, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2)])
    laminates = {1: _wall(1e-3, 1e-3, 1e-3), 2: _wall(1e-3, 1e-3, 1e-3, offset=offset)}
    with pytest.raises(ValueError, match="section points 2 cannot be mitred"):
        SectionMesh.from_thin_walled(corner, laminates)
    with pytest.raises(ValueError, match='corners="rigid"'):
        WallMesh.from_thin_walled(corner, laminates, corners="straining")
    WallMesh.from_thin_walled(corner, laminates)
