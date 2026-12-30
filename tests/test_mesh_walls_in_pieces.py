"""2D meshes of walls drawn in many short pieces: webs stand on the walls they meet as on whole ones (D6 SM-033, #528)."""
import warnings

import numpy as np
import pytest
from test_thin_walled_junctions import CARBON, GLASS, _box, _cap, _diagonal, _web

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate, make_ply

LAMINATES = {1: _cap(0.07), 2: _web(20e-3)}


def _split(section, n, only=None):
    """Every wall (or those of laminate ``only``) in ``n`` equal pieces; the first keeps the wall's id."""
    points, walls = dict(section.points), []
    for w in section.walls:
        a, b = section.endpoints(w)
        m = n if only in (None, w.laminate_id) else 1
        ids = [w.start, *(max(points) + 1 + j for j in range(m - 1)), w.end]
        points.update({ids[j]: tuple(a + (b - a) * j / m) for j in range(1, m)})
        walls += [MidlineWall(w.wall_id + 100 * j, ids[j], ids[j + 1], w.laminate_id) for j in range(m)]
    return MidlineGeometry(points, walls)


def _arch(lean, left, right, piece=2e-3, turn=1.0, m=6):
    """A box whose top is an arc in 2 mm pieces that turn 1 degree each, of laminate ``left`` and ``right`` of the
    foot of a web that leans ``lean`` over its height."""
    R = piece / np.radians(turn)
    a = np.arange(-m, m + 1) * np.radians(turn)
    points = {i + 1: (float(R * np.sin(x)), float(R * (np.cos(x) - 1.0))) for i, x in enumerate(a)}
    n, end = len(points), points[len(points)][0]
    corners = [(end + 0.3, -0.02), (end + 0.3, -0.4), (lean, -0.4), (-end - 0.3, -0.4), (-end - 0.3, -0.02)]
    points.update({n + 1 + k: p for k, p in enumerate(corners)})
    walls = [(n + 5, 1, 1), *((i, i + 1, left if i <= m else right) for i in range(1, n)), (n, n + 1, 1),
             *((n + k, n + k + 1, 1) for k in range(1, 5)), (m + 1, n + 3, 2)]
    return MidlineGeometry(points, [MidlineWall(k + 1, *w) for k, w in enumerate(walls)])


def _arch_laminates():
    skin = [make_ply(GLASS, 1.5e-3, a) for a in (45, -45, -45, 45)]
    return {1: WallLaminate(skin), 2: _web(6e-3), 3: WallLaminate([make_ply(CARBON, 20e-3, 0), *skin], offset=-10e-3)}


def _meshed(section, laminates=None, along=1):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        return SectionMesh.from_thin_walled(section, laminates or LAMINATES, elements_along=along, rows_per_ply=1)


@pytest.mark.parametrize("lean", [0.0, 0.25])
@pytest.mark.parametrize("n", [4, 8, 16])
def test_the_2d_mesh_of_walls_in_pieces(lean, n):
    """D6 SM-033 (#528): from 8 pieces on (5 to 7 with leaning webs) the webs' feet were tied into the caps, with 3 %
    too much mass and 17 % too little flapwise shear stiffness. The meshes differ along the walls: 1 % in shear."""
    whole, pieces = _meshed(_box(lean), along=16), _meshed(_split(_box(lean), n), along=max(1, 16 // n))
    assert not pieces.ties and pieces.n_parts() == 1
    a, b = (SolidSectionAnalysis(m) for m in (pieces, whole))
    assert a.mass_properties["m"] == pytest.approx(b.mass_properties["m"], rel=1e-9)
    np.testing.assert_allclose(_diagonal(a.stiffness), _diagonal(b.stiffness), rtol=0.01)


@pytest.mark.parametrize("lean, piece, on_the_face", [(0.0, 20e-3, True), (0.1, 20e-3, True), (0.0, 4e-3, True), (0.1, 4e-3, False)])
def test_the_2d_mesh_of_a_foot_on_a_curved_wall_in_pieces(lean, piece, on_the_face):
    """Points that slide along a curved wall turn its pieces a little; the strips still share their nodes. Where the slid
    pieces would fold on the inside of the bend, the foot is tied as it was, with a warning."""
    section, laminates = _arch(lean, 3, 3, piece=piece, turn=5.0), _arch_laminates()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mesh = SectionMesh.from_thin_walled(section, laminates, elements_along=1)
    assert mesh.n_parts() == 1
    named = " ".join(str(w.message) for w in caught)
    assert on_the_face == (" 7" not in named.split("run to the point")[0])


def test_the_nodes_of_slid_pieces_move_with_the_plies():
    """``velocities`` hold the points between the pieces, and the area changes as that of whole walls."""
    def area_rate(mesh, key):
        v = mesh.velocities[key]
        return sum(q.weight * np.sum(q.dN * v[q.nodes].T) for q in mesh.quadrature_points())

    pieces, whole = _meshed(_split(_box(0.25), 16)), _meshed(_box(0.25), along=4)
    assert len(pieces.velocities) == 5
    for key in pieces.velocities:
        assert area_rate(pieces, key) == pytest.approx(area_rate(whole, key), rel=1e-8)


def test_the_2d_mesh_names_the_walls_it_leaves_overlapping():
    points = {1: (0, 0), 2: (0.5, 0), 3: (-0.25, 0.433), 4: (-0.25, -0.433)}
    section = MidlineGeometry(points, [MidlineWall(i, 1, i + 1, 1) for i in (1, 2, 3)])
    with pytest.warns(UserWarning, match="section points 1 run to the point and are tied"):
        SectionMesh.from_thin_walled(section, {1: WallLaminate([make_ply(GLASS, 5e-3, 0)])}, elements_along=2)


def _curved_edge(n, half_angle=10.0, chord=0.4):
    """Two skins of ``n`` pieces each, arcs that meet in a sharp edge and run level at a wall between their far ends."""
    a = np.radians(half_angle)
    s = a * (1 - np.linspace(0, 1, n + 1))
    x, y = (chord / 2 / np.sin(a) * v for v in (np.sin(s) - np.sin(a), np.cos(s) - np.cos(a)))
    ring = [*zip(x, y), *zip(x[:0:-1], -y[:0:-1])]
    return MidlineGeometry({i + 1: (float(p), float(q)) for i, (p, q) in enumerate(ring)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % len(ring) + 1, 1) for i in range(len(ring))])


def _angled(t):
    return {1: WallLaminate([make_ply(GLASS, t / 4, a) for a in (45, -45, -45, 45)])}


@pytest.mark.parametrize("n, chord, t", [(20, 0.4, 0.02), (30, 0.4, 0.02), (50, 0.4, 0.02), (30, 0.8, 0.045)])
def test_a_foot_on_a_curved_skin_keeps_its_piece(n, chord, t):
    """D6 SM-053 (#655): the last piece of a curved skin turns as its points slide, and the foot of a sharp edge then took
    more than the piece had: the mesh was refused. The area is the walls' length times their thickness, less what the
    corners take (up to 0.4 %); a mesh whose edge is only tied holds 7 % too much."""
    section = _curved_edge(n, chord=chord)
    mesh = _meshed(section, _angled(t))
    assert not mesh.ties and mesh.n_parts() == 1
    length = sum(np.linalg.norm(np.subtract(*section.endpoints(w))) for w in section.walls)
    assert mesh.properties()["A"] == pytest.approx(length * t, rel=0.01)
    for element in mesh.elements:                          # no corner of an element is folded over
        p = mesh.nodes[element[:4]]
        u, v = np.roll(p, -1, axis=0) - p, np.roll(p, 1, axis=0) - p
        assert np.min(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) > 0.0


def test_a_foot_that_never_gets_its_room_is_tied_with_a_warning(monkeypatch):
    """Where no slide leaves the foot room, the edge is tied and the warning names it."""
    monkeypatch.setattr("anisotropic_section_model.solid.mesh._TURNS", 0)
    with pytest.warns(UserWarning, match="section points 1 run to the point and are tied"):
        assert SectionMesh.from_thin_walled(_curved_edge(30), _angled(0.02), elements_along=1).ties
