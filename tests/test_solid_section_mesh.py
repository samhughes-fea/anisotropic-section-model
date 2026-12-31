"""2D section meshes and 3D materials (the inputs of the 2D section solver)."""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from laminate_constitutive_model import Ply, bond_matrix_3d
from anisotropic_section_model.solid.elements import quadrature, shape
from anisotropic_section_model.solid.material import SolidMaterial, material_axes
from anisotropic_section_model.solid.mesh import SectionMesh, parse_section_mesh_2d, read_gmsh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants

CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
NODES = {"Q8": np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [0, -1], [1, 0], [0, 1], [-1, 0]], float),
         "T6": np.array([[0, 0], [1, 0], [0, 1], [0.5, 0], [0.5, 0.5], [0, 0.5]], float),
         "Q4": np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]], float)}


# ------------------------------------------------------------------ elements
@pytest.mark.parametrize("kind", ["Q8", "T6", "Q4"])
def test_shape_functions(kind):
    X = NODES[kind]
    for a, p in enumerate(X):            # interpolating: N_b(node a) = delta_ab
        N, _ = shape(kind, *p)
        np.testing.assert_allclose(N, np.eye(len(X))[a], atol=1e-14)
    p = np.array([0.2, 0.3])
    N, dN = shape(kind, *p)
    assert N.sum() == pytest.approx(1.0)
    h = 1e-6
    for d in range(2):
        e = np.zeros(2)
        e[d] = h
        fd = (shape(kind, *(p + e))[0] - shape(kind, *(p - e))[0]) / (2 * h)
        np.testing.assert_allclose(dN[d], fd, atol=1e-8)


@pytest.mark.parametrize("kind,exact", [("Q8", lambda i, j: (1 - (-1) ** (i + 1)) / (i + 1) * (1 - (-1) ** (j + 1)) / (j + 1)),
                                        ("T6", None)])
def test_quadrature_is_exact_to_degree_five(kind, exact):
    from math import factorial

    pts, w = quadrature(kind)
    for i in range(6):
        for j in range(6 - i if kind == "T6" else 6):
            val = w @ (pts[:, 0] ** i * pts[:, 1] ** j)
            ref = exact(i, j) if exact else factorial(i) * factorial(j) / factorial(i + j + 2)
            assert val == pytest.approx(ref, abs=1e-12)


def test_q4_quadrature_is_exact_to_degree_three():
    pts, w = quadrature("Q4")
    for i in range(4):
        for j in range(4):
            ref = (1 - (-1) ** (i + 1)) / (i + 1) * (1 - (-1) ** (j + 1)) / (j + 1)
            assert w @ (pts[:, 0] ** i * pts[:, 1] ** j) == pytest.approx(ref, abs=1e-12)


# ------------------------------------------------------------------ material
def test_material_rotation_conventions():
    m = SolidMaterial.from_ply(CFRP)
    C = m.stiffness()
    # theta = 0, alpha = 0: e1 = x, e2 = y, e3 = z
    np.testing.assert_allclose(m.stiffness_in_section(0, 0), C, rtol=1e-12)
    # fibre along the wall direction s = y
    assert m.stiffness_in_section(90, 0)[1, 1] == pytest.approx(C[0, 0])
    # a wall along z: e2 = s = z
    assert m.stiffness_in_section(0, 90)[2, 2] == pytest.approx(C[1, 1])
    R = material_axes(30, 40)
    np.testing.assert_allclose(R.T @ R, np.eye(3), atol=1e-14)
    assert np.linalg.det(R) == pytest.approx(1.0)
    iso = SolidMaterial.isotropic(70e9, 0.33)
    np.testing.assert_allclose(iso.stiffness_in_section(37, -71), iso.stiffness(), rtol=1e-10, atol=1e-3)
    # bond matrix of a composition is the composition of bond matrices
    R2 = material_axes(-15, 100)
    np.testing.assert_allclose(bond_matrix_3d(R @ R2), bond_matrix_3d(R) @ bond_matrix_3d(R2), atol=1e-12)


@pytest.mark.parametrize("theta,alpha", [(0, 0), (30, 0), (-45, 60), (90, 135)])
def test_plane_stress_of_the_3d_material_is_the_ply_stiffness(theta, alpha):
    """Condensing sigma_nn = sigma_sn = sigma_xn = 0 out of the 3D stiffness, in wall axes,
    gives the thin-walled ply's Q_bar: the two models put the fibre in the same place."""
    C = SolidMaterial.from_ply(CFRP).stiffness_in_section(theta, alpha)
    al = np.deg2rad(alpha)
    wall = np.column_stack([[1, 0, 0], [0, np.cos(al), np.sin(al)], [0, -np.sin(al), np.cos(al)]])  # x, s, n
    Ti = np.linalg.inv(bond_matrix_3d(wall))
    Cw = Ti @ C @ Ti.T                                     # stiffness in wall axes [xx, ss, nn, sn, xn, xs]
    keep, drop = [0, 1, 5], [2, 3, 4]
    Q = Cw[np.ix_(keep, keep)] - Cw[np.ix_(keep, drop)] @ np.linalg.solve(Cw[np.ix_(drop, drop)], Cw[np.ix_(drop, keep)])
    np.testing.assert_allclose(Q, Ply(CFRP, 1e-3, theta).Q_bar, rtol=1e-9, atol=1e-3)


# ------------------------------------------------------------------ meshes
def test_rectangle_properties():
    b, h = 0.04, 0.1
    m = SectionMesh.rectangle(b, h, 3, 5, SolidMaterial.isotropic(1.0, 0.3), centre=(0.01, -0.02))
    p = m.properties()
    assert p["A"] == pytest.approx(b * h)
    assert p["S_z"] == pytest.approx(0.01 * b * h)
    assert p["I_yy"] == pytest.approx(b * h**3 / 12 + b * h * 0.02**2)
    assert p["I_zz"] == pytest.approx(h * b**3 / 12 + b * h * 0.01**2)
    assert p["I_yz"] == pytest.approx(b * h * 0.01 * -0.02)


def _i_section():
    pts = {1: (-0.075, 0.15), 2: (0.0, 0.15), 3: (0.075, 0.15), 4: (-0.075, -0.15), 5: (0.0, -0.15), 6: (0.075, -0.15)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1), MidlineWall(5, 5, 2, 2)]
    lams = {1: WallLaminate([Ply(CFRP, 1e-3, a) for a in (0, 45, -45, 0, 0, -45, 45, 0)]),
            2: WallLaminate([Ply(CFRP, 1e-3, a) for a in (45, -45, -45, 45)])}
    return MidlineGeometry(pts, walls), lams


def test_thin_walled_section_as_a_2d_mesh():
    sec, lams = _i_section()
    m = SectionMesh.from_thin_walled(sec, lams, elements_along=6)
    p = m.properties()
    # the web runs between the flanges' faces, so no part of the junctions counts twice (SM-022)
    assert p["A"] == pytest.approx(0.15 * 2 * 8e-3 + (0.3 - 8e-3) * 4e-3, rel=1e-10)
    assert p["S_y"] == pytest.approx(0.0, abs=1e-12) and p["S_z"] == pytest.approx(0.0, abs=1e-12)
    # one row of elements per ply, each with its own ply angle; the flange walls lie along y, the web along z,
    # and each flange has a column of elements under each of the web's four plies
    assert len(m.elements) == 4 * 6 * 8 + 2 * 4 * 8 + 6 * 4
    web = [e for e, a in enumerate(m.alpha) if abs(a - 90.0) < 1e-9]
    assert len(web) == 6 * 4 and sorted({m.theta[e] for e in web}) == [-45.0, 45.0]
    # the walls share their nodes: no two coincide, and none is tied
    assert m.nodes.shape[0] == len(np.unique(np.round(m.nodes, 12), axis=0)) and not m.ties


GMSH = """$MeshFormat
4.1 0 8
$EndMeshFormat
$PhysicalNames
1
2 7 "core"
$EndPhysicalNames
$Entities
0 0 1 0
3 0 0 0 1 1 0 1 7 0
$EndEntities
$Nodes
1 8 1 8
2 3 0 8
1
2
3
4
5
6
7
8
0 0 0
2 0 0
2 1 0
0 1 0
1 0 0
2 0.5 0
1 1 0
0 0.5 0
$EndNodes
$Elements
1 1 1 1
2 3 16 1
1 1 2 3 4 5 6 7 8
$EndElements
"""


def test_gmsh_reader(tmp_path):
    path = tmp_path / "s.msh"
    path.write_text(GMSH)
    nodes, elems = read_gmsh(str(path))
    assert nodes.shape == (8, 2) and len(elems) == 1 and elems[0][1] == "core" and elems[0][2] == "Q8"
    m = SectionMesh.from_gmsh(str(path), {"core": (3, 0.0, 0.0)}, {3: SolidMaterial.isotropic(1.0, 0.25)})
    assert m.properties()["A"] == pytest.approx(2.0)


def test_section_mesh_2d_file(tmp_path):
    path = tmp_path / "section_mesh_2d.txt"
    path.write_text(
        "[Section_Node]\n[section_id] [node_id] [y] [z]\n"
        "4 1 0 0\n4 2 1 0\n4 3 0 1\n4 4 0.5 0\n4 5 0.5 0.5\n4 6 0 0.5\n"
        "[Section_Element]\n[section_id] [element_id] [type] [nodes] [material_id] [theta] [alpha]\n"
        "4 1 T6 1 2 3 4 5 6 9 30 0\n"
        "[Solid_Material]\n[material_id] [E1] [E2] [E3] [G12] [G13] [G23] [nu12] [nu13] [nu23] [rho]\n"
        "9 100 10 10 5 5 4 0.3 0.3 0.25 1000\n")
    meshes = parse_section_mesh_2d(str(path), {})
    m = meshes[4]
    assert m.properties()["A"] == pytest.approx(0.5)
    assert m.theta == [30.0] and m.materials[9].E1 == 100.0


def test_inverted_elements_are_refused():
    X = NODES["Q8"][[1, 0, 3, 2, 4, 7, 6, 5]]               # clockwise
    with pytest.raises(ValueError, match="inverted"):
        SectionMesh(X, [np.arange(8)], ["Q8"], [1], [0.0], [0.0], {1: SolidMaterial.isotropic(1.0, 0.3)})


def test_wall_junctions_are_tied():
    sec, lams = _i_section()
    m = SectionMesh.from_thin_walled(sec, lams, elements_along=6, junctions="tie")
    # the web (listed last) meets the flanges at points 2 and 5: its end-edge nodes are tied
    # into the flange strips, the one on the flange's mid-line node too, as it does not move
    # with it when a ply thickness changes (SM-003, #155)
    assert len(m.ties) == 2 * (2 * 4 + 1)
    for n, row in m.ties.items():
        assert sum(c for _, c in row) == pytest.approx(1.0)
        assert all(mm not in m.ties for mm, _ in row)
        p = sum(c * m.nodes[mm] for mm, c in row)
        # inside the flange the tie reproduces the node's position
        if abs(abs(m.nodes[n][1]) - 0.15) <= 4e-3:
            np.testing.assert_allclose(p, m.nodes[n], atol=1e-12)


def _l_section():
    """An L of two walls with different thicknesses: its corner cannot be mitred."""
    pts = {1: (0.1, 0.0), 2: (0.0, 0.0), 3: (0.0, 0.15)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2)]
    lams = {1: WallLaminate([Ply(CFRP, 1e-3, a) for a in (0, 45, -45, 0, 0, -45, 45, 0)]),
            2: WallLaminate([Ply(CFRP, 1e-3, a) for a in (45, -45, -45, 45)])}
    return MidlineGeometry(pts, walls), lams


def _two_cell_box():
    """A box with a middle web: four mitred corners and two T-junctions."""
    pts = {1: (-0.2, -0.05), 2: (0.0, -0.05), 3: (0.2, -0.05), 4: (0.2, 0.05), 5: (0.0, 0.05), 6: (-0.2, 0.05)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 5, 1), MidlineWall(5, 5, 6, 1),
             MidlineWall(6, 6, 1, 1), MidlineWall(7, 2, 5, 2)]
    lams = {1: WallLaminate([Ply(CFRP, 1e-3, a) for a in (45, -45, -45, 45)]),
            2: WallLaminate([Ply(CFRP, 1e-3, a) for a in (0, 90, 90, 0)])}
    return MidlineGeometry(pts, walls), lams


@pytest.mark.parametrize("make", [_i_section, _l_section, _two_cell_box])
def test_auto_junctions_need_no_ties(make):
    """With ``junctions="auto"`` webs stand on the flange's face, two-wall corners are mitred, and
    at a corner that cannot be mitred (different thicknesses) the first wall runs on and the
    other stands on it."""
    sec, lams = make()
    assert not SectionMesh.from_thin_walled(sec, lams, elements_along=6).ties


def test_tie_junctions_pin_corner_nodes():
    """The old meshing (``junctions="tie"``) pins the part of a corner's end edge outside the
    master strip to the strip's end."""
    sec, lams = _l_section()
    m = SectionMesh.from_thin_walled(sec, lams, elements_along=6, junctions="tie")
    off = [n for n, row in m.ties.items()
           if np.linalg.norm(sum(c * m.nodes[mm] for mm, c in row) - m.nodes[n]) > 1e-6]
    assert len(off) == 4


def test_mitre_junctions_refuse_a_t_junction():
    sec, lams = _i_section()
    with pytest.raises(ValueError, match="cannot be mitred"):
        SectionMesh.from_thin_walled(sec, lams, junctions="mitre")


def test_laminate_offset_moves_the_strip():
    """A laminate with an offset (a spar cap stacked on a skin) is meshed where its plies are:
    the strip runs from ``offset - h/2`` to ``offset + h/2`` along the wall normal."""
    sec, lams = _i_section()
    flange = lams[1]
    # flanges offset 2 mm towards the web: the top ones down, the bottom ones up (their
    # normals, z x s, point +z for walls running along +y)
    down = WallLaminate(list(flange.plies), offset=-2e-3)
    up = WallLaminate(list(flange.plies), offset=2e-3)
    walls = [MidlineWall(1, 1, 2, 3), MidlineWall(2, 2, 3, 3), MidlineWall(3, 4, 5, 4), MidlineWall(4, 5, 6, 4), MidlineWall(5, 5, 2, 2)]
    pts = {1: (-0.075, 0.15), 2: (0.0, 0.15), 3: (0.075, 0.15), 4: (-0.075, -0.15), 5: (0.0, -0.15), 6: (0.075, -0.15)}
    shifted = MidlineGeometry(pts, walls)
    m0 = SectionMesh.from_thin_walled(sec, lams, elements_along=6)
    m = SectionMesh.from_thin_walled(shifted, {2: lams[2], 3: down, 4: up}, elements_along=6)
    for mesh, outer, inner in ((m0, 0.154, 0.146), (m, 0.152, 0.144)):
        flanges = mesh.nodes[np.abs(mesh.nodes[:, 0]) > 0.01]
        assert np.abs(flanges[:, 1]).max() == pytest.approx(outer, abs=1e-12)
        assert np.abs(flanges[:, 1]).min() == pytest.approx(inner, abs=1e-12)
        # the web runs between the flanges' inner faces
        assert mesh.properties()["A"] == pytest.approx(0.15 * 2 * 8e-3 + 2 * inner * 4e-3, rel=1e-10)


# ------------------------------------------------------------------ a stack thicker than its turn (SM-004, #187)
def _rounded_box(plies=12, t=1e-3, rho=3e-3, n_arc=4):
    """A 200 x 100 mm box, one laminate, its (+y, +z) corner rounded to ``rho`` in ``n_arc``
    walls: a closed run of mitred walls whose stack (12 mm) is deeper than the corner's
    radius, as a thick trailing-edge stack is at a blunt trailing edge."""
    c = np.array([0.1 - rho, 0.05 - rho])
    arc = [c + rho * np.array([np.cos(a), np.sin(a)]) for a in np.linspace(0.0, np.pi / 2, n_arc + 1)]
    P = [np.array([-0.1, -0.05]), np.array([0.1, -0.05])] + arc + [np.array([-0.1, 0.05])]
    n = len(P)
    walls = [MidlineWall(i + 1, i + 1, i + 2 if i + 1 < n else 1, 1) for i in range(n)]
    lam = WallLaminate([Ply(CFRP, t, a) for a in ([0, 45, -45, 90] * 3)[:plies]])
    return MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(P)}, walls), {1: lam}, np.array(P)


def _shoelace(Q):
    return 0.5 * float(np.sum(Q[:, 0] * np.roll(Q[:, 1], -1) - np.roll(Q[:, 0], -1) * Q[:, 1]))


def _band_area(P, d):
    """Exact area of the band of half-depth ``d`` about the convex counter-clockwise polygon
    ``P``: its mitred outer offset less its inner parallel polygon (the half-planes of the
    edges moved in by ``d``)."""
    T = np.roll(P, -1, axis=0) - P
    T /= np.linalg.norm(T, axis=1)[:, None]
    N = np.column_stack([-T[:, 1], T[:, 0]])                 # inward
    outer = np.array([P[i] - d * (N[i - 1] + N[i]) / (1.0 + N[i - 1] @ N[i]) for i in range(len(P))])
    inner = [np.array(v, float) for v in ((-1, -1), (1, -1), (1, 1), (-1, 1))]
    for p, nv in zip(P, N):
        clipped = []
        for a, b in zip(inner, inner[1:] + inner[:1]):
            fa, fb = (a - p) @ nv - d, (b - p) @ nv - d
            if fa >= 0.0:
                clipped.append(a)
            if fa * fb < 0.0:
                clipped.append(a + fa / (fa - fb) * (b - a))
        inner = clipped
    return _shoelace(outer) - _shoelace(np.array(inner))


def test_a_stack_thicker_than_its_turn_fills_the_turn():
    """The rounded corner's mitre lines cross 3 mm inside a 12 mm stack. The strips used to
    fold over each other there (inverted elements, SM-004); now each row follows its offset
    with the loop cut off, so the band is covered once: the area converges to the exact
    band's from below (straight element edges cut the inner face's corner) and never
    exceeds it, as a folded or doubly counted mesh would."""
    sec, lams, P = _rounded_box()
    err = []
    for along in (2, 4, 8):
        m = SectionMesh.from_thin_walled(sec, lams, elements_along=along)   # Jacobians checked
        err.append(m.properties()["A"] / _band_area(P, 6e-3) - 1.0)
    assert all(e < 0.0 for e in err)
    assert -err[2] < 1e-3 and err[0] < err[1] < err[2]


def test_a_filled_turn_leaves_the_other_walls_alone():
    """Only the walls of the turn are re-placed: a box with the corner cut square meshes its
    other walls on the same nodes."""
    sec, lams, P = _rounded_box()
    m = SectionMesh.from_thin_walled(sec, lams, elements_along=4)
    straight = SectionMesh.from_thin_walled(MidlineGeometry(
        {1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)},
        [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]),
        lams, elements_along=4)
    left = lambda mesh: mesh.nodes[mesh.nodes[:, 0] < -0.09]                      # noqa: E731
    np.testing.assert_allclose(np.unique(left(m).round(12), axis=0), np.unique(left(straight).round(12), axis=0),
                               atol=1e-12)


def test_a_filled_turn_moves_with_its_ply_thicknesses():
    """The nodes' velocities in the filled turn are those of the mesh rebuilt with the ply
    changed, as everywhere else (ply-thickness sensitivities need them)."""
    sec, lams, _ = _rounded_box()
    m = SectionMesh.from_thin_walled(sec, lams, elements_along=4)
    for ply in (0, 7):
        h = 1e-7

        def rebuilt(dt):
            changed = WallLaminate([Ply(CFRP, 1e-3 + (dt if k == ply else 0.0), a)
                                    for k, a in enumerate([0, 45, -45, 90] * 3)])
            return SectionMesh.from_thin_walled(sec, {1: changed}, elements_along=4).nodes

        np.testing.assert_allclose((rebuilt(h) - rebuilt(-h)) / (2 * h), m.velocities[(1, ply)], atol=1e-5)


def _blunt_edge(edge, t, plies):
    """A closed section 1 m long and 0.2 m high whose two flat skins run down to a blunt edge of height ``edge``,
    all of one glass laminate of thickness ``t`` drawn on its outer face."""
    x = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.88, 0.94, 0.98, 1.0])
    P = np.column_stack([x, np.interp(x, [0.4, 1.0], [-0.1, -0.5 * edge])])
    P = np.vstack([P, P[::-1] * [1, -1]])
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % len(P) + 1, 1) for i in range(len(P))]
    glass = WallLaminate.isotropic(40e9, 0.3, t / plies).lcm_plies
    return MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(P)}, walls), WallLaminate(plies * list(glass), offset=0.5 * t), P


@pytest.mark.parametrize("edge, t, plies, along", [(0.03, 0.04, 1, 1), (0.03, 0.04, 1, 8), (0.01, 0.02, 1, 2)])
def test_a_blunt_edge_shorter_than_its_stack_is_meshed(edge, t, plies, along):
    """The kink where a row's loop was cut off fell inside an element's side, pulled the side's middle node off
    its line, and the element was refused as inverted (SM-052). The mesh now has the ring's exact area,
    and the stiffness of the same section and columns in four thinner rows, whose elements never folded."""
    g, lam, P = _blunt_edge(edge, t, plies)
    m = SectionMesh.from_thin_walled(g, {1: lam}, elements_along=along)
    thin = _blunt_edge(edge, t, 4)[1]
    K, ref = (np.linalg.inv(SolidSectionAnalysis(x).stiffness) for x in
              (m, SectionMesh.from_thin_walled(g, {1: thin}, elements_along=along)))
    np.testing.assert_allclose(m.properties()["A"], _shoelace(P) - _shoelace(_inner(P, t)), rtol=1e-4)
    np.testing.assert_allclose(np.diag(K), np.diag(ref), rtol=5e-3)
    np.testing.assert_allclose(m.velocities[(1, 0)], _node_rates(g, lam, along), atol=1e-5)


@pytest.mark.parametrize("edge, t, plies, along", [(0.03, 0.04, 2, 4), (0.03, 0.04, 8, 2), (0.01, 0.02, 6, 8), (0.02, 0.02, 3, 4)])
def test_a_blunt_edge_leaves_no_element_inverted_at_a_corner(edge, t, plies, along):
    """These meshes had elements in order at every integration point and turned inside out at a corner (SM-055)."""
    g, lam, _ = _blunt_edge(edge, t, plies)
    m = SectionMesh.from_thin_walled(g, {1: lam}, elements_along=along)
    least = min(np.linalg.det(shape("Q8", a, b)[1] @ m.nodes[conn]) for conn in m.elements for a in (-1, 1) for b in (-1, 1))
    assert least > 0.0


def test_an_element_turned_inside_out_at_a_corner_is_named():
    """A mesh of anyone's making, in order at every integration point and inside out at one corner."""
    square = np.array([[0, 0], [1, 0], [1, 1], [0, 1], [.5, 0], [1, .5], [.5, 1], [0, .5]], dtype=float)
    bent = square.copy()
    bent[4] = [0.22, 0.0]                                    # a middle node nearer than a quarter of the side to the corner
    steel = {1: SolidMaterial.isotropic(200e9, 0.3)}
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        SectionMesh(square, [np.arange(8)], ["Q8"], [1], [0.0], [0.0], steel)
    with pytest.warns(UserWarning, match="elements 0 are turned inside out at a corner"):
        SectionMesh(bent, [np.arange(8)], ["Q8"], [1], [0.0], [0.0], steel)


def _inner(P, d):
    """The convex polygon that lies ``d`` inside every edge of the convex counter-clockwise polygon ``P``."""
    out = [np.array(p) for p in P]
    for a, b in zip(P, np.roll(P, -1, axis=0)):
        n = np.array([a[1] - b[1], b[0] - a[0]]) / np.linalg.norm(b - a)
        side = [float((q - a) @ n) - d for q in out]
        kept = []
        for q, r, f, h in zip(out, out[1:] + out[:1], side, side[1:] + side[:1]):
            kept += [q] if f >= 0.0 else []
            kept += [q + f / (f - h) * (r - q)] if f * h < 0.0 else []
        out = kept
    return np.array(out)


def _node_rates(g, lam, along, h=1e-7):
    """How the nodes move with the thickness of a one-ply laminate, by rebuilding the mesh."""
    def nodes(dt):
        ply = WallLaminate.isotropic(40e9, 0.3, lam.thickness + dt).lcm_plies
        return SectionMesh.from_thin_walled(g, {1: WallLaminate(ply, offset=lam.offset)}, elements_along=along).nodes
    return (nodes(h) - nodes(-h)) / (2 * h)


def test_a_fold_at_the_end_of_an_open_run_is_refused():
    """Where the stack folds on the last wall of an open run, the strips there cannot be
    re-placed between uncrossed mitre lines: the mesher refuses and names the walls."""
    pts = {1: (0.0, 0.0), 2: (0.1, 0.0), 3: (0.1, 0.002)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)]
    lam = WallLaminate([Ply(CFRP, 1e-3, 0.0) for _ in range(12)])
    with pytest.raises(ValueError, match=r"walls \[1, 2\].*thicker than the turn"):
        SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=2)


def _stepped_box(panels_first):
    """A box of 18 mm panels that carry on into 72 mm caps, with two sandwich webs on the caps."""
    from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
    cap = card_from_constants(114e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
    panel = card_from_constants(25e9, 12e9, 6e9, 0.4, 4e9, 4e9, 1900.0)
    face = card_from_constants(12e9, 12e9, 10e9, 0.45, 4e9, 4.2e9, 1900.0)
    core = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
    a, h, yc, yw = 1.0, 0.33, 0.25, 0.15
    points = {1: (-a, -h), 2: (-yc, -h), 3: (-yw, -h), 4: (yw, -h), 5: (yc, -h), 6: (a, -h),
              7: (a, h), 8: (yc, h), 9: (yw, h), 10: (-yw, h), 11: (-yc, h), 12: (-a, h)}
    panels = [(1, 2, 1), (5, 6, 1), (7, 8, 1), (11, 12, 1)]
    caps = [(2, 3, 2), (3, 4, 2), (4, 5, 2), (8, 9, 2), (9, 10, 2), (10, 11, 2)]
    webs = [(3, 10, 3), (4, 9, 3)]
    walls = (panels + caps if panels_first else caps + panels) + webs
    laminates = {1: WallLaminate([make_ply(panel, 0.018, 0.0)], offset=0.009),
                 2: WallLaminate([make_ply(cap, 0.072, 0.0)], offset=0.036),
                 3: WallLaminate([make_ply(face, 0.0009, 0.0), make_ply(core, 0.02, 0.0), make_ply(face, 0.0009, 0.0)])}
    return MidlineGeometry(points, [MidlineWall(i + 1, *w) for i, w in enumerate(walls)]), laminates


def test_a_thin_wall_listed_first_does_not_hold_the_end_of_the_thicker_wall_it_carries_on_into():
    """SM-023 (#391): with the panel as master, the cap's end face beyond the panel was pinned
    to the panel's corner, and the section was 30 % too stiff in flapwise shear with 6
    elements along a wall and 43 % with 12. The thicker wall is the master whichever is listed
    first, so the listing order and the mesh size no longer matter."""
    def compliance(panels_first, along, rows):
        mesh = SectionMesh.from_thin_walled(*_stepped_box(panels_first), elements_along=along, rows_per_ply=rows)
        assert mesh.ties
        from anisotropic_section_model.solid import SolidSectionAnalysis
        return np.diag(np.linalg.inv(SolidSectionAnalysis(mesh).stiffness))

    coarse = compliance(True, 6, 1)
    np.testing.assert_allclose(coarse, compliance(False, 6, 1), rtol=2e-3)
    np.testing.assert_allclose(coarse, compliance(True, 12, 2), rtol=1e-2)
