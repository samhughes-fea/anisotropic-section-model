"""Shear-deformable walls whose section changes along the beam (``solid.WallMesh``, R2 section
3.15), against the 2D mesh of the same tapered section."""

import numpy as np
import pytest
from laminate_constitutive_model import create_default_library

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid import wall_joints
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
