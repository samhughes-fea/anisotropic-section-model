"""Walls whose laminate changes along them (``solid.WallMesh.from_thin_walled(ramps=)``, R2 section 3.18)."""

from dataclasses import replace

import numpy as np
import pytest
from test_wall_mesh_curved import ALU, COLD, T300

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import make_ply

W, H, THIN, THICK = 0.4, 0.2, 4e-3, 12e-3
#: the caps are thin up to -0.1 m, thicken to 0.05 m and are thick from there to the web
START, END = -0.1, 0.05


def inside(card, thickness, angles):
    """A laminate on the inner side of its line."""
    return WallLaminate([make_ply(card, thickness / len(angles), a) for a in angles], offset=0.5 * thickness)


def box(card, angles, faces=None, steps=1):
    """A box drawn by its outer face whose two caps thicken, and its walls."""
    points = [(-W / 2, -H / 2), (START, -H / 2), (END, -H / 2), (W / 2, -H / 2),
              (W / 2, H / 2), (END, H / 2), (START, H / 2), (-W / 2, H / 2)]
    ids = [1, 1, 2, 1, 3, 3, 1, 1]                             # the second ramp is drawn from thick to thin
    geo = MidlineGeometry(dict(enumerate(points, 1)), [MidlineWall(i + 1, i + 1, (i + 1) % 8 + 1, k) for i, k in enumerate(ids)])
    thin, thick = inside(card, THIN, angles), inside(card, THICK, angles)
    return geo, {1: thin, 2: thick, 3: thick}, {2: thick, 6: thin}


def solid(card, angles, along=8):
    """The 2D mesh of the same box: that of thin walls, with its height mapped between the caps' inner faces."""
    geo, laminates, _ = box(card, angles)
    geo = MidlineGeometry(geo.points, [MidlineWall(w.wall_id, w.start, w.end, 1) for w in geo.walls])
    mesh = SectionMesh.from_thin_walled(geo, {1: laminates[1]}, elements_along=along, rows_per_ply=2)
    y, z = mesh.nodes.T
    t = np.interp(y, [START, END], [THIN, THICK])
    depth = H / 2 - np.abs(z)                                   # from the outer face
    moved = np.where(depth < THIN, depth * t / THIN, H / 2 - (H / 2 - depth) * (H / 2 - t) / (H / 2 - THIN))
    return replace(mesh, nodes=np.column_stack([y, np.sign(z) * (H / 2 - moved)]))


CASES = {"aluminium": (ALU, (0, 0)), "[20/-20]": (T300, (20, -20)), "20": (T300, (20, 20))}


@pytest.fixture(scope="module", params=list(CASES))
def pair(request):
    geo, laminates, ramps = box(*CASES[request.param])
    mesh = WallMesh.from_thin_walled(geo, laminates, ramps=ramps, corners="straining", junctions="faces")
    return SolidSectionAnalysis(mesh), SolidSectionAnalysis(solid(*CASES[request.param], along=16))


def test_a_box_whose_caps_thicken_is_the_solid_section(pair):
    """Shear and torsion are as close as for a box of equal walls 12 mm thick: the corners cost them that."""
    walls, ref = (1.0 / np.diag(np.linalg.inv(an.stiffness)) for an in pair)
    assert walls[:3] == pytest.approx(ref[:3], rel=0.02)
    assert walls[3:] == pytest.approx(ref[3:], rel=0.04)


def test_a_cooled_box_whose_caps_thicken_and_its_slowest_modes(pair):
    a, b = (an.hygrothermal(COLD).free_strains for an in pair)
    # the bending in strain over the box's depth
    assert (np.abs(a - b)[:3] * [1.0, H, H]).max() < 0.025 * np.abs(b[:3]).max()
    slow = [min(abs(m.lam.real) for m in SectionSpectrum(an, n_modes=6).modes) for an in pair]
    assert slow[0] == pytest.approx(slow[1], rel=0.05)


def strips(angles, one_sided, n=40, thick=12e-3):
    """A flat strip 0.2 m wide that thickens from 4 to 12 mm: walls and a 2D mesh."""
    geo = MidlineGeometry({1: (0.0, 0.0), 2: (0.2, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    a, b = (WallLaminate([make_ply(T300, t / len(angles), x) for x in angles], offset=one_sided * t / 2) for t in (THIN, thick))
    ref = SectionMesh.from_thin_walled(geo, {1: a}, elements_along=n, rows_per_ply=4)
    y, z = ref.nodes.T
    ref = replace(ref, nodes=np.column_stack([y, z * (1.0 + (thick / THIN - 1.0) * y / 0.2)]))
    return SolidSectionAnalysis(WallMesh.from_thin_walled(geo, {1: a}, ramps={1: b}, elements_along=6)), SolidSectionAnalysis(ref)


@pytest.mark.parametrize("one_sided", [0.0, 1.0])
@pytest.mark.parametrize("angles", [(0,), (20,), (45, -45, -45, 45), (20, -20)], ids=str)
def test_a_strip_that_thickens_is_the_solid_strip(angles, one_sided):
    """Bending, shear and torsion of a wall alone, exact but for what the plies do at the 2D mesh's free edges."""
    a, b = strips(angles, one_sided)
    got, ref = (np.diag(np.linalg.inv(an.stiffness)) for an in (a, b))
    assert got == pytest.approx(ref, rel=1.5e-3 if len(angles) == 1 else 0.02)


def test_drawn_the_other_way_and_cut_in_pieces():
    """A ramp from thick to thin, and one in two walls with the laminate half way between them."""
    two = {1: (0.0, 0.0), 2: (0.2, 0.0)}
    thin, middle, thick = (inside(T300, t, (20, -20)) for t in (THIN, 0.5 * (THIN + THICK), THICK))
    back = MidlineGeometry(two, [MidlineWall(1, 2, 1, 1)])
    # drawn the other way the stack is the mirror image, on the line's other side
    turned = {t: WallLaminate([make_ply(T300, t / 2, a) for a in (20, -20)], offset=-0.5 * t) for t in (THIN, THICK)}
    halves = MidlineGeometry({**two, 3: (0.1, 0.0)}, [MidlineWall(1, 1, 3, 1), MidlineWall(2, 3, 2, 2)])
    K = [SolidSectionAnalysis(mesh).stiffness for mesh in (
        WallMesh.from_thin_walled(MidlineGeometry(two, [MidlineWall(1, 1, 2, 1)]), {1: thin}, ramps={1: thick}, elements_along=4),
        WallMesh.from_thin_walled(back, {1: turned[THICK]}, ramps={1: turned[THIN]}, elements_along=4),
        WallMesh.from_thin_walled(halves, {1: thin, 2: middle}, ramps={1: middle, 2: thick}, elements_along=2))]
    for other in K[1:]:
        assert np.abs(other - K[0]).max() < 1e-6 * np.abs(K[0]).max()


def test_a_strip_that_tapers_along_the_beam_too():
    """The whole strip grows by a tenth of its size per metre."""
    walls, ref = strips((20,), 1.0)
    rates = walls.mesh.taper_rates({1: (0.0, 0.0), 2: (0.02, 0.0)}, {1: 0.1})
    np.testing.assert_allclose(rates, 0.1 * walls.mesh.nodes, atol=1e-15)
    a, b = (SolidSectionAnalysis(an.mesh, taper_rates=V).stiffness - an.stiffness
            for an, V in ((walls, rates), (ref, 0.1 * ref.mesh.nodes)))
    scale = np.sqrt(np.outer(np.diag(ref.stiffness), np.diag(ref.stiffness)))
    assert np.abs((a - b) / scale).max() < 0.03 * np.abs(b / scale).max()


def test_what_ramps_refuse():
    geo, laminates, ramps = box(ALU, (0, 0))
    with pytest.raises(ValueError, match="does not have"):
        WallMesh.from_thin_walled(geo, laminates, ramps={99: laminates[1]})
    with pytest.raises(ValueError, match="same order"):
        WallMesh.from_thin_walled(geo, laminates, ramps={2: inside(ALU, THICK, (0, 0, 0))})
