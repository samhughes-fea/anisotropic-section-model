"""Ply-thickness derivatives with a face of the laminate held (``LayupParameter.fixed_surface``, #450).

A blade built again with a thicker skin or cap ply keeps its outer mould line, so the stack's
mid-plane moves inward by half the change. ``fixed_surface="top"`` gives that derivative;
the default holds the laminate's ``offset``. The derivatives of every geometry, wall law, load
and GBT matrix with a face held are in ``test_thin_walled_derivatives``; here are the blade cut
itself, the terms that file leaves out, walls that end at faces, 2D meshes of the walls and
shear-deformable walls.
"""

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh, solid_section_derivative
from anisotropic_section_model.solid.taper import solid_section_taper, solid_taper_derivative
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _section_derivative

GLASS = card_from_constants(E1=39e9, E2=8.6e9, G12=3.8e9, nu12=0.28, G13=3.8e9, G23=3.0e9, rho=1900.0)
CARBON = card_from_constants(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, rho=1550.0)
RATE = {"mid-plane": 0.0, "top": -0.5, "bottom": 0.5}
#: caps (1) stacked on a skin inside the wall line, webs (2) on it
STACKS = {1: [(CARBON, 6e-3, 0.0), (GLASS, 1e-3, 45.0), (GLASS, 1e-3, -45.0)], 2: [(GLASS, 2e-3, 45.0), (GLASS, 2e-3, -45.0)]}
OFFSET = {1: -3e-3, 2: 0.0}


def _box(scale=1.0):
    # clockwise in the engine's (y, z), so every wall's normal points out of the box
    P = {1: (-0.15, -0.1), 2: (-0.15, 0.1), 3: (0.15, 0.1), 4: (0.15, -0.1)}
    return MidlineGeometry({k: (scale * y, scale * z) for k, (y, z) in P.items()},
                           [MidlineWall(w, w, w % 4 + 1, 1 if w in (2, 4) else 2) for w in range(1, 5)])


def _laminates(param=None, h=0.0):
    out = {}
    for lid, stack in STACKS.items():
        own = param is not None and param.laminate_id == lid
        plies = [make_ply(m, t + (h if own and j == param.ply else 0.0), a) for j, (m, t, a) in enumerate(stack)]
        out[lid] = WallLaminate(plies, offset=OFFSET[lid] + (RATE[param.fixed_surface] * h if own else 0.0))
    return out


def _difference(value, h):
    v = [np.asarray(value(m * h), dtype=float) for m in (-2, -1, 1, 2)]
    return (v[0] - 8.0 * v[1] + 8.0 * v[2] - v[3]) / (12.0 * h)


def _eighth_order(value, h):
    """For a step long enough to drown the rounding of a 2D section's tapered solves, which differs between machines."""
    return sum(c * (value(k * h) - value(-k * h)) for k, c in ((1, 672.0), (2, -168.0), (3, 32.0), (4, -3.0))) / (840.0 * h)


def _close(d, fd, rtol):
    d, fd = np.asarray(d, dtype=float), np.asarray(fd, dtype=float)
    assert np.abs(fd).max() > 0.0
    assert np.abs(d - fd).max() <= rtol * np.abs(fd).max(), np.abs(d - fd).max() / np.abs(fd).max()


def test_the_parameter_names_the_surface_it_keeps():
    p = LayupParameter(1, 0, "thickness")
    assert p.fixed_surface == "mid-plane" and p.label == "L1.p1.thickness"
    assert LayupParameter(1, 0, "thickness", "top").label == "L1.p1.thickness@top"
    assert LayupParameter(1, 0, "angle", "top").label == "L1.p1.angle"
    with pytest.raises(ValueError, match="fixed_surface"):
        LayupParameter(1, 0, "thickness", "outer")


@pytest.mark.parametrize("param", [LayupParameter(1, 0, "thickness", "top"), LayupParameter(2, 1, "thickness", "bottom")],
                         ids=lambda p: p.label)
def test_benscoter_and_second_order_terms(param):
    def analysis(h=0.0):
        return ThinWalledSectionAnalysis(_box(), _laminates(param, h))

    d = _section_derivative(analysis(), param, True, True)
    h = 1e-6
    _close(d.stiffness, _difference(lambda e: analysis(e).stiffness, h), 1e-6)
    _close(d.benscoter_stiffness, _difference(lambda e: analysis(e).benscoter_stiffness, h), 1e-6)
    _close(d.warping_inertia, _difference(lambda e: analysis(e).warping_inertia, h), 1e-6)
    _close(d.geometric_terms, _difference(lambda e: analysis(e).geometric_terms, h), 1e-6)


def test_only_the_whole_taper_sees_the_surface():
    """The rigid section's coupling goes with the walls' axial stiffness, which has no reference surface. The whole one
    bends the walls, and does."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import section_derivative
    from anisotropic_section_model.thin_walled.taper import section_taper

    taper = section_taper(_box(1.01), _box(0.99), _laminates(), 0.1)
    param, middle = LayupParameter(1, 0, "thickness", "top"), LayupParameter(1, 0, "thickness")
    d, d0 = (section_derivative(ThinWalledSectionAnalysis(_box(), _laminates()), p, taper=taper).taper for p in (param, middle))
    _close(d.coupling, _difference(
        lambda e: section_taper(_box(1.01), _box(0.99), _laminates(param, e), 0.1).coupling, 1e-6), 1e-8)
    np.testing.assert_array_equal(d.coupling, d0.coupling)
    _close(d.matrix(), _difference(
        lambda e: section_taper(_box(1.01), _box(0.99), _laminates(param, e), 0.1).matrix(), 1e-5), 1e-6)
    assert np.abs(d.matrix() - d0.matrix()).max() > 1e-3 * np.abs(d.matrix()).max()


@pytest.mark.parametrize("surface", ["top", "bottom"])
def test_walls_that_end_at_faces(surface):
    """Holding the caps' outer face moves their inner one by the whole change, and the webs' ends with it."""
    param = LayupParameter(1, 0, "thickness", surface)

    def analysis(h=0.0):
        return ThinWalledSectionAnalysis(_box(), _laminates(param, h), junctions="faces")

    d = _section_derivative(analysis(), param, False, False)
    _close(d.stiffness, _difference(lambda e: analysis(e).stiffness, 1e-6), 1e-6)


@pytest.mark.parametrize("lid, surface", [(1, "top"), (2, "bottom")])
def test_a_2d_mesh_of_the_walls_keeps_the_surface(lid, surface, monkeypatch):
    monkeypatch.setattr("anisotropic_section_model.solid.taper._SLOPE", 2e-2)      # with the long step below, keeps rounding out
    param = LayupParameter(lid, 0, "thickness", surface)

    def mesh(h=0.0, scale=1.0):
        return SectionMesh.from_thin_walled(_box(scale), _laminates(param, h), elements_along=4, fixed_surfaces={lid: surface})

    base = mesh()
    assert base.fixed_surfaces == {1: "mid-plane", 2: "mid-plane", lid: surface}
    h = 1e-6
    _close(base.velocities[lid, 0], _difference(lambda e: mesh(e).nodes, h), 1e-7)
    d = solid_section_derivative(SolidSectionAnalysis(base), param)
    _close(d.stiffness, _difference(lambda e: _solid_stiffness(mesh(e)), h), 1e-5)
    taper = solid_section_taper(mesh(scale=1.01), mesh(scale=0.99), 0.1)
    _close(solid_taper_derivative(taper, param).matrix(), _eighth_order(
        lambda e: solid_section_taper(mesh(e, 1.01), mesh(e, 0.99), 0.1).matrix(), 1e-4), 1e-5)


@pytest.mark.parametrize("junctions", ["points", "faces"])
@pytest.mark.parametrize("surface", ["top", "bottom"])
def test_shear_deformable_walls_keep_the_surface(surface, junctions):
    """The derivative is that of the walls drawn anew, stack and offset, with that surface held."""
    param = LayupParameter(1, 0, "thickness", surface)

    def mesh(h=0.0):
        return WallMesh.from_thin_walled(_box(), _laminates(param, h), elements_along=2, junctions=junctions)

    an = SolidSectionAnalysis(mesh())
    d = solid_section_derivative(an, param).stiffness
    _close(d, _difference(lambda e: _solid_stiffness(mesh(e)), 2e-6), 1e-6)
    centred = solid_section_derivative(an, LayupParameter(1, 0, "thickness")).stiffness
    assert abs(d[5, 5] / centred[5, 5] - 1.0) > 0.1


def test_a_side_with_a_face_held_moves_the_walls_it_meets():
    """``EA`` with a ply of the box's sides: with ``junctions="faces"`` the caps' lengths follow, as on the 2D mesh."""
    def rate(mesh, surface):
        d = solid_section_derivative(SolidSectionAnalysis(mesh), LayupParameter(2, 0, "thickness", surface)).stiffness
        return d[2, 2] / _solid_stiffness(mesh)[2, 2]

    walls = WallMesh.from_thin_walled(_box(), _laminates(), junctions="faces")
    solid = {s: SectionMesh.from_thin_walled(_box(), _laminates(), elements_along=4, fixed_surfaces={2: s}) for s in RATE}
    for s in ("top", "bottom"):
        moved = [rate(walls, s) - rate(walls, "mid-plane"), rate(solid[s], s) - rate(solid["mid-plane"], "mid-plane")]
        assert moved[0] == pytest.approx(moved[1], rel=0.15)


def _solid_stiffness(mesh):
    """The mesh's stiffness in frame B, as the derivative is given."""
    from anisotropic_section_model.axes import from_engine

    return from_engine(SolidSectionAnalysis(mesh).stiffness)


def test_a_2d_mesh_that_keeps_another_surface_is_refused():
    top = LayupParameter(1, 0, "thickness", "top")
    centred = SectionMesh.from_thin_walled(_box(), _laminates(), elements_along=2)
    with pytest.raises(ValueError, match="keeps its mid-plane in place"):
        solid_section_derivative(SolidSectionAnalysis(centred), top)
    centred.fixed_surfaces = None                       # a mesh read from a file, or the geometry kernel's
    with pytest.raises(ValueError, match="does not say"):
        solid_section_derivative(SolidSectionAnalysis(centred), top)
    with pytest.raises(ValueError, match="fixed_surfaces"):
        SectionMesh.from_thin_walled(_box(), _laminates(), fixed_surfaces={1: "outer"})


# ------------------------------------------------------------------------- a blade cut, built again
def _layered_section(kind=None, h=0.0):
    """A blade cut's section from ``laminate_for``, ply 1 of every ``kind`` of layer thicker by ``h``."""
    pytest.importorskip("implicit_geometry_kernel.blade")
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station, blade
    from laminate_constitutive_model import Laminate

    from anisotropic_section_model import ThinWalledSection

    af = Airfoil.naca4("0024")
    geo = BladeGeometry([Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 4.0)], "2D-F-LC-0R", 0.003, pitch_axis=0.3,
                        spar_cap_thickness=0.008, shear_web_thickness=0.002, web_positions=(0.18, 0.48),
                        trailing_edge="pinch")
    jet = blade.probe(blade.BladeField(geo, refine=False), 1.0)
    layup = {"skin": (GLASS, (0, 45, -45, 0)), "cap": (CARBON, (0, 0, 0, 0)), "web": (GLASS, (45, -45, -45, 45))}

    def laminate_for(keys, thicknesses, z):
        plies = []
        for key, t in zip(keys, thicknesses):
            of = "web" if key.startswith("shear_web") else "cap" if "cap" in key else "skin"
            card, angles = layup[of]
            plies += [make_ply(card, t / len(angles) + (h if of == kind and j == 1 else 0.0), float(a))
                      for j, a in enumerate(angles)]
        return Laminate(plies, "+".join(keys))

    return ThinWalledSection.from_layered_cut(jet.cut, jet.layer_assignment([]), laminate_for, thickness_tol=None)


@pytest.fixture(scope="module")
def layered():
    return _layered_section()


@pytest.mark.parametrize("kind", ["skin", "cap", "web"])
def test_a_blade_cut_built_again(layered, kind):
    """The derivatives with ``ThinWalledSection.fixed_surfaces`` add up to the section that
    ``from_layered_cut`` builds with the thicker ply; at a held offset a cap's torsion is 29 % off."""
    an, held = layered.analysis, layered.fixed_surfaces
    assert set(held.values()) == {"top", "mid-plane"}

    def parameters(surfaces):
        for lid, lam in an.laminates.items():
            web, capped = surfaces_of[lid] == "mid-plane", len(lam.plies) == 8
            ply = {"web": 1 if web else None, "cap": 1 if capped else None,
                   "skin": None if web else 5 if capped else 1}[kind]
            if ply is not None:
                yield LayupParameter(lid, ply, "thickness", surfaces[lid])

    surfaces_of = held
    h = 2e-6
    fd = _difference(lambda e: _layered_section(kind, e).analysis.stiffness, h)
    size = np.sqrt(np.outer(np.diag(an.stiffness), np.diag(an.stiffness)))

    def rate(surfaces):
        return sum(_section_derivative(an, p, False, False).stiffness for p in parameters(surfaces))

    right = np.abs((rate(held) - fd) / size).max()
    centred = np.abs((rate({lid: "mid-plane" for lid in held}) - fd) / size).max()
    worst = np.abs(fd / size).max()
    assert right < 1e-6 * worst
    if kind == "web":
        assert centred < 1e-6 * worst
    else:
        assert centred > 1e-2 * worst


def test_other_sections_keep_their_mid_planes_and_mixed_laminates_are_refused():
    from laminate_constitutive_model import Laminate

    from anisotropic_section_model import ThinWalledSection

    lam = Laminate([make_ply(GLASS, 1e-3, 0.0)])
    section = ThinWalledSection.from_segments([((0, 0), (1, 0), lam), ((1, 0), (1, 1), lam), ((1, 1), (0, 0), lam)])
    assert section.fixed_surfaces == {0: "mid-plane"}
    section._wall_surfaces = ("top", "mid-plane", "top")
    with pytest.raises(ValueError, match="laminates of their own"):
        section.fixed_surfaces
