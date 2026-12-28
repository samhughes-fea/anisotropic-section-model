"""Solid sections whose layers end inside a wall: a laminate for each stack of layers
(``SectionMesh.from_kernel(laminate_for=)``, ``solid.from_kernel.kernel_stack_split``).
"""

from __future__ import annotations

import inspect
from dataclasses import replace

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade.skeleton import run_t  # noqa: E402
from implicit_geometry_kernel.mesh import section_solid_mesh  # noqa: E402
from implicit_geometry_kernel.structure import LayerExtent  # noqa: E402
from laminate_constitutive_model import Laminate  # noqa: E402
from scipy.interpolate import CubicSpline  # noqa: E402

from anisotropic_section_model import SolidSection  # noqa: E402
from anisotropic_section_model.solid import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.from_kernel import kernel_layer_split, kernel_stack_split  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import WallLaminate, card_from_constants, make_ply  # noqa: E402

if "extents" not in inspect.signature(section_solid_mesh).parameters:
    pytest.skip("this geometry kernel does not mesh layers that end inside a wall", allow_module_level=True)

GLASS = card_from_constants(38.6e9, 8.27e9, 4.14e9, 0.26, 4.14e9, 3.063e9, rho=1800.0, name="glass")
CARBON = card_from_constants(181e9, 10.3e9, 7.17e9, 0.28, 7.17e9, 3.679e9, rho=1600.0, name="carbon")
H, Z = 0.03, 3.0
SKIN, CAP, WEB = 0.003, 0.008, 0.002
#: each kind's plies: material and angles, innermost first, of equal thickness
BOOK = {"skin": (GLASS, (0, 45, -45)), "cap": (CARBON, (0, 0)), "web": (GLASS, (45, -45)),
        "s0": (GLASS, (0, 45)), "s1": (GLASS, (-45,)), "s2": (CARBON, (0,)), "c0": (CARBON, (0,)), "c1": (CARBON, (0,)),
        "w0": (GLASS, (45,)), "w1": (GLASS, (90,)), "w2": (GLASS, (-45,))}


def entry(key):
    kind = "web" if key.startswith("shear_web") else "cap" if key.startswith("spar_cap") else key.split("_")[0]
    return BOOK[kind]


def laminate_for(keys, thicknesses, z):
    assert z == Z
    plies = []
    for key, t in zip(keys, thicknesses):
        card, angles = entry(key)
        plies += [make_ply(card, t / len(angles), a) for a in angles]
    return Laminate(plies)


@pytest.fixture(scope="module")
def cut():
    af = Airfoil.naca4("0024")
    stations = [Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)]
    return BladeGeometry(stations, "2D-F-LC-0R", SKIN, CAP, WEB, pitch_axis=0.3, trailing_edge="pinch").section_at(Z)


def runs(cut):
    graph = cut.shell_graph()
    return graph.loop, graph.webs


def extents_of(cut):
    """``s1`` and ``s2`` end inside skins, ``c0`` inside the caps and ``w1`` inside the webs."""
    loop, webs = runs(cut)
    out = []

    def add(key, run, window, t, position):
        out.append(LayerExtent(f"{key}@{run.name}", run.name, window, t, position=position, layer=key))

    for run in loop:
        add("s0", run, (0.0, 1.0), 0.0014, 12)
        add("s1", run, (0.0, 1.0 if "trailing_edge" in run.name else 0.55), 0.0010, 11)
        add("s2", run, (0.3, 1.0), 0.0006, 10)
        if len(run.layers) > 1:
            add("c1", run, (0.0, 1.0), 0.0040, 1)
            add("c0", run, (0.1, 0.8), 0.0040, 0)
    for run in webs:
        add("w0", run, (0.0, 1.0), 0.0010, 0)
        add("w1", run, (0.3, 0.7), 0.0008, 1)
        add("w2", run, (0.0, 1.0), 0.0010, 2)
    return out


def built(cut, extents, book=laminate_for, **options):
    plain = section_solid_mesh(cut, element_size=H, order=2, regions="walls", extents=extents)
    return section_solid_mesh(cut, element_size=H, order=2, regions="walls", extents=extents,
                              split=kernel_stack_split(plain, book, **options))


@pytest.fixture(scope="module")
def dropped(cut):
    source = built(cut, extents_of(cut))
    return source, SectionMesh.from_kernel(source, laminate_for=laminate_for, origin=cut.offset)


def test_walls_with_no_ending_layer_are_the_per_wall_section(cut):
    walls = {w.label: WallLaminate(laminate_for((w.label,), (w.thickness,), Z).plies) for w in cut.walls}
    source = section_solid_mesh(cut, element_size=H, order=2, regions="walls", split=kernel_layer_split(cut, walls))
    old = SolidSection.from_kernel_mesh(source, walls, origin=cut.offset)
    new = SolidSection.from_kernel_mesh(built(cut, []), laminate_for=laminate_for, origin=cut.offset)
    K, L = old.timoshenko_stiffness(), new.timoshenko_stiffness()
    scale = np.sqrt(np.outer(np.diag(K), np.diag(K)))
    assert np.abs((L - K) / scale).max() < 1e-9
    assert np.allclose(new.mass_matrix(), old.mass_matrix(), rtol=1e-9, atol=1e-9 * old.mass_matrix().max())
    # the same plies are the same design variables, moving the same nodes
    a, b = old.analysis.mesh, new.analysis.mesh
    assert a.labels == b.labels and [t[1] for t in a.plies] == [t[1] for t in b.plies]
    for (lam, ply), V in b.velocities.items():
        e = b.plies.index((lam, ply))
        assert np.allclose(V, a.velocities[a.plies[e]], atol=1e-12)


def band(run, t0, t1, outer, inner, inside):
    """Area of the skin or cap run between two depths below its outer mould line."""
    points = np.asarray(run.points, float)[:, :2]
    curve = CubicSpline(run_t(points), points)
    t = np.linspace(t0, t1, 400)
    at, along = curve(t), curve(t, 1)
    normal = np.column_stack([along[:, 1], -along[:, 0]]) / np.linalg.norm(along, axis=1)[:, None]
    normal *= np.sign(normal[200] @ (at[200] - inside))
    x, y = np.vstack([at + (0.5 * SKIN - outer) * normal, (at + (0.5 * SKIN - inner) * normal)[::-1]]).T
    return 0.5 * abs(float(np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)))


def test_every_plys_area_is_that_of_its_segments(cut, dropped):
    """Skins and caps against the band between the ply's depths, segment by segment, off the
    trailing edge's closing wedge; webs against thickness times length."""
    source, mesh = dropped
    areas = np.asarray(source.element_areas())
    loop, webs = runs(cut)
    inside = np.mean([np.asarray(r.points, float)[:, :2].mean(axis=0) for r in loop], axis=0)
    for run in (*loop, *webs):
        here = sorted((x for x in source.extents if x.host == run.name), key=lambda x: x.position)
        edges = sorted({t for x in here for t in x.t_window(Z)})
        length = np.linalg.norm(np.diff(np.asarray(run.points, float)[:, :2], axis=0), axis=1).sum()
        want: dict = {}
        for t0, t1 in zip(edges[:-1], edges[1:]):
            stack = [x for x in here if x.t_window(Z)[0] <= t0 and t1 <= x.t_window(Z)[1]]
            depth = 0.0
            for x in reversed(stack):
                n = len(entry(x.layer)[1])
                for ply in reversed(range(n)):
                    t = float(x.thickness) / n
                    part = t * length * (t1 - t0) if run in webs else band(run, t0, t1, depth, depth + t, inside)
                    want[x.layer, ply] = want.get((x.layer, ply), 0.0) + part
                    depth += t
        got: dict = {}
        for e in np.flatnonzero([r == run.name for r in source.element_run]):
            at = (mesh.labels[e], mesh.plies[e][1])
            got[at] = got.get(at, 0.0) + areas[e]
        assert set(got) == set(want)
        for (key, ply), area in want.items():
            # a web's end lies inside the skin, short of its mid-line's; the trailing edge closes on
            # its tip; a cap's layers along the whole run end on its slanted end faces
            rel = 0.08 if "trailing_edge" in run.name or (run in webs and key != "w1") else 0.01 if key == "c1" else 1e-3
            assert got[key, ply] == pytest.approx(area, rel=rel), (run.name, key, ply)
    assert mesh.properties()["A"] == pytest.approx(areas.sum(), rel=1e-12)


def test_each_element_has_the_ply_its_depth_is_in(dropped):
    """The ply through each element is the one its whole stack's laminate has at that depth."""
    source, mesh = dropped
    for e, tag in enumerate(mesh.plies):
        stack = source.wall_stacks[source.element_stack[e]]
        lam = laminate_for([k for k, _ in stack], [t for _, t in stack], Z)
        at = int(source.stack_position[e])
        j = sum(len(entry(k)[1]) for k, _ in stack[:at]) + tag[1]
        assert (lam.plies[j].angle, lam.plies[j].material) == (mesh.theta[e], entry(mesh.labels[e])[0])


def test_a_station_is_a_column_through_one_stack(dropped):
    source, mesh = dropped
    columns: dict = {}
    for e, station in enumerate(mesh.stations):
        columns.setdefault(station, []).append(e)
    for of in columns.values():
        assert len({source.element_run[e] for e in of}) == 1
        assert np.ptp([source.element_t[e] for e in of]) < 0.05        # one place on the wall
        stacks = {int(source.element_stack[e]) for e in of}
        assert len(stacks) == 1
        plies = sum(len(entry(key)[1]) for key, _ in source.wall_stacks[stacks.pop()])
        if len({mesh.plies[e] for e in of}) < plies:      # a wedge at the trailing edge or at a web's end
            run, t = source.element_run[of[0]], source.element_t[of[0]]
            assert "trailing_edge" in run or (run.startswith("shear_web") and min(t, 1.0 - t) < 0.02), (run, t)


@pytest.mark.parametrize("ending", [True, False])
def test_a_bonded_trailing_edge_carries_the_skins_plies(ending):
    af = Airfoil.naca4("2418")
    stations = [Station(z, 1.0, af, pitch_axis=0.3) for z in (0.0, 6.0)]
    cut = BladeGeometry(stations, "0A-LC-0R", SKIN, CAP, WEB, pitch_axis=0.3, trailing_edge="medial").section_at(Z)
    source = built(cut, extents_of(cut) if ending else [])
    mesh = SectionMesh.from_kernel(source, laminate_for=laminate_for)
    bond = [e for e, kind in enumerate(source.region_kind) if kind == "trailing_edge_bond"]
    assert bond
    for e in bond:
        card, angles = entry(mesh.labels[e])
        assert mesh.theta[e] == angles[int(source.sublayer[e])]
        assert mesh.materials[mesh.material_ids[e]].E1 == pytest.approx(card.elastic.E1)


def test_a_layer_that_ends_changes_the_section(cut, dropped):
    whole = [LayerExtent(x.name, x.host, x.t_range if x.layer == "w1" else (0.0, 1.0), x.thickness, position=x.position, layer=x.layer) for x in extents_of(cut)]
    full = SectionMesh.from_kernel(built(cut, whole), laminate_for=laminate_for, origin=cut.offset)
    K, L = (SolidSectionAnalysis(m).classical_stiffness for m in (full, dropped[1]))
    assert L[0, 0] < 0.95 * K[0, 0] and L[1, 1] < 0.95 * K[1, 1]


def test_a_ply_through_several_stacks_is_one_design_variable(cut, dropped):
    """``s0`` stands in several stacks; its plies' thickness derivatives are those of the
    kernel's rebuilt section."""
    from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
    from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

    source, mesh = dropped
    ids = {mesh.plies[e][0] for e, key in enumerate(mesh.labels) if key == "s0"}
    assert len(ids) == 1 and len({source.element_stack[e] for e, key in enumerate(mesh.labels) if key == "s0"}) > 3
    analysis = SolidSectionAnalysis(mesh)
    rates = [solid_section_derivative(analysis, LayupParameter(next(iter(ids)), p, "thickness")) for p in range(2)]
    h = 2e-5
    ends = []
    for s in (h, -h):
        moved = [LayerExtent(x.name, x.host, x.t_range, x.thickness + (s if x.layer == "s0" else 0.0),
                             position=x.position, layer=x.layer) for x in extents_of(cut)]
        m = SectionMesh.from_kernel(built(cut, moved), laminate_for=laminate_for, origin=cut.offset)
        ends.append(SolidSection(m).timoshenko_stiffness())
    # both plies grow by half the layer's change
    for i in (2, 3, 4, 5):          # axial, both bendings, torsion
        exact = 0.5 * sum(r.stiffness[i, i] for r in rates)
        assert exact == pytest.approx((ends[0] - ends[1])[i, i] / (2 * h), rel=0.02), i


def test_a_layer_with_other_plies_in_another_stack(cut):
    """The mesh carries the interfaces of both, and no thickness velocities."""
    def book(keys, thicknesses, z):
        plies = []
        for key, t in zip(keys, thicknesses):
            card, angles = entry(key)
            if key == "s0" and "s1" not in keys:
                plies += [make_ply(card, 0.25 * t, 90.0), make_ply(card, 0.75 * t, 0.0)]
            else:
                plies += [make_ply(card, t / len(angles), a) for a in angles]
        return Laminate(plies)

    source = built(cut, extents_of(cut), book)
    mesh = SectionMesh.from_kernel(source, laminate_for=book)
    assert mesh.velocities is None
    areas = np.asarray(source.element_areas())
    s0 = [e for e, key in enumerate(mesh.labels) if key == "s0"]
    assert {int(source.sublayer[e]) for e in s0} == {0, 1, 2}
    seen = set()
    for lam in {mesh.plies[e][0] for e in s0}:
        own = [e for e in s0 if mesh.plies[e][0] == lam]
        part = {a: sum(areas[e] for e in own if mesh.theta[e] == a) / areas[own].sum() for a in {mesh.theta[e] for e in own}}
        seen.add(tuple(sorted(part)))
        alone = all("s1" not in dict(source.wall_stacks[source.element_stack[e]]) for e in own)
        want = {90.0: 0.25, 0.0: 0.75} if alone else {0.0: 0.5, 45.0: 0.5}
        assert part == pytest.approx(want, abs=0.01)
    assert seen == {(0.0, 90.0), (0.0, 45.0)}


def test_a_ply_across_two_layers_is_cut_at_their_face(cut):
    def one_ply(keys, thicknesses, z):
        return Laminate([make_ply(GLASS, sum(thicknesses), 10.0)])

    mesh = SectionMesh.from_kernel(built(cut, extents_of(cut), one_ply), laminate_for=one_ply)
    assert set(mesh.theta) == {10.0} and {ply for _, ply in mesh.plies} == {0}
    assert len(mesh.materials) == 1


def test_a_laminate_within_the_tolerance_adds_no_sliver(cut):
    """A laminate 0.5 % off in one layer is scaled, and its interfaces stay on the layers' faces."""
    def near(keys, thicknesses, z):
        plies = list(laminate_for(keys, thicknesses, z).plies)
        plies[0] = make_ply(plies[0].material, plies[0].thickness * 1.005, plies[0].angle)
        return Laminate(plies)

    plain = section_solid_mesh(cut, element_size=H, order=2, regions="walls", extents=extents_of(cut))
    split = kernel_stack_split(plain, near)
    assert min(min(parts) for parts in split.values()) > 0.0
    assert all(len(split[key]) == len(entry(key)[1]) for key in ("s1", "s2", "c0", "c1", "w0", "w1", "w2"))


def test_errors(cut, dropped):
    source, _ = dropped
    with pytest.raises(TypeError, match="one of the two"):
        SectionMesh.from_kernel(source)
    with pytest.raises(TypeError, match="one of the two"):
        SectionMesh.from_kernel(source, {}, laminate_for=laminate_for)
    with pytest.raises(TypeError, match="not a Laminate"):
        kernel_stack_split(source, lambda *args: None)
    with pytest.raises(ValueError, match="mm thick at z = 3"):
        kernel_stack_split(source, lambda k, t, z: laminate_for(k, [1.1 * x for x in t], z))
    plain = section_solid_mesh(cut, element_size=H, order=2, regions="walls", extents=extents_of(cut))
    with pytest.raises(ValueError, match="kernel_stack_split"):
        SectionMesh.from_kernel(plain, laminate_for=laminate_for)
    bare = section_solid_mesh(cut, element_size=H, order=2, regions="walls")
    with pytest.raises(ValueError, match="extents"):
        SectionMesh.from_kernel(bare, laminate_for=laminate_for)


def test_a_fibre_rule_is_not_ignored_in_silence(cut, recwarn):
    """The kernel's solid mesh reports no fibre angles: a layer with a rule is named in a warning."""
    from implicit_geometry_kernel.structure import AlongDirection

    rule = AlongDirection((0.0, 0.0, 1.0), offset=np.radians(30.0))
    extents = [replace(x, fibre=rule) if x.layer in ("c0", "w1") else x for x in extents_of(cut)]
    source = built(cut, extents)
    with pytest.warns(UserWarning, match=r"layers 'c0', 'w1' follow a rule") as caught:
        ruled = SectionMesh.from_kernel(source, laminate_for=laminate_for)
    assert caught[0].filename == __file__
    recwarn.clear()
    plain = SectionMesh.from_kernel(built(cut, extents_of(cut)), laminate_for=laminate_for)
    assert not [w for w in recwarn if "follow a rule" in str(w.message)]
    assert np.array_equal(ruled.theta, plain.theta)      # the laminates' own angles
