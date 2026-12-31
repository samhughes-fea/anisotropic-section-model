"""The trailing-edge bond of a medial trailing edge in the thin-walled routes (issue 360).

The kernel's default trailing edge (``trailing_edge="medial"``, kernel 0.9.15) ends the
cut's mid-surface at the ring's trailing-edge vertex and carries a bond wall behind it
on the shell graph. The rule: the bond is both skin stacks pressed into its thickness,
and the skins ahead of it are pressed into their available depth, so the trailing
edge's material is counted once, as in the kernel's solid regions.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("implicit_geometry_kernel")

from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from implicit_geometry_kernel.blade import solid_regions  # noqa: E402
from laminate_constitutive_model import Laminate  # noqa: E402

from anisotropic_section_model import ThinWalledSection  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.trailing_edge_bond import (  # noqa: E402
    BOND_KIND, pressed_bond_laminate, pressed_skin_laminate)
from laminate_binding import by_kind  # noqa: E402

GLASS = card_from_constants(38.6e9, 8.27e9, 4.14e9, 0.26, 4.14e9, 3.063e9, 1800.0, "glass")
CARBON = card_from_constants(181e9, 10.3e9, 7.17e9, 0.28, 7.17e9, 3.679e9, 1600.0, "carbon")
PLY = 0.5e-3
SKIN = 0.009  # thick enough for a bond of 13 mm on a 1 m NACA 0024
TE_WALLS = ("skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge", BOND_KIND)


def lcm(card, angles):
    return Laminate.from_angles(card, list(angles), PLY)


SKIN_ANGLES = ([0, 45, -45] * 6)[: int(round(SKIN / PLY))]
LCM = {"skin": lcm(GLASS, SKIN_ANGLES), "web": lcm(GLASS, [45, -45, -45, 45]), "cap": lcm(CARBON, [0] * 16)}


def cut_of(trailing_edge: str = "medial"):
    af = Airfoil.naca4("0024")
    stations = [Station(0.0, 1.0, af, pitch_axis=0.3), Station(6.0, 1.0, af, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", SKIN, 0.008, 0.002, pitch_axis=0.3, trailing_edge=trailing_edge)
    return geo.section_at(3.0)


@pytest.fixture(scope="module")
def medial():
    return cut_of("medial")


@pytest.fixture(scope="module")
def pinch():
    return cut_of("pinch")


def _numbers(s):
    return np.array([s.EA, s.EI_XX, s.EI_YY, s.GJ])


def test_the_bond_laminate_is_both_stacks_pressed_into_its_thickness():
    top = lcm(GLASS, [0, 45, 90])
    bottom = lcm(CARBON, [30, -60])
    lam = pressed_bond_laminate(top, bottom, 2.0e-3)
    assert lam.thickness == pytest.approx(2.0e-3)
    # bottom face: the other skin turned half a turn, so reversed and its angles negated
    assert [p.material.name for p in lam.plies] == ["carbon", "carbon", "glass", "glass", "glass"]
    assert [p.angle for p in lam.plies] == [60.0, -30.0, 0.0, 45.0, 90.0]
    assert all(p.thickness == pytest.approx(0.4e-3) for p in lam.plies)
    assert lam.offset == 0.0
    with pytest.raises(ValueError):
        pressed_bond_laminate(top, bottom, 0.0)


def test_a_pressed_skin_keeps_its_outer_face():
    skin = Laminate.from_angles(GLASS, [0, 45, -45, 0], PLY, offset=-1.0e-3)
    outer = skin.offset + 0.5 * skin.thickness
    lam = pressed_skin_laminate(skin, 1.5e-3)
    assert lam.thickness == pytest.approx(1.5e-3)
    assert lam.offset + 0.5 * lam.thickness == pytest.approx(outer)
    assert [p.angle for p in lam.plies] == [p.angle for p in skin.plies]
    unchanged = pressed_skin_laminate(skin, 5e-3)
    assert unchanged.thickness == pytest.approx(skin.thickness) and unchanged.offset == pytest.approx(skin.offset)


def test_a_medial_cut_gets_bond_walls_aft_of_the_trailing_edge_vertex(medial):
    s = ThinWalledSection.from_geometry(medial, by_kind(LCM))
    bond = [w for w in s.walls if w.name == BOND_KIND]
    branch = next(b for b in medial.shell_graph().branches if b.kind == BOND_KIND)
    assert len(bond) == len(branch.points) - 1
    h = np.asarray(branch.node_thickness_m)
    assert [w.laminate.thickness for w in bond] == pytest.approx(list(0.5 * (h[1:] + h[:-1])))
    # the bond runs from the mid-surface's trailing-edge vertex
    vertex = np.asarray(medial.mid_surface().points, float)
    assert np.min(np.linalg.norm(vertex - np.asarray(branch.points)[0, :2], axis=1)) < 1e-12


def test_omit_is_the_section_without_the_rule_and_a_pinched_cut_keeps_its_walls(medial, pinch):
    lams = by_kind(LCM)
    omitted = ThinWalledSection.from_geometry(medial, lams, trailing_edge_bond="omit")
    assert all(w.name != BOND_KIND for w in omitted.walls)
    plain = ThinWalledSection.from_geometry(pinch, lams, trailing_edge_bond="omit")
    assert _numbers(omitted) == pytest.approx(_numbers(plain), rel=1e-12)
    # the rule gives a pinched cut no bond and no pressed skins, only shear flow across where its skins touch
    pressed = ThinWalledSection.from_geometry(pinch, lams)
    assert [w.laminate.thickness for w in pressed.walls] == [w.laminate.thickness for w in plain.walls]
    assert pressed.geometry.touching is not None and plain.geometry.touching is None
    with pytest.raises(ValueError):
        ThinWalledSection.from_geometry(medial, lams, trailing_edge_bond="clipped")


def test_the_trailing_edge_material_is_counted_once(medial):
    """Pressed skins and the bond hold the area of the kernel's trailing-edge regions."""
    gs = thin_walled_from_cut(medial, by_kind({k: WallLaminate(v.plies) for k, v in LCM.items()}))
    sec = gs.section
    area = sum(np.linalg.norm(np.subtract(sec.points[w.end], sec.points[w.start])) * gs.laminates[w.laminate_id].thickness
               for w in sec.walls if gs.wall_names[w.wall_id] in TE_WALLS)
    exact = sum(r.area for r in solid_regions(medial) if r.name in TE_WALLS)
    assert area == pytest.approx(exact, rel=1e-3)
    pressed = [name for lid, name in gs.stack_names.items() if name.endswith("pressed")]
    assert len(pressed) >= 2  # both skins ahead of the vertex


def test_the_two_thin_walled_routes_agree(medial):
    tw = ThinWalledSection.from_geometry(medial, by_kind(LCM))
    gs = thin_walled_from_cut(medial, by_kind({k: WallLaminate(v.plies) for k, v in LCM.items()}))
    K = gs.analysis().stiffness
    assert K[0, 0] == pytest.approx(tw.EA, rel=1e-9)
    assert sum(name == BOND_KIND for name in gs.wall_names.values()) == sum(w.name == BOND_KIND for w in tw.walls)


def test_the_layered_route_presses_the_segments_stacks(medial):
    """``from_layered_cut`` on a layer assignment that leaves every segment its walls."""
    n = len(medial.mid_surface().segments)
    layers = SimpleNamespace(layers=[()] * n, layer_thicknesses=[()] * n, z=3.0)

    def laminate_for(keys, thicknesses, z):
        kinds = [medial.wall(k).kind for k in keys]
        return Laminate([p for kind in kinds for p in LCM[kind].plies])

    layered = ThinWalledSection.from_layered_cut(medial, layers, laminate_for)
    direct = ThinWalledSection.from_geometry(medial, by_kind(LCM))
    assert sum(w.name == BOND_KIND for w in layered.walls) == sum(w.name == BOND_KIND for w in direct.walls) > 0
    assert _numbers(layered)[:3] == pytest.approx(_numbers(direct)[:3], rel=1e-6)


def test_an_unbalanced_skin_goes_into_the_bond_turned_half_a_turn(medial):
    """Each skin's plies keep their fibre direction in space inside the bond.

    The bond runs aft, so its ``e_n`` points to the suction side: the suction skin's
    plies sit on top in their own order, and the pressure skin's frame is the bond's
    turned half a turn about the beam axis, so its plies come first, reversed, with
    their angles negated. The sides are found from the walls' normals, not from the
    order the kernel lists the bond's layers in.
    """
    n = int(round(SKIN / PLY))
    suction = Laminate.from_angles(GLASS, [30.0] * (n - 1) + [0.0], PLY)
    pressure = Laminate.from_angles(CARBON, [60.0] + [-15.0] * (n - 1), PLY)

    def laminates(wall):
        if wall.label.startswith("skin_suction_surface"):
            return suction
        if wall.label.startswith("skin_pressure_surface"):
            return pressure
        return LCM[wall.kind]

    s = ThinWalledSection.from_geometry(medial, laminates)
    bond = [w for w in s.walls if w.name == BOND_KIND]
    assert bond
    for w in bond:
        plies = w.laminate.plies
        bottom, top = plies[:n], plies[n:]
        assert [p.material.name for p in bottom] == ["carbon"] * n and [p.material.name for p in top] == ["glass"] * n
        assert [p.angle for p in bottom] == [15.0] * (n - 1) + [-60.0]
        assert [p.angle for p in top] == [30.0] * (n - 1) + [0.0]
    # the kernel's own list of the bond's layers does not decide the sides
    branch = next(b for b in medial.shell_graph().branches if b.kind == BOND_KIND)
    assert set(branch.layers) == {"skin_suction_surface:trailing_edge", "skin_pressure_surface:trailing_edge"}
