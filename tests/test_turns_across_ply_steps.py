"""Turns thicker than the mid-line's bend whose walls differ in plies (D6 SM-056), or whose elements fold (D6 SM-057)."""
from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.elements import shape
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
from anisotropic_section_model.solid.mesh_overlap import corner_quads
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

STATIONS = np.array([0, .1, .2, .3, .4, .5, .6, .7, .8, .88, .94, .98, 1.0])


def _tail(edge, t, stacks, reach=2, along=4):
    """A closed section 1 m x 0.2 m whose flat skins run down to a blunt edge, one glass skin ``t`` thick on its outer face.

    ``stacks``: the ply thicknesses of the skins, and of the edge with the ``reach`` walls on either side of it.
    """
    P = np.column_stack([STATIONS, np.interp(STATIONS, [0.4, 1.0], [-0.1, -0.5 * edge])])
    P = np.vstack([P, P[::-1] * [1, -1]])
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % len(P) + 1, 2 if abs(i - 12) <= reach else 1) for i in range(len(P))]
    skins = {k: WallLaminate([WallLaminate.isotropic(40e9, 0.3, h).lcm_plies[0] for h in stack], offset=0.5 * t) for k, stack in stacks.items()}
    return SectionMesh.from_thin_walled(MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(P)}, walls), skins, elements_along=along)


def _area(mesh):
    q = corner_quads(mesh.nodes, mesh.elements, range(len(mesh.elements)))
    d, e = q[:, 2] - q[:, 0], q[:, 3] - q[:, 1]
    return 0.5 * float(np.sum(d[:, 0] * e[:, 1] - d[:, 1] * e[:, 0]))


@pytest.mark.parametrize("edge, t", [(0.030, 0.040), (0.010, 0.020)])
@pytest.mark.parametrize("near", [3, 2, 1])
def test_the_number_of_plies_does_not_change_the_body(edge, t, near):
    """One material and one thickness, in four plies on the skins and ``near`` plies around the edge: the same body as with
    four everywhere. These raised "the stack is thicker than the turn of the mid-line"."""
    same = _tail(edge, t, {1: [t / 4] * 4, 2: [t / 4] * 4})
    mesh = _tail(edge, t, {1: [t / 4] * 4, 2: [t / near] * near})
    a, b = (SolidSectionAnalysis(m).stiffness for m in (same, mesh))
    assert b[0, 0] == pytest.approx(a[0, 0], rel=2e-5)                                 # no material missing or there twice
    np.testing.assert_allclose(np.linalg.inv(b).diagonal(), np.linalg.inv(a).diagonal(), rtol=6e-3)


@pytest.mark.parametrize("reach", [1, 2, 3])
def test_nothing_is_there_twice_where_the_plies_change(reach):
    """Wherever the plies change in the turn, the walls on either side end on one line."""
    t = 0.040
    area = _area(_tail(0.030, t, {1: [t / 4] * 4, 2: [t / 4] * 4}))
    for near in (3, 1):
        assert _area(_tail(0.030, t, {1: [t / 4] * 4, 2: [t / near] * near}, reach)) == pytest.approx(area, rel=1e-4)


@pytest.mark.parametrize("laminate, ply", [(1, 0), (1, 3), (2, 0), (2, 2)])
def test_thickness_derivatives_across_the_change(laminate, ply):
    """The derivative of the 6 x 6 by a ply's thickness against differences of sections built anew.

    The walls around the edge are 1.5 % thinner: where rows of both walls coincide, a tied node goes over to the next element with
    either sign of the change, and the differences on the two sides are not the same."""
    t = 0.040
    base = {1: [t / 4] * 4, 2: [0.985 * t / 3] * 3}
    dK = solid_section_derivative(SolidSectionAnalysis(_tail(0.030, t, base, along=2)), LayupParameter(laminate, ply, "thickness")).stiffness

    def stiffness(h):
        stacks = {k: list(stack) for k, stack in base.items()}
        stacks[laminate][ply] += h
        return SectionAnalysis.from_solid(SolidSectionAnalysis(_tail(0.030, t, stacks, along=2))).stiffness

    h = 1e-6
    np.testing.assert_allclose(dK, (stiffness(h) - stiffness(-h)) / (2 * h), rtol=0.0, atol=1e-4 * np.abs(dK).max())


def _hooked(t=0.0285):
    """A section 1 m long whose skins run down to a 30 mm blunt edge in short walls, two plies of one thickness, and its laminate."""
    lower = [(0, 0), (.162, -.027), (.309, -.029), (.442, -.026), (.56, -.024), (.664, -.022), (.754, -.021), (.83, -.022), (.892, -.021),
             (.94, -.019), (.973, -.017), (.993, -.016), (1, -.015)]
    upper = [(1, .015), (.993, .016), (.973, .02), (.94, .026), (.892, .036), (.83, .051), (.754, .071), (.664, .099), (.56, .136),
             (.442, .184), (.309, .245), (.162, .274), (0, .004)]
    P = lower + upper
    section = MidlineGeometry({i + 1: p for i, p in enumerate(P)}, [MidlineWall(i + 1, i + 1, (i + 1) % len(P) + 1, 1) for i in range(len(P))])
    skin = {1: WallLaminate(2 * list(WallLaminate.isotropic(40e9, 0.3, 0.5 * t).lcm_plies), offset=0.5 * t)}
    return section, skin


def _least_at_a_corner(mesh):
    return min(np.linalg.det(shape("Q8", a, b)[1] @ mesh.nodes[conn]) for conn in mesh.elements for a in (-1, 1) for b in (-1, 1))


def test_a_section_meshes_with_any_number_of_elements_along():
    """A section that was refused as "inverted" with every number of elements along its walls but one."""
    section, skin = _hooked()
    meshes = {n: SectionMesh.from_thin_walled(section, skin, elements_along=n) for n in (1, 2, 3, 4, 8)}
    S = np.array([np.linalg.inv(SolidSectionAnalysis(meshes[n]).stiffness).diagonal() for n in (2, 3, 4, 8)])
    for k, tolerance in ((0, 0.04), (1, 0.02), (2, 0.011)):                            # towards the finest
        np.testing.assert_allclose(S[k], S[3], rtol=tolerance)


def test_a_turn_with_crossing_elements_takes_in_more_walls():
    """With its usual walls this turn has elements whose four corners cross (D6 SM-055)."""
    section, skin = _hooked()
    assert all(_least_at_a_corner(SectionMesh.from_thin_walled(section, skin, elements_along=n)) > 0.0 for n in (2, 3, 4))
