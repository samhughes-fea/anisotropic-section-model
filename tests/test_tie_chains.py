"""Ties of a wall shorter than its stack whose two ends are both tied (D6 SM-054)."""
from __future__ import annotations

import itertools

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter


pytestmark = pytest.mark.filterwarnings("ignore:the walls at section points", "ignore:walls lie inside")

#: the plies of the skins and of the edge: 20 mm each, and their numbers do not match, so the edge cannot be mitred
PLIES = {1: [0.010, 0.010], 2: [0.02 / 3] * 3}


def _wedge(order, junctions="auto", plies=PLIES):
    """A 0.5 m wedge with 20 mm walls and a 10 mm blunt edge; ``order``: how its walls are listed."""
    ends = [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 1)]
    points = {1: (0.0, 0.0), 2: (0.5, 0.05), 3: (0.5, 0.06), 4: (0.0, 0.2)}
    laminates = {k: WallLaminate([WallLaminate.isotropic(40e9, 0.3, t).lcm_plies[0] for t in stack]) for k, stack in plies.items()}
    return SectionMesh.from_thin_walled(MidlineGeometry(points, [MidlineWall(k + 1, *ends[k]) for k in order]),
                                        laminates, junctions=junctions, elements_along=2)


def test_a_section_solves_in_every_order_of_its_walls():
    """Four of the 24 orders raised "tied node N is itself a master of another tie". The order decides only
    which wall holds the other at a joint, so the axial and torsional stiffness hardly depend on it."""
    K = np.array([np.linalg.inv(SolidSectionAnalysis(_wedge(o)).stiffness).diagonal() for o in itertools.permutations(range(4))])
    spread = np.ptp(1.0 / K, axis=0) / np.mean(1.0 / K, axis=0)
    assert spread[0] < 5e-3 and np.all(spread < 0.02)


@pytest.mark.parametrize("junctions", ["auto", "tie"])
def test_chained_ties_hang_on_free_nodes_and_keep_a_straight_field(junctions):
    """Every master is free, and a tied node's weights add up to one, so a rigid motion passes through."""
    for order in itertools.permutations(range(4)):
        ties = _wedge(order, junctions=junctions).ties
        assert not {m for row in ties.values() for m, _ in row} & set(ties)
        np.testing.assert_allclose([sum(c for _, c in row) for row in ties.values()], 1.0, atol=1e-12)


@pytest.mark.parametrize("laminate, ply", [(1, 0), (1, 1), (2, 1)])
def test_thickness_derivatives_follow_the_chain(laminate, ply):
    """The derivative of the 6 x 6 by a ply's thickness against differences of sections built anew."""
    order = (2, 1, 0, 3)
    dK = solid_section_derivative(SolidSectionAnalysis(_wedge(order)), LayupParameter(laminate, ply, "thickness")).stiffness

    def stiffness(h):
        stacks = {k: list(stack) for k, stack in PLIES.items()}
        stacks[laminate][ply] += h
        return SectionAnalysis.from_solid(SolidSectionAnalysis(_wedge(order, plies=stacks))).stiffness

    h = 1e-6
    np.testing.assert_allclose(dK, (stiffness(h) - stiffness(-h)) / (2 * h), rtol=0.0, atol=1e-5 * np.abs(dK).max())
