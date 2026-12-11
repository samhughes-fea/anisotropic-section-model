"""The solid section's Benscoter shear stiffness ``S`` on thin walls (GB-003, #143).

In a wall the warping deviation ``d`` strains only the primary warping: the secondary
(through-thickness) warping follows the twist rate, so ``S`` and the decay length
``sqrt(E Gamma / S)`` match the thin-walled engine. A mesh with no wall stations keeps the
through-thickness shear of the secondary warping, ``G t int r_t^2 ds`` more.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import SolidSectionAnalysis
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from laminate_constitutive_model import Laminate, create_default_library

AL = create_default_library().get("Al-6061-T6")
T = 2e-3


def _box(b=0.3, h=0.15):
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    return MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])


def _i_section(b=0.1, h=0.2):
    pts = {1: (-b / 2, -h / 2), 2: (0.0, -h / 2), 3: (b / 2, -h / 2), 4: (-b / 2, h / 2), 5: (0.0, h / 2),
           6: (b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1),
             MidlineWall(5, 2, 5, 1)]
    return MidlineGeometry(pts, walls)


def _both(geom):
    lams = {1: WallLaminate.from_laminate(Laminate.from_angles(AL, [0], T))}
    thin = ThinWalledSectionAnalysis(geom, lams).benscoter_stiffness
    mesh = SectionMesh.from_thin_walled(geom, lams, elements_along=16, rows_per_ply=2)
    return thin, mesh


def test_box_benscoter_shear_stiffness_matches_the_thin_walled_one():
    """Before the fix the solid S was 5.5 times the thin-walled one and decayed in 0.043 m, not 0.100 m."""
    thin, mesh = _both(_box())
    solid = SolidSectionAnalysis(mesh).benscoter_stiffness
    assert solid[6, 6] == pytest.approx(thin[6, 6], rel=6e-2)
    assert np.sqrt(solid[7, 7] / solid[6, 6]) == pytest.approx(np.sqrt(thin[7, 7] / thin[6, 6]), rel=1e-2)


def test_i_section_benscoter_shear_stiffness_matches_the_thin_walled_one():
    thin, mesh = _both(_i_section())
    solid = SolidSectionAnalysis(mesh).benscoter_stiffness
    assert solid[6, 6] == pytest.approx(thin[6, 6], rel=1e-3)
    assert solid[7, 7] == pytest.approx(thin[7, 7], rel=1e-3)


def test_a_mesh_without_walls_keeps_the_secondary_warping_shear():
    """The same mesh with no wall stations: S gains G t int r_t^2 ds, the through-thickness
    shear of the secondary warping. The 6 x 6 and E Gamma do not change."""
    b, h = 0.3, 0.15
    thin, mesh = _both(_box(b, h))
    walls = SolidSectionAnalysis(mesh)
    bare = SolidSectionAnalysis(SectionMesh(mesh.nodes, mesh.elements, mesh.kinds, mesh.material_ids, mesh.theta,
                                            mesh.alpha, mesh.materials, ties=mesh.ties))
    G = AL.elastic.G12
    extra = G * T * 2 * (b**3 + h**3) / 12
    assert bare.benscoter_stiffness[6, 6] == pytest.approx(thin[6, 6] + extra, rel=3e-2)
    np.testing.assert_allclose(bare.stiffness, walls.stiffness, rtol=1e-12, atol=1e-12 * np.abs(walls.stiffness).max())
    assert bare.warping_constant == pytest.approx(walls.warping_constant, rel=1e-12)


@pytest.mark.parametrize("geom", [_i_section(), _box()], ids=["i_section", "box"])
def test_no_twist_warping_shear_coupling_on_a_symmetric_section(geom):
    """GB-006: with only the primary warping in ``d``, the cross terms took up the Saint-Venant
    shear that turns round at wall ends and junctions (0.4 GJ on an I-beam). They use all of
    ``B omega``, to which the Saint-Venant fields are energy-orthogonal, so a doubly symmetric
    isotropic section couples ``d`` with none of the six beam strains, as in thin-wall theory."""
    thin, mesh = _both(geom)
    solid = SolidSectionAnalysis(mesh).benscoter_stiffness
    scale = np.sqrt(np.abs(np.diag(solid)[:6]) * solid[6, 6])
    np.testing.assert_allclose(solid[:6, 6] / scale, 0.0, atol=1e-9)
    np.testing.assert_allclose(solid[6, :6], solid[:6, 6])
    assert solid[6, 6] == pytest.approx(thin[6, 6], rel=6e-2)
