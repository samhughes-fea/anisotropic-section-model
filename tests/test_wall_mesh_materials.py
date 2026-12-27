"""General materials on shear-deformable walls (``solid.WallMesh``, R2 section 3.19): loss factors, steered
and tilted fibres, any 6 x 6 stiffness and a second-order taper, against the 2D mesh of the same box."""

from dataclasses import replace

import numpy as np
import pytest
from laminate_constitutive_model import DampingProperties, HygrothermalState

from anisotropic_section_model.solid import SolidSectionAnalysis
from anisotropic_section_model.solid.material import GeneralSolidMaterial, material_from_card
from test_wall_mesh_tapered import BOX, MOVING, STRETCH, T300, lam, section

LOSSY = replace(T300, damping=DampingProperties.transversely_isotropic(0.002, 0.010, 0.015))
TWIST = (0.0, 0.0, 0.4)
STILL = {i: (0.0, 0.0) for i in BOX}


def pair(*angles, card=T300, **kwargs):
    """The box as shear-deformable walls and as a 2D mesh."""
    return tuple(section(BOX, STILL, lambda x: lam(card, *angles), kind, **kwargs) for kind in ("straining", "solid"))


def tilted(mesh, angle):
    """Every other ply's fibres turned out of the wall by ``angle``, the rest by ``-angle``."""
    return mesh.with_tilt([angle * (-1.0) ** mesh.plies[e][1] for e in range(len(mesh.elements))])


def off(walls, solid):
    """The largest difference of two matrices over the second one's diagonal."""
    d = np.sqrt(np.abs(np.diag(solid)))
    return float(np.abs((walls - solid) / np.outer(d, d)).max())


@pytest.mark.parametrize("twist, tol", [(None, 0.015), (TWIST, 0.04)])
def test_the_damping_matrix(twist, tol):
    walls, solid = (SolidSectionAnalysis(m, twist).damping_matrix for m in pair(20, -20, -20, 20, card=LOSSY))
    assert off(walls, solid) < tol


def test_steered_plies():
    """The change of the 6 x 6 where the fibres turn along the beam."""
    change = []
    for mesh in pair(30, -10, 30, -10):
        plain = SolidSectionAnalysis(mesh).stiffness
        rates = np.tile([6.0, 0.0], (len(mesh.elements), 1))
        d = np.sqrt(np.diag(plain))
        change.append((SolidSectionAnalysis(mesh, angle_rates=rates).stiffness - plain) / np.outer(d, d))
    assert np.abs(change[1]).max() > 0.004
    assert np.abs(change[0] - change[1]).max() < 5e-4


@pytest.mark.parametrize("twist, tol", [(None, 0.01), (TWIST, 0.035)])
def test_fibres_tilted_out_of_the_wall(twist, tol):
    walls, solid = (SolidSectionAnalysis(tilted(m, 12.0), twist) for m in pair(20, -20, -20, 20))
    assert off(walls.stiffness, solid.stiffness) < tol
    cold = HygrothermalState(delta_temperature=-100.0)
    a, b = (s.hygrothermal(cold).free_strains[0] for s in (walls, solid))
    plain = SolidSectionAnalysis(walls.mesh.with_tilt(None), twist).hygrothermal(cold).free_strains[0]
    assert abs(a - b) < 0.03 * abs(plain)
    assert abs(b - plain) > 0.3 * abs(plain)          # what the tilt does


def test_fibres_that_follow_a_twisted_beam():
    walls, solid = (SolidSectionAnalysis(m.with_helical_fibres(TWIST), TWIST).stiffness for m in pair(20, -20, -20, 20))
    assert off(walls, solid) < 0.035


@pytest.mark.parametrize("twist, tol", [(None, 0.01), (TWIST, 0.04)])
def test_a_material_without_symmetry(twist, tol):
    C = material_from_card(T300).stiffness()
    G = np.random.default_rng(0).normal(size=(6, 6))
    d = np.sqrt(np.diag(C))
    general = GeneralSolidMaterial(C + 0.05 * np.outer(d, d) * (G + G.T))
    walls, solid = pair(20, -20, -20, 20)
    walls, solid = (replace(m, materials={i: general for i in m.materials}) for m in (walls, solid))
    walls, solid = (SolidSectionAnalysis(m, twist).stiffness for m in (walls, solid))
    assert off(walls, solid) < tol


@pytest.mark.parametrize("rates, scale", [(STRETCH, 2.0), (MOVING, 1.0)])
def test_a_second_order_taper(rates, scale):
    """What the second order adds to the 6 x 6."""
    rates, h, added = {i: tuple(scale * v for v in rates[i]) for i in BOX}, 1e-4, []
    for kind in ("straining", "solid"):
        mesh, ahead, behind = (section(BOX, rates, lambda x: lam(T300, 20, -20, -20, 20), kind, x) for x in (0.0, h, -h))
        V = (ahead.nodes - behind.nodes) / (2 * h)
        one, two = (SolidSectionAnalysis(mesh, taper_rates=V, taper_order=order).stiffness for order in (1, 2))
        d = np.sqrt(np.diag(one))
        added.append((two - one) / np.outer(d, d))
    assert np.abs(added[1]).max() > 0.01
    assert np.abs(added[0] - added[1]).max() < 0.003


def test_untilted_plies_are_left_alone():
    walls, _ = pair(20, -20, -20, 20)
    same = SolidSectionAnalysis(walls.with_tilt([0.0] * len(walls.elements)), TWIST).stiffness
    np.testing.assert_allclose(same, SolidSectionAnalysis(walls, TWIST).stiffness, rtol=1e-12, atol=1e-3)
