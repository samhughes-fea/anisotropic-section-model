"""A curved wall drawn in straight pieces beside its laminate's mid-plane (R4 section 3.1, bug log GB-015)."""
import numpy as np
import pytest

from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)


def _ellipse(n, b, thickness, angles, away, junctions):
    """An ellipse of half axes 1 and ``b`` in ``n`` pieces on the laminate's mid-line, or drawn ``away`` from it: parallel pieces, and the
    laminate's offset makes up the difference."""
    at = 2.0 * np.pi * (np.arange(n) + 0.5) / n
    P = np.column_stack([np.cos(at), b * np.sin(at)])
    along = np.roll(P, -1, axis=0) - P
    normal = np.column_stack([-along[:, 1], along[:, 0]]) / np.linalg.norm(along, axis=1)[:, None]
    P = np.array([p + np.linalg.solve(normal[[i - 1, i]], [-away, -away]) for i, p in enumerate(P)])
    section = MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(P)}, [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)])
    plies = [make_ply(CARBON, thickness / len(angles), a) for a in angles]
    return ThinWalledSectionAnalysis(section, {1: WallLaminate(plies, offset=away)}, junctions=junctions)


def _values(analysis):
    return np.array([analysis.benscoter_stiffness[6, 6], CrossSectionModes(analysis).stiffness(0, 0)[5, 5]])


@pytest.mark.parametrize("angle", [0.0, 20.0])
@pytest.mark.parametrize("thickness", [0.01, 0.02])
@pytest.mark.parametrize("b, n", [(0.5, 24), (0.5, 48), (0.95, 48)])
def test_a_curve_beside_its_laminate_warps_as_the_laminate(b, n, thickness, angle):
    """Reference: the section drawn on its mid-line. Walls that end at faces are that section, to 0.3 % for the finite angle between two pieces. Walls run to the
    points are longer or shorter than their laminate: the offset over the ellipse's smallest radius ``b^2``, and a quarter more for the pieces."""
    mid = _values(_ellipse(n, b, thickness, [angle], 0.0, "points"))
    for away in (-0.5 * thickness, 0.5 * thickness):
        assert _values(_ellipse(n, b, thickness, [angle], away, "faces")) == pytest.approx(mid, rel=3e-3)
        assert _values(_ellipse(n, b, thickness, [angle], away, "points")) == pytest.approx(mid, rel=2.5 * thickness)


@pytest.mark.parametrize("angles", [[0.0], [30.0, 0.0]])
def test_a_curve_on_its_laminate_has_no_arms(angles):
    """Laminates centred on the line, a lopsided one too, whose shear flow twists the wall about the line: ``"faces"`` is ``"points"``."""
    a, b = (_ellipse(24, 0.6, 0.01, angles, 0.0, j) for j in ("points", "faces"))
    assert _values(b) == pytest.approx(_values(a), rel=1e-9)


#: ``benscoter_stiffness[6, 6]`` with the line beside the laminate, over its value on the mid-line, less one, in 0.25.0
WAS = {(0.3, 24, 20.0): 0.0249, (0.3, 24, 45.0): 0.0006, (0.3, 96, 45.0): 0.0010, (0.95, 8, 0.0): 0.0111, (0.95, 24, 0.0): 0.0104}


@pytest.mark.parametrize("b, n, angle", WAS)
def test_the_default_is_no_further_off_than_it_was(b, n, angle):
    """Walls run to the points, whose laminates close only as far as (R4.1c) lets them: slim ellipses with off-axis plies, where two errors of 0.25.0 cancel,
    and a near-round tube in 8 pieces. 0.002 is for what the walls' own twist adds."""
    mid = _ellipse(n, b, 0.02, [angle], 0.0, "points").benscoter_stiffness[6, 6]
    off = [_ellipse(n, b, 0.02, [angle], away, "points").benscoter_stiffness[6, 6] / mid - 1.0 for away in (-0.01, 0.01)]
    assert np.abs(off).max() < WAS[b, n, angle] + 0.002
