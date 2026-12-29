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
