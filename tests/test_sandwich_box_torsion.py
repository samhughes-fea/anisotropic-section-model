"""GJ of a three-cell sandwich box whose lines are on the mid-planes or on the skin's outside, against the 2D section."""

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

GLASS = card_from_constants(38e9, 9e9, 3.6e9, 0.28, 3.6e9, 3.3e9, 1900.0)
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
WIDTH, HEIGHT, WEBS = 1.2, 0.4, (-0.3, 0.05)            # of the skin's mid-planes


def _sandwich(core, offset=0.0):
    """2 mm of +-45 glass on each side of the core, the same from both sides."""
    face = [(GLASS, 1e-3, 45.0), (GLASS, 1e-3, -45.0)]
    return WallLaminate([make_ply(*p) for p in [*face, (FOAM, core, 0.0), *face[::-1]]], offset=offset)


def _box(core, out):
    """Section and laminates with the skin's lines ``out`` [m] outside its mid-planes; the material stays."""
    y, z = 0.5 * WIDTH + out, 0.5 * HEIGHT + out
    below = [(-y, -z), *((x, -z) for x in WEBS), (y, -z)]
    points = below + [(a, z) for a, _ in below[::-1]]
    n = len(points)
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]            # anticlockwise: the normals point inwards
    walls += [MidlineWall(n + 1 + k, 2 + k, n - 1 - k, 2) for k in range(len(WEBS))]
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)}, walls), {1: _sandwich(core, out), 2: _sandwich(0.02)}


def _torsion(analysis):
    return 1.0 / np.linalg.inv(analysis.stiffness)[5, 5]


@pytest.mark.parametrize("core", [0.01, 0.04])
def test_torsion_does_not_depend_on_the_skins_lines(core):
    """Code to code. The 2D section has the skin whole and the webs on its inner face. Tolerance 1 %: 2D elements and Kirchhoff walls
    are apart by 0.6 % at most here. ``"points"`` with the lines outside is the limit that U7 states, 2 to 6 %."""
    half = 0.5 * (core + 4e-3)
    solid = _torsion(SolidSectionAnalysis(SectionMesh.from_thin_walled(*_box(core, 0.0), elements_along=8)))
    faces = [_torsion(ThinWalledSectionAnalysis(*_box(core, out), junctions="faces")) for out in (0.0, half)]
    points = [_torsion(ThinWalledSectionAnalysis(*_box(core, out))) for out in (0.0, half)]
    assert faces[1] == pytest.approx(faces[0], rel=1e-3)
    assert faces == pytest.approx([solid] * 2, rel=0.01)
    assert points[0] == pytest.approx(solid, rel=0.01)
    assert 0.02 < 1.0 - points[1] / solid < 0.06
