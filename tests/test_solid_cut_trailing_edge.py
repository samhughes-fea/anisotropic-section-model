"""The conforming cut mesher at a short blunt trailing edge (SM-005, #188).

The trailing-edge station sits on the corner of the skin loop. Its column used to take the
loop's normal from a tangent stencil a quarter of an element wide; at a blunt trailing edge
shorter than the stencil, as at the IEA 15 MW tip, that normal tilts towards one surface
past the chord of the skin element on that side, and the element inverts. The column now
takes the bisector of the two skin elements that meet there.
"""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest

from laminate_constitutive_model.laminate_mechanics import Ply
from anisotropic_section_model.solid.from_geometry import _bisector, section_mesh_from_cut
from anisotropic_section_model.thin_walled import WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants

GLASS = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
SKIN = WallLaminate([Ply(GLASS, 0.5e-3, a) for a in (0, 45, -45, -45)])


def _wedge_cut(face=(-0.2e-3, 1.0e-3), lower=-0.13, upper=0.19, length=0.6, step=0.6e-3):
    """A skin-only wedge section, counter-clockwise, whose trailing edge is a 1 mm blunt face:
    the pressure side runs down into the trailing-edge corner at slope ``lower``, the face
    rises from it, and the suction side leaves the face's top rising at ``upper``."""
    d = np.array([-1.0, -lower]) / np.hypot(1.0, lower)
    u = np.array([-1.0, upper]) / np.hypot(1.0, upper)
    s = np.concatenate([np.arange(0.0, 0.02, step), np.geomspace(0.02, length, 30)])
    lo, up = s[:, None] * d, np.array(face) + s[:, None] * u
    c, r = 0.5 * (lo[-1] + up[-1]), 0.5 * np.linalg.norm(up[-1] - lo[-1])
    a0 = np.arctan2(lo[-1][1] - c[1], lo[-1][0] - c[0])
    nose = [c + r * np.array([np.cos(a0 - t), np.sin(a0 - t)]) for t in np.linspace(0.0, np.pi, 40)[1:-1]]
    loop = np.vstack([lo, nose, up[::-1], lo[:1]])[::-1].copy()
    wall = SimpleNamespace(xy=loop, label="skin", kind="skin", thickness=SKIN.thickness, bonds={})
    return SimpleNamespace(walls=[wall], chord=length, twist=0.0, offset=np.zeros(2),
                           walls_of=lambda kind: [wall] if kind == "skin" else [])


@pytest.mark.parametrize("element_size", [0.005, 0.01])
@pytest.mark.parametrize("lower", [-0.13, 0.0])
def test_a_short_blunt_trailing_edge_meshes(element_size, lower):
    """On main this cut gave an inverted Q8 next to the trailing edge (SectionMesh refuses
    it); now every element's Jacobian is positive, with the thickness velocities too."""
    mesh = section_mesh_from_cut(_wedge_cut(lower=lower), lambda wall: SKIN, element_size=element_size,
                                 rows_per_ply=4)
    assert len(mesh.elements) > 0 and mesh.velocities


def test_the_bisector_lies_inside_the_wedge_of_its_two_chords():
    """Both chords turn the same way onto the bisector: it is on the outer side of each."""
    before, corner = np.array([-0.01, 0.0013]), np.zeros(2)
    after = np.array([-0.0095, 0.0023])
    b = _bisector(before, corner, after, ccw=True)
    for u in (corner - before, after - corner):
        assert u[0] * b[1] - u[1] * b[0] < 0.0               # b to the right of u: outward on a ccw loop
    np.testing.assert_allclose(_bisector(np.array([-1.0, 0.0]), corner, np.array([1.0, 0.0]), ccw=True), [0.0, -1.0])
