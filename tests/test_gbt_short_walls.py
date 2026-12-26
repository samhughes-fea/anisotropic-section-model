"""Distortional modes of a section with walls far shorter than their neighbours (D6 GB-005, #125).

A 0.3 x 0.2 m aluminium box of 2 mm walls, 12 segments a side: one more point close beside
each subdivision point changes nothing in the section, so nothing in its modes either.
"""

import numpy as np
import pytest

from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.layup_sensitivity import _mode_derivative


def _box(sliver, closed=True, b=0.3, h=0.2, n=12):
    corners = np.array([(b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2), (-b / 2, -h / 2)])
    points = []
    for a, c in zip(corners, np.roll(corners, -1, axis=0)):
        s = np.arange(n) / n
        if sliver:
            s = np.sort(np.r_[s, s[1:] + sliver / np.linalg.norm(c - a)])
        points += [a + (c - a) * t for t in s]
    m = len(points)
    walls = [MidlineWall(i + 1, i + 1, i + 2 if i + 1 < m else 1, 1) for i in range(m if closed else m - 1)]
    section = MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(points)}, walls)
    return ThinWalledSectionAnalysis(section, {1: WallLaminate.isotropic(70e9, 0.3, 2e-3)})


@pytest.mark.parametrize("theory", ["kirchhoff", "mindlin"])
@pytest.mark.parametrize("sliver", [1e-4, 1e-5, 1e-6])
def test_short_walls_leave_the_modes_alone(sliver, theory):
    plain, short = CrossSectionModes(_box(0.0), theory), CrossSectionModes(_box(sliver), theory)
    assert short.n_rigid == plain.n_rigid == 3
    np.testing.assert_allclose(short.eigenvalues[:5], plain.eigenvalues[:5], rtol=1e-5)
    assert np.all(np.diff(short.eigenvalues) > -1e-9 * short.eigenvalues[1:])
    assert np.abs(short._constraints @ short._admissible).max() < 1e-12
    # the size of each entry: which way a warping mode points is free
    K = np.abs(plain.stiffness(1, 0))
    np.testing.assert_allclose(np.abs(short.stiffness(1, 0)), K, rtol=1e-6, atol=1e-7 * K.max())


def test_short_walls_of_an_open_section():
    """The rotation joins the rigid modes; the section's end wall is longer by the sliver, which
    moves the modes in proportion to it."""
    plain, short = CrossSectionModes(_box(0.0, closed=False)), CrossSectionModes(_box(1e-6, closed=False))
    assert short.n_rigid == plain.n_rigid == 4
    np.testing.assert_allclose(short.eigenvalues[:5], plain.eigenvalues[:5], rtol=1e-4)


def test_short_walls_leave_the_modes_derivative_alone():
    dlaw = np.diag([1e9, 3e8, 2e3, 5e3, 1e3])
    size = []
    for sliver in (0.0, 1e-5):
        modes = CrossSectionModes(_box(sliver), "mindlin")
        dX = _mode_derivative(modes, 1, dlaw, 2, dphi=1e-7, dS=1e6)
        size.append(np.linalg.norm(modes._strains(dX)[0], axis=0))
    np.testing.assert_allclose(size[1], size[0], rtol=2e-4)       # the modes' own scale: 1e-4


def test_a_wall_too_short_to_resolve_is_named():
    with pytest.raises(ValueError, match="wall [0-9]+ has an element of 1e-08 m"):
        CrossSectionModes(_box(1e-8, n=2)).eigenvalues
