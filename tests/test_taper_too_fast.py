"""The warning where a section changes its shape too fast along the beam for the solved taper (R9
section 3.9, D6 SM-042)."""

import warnings

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionSpectrum, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.section_analysis import _slowest_decay
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate

N = 24
#: a thin elliptical tube that widens by 0.68 m and gets 0.15 m thinner per metre
CHORD, DEPTH, WIDEN, THIN = 1.25, 0.5, 0.68, -0.15


def tube(x=0.0):
    """The tube ``x`` further along: 6 mm walls, four times that over the middle of the chord and
    twice at its ends."""
    phi = 2.0 * np.pi * np.arange(N) / N
    c, d = CHORD + WIDEN * x, DEPTH + THIN * x
    points = {i + 1: (0.5 * c * np.cos(a), 0.5 * d * np.sin(a)) for i, a in enumerate(phi)}
    out = np.abs(np.cos(phi + np.pi / N))
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % N + 1, 4 if out[i] < 0.3 else 2 if out[i] > 0.8 else 1) for i in range(N)]
    laminates = {k: WallLaminate.isotropic(70e9, 0.0, 0.006 * k) for k in (1, 2, 4)}
    return WallMesh.from_thin_walled(MidlineGeometry(points, walls), laminates, order=3)


def tapered(part, **kw):
    """The tube solved at ``part`` of its taper."""
    rates = (tube(1e-3).nodes - tube(-1e-3).nodes) / 2e-3
    return SolidSectionAnalysis(tube(), taper_rates=part * rates, **kw)


@pytest.mark.parametrize("order", [1, 2])
def test_a_fast_taper_warns(order):
    """At the full rate the solved section twists several times as much as the prismatic one, where
    the taper of a section that keeps its shape changes nothing (R9.4)."""
    an = tapered(1.0, taper_order=order)
    with pytest.warns(UserWarning, match="too fast along the beam.*M_z.*solid_section_taper"):
        F = an.flexibility
    if order == 1:
        assert F[5, 5] > 3.0 * SolidSectionAnalysis(tube()).flexibility[5, 5]


def test_a_taper_that_changes_fast_warns():
    """Where a taper starts its rate is small and its change is not, which enters at second order."""
    h = 1e-3
    flare = (tube(h).nodes - tube(-h).nodes) / (2 * h)            # the same change of shape, per length twice
    an = tapered(1e-6, taper_order=2, taper_accelerations=flare)
    assert an._shape_rate() == pytest.approx((WIDEN / CHORD) ** 0.5, rel=0.05)
    with pytest.warns(UserWarning, match="too fast along the beam"):
        an.flexibility


def test_a_slow_taper_does_not_warn():
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        F = tapered(0.05).flexibility
    assert F[2, 2] == pytest.approx(SolidSectionAnalysis(tube()).flexibility[2, 2], rel=5e-3)


def test_turning_and_moving_are_no_change_of_shape():
    """A section that turns and moves sideways along the beam keeps its shape."""
    mesh = tube()
    moving = SolidSectionAnalysis(mesh, taper_rates=mesh_rates(mesh, 0.3, (0.1, -0.2)))
    assert moving._shape_rate() < 1e-12
    assert tapered(1.0)._shape_rate() == pytest.approx(WIDEN / CHORD, rel=0.05)


def mesh_rates(mesh, turn, shift):
    """The nodes' rates of a section that turns by ``turn`` per unit length and moves by ``shift``: a
    wall's directions turn and do not move."""
    V = turn * np.column_stack([-mesh.nodes[:, 1], mesh.nodes[:, 0]])
    V[0::2] += shift
    return V


def test_the_slowest_decay_is_the_spectrums():
    seen = []
    an = tapered(1.0)
    an._check_taper = lambda S, N1, N2, X0, G: seen.append(_slowest_decay(S, N1, N2))
    an.flexibility
    slowest = np.abs(SectionSpectrum(SolidSectionAnalysis(tube()), n_modes=4).eigenvalues).min()
    assert seen == [pytest.approx(slowest, rel=0.02)]
