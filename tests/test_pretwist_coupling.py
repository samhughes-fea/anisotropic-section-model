"""The reach of the two ways to a pretwisted section's extension-twist coupling (D6 SA-005).

``SectionAnalysis.with_pretwist`` leaves out the warping, and warns where that matters. The
thin-walled section solved with its twist has it, but keeps the corners of a closed cell
rigid, which off-axis plies do not (R12 section 8).
"""

import warnings

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, create_default_library

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate

E, NU = 70e9, 0.3
ISO = SolidMaterial.isotropic(E, NU, 2700.0)
ISO_WALL = WallLaminate.isotropic(E, NU, 2e-3)


def _wall(angles, t=1e-3):
    return WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("T300/5208"), angles, t))


def _geometry(points, closed):
    n = len(points)
    ends = [(i + 1, i % n + 2 if i + 1 < n else 1) for i in range(n if closed else n - 1)]
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, a, b, 1) for i, (a, b) in enumerate(ends)])


BOX = _geometry([(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)], True)
CHANNEL = _geometry([(0.0375, -0.05), (-0.0125, -0.05), (-0.0125, 0.05), (0.0375, 0.05)], False)
STRIP = _geometry([(-0.1, 0.0), (0.1, 0.0)], False)


def _thin(geometry, laminate, **kw):
    return SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(geometry, {1: laminate}, **kw))


def _solid(b, h):
    return SectionAnalysis.from_solid(SolidSectionAnalysis(SectionMesh.rectangle(b, h, 12, 6, ISO)))


def _given(J_over_I_p):
    return SectionAnalysis.from_isotropic(E=E, G=E / 2.6, A=1e-2, I_XX=8e-6, I_YY=8e-6, J_t=J_over_I_p * 16e-6)


@pytest.mark.parametrize("make, reason", [
    (lambda: _thin(BOX, ISO_WALL), "closed or compact"),
    (lambda: _thin(BOX, _wall([0, 0, 0, 0])), "closed or compact"),
    (lambda: _thin(BOX, _wall([30] * 4)), "closed or compact and of unbalanced plies"),
    (lambda: _thin(CHANNEL, _wall([30] * 4)), "of unbalanced plies"),
    (lambda: _solid(0.1, 0.1), "closed or compact"),
    (lambda: _solid(0.1, 0.05), "closed or compact"),
    (lambda: _given(1.0), "closed or compact"),
], ids=["box", "UD box", "[30] box", "[30] channel", "square bar", "2:1 bar", "given round bar"])
def test_with_pretwist_warns_where_the_coupling_is_too_large(make, reason):
    with pytest.warns(UserWarning, match=f"it is {reason} \\(D6 SA-005\\)"):
        make().with_pretwist(0.1)


@pytest.mark.parametrize("make", [
    lambda: _thin(CHANNEL, ISO_WALL),
    lambda: _thin(CHANNEL, _wall([45, -45, -45, 45])),
    lambda: _thin(STRIP, _wall([0, 90, 90, 0])),
    lambda: _solid(0.1, 0.005),
    lambda: _given(0.01),
], ids=["channel", "[45/-45]s channel", "flat strip", "20:1 bar", "given open section"])
def test_with_pretwist_does_not_warn_where_it_is_right(make):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        make().with_pretwist(0.1)


def _rate(make, k=1e-3):
    """The extension-twist stiffness per unit rate, ``(K(k) - K(-k)) / 2k``."""
    return (make((0.0, 0.0, k)).stiffness[2, 5] - make((0.0, 0.0, -k)).stiffness[2, 5]) / (2 * k)


@pytest.mark.parametrize("angles, thin_over_solid", [([0, 90, 90, 0], 1.05), ([45, -45, -45, 45], 0.55), ([30] * 4, 0.72)])
def test_reach_of_the_solved_thin_walled_section(angles, thin_over_solid):
    """R12 section 8's table, to 0.03. ``WallMesh`` with corners that strain is within 4 % of the 2D
    section at every layup, whose own mesh is good to 2 %."""
    lam = {1: _wall(angles)}
    mesh = SectionMesh.from_thin_walled(BOX, lam, elements_along=8)
    walls = WallMesh.from_thin_walled(BOX, lam, elements_along=3, corners="straining")
    solid, strained = (_rate(lambda r, m=m: SectionAnalysis.from_solid(SolidSectionAnalysis(m, initial_curvature=r)))
                       for m in (mesh, walls))
    thin = _rate(lambda r: _thin(BOX, lam[1], initial_curvature=r))
    assert thin / solid == pytest.approx(thin_over_solid, abs=0.03)
    assert strained / solid == pytest.approx(1.0, abs=0.04)
    assert np.sign(thin) == np.sign(solid)


@pytest.mark.parametrize("laminate, over_solid", [(ISO_WALL, 1.05), (_wall([45, -45, -45, 45]), 0.55)], ids=["isotropic", "[45/-45]s"])
def test_reach_of_the_changing_gbt_section(laminate, over_solid):
    """R12 section 8: the untwist per unit tension of a GBT section whose neighbours are turned, over the 2D section's, to
    0.04. What changes sign with the twist is taken on both sides."""
    lam, k, step, modes = {1: laminate}, 0.01, 0.1, 4

    def turned(angle):
        c, s = np.cos(angle), np.sin(angle)
        points = {i: (c * y - s * z, s * y + c * z) for i, (y, z) in BOX.points.items()}
        return ThinWalledSectionAnalysis(MidlineGeometry(points, BOX.walls), lam, hoop="restrained")

    def gbt(rate):
        s = SectionAnalysis.from_thin_walled(turned(0.0), gbt_modes=modes, gbt_step=step,
                                             gbt_neighbours=[turned(-rate * j * step) for j in (-2, -1, 1, 2)])
        # the uniform state: warping and distortion constant along the beam and free
        w, n = s.gbt_sv_modes, s.gbt_stiffness.shape[0]
        free = np.r_[0:6, 6 + w:6 + 2 * w, n - modes:n]
        return np.linalg.inv(s.gbt_stiffness[np.ix_(free, free)])[5, 2]

    mesh = SectionMesh.from_thin_walled(BOX, lam, elements_along=6)

    def solid(rate):
        an = SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, rate))
        return np.linalg.inv(SectionAnalysis.from_solid(an).stiffness)[5, 2]

    assert (gbt(k) - gbt(-k)) / (solid(k) - solid(-k)) == pytest.approx(over_solid, abs=0.04)
