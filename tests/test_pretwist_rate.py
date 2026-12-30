"""``pretwist_rate``: ``with_pretwist`` from the solved first-order rate (D6 SA-005, R9 section 3.10)."""

import dataclasses
import warnings

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, create_default_library

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.taper import solid_section_taper
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, SectionTaper, WallLaminate

E, NU = 70e9, 0.3
ISO = SolidMaterial.isotropic(E, NU, 2700.0)
CFRP = create_default_library().get("T300/5208")


def _closed(points, laminate, along):
    n = len(points)
    g = MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                        [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)])
    return SectionMesh.from_thin_walled(g, {1: laminate}, elements_along=along)


def _plies(angles):
    return WallLaminate.from_laminate(Laminate.from_angles(CFRP, angles, 1e-3))


#: a deep nose and a thin tail, the beam axis in the nose: shear centre and centroid well off the axis
WIDE = [(-0.30, -0.03), (-0.2, -0.09), (0, -0.11), (0.35, -0.05), (0.70, -0.004), (0.70, 0.004), (0.35, 0.03),
        (0, 0.09), (-0.2, 0.08), (-0.30, 0.03)]
_t = 2 * np.pi * np.arange(16) / 16
ROUND = [(0.115 * np.cos(t) + 0.05 + 0.02 * np.cos(2 * t), 0.1 * np.sin(t)) for t in _t]

MESHES = {
    "square bar": lambda: SectionMesh.rectangle(0.1, 0.1, 8, 8, ISO),
    "wide, isotropic": lambda: _closed(WIDE, WallLaminate.isotropic(E, NU, 4e-3), 2),
    "wide, [30]": lambda: _closed(WIDE, _plies([30] * 4), 2),
    "nearly round, isotropic": lambda: _closed(ROUND, WallLaminate.isotropic(E, NU, 4e-3), 2),
}


@pytest.fixture(scope="module", params=list(MESHES))
def case(request):
    mesh = MESHES[request.param]()
    return request.param, mesh, SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), pretwist_rate=True)


def _size(s):
    d = np.sqrt(np.diag(s.stiffness))
    return np.outer(d, d)


def _turned(mesh, angle):
    """``mesh`` turned by ``angle`` about ``+Z`` of B, its walls' plies with it."""
    c, s = np.cos(angle), np.sin(angle)
    Y, X = mesh.nodes.T
    return dataclasses.replace(mesh, nodes=np.column_stack([s * X + c * Y, c * X - s * Y]))


def test_square_bar_has_the_closed_form_rate():
    """``E (I_p - J_t)`` for extension with twist, ``J_t = 0.140577 b^4`` (Timoshenko), to the mesh's 1e-3."""
    b = 0.1
    s = SectionAnalysis.from_solid(SolidSectionAnalysis(SectionMesh.rectangle(b, b, 12, 12, ISO)), pretwist_rate=True)
    assert s.pretwist_rate[2, 5] == pytest.approx(E * (b**4 / 6 - 0.140577 * b**4), rel=1e-3 / 0.157)


def test_with_pretwist_is_the_odd_part_of_the_solved_section(case):
    """What changes sign with the twist, at a rate 5 times the step of ``pretwist_rate``; the solved
    section's third order is below the tolerance there, and grows to a fifth of the first at ten times that rate on the wide [30]
    section: the twist loads the soft distortion of a thin cell (R9 section 3.10)."""
    _, mesh, s = case
    k = 5e-4 / np.abs(mesh.nodes).max()

    def odd(section):
        a, b = section(k), section(-k)
        return (a.stiffness - b.stiffness) / 2, (a.classical_stiffness - b.classical_stiffness) / 2

    ours = odd(s.with_pretwist)
    solved = odd(lambda q: SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, q))))
    cl = np.sqrt(np.diag(s.classical_stiffness))
    for a, b, size in zip(ours, solved, (_size(s), np.outer(cl, cl))):
        np.testing.assert_allclose(a / size, b / size, rtol=0.0, atol=2e-3 * np.abs(b / size).max())


def test_which_couplings_the_helical_fibres_miss():
    """Bending about the chord with twist, which an edgewise load drives, is right without the warping on a wide section
    with its centroid off the axis (its fibres' lever about the axis carries it) and too large on a nearly round one.
    Extension with twist is too large on both. Code to code, against the solved rate."""
    ratio = {}
    for name in ("wide, isotropic", "nearly round, isotropic"):
        mesh = MESHES[name]()
        s = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), pretwist_rate=True)
        with pytest.warns(UserWarning, match="SA-005"):
            given = dataclasses.replace(s, pretwist_rate=None).with_pretwist(1e-3).stiffness - s.stiffness
        ratio[name] = given[2:4, 5] / (1e-3 * s.pretwist_rate[2:4, 5])
    np.testing.assert_allclose(ratio["wide, isotropic"], [1.11, 1.01], atol=0.02)
    assert np.all(ratio["nearly round, isotropic"] > 3.0)


def test_a_taper_from_fixed_axes_brings_the_rigid_shear_rows(case):
    """The section turned as it is, cut in fixed axes a distance apart: its Resal taper and the rate without its rigid
    part add up to the solved rate."""
    _, mesh, s = case
    k = 1e-4 / np.abs(mesh.nodes).max()
    d = 0.1
    taper = solid_section_taper(_turned(mesh, -0.5 * k * d), _turned(mesh, 0.5 * k * d), d)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        out = s.with_taper(taper).with_pretwist(k, taper_in_fixed_axes=True)
        other = s.with_pretwist(k, taper_in_fixed_axes=True).with_taper(taper)
    np.testing.assert_allclose((out.stiffness - s.stiffness - k * s.pretwist_rate) / _size(s), 0.0, atol=5e-7)
    np.testing.assert_allclose(other.stiffness, out.stiffness, rtol=1e-9, atol=1e-9 * _size(s).max())
    twice = s.with_taper(taper).with_pretwist(k, taper_in_fixed_axes=False)
    assert np.abs((twice.stiffness - out.stiffness) / _size(s)).max() > 1e-5


def test_warns_where_the_taper_may_count_twice(case):
    _, mesh, s = case
    taper = SectionTaper(np.full((3, 2), 10.0), np.zeros((2, 2)))
    with pytest.warns(UserWarning, match="counted twice"):
        s.with_taper(taper).with_pretwist(1e-3)
    with pytest.warns(UserWarning, match="counted twice"):
        s.with_pretwist(1e-3).with_taper(taper)
    with warnings.catch_warnings():
        warnings.simplefilter("error")          # nor does the SA-005 warning fire
        s.with_pretwist(1e-3)
        s.with_pretwist(1e-3, taper_in_fixed_axes=False).with_taper(taper)


def test_twist_never_loses_stiffness(case):
    """With extension and bending free, either way round."""
    _, mesh, s = case
    base = 1.0 / np.linalg.inv(s.classical_stiffness)[3, 3]
    q = 1e-2 / np.abs(mesh.nodes).max()
    both = [1.0 / np.linalg.inv(s.with_pretwist(k).classical_stiffness)[3, 3] for k in (q, -q)]
    assert np.mean(both) >= base * (1.0 - 1e-5)


def test_what_the_rate_does_not_reach_raises():
    mesh = SectionMesh.rectangle(0.1, 0.05, 6, 4, ISO)
    an = SolidSectionAnalysis(mesh)
    s = SectionAnalysis.from_solid(an, pretwist_rate=True)
    assert SectionAnalysis.from_solid(an).pretwist_rate is None
    assert s.benscoter_stiffness is not None
    out = s.with_pretwist(0.1)
    assert out.benscoter_stiffness is None and out.benscoter_geometric_terms is None
    with pytest.raises(ValueError, match="already applied"):
        out.with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="GBT matrices"):
        SectionAnalysis.from_solid(an, gbt=True, pretwist_rate=True).with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="a mode basis"):
        SectionAnalysis.from_solid(an, mode_basis="beam", pretwist_rate=True).with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="damping"):
        dataclasses.replace(s, damping=np.zeros((6, 6))).with_pretwist(0.1)
    with pytest.raises(ValueError, match="solved with its pretwist"):
        SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0, 0, 0.1)), pretwist_rate=True)
    with pytest.raises(NotImplementedError, match="taper_rates"):
        SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, taper_rates=0.01 * mesh.nodes), pretwist_rate=True)
    with pytest.raises(ValueError, match="only a section with a pretwist_rate"):
        SectionAnalysis.from_solid(an).with_pretwist(0.1, taper_in_fixed_axes=False)
    with pytest.raises(ValueError, match="too fast"):
        s.with_pretwist(200.0)
