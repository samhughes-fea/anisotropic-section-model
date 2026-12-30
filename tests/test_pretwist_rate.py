"""``pretwist_rate``: ``with_pretwist`` from the solved first-order rate (D6 SA-005, R9 section 3.10)."""

import dataclasses
import warnings

import numpy as np
import pytest
from laminate_constitutive_model import Laminate, Ply, create_default_library

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis, solid_section_derivative
from anisotropic_section_model.solid.taper import solid_section_taper
from anisotropic_section_model.thin_walled import (LayupParameter, MidlineGeometry, MidlineWall, SectionTaper, WallLaminate,
                                                    section_analysis_derivative)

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
    return request.param, mesh, SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), pretwist_rate=True, benscoter=False)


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
    s = SectionAnalysis.from_solid(SolidSectionAnalysis(SectionMesh.rectangle(b, b, 12, 12, ISO)), pretwist_rate=True, benscoter=False)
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
        s = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), pretwist_rate=True, benscoter=False)
        with pytest.warns(UserWarning, match="SA-005"):
            given = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh)).with_pretwist(1e-3).stiffness - s.stiffness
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


def _moved(mesh, by, angle):
    c, n = np.cos(angle), np.sin(angle)
    return dataclasses.replace(mesh, nodes=mesh.nodes @ np.array([[c, n], [-n, c]]) + np.array(by))


def _channel():
    g = MidlineGeometry({1: (0.1, 0.05), 2: (0.0, 0.05), 3: (0.0, -0.05), 4: (0.1, -0.05)},
                        [MidlineWall(i, i, i + 1, 1) for i in (1, 2, 3)])
    return SectionMesh.from_thin_walled(g, {1: WallLaminate.isotropic(E, NU, 4e-3)}, elements_along=8)


@pytest.mark.parametrize("make, tol", [
    (lambda: SectionMesh.rectangle(0.1, 0.1, 12, 12, ISO), 0.10),
    (lambda: SectionMesh.rectangle(0.1, 0.05, 16, 8, ISO), 0.10),
    (lambda: SectionMesh.rectangle(0.11, 0.032, 16, 6, SolidMaterial.isotropic(E, 0.22, 2700.0)), 0.10),
    (lambda: SectionMesh.rectangle(0.1, 0.01, 20, 4, ISO), 0.02),
    (lambda: _moved(SectionMesh.rectangle(0.1, 0.01, 20, 4, ISO), (0.03, 0.02), 0.5), 0.02),
    (_channel, 0.03),
], ids=["1:1", "2:1", "1.1 x 0.32", "10:1", "10:1 turned, off the axis", "channel"])
def test_the_twist_stiffness_is_near_the_solved_one(make, tol):
    """Code to code: (R9.17) against the even part of the section solved with its twist. It is a fit,
    so the tolerance is what R9 section 3.10 says of it, not round-off."""
    mesh = make()
    s = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), pretwist_rate=True, benscoter=False)
    k = 1e-2 / np.abs(mesh.nodes).max()

    def even(section):
        return np.mean([section(q).classical_stiffness[3, 3] for q in (k, -k)]) - s.classical_stiffness[3, 3]

    solved = even(lambda q: SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, q))))
    assert even(s.with_pretwist) == pytest.approx(solved, rel=tol)


def test_twist_never_loses_stiffness(case):
    """With extension and bending free, either way round."""
    _, mesh, s = case
    base = 1.0 / np.linalg.inv(s.classical_stiffness)[3, 3]
    q = 1e-2 / np.abs(mesh.nodes).max()
    both = [1.0 / np.linalg.inv(s.with_pretwist(k).classical_stiffness)[3, 3] for k in (q, -q)]
    assert np.mean(both) >= base * (1.0 - 1e-5)


def test_warns_where_the_solved_twist_softens_a_cell():
    """A 1 m x 0.4 m box of 8 mm walls. Code to code: ``G J / (1 + b k^2)`` (R9.19) against the section solved
    with its twist, to 1e-2 of ``G J``. A web takes most of it, and a bar stiffens instead."""
    corners = {1: (-0.2, -0.5), 2: (-0.2, 0.0), 3: (-0.2, 0.5), 4: (0.2, 0.5), 5: (0.2, 0.0), 6: (0.2, -0.5)}
    walls = [MidlineWall(i, i, i % 6 + 1, 1) for i in range(1, 7)]

    def section(web):
        g = MidlineGeometry(corners, walls + [MidlineWall(7, 2, 5, 1)] * web)
        return SectionMesh.from_thin_walled(g, {1: WallLaminate.isotropic(E, NU, 8e-3)}, elements_along=4)

    def built(mesh):
        return SectionAnalysis.from_solid(SolidSectionAnalysis(mesh), pretwist_rate=True, benscoter=False)

    mesh, k = section(0), 0.03
    box, webbed, bar = built(mesh), built(section(1)), built(SectionMesh.rectangle(0.1, 0.1, 8, 8, ISO))
    solved = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, k)))
    left = solved.classical_stiffness[3, 3] / box.classical_stiffness[3, 3]
    assert left < 0.8
    assert 1.0 / (1.0 + box.pretwist_softening * k**2) == pytest.approx(left, abs=1e-2)
    with pytest.warns(UserWarning, match="torsional stiffness is about"):
        box.with_pretwist(k)
    assert 0.0 < webbed.pretwist_softening < 0.1 * box.pretwist_softening
    assert bar.pretwist_softening < 0.0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        box.with_pretwist(0.005)
        webbed.with_pretwist(k)
        bar.with_pretwist(2.0)


def test_what_the_rate_does_not_reach_raises():
    mesh = SectionMesh.rectangle(0.1, 0.05, 6, 4, ISO)
    an = SolidSectionAnalysis(mesh)
    s = SectionAnalysis.from_solid(an, pretwist_rate=True, benscoter=False)
    assert SectionAnalysis.from_solid(an).pretwist_rate is None
    with pytest.raises(NotImplementedError, match="Benscoter data"):
        SectionAnalysis.from_solid(an, pretwist_rate=True).with_pretwist(0.1)
    assert s.benscoter_stiffness is None and s.benscoter_geometric_terms is None
    out = s.with_pretwist(0.1)
    with pytest.raises(ValueError, match="already applied"):
        out.with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="GBT matrices"):
        SectionAnalysis.from_solid(an, gbt=True, pretwist_rate=True, benscoter=False).with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="a mode basis"):
        SectionAnalysis.from_solid(an, mode_basis="beam", pretwist_rate=True, benscoter=False).with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="damping"):
        dataclasses.replace(s, damping=np.zeros((6, 6))).with_pretwist(0.1)
    with pytest.raises(ValueError, match="solved with its pretwist"):
        SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0, 0, 0.1)), pretwist_rate=True, benscoter=False)
    with pytest.raises(NotImplementedError, match="taper_rates"):
        SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, taper_rates=0.01 * mesh.nodes), pretwist_rate=True, benscoter=False)
    with pytest.raises(ValueError, match="only a section with a pretwist_rate"):
        SectionAnalysis.from_solid(an).with_pretwist(0.1, taper_in_fixed_axes=False)
    with pytest.raises(ValueError, match="needs pretwist_rate=True"):
        SectionAnalysis.from_solid(an, benscoter=False)
    with pytest.raises(ValueError, match="too fast"):
        s.with_pretwist(200.0)


# ------------------------------------------------------------------ layup derivatives
BOX = [(-0.15, -0.05), (0.25, -0.05), (0.25, 0.05), (-0.15, 0.05)]
PLIES = ([30.0, 30.0, -45.0, 0.0], [1e-3] * 4)


def _station(kind, step):
    angles, t = list(PLIES[0]), list(PLIES[1])
    if kind == "angle":
        angles[1] += step
    else:
        t[1] += step
    laminate = WallLaminate([Ply(material=CFRP, angle=a, thickness=x) for a, x in zip(angles, t)])
    an = SolidSectionAnalysis(_closed(BOX, laminate, 2))
    return an, SectionAnalysis.from_solid(an, pretwist_rate=True, benscoter=False)


@pytest.mark.parametrize("kind, step, tol", [("angle", 5e-2, 1e-5), ("thickness", 1e-6, 1e-5)])
def test_the_layup_derivative_of_a_pretwisted_section(kind, step, tol):
    """Against central differences of sections built again, whose next term is ``step^2`` and round-off over ``step``."""
    an, s = _station(kind, 0.0)
    d = section_analysis_derivative(s, solid_section_derivative(an, LayupParameter(1, 1, kind), pretwist_rate=True))
    ends = [_station(kind, x)[1] for x in (step, -step)]
    fd = (ends[0].pretwist_rate - ends[1].pretwist_rate) / (2 * step)
    size = _size(s) * np.abs(fd / _size(s)).max()
    np.testing.assert_allclose(d.pretwist_rate / size, fd / size, rtol=0.0, atol=tol)
    k = 0.05
    for flag in (False, True):
        out = d.with_pretwist(s, k, taper_in_fixed_axes=flag)
        a, b = (e.with_pretwist(k, taper_in_fixed_axes=flag) for e in ends)
        for name in ("stiffness", "classical_stiffness"):
            # the pretwist's own share, with and without on both sides
            fd = (getattr(a, name) - getattr(ends[0], name) - getattr(b, name) + getattr(ends[1], name)) / (2 * step)
            scale = np.abs(fd).max()
            np.testing.assert_allclose((getattr(out, name) - getattr(d, name)) / scale, fd / scale, rtol=0.0, atol=2 * tol)


def test_the_derivative_refuses_what_it_does_not_have():
    an, s = _station("angle", 0.0)
    d = section_analysis_derivative(s, solid_section_derivative(an, LayupParameter(1, 1, "angle")))
    assert d.pretwist_rate is None
    with pytest.raises(ValueError, match="pretwist_rate=True"):
        d.with_pretwist(s, 0.1)
    with pytest.raises(ValueError, match="no pretwist_rate"):
        d.with_pretwist(SectionAnalysis.from_solid(an), 0.1)
    assert d.with_pretwist(s, 0.0) is d
