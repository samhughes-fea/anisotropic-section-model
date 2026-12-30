"""Walls far shorter than the section they are part of (TW-007): the section that moves in its own plane
gives the stiffness and wall strains it has without them, straight, curved and tapered."""

from __future__ import annotations

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, section_derivative
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery
from anisotropic_section_model.thin_walled.taper import section_taper

GLASS = card_from_constants(38e9, 9e9, 4e9, 0.28, 4e9, 3e9, rho=1900.0,
                            hygrothermal=HygrothermalProperties(7e-6, 25e-6))
LAMINATES = {1: WallLaminate([make_ply(GLASS, 2e-3, 45.0), make_ply(GLASS, 2e-3, 0.0)])}
FORCES = np.array([1e4, 1e3, 2e3, 5e2, 3e2, 1e3])
CURVED = (0.02, 0.03, 0.1)
#: relative lengths of the tiny walls: a trailing edge's of published blades, and a round cut's
TINY = [1e-6, 5e-9]


def _closed(points, web, tiny_at=(), tiny=None):
    """A closed section through ``points`` with a web between two of them (its last wall); each of
    ``tiny_at`` gets a second point ``tiny`` along the wall that follows it."""
    ring, of = [], {}
    for i, p in enumerate(points):
        of[i] = len(ring) + 1
        ring.append(tuple(p))
        if tiny is not None and i in tiny_at:
            along = np.subtract(points[(i + 1) % len(points)], p)
            ring.append(tuple(p + tiny * along / np.linalg.norm(along)))
    n = len(ring)
    walls = [MidlineWall(i, i, i % n + 1, 1) for i in range(1, n + 1)] + [MidlineWall(n + 1, of[web[0]], of[web[1]], 1)]
    return MidlineGeometry(dict(enumerate(ring, start=1)), walls)


def _round(tiny=None, size=1.0):
    """An ellipse of 40 walls, with tiny walls side by side a quarter of the way round and one at its end."""
    a = np.linspace(0.0, 2.0 * np.pi, 41)[:-1]
    return _closed(size * np.column_stack([0.5 * np.cos(a), 0.45 * np.sin(a)]), (8, 32), (5, 20), tiny)


def _aerofoil(tiny=None):
    """A sharp trailing edge, with a tiny wall in the skin beside it."""
    x = 0.5 * (1.0 + np.cos(np.linspace(0.0, np.pi, 21)))
    y = 0.6 * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    upper = np.column_stack([x, y])
    return _closed(np.vstack([upper, upper[-2:0:-1] * [1.0, -1.0]]), (12, 28), (0,), tiny)


def _analysis(section, **options):
    return ThinWalledSectionAnalysis(section, LAMINATES, **options)


def _off(got, want):
    return float(np.abs(np.asarray(got) - want).max() / np.abs(want).max())


@pytest.mark.parametrize("section", [_round, _aerofoil])
@pytest.mark.parametrize("tiny", TINY)
def test_the_section_is_the_one_without_them(section, tiny):
    a, b = _analysis(section(tiny)), _analysis(section())
    assert _off(a.stiffness, b.stiffness) < 1e-7
    assert _off(a.benscoter_stiffness, b.benscoter_stiffness) < 1e-7
    assert _off(a.third_order_stiffness, b.third_order_stiffness) < 1e-7
    assert a.warping_constant == pytest.approx(b.warping_constant, rel=1e-5)
    load = HygrothermalState(-60.0)
    assert _off(a.hygrothermal(load).free_strains, b.hygrothermal(load).free_strains) < 1e-6


@pytest.mark.parametrize("tiny", TINY)
def test_the_strains_of_a_trailing_edge_skin(tiny):
    """In the tiny wall at the trailing edge, the skin next to it and the web. At 1e-6 of the chord the
    stiffness was within 0.05 %, yet the skin's strains were 6 % off and the web's 54 %."""
    a, b = _analysis(_aerofoil(tiny)), _analysis(_aerofoil())
    web_a, web_b = (an.section.walls[-1].wall_id for an in (a, b))
    for (wall, s), (wall0, s0) in [((1, 0.5 * tiny), (1, 0.5 * tiny)), ((2, 2e-3), (1, 2e-3 + tiny)),
                                   ((web_a, 0.02), (web_b, 0.02))]:
        assert _off(a.law_strains_at(wall, s, FORCES), b.law_strains_at(wall0, s0, FORCES)) < 1e-5
        got, want = (np.vstack([p.stress_wall for p in SaintVenantRecovery(an).at(w, at, FORCES).plies])
                     for an, w, at in ((a, wall, s), (b, wall0, s0)))
        assert _off(got, want) < 1e-5


@pytest.mark.parametrize("tiny", [1e-5, *TINY])
def test_a_curved_and_twisted_beam(tiny):
    a, b = _analysis(_round(tiny), initial_curvature=CURVED), _analysis(_round(), initial_curvature=CURVED)
    assert _off(a.stiffness, b.stiffness) < 1e-6
    assert _off(a.flexibility, b.flexibility) < 5e-6


@pytest.mark.parametrize("tiny", TINY)
def test_a_tapered_section(tiny):
    """Its stiffness is the station's with the taper's coupling, here with tiny walls at both ends. The whole coupling
    comes from differences between sections a ten-thousandth of their size apart, which magnify the walls' rounding."""
    def tapered(tiny):
        taper = section_taper(_round(tiny, 1.02), _round(tiny, 0.98), LAMINATES, 0.5)
        return _analysis(_round(tiny)).stiffness, taper.coupling, taper.shear, taper.matrix()

    for got, want, limit in zip(tapered(tiny), tapered(None), (1e-6, 1e-6, 1e-6, 1e-4)):
        assert _off(got, want) < limit


@pytest.mark.parametrize("curvature", [None, CURVED])
@pytest.mark.parametrize("param", [LayupParameter(1, 0, "angle"), LayupParameter(1, 1, "thickness")])
def test_layup_derivatives(param, curvature):
    a, b = (section_derivative(_analysis(_round(t), initial_curvature=curvature), param) for t in (TINY[-1], None))
    assert _off(a.stiffness, b.stiffness) < 1e-5


def test_the_2d_section_never_lost_them():
    K, K0 = (SolidSectionAnalysis(SectionMesh.from_thin_walled(_round(t), LAMINATES, elements_along=1, rows_per_ply=1)
                                  ).stiffness for t in (TINY[-1], None))
    assert _off(K, K0) < 1e-4


@pytest.mark.parametrize("ratio", [1.0, 0.98])
def test_a_round_cut_of_the_geometry_kernel(ratio):
    """A web foot on an outline sample left walls of 5e-9 m in the cut (kernel BG-231): ``EA`` was 200 times low."""
    pytest.importorskip("implicit_geometry_kernel")
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
    from laminate_constitutive_model import Laminate

    from anisotropic_section_model import ThinWalledSection

    foil = Airfoil.ellipse(ratio)
    blade = BladeGeometry([Station(z, 1.0, foil, pitch_axis=0.5) for z in (0.0, 6.0)], "2A-F-LC-0R", 4e-3, 4e-3, 4e-3,
                          pitch_axis=0.5)
    cut = blade.section_at(3.0)
    laminates = {w.label: Laminate([make_ply(GLASS, w.thickness, 0.0)]) for w in cut.walls}
    moving, rigid = (ThinWalledSection.from_geometry(cut, laminates, wall_bending=b).analysis.classical_stiffness
                     for b in ("deformable", "restrained"))
    assert np.diag(moving) == pytest.approx(np.diag(rigid), rel=2e-3)


@pytest.mark.parametrize("hoop", ["deformable", "restrained"])
@pytest.mark.parametrize("tiny", [1e-5, *TINY])
def test_through_thickness_stresses_inside_a_tiny_wall(tiny, hoop):
    """TW-008: ``sigma_33`` takes two rates along the wall, which were the strains' round-off. It and the
    transverse shears stay far below the in-plane stress, and their derivatives below its derivatives."""
    an = _analysis(_aerofoil(tiny), hoop=hoop)
    check = SectionStrength.from_thin_walled(an, material_strength(Xt=1e9, Xc=6e8, Yt=5e7, Yc=1.5e8, S12=7e7),
                                             points_per_wall=1, walls=[1])
    for stress in (check.stresses(FORCES), check.stress_derivative(LayupParameter(1, 1, "thickness"), FORCES),
                   check.stress_derivative(LayupParameter(1, 0, "angle"), FORCES)):
        largest = np.abs(stress).max(axis=0)
        assert largest[2] < 1e-3 * largest[0]
        assert largest[3:5].max() < 2e-2 * largest[0]
