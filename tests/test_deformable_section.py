"""The standard thin-walled section moves in its own plane (``hoop="deformable"``, R2 section 6): its
element is exact with one per wall, its stresses are in equilibrium with free faces, its fields
have exact layup derivatives, and it agrees with 2D solids where a rigid section cannot."""

from __future__ import annotations

import importlib.util
import tracemalloc
from pathlib import Path

import numpy as np
import pytest
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalProperties
from shell_fem import Laminate, create_default_library

from anisotropic_section_model import ThinWalledSection
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.thin_walled.in_plane import ring_shapes
from anisotropic_section_model.thin_walled.initial_curvature import _Model
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, _engine_section_derivative
from anisotropic_section_model.thin_walled.section_analysis import T_RATE
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

BENCH = Path(__file__).resolve().parents[1] / "benchmarks" / "two_cell_web_shear"
_spec = importlib.util.spec_from_file_location("two_cell_web_shear", BENCH / "run.py")
run = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(run)

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, rho=1600.0,
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
#: flanges, outer webs and inner web, none of them balanced or symmetric
PLIES = {1: [(20.0, 1.5e-3), (-45.0, 1e-3), (0.0, 1e-3)], 2: [(45.0, 1e-3), (10.0, 1.5e-3)],
         3: [(-30.0, 1e-3), (60.0, 1e-3)]}
FORCES = np.array([1e4, 200.0, -300.0, 400.0, 500.0, 60.0])


def _laminates(param=None, h=0.0):
    out = {}
    for lid, plies in PLIES.items():
        plies = [list(p) for p in plies]
        if param is not None and param.laminate_id == lid:
            plies[param.ply][0 if param.kind == "angle" else 1] += h
        out[lid] = WallLaminate([make_ply(CARBON, t, a) for a, t in plies])
    return out


def _two_cell(param=None, h=0.0, **options):
    return ThinWalledSectionAnalysis(run.geometry(1, 2, 3), _laminates(param, h), **options)


def _relative(K, K0):
    d = np.sqrt(np.abs(np.diag(K0)))
    return float(np.abs((K - K0) / np.outer(d, d)).max())


# ---------------------------------------------------------------------- the element
def test_the_elements_strains_are_the_derivatives_of_its_displacements():
    le, h = 0.3, 1e-5
    for x in (0.1, 0.45, 0.8):
        a, m, b = (ring_shapes(x + d, le) for d in (-h, 0.0, h))
        np.testing.assert_allclose((b.u_s - a.u_s) / (2 * h * le), m.eps_ss, atol=1e-6 * np.abs(m.eps_ss).max())
        np.testing.assert_allclose((b.u_n - a.u_n) / (2 * h * le), m.beta, atol=1e-6 * np.abs(m.beta).max())
        np.testing.assert_allclose((b.beta - a.beta) / (2 * h * le), -m.kappa_ss, atol=1e-6 * np.abs(m.kappa_ss).max())


def test_it_is_the_default_and_the_rigid_section_an_option():
    assert _two_cell().hoop == "deformable" and _two_cell().deformable
    assert not _two_cell(hoop="free").deformable
    with pytest.raises(ValueError, match="hoop must be"):
        _two_cell(hoop="rigid")


def test_one_element_per_wall_is_exact():
    one, four = _two_cell(), _two_cell(n_sub=4)
    assert _relative(four.stiffness, one.stiffness) < 1e-9
    assert _relative(four.benscoter_stiffness, one.benscoter_stiffness) < 1e-9
    assert four.warping_constant == pytest.approx(one.warping_constant, rel=1e-9)
    for s in (0.01, 0.13):
        e = one.law_strains_at(5, s, FORCES)
        np.testing.assert_allclose(four.law_strains_at(5, s, FORCES), e, atol=1e-7 * np.abs(e).max())


def test_the_curved_beams_model_gives_it_at_zero_rates():
    an = _two_cell()
    K0 = np.linalg.inv(_Model(an, (0.0, 0.0, 0.0)).flexibility(T_RATE))
    assert _relative(K0, an.stiffness) < 1e-9
    tiny = _two_cell(initial_curvature=(1e-9, -1e-9, 1e-9)).stiffness
    assert _relative(tiny, an.stiffness) < 1e-7


# ---------------------------------------------------------------------- equilibrium
def test_the_wall_resultants_add_up_to_the_section_forces():
    an = _two_cell()
    total = np.zeros(6)
    for p in an._gauss_points:
        g = p.law
        Phi = g.strains(*(an._solution[k] for k in ("P0", "P1", "W0", "W1")))
        N, dN = g.K @ Phi @ FORCES, g.K @ Phi @ T_RATE @ FORCES
        # the Kirchhoff transverse force dM_xx/dx carries its share of the shear forces
        total += g.weight * (g.Z.T @ N - g.Y.T @ dN)
    np.testing.assert_allclose(total, FORCES, rtol=1e-8, atol=1e-6 * np.abs(FORCES).max())


def test_the_recovered_stresses_leave_the_wall_faces_free():
    """Interlaminar stresses integrated up from one face vanish at the other: ``dN_xs/dx + dN_ss/ds``
    and ``dN_xx/dx + dN_xs/ds`` are zero, and ``dQ_x/dx + dQ_s/ds`` with them. The rigid section
    leaves the second and third to chance: its walls carry no hoop force."""
    an = _two_cell()
    recovery = SaintVenantRecovery(an)
    seen = 0.0
    for wall in (2, 6, 7):
        plies = recovery.at(wall, 0.07, FORCES).plies
        scale = max(max(abs(p.tau_xn), abs(p.tau_sn)) for p in plies)
        seen = max(seen, scale)
        top = plies[-1]
        assert abs(top.tau_xn) < 1e-5 * scale
        assert abs(top.tau_sn) < 1e-5 * scale
        assert abs(top.sigma_nn) < 1e-4 * max(abs(p.sigma_nn) for p in plies) + 1e-9 * scale
    assert seen > 0.0


# ---------------------------------------------------------------------- against solids
@pytest.mark.parametrize("walls, rigid, deformable", [
    # GA_y, GA_z and web shear: at least the rigid section's error, at most the deformable one's
    ("carbon +-45", (0.0, 1.3, 0.75), (0.007, 0.01, 0.02)),
    ("carbon 20 all round, +-45 inner web", (20.0, 0.0, 0.05), (0.03, 0.005, 0.005)),
])
def test_composite_boxes_agree_with_conforming_solids(walls, rigid, deformable):
    row = run.composite_case(walls, 4e-3, along=16)
    assert np.all(np.abs(run.composite_errors(row, "rigid")) >= rigid)
    assert np.all(np.abs(run.composite_errors(row, "deformable")) < deformable)


def test_a_strip_bends_across_its_width_under_a_shear_force_normal_to_it():
    """Walls all in one plane are rigid to a shear force across them in a rigid section, which has no
    6 x 6 stiffness then. The strip's anticlastic bending varies along the beam and twists it:
    that is most of a wide strip's shear flexibility."""
    geo = MidlineGeometry({1: (-0.02, 0.0), 2: (0.0, 0.0), 3: (0.02, 0.0)},
                          [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)])
    lam = {1: WallLaminate.isotropic(70e9, 0.3, 2e-3, rho=2700.0)}
    solid = np.linalg.inv(SolidSectionAnalysis(
        SectionMesh.from_thin_walled(geo, lam, elements_along=20, rows_per_ply=2)).stiffness)
    F = ThinWalledSectionAnalysis(geo, lam).flexibility
    assert F[4, 4] == pytest.approx(solid[4, 4], rel=0.05)
    with pytest.raises(ValueError, match="unbounded"):
        ThinWalledSectionAnalysis(geo, lam, hoop="free").stiffness


def test_unsymmetric_walls_twist_and_warp_as_the_solid():
    """Walls of +30 on -30 want to bend round the section as they shear. In a closed cell under torque
    they cannot, so a section with free hoop bending is a third too soft in torsion."""
    points = {1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)}
    geo = MidlineGeometry(points, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    lam = {1: WallLaminate([make_ply(CARBON, 1e-3, a) for a in (30.0, -30.0)])}
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, lam, elements_along=12)).benscoter_stiffness
    thin = ThinWalledSectionAnalysis(geo, lam).benscoter_stiffness
    free = ThinWalledSectionAnalysis(geo, lam, hoop="free").benscoter_stiffness

    def torsion(K):
        return 1.0 / np.linalg.inv(K[:6, :6])[5, 5]
    assert torsion(thin) == pytest.approx(torsion(solid), rel=5e-3)
    assert torsion(free) < 0.7 * torsion(solid)
    assert thin[6, 6] == pytest.approx(solid[6, 6], rel=0.05)      # warping shear stiffness
    assert thin[7, 7] == pytest.approx(solid[7, 7], rel=0.02)      # warping constant


def test_walls_that_do_not_contract_need_no_movement():
    lam = {i: WallLaminate.isotropic(70e9, 0.0, 3e-3, rho=2700.0) for i in (1, 2, 3)}
    a, b = (ThinWalledSectionAnalysis(run.geometry(1, 2, 3), lam, hoop=h) for h in ("deformable", "free"))
    assert _relative(a.stiffness, b.stiffness) < 1e-9
    assert _relative(a.benscoter_stiffness, b.benscoter_stiffness) < 1e-9


# ---------------------------------------------------------------------- derivatives
@pytest.mark.parametrize("param, h", [(LayupParameter(1, 0, "angle"), 2e-2), (LayupParameter(2, 1, "thickness"), 1e-6),
                                      (LayupParameter(3, 1, "angle"), 2e-2)])
def test_layup_derivatives_match_differences(param, h):
    an = _two_cell()
    d = _engine_section_derivative(an, param, benscoter=True, geometric=True)
    rebuilt = [_two_cell(param, k * h) for k in (-2, -1, 1, 2)]

    def difference(get):
        a, b, c, e = (get(r) for r in rebuilt)
        return (a - 8.0 * b + 8.0 * c - e) / (12.0 * h)

    for got, get in ((d.stiffness, lambda a: a.stiffness), (d.benscoter_stiffness, lambda a: a.benscoter_stiffness),
                     (d.geometric_terms, lambda a: a.geometric_terms)):
        value = np.abs(get(an))
        size = value.max(axis=1, keepdims=True) if got.shape == (7, 6) else np.sqrt(np.outer(*[np.diag(value)] * 2))
        size = size * (0.01 if param.kind == "angle" else 300.0)        # per degree, per metre
        np.testing.assert_allclose(got / size, difference(get) / size, atol=1e-6)

    load = LinearSectionField(delta_temperature=-80.0, temperature_gradient=(100.0, -200.0))
    dT = hygrothermal_derivative(an, load, param)
    for name in ("free_strains", "forces"):
        want = difference(lambda a: getattr(a.hygrothermal(load), name))
        np.testing.assert_allclose(getattr(dT, name), want, atol=1e-5 * np.abs(want).max())


def test_curved_stiffness_derivative_matches_differences():
    param, h = LayupParameter(1, 0, "angle"), 1e-2
    rates = (0.05, -0.1, 0.3)
    got = _engine_section_derivative(_two_cell(initial_curvature=rates), param).stiffness
    want = (_two_cell(param, h, initial_curvature=rates).stiffness
            - _two_cell(param, -h, initial_curvature=rates).stiffness) / (2 * h)
    d = np.sqrt(np.outer(*[np.diag(_two_cell().stiffness)] * 2))
    np.testing.assert_allclose(got / d, want / d, atol=1e-7)


# ---------------------------------------------------------------------- its limits, and GBT
@pytest.mark.parametrize("hoop", ["deformable", "free"])
def test_a_wall_far_shorter_than_it_is_thick_keeps_its_through_thickness_stress(hoop):
    """TW-005: a corner cut off by a 0.1 mm wall. Its ``sigma_nn``, two ``s`` rates of the wall
    strains, was all round-off: on a blade section, far above the in-plane stresses. What is left
    of it grows as the wall shortens (about 1e-5 of the in-plane stress here, 1e-3 at 0.04 mm)."""
    lams = {lid: WallLaminate([make_ply(CARBON, 10 * t, a) for a, t in plies]) for lid, plies in PLIES.items()}
    pts = {1: (0.0, 0.0), 2: (3.0, 0.0), 3: (3.0, 1.0), 4: (0.0, 1.0), 5: (3.0 - 1e-4, 1.0)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 5, 1), MidlineWall(4, 5, 4, 1),
             MidlineWall(5, 4, 1, 2)]
    cut = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), lams, hoop=hoop)
    whole = ThinWalledSectionAnalysis(MidlineGeometry({k: pts[k] for k in (1, 2, 3, 4)}, [
        MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1), MidlineWall(5, 4, 1, 2)]),
        lams, hoop=hoop)
    assert _relative(cut.stiffness, whole.stiffness) < 1e-6
    short, corner = (SaintVenantRecovery(an).at(3, 5e-5, FORCES).plies for an in (cut, whole))
    largest = max(np.abs(p.stress_wall).max() for p in corner)
    for a, b in zip(short, corner):
        np.testing.assert_allclose(a.stress_wall, b.stress_wall, atol=1e-3 * largest)
        assert a.tau_xn == pytest.approx(b.tau_xn, abs=1e-3 * largest)
        assert a.tau_sn == pytest.approx(b.tau_sn, abs=1e-3 * largest)
        assert a.sigma_nn == pytest.approx(b.sigma_nn, abs=1e-3 * largest)


def test_a_section_of_thousands_of_unknowns_keeps_little_memory():
    """TW-006: a beam keeps one analysis per station, and each kept its matrices dense (100 MB here)."""
    tracemalloc.start()
    try:
        an = _two_cell(n_sub=40)
        an.stiffness, an.benscoter_stiffness
        kept, _ = tracemalloc.get_traced_memory()
    finally:
        tracemalloc.stop()
    assert an.n_law_dof > 1500
    assert kept < 20e6
    assert _relative(an.stiffness, _two_cell().stiffness) < 1e-3


def test_walls_in_separate_pieces_are_refused():
    geo = MidlineGeometry({1: (0.0, 0.0), 2: (0.1, 0.0), 3: (0.0, 0.1), 4: (0.1, 0.1)},
                          [MidlineWall(1, 1, 2, 1), MidlineWall(2, 3, 4, 1)])
    lam = {1: WallLaminate.isotropic(70e9, 0.3, 2e-3, rho=2700.0)}
    with pytest.raises(ValueError, match="not joined into one piece"):
        ThinWalledSectionAnalysis(geo, lam)
    assert ThinWalledSectionAnalysis(geo, lam, hoop="free").classical_stiffness[0, 0] > 0.0


def test_a_gbt_section_keeps_the_rigid_section_its_modes_deform():
    a, b = (SectionAnalysis.from_thin_walled(_two_cell(hoop=h), gbt_modes=2) for h in ("deformable", "restrained"))
    np.testing.assert_array_equal(a.stiffness, b.stiffness)
    np.testing.assert_array_equal(a.gbt_stiffness, b.gbt_stiffness)


def test_the_public_section_takes_it_by_default():
    lam = Laminate.from_angles(create_default_library().get("T300/5208"), [45.0, -45.0, -45.0, 45.0], 1e-3)
    P = np.array([[-0.1, -0.2], [-0.1, 0.05], [-0.1, 0.2], [0.1, 0.2], [0.1, 0.05], [0.1, -0.2]])
    walls = [(0, 1, lam), (1, 2, lam), (2, 3, lam), (3, 4, lam), (4, 5, lam), (5, 0, lam), (1, 4, lam)]
    s = ThinWalledSection(P, walls)
    assert s.wall_bending == "deformable" and s.analysis.deformable
    rigid = ThinWalledSection(P, walls, wall_bending="restrained")
    assert rigid.classical["GJ"] == s.classical["GJ"]
    assert np.linalg.inv(s.analysis.stiffness)[4, 4] > 1.5 * np.linalg.inv(rigid.analysis.stiffness)[4, 4]
