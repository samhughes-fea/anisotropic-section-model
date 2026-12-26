"""Exact layup derivatives of SectionStrength ply stresses at fixed section forces (thin-walled)."""

from __future__ import annotations

import numpy as np
import pytest

from laminate_constitutive_model.laminate_mechanics import Ply
from anisotropic_section_model import axes
from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
#: an off-centre box with unbalanced, unsymmetric walls: every coupling is non-zero
LAYUPS = {1: [(30.0, 1e-3), (0.0, 1e-3), (-60.0, 0.8e-3)], 2: [(45.0, 1.5e-3), (-45.0, 1.5e-3)]}
#: rebuilt-section central-difference steps (degrees, metres) and relative tolerances, per
#: stress component group: the in-plane stresses [s11, s22, t12] take a small step; the
#: interlaminar ones come from s rates on the recovery's stencil, whose round-off needs a
#: larger step (s33, a second s rate, is the noisiest)
IN_PLANE, INTERLAMINAR = [0, 1, 5], [2, 3, 4]
STEPS = {"angle": (1e-4, 1e-2), "thickness": (1e-8, 1e-6)}
RTOL = np.array([1e-8, 1e-8, 1e-3, 1e-5, 1e-5, 1e-8])


def _check(param=None, h=0.0, hoop="free", walls=None):
    lams = {}
    for lid, plies in LAYUPS.items():
        out = []
        for j, (angle, t) in enumerate(plies):
            if param is not None and (param.laminate_id, param.ply) == (lid, j):
                angle, t = (angle + h, t) if param.kind == "angle" else (angle, t + h)
            out.append(Ply(CFRP, t, angle))
        lams[lid] = WallLaminate(out)
    lams[3] = WallLaminate([Ply(CFRP, 2e-3, 0.0)])  # not used by any wall
    pts = {1: (-0.08, -0.03), 2: (0.12, -0.03), 3: (0.12, 0.07), 4: (-0.08, 0.07)}
    geometry = MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1),
                                     MidlineWall(4, 4, 1, 2)])
    an = ThinWalledSectionAnalysis(geometry, lams, hoop=hoop)
    return SectionStrength.from_thin_walled(an, STRENGTH, points_per_wall=4, points_per_ply=3, walls=walls)


PARAMS = [LayupParameter(1, 0, "angle"), LayupParameter(1, 2, "angle"), LayupParameter(2, 1, "angle"),
          LayupParameter(1, 0, "thickness"), LayupParameter(1, 2, "thickness"), LayupParameter(2, 0, "thickness")]


@pytest.mark.parametrize("hoop", ["free", "restrained"])
@pytest.mark.parametrize("param", PARAMS, ids=lambda p: p.label)
def test_influence_derivative_matches_rebuilt_sections(param, hoop):
    check = _check(hoop=hoop)
    d = check.influence_derivative(param)
    for h, comps in zip(STEPS[param.kind], (IN_PLANE, INTERLAMINAR)):
        fd = (_check(param, h, hoop).influence - _check(param, -h, hoop).influence) / (2.0 * h)
        for k in comps:
            scale = np.abs(fd[:, k]).max()
            assert np.abs(d[:, k] - fd[:, k]).max() <= RTOL[k] * scale, (param.label, k)


def test_stress_derivative_is_the_influence_derivative_times_the_forces():
    check = _check()
    p = LayupParameter(1, 1, "thickness")
    forces = [120.0, -340.0, 2.0e4, 800.0, -1500.0, 260.0]
    ref = (0.02, 0.01)
    f_origin = axes.from_engine(check._analysis_forces(np.asarray(forces), ref, "beam"))   # B, about the origin
    expected = check.influence_derivative(p) @ f_origin
    np.testing.assert_allclose(check.stress_derivative(p, forces, reference=ref), expected, rtol=1e-12,
                               atol=1e-12 * np.abs(expected).max())


def test_a_laminate_the_section_does_not_use_gives_zeros():
    check = _check()
    assert not np.any(check.influence_derivative(LayupParameter(3, 0, "thickness")))


def test_walls_of_other_laminates_move_only_through_the_section_solution():
    """A thickness of laminate 2 changes the stresses on laminate-1 walls too (load sharing)."""
    check = _check(walls=[1])
    p = LayupParameter(2, 0, "thickness")
    d = check.influence_derivative(p)
    h = STEPS["thickness"][0]
    fd = (_check(p, h, walls=[1]).influence - _check(p, -h, walls=[1]).influence) / (2.0 * h)
    assert np.abs(d[:, 0]).max() > 0.0
    np.testing.assert_allclose(d[:, 0], fd[:, 0], rtol=0, atol=1e-7 * np.abs(fd[:, 0]).max())


def test_a_check_built_by_hand_refuses():
    check = SectionStrength(np.zeros((1, 6, 6)), [STRENGTH], [-1], [0], [0], [(0.0, 0.0)], [0.0], ["x"], "solid")
    with pytest.raises(NotImplementedError):
        check.influence_derivative(LayupParameter(1, 0, "angle"))


# ---------------------------------------------------------------------- solid (2D-meshed) checks
def _mitred_box(param=None, h=0.0):
    """A 200 x 100 mm single-laminate (mitred) box: re-meshing keeps the topology."""
    plies = [(30.0, 1e-3), (-30.0, 1e-3), (0.0, 1e-3), (60.0, 1e-3)]
    out = []
    for j, (angle, t) in enumerate(plies):
        if param is not None and param.ply == j:
            angle, t = (angle + h, t) if param.kind == "angle" else (angle, t + h)
        out.append(Ply(CFRP, t, angle))
    pts = {1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)}
    geometry = MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1),
                                     MidlineWall(4, 4, 1, 1)])
    mesh = SectionMesh.from_thin_walled(geometry, {1: WallLaminate(out)}, elements_along=3)
    return SectionStrength.from_solid(SolidSectionAnalysis(mesh), STRENGTH)


@pytest.mark.parametrize("param", [LayupParameter(1, 0, "angle"), LayupParameter(1, 3, "angle"),
                                   LayupParameter(1, 1, "thickness"), LayupParameter(1, 3, "thickness")],
                         ids=lambda p: p.label)
def test_solid_influence_derivative_matches_rebuilt_meshes(param):
    check = _mitred_box()
    d = check.influence_derivative(param)
    # the sparse solves' round-off sets the steps (degrees, metres)
    h = {"angle": 1e-2, "thickness": 1e-7}[param.kind]
    fd = (_mitred_box(param, h).influence - _mitred_box(param, -h).influence) / (2.0 * h)
    for k in range(6):
        assert np.abs(d[:, k] - fd[:, k]).max() <= 3e-6 * np.abs(fd[:, k]).max(), (param.label, k)


def test_a_thicker_zero_degree_ply_lowers_the_peak_fibre_stress():
    p = LayupParameter(1, 2, "thickness")
    solid = _mitred_box()
    forces = [0.0, 0.0, 0.0, 1.0e3, 0.0, 0.0]
    ds = solid.stress_derivative(p, forces)
    assert np.abs(ds[:, 0]).max() > 0.0
    s = solid.stresses(forces)
    i = int(np.argmax(np.abs(s[:, 0])))
    assert np.sign(ds[i, 0]) == -np.sign(s[i, 0])


# ---------------------------------------------------------------------- exposure derivatives
FORCES = [3.0e3, -5.0e3, 4.0e4, 2.0e3, -6.0e3, 1.5e3]


@pytest.mark.parametrize("param", [LayupParameter(1, 0, "angle"), LayupParameter(2, 1, "thickness")],
                         ids=lambda p: p.label)
def test_exposure_derivatives_match_rebuilt_sections(param):
    check = _check()
    d = check.derivative(param, FORCES)
    h = STEPS[param.kind][0]
    plus, minus = (_check(param, s).derivative(param, FORCES) for s in (h, -h))
    for c in ("tsai_wu", "max_stress"):
        fd = (plus.exposures[c] - minus.exposures[c]) / (2.0 * h)
        # away from a switch of the governing max-stress component
        ok = d.mode_gaps.get(c, np.full(fd.size, np.inf)) > 1e-3
        scale = np.abs(fd[ok]).max()
        assert scale > 0.0
        np.testing.assert_allclose(d.d_exposures[c][ok], fd[ok], rtol=0, atol=1e-5 * scale)


def test_critical_derivative_is_the_critical_points_derivative():
    check = _check()
    p = LayupParameter(1, 1, "angle")
    d = check.derivative(p, FORCES)
    crit = d.critical("tsai_wu")
    assert crit.exposure == pytest.approx(check.evaluate(FORCES).critical("tsai_wu").exposure, rel=1e-12)
    assert crit.d_exposure == d.d_exposures["tsai_wu"][crit.index]
    assert crit.d_margin == pytest.approx(-crit.d_exposure / crit.exposure ** 2)
    env = d.critical()
    assert env.criterion in ("tsai_wu", "max_stress")
    assert env.exposure == max(d.exposures["tsai_wu"].max(), d.exposures["max_stress"].max())


def test_derivatives_reuse_one_evaluation_for_several_parameters():
    check = _check()
    ps = [LayupParameter(1, 0, "angle"), LayupParameter(1, 0, "thickness")]
    many = check.derivatives(ps, FORCES)
    for p, d in zip(ps, many):
        one = check.derivative(p, FORCES)
        np.testing.assert_array_equal(d.d_exposures["tsai_wu"], one.d_exposures["tsai_wu"])


def test_a_tie_between_equal_points_is_flagged():
    """Under a pure axial force the box's two flanges carry equal stresses: the maximum is a tie."""
    check = _mitred_box()
    d = check.derivative(LayupParameter(1, 0, "angle"), [0.0, 0.0, 1.0e5, 0.0, 0.0, 0.0])
    assert d.critical("tsai_wu").near_tie
    assert not check.derivative(LayupParameter(1, 0, "angle"), FORCES, tol=0.0).critical("tsai_wu").near_tie


def test_only_gradient_criteria_are_accepted():
    with pytest.raises(ValueError, match="no exposure gradient"):
        _check().derivative(LayupParameter(1, 0, "angle"), FORCES, criteria=("tsai_hill",))


# ---------------------------------------------------------------------- Hashin and Puck
@pytest.mark.parametrize("param", [LayupParameter(1, 0, "angle"), LayupParameter(2, 1, "thickness")],
                         ids=lambda p: p.label)
@pytest.mark.parametrize("criterion", ["hashin", "puck"])
def test_hashin_and_puck_derivatives_match_rebuilt_sections(param, criterion):
    check = _check()
    d = check.derivative(param, FORCES, criteria=(criterion,))
    assert set(d.exposures) == {criterion}
    # Puck's gradient refines the fracture plane by Newton steps, its plain exposure by a parabola
    np.testing.assert_allclose(d.exposures[criterion], check.evaluate(FORCES).exposure(criterion),
                               rtol={"hashin": 1e-12, "puck": 1e-6}[criterion])
    h = STEPS[param.kind][0]
    plus, minus = (_check(param, s).derivative(param, FORCES, criteria=(criterion,)) for s in (h, -h))
    fd = (plus.exposures[criterion] - minus.exposures[criterion]) / (2.0 * h)
    # away from a switch of mode, stress sign or (Puck) fracture plane
    ok = d.mode_gaps[criterion] > 1e-3
    assert ok.sum() > 0.5 * ok.size
    scale = np.abs(fd[ok]).max()
    assert scale > 0.0
    np.testing.assert_allclose(d.d_exposures[criterion][ok], fd[ok], rtol=0, atol=1e-5 * scale)


@pytest.mark.parametrize("criterion", ["hashin", "puck"])
def test_hashin_and_puck_derivatives_on_a_meshed_section(criterion):
    p = LayupParameter(1, 0, "angle")
    forces = [0.0, 0.0, 2.0e4, 1.0e3, -2.0e3, 5.0e2]
    d = _mitred_box().derivative(p, forces, criteria=(criterion,))
    h = 1e-2
    fd = (_mitred_box(p, h).derivative(p, forces, criteria=(criterion,)).exposures[criterion]
          - _mitred_box(p, -h).derivative(p, forces, criteria=(criterion,)).exposures[criterion]) / (2.0 * h)
    ok = d.mode_gaps[criterion] > 1e-2
    scale = np.abs(fd[ok]).max()
    np.testing.assert_allclose(d.d_exposures[criterion][ok], fd[ok], rtol=0, atol=1e-4 * scale)


def test_a_mode_switch_is_flagged_as_a_near_tie():
    """The envelope's critical point reports the governing criterion's mode gap."""
    check = _check()
    d = check.derivative(LayupParameter(1, 0, "angle"), FORCES, criteria=("max_stress", "tsai_wu", "hashin", "puck"))
    for c in ("hashin", "puck"):
        crit = d.critical(c)
        assert crit.gap_mode == d.mode_gaps[c][crit.index]
        assert d.critical(c).near_tie == (min(crit.gap_point, crit.gap_criterion, crit.gap_mode) < d.tol)
        assert check.derivative(LayupParameter(1, 0, "angle"), FORCES, criteria=(c,), tol=np.inf).critical(c).near_tie


def test_the_default_criteria_are_unchanged():
    d = _check().derivative(LayupParameter(1, 0, "angle"), FORCES)
    assert set(d.exposures) == {"max_stress", "tsai_wu"}


def test_force_gradients_match_finite_differences_of_the_forces():
    """``influence[i].T @ gradient[i]`` is ``d f_i / d F``: the beam solver's adjoint load."""
    check = _check()
    f0 = np.asarray(FORCES, dtype=float)               # B forces about the origin
    _, ex, grad, _ = check.gradients(f0)
    dfdF = np.einsum("mji,mj->mi", check.influence, grad["tsai_wu"])
    for k in range(6):
        h = 1e-6 * max(abs(f0[k]), 1.0)
        e = np.zeros(6)
        e[k] = h
        fp = check.gradients(f0 + e)[1]["tsai_wu"]
        fm = check.gradients(f0 - e)[1]["tsai_wu"]
        np.testing.assert_allclose(dfdF[:, k], (fp - fm) / (2 * h), rtol=1e-5, atol=1e-9 * np.abs(dfdF).max())
