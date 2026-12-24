"""Thermal and moisture loads on thin-walled sections (``ThinWalledSectionAnalysis.hygrothermal``).

- A homogeneous box under a uniform change and under a field linear over the section:
  the elementary free strains, the thermal forces ``EA alpha dT``, and no stress at all.
- A step field (one hot wall) against elementary beam theory, ``F_T = int E alpha dT (1, z, -y) dA``.
- Timoshenko's (1925) bimetal strip: the curvature, and the ply stresses of the strip free in
  both directions.
- A helical (CUS) box: the closed-form free twist ``P gamma / (2 A)``.
- Residual wall forces add up to zero section forces; ply stresses are net of the free strain;
  the forces of a section loaded and heated together.
- Moisture through ``beta``; hoop restrained; ``ThinWalledSection.hygrothermal`` in B about a
  reference point; the refusals.
"""

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalEngine, HygrothermalProperties, HygrothermalState, create_default_library

from anisotropic_section_model import ThinWalledSection, axes
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

E, NU, ALPHA, BETA, T = 70e9, 0.3, 23e-6, 2e-3, 4e-3
WIDTH, DEPTH = 0.4, 0.2


def _box(per_side=4, laminate_of=lambda side: 1):
    """Box on the mid-line, ``WIDTH`` along y and ``DEPTH`` along z, walls counter-clockwise
    (bottom, right, top, left), ``per_side`` walls a side."""
    corners = [(-WIDTH / 2, -DEPTH / 2), (WIDTH / 2, -DEPTH / 2), (WIDTH / 2, DEPTH / 2), (-WIDTH / 2, DEPTH / 2)]
    pts, walls, k = {}, [], 1
    for i in range(4):
        a, b = np.array(corners[i]), np.array(corners[(i + 1) % 4])
        for j in range(per_side):
            pts[k] = tuple(a + (b - a) * j / per_side)
            k += 1
    n = len(pts)
    for i in range(1, n + 1):
        walls.append(MidlineWall(i, i, i % n + 1, laminate_of((i - 1) // per_side)))
    return MidlineGeometry(pts, walls)


def _iso(**kw):
    return {1: WallLaminate.isotropic(E, NU, T, alpha=ALPHA, beta=BETA, **kw)}


def _isotropic_card(E_, nu, alpha):
    G = E_ / (2 * (1 + nu))
    return card_from_constants(E_, E_, G, nu, G, G, hygrothermal=HygrothermalProperties(alpha, alpha))


def _max_residual(r, geo):
    return max(np.abs(r.residual_wall_forces_at(w.wall_id, s)).max()
               for w in geo.walls for s in np.linspace(0.0, geo.length(w), 4))


def test_uniform_change_on_a_homogeneous_box_is_free_expansion():
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, _iso())
    r = an.hygrothermal(HygrothermalState(delta_temperature=100.0))
    np.testing.assert_allclose(r.free_strains, [ALPHA * 100.0, 0, 0, 0, 0, 0], atol=1e-15)
    np.testing.assert_allclose(r.forces[0], an.stiffness[0, 0] * ALPHA * 100.0, rtol=1e-12)
    assert _max_residual(r, geo) < 1e-9 * E * T * ALPHA * 100.0


@pytest.mark.parametrize("field", [
    LinearSectionField(10.0, (300.0, 0.0)),
    LinearSectionField(0.0, (0.0, 500.0)),
    LinearSectionField(5.0, (100.0, -200.0), 0.01, (0.1, 0.3)),
])
def test_a_field_linear_over_the_section_is_stress_free(field):
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, _iso())
    r = an.hygrothermal(field)
    gy, gz = field.temperature_gradient
    my, mz = field.moisture_gradient
    expected = [ALPHA * field.delta_temperature + BETA * field.delta_moisture,
                ALPHA * gz + BETA * mz, -(ALPHA * gy + BETA * my), 0, 0, 0]
    np.testing.assert_allclose(r.free_strains, expected, atol=1e-14)
    assert _max_residual(r, geo) < 1e-8 * E * T * ALPHA * 100.0
    # the plies are stress free too, through the thickness gradient g . n
    rec = SaintVenantRecovery(an)
    for wid in (1, 6, 11, 16):
        for p in rec.at(wid, 0.03, np.zeros(6), hygrothermal=r).plies:
            assert np.abs(p.stress_wall).max() < 1e-6 * E * ALPHA * 100.0


@pytest.mark.parametrize("hoop, tol", [("free", 1e-8), ("deformable", 5e-4)])
def test_one_hot_wall_against_elementary_beam_theory(hoop, tol):
    """Beam theory lets the hot wall widen freely; in a deformable section the other walls hold
    it back a little (2.6e-4 of the stress resultant here)."""
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, _iso(), hoop=hoop)
    dT = 60.0
    top = [w.wall_id for w in geo.walls if np.allclose([geo.points[w.start][1], geo.points[w.end][1]], DEPTH / 2)]
    r = an.hygrothermal({wid: HygrothermalState(delta_temperature=dT) for wid in top})
    # F_T = int E alpha dT (1, z, -y) dA over the top wall: hoop free, so E (not E / (1 - nu))
    area = WIDTH * T
    np.testing.assert_allclose(r.forces[:3], E * ALPHA * dT * area * np.array([1.0, DEPTH / 2, 0.0]),
                               rtol=1e-10, atol=1e-6)
    np.testing.assert_allclose(r.forces[3:], 0.0, atol=1e-6)
    # residual axial stress in the bottom wall: E (eps + z kappa_y) with no free strain there
    rec = SaintVenantRecovery(an)
    st = rec.at(2, 0.05, np.zeros(6), hygrothermal=r)
    eps, ky = r.free_strains[0], r.free_strains[1]
    np.testing.assert_allclose(st.resultants[0], E * T * (eps - DEPTH / 2 * ky), rtol=tol)
    # and in the hot top wall, net of the free strain
    st = rec.at(top[1], 0.05, np.zeros(6), hygrothermal=r)
    np.testing.assert_allclose(st.resultants[0], E * T * (eps + DEPTH / 2 * ky - ALPHA * dT), rtol=tol)


@pytest.mark.parametrize("hoop", ["free", "deformable"])
def test_bimetal_strip_against_timoshenko_1925(hoop):
    steel, alu = _isotropic_card(200e9, 0.3, 12e-6), _isotropic_card(70e9, 0.3, 23e-6)
    t1, t2, dT = 1e-3, 1.5e-3, 100.0
    lam = {1: WallLaminate([make_ply(steel, t1), make_ply(alu, t2)])}
    geo = MidlineGeometry({1: (-0.02, 0.0), 2: (0.0, 0.0), 3: (0.02, 0.0)},
                          [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)])
    an = ThinWalledSectionAnalysis(geo, lam, hoop=hoop)
    r = an.hygrothermal(HygrothermalState(delta_temperature=dT))
    m, n, h = t1 / t2, 200e9 / 70e9, t1 + t2
    kappa = 6 * (23e-6 - 12e-6) * dT * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m ** 2 + 1 / (m * n))))
    np.testing.assert_allclose(r.free_strains[1], kappa, rtol=1e-9)  # wall normal +z: kappa_y
    if hoop == "free":
        # collinear walls of a rigid section: no shear stiffness, so only the classical thermal forces
        assert np.isnan(r.forces[3]) and np.isnan(r.forces[4])
    c = [0, 1, 2, 5]
    np.testing.assert_allclose(r.forces[c], an.classical_stiffness @ r.free_strains[c], rtol=1e-12 if hoop == "free" else 1e-6,
                               atol=1e-7 * np.abs(r.forces[0]))
    # free in both directions (the hoop is free): the plate bimetal, sigma = E / (1 - nu) (eps - alpha dT)
    eps0 = r.free_strains[0]
    st = SaintVenantRecovery(an).at(1, 0.01, np.zeros(6), hygrothermal=r)
    np.testing.assert_allclose(st.resultants, 0.0, atol=1e-11 * 200e9 * t1 * 12e-6 * dT / (1 - 0.3))
    for p in st.plies:
        E_, a_ = (200e9, 12e-6) if p.ply == 0 else (70e9, 23e-6)
        sigma = E_ / (1 - 0.3) * (eps0 + kappa * p.n - a_ * dT)
        np.testing.assert_allclose(p.stress_wall[:2], [sigma, sigma], rtol=1e-6, atol=1e-6 * abs(sigma))


@pytest.mark.parametrize("angle", [30.0, -20.0])
def test_helical_box_twists_by_the_closed_form(angle):
    card = create_default_library().get("T300/5208")
    lam = {1: WallLaminate([make_ply(card, 2e-3, angle)])}
    geo = _box()
    state = HygrothermalState(delta_temperature=-100.0, delta_moisture=0.005)
    r = ThinWalledSectionAnalysis(geo, lam).hygrothermal(state)
    N_T, _ = HygrothermalEngine().resultants(lam[1].laminate, state)
    e = np.linalg.solve(lam[1].A(), N_T)  # free in-plane strain of the wall
    perimeter, enclosed = 2 * (WIDTH + DEPTH), WIDTH * DEPTH
    # the walls' own twisting stiffness (kappa_xs = -2 phi) holds the twist back by (t / b)^2
    np.testing.assert_allclose(r.free_strains[0], e[0], rtol=2e-3)
    np.testing.assert_allclose(r.free_strains[5], e[2] * perimeter / (2 * enclosed), rtol=2e-3)
    np.testing.assert_allclose(r.free_strains[1:5], 0.0, atol=1e-12)


@pytest.mark.parametrize("hoop", ["free", "deformable"])
def test_residual_forces_are_self_equilibrated_and_add_to_mechanical_forces(hoop):
    card = create_default_library().get("E-glass/epoxy")
    carbon = create_default_library().get("T300/5208")
    lams = {1: WallLaminate([make_ply(card, 1e-3, a) for a in (0, 45, -45, 90)]),
            2: WallLaminate([make_ply(carbon, 1e-3, 0), make_ply(card, 1e-3, 30)])}
    geo = _box(per_side=3, laminate_of=lambda side: 2 if side == 2 else 1)
    an = ThinWalledSectionAnalysis(geo, lams, hoop=hoop)
    load = lambda wid, p: HygrothermalState(delta_temperature=40.0 + 200.0 * p[1], temperature_gradient=-500.0)  # noqa: E731
    r = an.hygrothermal(load)
    # section forces of the free beam: zero (the wall forces' integral, by Gauss quadrature)
    total = np.zeros(6)
    from anisotropic_section_model.thin_walled.hygrothermal import condensed_free_resultants, wall_free_resultants
    for g in (p.law for p in an._gauss_points):
        lam = an.laminates[geo.wall(g.wall_id).laminate_id]
        hc = condensed_free_resultants(lam, wall_free_resultants(lam, load(g.wall_id, g.position)), an.hoop)
        e = g.Z @ r.free_strains + g.B_local @ r.warping[g.dofs]
        total += g.weight * g.Z.T @ (g.K @ e - hc)
    assert np.abs(total).max() < 1e-8 * np.abs(r.forces).max()
    # a heated section under section forces F: the recovered wall resultants integrate to F
    F = np.array([2e4, 3e3, -1e3, 0.0, 0.0, 5e2])
    rec = SaintVenantRecovery(an)
    for wid in (1, 5, 8):
        mech = rec.at(wid, 0.05, F).resultants
        both = rec.at(wid, 0.05, F, hygrothermal=r).resultants
        alone = rec.at(wid, 0.05, np.zeros(6), hygrothermal=r).resultants
        np.testing.assert_allclose(both, mech + alone, rtol=1e-9, atol=1e-6 * np.abs(both).max())
        # ply stresses are Q_bar (strain - free strain)
        for p in rec.at(wid, 0.05, np.zeros(6), hygrothermal=r).plies:
            ply = an.laminates[geo.wall(wid).laminate_id].lcm_plies[p.ply]
            np.testing.assert_allclose(p.stress_wall, np.asarray(ply.Q_bar) @ (p.strain_wall - p.free_strain_wall),
                                       rtol=1e-9, atol=1e-3)


def test_moisture_and_restrained_hoop():
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, _iso(), hoop="restrained")
    r = an.hygrothermal(HygrothermalState(delta_moisture=0.01))
    np.testing.assert_allclose(r.free_strains, [BETA * 0.01, 0, 0, 0, 0, 0], atol=1e-15)
    # an unsymmetric wall under a uniform change: its thermal moment bends the walls, the hoop
    # curvature is held, and the beam still only stretches by symmetry
    carbon = create_default_library().get("T300/5208")
    lam = {1: WallLaminate([make_ply(carbon, 1e-3, 0), make_ply(carbon, 1e-3, 90)])}
    for hoop in ("free", "restrained"):
        r = ThinWalledSectionAnalysis(geo, lam, hoop=hoop).hygrothermal(HygrothermalState(delta_temperature=-150.0))
        np.testing.assert_allclose(r.free_strains[1:], 0.0, atol=1e-14)
        assert r.free_strains[0] < 0.0


def test_public_section_in_b_about_a_reference():
    card = create_default_library().get("T300/5208")
    lam = make_ply(card, 1e-3, 30.0).material
    from laminate_constitutive_model import Laminate
    laminate = Laminate.from_angles(lam, [30, -30, 0, 90], 0.5e-3)
    pts = np.array([(-0.1, -0.2), (0.1, -0.2), (0.1, 0.2), (-0.1, 0.2)])  # (X, Y) in B
    walls = [(i, (i + 1) % 4, laminate, name) for i, name in enumerate(("le", "ps", "te", "ss"))]
    sec = ThinWalledSection(pts, walls)
    hot = HygrothermalState(delta_temperature=50.0)
    ref = (0.02, -0.03)
    out = sec.hygrothermal({"ss": hot}, reference=ref)
    np.testing.assert_allclose(out.forces, sec.timoshenko_stiffness(ref) @ out.free_strains, rtol=1e-9,
                               atol=1e-9 * np.abs(out.forces).max())
    # the engine response is the same by index or by name
    np.testing.assert_allclose(sec.hygrothermal({3: hot}).free_strains, sec.hygrothermal({"ss": hot}).free_strains)
    # a linear field in B: dT/dX bends about Y (kappa_Y = alpha_eff dT/dX), as the engine's dT/dz
    lin = sec.hygrothermal(LinearSectionField(0.0, (100.0, 0.0)))
    eng = sec.analysis.hygrothermal(LinearSectionField(0.0, (0.0, 100.0)))
    np.testing.assert_allclose(lin.free_strains, axes.from_engine(eng.free_strains), atol=1e-15)
    with pytest.raises(KeyError):
        sec.hygrothermal({"spar": hot})


def test_refusals():
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, _iso(), initial_curvature=(0.0, 0.0, 0.02))
    with pytest.raises(NotImplementedError):
        an.hygrothermal(HygrothermalState(delta_temperature=10.0))
    straight = ThinWalledSectionAnalysis(geo, _iso())
    with pytest.raises(TypeError):
        straight.hygrothermal(10.0)
    with pytest.raises(TypeError):
        straight.hygrothermal({1: 10.0})
    other = straight.hygrothermal(HygrothermalState(delta_temperature=10.0))
    with pytest.raises(ValueError):
        SaintVenantRecovery(ThinWalledSectionAnalysis(geo, _iso())).at(1, 0.0, np.zeros(6), hygrothermal=other)
