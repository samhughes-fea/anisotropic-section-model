"""Thermal and moisture loads on sections meshed in 2D (``SolidSectionAnalysis.hygrothermal``).

- A homogeneous rectangle under a uniform change and a field linear over the section: the
  elementary free strains, ``N_T = EA alpha dT``, and no stress at all.
- Timoshenko's (1925) bimetal strip: the curvature, and the plate stresses at the centre.
- Thin-walled boxes meshed through the plies (``SectionMesh.from_thin_walled``) against the
  thin-walled solution of the same load (cross-ply cure, helical CUS box cured and wet).
- A cross-ply strip: classical laminate theory away from the edges, and the free-edge
  interlaminar stresses in equilibrium with the plies' transverse force.
- The residual state carries no section force; forces and heat superpose; moisture;
  ``SolidSection.hygrothermal`` in B about a reference; the eigenstress for P5; refusals.
"""

import numpy as np
import pytest
from laminate_constitutive_model import (HygrothermalEngine, HygrothermalProperties, HygrothermalState,
                                         create_default_library)

from anisotropic_section_model import SolidSection, axes
from anisotropic_section_model.solid.hygrothermal import eigenstresses
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

E, NU, ALPHA, BETA = 70e9, 0.3, 23e-6, 2e-3


def _rectangle(**kw):
    return SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 8, 4, SolidMaterial.isotropic(E, NU, **kw)))


def _iso_card(E_, nu, alpha):
    G = E_ / (2 * (1 + nu))
    return card_from_constants(E_, E_, G, nu, G, G, hygrothermal=HygrothermalProperties(alpha, alpha))


def _box(width=0.4, depth=0.2):
    c = [(-width / 2, -depth / 2), (width / 2, -depth / 2), (width / 2, depth / 2), (-width / 2, depth / 2)]
    return MidlineGeometry({i + 1: p for i, p in enumerate(c)}, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])


def _strip(lam, half_width, along, rows):
    geo = MidlineGeometry({1: (-half_width, 0.0), 2: (half_width, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=along, rows_per_ply=rows))


def _section_forces(an, states):
    """``int Z^T sigma dA`` (6,) of point states (the section forces they carry)."""
    return sum(p.weight * p.Z.T @ s.stress for p, s in zip(an._points, states))


def test_uniform_change_on_a_homogeneous_rectangle_is_free_expansion():
    an = _rectangle(alpha=ALPHA)
    r = an.hygrothermal(HygrothermalState(delta_temperature=50.0))
    np.testing.assert_allclose(r.free_strains, [ALPHA * 50.0, 0, 0, 0, 0, 0], atol=1e-15)
    np.testing.assert_allclose(r.forces[0], E * 0.1 * 0.05 * ALPHA * 50.0, rtol=1e-10)
    assert max(np.abs(s.stress).max() for s in an.point_stresses(hygrothermal=r)) < 1e-9 * E * ALPHA * 50.0


@pytest.mark.parametrize("field", [
    LinearSectionField(10.0, (100.0, 300.0)),
    LinearSectionField(0.0, (-400.0, 0.0), 0.01, (0.1, -0.2)),
])
def test_a_field_linear_over_the_section_is_stress_free(field):
    an = _rectangle(alpha=ALPHA, beta=BETA)
    r = an.hygrothermal(field)
    gy, gz = field.temperature_gradient
    my, mz = field.moisture_gradient
    expected = [ALPHA * field.delta_temperature + BETA * field.delta_moisture,
                ALPHA * gz + BETA * mz, -(ALPHA * gy + BETA * my), 0, 0, 0]
    np.testing.assert_allclose(r.free_strains, expected, atol=1e-14)
    assert max(np.abs(s.stress).max() for s in an.point_stresses(hygrothermal=r)) < 1e-9 * E * 1e-3


def test_bimetal_strip_matches_timoshenko_and_the_plate_stresses():
    t1, t2, dT = 1e-3, 1.5e-3, 100.0
    lam = WallLaminate([make_ply(_iso_card(200e9, 0.3, 12e-6), t1), make_ply(_iso_card(70e9, 0.3, 23e-6), t2)])
    an = _strip(lam, 0.02, 20, 2)
    r = an.hygrothermal(HygrothermalState(delta_temperature=dT))
    m, n, h = t1 / t2, 200 / 70, t1 + t2
    kappa = 6 * 11e-6 * dT * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m ** 2 + 1 / (m * n))))
    assert r.free_strains[1] == pytest.approx(kappa, rel=1e-9)
    e0 = r.free_strains[0]
    for s in an.point_stresses(hygrothermal=r):
        if abs(s.y) < 2e-3:
            Ez, a = (200e9, 12e-6) if s.z < -h / 2 + t1 else (70e9, 23e-6)
            plate = Ez / 0.7 * (e0 + kappa * s.z - a * dT)
            assert s.stress[0] == pytest.approx(plate, rel=1e-6, abs=1e-6 * 1e8)
            assert s.stress[1] == pytest.approx(plate, rel=1e-6, abs=1e-6 * 1e8)


@pytest.mark.parametrize("angles, state, rtol", [
    ((0, 90, 90, 0), HygrothermalState(delta_temperature=-100.0), 1e-4),
    ((30, 30, 30, 30), HygrothermalState(delta_temperature=-100.0, delta_moisture=0.005), 2e-2),
])
def test_box_meshed_through_the_plies_matches_the_thin_walled_solution(angles, state, rtol):
    card = create_default_library().get("T300/5208")
    lam = WallLaminate([make_ply(card, 0.5e-3 if angles[0] == 30 else 0.25e-3, a) for a in angles])
    geo = _box()
    thin = ThinWalledSectionAnalysis(geo, {1: lam}).hygrothermal(state)
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=16))
    r = an.hygrothermal(state)
    for k in (0, 5):
        if abs(thin.free_strains[k]) > 1e-12:
            assert r.free_strains[k] == pytest.approx(thin.free_strains[k], rel=rtol)
    # the residual state carries no section force
    F = _section_forces(an, an.point_stresses(hygrothermal=r))
    scale = abs(r.forces[0]) + 1.0
    assert np.abs(F[:3]).max() < 1e-8 * scale


def test_cross_ply_strip_free_edge_stresses_balance_the_plies():
    card = create_default_library().get("T300/5208")
    tp, b = 0.25e-3, 0.01
    lam = WallLaminate([make_ply(card, tp, a) for a in (0, 90, 90, 0)])
    state = HygrothermalState(delta_temperature=-100.0)
    an = _strip(lam, b, 40, 2)
    r = an.hygrothermal(state)
    # classical laminate theory away from the edges (top 0 ply)
    N_T, _ = HygrothermalEngine().resultants(lam.laminate, state)
    e = np.linalg.solve(lam.A(), N_T)
    ply = lam.lcm_plies[0]
    s_clt = np.asarray(ply.Q_bar) @ (e - HygrothermalEngine().global_free_strain(ply, state, 0.0, lam.offset))
    centre = [s for s in an.point_stresses(hygrothermal=r) if abs(s.y) < b / 40 and s.z > tp]
    assert np.mean([s.stress[1] for s in centre]) == pytest.approx(s_clt[1], rel=1e-3)
    # the interlaminar shear on the 0/90 interface from the centre to the edge takes the top
    # ply's transverse force; sigma_nn has no resultant across the width
    g, _ = np.polynomial.legendre.leggauss(6)
    top = [x for x in an.interface_stresses(hygrothermal=r, xi=tuple(g)) if abs(x[3] - tp) < 1e-9]
    y = np.array([x[2] for x in top])
    s = np.array([x[4] for x in top])
    o = np.argsort(y)
    y, s = y[o], s[o]
    half = y > 0
    assert abs(np.trapezoid(s[half, 1], y[half])) == pytest.approx(abs(s_clt[1]) * tp, rel=5e-2)
    assert abs(np.trapezoid(s[:, 0], y)) < 5e-3 * np.abs(s[:, 0]).max() * b


def test_forces_and_heat_superpose():
    an = _rectangle(alpha=ALPHA)
    r = an.hygrothermal(LinearSectionField(20.0, (0.0, 400.0)))
    F = np.array([1e3, 2e2, -3e2, 50.0, -40.0, 10.0])
    both = an.point_stresses(forces=F, hygrothermal=r)
    alone = an.point_stresses(forces=F)
    heat = an.point_stresses(hygrothermal=r)
    for a, b_, c in zip(both, alone, heat):
        np.testing.assert_allclose(a.stress, b_.stress + c.stress, atol=1e-6)
    np.testing.assert_allclose(_section_forces(an, both), F, rtol=1e-8, atol=1e-6)
    s = an.stress_at(3, 0.2, -0.4, forces=F, hygrothermal=r)
    assert np.isfinite(s.stress).all()


def test_mapping_of_material_ids_and_callable_loads():
    hot = HygrothermalState(delta_temperature=30.0)
    an = _rectangle(alpha=ALPHA)
    by_id = an.hygrothermal({0: hot} if 0 in an.mesh.materials else {next(iter(an.mesh.materials)): hot})
    by_fn = an.hygrothermal(lambda e, p: hot)
    np.testing.assert_allclose(by_id.free_strains, by_fn.free_strains, atol=1e-15)
    eps, tau = eigenstresses(an, hot)
    assert eps.shape == tau.shape == (len(an._points), 6)
    np.testing.assert_allclose(tau, by_fn.eigenstress_points)
    np.testing.assert_allclose(tau[0], an._points[0].C @ eps[0])


def test_solid_material_carries_the_card_expansion():
    card = create_default_library().get("T300/5208")
    m = SolidMaterial.from_material_card(card)
    assert m.hygrothermal == card.hygrothermal
    h = card.hygrothermal
    # fibre along the wall direction s (theta = 90, alpha = 0 -> along y)
    np.testing.assert_allclose(m.free_strain_in_section(10.0, 0.0, 90.0, 0.0),
                               [h.alpha2 * 10, h.alpha1 * 10, h.alpha3 * 10, 0, 0, 0], atol=1e-18)
    assert SolidMaterial.isotropic(E, NU).hygrothermal is None


def test_solid_section_in_b_about_a_reference():
    sec = SolidSection(SectionMesh.rectangle(0.1, 0.05, 8, 4, SolidMaterial.isotropic(E, NU, alpha=ALPHA)))
    field = LinearSectionField(5.0, (200.0, -100.0))  # (d/dX, d/dY) in B
    load = sec.hygrothermal(field, reference=(0.01, -0.02))
    gX, gY = field.temperature_gradient
    engine = sec.analysis.hygrothermal(LinearSectionField(5.0, (gY, gX)))
    np.testing.assert_allclose(sec.hygrothermal(field).free_strains, axes.from_engine(engine.free_strains),
                               atol=1e-15)
    np.testing.assert_allclose(load.forces, sec.timoshenko_stiffness((0.01, -0.02)) @ load.free_strains,
                               rtol=1e-8, atol=1e-6)


def test_refusals():
    an = _rectangle(alpha=ALPHA)
    with pytest.raises(ValueError, match="no thickness"):
        an.hygrothermal(HygrothermalState(delta_temperature=1.0, temperature_gradient=5.0))
    with pytest.raises(KeyError):
        an.hygrothermal({99: HygrothermalState(delta_temperature=1.0)})
    with pytest.raises(TypeError):
        an.hygrothermal(3.0)
    other = _rectangle(alpha=ALPHA).hygrothermal(HygrothermalState(delta_temperature=1.0))
    with pytest.raises(ValueError, match="another analysis"):
        an.point_stresses(hygrothermal=other)
    tapered = SolidSectionAnalysis(an.mesh, taper_rates=np.full(an.mesh.nodes.shape, 0.01))
    with pytest.raises(NotImplementedError):
        tapered.hygrothermal(HygrothermalState(delta_temperature=1.0))
