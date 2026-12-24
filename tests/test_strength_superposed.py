"""Ply failure over superposed stresses (gap G13, R7 section 8).

- The thermal block equals each engine's own recovery of forces and heat together
  (thin-walled ``SaintVenantRecovery.at(hygrothermal=)``, 2D ``point_stresses(hygrothermal=)``),
  and scales with the load.
- A cured cross-ply laminate under tension against classical laminate theory with the
  residual stress, on a thin-walled box and on a strip meshed through its plies.
- Lame's tube under internal pressure, an axial force and a uniform temperature change
  (stress free alone): the three blocks add up to the closed form.
- A mode-basis state of the beam basis reproduces the Saint-Venant stresses, and the free
  beam's state with the eigenstress is stress free.
- Exposure gradients with respect to a load's amplitude; refusals.
"""

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import (HygrothermalEngine, HygrothermalProperties, HygrothermalState,
                                         create_default_library)

from anisotropic_section_model.ply_failure import exposures, material_strength
from anisotropic_section_model.section_strength import SectionStrength, to_analysis_forces
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidMaterial
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.structured import arc_patch, structured_mesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.laminate import make_ply
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

E, NU, ALPHA = 70e9, 0.3, 23e-6
METAL = material_strength(Xt=300e6, Xc=300e6, Yt=300e6, Yc=300e6, S12=170e6)
CURE = HygrothermalState(delta_temperature=-150.0)
F_B = np.array([2e3, -1e3, 5e4, 3e2, -4e2, 1e2])


@pytest.fixture(scope="module")
def card():
    return create_default_library().get("T300/5208")


def _box(width=0.4, depth=0.2):
    c = [(-width / 2, -depth / 2), (width / 2, -depth / 2), (width / 2, depth / 2), (-width / 2, depth / 2)]
    return MidlineGeometry({i + 1: p for i, p in enumerate(c)}, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])


def _cross_ply(card, tp=0.25e-3):
    return WallLaminate([make_ply(card, tp, a) for a in (0, 90, 90, 0)])


def _clt(lam, state, n_xx):
    """Ply stresses (plies, 3: [11, 22, 12]) of a symmetric laminate under ``N_xx`` and a
    uniform state, ``N_ss = N_xs = 0``: CLT with the residual stress."""
    eng = HygrothermalEngine()
    N_T, _ = eng.resultants(lam.laminate, state)
    e = np.linalg.solve(lam.A(), N_T + np.array([n_xx, 0.0, 0.0]))
    out = []
    for ply in lam.lcm_plies:
        s = np.asarray(ply.Q_bar) @ (e - eng.global_free_strain(ply, state, 0.0, lam.offset))
        c, sn = np.cos(np.deg2rad(ply.angle)), np.sin(np.deg2rad(ply.angle))
        T = np.array([[c * c, sn * sn, 2 * c * sn], [sn * sn, c * c, -2 * c * sn], [-c * sn, c * sn, c * c - sn * sn]])
        out.append(T @ s)
    return np.array(out)


# ---------------------------------------------------------------------- thin-walled
def test_thin_walled_block_equals_the_recovery_of_forces_and_heat(card):
    lam = _cross_ply(card)
    an = ThinWalledSectionAnalysis(_box(), {1: lam})
    heat = LinearSectionField(-80.0, (200.0, -300.0))
    check = SectionStrength.from_thin_walled(an, card.strength, loads={"cure": heat})
    assert check.load_names == ("cure",) and check.load_kinds == {"cure": "hygrothermal"}
    resp = an.hygrothermal(heat)
    f = to_analysis_forces(F_B)
    s = check.stresses(F_B, loads={"cure": 1.0})
    rec = SaintVenantRecovery(an)
    analysis, plan, ppp = check._recovery
    i = 0
    for wid, s_w, span, kept in plan:
        st = rec.at(wid, s_w, f, ppp, hygrothermal=resp)
        for r in kept:
            p = st.plies[r]
            ref = [p.stress_ply[0], p.stress_ply[1], p.sigma_nn, p.tau_23, p.tau_13, p.stress_ply[2]]
            np.testing.assert_allclose(s[i], ref, rtol=1e-9, atol=1e-6 * np.abs(s).max())
            i += 1
    assert i == check.n_points
    # linear in the load: amplitude 2 is the doubled field
    double = SectionStrength.from_thin_walled(an, card.strength, loads={"cure": LinearSectionField(-160.0, (400.0, -600.0))})
    np.testing.assert_allclose(check.load_influence["cure"] * 2.0, double.load_influence["cure"],
                               atol=1e-9 * np.abs(double.load_influence["cure"]).max())


def test_cured_cross_ply_box_under_tension_matches_clt(card):
    lam = _cross_ply(card)
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, {1: lam})
    check = SectionStrength.from_thin_walled(an, card.strength, points_per_wall=3, points_per_ply=1,
                                             loads={"cure": CURE})
    N = 5e4
    r = check.evaluate([0.0, 0.0, N, 0.0, 0.0, 0.0], loads={"cure": 1.0})
    perimeter = 2 * (0.4 + 0.2)
    clt = _clt(lam, CURE, N / perimeter)
    mid = np.zeros(check.n_points, dtype=bool)
    analysis, plan, _ = check._recovery
    i = 0
    for wid, s_w, span, kept in plan:
        L = geo.length(geo.wall(wid))
        for _ in kept:
            mid[i] = abs(s_w - 0.5 * L) < 1e-9
            i += 1
    for i in np.flatnonzero(mid):
        ref = clt[check.ply[i]]
        np.testing.assert_allclose(r.stress[i, [0, 1, 5]], ref, rtol=1e-6, atol=1e-6 * np.abs(clt).max())
    # the residual stress governs the 90 plies' transverse exposure, and the exposures are
    # the criteria of the superposed stresses
    alone = check.evaluate([0.0, 0.0, N, 0.0, 0.0, 0.0])
    nineties = mid & (check.ply == 1)
    assert r.exposure("max_stress")[nineties].max() > 3 * alone.exposure("max_stress")[nineties].max()
    np.testing.assert_allclose(r.exposure("tsai_wu"), exposures(r.stress, card.strength)["tsai_wu"], rtol=1e-12)
    assert r.loads == {"cure": 1.0} and r.modes is None


# ---------------------------------------------------------------------- 2D sections
def _strip(lam, half_width=0.01, along=40, rows=2):
    geo = MidlineGeometry({1: (-half_width, 0.0), 2: (half_width, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=along, rows_per_ply=rows))


def test_solid_block_equals_point_stresses_with_heat():
    mat = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9),
                              hygrothermal=HygrothermalProperties(1e-6, 3e-5, 3e-5))
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 8, 4, mat, theta=30.0))
    heat = LinearSectionField(40.0, (100.0, -500.0))
    check = SectionStrength.from_solid(an, METAL, loads={"heat": heat})
    resp = an.hygrothermal(heat)
    f = to_analysis_forces(F_B)
    ref = np.array([p.stress_material for p in an.point_stresses(forces=f, hygrothermal=resp)])
    np.testing.assert_allclose(check.stresses(F_B, loads={"heat": 1.0}), ref, atol=1e-9 * np.abs(ref).max())
    np.testing.assert_allclose(check.stresses(F_B, loads={"heat": -0.5}),
                               check.stresses(F_B) - 0.5 * check.load_influence["heat"], rtol=1e-12, atol=1e-6)


def test_cured_cross_ply_strip_under_tension_matches_clt(card):
    lam = _cross_ply(card)
    b = 0.01
    an = _strip(lam, b)
    check = SectionStrength.from_solid(an, card.strength, loads={"cure": CURE})
    N = 2e3
    s = check.stresses([0.0, 0.0, N, 0.0, 0.0, 0.0], loads={"cure": 1.0})
    clt = _clt(lam, CURE, N / (2 * b))
    for ply in range(4):
        centre = (np.abs(check.position[:, 1]) < b / 40) & (check.ply == ply)
        assert centre.any()
        np.testing.assert_allclose(s[centre][:, [0, 1]].mean(axis=0), clt[ply][:2], rtol=2e-3)


def test_lame_tube_with_pressure_force_and_heat():
    a, b, p, N = 0.08, 0.1, 1e6, 1e5
    mesh = structured_mesh([arc_patch((0.0, 0.0), a, b, 0.0, 2 * np.pi, 64, 4, lambda u, v: (1, 0.0))],
                           {1: SolidMaterial.isotropic(E, NU, alpha=ALPHA)})
    an = SolidSectionAnalysis(mesh)
    pressure = SectionLoad.pressure(mesh, p, where=lambda y, z: np.hypot(y, z) < 0.5 * (a + b))
    check = SectionStrength.from_solid(an, METAL, loads={"p": pressure, "heat": HygrothermalState(delta_temperature=30.0)})
    assert check.load_kinds == {"p": "distributed", "heat": "hygrothermal"}
    assert np.abs(check.load_influence["heat"]).max() < 1e-9 * E * ALPHA * 30.0
    s = check.stresses([0.0, 0.0, N, 0.0, 0.0, 0.0], loads={"p": 1.0, "heat": 1.0})
    A_, B_ = p * a * a / (b * b - a * a), p * a * a * b * b / (b * b - a * a)
    area = np.pi * (b * b - a * a)
    for i, (x, y) in enumerate(check.position):
        r2 = x * x + y * y
        srr, stt = A_ - B_ / r2, A_ + B_ / r2
        assert s[i, 0] == pytest.approx(N / area, abs=1e-2 * p)
        # the in-plane trace is frame free (material axis 1 is the beam axis)
        assert s[i, 1] + s[i, 2] == pytest.approx(srr + stt, abs=2e-2 * p)


def test_distributed_load_and_eigenstress_blocks_on_tilted_plies():
    """SM-019: the distributed-load, eigenstress and mode blocks turn to the material axes
    with the fibre tilt, as ``stress_material`` does (they dropped it)."""
    mat = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9),
                              hygrothermal=HygrothermalProperties(1e-6, 3e-5, 3e-5))
    mesh = SectionMesh.rectangle(0.1, 0.05, 8, 4, mat, theta=30.0)
    mesh = mesh.with_tilt([6.0] * len(mesh.elements))
    an = SolidSectionAnalysis(mesh)
    weight = SectionLoad.body_force(mesh, (0.0, -2e4, 1e4))
    heat = HygrothermalState(delta_temperature=50.0)
    basis = solid_mode_basis(an, "beam")
    check = SectionStrength.from_solid(an, METAL, loads={"w": weight, "heat": heat}, mode_basis=basis)
    from anisotropic_section_model.solid.section_loads import SectionLoads

    states = an.point_stresses(np.zeros(6), hygrothermal=an.hygrothermal(heat))
    resp = SectionLoads(an).response(weight)
    ref_w = np.array([_material(an, e, s) for e, _, _, s in resp.stresses])
    np.testing.assert_allclose(check.load_influence["w"], ref_w, atol=1e-9 * np.abs(ref_w).max())
    ref_h = np.array([st.stress_material for st in states])
    np.testing.assert_allclose(check.load_influence["heat"], ref_h, atol=1e-9 * np.abs(ref_h).max())
    np.testing.assert_allclose(check.stresses(np.zeros(6), loads={"w": 1.0}), ref_w, atol=1e-9 * np.abs(ref_w).max())


def _material(an, e, sig):
    from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

    from anisotropic_section_model.solid.material import material_axes

    m = an.mesh
    return np.linalg.solve(bond_matrix_3d(material_axes(m.theta[e], m.alpha[e], m.tilt_of(e))), sig)


# ---------------------------------------------------------------------- mode basis
def test_mode_basis_state_reproduces_saint_venant_stresses():
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 8, 4, SolidMaterial.transversely_isotropic(
        140e9, 10e9, 5e9, 0.3, 3.5e9), theta=30.0))
    basis = solid_mode_basis(an, "beam")
    check = SectionStrength.from_solid(an, METAL, mode_basis=basis)
    Phi = basis.fields
    rows = np.vstack([np.hstack([p.Nx @ Phi[p.dofs], p.B @ Phi[p.dofs]]) * np.sqrt(p.weight) for p in an._points])
    sol = an._solution
    for k in range(6):
        f = np.eye(6)[k]
        eps = np.concatenate([an._phi(p, sol["P0"], sol["W0"], sol["W1"]) @ f * np.sqrt(p.weight) for p in an._points])
        z, *_ = np.linalg.lstsq(rows, eps, rcond=None)
        assert np.linalg.norm(rows @ z - eps) < 1e-8 * np.linalg.norm(eps)
        ref = check._influence @ f
        np.testing.assert_allclose(check.stresses(None, modes=z), ref, atol=1e-7 * np.abs(ref).max())


def test_free_beam_state_with_its_eigenstress_is_stress_free():
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 8, 4, SolidMaterial.isotropic(E, NU, alpha=ALPHA)))
    basis = solid_mode_basis(an, "beam")
    heat = HygrothermalState(delta_temperature=50.0)
    check = SectionStrength.from_solid(an, METAL, loads={"heat": heat}, mode_basis=basis)
    resp = an.hygrothermal(heat)
    Phi = basis.fields
    rows = np.vstack([np.hstack([p.Nx @ Phi[p.dofs], p.B @ Phi[p.dofs]]) for p in an._points])
    eps = np.concatenate([p.Z @ resp.free_strains + p.B @ resp.warping[p.dofs] for p in an._points])
    z, *_ = np.linalg.lstsq(rows, eps, rcond=None)
    s = check.stresses(None, modes=z, loads={"heat": 1.0})
    assert np.abs(s).max() < 1e-6 * E * ALPHA * 50.0
    assert np.abs(check.eigenstress["heat"]).max() > 0.5 * E * ALPHA * 50.0


def test_mode_basis_in_b_recovers_the_same_stresses():
    from anisotropic_section_model.section_analysis import SectionAnalysis

    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 6, 3, SolidMaterial.isotropic(E, NU)))
    sec = SectionAnalysis.from_solid(an, mode_basis="beam")
    engine = solid_mode_basis(an, "beam")
    b = SectionStrength.from_solid(an, METAL, mode_basis=sec.mode_basis)
    e = SectionStrength.from_solid(an, METAL, mode_basis=engine)
    n = engine.n
    rng = np.random.default_rng(1)
    z_e = rng.standard_normal(2 * n)
    Lq = np.eye(n)
    from anisotropic_section_model.section_analysis import _D6, _q

    Lq[:6, :6] = _q(_D6, True)
    z_b = np.concatenate([Lq @ z_e[:n], Lq @ z_e[n:]])
    np.testing.assert_allclose(b.stresses(None, modes=z_b), e.stresses(None, modes=z_e), atol=1e-9 * np.abs(e.stresses(None, modes=z_e)).max())


# ---------------------------------------------------------------------- gradients, refusals
def test_exposure_gradient_with_respect_to_a_load_amplitude(card):
    an = _strip(_cross_ply(card), along=10, rows=1)
    check = SectionStrength.from_solid(an, card.strength, loads={"cure": CURE})
    F = [0.0, 0.0, 1e3, 0.0, 0.0, 0.0]
    a, h = 0.7, 1e-6
    _, ex, grad, _ = check.gradients(F, criteria=("tsai_wu",), loads={"cure": a})
    d = np.einsum("ij,ij->i", check.load_influence["cure"], grad["tsai_wu"])
    up = check.gradients(F, criteria=("tsai_wu",), loads={"cure": a + h})[1]["tsai_wu"]
    dn = check.gradients(F, criteria=("tsai_wu",), loads={"cure": a - h})[1]["tsai_wu"]
    np.testing.assert_allclose(d, (up - dn) / (2 * h), rtol=1e-5, atol=1e-8 * np.abs(d).max())


def test_refusals(card):
    an_thin = ThinWalledSectionAnalysis(_box(), {1: _cross_ply(card)})
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 4, 2, SolidMaterial.isotropic(E, NU, alpha=ALPHA)))
    with pytest.raises(NotImplementedError, match="2D"):
        SectionStrength.from_thin_walled(an_thin, card.strength,
                                         loads={"p": SectionLoad(np.zeros((an.mesh.nodes.shape[0], 3)))})
    check = SectionStrength.from_solid(an, METAL, loads={"heat": CURE,
                                                         "p": SectionLoad(np.ones((an.mesh.nodes.shape[0], 3)))},
                                       mode_basis=solid_mode_basis(an, "beam"))
    n2 = check.mode_influence.shape[-1]
    with pytest.raises(KeyError):
        check.evaluate(F_B, loads={"wind": 1.0})
    with pytest.raises(ValueError, match="not both"):
        check.evaluate(F_B, modes=np.zeros(n2))
    with pytest.raises(ValueError, match="distributed"):
        check.evaluate(None, modes=np.zeros(n2), loads={"p": 1.0})
    with pytest.raises(ValueError, match="amplitudes"):
        check.evaluate(None, modes=np.zeros(n2 + 1))
    with pytest.raises(ValueError, match="another"):
        other = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 4, 2, SolidMaterial.isotropic(E, NU, alpha=ALPHA)))
        SectionStrength.from_solid(an, METAL, loads={"heat": other.hygrothermal(CURE)})
    assert np.isnan(check.evaluate(None, modes=np.zeros(n2)).forces).all()
