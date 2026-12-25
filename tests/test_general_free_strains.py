"""General free strains in both engines (P5a): LCM's expansion tensor, per-ply profiles and
eigenstrains (``ThroughThicknessProfile``, ``PlyProfile``).

- A profile written from a linear ``HygrothermalState`` gives the state's results to round-off
  (free strains, ply and interlaminar stresses).
- A flat strip under a profile quadratic through each ply, with an eigenstrain: the
  mid-surface strains and ply stresses of a free plate (classical laminate theory).
- A box under the same kind of profile: its 2D mesh through the plies against the thin walls.
- A homogeneous anisotropic section with shear expansion terms, and with a uniform eigenstrain:
  a compatible field, so no stress and ``psi_T`` the uniform strain's beam part.
- A profile per laminate on the 2D mesh; refusals.
"""

import numpy as np
import pytest
from laminate_constitutive_model import (HygrothermalEngine, HygrothermalProperties, HygrothermalState, PlyProfile,
                                         ThroughThicknessProfile, create_default_library)

from anisotropic_section_model import SolidSection
from anisotropic_section_model.solid.hygrothermal import PlyCoordinates
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import ply_free_strain_polys
from anisotropic_section_model.thin_walled.laminate import make_ply
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery

CARD = create_default_library().get("T300/5208")
EIG = [1e-4, -2e-4, 0.0, 0.0, 0.0, 3e-4]
#: quadratic temperature changes in each of four plies (coefficients of zeta^0, zeta^1, zeta^2)
CURE = [[-100.0, 10.0, 20.0], [-90.0, 0.0, -15.0], [-80.0, 5.0, 0.0], [-120.0, 0.0, 30.0]]


def _lam(angles, t=0.25e-3):
    return WallLaminate([make_ply(CARD, t, a) for a in angles])


def _box(width=0.4, depth=0.2):
    c = [(-width / 2, -depth / 2), (width / 2, -depth / 2), (width / 2, depth / 2), (-width / 2, depth / 2)]
    return MidlineGeometry({i + 1: p for i, p in enumerate(c)}, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])


def test_a_profile_from_a_linear_state_gives_the_state():
    lam = _lam((0, 90, 90, 0))
    thin = ThinWalledSectionAnalysis(_box(), {1: lam})
    state = HygrothermalState(delta_temperature=-100.0, temperature_gradient=2e4, delta_moisture=0.004)
    prof = ThroughThicknessProfile.from_state(state, lam.laminate)
    a, b = thin.hygrothermal(state), thin.hygrothermal(prof)
    np.testing.assert_allclose(b.free_strains, a.free_strains, rtol=1e-12, atol=1e-18)
    np.testing.assert_allclose(b.forces, a.forces, rtol=1e-10, atol=1e-6)
    rec = SaintVenantRecovery(thin)
    F = np.array([1e3, 50.0, 0.0, 0.0, 0.0, 10.0])
    pa, pb = rec.at(1, 0.13, F, hygrothermal=a), rec.at(1, 0.13, F, hygrothermal=b)
    scale = max(np.abs(p.stress_ply).max() for p in pa.plies)
    for x, y in zip(pa.plies, pb.plies):
        np.testing.assert_allclose(y.stress_ply, x.stress_ply, atol=1e-12 * scale)
        assert abs(y.tau_sn - x.tau_sn) + abs(y.sigma_nn - x.sigma_nn) < 1e-12 * scale
    # the polynomial of a linear state is linear in n
    polys = ply_free_strain_polys(lam, prof, degree=3)
    np.testing.assert_allclose(np.array(polys)[:, :, 2:], 0.0, atol=1e-18)


def test_a_free_strip_under_a_ply_profile_is_classical_laminate_theory():
    lam = _lam((0, 45, 90, -30))
    geo = MidlineGeometry({1: (-0.05, 0.0), 2: (0.05, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    thin = ThinWalledSectionAnalysis(geo, {1: lam})
    prof = ThroughThicknessProfile.per_ply(temperature=CURE, eigenstrain=[EIG, [0.0] * 6, [0.0] * 6, [0.0] * 6])
    r = thin.hygrothermal(prof)
    p = SaintVenantRecovery(thin).at(1, 0.05, np.zeros(6), points_per_ply=5, hygrothermal=r)
    eng = HygrothermalEngine()
    e = np.linalg.solve(lam.ABD(), eng.resultant_vector(lam.laminate, prof))
    np.testing.assert_allclose(p.strains, e, rtol=1e-9)
    scale = max(np.abs(q.stress_wall).max() for q in p.plies)
    for q in p.plies:
        f = eng.free_strain_in_ply(lam.laminate, q.ply, prof, q.n)
        np.testing.assert_allclose(q.free_strain_wall, f, atol=1e-15)
        sig = np.array(lam.laminate.plies[q.ply].Q_bar) @ (e[:3] + q.n * e[3:] - f)
        np.testing.assert_allclose(q.stress_wall, sig, atol=1e-9 * scale)


@pytest.mark.parametrize("eigenstrain, index, rtol", [
    (None, 0, 5e-5),           # cure profile only: the stretch (3.1e-5, R14 section 7)
    (EIG, 5, 1e-2),            # an eigenstrain with a shear part in two plies: the box twists (0.7 %)
])
def test_box_meshed_through_the_plies_matches_the_thin_walls(eigenstrain, index, rtol):
    lam = _lam((0, 90, 90, 0))
    geo = _box()
    eig = None if eigenstrain is None else [eigenstrain, [0.0] * 6, [0.0] * 6, eigenstrain]
    prof = ThroughThicknessProfile.per_ply(temperature=CURE, eigenstrain=eig)
    thin = ThinWalledSectionAnalysis(geo, {1: lam}).hygrothermal(prof)
    mesh = SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=16, rows_per_ply=2)
    an = SolidSectionAnalysis(mesh)
    for load in (prof, {1: prof}):
        r = an.hygrothermal(load)
        assert r.free_strains[index] == pytest.approx(thin.free_strains[index], rel=rtol)
    F = sum(p.weight * p.Z.T @ s.stress for p, s in zip(an._points, an.point_stresses(hygrothermal=r)))
    assert np.abs(F).max() < 1e-8 * (np.abs(r.forces).max() + 1.0)


def test_ply_coordinates_of_a_mesh_through_the_plies():
    lam = _lam((0, 90, 0), t=1e-3)
    mesh = SectionMesh.from_thin_walled(_box(), {1: lam}, elements_along=4, rows_per_ply=2)
    coords = PlyCoordinates(mesh)
    for e in range(len(mesh.elements)):
        z = [coords.zeta(e, *mesh.nodes[n]) for n in mesh.elements[e]]
        assert min(z) >= -1.0 - 1e-9 and max(z) <= 1.0 + 1e-9
    # a ply split in two rows: the row further along the wall normal (-sin a, cos a) spans
    # [0, 1], the other [-1, 0] (a mirrored ply coordinate would swap them)
    for station in (1, 2):
        rows = [e for e, t in enumerate(mesh.plies) if t == (1, 1) and mesh.stations[e] == station]
        assert len(rows) == 2
        a = np.radians(mesh.alpha[rows[0]])
        normal = np.array([-np.sin(a), np.cos(a)])
        rows.sort(key=lambda e: mesh.nodes[mesh.elements[e]].mean(axis=0) @ normal)
        for e, span in zip(rows, ((-1.0, 0.0), (0.0, 1.0))):
            z = [coords.zeta(e, *mesh.nodes[n]) for n in mesh.elements[e]]
            assert (min(z), max(z)) == pytest.approx(span, abs=1e-9), (station, e)


def _anisotropic_rectangle(theta=30.0):
    ht = HygrothermalProperties.from_vectors([1e-6, 3e-5, 3e-5, 0.0, 0.0, 4e-6], [0.0, 0.5, 0.5, 0.0, 0.0, 0.1])
    mat = SolidMaterial.from_elastic(CARD.elastic, 1500.0, ht)
    mesh = SectionMesh.rectangle(0.08, 0.04, 8, 4, mat)
    mesh.theta = [theta] * len(mesh.elements)
    return SolidSectionAnalysis(mesh), mat


@pytest.mark.parametrize("load", [
    HygrothermalState(delta_temperature=-80.0, delta_moisture=0.01),
    PlyProfile(temperature=-80.0, moisture=0.01, eigenstrain=EIG),
])
def test_a_uniform_free_strain_with_shear_terms_is_stress_free(load):
    an, mat = _anisotropic_rectangle()
    eig = None if isinstance(load, HygrothermalState) else EIG
    eps = mat.free_strain_in_section(-80.0, 0.01, 30.0, 0.0, eig)
    assert abs(eps[5]) > 1e-6  # the shear expansion reaches the section's gamma_xy
    r = an.hygrothermal(load)
    # u_x = eps_xx x, u_y = gamma_xy x, u_z = gamma_xz x: the beam's stretch and shear strains
    np.testing.assert_allclose(r.free_strains, [eps[0], 0, 0, eps[5], eps[4], 0], atol=1e-12 * np.abs(eps).max())
    stress = max(np.abs(s.stress).max() for s in an.point_stresses(hygrothermal=r))
    assert stress < 1e-8 * np.abs(an.stiffness).max() * np.abs(eps).max()


def test_the_expansion_tensor_turns_as_a_strain():
    ht = HygrothermalProperties.from_vectors([1e-6, 3e-5, 2e-5, 0.0, 0.0, 4e-6])
    mat = SolidMaterial.from_elastic(CARD.elastic, 1500.0, ht)
    # turning the ply by 90 degrees swaps 1 and 2 and flips the sign of the 12 shear
    np.testing.assert_allclose(mat.free_strain_in_section(1.0, 0.0, 90.0, 0.0),
                               [3e-5, 1e-6, 2e-5, 0, 0, -4e-6], atol=1e-18)
    # an eigenstrain adds in the material's axes
    np.testing.assert_allclose(mat.free_strain_in_section(0.0, 0.0, 0.0, 0.0, EIG), EIG, atol=1e-18)


def test_solid_section_in_b_takes_profiles():
    lam = _lam((0, 90, 90, 0))
    geo = _box()
    prof = ThroughThicknessProfile.per_ply(temperature=CURE)
    sec = SolidSection(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=8))
    a = sec.hygrothermal(prof)
    b = sec.hygrothermal({1: prof})
    np.testing.assert_allclose(a.forces, b.forces, rtol=1e-12)
    assert abs(a.forces[2]) > 0.0


def test_refusals():
    lam = _lam((0, 90, 90, 0))
    thin = ThinWalledSectionAnalysis(_box(), {1: lam})
    with pytest.raises(ValueError, match="plies"):
        thin.hygrothermal(ThroughThicknessProfile.per_ply(temperature=[1.0, 2.0]))
    an, _ = _anisotropic_rectangle()
    with pytest.raises(ValueError, match="ply tags"):
        an.hygrothermal(PlyProfile(temperature=[0.0, 10.0]))
    with pytest.raises(ValueError, match="ply and station tags"):
        an.hygrothermal(ThroughThicknessProfile.per_ply(temperature=[1.0]))
    mesh = SectionMesh.from_thin_walled(_box(), {1: lam}, elements_along=4)
    with pytest.raises(ValueError, match="plies"):
        SolidSectionAnalysis(mesh).hygrothermal(ThroughThicknessProfile.per_ply(temperature=[1.0, 2.0]))


def test_unsymmetric_walls_of_a_closed_box_need_the_hoop_restrained():
    """R14 section 6: with ``B != 0`` the free hoop option lets each wall curl round under its
    own free expansion, which a closed section holds. The 2D mesh agrees with
    ``hoop="restrained"`` (twist within 4 %, stretch 0.3 %), and the free option's twist is
    five times larger. The standard section, whose walls hold each other, equals the restrained
    one here."""
    lam = _lam((0, 45, 90, -30))
    assert np.abs(lam.ABD()[:3, 3:]).max() > 0.0
    geo = _box()
    prof = ThroughThicknessProfile.per_ply(temperature=[[-100.0, 10.0]] * 4)
    free = ThinWalledSectionAnalysis(geo, {1: lam}, hoop="free").hygrothermal(prof)
    moving = ThinWalledSectionAnalysis(geo, {1: lam}).hygrothermal(prof)
    held = ThinWalledSectionAnalysis(geo, {1: lam}, hoop="restrained").hygrothermal(prof)
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=16, rows_per_ply=2))
    r = solid.hygrothermal(prof)
    assert held.free_strains[5] == pytest.approx(r.free_strains[5], rel=4e-2)
    assert held.free_strains[2] == pytest.approx(r.free_strains[2], rel=3e-3)
    assert free.free_strains[5] > 4.0 * r.free_strains[5] > 0.0
    np.testing.assert_allclose(moving.free_strains, held.free_strains, rtol=0.0, atol=1e-9 * np.abs(held.free_strains).max())


def test_the_thin_walls_say_they_leave_out_through_thickness_eigenstrains():
    """A wall is plane stress: an eigenstrain's 33, 23 and 13 parts change no in-plane stress,
    so the thin-walled engine leaves them out, with a warning, and its result is that of the
    in-plane parts alone."""
    import warnings

    lam = _lam((0, 45, 90, -30))
    geo = MidlineGeometry({1: (-0.05, 0.0), 2: (0.05, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    thin = ThinWalledSectionAnalysis(geo, {1: lam})
    full = [1e-4, -2e-4, 5e-4, 2e-4, -1e-4, 3e-4]
    with pytest.warns(RuntimeWarning, match="33, 23, 13"):
        r = thin.hygrothermal(ThroughThicknessProfile.per_ply(temperature=CURE, eigenstrain=[full] + [[0.0] * 6] * 3))
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        r0 = thin.hygrothermal(ThroughThicknessProfile.per_ply(temperature=CURE, eigenstrain=[EIG] + [[0.0] * 6] * 3))
    np.testing.assert_allclose(r.free_strains, r0.free_strains, rtol=1e-12, atol=1e-18)
