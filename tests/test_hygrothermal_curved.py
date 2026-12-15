"""Thermal and moisture loads on curved and twisted sections (A2 of the parity plan, #274).

The free beam under a load the same at every station is constant in the turning frame, so
it solves the zeroth-order system on the curved operators (R14 section 3d):

- a uniform change on a homogeneous section is stress free on any curved and twisted beam,
  and a temperature linear in the ring's axial direction is too (both are compatible);
- a thin ring (an annular disk, nu = 0) under a radial temperature gradient, closed by its
  own moment, has the plane-stress disk solution of Timoshenko and Goodier;
- the end zone of a curved bimetal strip meets a free or clamped end with the whole spectrum;
- load vectors of a curved mode basis.
"""

import numpy as np
import pytest
import scipy.linalg as sl
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

HOT = HygrothermalState(delta_temperature=100.0)
ALU = SolidMaterial.isotropic(70e9, 0.3, rho=2700.0, alpha=23e-6)
RATES = [(0.0, -2.0, 0.0), (0.0, 0.0, 3.0), (1.5, -2.0, 3.0)]


@pytest.mark.parametrize("k", RATES)
def test_uniform_heating_is_stress_free_on_any_curved_beam(k):
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.04, 0.02, 8, 4, ALU), initial_curvature=k)
    r = an.hygrothermal(HOT)
    s = max(np.abs(p.stress).max() for p in an.point_stresses(np.zeros(6), hygrothermal=r))
    assert s < 1e-12 * 70e9 * 23e-6 * 100.0 * 1e3
    # the stretch is the free expansion up to the frame's rigid fit (weighted by sqrt(g)),
    # which moves the split between psi and the warping by O(k^2 h^2)
    assert r.free_strains[0] == pytest.approx(23e-6 * 100.0, rel=1e-3)


def test_a_temperature_linear_along_the_ring_axis_is_stress_free():
    """A planar ring (k_Y) has a fixed axis direction, here the section's y: a temperature
    linear in y is linear in space, so it bends the ring out of plane with no stress."""
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.04, 0.02, 8, 4, ALU), initial_curvature=(0.0, -5.0, 0.0))
    r = an.hygrothermal(lambda e, yz: HygrothermalState(delta_temperature=50.0 + 2000.0 * yz[0]))
    s = max(np.abs(p.stress).max() for p in an.point_stresses(np.zeros(6), hygrothermal=r))
    assert s < 1e-9 * 70e9 * 23e-6 * 2000.0 * 0.04


def test_a_heated_annulus_is_the_plane_stress_disk():
    E, alpha = 70e9, 23e-6
    w, h, R = 0.001, 0.02, 0.04
    mesh = SectionMesh.rectangle(w, h, 2, 32, SolidMaterial.isotropic(E, 0.0, alpha=alpha))
    an = SolidSectionAnalysis(mesh, initial_curvature=(0.0, -1.0 / R, 0.0))   # centre at z = -R
    T0, c = 50.0, 4000.0

    def T(r):
        return T0 + c * (r - R)

    r = an.hygrothermal(lambda e, yz: HygrothermalState(delta_temperature=T(R + yz[1])))
    F = np.zeros(6)
    F[1] = -r.free_strains[1] / an.flexibility[1, 1]          # the closed ring: no change of curvature
    a, b = R - h / 2, R + h / 2

    def integral(lo, hi):
        x = np.linspace(lo, hi, 4001)
        return np.trapezoid(T(x) * x, x)

    Iab = integral(a, b)
    scale = alpha * E * c * h
    for p in an.point_stresses(F, hygrothermal=r):
        rr = R + p.z
        Iar = integral(a, rr)
        s_r = alpha * E / rr ** 2 * ((rr ** 2 - a ** 2) / (b ** 2 - a ** 2) * Iab - Iar)
        s_t = alpha * E / rr ** 2 * ((rr ** 2 + a ** 2) / (b ** 2 - a ** 2) * Iab + Iar - T(rr) * rr ** 2)
        assert abs(p.stress[0] - s_t) < 2e-4 * scale
        assert abs(p.stress[2] - s_r) < 2e-4 * scale
        assert np.abs(p.stress[[1, 3, 4, 5]]).max() < 1e-5 * scale


def _iso(E, nu, a):
    G = E / (2 * (1 + nu))
    return card_from_constants(E, E, G, nu, G, G, hygrothermal=HygrothermalProperties(a, a))


@pytest.fixture(scope="module")
def curved_strip():
    lam = WallLaminate([make_ply(_iso(200e9, 0.3, 12e-6), 1e-3), make_ply(_iso(70e9, 0.3, 23e-6), 1.5e-3)])
    geo = MidlineGeometry({1: (-0.01, 0.0), 2: (0.01, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    mesh = SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=6, rows_per_ply=1)
    return SolidSectionAnalysis(mesh, initial_curvature=(0.5, -4.0, 2.0))


def test_the_whole_spectrum_meets_either_end_of_a_curved_strip(curved_strip):
    an = curved_strip
    spec = SectionSpectrum(an, n_modes=2)
    n, L, sigma = spec.n, spec.length, 1e-3
    apply, P = spec._solve_pencil(sigma), spec._projector
    nu, Z = sl.eig(np.column_stack([P(apply(P(e))) for e in np.eye(2 * n)]))
    ok = np.abs(nu) > 1e-8 * np.abs(nu).max()
    lam = (sigma + 1.0 / nu[ok]) / L
    Z = Z[:, ok]
    start = [(lam[i], an.T @ Z[:n, i]) for i in np.where(lam.real < 0)[0]]
    end = [(lam[i], an.T @ Z[:n, i]) for i in np.where(lam.real > 0)[0]]
    assert len(start) == len(end) == n - 6
    for side, modes in (("start", start), ("end", end)):
        assert HygrothermalEndZone(an, HOT, end="free", side=side, modes=modes).traction_residual < 1e-8
        assert HygrothermalEndZone(an, HOT, end="clamped", side=side, modes=modes).displacement_residual < 1e-8


def test_load_vectors_of_a_curved_mode_basis(curved_strip):
    an = curved_strip
    basis = solid_mode_basis(an, "beam", loads={"hot": HOT})
    f = basis.loads["hot"]
    N = sum(p.weight * (p.C @ e)[0] / p.sqrt_g for p, e in zip(an._points, an.hygrothermal(HOT).free_strain_points))
    assert f[0] == pytest.approx(N, rel=1e-12)
    straight = SolidSectionAnalysis(an.mesh, initial_curvature=(0.0, -1e-7, 0.0))
    flat = SolidSectionAnalysis(an.mesh)
    a = solid_mode_basis(straight, "beam", loads={"hot": HOT}).loads["hot"]
    b = solid_mode_basis(flat, "beam", loads={"hot": HOT}).loads["hot"]
    assert np.abs(a[:6] - b[:6]).max() < 1e-5 * np.abs(b[:6]).max()


def test_the_contract_carries_a_curved_section_s_loads(curved_strip):
    sa = SectionAnalysis.from_solid(curved_strip, hygrothermal={"hot": HOT})
    h = sa.hygrothermal["hot"]
    r = curved_strip.hygrothermal(HOT)
    assert np.abs(np.asarray(h.forces)).max() > 0.0
    assert np.linalg.norm(h.forces) == pytest.approx(np.linalg.norm(r.forces), rel=1e-12)


@pytest.mark.parametrize("taper", [False, True])
def test_stress_at_a_quadrature_point_is_point_stresses(curved_strip, taper):
    """``stress_at`` builds its point as the analysis does, with the curved operators and
    the taper's tilt and drift (it used to build a straight, untapered point)."""
    from anisotropic_section_model.solid.elements import quadrature

    an = curved_strip
    if taper:
        an = SolidSectionAnalysis(an.mesh, initial_curvature=(0.5, -4.0, 2.0),
                                  taper_rates=0.1 * an.mesh.nodes[:, ::-1])
    F = np.array([1e3, 20.0, -5.0, 300.0, 100.0, 7.0])
    kind = an.mesh.kinds[0]
    (xi, eta), _ = quadrature(kind)[0][0], None
    first = an.point_stresses(F)[0]
    assert first.element == 0
    at = an.stress_at(0, float(xi), float(eta), forces=F)
    np.testing.assert_allclose(at.stress, first.stress, rtol=1e-10, atol=1e-10 * np.abs(first.stress).max())
