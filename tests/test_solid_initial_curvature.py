"""Initial twist and curvature in the solid section (``SolidSectionAnalysis(initial_curvature=)``).

- Zero rates give the straight section bit for bit.
- A curved bar in pure bending (in either plane) against the exact plane-elasticity solution
  (Golovin; Timoshenko and Goodier, sec. 29) with nu = 0, where the 2D section is exact.
- A thin pretwisted strip against Rosen's extension-twist coupling and twist stiffening
  (Hodges 2006, sec. 3.4), and against ``SectionAnalysis.with_pretwist``.
- Mass per unit length of the reference axis, and the contract field.
"""

import numpy as np
import pytest
import scipy.sparse as sp

from anisotropic_section_model import SolidSection, axes
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.layup_sensitivity import LayupParameter, solid_section_derivative
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

E = 70e9


def _golovin_flexibility(R: float, h: float, width: float) -> float:
    """Curvature per unit moment of a curved bar of depth ``h`` and ``width`` at the mid-depth
    radius ``R``: the cross-section turns by ``4 B / E`` per radian (Golovin)."""
    a, b = R - h / 2, R + h / 2
    N = (b * b - a * a) ** 2 - 4 * a * a * b * b * np.log(b / a) ** 2
    return 8 * (b * b - a * a) / (E * N * R * width)


def test_zero_rates_are_the_straight_section_bit_for_bit():
    mesh = SectionMesh.rectangle(0.1, 0.02, 10, 2, SolidMaterial.isotropic(E, 0.3, 2700.0))
    a0 = SolidSectionAnalysis(mesh)
    for rates in (None, (0.0, 0.0, 0.0)):
        a = SolidSectionAnalysis(mesh, initial_curvature=rates)
        np.testing.assert_array_equal(a.stiffness, a0.stiffness)
        np.testing.assert_array_equal(a.benscoter_stiffness, a0.benscoter_stiffness)
        assert a.mass_properties == a0.mass_properties
    tiny = SolidSectionAnalysis(mesh, initial_curvature=(1e-9, -1e-9, 1e-9))
    np.testing.assert_allclose(tiny.stiffness, a0.stiffness, rtol=0, atol=1e-7 * np.abs(a0.stiffness).max())


@pytest.mark.parametrize("R_over_h", [2.0, 5.0, 50.0])
def test_curved_bar_in_plane_bending_is_golovins(R_over_h):
    h, width = 0.1, 0.02
    mat = SolidMaterial.isotropic(E, 0.0, 1.0)
    R = R_over_h * h
    # depth along the engine y (B's Y); the bar curves about B's X, towards +Y
    mesh = SectionMesh.rectangle(h, width, 24, 4, mat)
    an = SolidSectionAnalysis(mesh, initial_curvature=(-1.0 / R, 0.0, 0.0))
    assert an.flexibility[2, 2] == pytest.approx(_golovin_flexibility(R, h, width), rel=1e-6)
    np.testing.assert_allclose(an.stiffness, an.stiffness.T, rtol=0, atol=1e-9 * np.abs(an.stiffness).max())


def test_curved_bar_bending_in_the_other_plane():
    h, width, R = 0.1, 0.02, 0.3
    mat = SolidMaterial.isotropic(E, 0.0, 1.0)
    # depth along the engine z (B's X); the bar curves about B's Y
    mesh = SectionMesh.rectangle(width, h, 4, 24, mat)
    an = SolidSectionAnalysis(mesh, initial_curvature=(0.0, -1.0 / R, 0.0))
    assert an.flexibility[1, 1] == pytest.approx(_golovin_flexibility(R, h, width), rel=1e-6)


@pytest.fixture(scope="module")
def strip():
    b, t = 0.1, 0.001
    mesh = SectionMesh.rectangle(b, t, 80, 1, SolidMaterial.isotropic(E, 0.3, 1.0))
    return b, t, mesh, axes.from_engine(SolidSectionAnalysis(mesh).stiffness)


@pytest.mark.parametrize("k", [0.05, 0.5])
def test_pretwisted_strip_is_rosens(strip, k):
    b, t, mesh, K0 = strip
    K = axes.from_engine(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, k)).stiffness)
    # B strains [gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]. Rosen's terms are first
    # order in k b; the solved section differs by (k b)^2 and by (t / b)^2 (thickness)
    tol = 1e-3 + (k * b) ** 2
    assert K[2, 5] == pytest.approx(E * k * b**3 * t / 12, rel=tol)
    assert K[5, 5] - K0[5, 5] == pytest.approx(E * k * k * b**5 * t / 80, rel=tol)


def test_pretwist_agrees_with_the_station_modifier_for_a_slow_twist(strip):
    b, t, mesh, _ = strip
    k = 0.05
    straight = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))
    modified = straight.with_pretwist(k).stiffness
    solved = axes.from_engine(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, k)).stiffness)
    for i, j in [(2, 5), (5, 5), (2, 2)]:
        assert solved[i, j] == pytest.approx(modified[i, j], rel=2e-3)


def test_mass_is_per_unit_length_of_the_reference_axis():
    rho, b, h, yc = 2700.0, 0.04, 0.02, 0.03
    mesh = SectionMesh.rectangle(b, h, 8, 4, SolidMaterial.isotropic(E, 0.3, rho), centre=(yc, 0.0))
    kX = -2.0  # engine k3 = 2: sqrt(g) = 1 - 2 y
    an = SolidSectionAnalysis(mesh, initial_curvature=(kX, 0.0, 0.0))
    assert an.mass_properties["m"] == pytest.approx(rho * b * h * (1 - 2.0 * yc), rel=1e-12)


def test_contract_field_and_refusals():
    mesh = SectionMesh.rectangle(0.1, 0.02, 10, 2, SolidMaterial.isotropic(E, 0.3, 2700.0))
    rates = (0.2, -0.1, 0.5)
    sec = SolidSection(mesh, initial_curvature=rates)
    sa = SectionAnalysis.from_solid(sec.analysis)
    assert sa.frame == "B"
    assert sa.initial_curvature == rates
    np.testing.assert_allclose(sa.stiffness, axes.from_engine(sec.analysis.stiffness))
    assert SectionAnalysis.from_solid(SolidSectionAnalysis(mesh)).initial_curvature is None
    with pytest.raises(ValueError, match="count it twice"):
        sa.with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="GBT"):
        SectionAnalysis.from_solid(sec.analysis, gbt_modes=2)
    with pytest.raises(NotImplementedError, match="layup derivatives"):
        solid_section_derivative(sec.analysis, LayupParameter(1, 0, "angle"))
    with pytest.raises(ValueError, match="centre of curvature"):
        _ = SolidSectionAnalysis(mesh, initial_curvature=(-25.0, 0.0, 0.0)).stiffness


@pytest.mark.parametrize("lam", [1.0, 2.0])
def test_curved_thin_tube_has_karmans_flexibility(lam):
    """A thin tube curved in its plane ovalises and is more flexible in bending by Karman's factor
    ``(10 + 12 l^2) / (1 + 12 l^2)``, with the pipe factor ``l = t R / (r^2 sqrt(1 - nu^2))``. The
    section is free to distort, so the solved curved section has the effect."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate

    r, t, nu, n = 0.1, 2e-3, 0.3, 48
    pts = {i + 1: (r * np.cos(2 * np.pi * i / n), r * np.sin(2 * np.pi * i / n)) for i in range(n)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]
    lams = {1: WallLaminate.isotropic(E, nu, t, rho=2700.0)}
    mesh = SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), lams, elements_along=2)
    R = lam * r * r / t
    straight = SolidSectionAnalysis(mesh).flexibility[2, 2]
    curved = SolidSectionAnalysis(mesh, initial_curvature=(-1.0 / R, 0.0, 0.0)).flexibility[2, 2]
    lp = lam / np.sqrt(1 - nu**2)
    karman = (10 + 12 * lp**2) / (1 + 12 * lp**2)
    # Karman's two-term solution is itself within about 1 % of the exact one at these l
    assert curved / straight == pytest.approx(karman, rel=0.01)


@pytest.mark.parametrize("kind", ["curved", "tapered"])
def test_coupled_solve_factors_nothing_larger_than_the_saddle(kind, monkeypatch):
    """SM-007 (#192): the six coupled load cases of a curved or tapered section are solved one
    column at a time (``_solve_rate_system``), never as the Kronecker system six times the
    saddle's size, whose fill-in ran out of memory on blade sections. Same answer as that
    system, to round-off."""
    import anisotropic_section_model.solid.section_analysis as sa_mod

    mat = SolidMaterial(140e9, 10e9, 10e9, 5e9, 5e9, 3.5e9, 0.3, 0.3, 0.4, 1500.0)
    mesh = SectionMesh.rectangle(0.3, 0.05, 12, 3, mat)
    mesh.theta = [30.0] * len(mesh.elements)
    if kind == "curved":
        def build():
            return SolidSectionAnalysis(mesh, initial_curvature=(0.4, -0.7, 1.1))
    else:
        other = SectionMesh.rectangle(0.28, 0.045, 12, 3, mat)
        other.theta = mesh.theta

        def build():
            return SolidSectionAnalysis.between(mesh, other, 0.5)
    sizes = []
    real_splu = sa_mod.spla.splu

    def recording_splu(A, *args, **kwargs):
        sizes.append(A.shape[0])
        return real_splu(A, *args, **kwargs)

    monkeypatch.setattr(sa_mod.spla, "splu", recording_splu)
    an = build()
    K = an.stiffness
    saddle = an.n_dof + 6 + an._independent(an._matrices["D_modes"]).shape[1]
    assert sizes and max(sizes) <= saddle

    # the Kronecker system it replaces, solved directly on this small mesh
    m, D = an._matrices, an._independent(an._matrices["D_modes"])
    S, N1 = an._saddle_matrix(D), _first_order(m, D.shape[1])
    N2 = _second_order(m["Mx"], D.shape[1])
    Tk = sa_mod._rate_map((0.4, -0.7, 1.1) if kind == "curved" else None)
    J = np.zeros((saddle, 6))
    J[an.n_dof:an.n_dof + 6] = np.eye(6)
    big = (sp.kron(sp.identity(6), S) - sp.kron(sp.csr_matrix(Tk.T), N1) - sp.kron(sp.csr_matrix((Tk @ Tk).T), N2))
    X_kron = real_splu(big.tocsc()).solve(J.T.ravel()).reshape(6, saddle).T
    X = sa_mod._solve_rate_system(S, N1, N2, Tk, J)
    np.testing.assert_allclose(X, X_kron, rtol=0, atol=1e-9 * np.abs(X_kron).max())
    assert np.all(np.isfinite(K))


def _first_order(m, nD):
    Cx, L = m["Cx"], m["L"]
    return sp.bmat([[-(Cx - Cx.T), sp.csr_matrix(L), None], [sp.csr_matrix(-L.T), None, None],
                    [None, None, sp.csr_matrix((nD, nD))]], format="csr")


def _second_order(Mx, nD):
    return sp.bmat([[Mx, None], [None, sp.csr_matrix((6 + nD, 6 + nD))]], format="csr")
