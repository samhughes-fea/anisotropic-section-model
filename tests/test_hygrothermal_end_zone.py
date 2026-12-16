"""The decaying part of thermal loads (P5b): ``solid.hygrothermal.HygrothermalEndZone`` and the
load vectors of ``solid_mode_basis(loads=)``.

- A bimetal strip with its whole spectrum (a dense solve of the deflated pencil): a free end is
  traction free and a clamped end holds every node, to round-off, at either end of the beam;
  far from the end the state is the free beam's.
- The slowest modes alone: the residual left at the end shrinks as modes are added.
- A compatible load (a homogeneous section, uniform change) needs no end zone at a free end.
- Load vectors on a mode basis: the plane-section rows are the eigenstress resultants
  (elementary ``N_T`` of one hot layer), and they map with the basis.
"""

import numpy as np
import pytest
import scipy.linalg as sl
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

HOT = HygrothermalState(delta_temperature=100.0)


def _iso(E, nu, a):
    G = E / (2 * (1 + nu))
    return card_from_constants(E, E, G, nu, G, G, hygrothermal=HygrothermalProperties(a, a))


@pytest.fixture(scope="module")
def strip():
    lam = WallLaminate([make_ply(_iso(200e9, 0.3, 12e-6), 1e-3), make_ply(_iso(70e9, 0.3, 23e-6), 1.5e-3)])
    geo = MidlineGeometry({1: (-0.01, 0.0), 2: (0.01, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=6, rows_per_ply=1))


def _all_modes(an):
    """Every decaying pair of a small section: a dense eigensolve of the shift-inverted pencil
    with the central space projected out (as ``SectionSpectrum`` iterates on it)."""
    spec = SectionSpectrum(an, n_modes=2)
    n, L, sigma = spec.n, spec.length, 1e-3
    apply, P = spec._solve_pencil(sigma), spec._projector
    Op = np.column_stack([P(apply(P(e))) for e in np.eye(2 * n)])
    nu, Z = sl.eig(Op)
    ok = np.abs(nu) > 1e-8 * np.abs(nu).max()
    lam = (sigma + 1.0 / nu[ok]) / L
    Z = Z[:, ok]
    start = [(lam[i], an.T @ Z[:n, i]) for i in np.where(lam.real < 0)[0]]
    end = [(lam[i], an.T @ Z[:n, i]) for i in np.where(lam.real > 0)[0]]
    assert len(start) == len(end) == n - 6
    return start, end


def test_the_whole_spectrum_meets_either_end_exactly(strip):
    start, end = _all_modes(strip)
    for side, modes in (("start", start), ("end", end)):
        free = HygrothermalEndZone(strip, HOT, end="free", side=side, modes=modes)
        assert free.traction_residual < 1e-8
        clamp = HygrothermalEndZone(strip, HOT, end="clamped", side=side, modes=modes)
        assert clamp.displacement_residual < 1e-8
    # far from the end: the free beam's residual state
    far = free.point_stresses(-0.05)
    np.testing.assert_allclose(far, free._sigma_T, atol=1e-5 * np.abs(free._sigma_T).max())
    # a free end takes the layers' axial forces from zero to the free beam's within a few thicknesses
    bottom = [e for e, t in enumerate(strip.mesh.plies) if t[1] == 0]
    z = HygrothermalEndZone(strip, HOT, end="free", modes=start)
    N_far = z.section_force_of(bottom, 0.05)
    assert abs(N_far) > 0.0
    assert z.section_force_of(bottom, 2.5e-3) == pytest.approx(N_far, rel=0.01)
    assert abs(z.section_force_of(bottom, 0.0)) < 0.5 * abs(N_far)


@pytest.fixture(scope="module")
def square():
    return SolidSectionAnalysis(SectionMesh.rectangle(0.02, 0.02, 3, 3, SolidMaterial.isotropic(70e9, 0.3, alpha=23e-6)))


def _cubic(element, yz):
    """A temperature with no symmetry of the square, so every mode pair is excited."""
    y, z = yz
    return HygrothermalState(delta_temperature=100.0 * ((y / 0.01) ** 3 + (y * z / 1e-4) ** 2))


def test_modes_that_share_an_eigenvalue_are_all_used(square):
    """SM-011: the square's whole spectrum has repeated eigenvalues (two modes each). Every
    mode is used, at either end, so the end conditions are met exactly; with the slowest
    modes, the end zone uses as many as it was asked for."""
    start, end = _all_modes(square)
    lams = np.array([m[0] for m in start])
    assert sum(np.sum(np.abs(lams - l) <= 1e-6 * abs(l)) > 1 for l in lams) > 0
    for side, modes in (("start", start), ("end", end)):
        free = HygrothermalEndZone(square, _cubic, end="free", side=side, modes=modes)
        assert free.lams.size == len(modes)
        assert free.traction_residual < 1e-8
        clamp = HygrothermalEndZone(square, _cubic, end="clamped", side=side, modes=modes)
        assert clamp.displacement_residual < 1e-8
    spec = SectionSpectrum(square, n_modes=12)
    assert np.any([abs(a.lam - b.lam) <= 1e-6 * abs(a.lam) for i, a in enumerate(spec.modes) for b in spec.modes[i + 1:]])
    for side in ("start", "end"):
        z = HygrothermalEndZone(square, _cubic, end="free", side=side, n_modes=12)
        # every mode found is used (12, plus the conjugate of a complex mode cut off at the
        # 12th), and they are independent: the end-zone fields have full rank
        assert z.lams.size >= 12
        # the modes that share an eigenvalue are independent (unit columns, well above the 1e-4 the
        # end zone itself uses to tell a new mode). Displacement fields of different
        # eigenvalues of a quadratic pencil need not be independent, so only groups are checked
        for lam in z.lams:
            group = np.abs(z.lams - lam) <= 1e-6 * abs(lam)
            U = z._phi[:, group] / np.linalg.norm(z._phi[:, group], axis=0)
            s = np.linalg.svd(U, compute_uv=False)
            assert s[-1] > 1e-7 * s[0], (side, lam, np.array2string(z.lams, threshold=10_000), s)


def test_more_slow_modes_leave_less_at_the_end(strip):
    res = [HygrothermalEndZone(strip, HOT, end="clamped", n_modes=n).displacement_residual for n in (4, 16, 48)]
    assert res[0] > res[1] > res[2]


def test_a_compatible_load_needs_no_end_zone_at_a_free_end():
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.04, 0.02, 4, 2, SolidMaterial.isotropic(70e9, 0.3, alpha=23e-6)))
    z = HygrothermalEndZone(an, HOT, end="free", n_modes=4)
    assert np.abs(z.amplitudes).max() * np.abs(z._phi).max() < 1e-12 * 23e-6 * 100.0 * 0.04
    # a clamp holds the section's own expansion, so it does need one
    c = HygrothermalEndZone(an, HOT, end="clamped", n_modes=4)
    assert np.abs(c.amplitudes).max() > 0.0


def test_load_vectors_on_a_mode_basis(strip):
    basis = solid_mode_basis(strip, "beam", loads={"hot": HOT})
    n = basis.n
    f = basis.loads["hot"]
    assert f.shape == (2 * n,)
    # the plane-section rows on q': int tau_xx (N), int z tau_xx (M_y), -int y tau_xx (M_z)
    N = sum(p.weight * (p.C @ e)[0] for p, e in zip(strip._points, strip.hygrothermal(HOT).free_strain_points))
    assert f[0] == pytest.approx(N, rel=1e-12)
    # E alpha dT A of each layer (uniaxial eigenstress of an isotropic layer is E alpha dT / (1 - 2 nu))
    A1, A2 = 0.02 * 1e-3, 0.02 * 1.5e-3
    expected = (200e9 * 12e-6 * A1 + 70e9 * 23e-6 * A2) * 100.0 / (1 - 2 * 0.3)
    assert f[0] == pytest.approx(expected, rel=1e-10)
    # every plane-section row: the moments int z tau_xx (q'_4) and -int y tau_xx (q'_5), no
    # shear or torque rows, and nothing on the amplitudes q of the plane-section motions
    tx = [(p.C @ e)[0] for p, e in zip(strip._points, strip.hygrothermal(HOT).free_strain_points)]
    M_y = sum(p.weight * p.z * t for p, t in zip(strip._points, tx))
    M_z = -sum(p.weight * p.y * t for p, t in zip(strip._points, tx))
    assert abs(M_y) > 1e-6 * N * 2.5e-3
    assert f[4] == pytest.approx(M_y, rel=1e-12)
    np.testing.assert_allclose(f[[1, 2, 3, 5]], [0.0, 0.0, 0.0, M_z], atol=1e-12 * abs(N) * 2.5e-3)
    np.testing.assert_allclose(f[n:n + 6], 0.0, atol=1e-12 * abs(N))
    # the vectors turn with the basis
    L = np.eye(6)[[1, 0, 2, 4, 3, 5]]
    m = basis.mapped(L, "B")
    e = np.random.default_rng(0).standard_normal(2 * n)
    Lq = np.eye(n)
    Lq[:6, :6] = L
    e_m = np.concatenate([Lq @ e[:n], Lq @ e[n:]])
    assert m.loads["hot"] @ e_m == pytest.approx(f @ e, rel=1e-12)


def test_refusals(strip):
    with pytest.raises(ValueError, match="end must be"):
        HygrothermalEndZone(strip, HOT, end="pinned")
    with pytest.raises(ValueError, match="decay into the beam"):
        HygrothermalEndZone(strip, HOT, modes=[(1.0, np.zeros(strip.n_full))])
    tapered = SolidSectionAnalysis(strip.mesh, taper_rates=np.full(strip.mesh.nodes.shape, 0.01))
    with pytest.raises(NotImplementedError):
        HygrothermalEndZone(tapered, HOT)
