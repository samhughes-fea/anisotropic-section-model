"""Decay rates of beam bases against the exact spectrum (``gbt_decay_rates``,
``benscoter_decay_rates``, ``SectionSpectrum.compare``; P3, #212)."""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import (SectionMesh, SectionSpectrum, SolidSectionAnalysis,
                                             benscoter_decay_rates, gbt_decay_rates)
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.thin_walled import (CrossSectionModes, MidlineGeometry, MidlineWall,
                                                   ThinWalledSectionAnalysis, WallLaminate)
from laminate_constitutive_model import Laminate, create_default_library

BEAM = np.diag([2e9, 5e6, 3e6, 4e8, 4e8, 1e5])         # EA, EIy, EIz, GA, GA, GJ


def test_benscoter_rate_of_a_decoupled_section():
    """GJ theta'^2 + K_d (psi - theta')^2 + EI_w psi'^2: lambda^2 = GJ K_d / (EI_w (GJ + K_d))."""
    GJ, Kd, EIw = 1e5, 3e5, 2e3
    K = np.zeros((8, 8))
    K[:6, :6] = BEAM
    K[5, 5], K[6, 6], K[7, 7] = GJ, Kd, EIw
    rates = benscoter_decay_rates(K, scale=0.3)
    assert rates.size == 1
    assert rates[0] == pytest.approx(-np.sqrt(GJ * Kd / (EIw * (GJ + Kd))), rel=1e-10)


def test_gbt_rates_of_one_decoupled_mode():
    """C a''^2 + D a'^2 + B a^2: C lambda^4 - D lambda^2 + B = 0."""
    C, D, B = 2.0, 3.0, 50.0
    m, p = 1, 1
    K = np.zeros((6 + 2 * p + 3 * m,) * 2)
    K[:6, :6] = BEAM
    K[6, 6], K[7, 7] = 1e6, 1e8                    # b' and b of one warping mode
    K[8, 8], K[9, 9], K[10, 10] = C, D, B
    rates = gbt_decay_rates(K, m, scale=0.5)
    exact = np.roots([C, 0.0, -D, 0.0, B])
    exact = exact[exact.real < 0]
    warp = -np.sqrt(1e8 / 1e6)
    assert np.min(np.abs(rates - warp)) < 1e-10 * abs(warp)
    for lam in exact:
        assert np.min(np.abs(rates - lam)) < 1e-10 * abs(lam)
    assert rates.size == 3
    assert np.all(np.diff(rates.real) <= 1e-12)    # slowest first


def test_gbt_rates_refuse_a_wrong_mode_count():
    with pytest.raises(ValueError):
        gbt_decay_rates(np.eye(11), 2)
    with pytest.raises(ValueError):
        benscoter_decay_rates(np.eye(7))


def test_benscoter_gives_the_slowest_mode_of_an_i_section():
    """Vlasov's restrained torsion: Benscoter from the 2D section within 1e-3 of the exact mode."""
    pts = {1: (-0.05, -0.1), 2: (0.0, -0.1), 3: (0.05, -0.1), 4: (-0.05, 0.1), 5: (0.0, 0.1), 6: (0.05, 0.1)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1),
             MidlineWall(5, 2, 5, 1)]
    al = WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("Al-6061-T6"), [0], 2e-3))
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: al},
                                                           elements_along=8, rows_per_ply=1))
    s = SectionSpectrum(an, n_modes=2)
    cmp = s.compare(benscoter_decay_rates(an.benscoter_stiffness, s.length))
    assert len(cmp) == len(s.eigenvalues)
    lam, model, err = cmp[0]
    assert lam == s.eigenvalues[0] and model is not None
    assert err < 1e-3
    assert s.compare([])[0][1] is None


def _box_mesh():
    al = WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("Al-6061-T6"), [0], 2e-3))
    pts = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    geom = MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    return SectionMesh.from_thin_walled(geom, {1: al}, elements_along=16, rows_per_ply=2)


def test_gbt_rates_on_a_curved_beam_leave_out_the_central_roots():
    """With ``initial_curvature`` the beam strains turn with the frame; roots on the
    imaginary axis (the central ``+-i |k|``) are not decay rates, and a slow curvature
    leaves a straight section's decaying roots nearly where they were."""
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.3, 0.1, 8, 4, SolidMaterial.isotropic(70e9, 0.3, 2700.0)))
    K = SolidCrossSectionModes(an).stiffness(2)
    straight = gbt_decay_rates(K, 2, 0.3)
    turned = gbt_decay_rates(K, 2, 0.3, initial_curvature=(0.0, 0.0, 0.5))
    assert np.all(np.abs(turned.real) > 1e-4 * np.abs(turned))
    near = turned[np.argmin(np.abs(turned - straight[0]))]
    assert abs(near - straight[0]) < 1e-2 * abs(straight[0])


def test_gbt_kinematics_over_stiffen_a_curved_box():
    """Why solid GBT matrices refuse curved sections (R5 section 3.10): bent to R = 10 m, a
    0.4 x 0.2 m aluminium box's slowest exact distortion root moves by about 5 %, GBT's by
    almost 90 %: its axial fields ride on ``a'`` and cannot relax the fibre-length strain
    of a distortion that is constant along a curved beam."""
    k = (0.0, 0.0, 0.1)
    mesh = _box_mesh()
    exact0 = SectionSpectrum(SolidSectionAnalysis(mesh), n_modes=2).eigenvalues[0]
    curved = SolidSectionAnalysis(mesh, initial_curvature=k)
    exact = SectionSpectrum(curved, n_modes=2).eigenvalues[0]
    modes = SolidCrossSectionModes(curved)
    with pytest.raises(NotImplementedError, match="over-stiffen"):
        modes.stiffness(4)
    K = modes._stiffness(curved._points, 4, None)       # the refused matrices, for the record
    gbt = gbt_decay_rates(K, 4, 0.4, initial_curvature=k)
    gbt = gbt[np.argmin(np.abs(gbt - exact))]
    assert abs(exact - exact0) < 0.1 * abs(exact0)
    assert abs(gbt - exact) > 0.5 * abs(exact)


def _i_section():
    pts = {1: (-0.05, -0.1), 2: (0.0, -0.1), 3: (0.05, -0.1), 4: (-0.05, 0.1), 5: (0.0, 0.1), 6: (0.05, 0.1)}
    ends = [(1, 2), (2, 3), (4, 5), (5, 6), (2, 5)]
    al = WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("Al-6061-T6"), [0], 2e-3))
    geom = MidlineGeometry(pts, [MidlineWall(i, a, b, 1) for i, (a, b) in enumerate(ends, 1)])
    return ThinWalledSectionAnalysis(geom, {1: al})


def _aluminium_box():
    al = WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("Al-6061-T6"), [0], 2e-3))
    pts = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]), {1: al})


def _carbon_box():
    ply = create_default_library().get("T300/5208")
    wall = WallLaminate.from_laminate(Laminate.from_angles(ply, [30, -30, -30, 30], 5e-4))
    pts = {1: (-0.25, -0.1), 2: (0.25, -0.1), 3: (0.25, 0.1), 4: (-0.25, 0.1)}
    geom = MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geom, {1: wall}, elements_along=8, rows_per_ply=1))


def _equation(K, m, lam, k):
    """The beam's whole equation at ``lam``, its six motions included, in the frame that turns by ``k``:
    ``L(-lam)^T K L(lam)`` on ``(u, theta, b, a)``. Singular at a decay rate. Built apart from the
    package's solver, which leaves the six motions out."""
    ne = K.shape[0]
    p = (ne - 6 - 3 * m) // 2
    skew = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    e1x = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, -1.0], [0.0, 1.0, 0.0]])

    def strains(x):
        L = np.zeros((ne, 6 + p + m), dtype=complex)
        L[np.ix_([0, 3, 4], [0, 1, 2])] = L[np.ix_([5, 1, 2], [3, 4, 5])] = x * np.eye(3) + skew
        L[np.ix_([0, 3, 4], [3, 4, 5])] = e1x
        for power, first, n, col in ((1, 6, p, 6), (0, 6 + p, p, 6), (2, 6 + 2 * p, m, 6 + p),
                                     (1, 6 + 2 * p + m, m, 6 + p), (0, 6 + 2 * p + 2 * m, m, 6 + p)):
            L[first:first + n, col:col + n] = x ** power * np.eye(n)
        return L

    P = strains(-lam).T @ K @ strains(lam)
    for _ in range(20):                              # rows and columns to one size
        r, c = (1.0 / np.sqrt(np.abs(P).max(axis=i)) for i in (1, 0))
        P = r[:, None] * P * c
    return np.linalg.svd(P, compute_uv=False)


@pytest.mark.parametrize("section, m", [("I", 1), ("I", 2), ("box", 2), ("box", 4), ("box", 6)])
def test_no_rate_comes_from_the_rigid_motions(section, m):
    """Numerics (D6 SM-046): a beam with ``p`` warping and ``m`` distortional fields has ``p + 2 m``
    decaying solutions, and they do not depend on ``scale``. Round-off in the twelve zero roots of the rigid
    motions and section forces used to add slow ones, up to 0.22 per metre on the I-section (true: 0.35).
    Each rate makes the beam's whole equation singular, on a straight and on a curved beam: its smallest
    singular value is under 1e-4 of that 1 % away, which puts the rate within about 1e-6 of the root."""
    K = CrossSectionModes(_i_section()).stiffness(m) if section == "I" else (
        SolidCrossSectionModes(_carbon_box()).stiffness(m))
    p = (K.shape[0] - 6 - 3 * m) // 2
    rates = gbt_decay_rates(K, m)
    assert rates.size == p + 2 * m
    for scale in (0.05, 0.1, 0.2, 0.4, 2.0):
        np.testing.assert_allclose(gbt_decay_rates(K, m, scale), rates, rtol=1e-7)
    for k in ((0.0, 0.0, 0.0), (0.2, 0.1, 0.5)):
        np.testing.assert_allclose(gbt_decay_rates(K, m, initial_curvature=k), rates, rtol=1e-12)
        for lam in rates[:3]:
            at, off = _equation(K, m, lam, k), _equation(K, m, 1.01 * lam, k)
            assert at[-1] < 1e-4 * off[-1]


@pytest.mark.parametrize("scale", [0.004, 0.02, 0.04, 0.4, 1.0, 8.0])
def test_no_true_rate_is_missing(scale):
    """Numerics (D6 SM-046): the slowest rates of a thin-walled aluminium box are its distortion pair, whatever the
    ``scale``, from a hundredth of the section's width to twenty times it. At a small ``scale`` the pair was missing."""
    rates = gbt_decay_rates(CrossSectionModes(_aluminium_box()).stiffness(2), 2, scale)
    np.testing.assert_allclose(rates[:2], [-0.556313 - 0.549634j, -0.556313 + 0.549634j], rtol=1e-5)


@pytest.mark.parametrize("scale", [0.1, 0.4, 1.0])
def test_benscoter_has_one_rate(scale):
    """Numerics (D6 SM-046): one warping amplitude has one decaying solution."""
    rates = benscoter_decay_rates(_carbon_box().benscoter_stiffness, scale)
    assert rates.size == 1
    assert rates[0] == pytest.approx(benscoter_decay_rates(_carbon_box().benscoter_stiffness, 0.2)[0], rel=1e-9)
