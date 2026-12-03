"""The package's one axis convention (``axes``): the engine and BeamDyn conversions."""

import numpy as np
import pytest

from anisotropic_section_model import axes


def _spd(n, seed=0):
    a = np.random.default_rng(seed).normal(size=(n, n))
    return a @ a.T + n * np.eye(n)


def test_engine_names_map_to_public_names():
    # engine (x, y, z) = swapped (z, x, y), and engine (y, z) = B (Y, X): eps stays,
    # kappa_y -> kappa_Y, kappa_z -> kappa_X, gamma_xy -> gamma_Y, gamma_xz -> gamma_X,
    # phi -> kappa_Z; curvatures (pseudo-vectors) change sign, shears do not
    relabel = {"eps": ("eps", 1), "kappa_y": ("kappa_Y", -1), "kappa_z": ("kappa_X", -1),
               "gamma_xy": ("gamma_Y", 1), "gamma_xz": ("gamma_X", 1), "phi": ("kappa_Z", -1)}
    T = np.column_stack([axes.from_engine(e) for e in np.eye(6)])
    for i, name in enumerate(axes.STRAINS):
        j = int(np.flatnonzero(T[i])[0])
        assert relabel[axes.ENGINE_STRAINS[j]] == (name, T[i, j])
    swapped = [axes.ENGINE_STRAINS[i] for i in axes.FROM_ENGINE]
    assert swapped == ["gamma_xy", "gamma_xz", "eps", "kappa_y", "kappa_z", "phi"]


@pytest.mark.parametrize("n", [6, 7])
def test_from_engine_and_to_engine_are_inverse(n):
    K = _spd(n)
    np.testing.assert_array_equal(axes.to_engine(axes.from_engine(K)), K)
    v = np.arange(n, dtype=float)
    np.testing.assert_array_equal(axes.from_engine(axes.to_engine(v)), v)
    if n == 7:  # the warping entry keeps its place
        assert axes.from_engine(K)[6, 6] == K[6, 6]


def test_from_engine_conserves_energy():
    K, e = _spd(6, 1), np.random.default_rng(2).normal(size=6)
    assert np.isclose(e @ K @ e, axes.from_engine(e) @ axes.from_engine(K) @ axes.from_engine(e))


def test_from_engine_stacks_matrices():
    K = np.stack([_spd(6, s) for s in range(3)])
    out = axes.from_engine(K)
    for i in range(3):
        np.testing.assert_array_equal(out[i], axes.from_engine(K[i]))


def test_legacy_permutation_is_the_same_and_deprecated():
    from anisotropic_section_model import thin_wall

    with pytest.warns(DeprecationWarning, match="FROM_ENGINE"):
        assert thin_wall.BEAMDYN_FROM_ONEDFEM == list(axes.FROM_ENGINE)


def test_section_analysis_from_public_tables_is_in_the_engine_frame():
    from anisotropic_section_model.section_analysis import SectionAnalysis

    K = _spd(6, 3)
    sa = SectionAnalysis.from_matrices(K, frame="public")
    assert sa.frame == "engine"
    np.testing.assert_allclose(sa.stiffness, axes.to_engine(K), rtol=1e-12)


def test_swapped_to_b_is_an_involution_and_kernel_twist_flips():
    T = axes.SWAPPED_TO_B
    np.testing.assert_array_equal(T @ T, np.eye(6))
    assert np.linalg.det(T[:3, :3]) == -1.0
    np.testing.assert_array_equal(T[3:, 3:], -T[:3, :3])  # moments are pseudo-vectors
    np.testing.assert_array_equal(axes.twist_from_kernel([10.0, -2.5]), [-10.0, 2.5])
    np.testing.assert_array_equal(axes.twist_to_kernel(axes.twist_from_kernel(7.0)), 7.0)


def test_mirror_is_deprecated():
    with pytest.warns(DeprecationWarning, match="SWAPPED_TO_B"):
        M = axes.MIRROR
    assert M is axes.SWAPPED_TO_B


def test_swapped_to_b_matches_the_kernel():
    frames = pytest.importorskip("implicit_geometry_kernel.frames")
    if not hasattr(frames, "SWAPPED_TO_B_WRENCH"):
        pytest.skip("kernel without the swapped-order maps (R1.27 to R1.29)")
    np.testing.assert_array_equal(axes.SWAPPED_TO_B, frames.SWAPPED_TO_B_WRENCH)


def test_moments_in_b_are_right_handed():
    rng = np.random.default_rng(9)
    r_sw, f_sw = rng.normal(size=(10, 3)), rng.normal(size=(10, 3))
    w_sw = np.concatenate([f_sw.sum(0), np.cross(r_sw, f_sw).sum(0)])
    r_b, f_b = r_sw[:, [1, 0, 2]], f_sw[:, [1, 0, 2]]
    w_b = np.concatenate([f_b.sum(0), np.cross(r_b, f_b).sum(0)])
    np.testing.assert_allclose(axes.from_swapped(w_sw), w_b, atol=1e-12)


def test_to_beamdyn_frame_untwists():
    K = _spd(6, 4)
    # a section twisted by theta = +15 degrees is the untwisted one turned by -15 degrees about Z
    K_twisted = axes.rotation6(-15.0) @ K @ axes.rotation6(-15.0).T
    np.testing.assert_allclose(axes.to_beamdyn_frame(K_twisted, 15.0), K, atol=1e-12)


def test_rigid_body_mass_matrix_form_holds_in_b():
    mass = {"m": 2.0, "y_m": 0.3, "z_m": -0.1, "I_yy": 0.5, "I_zz": 0.9, "I_yz": 0.05}
    X_r, Y_r = 0.02, -0.04
    M = axes.mass_matrix(mass, (X_r, Y_r))
    Xc, Yc = mass["z_m"] - X_r, mass["y_m"] - Y_r  # engine (y, z) = B (Y, X)
    m = mass["m"]
    assert (M[0, 5], M[1, 5], M[2, 3], M[2, 4]) == pytest.approx((-m * Yc, m * Xc, m * Yc, -m * Xc))
    i_XX = mass["I_zz"] - 2 * Y_r * m * mass["y_m"] + m * Y_r**2  # int rho (Y - Y_r)^2
    assert M[3, 3] == pytest.approx(i_XX)


def test_rejects_short_or_non_square():
    with pytest.raises(ValueError):
        axes.from_engine(np.zeros(5))
    with pytest.raises(ValueError):
        axes.from_engine(np.zeros((6, 7)))
