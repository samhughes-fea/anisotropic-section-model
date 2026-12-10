"""Mindlin (shear-deformable) ring bending of thin walls in the GBT cross-section modes."""

import numpy as np
import pytest
import scipy.linalg as sl
from laminate_constitutive_model.laminate_kinematics import FSDTModel

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes, ring_shear_stiffness
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import _engine_gbt_section_derivative

GLASS = card_from_constants(E1=39e9, E2=8.6e9, G12=3.8e9, nu12=0.28, G13=3.8e9, G23=3.0e9, rho=1900.0)
FOAM = card_from_constants(E1=105e6, E2=105e6, G12=40e6, nu12=0.31, G13=40e6, G23=40e6, rho=100.0)
FACE = (0.0, 45.0, -45.0)
MODES = 4


def sandwich(tc, split=4):
    face = [make_ply(GLASS, 2e-3 / 3, a) for a in FACE]
    return WallLaminate(face + [make_ply(FOAM, tc / split, 0.0)] * split + face[::-1])


def polygon(n, radius=0.2):
    pts = {i + 1: (radius * np.cos(2 * np.pi * i / n), radius * np.sin(2 * np.pi * i / n)) for i in range(n)}
    return MidlineGeometry(pts, [MidlineWall(i, i, i % n + 1, 1) for i in range(1, n + 1)])


def channel():
    pts = {1: (0.1, 0.1), 2: (0.0, 0.1), 3: (0.0, -0.1), 4: (0.1, -0.1)}
    return MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1)])


def ring_frequencies(section):
    K, M = section.gbt_matrices(MODES)
    return np.sort(sl.eigh(K[-MODES:, -MODES:], M[-2 * MODES:-MODES, -2 * MODES:-MODES], eigvals_only=True))


class _Scaled:
    """An LCM-like section model with a very stiff transverse shear."""

    def transverse_shear_matrix(self, laminate):
        return 1e8 * np.asarray(FSDTModel().transverse_shear_matrix(laminate))


def test_ring_shear_stiffness_is_the_sandwich_value():
    """The default (LCM's energy-consistent shear) gives a foam core's G_c d^2 / t_c; a fixed
    5/6 adds the faces in parallel and overstates it many times."""
    tc = 20e-3
    lam = sandwich(tc)
    Gc = FOAM.elastic.G23
    assert ring_shear_stiffness(lam) == pytest.approx(Gc * (tc + 2e-3) ** 2 / tc, rel=0.03)
    assert ring_shear_stiffness(lam, FSDTModel()) > 5 * ring_shear_stiffness(lam)


def test_element_is_the_exact_timoshenko_beam():
    """The ring energy of one frame element is the closed-form Timoshenko beam stiffness."""
    lam = sandwich(20e-3)
    modes = CrossSectionModes(ThinWalledSectionAnalysis(channel(), {1: lam}), wall_theory="mindlin")
    e = modes._elements[1]
    D, S, L = modes._laws[1][3, 3], modes._shear[1], e["le"]
    T = np.zeros((8, 4))
    T[0:2, 0], T[2, 1], T[4:6, 2], T[6, 3] = e["n"], 1.0, e["n"], 1.0
    xg, wg = np.polynomial.legendre.leggauss(5)
    Ke = np.zeros((4, 4))
    for x, w in zip(xg, wg):
        f = modes._fields(e, 0.5 * (1.0 + x))
        th_s, gam = f["th_s"] @ T, f["gam"] @ T
        Ke += 0.5 * w * L * (D * np.outer(th_s, th_s) + S * np.outer(gam, gam))
    phi = 12.0 * D / (S * L**2)
    exact = D / (L**3 * (1.0 + phi)) * np.array([
        [12.0, 6 * L, -12.0, 6 * L],
        [6 * L, (4 + phi) * L**2, -6 * L, (2 - phi) * L**2],
        [-12.0, -6 * L, 12.0, -6 * L],
        [6 * L, (2 - phi) * L**2, -6 * L, (4 + phi) * L**2]])
    assert phi > 0.1
    assert np.allclose(Ke, exact, rtol=1e-10, atol=1e-10 * np.abs(exact).max())


def test_stiff_shear_recovers_kirchhoff():
    an = ThinWalledSectionAnalysis(channel(), {1: sandwich(10e-3)}, n_sub=2)
    kir = CrossSectionModes(an)
    stiff = CrossSectionModes(an, wall_theory="mindlin", shear_model=_Scaled())
    assert np.allclose(stiff.eigenvalues[:4], kir.eigenvalues[:4], rtol=1e-5)
    Kk, Ks = kir.stiffness(3, 1), stiff.stiffness(3, 1)
    # a mode may come out with the other sign
    assert np.allclose(np.abs(Ks), np.abs(Kk), rtol=1e-5, atol=1e-6 * np.abs(Kk).max())


def test_rigid_rotation_does_not_shear():
    modes = CrossSectionModes(ThinWalledSectionAnalysis(polygon(8), {1: sandwich(20e-3)}), wall_theory="mindlin")
    R = modes._rigid
    B = modes._frame_matrices["B"]
    assert np.abs(R.T @ B @ R).max() < 1e-9 * np.abs(B).max()


def test_beam_matrices_do_not_change():
    an = ThinWalledSectionAnalysis(polygon(16), {1: sandwich(20e-3)})
    kir = SectionAnalysis.from_thin_walled(an, gbt_modes=2)
    mind = SectionAnalysis.from_thin_walled(an, gbt_modes=2, gbt_wall_theory="mindlin")
    assert np.array_equal(kir.stiffness, mind.stiffness)
    assert not np.allclose(kir.gbt_stiffness, mind.gbt_stiffness)


def test_unknown_theory_and_layup_derivative_raise():
    an = ThinWalledSectionAnalysis(channel(), {1: sandwich(5e-3)})
    with pytest.raises(ValueError, match="wall_theory"):
        CrossSectionModes(an, wall_theory="reissner")
    with pytest.raises(NotImplementedError, match="Mindlin"):
        _engine_gbt_section_derivative(CrossSectionModes(an, wall_theory="mindlin"), None, 1)


@pytest.mark.parametrize("tc, kirchhoff_over", [(10e-3, 0.3), (40e-3, 1.4)])
def test_sandwich_ring_against_the_solid_engine(tc, kirchhoff_over):
    """A foam-cored ring (32-sided, R = 0.2 m): Kirchhoff walls overstate its ovalising
    frequencies by 30-150 %; Mindlin walls with the sandwich shear stiffness come within 5 %."""
    geometry, lams = polygon(32), {1: sandwich(tc)}
    thin = ThinWalledSectionAnalysis(geometry, lams)
    solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(geometry, lams, elements_along=1, rows_per_ply=1))
    ref = ring_frequencies(SectionAnalysis.from_solid(solid, gbt_modes=MODES))
    kir = ring_frequencies(SectionAnalysis.from_thin_walled(thin, gbt_modes=MODES))
    mind = ring_frequencies(SectionAnalysis.from_thin_walled(thin, gbt_modes=MODES, gbt_wall_theory="mindlin"))
    assert np.all(kir / ref - 1.0 > kirchhoff_over)
    assert np.all(np.abs(mind / ref - 1.0) < 0.05)
    assert np.all(mind < kir)
