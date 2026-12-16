"""The exact decaying spectrum of a solid section (``solid.SectionSpectrum``, #197).

Checks against what the spectrum must reproduce: the 6 x 6 from its central space alone,
the Papkovich-Fadle roots of a thin strip (plane stress), the axisymmetric end effect of a
thin tube (shell theory) and Vlasov's torsional decay of an open thin-walled section.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.structured import arc_patch, structured_mesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from laminate_constitutive_model import Laminate, create_default_library

STEEL = SolidMaterial.isotropic(200e9, 0.3)
CFRP = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9)

#: first Papkovich-Fadle roots of a strip of half-width c, lambda c (Fadle 1941)
PF_SYMMETRIC = 2.10620 + 1.12536j
PF_ANTISYMMETRIC = 3.74884 + 1.38434j


def _strip(b=1.0, t=0.01, n=40):
    return SolidSectionAnalysis(SectionMesh.rectangle(b, t, n, 1, STEEL))


def test_central_space_is_twelve_dimensional_and_gives_the_6x6():
    an = _strip()
    s = SectionSpectrum(an, n_modes=2)
    assert s.central_basis.shape[1] == 12
    F = an.flexibility
    assert np.abs(s.central_flexibility - F).max() == pytest.approx(0.0, abs=1e-8 * np.abs(F).max())


def test_anisotropic_central_space_gives_the_coupled_6x6():
    """An off-axis composite bar: all couplings of the 6 x 6 come out of the lambda = 0 chains."""
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 8, 4, CFRP, theta=30.0))
    s = SectionSpectrum(an, n_modes=4)
    assert s.central_basis.shape[1] == 12
    F = an.flexibility
    d = np.sqrt(np.diag(F))
    coupling = np.abs(F / np.outer(d, d) - np.eye(6)).max()
    assert coupling > 0.05                                         # the off-axis plies couple the 6 x 6
    assert np.abs(s.central_flexibility - F).max() == pytest.approx(0.0, abs=1e-8 * np.abs(F).max())


def test_strip_has_the_papkovich_fadle_roots():
    c = 0.5
    s = SectionSpectrum(_strip(b=2 * c), n_modes=8)
    lam_c = -s.eigenvalues * c
    for root in (PF_SYMMETRIC, PF_ANTISYMMETRIC):
        assert np.min(np.abs(lam_c - root)) < 1e-4 * abs(root)
        assert np.min(np.abs(lam_c - np.conj(root))) < 1e-4 * abs(root)


def test_tube_axisymmetric_end_effect_matches_shell_theory():
    """beta = (3 (1 - nu^2))^(1/4) / sqrt(R t): lambda = beta (-1 +- i), to O(t / R)."""
    R, t, nu = 1.0, 0.01, 0.3
    mesh = structured_mesh([arc_patch((0.0, 0.0), R - t / 2, R + t / 2, 0.0, 2 * np.pi, 128, 1,
                                      lambda u, v: (1, 0.0))], {1: SolidMaterial.isotropic(70e9, nu)})
    beta = (3 * (1 - nu ** 2)) ** 0.25 / np.sqrt(R * t)
    s = SectionSpectrum(SolidSectionAnalysis(mesh), n_modes=4, shift=beta * (-1 + 1j))
    y, z = mesh.nodes[:, 0], mesh.nodes[:, 1]
    axisymmetric = [m for m in s.modes
                    if np.std(np.abs(m.phi[:, 1] * y + m.phi[:, 2] * z)) < 1e-2 * np.mean(np.abs(m.phi[:, 1] * y
                                                                                              + m.phi[:, 2] * z))]
    assert axisymmetric
    assert axisymmetric[0].lam / beta == pytest.approx(-1 + 1j, rel=3e-3)
    assert axisymmetric[0].label == "in-plane deformation"


def _i_section(b=0.1, h=0.2):
    pts = {1: (-b / 2, -h / 2), 2: (0.0, -h / 2), 3: (b / 2, -h / 2), 4: (-b / 2, h / 2), 5: (0.0, h / 2),
           6: (b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1),
             MidlineWall(5, 2, 5, 1)]
    return MidlineGeometry(pts, walls)


def test_open_section_slowest_mode_is_vlasov_restrained_torsion():
    al = create_default_library().get("Al-6061-T6")
    lams = {1: WallLaminate.from_laminate(Laminate.from_angles(al, [0], 2e-3))}
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(_i_section(), lams, elements_along=16, rows_per_ply=2))
    k_vlasov = np.sqrt(an.stiffness[5, 5] / an.benscoter_stiffness[7, 7])
    slowest = SectionSpectrum(an, n_modes=2).modes[0]
    assert slowest.lam.real == pytest.approx(-k_vlasov, rel=1e-3)
    assert slowest.lam.imag == pytest.approx(0.0, abs=1e-9 * k_vlasov)
    assert slowest.label == "out-of-plane warping"
    assert slowest.decay_length == pytest.approx(1 / k_vlasov, rel=1e-3)
    assert slowest.wavelength == np.inf


def test_eigenvalues_pair_and_their_vectors_are_biorthogonal():
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 8, 4, CFRP, theta=30.0))
    s = SectionSpectrum(an, n_modes=6)
    lam = s.all_eigenvalues
    for v in lam:
        assert np.min(np.abs(lam + v)) < 1e-6 * abs(v) or np.min(np.abs(lam - np.conj(v))) < 1e-6 * abs(v)
    H = s.biorthogonality()
    off = H - np.diag(np.diag(H))
    assert np.abs(off).max() < 1e-6
    assert all(m.residual < 1e-10 for m in s.modes)
    assert all(m.lam.real < 0 for m in s.modes)
    assert np.all(np.diff([abs(m.lam.real) for m in s.modes]) >= -1e-9 * abs(s.modes[-1].lam.real))


def test_central_space_is_twelve_dimensional_on_an_off_axis_box():
    """SM-017: the chain route gave 27 dimensions here (flexibility off by 87 %)."""
    pts = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    box = MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1),
                                MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)])
    ply = create_default_library().get("T300/5208")
    lam = WallLaminate.from_laminate(Laminate.from_angles(ply, [30] * 4, 0.5e-3))
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(box, {1: lam}, elements_along=4, rows_per_ply=1))
    sp = SectionSpectrum(an, n_modes=2)
    assert sp.central_basis.shape[1] == 12
    S = np.asarray(an.flexibility)
    assert np.abs(sp.central_flexibility - S).max() < 1e-9 * np.abs(S).max()
    assert all(m.residual < 1e-10 for m in sp.modes)
