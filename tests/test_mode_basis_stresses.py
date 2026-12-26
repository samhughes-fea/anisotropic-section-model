"""3D stresses of a mode-basis state: ``SolidSectionAnalysis.point_stresses(mode_basis=, modes=)``.

``stress_at`` and ``interface_stresses`` take the same state. Checked against the Saint-Venant
recovery of the section forces, the ply check's ``mode_influence``, the basis in frame B and
turned, and the free beam of a uniform heating.
"""

from __future__ import annotations

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalState, create_default_library

from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_analysis import _D6, SectionAnalysis, _q
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, WallMesh
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import make_ply

METAL = material_strength(Xt=300e6, Xc=300e6, Yt=300e6, Yc=300e6, S12=170e6)
E, NU, ALPHA = 70e9, 0.3, 23e-6


@pytest.fixture(scope="module")
def strip():
    """A [0/90/45/0] strip: plies stacked along ``z``, so it has ply interfaces."""
    ply = create_default_library().get("T300/5208")
    lam = WallLaminate([make_ply(ply, 0.5e-3, a) for a in (0, 90, 45, 0)])
    geo = MidlineGeometry({1: (-0.01, 0.0), 2: (0.01, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=6, rows_per_ply=2))


def _state_of(an, basis, strains):
    """``[q'; q]`` of the basis closest to the point strains (m, 6), and the misfit."""
    Phi = basis.fields
    w = [np.sqrt(p.weight) for p in an._points]
    rows = np.vstack([a * np.hstack([p.Nx @ Phi[p.dofs], p.B @ Phi[p.dofs]]) for a, p in zip(w, an._points)])
    eps = np.concatenate([a * e for a, e in zip(w, strains)])
    z, *_ = np.linalg.lstsq(rows, eps, rcond=None)
    return z, np.linalg.norm(rows @ z - eps) / np.linalg.norm(eps)


@pytest.mark.parametrize("k", range(6))
def test_beam_basis_state_gives_the_stresses_of_its_forces(strip, k):
    f = np.eye(6)[k]
    basis = solid_mode_basis(strip, "beam")
    ref = strip.point_stresses(forces=f)
    z, misfit = _state_of(strip, basis, [p.strain for p in ref])
    assert misfit < 1e-8
    got = strip.point_stresses(mode_basis=basis, modes=z)
    for name in ("strain", "stress", "stress_material", "stress_wall"):
        a, b = (np.array([getattr(p, name) for p in pts]) for pts in (got, ref))
        np.testing.assert_allclose(a, b, atol=1e-7 * np.abs(b).max())
    ia = strip.interface_stresses(mode_basis=basis, modes=z)
    ib = strip.interface_stresses(forces=f)
    assert [r[:2] for r in ia] == [r[:2] for r in ib] and len(ia) == 3 * 6
    scale = max(np.abs(p.stress).max() for p in ref)
    np.testing.assert_allclose([r[4] for r in ia], [r[4] for r in ib], atol=1e-6 * scale)


def test_the_same_on_shear_deformable_walls():
    """A ``WallMesh`` box with unlike walls: its fields hold each wall's free thickening too."""
    ply = create_default_library().get("T300/5208")
    lams = {1: WallLaminate([make_ply(ply, 1e-3, a) for a in (0, 30)]),
            2: WallLaminate([make_ply(ply, 1e-3, a) for a in (90, 30)])}
    b, h = 0.15, 0.06
    geo = MidlineGeometry({1: (-b, -h), 2: (b, -h), 3: (b, h), 4: (-b, h)},
                          [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 2), MidlineWall(4, 4, 1, 2)])
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, lams))
    basis = solid_mode_basis(an, "beam")
    for f in np.eye(6):
        ref = an.point_stresses(forces=f)
        z, misfit = _state_of(an, basis, [p.strain for p in ref])
        assert misfit < 1e-8
        a = np.array([p.stress for p in an.point_stresses(mode_basis=basis, modes=z)])
        c = np.array([p.stress for p in ref])
        np.testing.assert_allclose(a, c, atol=1e-7 * np.abs(c).max())


def test_any_state_equals_the_ply_check_and_does_not_depend_on_the_frame(strip):
    engine = solid_mode_basis(strip, "spectral", 4)
    n = engine.n
    z = np.random.default_rng(2).standard_normal(2 * n)
    ref = np.array([p.stress_material for p in strip.point_stresses(mode_basis=engine, modes=z)])
    check = SectionStrength.from_solid(strip, METAL, mode_basis=engine)
    np.testing.assert_allclose(ref, check.stresses(None, modes=z), atol=1e-10 * np.abs(ref).max())

    in_b = SectionAnalysis.from_solid(strip, mode_basis="spectral", mode_basis_modes=4).mode_basis
    L = np.eye(n)
    L[:6, :6] = _q(_D6, True)
    got = strip.point_stresses(mode_basis=in_b, modes=np.concatenate([L @ z[:n], L @ z[n:]]))
    np.testing.assert_allclose([p.stress_material for p in got], ref, atol=1e-7 * np.abs(ref).max())

    R = np.linalg.qr(np.random.default_rng(3).standard_normal((n - 6, n - 6)))[0]
    turned = engine.rotated(R)
    Q, *_ = np.linalg.lstsq(turned.fields, engine.fields, rcond=None)    # q of the turned basis
    got = strip.point_stresses(mode_basis=turned, modes=np.concatenate([Q @ z[:n], Q @ z[n:]]))
    np.testing.assert_allclose([p.stress_material for p in got], ref, atol=1e-9 * np.abs(ref).max())


def test_heated_free_beam_is_stress_free():
    """The amplitudes hold the expansion, so ``hygrothermal`` takes off the free strain only."""
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 6, 3, SolidMaterial.isotropic(E, NU, alpha=ALPHA)))
    basis = solid_mode_basis(an, "beam")
    resp = an.hygrothermal(HygrothermalState(delta_temperature=50.0))
    z, misfit = _state_of(an, basis, [p.strain for p in an.point_stresses(hygrothermal=resp)])
    assert misfit < 1e-8
    scale = E * ALPHA * 50.0
    s = np.array([p.stress for p in an.point_stresses(mode_basis=basis, modes=z, hygrothermal=resp)])
    assert np.abs(s).max() < 1e-6 * scale
    at = an.stress_at(0, 0.2, -0.3, mode_basis=basis, modes=z, hygrothermal=resp)
    assert np.abs(at.stress).max() < 1e-6 * scale
    assert np.abs(an.stress_at(0, 0.2, -0.3, mode_basis=basis, modes=z).stress).max() > 0.5 * scale


def test_refusals(strip):
    basis = solid_mode_basis(strip, "beam")
    z = np.zeros(2 * basis.n)
    with pytest.raises(ValueError, match="either"):
        strip.point_stresses(forces=np.zeros(6), mode_basis=basis, modes=z)
    with pytest.raises(ValueError, match="needs both"):
        strip.point_stresses(modes=z)
    with pytest.raises(ValueError, match="amplitudes"):
        strip.point_stresses(mode_basis=basis, modes=z[:-1])
    other = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 2, 2, SolidMaterial.isotropic(E, NU)))
    with pytest.raises(ValueError, match="another section"):
        other.point_stresses(mode_basis=basis, modes=z)
