"""Decaying modes and mode bases of shear-deformable walls (``solid.WallMesh``, R2 section 3.12),
and the thin-walled contract's ``mode_basis`` (v3.22)."""

import numpy as np
import pytest
import scipy.sparse.linalg as spla
from laminate_constitutive_model import HygrothermalState, create_default_library

from anisotropic_section_model import SECTION_API_VERSION
from anisotropic_section_model.section_analysis import B_FRAME, _D6, SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis
from anisotropic_section_model.solid.section_loads import SectionLoads
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

T300 = create_default_library().get("T300/5208")
G_ALU = 70e9 / 2.6
ALU = card_from_constants(70e9, 70e9, G_ALU, 0.3, G_ALU, G_ALU, 2700.0)
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
COLD = HygrothermalState(delta_temperature=-100.0)
RATES = (0.02, 0.03, 0.05)
BOX = [(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)]
CHANNEL = [(0.1, -0.1), (0.0, -0.1), (0.0, 0.1), (0.1, 0.1)]
TUBE = [(0.1 * np.cos(a), 0.1 * np.sin(a)) for a in np.linspace(0.0, 2.0 * np.pi, 17)[:-1]]


def lam(*plies):
    return WallLaminate([make_ply(m, t, a) for m, t, a in plies])


def loop(points, ids=(1,), closed=True):
    n = len(points)
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, ids[i % len(ids)])
                            for i in range(n if closed else n - 1)])


SECTIONS = {
    "aluminium box": (loop(BOX), {1: lam((ALU, 4e-3, 0))}),
    "coupled box": (loop(BOX, (1, 2, 3, 2)), {1: lam((T300, 4e-3, -20)), 3: lam((T300, 4e-3, 20)),
                                              2: lam((T300, 1e-3, 20), (T300, 2e-3, -20), (T300, 1e-3, 20))}),
    "channel": (loop(CHANNEL, closed=False), {1: lam((ALU, 4e-3, 0))}),
    "tube": (loop(TUBE), {1: lam((ALU, 4e-3, 0))}),
}


def walls(name, **kw):
    geo, laminates = SECTIONS[name]
    return SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates, elements_along=2), **kw)


def solid(name, **kw):
    geo, laminates = SECTIONS[name]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, laminates, elements_along=8 if name == "tube" else 24,
                                                             rows_per_ply=2), **kw)


def rates_of(an, n=6):
    return np.array([m.lam for m in SectionSpectrum(an, n_modes=n).modes])


def wave_frequencies(an, k, count=4):
    """The lowest ``omega`` of waves ``phi exp(i k x)`` on the whole pencil: no basis, no gauge."""
    f, T = _Operators(an).full, an.T
    H = T.T @ (k * k * f["xx"] + f["ss"] + 1j * k * (f["xs"].T - f["xs"])) @ T
    M = (T.T @ f["M"] @ T).astype(np.complex128)
    w = spla.eigsh((0.5 * (H + H.getH())).tocsc(), k=count, M=M.tocsc(), sigma=-1.0, return_eigenvectors=False)
    return np.sqrt(np.sort(w))


@pytest.mark.parametrize("curvature", [None, RATES], ids=["straight", "curved and twisted"])
@pytest.mark.parametrize("name", list(SECTIONS))
def test_decay_rates_are_the_solid_sections(name, curvature):
    """The six slowest decaying modes within 3 % of the 2D mesh of the same walls."""
    got, ref = rates_of(walls(name, initial_curvature=curvature), 8), rates_of(solid(name, initial_curvature=curvature))
    # modes whose rates are close may change places
    miss = [np.abs(got - lam_).min() / abs(lam_) for lam_ in ref]
    assert max(miss) < 0.03


@pytest.mark.parametrize("name", list(SECTIONS))
def test_waves_and_cut_on_frequencies_are_the_solid_sections(name):
    """Stiffness and mass operators together, at wavelengths of 3 m and 0.8 m."""
    w, s = walls(name), solid(name)
    for k in (2.0, 8.0):
        assert np.abs(wave_frequencies(w, k) / wave_frequencies(s, k) - 1.0).max() < 0.04
    a, b = solid_mode_basis(w, "beam"), solid_mode_basis(s, "beam")
    assert np.abs(a.cut_on[:3] / b.cut_on[:3] - 1.0).max() < 0.035


def test_two_elements_along_a_wall_are_enough():
    """What refinement still moves is the layer of one thickness at the corners (R2 section 6)."""
    for name in ("coupled box", "channel"):
        geo, laminates = SECTIONS[name]
        fine = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates, elements_along=8))
        got, ref = np.sort(np.abs(rates_of(walls(name)))), np.sort(np.abs(rates_of(fine)))
        assert np.abs(got / ref - 1.0).max() < 0.02


def test_sandwich_corner_is_rigid_on_walls():
    """A listed limit (R2 section 6): the core of a solid corner gives, a wall's corner does not,
    so the box's slowest mode decays 10 to 20 % faster on walls."""
    geo, laminates = loop(BOX), {1: lam((T300, 1e-3, 45), (FOAM, 20e-3, 0), (T300, 1e-3, 45))}
    w = SolidSectionAnalysis(WallMesh.from_thin_walled(geo, laminates, elements_along=2))
    s = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, laminates, elements_along=24, rows_per_ply=2))
    assert 0.10 < abs(rates_of(w, 2)[0]) / abs(rates_of(s, 2)[0]) - 1.0 < 0.20


@pytest.mark.parametrize("name", ["coupled box", "channel"])
@pytest.mark.parametrize("kind, modes", [("beam", 0), ("spectral", 4)])
def test_a_basis_holds_the_sections_own_uniform_states_and_waves(name, kind, modes):
    an = walls(name)
    mb = solid_mode_basis(an, kind, modes)
    n, K = mb.n, mb.stiffness
    # uniform extension, bending and twist with every other strain free: the classical stiffness
    fix, free = [0, 4, 5, 3], [1, 2, n + 4, n + 5] + [n + j for j in range(6, n)]
    Kfx = K[np.ix_(free, fix)]
    K4 = K[np.ix_(fix, fix)] - Kfx.T @ np.linalg.pinv(K[np.ix_(free, free)]) @ Kfx
    ref = np.asarray(an.classical_stiffness)
    assert np.abs(K4 - ref).max() < 1e-8 * np.abs(ref).max()
    assert np.sum(np.linalg.eigvalsh(K / np.abs(K).max()) < 1e-12) == 6
    assert np.allclose(mb.mass[6:, 6:], np.eye(n - 6), atol=1e-9)
    if kind == "spectral":
        # each decaying field satisfies the projected equation at its own rate
        A, B, C = mb.projected_coefficients
        for lab in mb.labels[6:]:
            if lab.lam is not None:
                Q = lab.lam ** 2 * A + lab.lam * (B - B.T) - C
                scale = np.sqrt(np.outer(np.diag(C)[6:], np.diag(C)[6:])).max()
                assert np.linalg.svd(Q, compute_uv=False)[-1] < 1e-7 * scale


def test_thermal_load_vector_gives_the_free_beam():
    """With no section force the basis under its load vector takes the section's free strains,
    because it holds the uniform states."""
    an = SolidSectionAnalysis(WallMesh.from_thin_walled(loop(BOX), {1: lam((T300, 4e-3, 20))}))
    mb = solid_mode_basis(an, "beam", loads={"cold": COLD})
    n = mb.n
    # the uniform states: q' of the plane motions, the turns theta_y and theta_z, the warping
    keep = [0, 1, 2, 3, 4, 5, n + 4, n + 5] + [n + j for j in range(6, n)]
    x = np.linalg.lstsq(mb.stiffness[np.ix_(keep, keep)], mb.loads["cold"][keep], rcond=1e-12)[0]
    want = an.hygrothermal(COLD).free_strains[[0, 1, 2, 5]]
    assert np.abs(want[1:]).max() > 0.1 * abs(want[0])                    # the layup twists it
    assert x[[0, 4, 5, 3]] == pytest.approx(want, abs=1e-6 * np.abs(want).max())


@pytest.mark.parametrize("curvature", [None, RATES], ids=["straight", "curved and twisted"])
def test_the_thin_walled_contract_carries_a_mode_basis(curvature):
    assert SECTION_API_VERSION >= (3, 22)
    geo, laminates = SECTIONS["coupled box"]
    thin = ThinWalledSectionAnalysis(geo, laminates, initial_curvature=curvature)
    sa = SectionAnalysis.from_thin_walled(thin, 7, mode_basis="spectral", mode_basis_modes=4, hygrothermal={"cold": COLD})
    an = walls("coupled box", initial_curvature=curvature)
    engine = solid_mode_basis(an, "spectral", 4, loads={"cold": COLD})
    assert (sa.source, sa.section_id, sa.frame) == ("thin_walled", 7, B_FRAME)
    K = engine.mapped(_D6, B_FRAME).stiffness
    assert np.allclose(sa.mode_basis.stiffness, K, rtol=0, atol=1e-9 * np.abs(K).max())
    assert set(sa.mode_basis.loads) == set(sa.hygrothermal) == {"cold"}
    # the 6 x 6 is the basis' own, and that of thin plies' Kirchhoff walls
    plain = SectionAnalysis.from_thin_walled(thin)
    assert plain.mode_basis is None
    assert np.abs(sa.stiffness - plain.stiffness).max() < 5e-3 * np.abs(plain.stiffness).max()
    assert np.allclose(sa.mode_basis.mass[:6, :6], sa.mass_matrix(), atol=1e-9 * np.abs(sa.mode_basis.mass).max())
    assert (sa.initial_curvature is None) == (curvature is None)


def test_what_the_thin_walled_contract_refuses():
    geo, laminates = SECTIONS["aluminium box"]
    thin = ThinWalledSectionAnalysis(geo, laminates)
    with pytest.raises(ValueError, match="not both"):
        SectionAnalysis.from_thin_walled(thin, gbt_modes=2, mode_basis="beam")
    with pytest.raises(ValueError, match="needs a mode_basis"):
        SectionAnalysis.from_thin_walled(thin, mode_basis_modes=2)
    with pytest.raises(NotImplementedError, match="solid GBT is not available"):
        SectionAnalysis.from_thin_walled(thin, mode_basis="solid_gbt", mode_basis_modes=2)
    for options in ({"hoop": "restrained"}, {"junctions": "faces"}):
        with pytest.raises(NotImplementedError, match="deformable"):
            SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(geo, laminates, **options), mode_basis="beam")


def test_loads_end_zones_and_dynamics_are_still_refused_by_name():
    an = walls("aluminium box")
    refused = [lambda: SectionLoads(an), lambda: HygrothermalEndZone(an, COLD),
               lambda: SectionSpectrum(an, omega=100.0), lambda: SectionSpectrum(an, spin=(10.0, (1.0, 0.0, 0.0))),
               lambda: SectionSpectrum(an, prestress=np.zeros((len(an._points), 6)))]
    refused += [lambda kw=kw: solid_mode_basis(an, "beam", **kw)
                for kw in ({"geometric": True}, {"geometric_tensor": True}, {"brazier": True})]
    for call in refused:
        with pytest.raises(NotImplementedError, match="not available for shear-deformable walls"):
            call()
