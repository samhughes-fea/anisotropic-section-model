"""The translation amplitudes of a mode basis (R5 section 3.7, D6 SM-032): a translation strains only through
the frame's rates, so its rows are exactly zero on a straight section and those of ``rates x t`` on ``u'`` else."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from laminate_constitutive_model import DampingProperties, HygrothermalProperties, HygrothermalState
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh, solid_mode_basis
from anisotropic_section_model.solid.mode_basis_derivative import mode_basis_derivative
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

RATES = (0.2, 0.1, -0.07)
COLD = {"cold": HygrothermalState(delta_temperature=-100.0)}
SPIN = (0.0, 0.0, 1.0)


def _box(cls):
    card = dataclasses.replace(card_from_constants(E1=140e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.5e9, rho=1600.0),
                               hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6),
                               damping=DampingProperties.transversely_isotropic(0.002, 0.01, 0.012))
    lams = {1: WallLaminate([make_ply(card, 1e-3, a) for a in (0, 30)]), 2: WallLaminate([make_ply(card, 1e-3, a) for a in (90, 30)])}
    pts = {1: (-0.15, -0.06), 2: (0.15, -0.06), 3: (0.15, 0.06), 4: (-0.15, 0.06)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 2), MidlineWall(4, 4, 1, 2)]
    return cls.from_thin_walled(MidlineGeometry(pts, walls), lams, elements_along=2)


SOLID, WALLS = _box(SectionMesh), _box(WallMesh)
TAPER = {"taper_rates": np.column_stack([0.02 * SOLID.nodes[:, 0], 0.05 * SOLID.nodes[:, 1]])}
CURVED = {"initial_curvature": RATES}
CASES = {"straight": (SOLID, {}), "curved and twisted": (SOLID, CURVED), "tapered": (SOLID, TAPER),
         "tapered, curved and twisted": (SOLID, {**TAPER, **CURVED}), "walls": (WALLS, {}), "curved walls": (WALLS, CURVED)}


def _skew(k):
    return np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])


def _forms(b):
    """``name: (array, its axes over [q'; q])`` of a basis or its derivative."""
    out = {name: (getattr(b, name), (0, 1)) for name in ("stiffness", "damping", "stiffness_rate")}
    out["geometric"] = b.geometric, (1, 2)
    out["load_geometric"] = b.load_geometric.get("spin"), (0, 1)
    out.update({name: (getattr(b, name).get("cold"), (0,)) for name in ("loads", "load_rates")})
    out["geometric_tensor"] = getattr(b, "geometric_tensor", None), (0, 1, 2)
    if getattr(b, "brazier", None) is not None:
        out["brazier"] = b.brazier[0], (2,)
    return {name: v for name, v in out.items() if v[0] is not None}


def _check(b, rates, tol=1e-15):
    forms = _forms(b)
    for name, (A, axes) in forms.items():
        n = b.mass.shape[0]
        for axis in axes:
            X = np.moveaxis(A, axis, -1)
            t = X[..., n:n + 3]
            if not np.any(rates):
                assert not t.any(), name
            else:
                assert np.abs(t - X[..., :3] @ _skew(rates)).max() <= tol * np.abs(A).max(), name
                assert np.abs(t).max() > 1e-6 * np.abs(A).max(), name           # real terms: they must stay
    return forms


@pytest.mark.parametrize("case", CASES)
def test_translation_amplitudes_are_exact(case):
    mesh, kw = CASES[case]
    an = SolidSectionAnalysis(mesh, **kw)
    loads = {"spin": SectionLoad.centrifugal(mesh, 1.0, SPIN, **kw)}
    options = dict(geometric=True, prestress_loads=loads)
    b = solid_mode_basis(an, "beam", loads=COLD, geometric_tensor=True, brazier=True, **options)
    assert np.any(b.rates) == ("curved" in case)
    assert len(_check(b, b.rates)) == (9 if "tapered" in case else 7)
    if mesh is SOLID:
        _check(mode_basis_derivative(an, LayupParameter(1, 1, "angle"), "beam", loads=COLD, **options), b.rates)


@pytest.mark.parametrize("kind", ["solid_gbt", "spectral"])
def test_every_kind_and_the_frame_b(kind):
    for kw in ({}, CURVED):
        s = SectionAnalysis.from_solid(SolidSectionAnalysis(SOLID, **kw), mode_basis=kind, mode_basis_modes=2,
                                       mode_basis_geometric=True)
        assert s.mode_basis.frame == "B"
        _check(s.mode_basis, s.mode_basis.rates)


def test_a_long_beam_rests_on_nothing():
    """The tip of a 400 m cantilever under a unit side force, against the section's own flexibility. Round-off on
    the translations is an elastic foundation: it held this tip back by 97 % of its deflection."""
    an = SolidSectionAnalysis(SOLID)
    b = solid_mode_basis(an, "beam")
    n, ne, L = b.n, 200, 400.0
    h, eye = L / ne, np.eye(n)
    G = np.vstack([np.hstack([-eye / h, eye / h]), np.hstack([eye / 2, eye / 2])])
    Ke = h * G.T @ b.stiffness @ G
    K = sp.lil_matrix((n * (ne + 1), n * (ne + 1)))
    for e in range(ne):
        K[n * e:n * (e + 2), n * e:n * (e + 2)] += Ke
    free = np.arange(6, n * (ne + 1))                         # clamped, free to warp
    F = np.zeros(n * (ne + 1))
    F[n * ne + 2] = 1.0
    w = spla.spsolve(K.tocsc()[free][:, free], F[free])[n * ne + 2 - 6]
    S = np.linalg.inv(an.stiffness)
    y, z = 1, 4                                               # kappa_y and gamma_xz; M_y = -(L - x), V_z = 1
    assert w == pytest.approx(S[y, y] * L ** 3 / 3.0 - S[y, z] * L ** 2 + S[z, z] * L, rel=3e-4)       # and the ends' own effect
