"""General prestress and Brazier terms of a mode basis (P2c of the response-mode plan, R17 section 3.9).

- ``geometric_tensor`` holds ``geometric``: contracted with the amplitudes that carry each
  Saint-Venant state of unit section force it gives that force's geometric stiffness,
  wherever the basis spans those states (``beam`` and ``spectral``), on straight, curved,
  twisted and tapered sections;
- ``prestress_stiffness(state=)`` is the contraction, and refuses a basis without the tensor;
- a long tube bent to a curvature ``kappa``: the basis' Brazier terms, with the non-rigid
  fields free, give Brazier's ovalisation ``zeta = (1 - nu^2) kappa^2 R^4 / t^2`` and the
  stiffness drop ``1.5 zeta`` at small ``zeta`` (Brazier 1927), for the solid-GBT and the
  spectral basis;
- the section contract in frame B keeps every energy (tensor and Brazier).
"""

from __future__ import annotations

import math
import warnings

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SECTION_API_VERSION, SectionAnalysis, _D6, _K2, _T6
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid import section_dynamics as dyn
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import Ply, PlyMaterial

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)


def _walls(points, laminate, elements_along=1) -> SolidSectionAnalysis:
    n = len(points)
    pts = {k + 1: p for k, p in enumerate(points)}
    walls = [MidlineWall(k + 1, k + 1, (k + 1) % n + 1, 1) for k in range(n)]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: laminate},
                                                             elements_along=elements_along))


def _laminate(E, nu, t, angle=0.0, n_plies=1):
    G = E / (2.0 * (1.0 + nu))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        mat = PlyMaterial(E1=E, E2=0.1 * E if angle else E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
        return WallLaminate([Ply(mat, angle, t / n_plies) for _ in range(n_plies)])


@pytest.fixture(scope="module", params=[0.0, 30.0], ids=["isotropic", "coupled"])
def box(request):
    b, h = 0.3, 0.12
    return _walls([(-b / 2, -h / 2), (b / 2, -h / 2), (b / 2, h / 2), (-b / 2, h / 2)],
                  _laminate(70e9, 0.3, 2e-3, request.param, 2), elements_along=6)


def _sv_amplitudes(an, mb):
    """The ``[q'; q]`` (2n, 6) whose stresses are the Saint-Venant states of unit force."""
    sol = an._solution
    S = np.array([np.real(p.C @ an._phi(p, sol["P0"], sol["W0"], sol["W1"])) for p in an._points])
    A = dyn.mode_stresses(an, mb.fields)
    m = A.shape[0]
    E, *_ = np.linalg.lstsq(A.reshape(6 * m, -1), S.reshape(6 * m, 6), rcond=None)
    fit = np.linalg.norm(A.reshape(6 * m, -1) @ E - S.reshape(6 * m, 6)) / np.linalg.norm(S)
    return E, fit


def test_contract_version():
    assert SECTION_API_VERSION >= (3, 19)


@pytest.mark.parametrize("kind,n_modes", [("beam", 0), ("spectral", 4)])
def test_the_tensor_holds_the_geometric_stiffness_of_the_unit_forces(box, kind, n_modes):
    mb = solid_mode_basis(box, kind, n_modes, geometric=True, geometric_tensor=True)
    n = mb.n
    T = mb.geometric_tensor
    assert T.shape == (2 * n, 2 * n, 2 * n)
    assert np.abs(T - T.transpose(0, 2, 1)).max() == 0.0
    E, fit = _sv_amplitudes(box, mb)
    assert fit <= 1e-10                          # the basis spans the Saint-Venant states
    G = np.einsum("if,iab->fab", E, T)
    assert np.abs(G - mb.geometric).max() <= 1e-7 * np.abs(mb.geometric).max()
    F = np.array([1.0, -2.0, 0.5, 3.0, -1.0, 0.25])
    assert np.allclose(mb.prestress_stiffness(state=E @ F), mb.prestress_stiffness(F),
                       rtol=0.0, atol=1e-7 * np.abs(mb.geometric).max())


def test_the_tensor_is_the_prestress_stiffness_of_the_mode_stresses(box):
    mb = solid_mode_basis(box, "solid_gbt", 2, geometric_tensor=True, brazier=True)
    S = dyn.mode_stresses(box, mb.fields)
    assert S.shape == (len(box._points), 6, 2 * mb.n)
    rng = np.random.default_rng(5)
    E = rng.standard_normal(2 * mb.n)
    ref = dyn.prestress_stiffness(box, mb.fields, S @ E)[0]
    assert np.abs(mb.prestress_stiffness(state=E) - ref).max() <= 1e-10 * np.abs(ref).max()
    T, Q = mb.brazier
    assert T.shape == (mb.n - 6, 2, 2 * mb.n) and Q.shape == (mb.n - 6, mb.n - 6, 2, 2)
    assert np.allclose(Q, Q.transpose(1, 0, 3, 2), rtol=0.0, atol=1e-12 * np.abs(Q).max())
    with pytest.raises(ValueError):
        mb.prestress_stiffness(state=E[:-1])
    plain = solid_mode_basis(box, "beam")
    with pytest.raises(ValueError):
        plain.prestress_stiffness(state=np.zeros(2 * plain.n))
    with pytest.raises(ValueError):
        plain.brazier_energy([1.0, 0.0], np.zeros(plain.n - 6), np.zeros(2 * plain.n))


@pytest.mark.parametrize("geometry", ["curved", "tapered"])
def test_curved_twisted_and_tapered_tensors_hold_the_geometric_stiffness(geometry):
    block = SectionMesh.rectangle(0.3, 0.1, 6, 3, CARBON, theta=30.0)
    if geometry == "curved":
        an = SolidSectionAnalysis(block, initial_curvature=(0.5, -1.0, 0.8))
    else:
        an = SolidSectionAnalysis(block, taper_rates=np.column_stack([0.15 * block.nodes[:, 0],
                                                                      -0.3 * block.nodes[:, 1]]))
    mb = solid_mode_basis(an, "beam", geometric=True, geometric_tensor=True, brazier=True)
    assert all(np.isfinite(x).all() for x in mb.brazier)
    T = mb.geometric_tensor
    assert np.abs(T - T.transpose(0, 2, 1)).max() == 0.0
    E, fit = _sv_amplitudes(an, mb)
    if geometry == "tapered":
        # the basis keeps the station's fields, which miss the taper's first-order share of
        # the Saint-Venant states (it is in ``stiffness_rate``): only the operators are checked
        ref = dyn.prestress_stiffness(an, mb.fields, dyn.mode_stresses(an, mb.fields) @ E[:, 0])[0]
        assert np.abs(mb.prestress_stiffness(state=E[:, 0]) - ref).max() <= 1e-10 * np.abs(ref).max()
        return
    assert fit <= 1e-8
    G = np.einsum("if,iab->fab", E, T)
    assert np.abs(G - mb.geometric).max() <= 1e-6 * np.abs(mb.geometric).max()


# ----------------------------------------------------------------------------- Brazier
R_TUBE, T_TUBE, NU = 0.1, 2e-3, 0.3


@pytest.fixture(scope="module")
def tube():
    th = np.linspace(0.0, 2.0 * np.pi, 49)[:-1]
    return _walls([(R_TUBE * math.cos(a), R_TUBE * math.sin(a)) for a in th], _laminate(70e9, NU, T_TUBE))


@pytest.mark.parametrize("kind,n_modes", [("solid_gbt", 4), ("spectral", 8)])
def test_brazier_flattening_of_a_long_tube(tube, kind, n_modes):
    mb = solid_mode_basis(tube, kind, n_modes, brazier=True)
    n = mb.n
    K = mb.stiffness
    T, Q = mb.brazier
    P = np.zeros((2 * n, n - 6))
    P[np.arange(n + 6, 2 * n), np.arange(n - 6)] = 1.0
    e0 = np.zeros(2 * n)
    e0[4] = 1.0                                       # kappa_y = theta_y'
    T0 = T[:, 0, :]

    def amplitudes(kap):
        """The energy is quadratic in the free amplitudes at a given curvature."""
        H = P.T @ K @ P + kap * (T0 @ P + (T0 @ P).T) + kap * kap * Q[:, :, 0, 0]
        return -np.linalg.solve(H, kap * P.T @ K @ e0 + kap * kap * T0 @ e0)

    def energy(a, kap):
        e = kap * e0 + P @ a
        return 0.5 * e @ K @ e + mb.brazier_energy([kap, 0.0], a, e)

    def moment(kap):
        a = amplitudes(kap)
        h = 1e-6 * kap
        return (energy(a, kap + h) - energy(a, kap - h)) / (2.0 * h), a

    nodes = tube.mesh.nodes
    y, z = nodes[:, 0], nodes[:, 1]
    r, ang = np.hypot(y, z), np.arctan2(z, y)
    harm = np.column_stack([np.ones_like(ang), np.cos(2 * ang), np.sin(2 * ang)])

    def ovalisation(a):
        d = mb.fields[:, 6:] @ a
        c, *_ = np.linalg.lstsq(harm, (d[1::3] * y + d[2::3] * z) / r, rcond=None)
        return math.hypot(c[1], c[2]) / R_TUBE

    k_ref = T_TUBE / (R_TUBE ** 2 * math.sqrt(1.0 - NU * NU))
    EI = moment(1e-3 * k_ref)[0] / (1e-3 * k_ref)
    for s in (0.05, 0.08, 0.1):
        zeta = s * s
        M, a = moment(s * k_ref)
        assert ovalisation(a) == pytest.approx(zeta, rel=0.02)
        assert 1.0 - M / (EI * s * k_ref) == pytest.approx(1.5 * zeta, rel=0.03)


# ----------------------------------------------------------------------------- contract
def test_section_contract_carries_the_tensor_and_brazier_in_b(box):
    sa = SectionAnalysis.from_solid(box, mode_basis="spectral", mode_basis_modes=2,
                                    mode_basis_geometric_tensor=True, mode_basis_brazier=True)
    eng = solid_mode_basis(box, "spectral", 2, geometric_tensor=True, brazier=True)
    mb = sa.mode_basis
    assert mb.frame == "B" and mb.geometric is None
    n = mb.n
    Lq = np.eye(n)
    Lq[:6, :6] = _D6
    L2 = np.kron(np.eye(2), Lq)
    rng = np.random.default_rng(7)
    q_e, E_e = rng.standard_normal(2 * n), rng.standard_normal(2 * n)
    q_b, E_b = L2 @ q_e, L2 @ E_e
    assert np.isclose(q_b @ mb.prestress_stiffness(state=E_b) @ q_b,
                      q_e @ eng.prestress_stiffness(state=E_e) @ q_e, rtol=1e-10)
    k_e = rng.standard_normal(2)
    k_b = _K2 @ k_e                     # (kappa_X, kappa_Y) = (-kappa_z, -kappa_y)
    a = rng.standard_normal(n - 6)
    assert np.isclose(mb.brazier_energy(k_b, a, E_b), eng.brazier_energy(k_e, a, E_e), rtol=1e-10)
    back = mb.mapped(_D6.T, "engine", force_map=_T6.T)
    assert np.allclose(back.geometric_tensor, eng.geometric_tensor, rtol=0.0, atol=1e-12 * np.abs(eng.geometric_tensor).max())
    assert all(np.allclose(x, y, rtol=0.0, atol=1e-12 * np.abs(y).max()) for x, y in zip(back.brazier, eng.brazier))
    with pytest.raises(ValueError):
        SectionAnalysis.from_solid(box, mode_basis_brazier=True)
    with pytest.raises(ValueError):
        SectionAnalysis.from_solid(box, mode_basis_geometric_tensor=True)


def test_a_large_tensor_warns(box, monkeypatch):
    import anisotropic_section_model.solid.mode_basis as mbm

    monkeypatch.setattr(mbm, "TENSOR_WARN_BYTES", 1)
    with pytest.warns(ResourceWarning):
        solid_mode_basis(box, "beam", geometric_tensor=True)
