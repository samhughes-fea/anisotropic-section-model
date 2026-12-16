"""Mode bases of a section on a curved or twisted beam (P6d).

The energy per unit length of ``U = Phi q`` keeps its form ``[q', q]^T K [q', q] / 2`` on a
curved or twisted section: the curved operators carry the frame's turning in ``B`` and the
metric in the weight, so ``q`` are amplitudes in the turning frame.

- The plane-section fields strain as the curved beam does (``beam_strain_map`` with ``k x u``
  and ``k x theta``), at every quadrature point to round-off.
- The ``"beam"`` basis holds the central (Saint-Venant) solutions exactly: they lie in its
  span, solve its projected equation and carry the section's flexibility as energy.
- The ``"spectral"`` basis keeps the curved section's decaying roots exactly.
- The section contract carries it in B with its rates (3.6).
"""

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import mode_basis as mb_mod
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.spectrum import SectionSpectrum

CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
RATES = [(0.0, 0.0, 0.5), (0.0, 0.8, 0.0), (0.3, -0.4, 0.5)]
IDS = ["twisted", "curved", "both"]


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)


def _beam_fields(an):
    """The ``"beam"`` basis' fields, rebuilt as ``solid_mode_basis`` builds them."""
    ops = mb_mod._Operators(an)
    G, P = ops.metric, ops.plane
    sol = an._solution
    W = mb_mod._project_out(np.hstack([sol["W0"], sol["W1"]]), P, G)
    return np.hstack([P, mb_mod._orthonormal_columns(W, G, mb_mod._norm_scale(W, G))]), G, P


@pytest.mark.parametrize("rates", RATES, ids=IDS)
def test_plane_section_fields_strain_as_the_curved_beam(block, rates):
    an = SolidSectionAnalysis(block, initial_curvature=rates)
    basis = solid_mode_basis(an, "beam")
    assert basis.rates == pytest.approx((-rates[2], -rates[1], -rates[0]))
    _, _, P = _beam_fields(an)
    rng = np.random.default_rng(0)
    qd, q = rng.standard_normal(6), rng.standard_normal(6)
    x = np.zeros(2 * basis.n)
    x[:6], x[basis.n:basis.n + 6] = qd, q
    psi = basis.beam_strain_map() @ x
    err = ref = 0.0
    for p in an._points:
        e = p.Nx @ (P[p.dofs] @ qd) + p.B @ (P[p.dofs] @ q)
        err = max(err, float(np.abs(e - p.Z @ psi).max()))
        ref = max(ref, float(np.abs(e).max()))
    assert err <= 1e-11 * ref


@pytest.mark.parametrize("rates", RATES, ids=IDS)
def test_beam_basis_holds_the_central_solutions(block, rates):
    """Central states ``g = [R, W] y`` with ``y' = A y`` are in the basis' span; their
    amplitudes ``c y`` solve the projected equation ``A_p c A^2 + (B - B^T) c A - C c = 0`` and
    carry ``F^T S F / 2`` as energy."""
    an = SolidSectionAnalysis(block, initial_curvature=rates)
    basis = solid_mode_basis(an, "beam")
    spec = SectionSpectrum(an, n_modes=2)
    A = spec.central_generator
    free = an._free_nodes
    rows = (3 * free[:, None] + np.arange(3)[None, :]).ravel()
    RW = an.T @ np.hstack([an._full_modes[rows], an._solution["W0_free"]])
    Fb, G, _ = _beam_fields(an)
    Gm = Fb.T @ (G @ Fb)
    c = np.linalg.solve(Gm, Fb.T @ (G @ RW))
    assert np.abs(Fb @ c - RW).max() <= 1e-12 * np.abs(RW).max()
    Ap, Bp, Cp = basis.projected_coefficients
    res = Ap @ c @ A @ A + (Bp - Bp.T) @ c @ A - Cp @ c
    assert np.abs(res).max() <= 1e-9 * np.abs(Cp @ c).max()
    X = np.vstack([c @ A, c])
    U = X.T @ basis.stiffness @ X
    Y = np.eye(12)[6:]
    S = Y.T @ an.flexibility @ Y
    assert np.abs(U - S).max() <= 1e-10 * np.abs(S).max()


@pytest.mark.parametrize("rates", RATES, ids=IDS)
def test_spectral_basis_keeps_the_curved_roots_exactly(block, rates):
    an = SolidSectionAnalysis(block, initial_curvature=rates)
    basis = solid_mode_basis(an, "spectral", 3)
    exact = SectionSpectrum(an, n_modes=3).all_eigenvalues
    Ap, Bp, Cp = basis.projected_coefficients
    lams = [lab.lam for lab in basis.labels if lab.lam is not None]
    assert lams
    for lam in lams:
        decaying = lam if lam.real < 0 else -lam        # a -lambda partner decays from the other end
        assert min(abs(decaying - e) for e in exact) <= 1e-8 * abs(lam)
        for root in (lam, -lam):
            s = np.linalg.svd(root ** 2 * Ap + root * (Bp - Bp.T) - Cp, compute_uv=False)
            assert s[-1] <= 1e-10 * s[0], root


def test_small_rates_give_the_straight_basis(block):
    straight = solid_mode_basis(SolidSectionAnalysis(block), "beam")
    nearly = solid_mode_basis(SolidSectionAnalysis(block, initial_curvature=(1e-8, -1e-8, 1e-8)), "beam")
    assert np.abs(nearly.stiffness - straight.stiffness).max() <= 1e-6 * np.abs(straight.stiffness).max()
    assert np.abs(nearly.mass - straight.mass).max() <= 1e-6 * np.abs(straight.mass).max()


def test_contract_carries_the_curved_basis_in_b(block):
    """Contract 3.6: the basis of a curved section, its rates in B (the ``initial_curvature``)
    turned with the rotation amplitudes; back in the engine frame it is the engine's basis."""
    curvature = (0.3, -0.4, 0.5)
    an = SolidSectionAnalysis(block, initial_curvature=curvature)
    sa = SectionAnalysis.from_solid(an, mode_basis="beam")
    assert sa.mode_basis.frame == "B"
    assert sa.mode_basis.rates == pytest.approx(curvature)
    engine = solid_mode_basis(an, "beam")
    from anisotropic_section_model.section_analysis import _convert

    back = _convert(sa, False).mode_basis
    assert back.frame == "engine"
    assert back.rates == pytest.approx(engine.rates)
    assert np.abs(back.stiffness - engine.stiffness).max() <= 1e-12 * np.abs(engine.stiffness).max()
    assert np.allclose(back.beam_strain_map(), engine.beam_strain_map())


def test_a_curved_and_tapered_section_has_a_basis_with_rates(block):
    """A tapered section's basis carries its rates along the beam
    (``test_mode_basis_tapered.py``), on a curved beam too."""
    rates = np.zeros((block.nodes.shape[0], 2))
    rates[:, 0] = 0.1 * block.nodes[:, 0]
    an = SolidSectionAnalysis(block, taper_rates=rates, initial_curvature=(0.0, -2.0, 0.5))
    mb = solid_mode_basis(an, "beam")
    assert mb.stiffness_rate is not None and mb.stiffness_rate.shape == mb.stiffness.shape
