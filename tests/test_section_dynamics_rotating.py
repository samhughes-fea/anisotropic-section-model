"""Section dynamics, part 3 (B1 of the parity plan, R17 section 3.8): the spectrum of a
spinning, prestressed section.

- a thin ring spinning about its own axis with its centrifugal hoop stress: the forward
  and backward whirl cut-ons split by Bryan's ``+-2 n Omega / (n^2 + 1)`` and follow the
  inextensional ring's rotating-frame frequencies;
- a rigid translation normal to the spin axis whirls at ``omega = Omega`` in the rotating
  frame;
- an axial tension stiffens the bending wave as ``EI k^4 + N k^2 = m omega^2``;
- the Coriolis term breaks the ``+-lambda`` pairing: the spectrum at ``-Omega`` is that at
  ``Omega`` with ``lambda -> -lambda``;
- curved, twisted and tapered sections: a tapered station's ``lam_rate`` with the spin
  matches the moved stations; a curved section's spectrum has round-off residuals;
- without spin or prestress nothing changes.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.section_dynamics import prestress_operators, prestress_stiffness
from anisotropic_section_model.solid.section_loads import SectionLoads
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.structured import Patch, structured_mesh

E_AL, NU, RHO = 70e9, 0.3, 2700.0
ALU = SolidMaterial.isotropic(E_AL, NU, RHO)
CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
R, H = 0.5, 0.02
X = (1.0, 0.0, 0.0)


def _annulus(r_in, r_out, mat, n_theta=64, n_r=2):
    patch = Patch(lambda u, v: ((r_in + v * (r_out - r_in)) * np.cos(-2 * np.pi * u),
                                (r_in + v * (r_out - r_in)) * np.sin(-2 * np.pi * u)), n_theta, n_r, lambda u, v: (1, 0.0))
    return structured_mesh([patch], {1: mat}, "Q8")


@pytest.fixture(scope="module")
def ring():
    an = SolidSectionAnalysis(_annulus(R - H / 2, R + H / 2, ALU))
    hoop = SectionLoads(an).response(SectionLoad.centrifugal(an.mesh, 1.0, X)).stresses    # per Omega^2
    return an, np.array([row[3] for row in hoop])


def _ring_theory(n, w0, om):
    """Rotating-frame cut-ons of an inextensional thin ring spinning at ``om`` with its
    hoop tension ``rho A Omega^2 R^2`` (Ritz on ``u_r = cos n theta``): backward, forward."""
    b = 2.0 * n * om / (n ** 2 + 1)
    root = np.sqrt(b ** 2 + w0 ** 2 + om ** 2 * ((n ** 2 - 1) ** 2 - (n ** 2 + 1)) / (n ** 2 + 1))
    return root - b, root + b


@pytest.mark.parametrize("om", [20.0, 100.0])
def test_spinning_ring_whirls_as_the_inextensional_ring(ring, om):
    an, hoop = ring
    static = SectionSpectrum(an).cut_on_frequencies(4)               # n = 2, 2, 3, 3
    w = SectionSpectrum(an, spin=(om, X), prestress=om ** 2 * hoop).cut_on_frequencies(8)
    w = w[w > 2.0 * om]                                               # the rigid whirl sits at Omega
    for j, n in enumerate((2, 3)):
        back, fwd = _ring_theory(n, static[2 * j], om)
        lo, hi = w[2 * j], w[2 * j + 1]
        # Bryan's split, exact to first order in Omega and independent of the prestress
        assert (hi - lo) / 2 == pytest.approx(2 * n * om / (n ** 2 + 1), rel=5e-3)
        assert lo == pytest.approx(back, rel=2e-3)
        assert hi == pytest.approx(fwd, rel=2e-3)


def test_rigid_translation_whirls_at_the_spin_rate(ring):
    an, hoop = ring
    om = 5.0
    w = SectionSpectrum(an, spin=(om, X), prestress=om ** 2 * hoop).cut_on_frequencies(4)
    # a Jordan pair, split by the square root of round-off
    assert w[0] == pytest.approx(om, rel=1e-2) and w[1] == pytest.approx(om, rel=1e-2)


@pytest.fixture(scope="module")
def rect():
    return SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 16, 8, ALU))


def _axial_stresses(an, N):
    sol = an._solution
    return np.array([p.C @ np.real(an._phi(p, sol["P0"], sol["W0"], sol["W1"]))[:, 0] for p in an._points]) * N


def test_axial_tension_stiffens_the_bending_wave(rect):
    N, om = 1e6, 2.0 * np.pi * 20.0
    spec = SectionSpectrum(rect, n_modes=8, omega=om, prestress=_axial_stresses(rect, N))
    waves = np.array([m.lam.imag for m in spec.modes if m.propagating])
    m, D = rect.mass_properties["m"], rect.classical_stiffness
    for i in (1, 2):
        k = np.sqrt((-N + np.sqrt(N ** 2 + 4 * D[i, i] * m * om ** 2)) / (2 * D[i, i]))
        assert np.min(np.abs(waves - k)) <= 1e-3 * k


def test_prestress_operator_is_the_basis_geometric_stiffness(rect):
    S = _axial_stresses(rect, 1.0)
    mb = solid_mode_basis(rect, "spectral", 4)
    P, n = mb.fields, mb.n
    op = prestress_operators(rect, S)
    K = np.block([[P.T @ op["xx"] @ P, P.T @ op["xs"] @ P], [P.T @ op["xs"].T @ P, P.T @ op["ss"] @ P]])
    ref = prestress_stiffness(rect, P, S)[0]
    assert np.abs(0.5 * (K + K.T) - ref).max() <= 1e-10 * np.abs(ref).max()


def test_coriolis_breaks_the_pairing(rect):
    om, spin = 2.0 * np.pi * 400.0, 300.0
    hoop = np.array([row[3] for row in SectionLoads(rect).response(SectionLoad.centrifugal(rect.mesh, 1.0, X)).stresses])
    pos = SectionSpectrum(rect, n_modes=6, omega=om, spin=(spin, X), prestress=spin ** 2 * hoop)
    neg = SectionSpectrum(rect, n_modes=6, omega=om, spin=(-spin, X), prestress=spin ** 2 * hoop)
    lp, ln = pos.all_eigenvalues, neg.all_eigenvalues
    for m in pos.modes:
        assert m.residual <= 1e-8
        assert np.min(np.abs(ln + m.lam)) <= 1e-6 * abs(m.lam)          # Q_Omega(lambda)^T = Q_-Omega(-lambda)
    # not paired with itself: some -lambda is not an eigenvalue at +Omega
    assert max(np.min(np.abs(lp + x)) / abs(x) for x in lp) > 1e-4


def test_without_spin_or_prestress_nothing_changes(rect):
    a = SectionSpectrum(rect, n_modes=4, omega=500.0).eigenvalues
    b = SectionSpectrum(rect, n_modes=4, omega=500.0, spin=(0.0, X)).eigenvalues
    np.testing.assert_allclose(b, a, rtol=1e-10)
    assert SectionSpectrum(rect, n_modes=2)._plain


# --------------------------------------------------------------------------- #
# Curved, twisted and tapered
# --------------------------------------------------------------------------- #
OM = 2.0 * np.pi * 300.0
SPIN = (50.0, (0.0, 0.0, 1.0))


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)


def _rates(mesh):
    return np.column_stack([0.05 * mesh.nodes[:, 0], -0.08 * mesh.nodes[:, 1]])


@pytest.mark.parametrize("curvature", [None, (0.3, -0.4, 0.5)], ids=["straight", "curved and twisted"])
def test_tapered_rate_with_spin_matches_the_moved_stations(block, curvature):
    V = _rates(block)
    spec = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=curvature, taper_rates=V), n_modes=4,
                           omega=OM, spin=SPIN)

    def station(x):
        moved = dataclasses.replace(block, nodes=block.nodes + x * V)
        return SectionSpectrum(SolidSectionAnalysis(moved, initial_curvature=curvature), n_modes=4, omega=OM,
                               spin=SPIN).eigenvalues

    h = 1e-3
    plus, minus = station(h), station(-h)
    for m in spec.modes:
        fd = (plus[np.argmin(abs(plus - m.lam))] - minus[np.argmin(abs(minus - m.lam))]) / (2 * h)
        assert abs(m.lam_rate - fd) <= 1e-4 * abs(fd) + 1e-6 * abs(m.lam), (m.lam, m.lam_rate, fd)


def test_curved_and_twisted_spinning_spectrum(block):
    an = SolidSectionAnalysis(block, initial_curvature=(0.3, -0.4, 0.5))
    spec = SectionSpectrum(an, n_modes=4, omega=OM, spin=SPIN)
    assert all(m.residual <= 1e-8 for m in spec.modes)
    assert SectionSpectrum(an, spin=SPIN).cut_on_frequencies(2).size == 2


def test_prestress_must_match_the_points(rect):
    with pytest.raises(ValueError, match="prestress"):
        SectionSpectrum(rect, prestress=np.zeros((3, 6)))
