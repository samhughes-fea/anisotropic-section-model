"""Section dynamics, part 2 (B1 of the parity plan, R17 section 5): the spectrum at a
frequency and the frequency limits of a mode basis.

- cut-on frequencies: the antiplane modes of a free rectangle, ``c_s pi sqrt((m/a)^2 +
  (n/b)^2)`` (exact for any isotropic section: the axial motion decouples at
  ``lambda = 0``); a thin ring's breathing, inextensional and antiplane modes;
- below the first cut-on the 12 central solutions become the beam's waves: extension and
  torsion travel at ``omega sqrt(m / EA)`` and ``omega sqrt(rho I_p / GJ)``, bending has a
  travelling and an evanescent pair at ``(omega^2 m / EI)^(1/4)``; past the first cut-on
  one more wave travels;
- the eigenvalues still pair as ``+-lambda`` and their vectors are biorthogonal;
- curved, twisted and tapered sections: small rates give the straight spectrum at the same
  frequency; a tapered station's ``lam_rate`` matches the moved stations' at the frequency;
- ``ModeBasis.cut_on`` and ``frequency_limit``: the basis' own cut-ons bound the section's
  from above in order (minimax); a beam basis is limited by the first cut-on, a richer
  basis reaches higher; the contract carries them (3.18).
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SECTION_API_VERSION, SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import CUT_ON_TOL, solid_mode_basis
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.structured import Patch, structured_mesh

E_AL, NU, RHO = 70e9, 0.3, 2700.0
ALU = SolidMaterial.isotropic(E_AL, NU, RHO)
G_AL = E_AL / (2.0 * (1.0 + NU))
C_S = np.sqrt(G_AL / RHO)
CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
A, B = 0.1, 0.05


@pytest.fixture(scope="module")
def rect():
    return SolidSectionAnalysis(SectionMesh.rectangle(A, B, 16, 8, ALU))


def _annulus(r_in, r_out, mat, n_theta=64, n_r=2):
    patch = Patch(lambda u, v: ((r_in + v * (r_out - r_in)) * np.cos(-2 * np.pi * u),
                                (r_in + v * (r_out - r_in)) * np.sin(-2 * np.pi * u)), n_theta, n_r, lambda u, v: (1, 0.0))
    return structured_mesh([patch], {1: mat}, "Q8")


def test_contract_version():
    assert SECTION_API_VERSION >= (3, 18)


# --------------------------------------------------------------------------- #
# Cut-on frequencies
# --------------------------------------------------------------------------- #
def test_rectangle_antiplane_cut_on_frequencies_are_exact(rect):
    w = SectionSpectrum(rect).cut_on_frequencies(10)
    assert np.all(np.diff(w) >= 0.0)
    antiplane = sorted(C_S * np.pi * np.hypot(m / A, n / B) for m in range(3) for n in range(3) if m + n)[:3]
    for wa in antiplane:
        assert np.min(np.abs(w - wa)) <= 1e-4 * wa, (wa, w)
    assert w[0] == pytest.approx(antiplane[0], rel=1e-5)      # the lowest is the first antiplane mode


def test_thin_ring_cut_on_frequencies_match_ring_theory():
    R, h = 0.5, 0.02
    an = SolidSectionAnalysis(_annulus(R - h / 2, R + h / 2, ALU))
    w = SectionSpectrum(an).cut_on_frequencies(40)
    Eps = E_AL / (1.0 - NU ** 2)               # plane strain: the section does not stretch along x
    I = h ** 3 / 12.0
    ring = {f"in-plane n={n}": np.sqrt(Eps * I / (RHO * h * R ** 4) * n ** 2 * (n ** 2 - 1) ** 2 / (n ** 2 + 1))
            for n in (2, 3, 4)}
    ring["breathing"] = np.sqrt(Eps / (RHO * R ** 2))
    ring.update({f"antiplane n={n}": C_S * n / R for n in (1, 2, 3)})
    for name, wr in ring.items():                   # thin-ring theory: O((h / R)^2) and the mesh
        assert np.min(np.abs(w - wr)) <= 5e-3 * wr, (name, wr, w)


def test_a_section_without_mass_has_no_cut_on():
    an = SolidSectionAnalysis(SectionMesh.rectangle(A, B, 4, 2, SolidMaterial.isotropic(E_AL, NU)))
    with pytest.raises(ValueError, match="no mass"):
        SectionSpectrum(an).cut_on_frequencies()
    mb = solid_mode_basis(an, "beam")
    assert mb.cut_on is None and mb.frequency_limit is None


# --------------------------------------------------------------------------- #
# The spectrum at a frequency
# --------------------------------------------------------------------------- #
def test_low_frequency_waves_are_the_beams(rect):
    om = 2.0 * np.pi * 20.0
    spec = SectionSpectrum(rect, n_modes=6, omega=om)
    waves = [m.lam.imag for m in spec.modes if m.propagating]
    assert len(waves) == 4
    m = rect.mass_properties["m"]
    D = rect.classical_stiffness                      # [eps, kappa_y, kappa_z, phi]
    ext = om * np.sqrt(m / D[0, 0])
    tor = om * np.sqrt(rect.mass_properties["I_p"] / D[3, 3])     # I_p = int rho r^2 dA
    bend = [(om ** 2 * m / D[i, i]) ** 0.25 for i in (1, 2)]
    for k in [ext, tor, *bend]:
        assert np.min(np.abs(np.array(waves) - k)) <= 3e-3 * k, (k, waves)
    # the bending pair's evanescent half: lambda = -kappa, real
    decaying = np.array([md.lam for md in spec.modes if not md.propagating])
    for k in bend:
        assert np.min(np.abs(decaying + k)) <= 3e-3 * k
    assert all(md.decay_length == np.inf for md in spec.modes if md.propagating)


def test_a_wave_cuts_on_past_the_first_cut_on_frequency(rect):
    wc = SectionSpectrum(rect).cut_on_frequencies(1)[0]
    below = SectionSpectrum(rect, n_modes=6, omega=0.95 * wc)
    above = SectionSpectrum(rect, n_modes=6, omega=1.05 * wc)
    assert sum(m.propagating for m in below.modes) == 4
    assert sum(m.propagating for m in above.modes) == 5


def test_eigenvalues_pair_at_a_frequency(rect):
    spec = SectionSpectrum(rect, n_modes=6, omega=2.0 * np.pi * 2000.0)
    lam = spec.all_eigenvalues
    for m in spec.modes:                            # the Arnoldi run's outermost may miss a partner
        for x in (m.lam, np.conj(m.lam)):
            assert np.min(np.abs(lam + x)) <= 1e-6 * abs(x)
    H = spec.biorthogonality()
    off = H - np.diag(np.diag(H))
    assert np.abs(off).max() <= 1e-6
    for m in spec.modes:
        assert m.residual <= 1e-8


def test_small_frequency_keeps_the_static_decaying_modes(rect):
    static = SectionSpectrum(rect, n_modes=3).eigenvalues
    slow = SectionSpectrum(rect, n_modes=8, omega=1.0).modes
    lam = np.array([m.lam for m in slow if not m.propagating])
    for x in static[:2]:                            # a conjugate partner may fall past n_modes
        assert min(np.abs(lam - x).min(), np.abs(lam - np.conj(x)).min()) <= 1e-6 * abs(x)


def test_omega_must_be_a_frequency(rect):
    for bad in (-1.0, np.inf, np.nan):
        with pytest.raises(ValueError, match="omega"):
            SectionSpectrum(rect, omega=bad)


# --------------------------------------------------------------------------- #
# Curved, twisted and tapered
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)


OM = 2.0 * np.pi * 300.0


def test_small_rates_give_the_straight_spectrum_at_a_frequency(block):
    straight = SectionSpectrum(SolidSectionAnalysis(block), n_modes=4, omega=OM).eigenvalues
    curved = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=(1e-7, -2e-7, 1.5e-7)),
                             n_modes=4, omega=OM).eigenvalues
    assert np.abs(curved - straight).max() <= 1e-5 * np.abs(straight).max()


def test_curved_and_twisted_spectrum_at_a_frequency(block):
    spec = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=(0.3, -0.4, 0.5)), n_modes=4, omega=OM)
    lam = spec.all_eigenvalues
    for m in spec.modes:
        assert np.min(np.abs(lam + m.lam)) <= 1e-6 * abs(m.lam)
    assert sum(m.propagating for m in spec.modes) >= 2
    assert all(m.residual <= 1e-8 for m in spec.modes)


def _rates(mesh):
    return np.column_stack([0.05 * mesh.nodes[:, 0], -0.08 * mesh.nodes[:, 1]])


def _station(mesh, V, x, curvature):
    moved = dataclasses.replace(mesh, nodes=mesh.nodes + x * V)
    return SectionSpectrum(SolidSectionAnalysis(moved, initial_curvature=curvature), n_modes=4, omega=OM).eigenvalues


@pytest.mark.parametrize("curvature", [None, (0.3, -0.4, 0.5)], ids=["straight", "curved and twisted"])
def test_tapered_rate_at_a_frequency_matches_the_moved_stations(block, curvature):
    V = _rates(block)
    spec = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=curvature, taper_rates=V), n_modes=4,
                           omega=OM)
    h = 1e-3
    plus, minus = _station(block, V, h, curvature), _station(block, V, -h, curvature)
    for m in spec.modes:
        fd = (plus[np.argmin(abs(plus - m.lam))] - minus[np.argmin(abs(minus - m.lam))]) / (2 * h)
        assert abs(m.lam_rate - fd) <= 1e-5 * abs(fd) + 1e-9 * abs(m.lam), (m.lam, m.lam_rate, fd)
    station = _station(block, V, 0.0, curvature)
    assert np.abs(spec.eigenvalues - station).max() <= 1e-10 * np.abs(station).max()


# --------------------------------------------------------------------------- #
# Frequency limits of a mode basis
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def tube():
    return SolidSectionAnalysis(_annulus(0.09, 0.1, CARBON, n_theta=48, n_r=1))


def test_basis_cut_ons_bound_the_sections(tube):
    for kind, n in [("beam", 0), ("solid_gbt", 4), ("spectral", 12)]:
        mb = solid_mode_basis(tube, kind, n)
        own = mb.basis_cut_on()
        exact = mb.cut_on
        assert exact.size >= own.size + 1 or exact.size >= 1
        k = min(own.size, exact.size)
        assert np.all(own[:k] >= exact[:k] * (1.0 - 1e-8)), (kind, own[:k], exact[:k])
        # the limit is the first exact cut-on the basis misses
        j = int(np.flatnonzero(np.isclose(exact, mb.frequency_limit))[0])
        assert np.all(own[:j] <= (1.0 + CUT_ON_TOL) * exact[:j])
        assert j >= own.size or own[j] > (1.0 + CUT_ON_TOL) * exact[j]


def test_a_richer_basis_reaches_higher(tube):
    beam = solid_mode_basis(tube, "beam")
    rich = solid_mode_basis(tube, "spectral", 16)
    assert beam.frequency_limit == pytest.approx(beam.cut_on[0])
    assert rich.frequency_limit > beam.frequency_limit


def test_limits_survive_the_contract(tube):
    sa = SectionAnalysis.from_solid(tube, mode_basis="beam")
    mb = sa.mode_basis
    own = solid_mode_basis(tube, "beam")
    assert mb.frame == "B"
    # two Lanczos runs agree to round-off of the eigensolver, not bit for bit
    assert mb.frequency_limit == pytest.approx(own.frequency_limit, rel=1e-9)
    np.testing.assert_allclose(mb.cut_on, own.cut_on, rtol=1e-9)
    np.testing.assert_allclose(mb.basis_cut_on(), own.basis_cut_on(), rtol=1e-9)


@pytest.mark.parametrize("geometry", ["curved", "tapered"])
def test_limits_on_curved_and_tapered_sections(block, geometry):
    kw = {"initial_curvature": (0.3, -0.4, 0.5)} if geometry == "curved" else {"taper_rates": _rates(block)}
    an = SolidSectionAnalysis(block, **kw)
    mb = solid_mode_basis(an, "spectral", 6)
    assert mb.frequency_limit is not None and mb.frequency_limit > 0.0
    exact = SectionSpectrum(an).cut_on_frequencies(3)
    np.testing.assert_allclose(mb.cut_on[:3], exact, rtol=1e-8)


def test_refinement_stops_at_an_exactly_singular_pencil(rect, monkeypatch):
    """SM-021: when Newton's step lands on an eigenvalue so exactly that ``Q(lambda)`` cannot
    be factored, the eigenvalue is already exact; the spectrum keeps it instead of raising."""
    import sys
    import types

    import scipy.sparse.linalg as spla

    from anisotropic_section_model.solid import spectrum as module

    def splu(A, *args, **kwargs):
        if sys._getframe(1).f_code.co_name == "_refine":
            raise RuntimeError("Factor is exactly singular")
        return spla.splu(A, *args, **kwargs)

    monkeypatch.setattr(module, "spla", types.SimpleNamespace(**{**vars(spla), "splu": splu}))
    spec = SectionSpectrum(rect, n_modes=6, omega=50.0)
    assert len(spec.modes) > 0
    assert all(np.isfinite(m.lam) for m in spec.modes)
