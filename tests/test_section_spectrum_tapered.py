"""The spectrum of a tapered section (P6e).

A tapered section has no ``e^{lambda x}`` solutions. To leading order in the taper (WKB) a
restrained mode follows the frozen station's ``lambda(x)``: ``SectionSpectrum`` of a tapered
analysis gives the station's spectrum and each eigenvalue's rate ``d lambda / dx`` from the
operators' rates at fixed material point.

- The rate matches a central difference of the spectra of the moved stations, straight and
  curved and twisted, to the difference's truncation.
- A uniformly scaled section (a cone of similar sections) has ``lambda`` inversely
  proportional to its size, so ``d lambda / dx = -lambda s'`` exactly.
- A prismatic section has rate zero; taper rates tending to zero give the station.
"""

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.spectrum import SectionSpectrum

CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
N_MODES = 4


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)


def _rates(mesh):
    """A taper that narrows the width and deepens the section at different rates."""
    return np.column_stack([0.05 * mesh.nodes[:, 0], -0.08 * mesh.nodes[:, 1]])


def _station(mesh, V, x, curvature):
    moved = dataclasses.replace(mesh, nodes=mesh.nodes + x * V)
    return SectionSpectrum(SolidSectionAnalysis(moved, initial_curvature=curvature), n_modes=N_MODES).eigenvalues


@pytest.mark.parametrize("curvature", [None, (0.3, -0.4, 0.5)], ids=["straight", "curved and twisted"])
def test_rate_matches_the_moved_stations(block, curvature):
    V = _rates(block)
    spec = SectionSpectrum(SolidSectionAnalysis(block, initial_curvature=curvature, taper_rates=V), n_modes=N_MODES)
    assert spec.tapered is not None and spec.analysis.taper_rates is None
    h = 1e-3
    plus, minus = _station(block, V, h, curvature), _station(block, V, -h, curvature)
    for m in spec.modes:
        fd = (plus[np.argmin(abs(plus - m.lam))] - minus[np.argmin(abs(minus - m.lam))]) / (2 * h)
        assert abs(m.lam_rate - fd) <= 1e-5 * abs(fd), (m.lam, m.lam_rate, fd)
    # the frozen station is the prismatic section of the same mesh
    station = _station(block, V, 0.0, curvature)
    assert np.abs(spec.eigenvalues - station).max() <= 1e-10 * np.abs(station).max()


def test_similar_sections_scale_lambda_exactly(block):
    """Sections scaled by ``s(x) = 1 + s' x`` about the origin: ``lambda`` scales as ``1/s``."""
    s_rate = -0.2
    V = s_rate * block.nodes
    spec = SectionSpectrum(SolidSectionAnalysis(block, taper_rates=V), n_modes=N_MODES)
    for m in spec.modes:
        assert abs(m.lam_rate + m.lam * s_rate) <= 1e-8 * abs(m.lam * s_rate)


def test_prismatic_sections_have_no_rate(block):
    spec = SectionSpectrum(SolidSectionAnalysis(block), n_modes=2)
    assert spec.tapered is None
    assert all(m.lam_rate == 0 for m in spec.modes)


# --------------------------------------------------------------------------- #
# First order (R13 section 6d): against the tapered body solved along the span
# --------------------------------------------------------------------------- #
def _kantorovich(mesh, V, phi0, length, n_el):
    """The tapered prism ``r = xi + x V`` solved along ``x`` on the station meshes moved to
    each node (linear in ``x``, two Gauss points), ``g(0) = phi0`` and ``g(length) = 0``:
    a 3D model of the body, with no WKB in it."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    xs = np.linspace(0.0, length, n_el + 1)
    ops = []
    for x in xs:
        m = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V), taper_rates=V)._matrices
        ops.append((m["E"], m["Cx"], m["Mx"]))
    n = ops[0][0].shape[0]
    grid = [[None] * (n_el + 1) for _ in range(n_el + 1)]
    g = 0.5 / np.sqrt(3.0)
    for e in range(n_el):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - g, 0.5 + g):
            E, C, M = ((1 - s) * a + s * b for a, b in zip(ops[e], ops[e + 1]))
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                for b in range(2):
                    k = 0.5 * h * (N[a] * N[b] * E + N[a] * dN[b] * C + dN[a] * N[b] * C.T + dN[a] * dN[b] * M)
                    i, j = e + a, e + b
                    grid[i][j] = k if grid[i][j] is None else grid[i][j] + k
    K = sp.bmat(grid, format="csr")
    fixed = np.r_[np.arange(n), np.arange(n_el * n, (n_el + 1) * n)]
    free = np.setdiff1d(np.arange((n_el + 1) * n), fixed)
    u = np.zeros((n_el + 1) * n, complex)
    u[:n] = phi0
    u[free] = spla.spsolve(K[free][:, free].tocsc().astype(complex), -(K[free][:, fixed] @ u[fixed]))
    return xs, u.reshape(n_el + 1, n)


def _amplitude(mesh, V, x, lam_guess, xs, U):
    """The amplitude of the mode nearest ``lam_guess`` in the solved body at ``x``, by the
    station's biorthogonality (left state ``(G psi + lambda M psi, psi)``), and the mode."""
    from anisotropic_section_model.solid.mode_basis import _eigenvector

    spec = SectionSpectrum(SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V),
                                                taper_rates=V), n_modes=2)
    mode = min(spec.modes, key=lambda m: abs(m.lam - lam_guess))
    lam = mode.lam
    E, G, M = spec._ops
    G0, M0 = G * spec.length, M * spec.length ** 2
    A = spec.analysis.T.T @ spec.analysis._mass_matrix @ spec.analysis.T
    phi = _eigenvector(spec, lam)
    phi = phi / np.sqrt(phi @ (A @ phi))
    psi = _eigenvector(spec, -lam)
    k = int(np.argmin(abs(xs - x)))
    gp = (U[k + 1] - U[k - 1]) / (xs[k + 1] - xs[k - 1])
    wl = G0 @ psi + lam * (M0 @ psi)
    return (wl @ U[k] + psi @ (M0 @ gp)) / (wl @ phi + lam * (psi @ (M0 @ phi))), mode


@pytest.mark.slow
@pytest.mark.parametrize("scale", [0.5, 0.25])
def test_first_order_matches_the_tapered_body(scale):
    """The local decay rate ``d ln a / dx`` of the slowest mode in the body solved along the
    span against ``lambda`` (leading order) and ``local_rate`` (first order): the first order
    removes most of the error, and what is left falls as the square of the taper."""
    from anisotropic_section_model.solid.mode_basis import _eigenvector

    mesh = SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)
    V = scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])
    spec0 = SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=V), n_modes=2)
    lam0 = spec0.modes[0].lam
    xs, U = _kantorovich(mesh, V, _eigenvector(spec0, lam0), 0.8, 240)
    x, dx = 0.08, 0.02
    (cm, _), (c0, mode), (cp, _) = (_amplitude(mesh, V, x + s, lam0, xs, U) for s in (-dx, 0.0, dx))
    measured = (np.log(cp) - np.log(cm)) / (2 * dx)
    leading = abs(measured - mode.lam)
    first = abs(measured - mode.local_rate)
    assert first < 0.03 * leading
    # what is left is of second order: 0.0035 at scale 0.5, 0.0006 at 0.25
    assert first < 0.016 * scale ** 2


# --------------------------------------------------------------------------- #
# Repeated eigenvalues (SM-012): the orthotropic square has real double roots
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def square():
    return SectionMesh.rectangle(0.1, 0.1, 4, 4, CARBON)


def _pairs(modes):
    lams = np.array([m.lam for m in modes])
    return [(i, j) for i in range(lams.size) for j in range(i + 1, lams.size)
            if abs(lams[i] - lams[j]) <= 1e-6 * abs(lams[i])]


def test_a_repeated_eigenvalue_of_similar_sections_has_the_simple_modes_terms(square):
    """Sections scaled about the origin are similar, so every mode has the same transport and
    ``lambda' = -lambda s'``; the double roots too (before the fix the two modes of a double
    root had two different transports, 0.015 and 0.030 against 0.025)."""
    import warnings

    s_rate = 0.05
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        spec = SectionSpectrum(SolidSectionAnalysis(square, taper_rates=s_rate * square.nodes), n_modes=8)
        spec.modes
    assert len(_pairs(spec.modes)) == 2
    t0 = spec.modes[0].transport
    for m in spec.modes:
        assert abs(m.lam_rate + m.lam * s_rate) <= 1e-8 * abs(m.lam * s_rate)
        assert abs(m.transport - t0) <= 1e-6 * abs(t0), (m.lam, m.transport, t0)
        assert np.isfinite(m.lam_shift)


def test_a_repeated_eigenvalue_split_by_the_taper(square):
    """A taper that narrows the width and deepens the section splits each double root: the
    two branches' rates match the moved station's eigenvalues; their transport is not first
    order at a crossing, so it is NaN with a warning, not a number."""
    V = _rates(square)
    spec = SectionSpectrum(SolidSectionAnalysis(square, taper_rates=V), n_modes=8)
    with pytest.warns(RuntimeWarning, match="SM-012"):
        spec.modes
    pairs = _pairs(spec.modes)
    assert len(pairs) == 2
    h = 1e-5
    station = SectionSpectrum(SolidSectionAnalysis(square), n_modes=8).eigenvalues
    moved = SectionSpectrum(SolidSectionAnalysis(dataclasses.replace(square, nodes=square.nodes + h * V)),
                            n_modes=8).eigenvalues
    for i, j in pairs:
        lam = spec.modes[i].lam
        ref = np.sort(moved[np.argsort(np.abs(moved - lam))[:2]].real - station[np.argmin(np.abs(station - lam))].real) / h
        got = np.sort([spec.modes[i].lam_rate.real, spec.modes[j].lam_rate.real])
        np.testing.assert_allclose(got, ref, rtol=1e-3, atol=1e-3 * np.abs(ref).max())
        assert ref[1] - ref[0] > 0.5                    # split, not a repeated rate
        for k in (i, j):
            assert np.isnan(spec.modes[k].transport)
            assert np.isfinite(spec.modes[k].lam_shift)
    simple = [m for k, m in enumerate(spec.modes) if all(k not in p for p in pairs)]
    assert simple and all(np.isfinite(m.transport) for m in simple)
