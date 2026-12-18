"""Turning points of a tapered section's spectrum (B2c part 2 of the parity plan, R13 section 6f).

A carbon block (300 mm wide, plies at 30 degrees) has two real decay rates that meet near a
depth of 199 mm and go on as a complex pair. Along a beam whose depth passes through that
value a single mode's first order fails (its ``lam_rate`` and ``transport`` grow as the gap
closes), so the spectrum carries the two together (``SectionSpectrum.coupled``):

- separated modes stay single, unless ``turning=0`` groups them; one mode carried as a group
  has exactly the single mode's first order;
- the group's span, carried along the beam, holds the frozen stations' modes on either side
  of the turning point, and its ``branches`` follow their eigenvalues through it;
- against the tapered body solved along the span, the group's first-order amplitudes are
  closer than its branches alone (slow).
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.solid import CoupledModes, SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import _eigenvector
from anisotropic_section_model.solid.spectrum import SectionSpectrum

CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
DEPTH = 0.2                    # just past the turning point (about 0.1988)
PAIR = -14.658 - 0.749j


def _block(depth=DEPTH):
    return SectionMesh.rectangle(0.3, depth, 12, 6, CARBON, theta=30.0)


def _rates(mesh, depth_rate):
    return np.column_stack([0.0 * mesh.nodes[:, 0], mesh.nodes[:, 1] * depth_rate / DEPTH])


def _gap(a, b) -> float:
    """Largest distance from each of ``a`` to the nearest of ``b``."""
    a, b = np.asarray(a), np.asarray(b)
    return float(np.abs(a[:, None] - b[None, :]).min(axis=1).max())


def _pair(spec) -> CoupledModes:
    return next(c for c in spec.coupled if np.min(np.abs(c.lam - PAIR)) < 1e-2)


@pytest.fixture(scope="module")
def turning():
    mesh = _block()
    V = _rates(mesh, 0.1)
    return mesh, V, SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=V), n_modes=12)


def test_separated_modes_stay_single_and_one_mode_as_a_group_is_the_single_mode():
    mesh = SectionMesh.rectangle(0.3, 0.1, 12, 6, CARBON, theta=30.0)
    V = np.column_stack([0.05 * mesh.nodes[:, 0], -0.08 * mesh.nodes[:, 1]])
    spec = SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=V), n_modes=4)
    assert spec.coupled == [] and all(m.coupled is None for m in spec.modes)
    assert SectionSpectrum(SolidSectionAnalysis(mesh), n_modes=4).coupled == []
    with pytest.raises(ValueError, match="turning"):
        SectionSpectrum(SolidSectionAnalysis(mesh), turning=-1.0)
    lam = spec._eigen[0]
    for i, m in zip(spec._kept, spec.modes):
        basis, basis_rate, S, generator, rate = spec._group_terms([i])
        assert S[0, 0] == pytest.approx(m.lam, rel=1e-12)
        assert rate[0, 0] == pytest.approx(m.lam_rate, rel=1e-6)
        assert generator[0, 0] - lam[i] == pytest.approx(m.lam_shift + m.transport, rel=1e-4)


def test_the_meeting_pair_is_carried_together(turning):
    _, _, spec = turning
    c = _pair(spec)
    assert len(c.lam) == 2 and len(c.modes) == 2
    assert all(spec.modes[i].coupled == spec.coupled.index(c) for i in c.modes)
    # the single modes' first order blows up at the turning point
    assert all(abs(spec.modes[i].lam_rate) > 10.0 * abs(spec.modes[i].lam.imag) for i in c.modes)
    # the basis is orthonormal in int g . g dA (bilinear) and holds the station's lambdas
    assert _gap(np.linalg.eigvals(c.lam_matrix), c.lam) < 1e-9 * abs(PAIR)
    np.testing.assert_allclose(c.branches(0.0), c.branches(), rtol=0)


@pytest.mark.parametrize("x", [-0.05, -0.02, 0.01, 0.02])
def test_the_group_follows_the_branches_through_the_turning_point(turning, x):
    """Either side of the turning point (two real roots before, a complex pair after) the
    frozen station's pair lies in the carried span, and ``branches`` are its eigenvalues;
    a single mode's ``lam + x lam_rate`` misses them."""
    mesh, V, spec = turning
    c = _pair(spec)
    T = spec.analysis.T
    k = len(c.lam)
    B, Br = c.basis.reshape(k, -1).T, c.basis_rate.reshape(k, -1).T
    st = SectionSpectrum(SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V)), n_modes=12)
    near = st.eigenvalues[np.argsort(np.abs(st.eigenvalues - c.branches(x)[:, None]).min(axis=0))[:k]]
    group = _gap(c.branches(x), near)
    assert group < 1e-2
    single = [spec.modes[i].lam + x * spec.modes[i].lam_rate for i in c.modes]
    assert _gap(single, near) > 5.0 * group
    Q, Q0 = np.linalg.qr(B + x * Br)[0], np.linalg.qr(B)[0]
    for lam in near:
        v = T @ _eigenvector(st, lam)
        v = v / np.linalg.norm(v)
        carried = np.linalg.norm(v - Q @ (Q.conj().T @ v))
        assert carried < 5e-3
        assert carried < 0.3 * np.linalg.norm(v - Q0 @ (Q0.conj().T @ v)) or carried < 1e-3


def _body(mesh, V, phi0, x0, x1, n_el):
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    xs = np.linspace(x0, x1, n_el + 1)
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
                    grid[e + a][e + b] = k if grid[e + a][e + b] is None else grid[e + a][e + b] + k
    K = sp.bmat(grid, format="csr")
    fixed = np.r_[np.arange(n), np.arange(n_el * n, (n_el + 1) * n)]
    free = np.setdiff1d(np.arange((n_el + 1) * n), fixed)
    u = np.zeros((n_el + 1) * n, complex)
    u[:n] = phi0
    u[free] = spla.spsolve(K[free][:, free].tocsc().astype(complex), -(K[free][:, fixed] @ u[fixed]))
    return xs, u.reshape(n_el + 1, n)


@pytest.mark.slow
def test_the_group_amplitudes_match_the_tapered_body():
    """A body whose depth grows at 25 mm/m from 195 mm (before the turning point), started
    with one of the two real modes that meet: at the station, past the turning point, its
    amplitudes in the carried span against ``CoupledModes.amplitudes`` with the first-order
    generator, and with the branches alone (``lam_matrix`` in place of ``generator``)."""
    mesh = _block()
    V = _rates(mesh, 0.025)
    spec = SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=V), n_modes=12)
    c = _pair(spec)
    x0 = -0.2
    start = SectionSpectrum(SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x0 * V)), n_modes=12)
    lam0 = start.eigenvalues[np.argmin(np.abs(start.eigenvalues + 13.709))]
    xs, U = _body(mesh, V, _eigenvector(start, lam0), x0, x0 + 0.4, 200)
    T = spec.analysis.T
    k = len(c.lam)
    B, Br = c.basis.reshape(k, -1).T, c.basis_rate.reshape(k, -1).T

    def amplitude(i):
        return np.linalg.lstsq(B + xs[i] * Br, T @ U[i], rcond=None)[0]

    a0 = amplitude(0)
    assert np.linalg.norm(T @ U[0] - (B + x0 * Br) @ a0) < 5e-3 * np.linalg.norm(T @ U[0])
    lead = dataclasses.replace(c, generator=c.lam_matrix)
    i = int(np.argmin(np.abs(xs)))
    a = amplitude(i)
    first = np.linalg.norm(c.amplitudes(a0, xs[i], x0, 200) - a) / np.linalg.norm(a)
    branches = np.linalg.norm(lead.amplitudes(a0, xs[i], x0, 200) - a) / np.linalg.norm(a)
    assert first < 1e-2
    assert first < 0.3 * branches
