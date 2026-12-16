"""The end zone of a thermal load on a tapered section (A2, R14 section 3h).

A tapered station's end conditions are met with its own tractions (fibre tilt in ``C``,
drift in ``B~``), so the end zone uses the modes of that station's own pencil, not those of
the frozen prismatic station (``SectionSpectrum`` gives the latter, with ``lam_shift``).

- The modes found from ``SectionSpectrum`` by Newton are the roots of the tapered pencil.
- With the tapered pencil's whole spectrum, a clamped end holds every node and a free end
  is traction free up to what lies along the central roots the taper moves off zero.
- A nearly prismatic taper gives the prismatic end zone.
- Against the tapered body solved along the span, free at the end, straight and curved:
  at the end the tapered modes leave the body's own discretisation error, the frozen
  station's modes an error of first order in the taper. Along the zone the modes are frozen:
  the error grows as ``taper x distance`` (a clamped end, whose end zone is large, shows it).
"""

import dataclasses
import sys
from pathlib import Path

import numpy as np
import pytest
import scipy.linalg as sl

from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone, _loads, _tilted, eigenstresses
from anisotropic_section_model.solid.mode_basis import _Operators

sys.path.insert(0, str(Path(__file__).parent))
from test_hygrothermal_end_zone import _all_modes  # noqa: E402
from test_hygrothermal_gradient_general import CARBON, CURVED, _field, _rates  # noqa: E402

S = 0.2         # the taper: the section grows 3 % and its depth shrinks 6 % per metre per 0.1


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 4, 2, CARBON, theta=30.0)


def _pencil(an):
    T = an.T
    o = _Operators(an).full
    return tuple((T.T @ o[k] @ T).toarray() for k in ("ss", "xs", "xx"))


def _whole(an):
    """The tapered station's whole spectrum (a dense solve of its own pencil
    ``E + mu (C^T - C) - mu^2 M``), less the 12 central roots (which the taper moves off
    zero): ``(start, end)`` as ``(mu, phi)`` lists, ``phi`` full nodal."""
    E, C, M = _pencil(an)
    n = E.shape[0]
    I, Z = np.eye(n), np.zeros((n, n))
    # the stiffness rows are scaled to order one: unscaled, the identity and the stiffness
    # differ by |E| and the dense roots lose 1e-5 to round-off with one BLAS thread
    s = float(np.abs(E).sum(axis=1).max())
    mu, V = sl.eig(np.block([[Z, I], [E / s, (C.T - C) / s]]), np.block([[I, Z], [Z, M / s]]))
    ok = np.isfinite(mu)
    mu, V = mu[ok], V[:n, ok]
    keep = np.argsort(np.abs(mu))[12:]
    start = [(mu[i], an.T @ V[:, i]) for i in keep if mu[i].real < 0]
    end = [(mu[i], an.T @ V[:, i]) for i in keep if mu[i].real > 0]
    assert len(start) == len(end) == n - 6
    return start, end


@pytest.mark.parametrize("curvature", [None, CURVED])
@pytest.mark.parametrize("side", ["start", "end"])
def test_the_modes_are_the_tapered_stations_own(block, curvature, side):
    an = SolidSectionAnalysis(block, taper_rates=_rates(block, S), initial_curvature=curvature)
    start, end = _whole(an)
    dense = np.array([m[0] for m in (start if side == "start" else end)])
    z = HygrothermalEndZone(an, _field(block, 100.0), side=side, n_modes=8)
    assert max(np.abs(dense - lam).min() / abs(lam) for lam in z.lams) < 1e-5
    # and the taper moved them: the frozen station's are further off
    frozen = HygrothermalEndZone(SolidSectionAnalysis(block, initial_curvature=curvature), _field(block, 100.0),
                                 side=side, n_modes=8)
    assert np.abs(np.sort_complex(frozen.lams) - np.sort_complex(z.lams)).max() > 0.0


@pytest.mark.parametrize("curvature", [None, CURVED])
def test_the_whole_spectrum_meets_either_end(block, curvature):
    an = SolidSectionAnalysis(block, taper_rates=_rates(block, S), initial_curvature=curvature)
    load = _field(block, 100.0)
    for side, modes in zip(("start", "end"), _whole(an)):
        assert HygrothermalEndZone(an, load, end="clamped", side=side, modes=modes).displacement_residual < 1e-8
        # what the decaying modes cannot carry lies along the central roots the taper moved
        # off: of second order on a straight section, of first on a curved one (5e-3 per unit
        # taper, the stresses at the end stay second order: test_a_free_end_against_the_body)
        res = HygrothermalEndZone(an, load, end="free", side=side, modes=modes).traction_residual
        assert res < (1e-2 * S if curvature else 5e-3 * S ** 2)


def test_a_nearly_prismatic_taper_gives_the_prismatic_end_zone(block):
    load = _field(block, 100.0)
    for end in ("free", "clamped"):
        a = HygrothermalEndZone(SolidSectionAnalysis(block), load, end=end, n_modes=6)
        b = HygrothermalEndZone(SolidSectionAnalysis(block, taper_rates=_rates(block, 1e-7)), load, end=end, n_modes=6)
        for x in (0.0, 0.02):
            ref = a.point_stresses(x)
            assert np.abs(b.point_stresses(x) - ref).max() < 1e-5 * np.abs(ref).max()


def _body(mesh, V, curvature, length, n_el, eps, free_start):
    """The tapered body along ``x`` (quadratic elements), under the eigenstress of the free
    strains ``eps`` (per material point, tilted with the fibres), free at ``x = 0`` and
    clamped at ``x = length`` (``free_start``), or the other way round. Returns the nodes
    ``x`` and the state."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    xs = np.linspace(0.0, length, 2 * n_el + 1)
    cache = {}

    def at(x):
        key = round(x, 12)
        if key not in cache:
            an = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V), taper_rates=V,
                                      initial_curvature=curvature)
            T = an.T
            o = _Operators(an).full
            ops = tuple((T.T @ o[k] @ T).tocsr() for k in ("ss", "xs", "xx"))
            cache[key] = (ops, *(T.T @ v for v in _loads(an, _tilted(an, eps)[1])[:2]))
        return cache[key]

    n = at(0.0)[0][0].shape[0]
    nn = xs.size
    grid = [[None] * nn for _ in range(nn)]
    rhs = np.zeros(nn * n)
    gp, gw = np.polynomial.legendre.leggauss(3)
    for e in range(n_el):
        idx = (2 * e, 2 * e + 1, 2 * e + 2)
        x0, h = xs[2 * e], xs[2 * e + 2] - xs[2 * e]
        for t, w in zip(gp, gw):
            s = 0.5 * (t + 1.0)
            N = (2 * (s - 0.5) * (s - 1), -4 * s * (s - 1), 2 * s * (s - 0.5))
            dN = tuple(d / h for d in (4 * s - 3, -8 * s + 4, 4 * s - 1))
            (E, C, M), fx, fs = at(x0 + s * h)
            wt = 0.5 * h * w
            for a in range(3):
                ia = idx[a]
                rhs[ia * n:(ia + 1) * n] += wt * (N[a] * fs + dN[a] * fx)
                for b in range(3):
                    ib = idx[b]
                    k = wt * (N[a] * N[b] * E + N[a] * dN[b] * C.T + dN[a] * N[b] * C + dN[a] * dN[b] * M)
                    grid[ia][ib] = k if grid[ia][ib] is None else grid[ia][ib] + k
    K = sp.bmat(grid, format="csr")
    free = np.arange(0, (nn - 1) * n) if free_start else np.arange(n, nn * n)
    u = np.zeros(nn * n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), rhs[free])
    return xs, u.reshape(nn, n)


def _body_stress(mesh, V, curvature, xs, U, k, eps):
    an = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + xs[k] * V), taper_rates=V,
                              initial_curvature=curvature)
    d = (-3 * U[0] + 4 * U[1] - U[2]) / (xs[2] - xs[0]) if k == 0 else (U[k + 1] - U[k - 1]) / (xs[k + 1] - xs[k - 1])
    G, Gd = an.T @ U[k], an.T @ d
    return np.array([p.C @ (p.B @ G[p.dofs] + p.Nx @ Gd[p.dofs]) for p in an._points]) - _tilted(an, eps)[1]


@pytest.mark.slow
@pytest.mark.parametrize("curvature", [None, CURVED])
def test_a_free_end_against_the_body(block, curvature):
    """At and near a free end the tapered modes leave about the body's own error (1.0e-3
    curved, 1.7e-3 straight, prismatic; 3.3e-3 and 3.1e-3 at this taper, and on the curved
    beam 1.5e-3 and 1.06e-3 at a half and a quarter of it: the taper's share is second
    order); the frozen station's modes leave 3.6e-2 straight (first order: 1.8e-2 at half)."""
    load = _field(block, 100.0)
    eps = eigenstresses(SolidSectionAnalysis(block), load)[0]
    V = _rates(block, S)
    an = SolidSectionAnalysis(block, taper_rates=V, initial_curvature=curvature)
    z = HygrothermalEndZone(an, load, end="free", modes=_whole(an)[0])
    frozen = HygrothermalEndZone(an, load, end="free", modes=_all_modes(an)[0])
    xs, U = _body(block, V, curvature, 1.0, 400, eps, free_start=True)
    ref = np.abs(z._sigma_T).max()
    for k in (0, 4, 8):
        body = _body_stress(block, V, curvature, xs, U, k, eps)
        assert np.abs(z.point_stresses(xs[k]) - body).max() < 5e-3 * ref
    body = _body_stress(block, V, curvature, xs, U, 0, eps)
    assert np.abs(frozen.point_stresses(0.0) - body).max() > 3 * np.abs(z.point_stresses(0.0) - body).max()


@pytest.mark.slow
def test_a_clamped_end_against_the_body(block):
    """A clamp holds the section's whole expansion, so its end zone is large (12 times the
    free beam's stresses at the end, 2.3 times at 5 cm). The frozen modes along the zone
    leave an error of first order in ``taper x distance``: at 5 cm 6e-4 prismatic (the body's
    own), 4.5e-3 at half this taper and 9.2e-3 at this one, of the free beam's stresses,
    0.4 % of the end zone's."""
    load = _field(block, 100.0)
    eps = eigenstresses(SolidSectionAnalysis(block), load)[0]
    gaps = []
    for s in (S, S / 2):
        V = _rates(block, s)
        an = SolidSectionAnalysis(block, taper_rates=V)
        z = HygrothermalEndZone(an, load, end="clamped", modes=_whole(an)[0])
        xs, U = _body(block, V, None, 1.0, 400, eps, free_start=False)
        k = 20                                    # x = 5 cm, 0.4 of the slowest decay length
        body = _body_stress(block, V, None, xs, U, k, eps)
        gaps.append(np.abs(z.point_stresses(xs[k]) - body).max() / np.abs(z._sigma_T).max())
    assert gaps[0] < 1.2e-2
    assert gaps[1] < 0.6 * gaps[0]
