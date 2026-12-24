"""Thermal loads varying along curved, twisted and tapered beams (A2 of the parity plan,
R14 section 3g): ``hygrothermal_gradient`` on any section.

- A load uniform along the beam gives the free beam of ``solid.hygrothermal`` on that
  section (curved, tapered, both), and a nearly prismatic taper the straight gradient.
- The free beam carries no force: ``F'(0) = 0`` exactly on a curved beam, to second order in
  the taper on a tapered one.
- Against the body solved along the span (a Kantorovich model on the section's own
  operators, on moved meshes for the taper), clamped at one end and free at the other,
  with the temperature changing linearly along it: mid-span stresses and their rate.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.hygrothermal import _loads, _tilted, eigenstresses
from anisotropic_section_model.solid.hygrothermal_rate import hygrothermal_gradient
from anisotropic_section_model.solid.mode_basis import _Operators

CARBON = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0),
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
CURVED = (0.5, -2.0, 1.0)
COLD = HygrothermalState(delta_temperature=0.0)


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)


def _top(mesh):
    return {e for e, conn in enumerate(mesh.elements) if mesh.nodes[conn][:, 1].mean() > 0.0}


def _field(mesh, hot, at=0.0, rate=0.0):
    """The top half at ``hot + at rate`` kelvin, the bottom half cold (follows the material)."""
    top = _top(mesh)
    return lambda e, yz: HygrothermalState(delta_temperature=(hot + at * rate) if e in top else 0.0)


def _rates(mesh, scale):
    return scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def _sig(r):
    return np.array([s for *_, s in r.stresses])


@pytest.mark.parametrize("curvature", [None, CURVED])
@pytest.mark.parametrize("scale", [0.0, 0.2])
def test_a_uniform_load_is_the_free_beam(block, curvature, scale):
    an = SolidSectionAnalysis(block, initial_curvature=curvature, taper_rates=_rates(block, scale) if scale else None)
    load = _field(block, 100.0)
    r = hygrothermal_gradient(an, load, COLD)
    free = an.hygrothermal(load)
    np.testing.assert_allclose(r.free_strains, free.free_strains, rtol=0, atol=1e-9 * np.abs(free.free_strains).max())
    ref = np.array([q.stress for q in an.point_stresses(np.zeros(6), hygrothermal=free)])
    assert np.abs(_sig(r) - ref).max() < 1e-8 * np.abs(ref).max()


@pytest.mark.parametrize("curvature", [None, CURVED])
def test_a_nearly_prismatic_taper_gives_the_prismatic_gradient(block, curvature):
    load, rate = _field(block, 100.0), _field(block, 50.0)
    straight = hygrothermal_gradient(SolidSectionAnalysis(block, initial_curvature=curvature), load, rate)
    tapered = hygrothermal_gradient(SolidSectionAnalysis(block, initial_curvature=curvature,
                                                         taper_rates=_rates(block, 1e-7)), load, rate)
    for a, b in ((tapered.free_strains, straight.free_strains), (_sig(tapered), _sig(straight)),
                 (tapered.stress_rate, straight.stress_rate)):
        assert np.abs(a - b).max() < 1e-6 * np.abs(b).max()


def test_the_free_beam_carries_no_force(block):
    load, rate = _field(block, 100.0), _field(block, 50.0)
    F = 3e5      # the order of the section's thermal forces [N, N m]
    assert np.abs(hygrothermal_gradient(SolidSectionAnalysis(block, initial_curvature=CURVED), load,
                                        rate).force_rate).max() < 1e-12 * F
    left = []
    for s in (0.2, 0.1):
        an = SolidSectionAnalysis(block, initial_curvature=CURVED, taper_rates=_rates(block, s))
        left.append(np.abs(hygrothermal_gradient(an, load, rate).force_rate).max() / F)
    assert left[0] < 2e-3
    assert left[0] / left[1] == pytest.approx(4.0, rel=0.2)


def _body(mesh, V, curvature, length, n_el, eps_load, eps_rate):
    """The body along ``x`` (quadratic elements, three Gauss points), clamped at ``x = 0``
    and free at ``x = length``, under the eigenstress of the free strains
    ``eps_load + x eps_rate`` (per material point, tilted with the fibres):
    ``int (N r_s + N' r_x) dx``. Returns the nodes ``x`` (``2 n_el + 1``) and the state."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    xs = np.linspace(0.0, length, 2 * n_el + 1)
    tapered = bool(np.any(V))
    cache = {}

    def at(x):
        key = round(x, 12) if tapered else 0.0
        if key not in cache:
            an = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V),
                                      taper_rates=V if tapered else None, initial_curvature=curvature)
            o = _Operators(an).full
            T = an.T
            ops = tuple((T.T @ o[k] @ T).tocsr() for k in ("ss", "xs", "xx"))
            loads = [tuple(T.T @ v for v in _loads(an, _tilted(an, e)[1])[:2]) for e in (eps_load, eps_rate)]
            cache[key] = (ops, loads)
        ops, ((rx0, rs0), (rx1, rs1)) = cache[key]
        return ops, rx0 + x * rx1, rs0 + x * rs1

    n = at(0.0)[0][0].shape[0]
    N_nodes = xs.size
    grid = [[None] * N_nodes for _ in range(N_nodes)]
    rhs = np.zeros(N_nodes * n)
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
    free = np.arange(n, N_nodes * n)
    u = np.zeros(N_nodes * n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), rhs[free])
    return xs, u.reshape(N_nodes, n)


@pytest.mark.slow
@pytest.mark.parametrize("curvature,scale", [(None, 0.0), (CURVED, 0.0), (None, 0.25), (CURVED, 0.25)])
def test_against_the_body_along_the_span(block, curvature, scale):
    """Mid-span of a 2 m body (eight decay lengths from each end) whose top half heats by
    100 K plus 50 K/m along it, against the section's gradient solution. On a prismatic
    beam, straight or curved, the gap is the body's own discretisation (it falls as h^2:
    1.5e-2, 3.9e-3, 1.1e-3 on the curved one); the taper adds the first order's error."""
    hot, grad = 100.0, 50.0
    station = SolidSectionAnalysis(block)
    e_load = eigenstresses(station, _field(block, hot))[0]
    e_rate = eigenstresses(station, _field(block, grad))[0]
    V = _rates(block, scale)
    n_el = 100 if scale else 200
    xs, U = _body(block, V, curvature, 2.0, n_el, e_load, e_rate)
    k = n_el + 1                              # the centre node of the middle element
    h = xs[k + 1] - xs[k]
    x = xs[k]
    an = SolidSectionAnalysis(dataclasses.replace(block, nodes=block.nodes + x * V),
                              taper_rates=V if scale else None, initial_curvature=curvature)
    G, Gd = an.T @ U[k], an.T @ ((U[k + 1] - U[k - 1]) / (2 * h))
    tau = _tilted(an, e_load + x * e_rate)[1]
    body = np.array([p.C @ (p.B @ G[p.dofs] + p.Nx @ Gd[p.dofs]) for p in an._points]) - tau
    r = hygrothermal_gradient(an, _field(block, hot, x, grad), _field(block, grad))
    err = np.abs(_sig(r) - body).max() / np.abs(body).max()
    assert err < (2e-3 if not scale else 0.12 * scale ** 2)


def test_on_a_curved_beam_the_stress_rate_is_the_free_beam_of_the_rate(block):
    an = SolidSectionAnalysis(block, initial_curvature=CURVED)
    rate = _field(block, 50.0)
    r = hygrothermal_gradient(an, _field(block, 100.0), rate)
    ref = np.array([q.stress for q in an.point_stresses(np.zeros(6), hygrothermal=an.hygrothermal(rate))])
    assert np.abs(r.stress_rate - ref).max() < 1e-8 * np.abs(ref).max()


def test_on_a_tapered_beam_the_stress_rate_is_the_change_along_the_beam(block):
    """The stresses of the stations at ``x = +-d`` (meshes moved, the load at its value
    there): their central difference is ``stress_rate`` up to the first order's own error,
    which falls with the taper."""
    gaps = []
    for s in (0.2, 0.1):
        V = _rates(block, s)
        r = hygrothermal_gradient(SolidSectionAnalysis(block, initial_curvature=CURVED, taper_rates=V),
                                  _field(block, 100.0), _field(block, 50.0))
        d = 1e-3
        side = [_sig(hygrothermal_gradient(SolidSectionAnalysis(dataclasses.replace(block, nodes=block.nodes + x * V),
                                                                initial_curvature=CURVED, taper_rates=V),
                                           _field(block, 100.0, x, 50.0), _field(block, 50.0)))
                for x in (d, -d)]
        fd = (side[0] - side[1]) / (2 * d)
        gaps.append(np.abs(fd - r.stress_rate).max() / np.abs(r.stress_rate).max())
    # 1.7e-2 at a 20 % growth rate, 4.6e-3 at 10 %
    assert gaps[0] < 0.03
    assert gaps[1] < 0.35 * gaps[0]
