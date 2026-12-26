"""Thermal and moisture loads on tapered sections (A2 of the parity plan, R14 section 3f).

The temperature and moisture follow the material along the beam. On a tapered beam the
eigenstress changes along the span as the section and its fibres move, so the free beam is
a distributed load ``f = r_s - r_x'`` on the beam equation, solved to first order in the
taper as ``SectionLoads`` solves a load on a tapered beam:

- a uniform change on a homogeneous section is stress free to second order in the taper;
- a nearly prismatic taper gives the prismatic (straight or curved) response;
- a split temperature on a 30 degree carbon block matches the tapered body solved along
  the span (slow).
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.hygrothermal import _loads, _tilted, eigenstresses

HOT, COLD = HygrothermalState(delta_temperature=100.0), HygrothermalState(delta_temperature=0.0)
ALU = SolidMaterial.isotropic(70e9, 0.3, rho=2700.0, alpha=23e-6)
CARBON = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0),
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)


def _split(mesh):
    """Top half hot, bottom half cold, element by element (so it follows the material)."""
    top = {e for e, conn in enumerate(mesh.elements) if mesh.nodes[conn][:, 1].mean() > 0.0}
    return lambda e, yz: HOT if e in top else COLD


def _rates(mesh, scale):
    return scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def _stresses(an, r):
    return np.array([q.stress for q in an.point_stresses(np.zeros(6), hygrothermal=r)])


@pytest.mark.parametrize("curvature", [None, (0.5, -2.0, 1.0)])
def test_uniform_heating_is_stress_free_to_second_order(curvature):
    mesh = SectionMesh.rectangle(0.04, 0.02, 8, 4, ALU)
    left = []
    for s in (0.1, 0.05):
        an = SolidSectionAnalysis(mesh, taper_rates=s * mesh.nodes, initial_curvature=curvature)
        r = an.hygrothermal(HOT)
        assert r.warping_rate is not None
        left.append(np.abs(_stresses(an, r)).max() / (70e9 * 23e-6 * 100.0))
        assert r.free_strains[0] == pytest.approx(23e-6 * 100.0, rel=1e-3)
    assert left[0] < 1e-4
    assert left[0] / left[1] == pytest.approx(4.0, rel=0.1)


@pytest.mark.parametrize("curvature", [None, (0.5, -2.0, 1.0)])
def test_a_nearly_prismatic_taper_gives_the_prismatic_response(block, curvature):
    load = _split(block)
    tapered = SolidSectionAnalysis(block, taper_rates=_rates(block, 1e-7), initial_curvature=curvature)
    straight = SolidSectionAnalysis(block, initial_curvature=curvature)
    r1, r0 = tapered.hygrothermal(load), straight.hygrothermal(load)
    assert r1.free_strains == pytest.approx(r0.free_strains, rel=1e-5, abs=1e-6 * np.abs(r0.free_strains).max())
    s1, s0 = _stresses(tapered, r1), _stresses(straight, r0)
    assert np.abs(s1 - s0).max() < 1e-5 * np.abs(s0).max()
    # stress_at applies the tilt to the free strain as point_stresses does
    from anisotropic_section_model.solid.elements import quadrature

    xi, eta = quadrature(block.kinds[0])[0][0]
    at = tapered.stress_at(0, float(xi), float(eta), hygrothermal=r1)
    np.testing.assert_allclose(at.stress, s1[0], rtol=1e-9, atol=1e-9 * np.abs(s1).max())


def test_a_section_that_turns_along_the_beam_keeps_its_fibres_in_place():
    """A uniform fibre block whose stations turn by ``k`` per length, fibres along the material lines. Free of
    stress, a fibre at slope ``k r`` lengthens by ``a1`` and the rest by ``a2``, so the beam twists by
    ``2 (a1 - a2) k``. The load's growth along the beam once left 17 times that at the last rate (SM-029).
    Growth only adds fibre slopes along the radius, which warping takes up."""
    mesh = SectionMesh.rectangle(0.3, 0.02, 12, 4, CARBON)
    turn = np.column_stack([-mesh.nodes[:, 1], mesh.nodes[:, 0]])
    a1, a2 = -0.5e-6 * 100.0, 30e-6 * 100.0
    for k, growth in ((0.002, 0.0), (0.02, 0.0), (0.02, 0.05)):
        an = SolidSectionAnalysis(mesh, taper_rates=k * turn + growth * mesh.nodes)
        r = an.hygrothermal(HOT)
        assert abs(r.free_strains[5]) == pytest.approx(2.0 * (a2 - a1) * k, rel=0.002)
        assert r.free_strains[:5] == pytest.approx([a1, 0.0, 0.0, 0.0, 0.0], abs=1e-3 * abs(a1))
        assert np.abs(_stresses(an, r)).max() < 1e-3 * 10e9 * a2


def test_the_free_strain_turns_with_the_fibre_tilt(block):
    an = SolidSectionAnalysis(block, taper_rates=_rates(block, 0.5))
    eps, tau = eigenstresses(an, HOT)
    for p, e, t in zip(an._points, eps, tau):
        assert p.Tb is not None
        np.testing.assert_allclose(t, p.C @ e, rtol=1e-9, atol=1e-9 * np.abs(t).max())


def _body(mesh, V, length, n_el, eps0):
    """The tapered body: station meshes moved to each node of a mesh along ``x`` (linear,
    two Gauss points), clamped at ``x = 0`` and free at ``x = length``, loaded by the
    eigenstress of the free strains ``eps0`` (fixed per material point, tilted with the
    fibres): ``int (N r_s + N' r_x) dx``."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    xs = np.linspace(0.0, length, n_el + 1)
    ops, rs, rx = [], [], []
    for x in xs:
        an = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V), taper_rates=V)
        m = an._matrices
        ops.append((m["E"], m["Cx"], m["Mx"]))
        a, b, _ = _loads(an, _tilted(an, eps0)[1])
        rx.append(an.T.T @ a)
        rs.append(an.T.T @ b)
    n = ops[0][0].shape[0]
    grid = [[None] * (n_el + 1) for _ in range(n_el + 1)]
    rhs = np.zeros((n_el + 1) * n)
    gq = 0.5 / np.sqrt(3.0)
    for e in range(n_el):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - gq, 0.5 + gq):
            E, C, M = ((1 - s) * a + s * b for a, b in zip(ops[e], ops[e + 1]))
            fs = (1 - s) * rs[e] + s * rs[e + 1]
            fx = (1 - s) * rx[e] + s * rx[e + 1]
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                rhs[(e + a) * n:(e + a + 1) * n] += 0.5 * h * (N[a] * fs + dN[a] * fx)
                for b in range(2):
                    k = 0.5 * h * (N[a] * N[b] * E + N[a] * dN[b] * C + dN[a] * N[b] * C.T + dN[a] * dN[b] * M)
                    grid[e + a][e + b] = k if grid[e + a][e + b] is None else grid[e + a][e + b] + k
    K = sp.bmat(grid, format="csr")
    free = np.arange(n, (n_el + 1) * n)
    u = np.zeros((n_el + 1) * n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), rhs[free])
    return xs, u.reshape(n_el + 1, n)


@pytest.mark.slow
@pytest.mark.parametrize("scale", [0.5, 0.25])
def test_first_order_matches_the_tapered_body(block, scale):
    """Mid-span of a 2 m tapered body (eight decay lengths from each end), whose section
    forces are zero (a cantilever under a self-equilibrated load): its stresses against the
    tapered section's free beam (first order) and the station taken as prismatic."""
    load = _split(block)
    eps0 = eigenstresses(SolidSectionAnalysis(block), load)[0]
    V = _rates(block, scale)
    xs, U = _body(block, V, 2.0, 200, eps0)
    k, h = 100, xs[1] - xs[0]
    mesh = dataclasses.replace(block, nodes=block.nodes + xs[k] * V)
    tapered = SolidSectionAnalysis(mesh, taper_rates=V)
    G, Gd = tapered.T @ U[k], tapered.T @ ((U[k + 1] - U[k - 1]) / (2 * h))
    body = np.array([p.C @ (p.B @ G[p.dofs] + p.Nx @ Gd[p.dofs]) for p in tapered._points]) \
        - _tilted(tapered, eps0)[1]
    first = _stresses(tapered, tapered.hygrothermal(load))
    straight = SolidSectionAnalysis(mesh)
    leading = _stresses(straight, straight.hygrothermal(load))
    err = {name: np.abs(s - body).max() / np.abs(body).max() for name, s in (("first", first), ("leading", leading))}
    # 7.5e-2 -> 2.4e-2 at 0.5, 3.8e-2 -> 7.4e-3 at 0.25: the first-order error falls as the square
    assert err["first"] < 0.4 * err["leading"]
    assert err["first"] < 0.12 * scale ** 2
