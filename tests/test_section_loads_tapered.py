"""Loads along a tapered beam (``solid.SectionLoads`` on a section solved with
``taper_rates``, P6f, #260): first order in the taper, R15 section 6b.

The reference is the tapered body itself: the station meshes moved along the span and
solved along it (a Kantorovich model, linear in ``x``), clamped at one end and free at the
other, loaded by its weight carried by a pressure on its bottom face (a beam on a
foundation), so that the section forces stay small and the load's own solution is what the
stations hold mid-span.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.solid import SectionLoad, SectionLoads, SectionMesh, SolidMaterial, SolidSectionAnalysis

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
WEIGHT = (0.0, 0.0, -1e4)


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)


def _rates(mesh, scale):
    return scale * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def _on_foundation(mesh, V=None, curvature=None):
    """Weight carried by a pressure on the bottom face: ``p = -2e4 z`` there is the weight
    per unit width of a block of height ``-2 z`` (a field in space, so it follows the face)."""
    bottom = mesh.nodes[:, 1].min()
    span = float(np.ptp(mesh.nodes[:, 1]))
    return (SectionLoad.body_force(mesh, WEIGHT, taper_rates=V, initial_curvature=curvature)
            + SectionLoad.pressure(mesh, lambda y, z: -2e4 * z, where=lambda y, z: z < bottom + 1e-9 * span,
                                   taper_rates=V, initial_curvature=curvature))


def test_a_nearly_prismatic_taper_gives_the_prismatic_response(block):
    V = _rates(block, 1e-7)
    tapered = SectionLoads(SolidSectionAnalysis(block, taper_rates=V)).response(_on_foundation(block, V))
    straight = SectionLoads(SolidSectionAnalysis(block)).response(_on_foundation(block))
    assert tapered.strain_offset == pytest.approx(straight.strain_offset, rel=1e-5, abs=1e-6)
    s0 = np.array([s for *_, s in straight.stresses])
    s1 = np.array([s for *_, s in tapered.stresses])
    assert np.abs(s1 - s0).max() < 1e-5 * np.abs(s0).max()


@pytest.mark.parametrize("curvature", [None, (0.0, -0.5, 0.3)])
def test_equilibrium_holds_to_second_order(block, curvature):
    """``F'(0) = -resultant`` is beam equilibrium: what is left is second order in the taper."""
    left = []
    for scale in (0.5, 0.25):
        V = _rates(block, scale)
        an = SolidSectionAnalysis(block, taper_rates=V, initial_curvature=curvature)
        load = SectionLoad.gravity(block, (0.0, 0.0, -9.81), initial_curvature=curvature, taper_rates=V) \
            + SectionLoad.pressure(block, 1e5, initial_curvature=curvature, taper_rates=V)
        r = SectionLoads(an).response(load)
        left.append(np.abs(r.force_rate + r.resultant).max() / np.abs(r.resultant).max())
    assert left[0] < 5e-3
    assert left[0] / left[1] == pytest.approx(4.0, rel=0.15)


def test_load_rates_follow_the_moving_outline(block):
    """A uniform pressure on a widening outline has the axial part ``p dA/dx`` (the surface
    leans) and a uniform body force grows as ``b dA/dx``."""
    V = _rates(block, 0.5)
    y, z = block.nodes[:, 0], block.nodes[:, 1]
    width, height = np.ptp(y), np.ptp(z)
    dA = width * 0.15 * 0.5 * height + height * (-0.3 * 0.5) * width          # d(w h)/dx
    p = SectionLoad.pressure(block, 1e6, taper_rates=V)
    assert p.force[:, 0].sum() == pytest.approx(1e6 * dA, rel=1e-12)
    assert np.abs(p.force[:, 1:].sum(axis=0)).max() < 1e-6
    b = SectionLoad.body_force(block, (0.0, 0.0, -1e4), taper_rates=V)
    assert b.rate[:, 2].sum() == pytest.approx(-1e4 * dA, rel=1e-9)
    assert b.force[:, 2].sum() == pytest.approx(-1e4 * width * height, rel=1e-12)


def _body(mesh, V, length, n_el, load=_on_foundation):
    """The tapered body: station meshes moved to each node of a mesh along ``x`` (linear,
    two Gauss points), clamped at ``x = 0`` and free at ``x = length``, under
    ``load`` (of the station's mesh and rates)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    xs = np.linspace(0.0, length, n_el + 1)
    ops, fs = [], []
    for x in xs:
        an = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V), taper_rates=V)
        m = an._matrices
        ops.append((m["E"], m["Cx"], m["Mx"]))
        fs.append(an.T.T @ load(an.mesh, V).force.ravel())
    n = ops[0][0].shape[0]
    grid = [[None] * (n_el + 1) for _ in range(n_el + 1)]
    rhs = np.zeros((n_el + 1) * n)
    gq = 0.5 / np.sqrt(3.0)
    for e in range(n_el):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - gq, 0.5 + gq):
            E, C, M = ((1 - s) * a + s * b for a, b in zip(ops[e], ops[e + 1]))
            f = (1 - s) * fs[e] + s * fs[e + 1]
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                rhs[(e + a) * n:(e + a + 1) * n] += 0.5 * h * N[a] * f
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
    """Mid-span of a 2 m tapered body (eight decay lengths from each end): its stresses less
    the tapered section's central stresses for its forces, and its beam strains less
    ``S F``, against the load's solution on the tapered section (first order) and on the
    station taken as prismatic (leading order)."""
    V = _rates(block, scale)
    xs, U = _body(block, V, 2.0, 200)
    k, h = 100, xs[1] - xs[0]
    mesh = dataclasses.replace(block, nodes=block.nodes + xs[k] * V)
    tapered = SolidSectionAnalysis(mesh, taper_rates=V)
    loads = SectionLoads(tapered)
    g, gd = U[k], (U[k + 1] - U[k - 1]) / (2 * h)
    z = np.concatenate([g, gd * loads._spectrum.length])
    G, Gd = tapered.T @ g, tapered.T @ gd
    body = np.array([p.C @ (p.B @ G[p.dofs] + p.Nx @ Gd[p.dofs]) for p in tapered._points])
    F = loads._force_map @ z
    central = np.array([p.C @ e for p, (*_, e) in zip(tapered._points, tapered.point_strains(F))])
    psi_body = loads._strain_map @ z - tapered.flexibility @ F
    load = _on_foundation(mesh, V)
    first = loads.response(load)
    leading = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad(load.force, load.rate))
    target = body - central
    err = {}
    for name, r in (("first", first), ("leading", leading)):
        s = np.array([s for *_, s in r.stresses])
        err[name] = (np.abs(target - s).max() / np.abs(target).max(),
                     np.linalg.norm(r.strain_offset - psi_body) / np.linalg.norm(psi_body))
    # what is left is of second order, a quarter at half the taper: of the stresses 3.6e-3 and 7.9e-4
    # (leading order 8.9e-3, 3.5e-3), of the strain offsets 1.3e-2 and 2.6e-3 (1.5e-2, 4.1e-3)
    assert err["first"][0] < min(1.6e-2 * scale ** 2, 0.5 * err["leading"][0])
    assert err["first"][1] < min(5.6e-2 * scale ** 2, 0.95 * err["leading"][1])


@pytest.mark.slow
@pytest.mark.parametrize("growth", [0.0, 0.05])
def test_pressure_on_a_fibre_block_that_turns_along_the_beam(growth):
    """The twist of a thin fibre block under pressure all round, its stations turning at 0.02 rad/m and
    growing, against the block solved along the span. Stiff along its fibres and soft in torsion, it
    turns a term of second order in the taper left by itself into a false twist (SM-029: -15.6e-6 in
    place of -22.9e-6 with the growth, before)."""
    mesh = SectionMesh.rectangle(0.3, 0.02, 6, 2, CARBON)
    V = growth * mesh.nodes + 0.02 * np.column_stack([-mesh.nodes[:, 1], mesh.nodes[:, 0]])

    def pressure(m, rates):
        return SectionLoad.pressure(m, 1e5, taper_rates=rates)

    xs, U = _body(dataclasses.replace(mesh, nodes=mesh.nodes - 1.5 * V), V, 3.0, 60, pressure)
    tapered = SolidSectionAnalysis(mesh, taper_rates=V)
    loads = SectionLoads(tapered)
    z = np.concatenate([U[30], (U[31] - U[29]) / (xs[31] - xs[29]) * loads._spectrum.length])
    body = loads._strain_map @ z - tapered.flexibility @ (loads._force_map @ z)
    got = loads.response(pressure(mesh, V)).strain_offset
    assert got[5] == pytest.approx(body[5], rel=0.01)
    assert got[0] == pytest.approx(body[0], rel=0.01)


def test_the_parts_a_taper_gives_a_load_add_up():
    """Sums and multiples of loads keep what the taper gives apart, and ``force`` holds it."""
    mesh = SectionMesh.rectangle(0.3, 0.02, 4, 2, CARBON)
    V = 0.05 * mesh.nodes
    a, b = SectionLoad.pressure(mesh, 1e5, taper_rates=V), SectionLoad.gravity(mesh, (0.0, 0.0, -9.81))
    still, (f, r) = (2.0 * a + b)._parts()
    assert still.force == pytest.approx(2.0 * SectionLoad.pressure(mesh, 1e5).force + b.force, abs=1e-9)
    assert still.force + f == pytest.approx((2.0 * a + b).force) and still.rate + r == pytest.approx((2.0 * a + b).rate)
    assert np.abs(f).max() > 0.0
