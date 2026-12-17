"""Jumps between two section meshes at one station (``solid.jump``, R18 section 3.5).

A ply drop on a [0/45/-45/0] strip: the side after the drop is built from the side before
(``drop_mesh``), and the two sides' full decaying spectra are matched at the jump. Checks:
the matching is exact (residual at round-off), a jump to the same section has no end
effect, the decaying field carries no section force, a resin pocket (internal drop) solves,
and the field agrees with a 3D body made of the two prisms (slow).
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.jump import SectionJump, drop_mesh
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh
from anisotropic_section_model.thin_walled.section_analysis import T_RATE

PSI = 6894.757
GR_EP = SolidMaterial(20e6 * PSI, 2.1e6 * PSI, 2.1e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI,
                      0.21, 0.21, 0.21)
RESIN = SolidMaterial.isotropic(3.5e9, 0.35)
H, B = 1e-3, 8e-3
UNIT = np.array([1e3, 1.0, 1.0, 1e2, 1e2, 1.0])


def _strip(n_u=8, n_v=2, angles=(0, 45, -45, 0)):
    pats = [rectangle_patch(-B / 2, k * H, B, H, n_u, n_v, lambda u, v, a=a: (1, a, 0.0))
            for k, a in enumerate(angles)]
    return structured_mesh(pats, {1: GR_EP, 2: RESIN}, "Q8")


def _layer(mesh, k):
    return [e for e, c in enumerate(mesh.elements)
            if k * H - 1e-12 <= mesh.nodes[c][:, 1].min() and mesh.nodes[c][:, 1].max() <= (k + 1) * H + 1e-12]


@pytest.fixture(scope="module")
def surface_drop():
    before = _strip()
    after, node_map = drop_mesh(before, removed=_layer(before, 3))
    return SectionJump(SolidSectionAnalysis(before), SolidSectionAnalysis(after), node_map=node_map)


def _resultants(stresses):
    """``[N, M_y, M_z, V_y, V_z, T]`` of the axial tractions at the points (solid ``FORCES``)."""
    out = np.zeros(6)
    for p, w in stresses:
        s = p.stress
        out += w * np.array([s[0], s[0] * p.z, -s[0] * p.y, s[5], s[4], p.y * s[4] - p.z * s[5]])
    return out


def test_drop_mesh_keeps_the_shared_nodes_and_refuses_bad_input():
    before = _strip(4, 1)
    top = _layer(before, 3)
    after, node_map = drop_mesh(before, removed=top)
    assert len(after.elements) == len(before.elements) - len(top)
    assert np.array_equal(after.nodes, before.nodes[node_map])
    assert after.nodes[:, 1].max() == pytest.approx(3 * H)
    pocket, same = drop_mesh(before, pocket={e: (2, 0.0) for e in top})
    assert np.array_equal(same, np.arange(before.nodes.shape[0]))
    assert {pocket.material_ids[e] for e in top} == {2}
    with pytest.raises(ValueError):
        drop_mesh(before, removed=top[:1], pocket={top[0]: (2, 0.0)})
    with pytest.raises(ValueError):
        drop_mesh(before, removed=range(len(before.elements)))
    with pytest.raises(ValueError):
        drop_mesh(before, removed=[len(before.elements)])


def test_matching_is_exact_and_each_side_keeps_all_its_decaying_modes(surface_drop):
    j = surface_drop
    for side, sign in (("before", 1), ("after", -1)):
        lam = j.eigenvalues(side)
        n = (j.before if side == "before" else j.after).n_full
        assert lam.size == n - 6
        assert np.all(sign * lam.real > 0)
    for F in np.diag(UNIT):
        assert j.solve(F).residual < 1e-11


def test_a_jump_to_the_same_section_has_no_end_effect():
    mesh = _strip(4, 1)
    an = SolidSectionAnalysis(mesh)
    j = SectionJump(an, SolidSectionAnalysis(mesh), node_map=np.arange(mesh.nodes.shape[0]))
    r = j.solve(UNIT)
    assert np.abs(r.decaying_displacement(0.0, "before")).max() < 1e-12 * np.abs(an.nodal_warping(UNIT)).max()
    assert np.abs(r.decaying_displacement(0.0, "after")).max() < 1e-12 * np.abs(an.nodal_warping(UNIT)).max()


def test_the_decaying_field_carries_no_section_force(surface_drop):
    j = surface_drop
    F = np.array([1e3, 2.0, -1.0, 50.0, 80.0, 0.5])
    r = j.solve(F)
    for x, an in ((-2e-4, j.before), (3e-4, j.after)):
        pts = r.point_stresses(x)
        got = _resultants(zip(pts, (q.weight for q in an._points)))
        want = F + x * (T_RATE @ F)
        sv = an.point_stresses(want)
        assert np.max(np.abs(np.array([p.stress for p in pts]) - np.array([p.stress for p in sv]))) > 1e-2 * abs(F[0]) / B / H
        assert np.allclose(got[[0, 1, 2, 5]], want[[0, 1, 2, 5]], rtol=1e-8, atol=1e-8 * np.abs(want).max())


def test_decay_length_bounds_the_end_effect(surface_drop):
    r = surface_drop.solve(UNIT * np.array([1, 0, 0, 0, 0, 0]))
    for side, s in (("before", -1.0), ("after", 1.0)):
        d = r.decay_length(side, tol=1e-3)
        assert 0.0 < d < 20 * B
        at0 = np.linalg.norm(r.decaying_displacement(0.0, side))
        assert np.linalg.norm(r.decaying_displacement(s * d, side)) <= 1e-3 * at0 * (1 + 1e-9)


def test_an_internal_drop_with_a_resin_pocket_solves():
    before = _strip(6, 1)
    after, node_map = drop_mesh(before, pocket={e: (2, 0.0) for e in _layer(before, 1)})
    j = SectionJump(SolidSectionAnalysis(before), SolidSectionAnalysis(after), node_map=node_map)
    r = j.solve(UNIT * np.array([1, 0, 0, 0, 0, 0]))
    assert r.residual < 1e-11
    assert np.linalg.norm(r.a_before) > 0 and np.linalg.norm(r.a_after) > 0


def test_refusals():
    mesh = _strip(4, 1)
    an = SolidSectionAnalysis(mesh)
    ident = np.arange(mesh.nodes.shape[0])
    with pytest.raises(ValueError):
        SectionJump(an, an)
    with pytest.raises(ValueError):
        SectionJump(an, an, node_map=ident[:-1])
    with pytest.raises(ValueError):
        SectionJump(an, an, node_map=ident[::-1])
    with pytest.raises(NotImplementedError):
        SectionJump(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.1, 0.0)), an, node_map=ident)
    r = SectionJump(an, an, node_map=ident).solve(UNIT)
    with pytest.raises(ValueError):
        r.point_stresses(0.0)


def _body(j, F, length=0.2, h0=2e-5, ratio=1.06):
    """3D body of the two prisms: before for x < 0, after for x > 0, solved along x with
    linear elements graded from the jump; clamped at -length, loaded at +length by the after
    side's Saint-Venant traction."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    def stations():
        xs, h = [0.0], h0
        while xs[-1] < length:
            xs.append(xs[-1] + h)
            h *= ratio
        return np.array(xs)

    Bs, As = j._before, j._after
    nb, na = Bs.analysis.n_full, As.analysis.n_full
    xs = np.r_[-stations()[::-1], stations()[1:]]
    nm = np.full(As.analysis.mesh.nodes.shape[0], -1)
    nm[j._shared_after] = j._shared_before
    amap = (3 * nm[:, None] + np.arange(3)).ravel()
    off = np.cumsum([0] + [nb if x <= 0 else na for x in xs])
    rows, cols, vals = [], [], []
    g = 0.5 / np.sqrt(3.0)

    def dofs(e):
        before = xs[e + 1] <= 0
        return (off[e] + (np.arange(nb) if before else amap), off[e + 1] + np.arange(nb if before else na),
                Bs if before else As)

    for e in range(len(xs) - 1):
        h = xs[e + 1] - xs[e]
        d0, d1, S = dofs(e)
        n = S.E.shape[0]
        K = np.zeros((2 * n, 2 * n))
        for s in (0.5 - g, 0.5 + g):
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                for b in range(2):
                    K[a * n:(a + 1) * n, b * n:(b + 1) * n] += 0.5 * h * (
                        N[a] * N[b] * S.E + N[a] * dN[b] * S.Cx + dN[a] * N[b] * S.Cx.T + dN[a] * dN[b] * S.M)
        r, c = np.nonzero(K)
        d = np.r_[d0, d1]
        rows.append(d[r])
        cols.append(d[c])
        vals.append(K[r, c])
    N = off[-1]
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    f = np.zeros(N)
    f[off[-2]:] = As.saint_venant(F)[1]
    free = np.arange(nb, N)
    u = np.zeros(N)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])

    def stress(x):
        e = int(np.argmin(np.abs(0.5 * (xs[1:] + xs[:-1]) - x)))
        d0, d1, S = dofs(e)
        u0, u1 = u[d0], u[d1]
        gm, gp = 0.5 * (u0 + u1), (u1 - u0) / (xs[e + 1] - xs[e])
        return 0.5 * (xs[e] + xs[e + 1]), np.array([q.C @ (q.B @ gm[q.dofs] + q.Nx @ gp[q.dofs])
                                                     for q in S.analysis._points])
    return stress


@pytest.mark.slow
@pytest.mark.parametrize("F", [np.array([1e3, 0, 0, 0, 0, 0.0]), np.array([0, 1.0, 0, 0, 0, 0]),
                               np.array([0, 0, 0, 0, 0, 1.0])])
def test_the_jump_matches_a_3d_body_of_the_two_prisms(surface_drop, F):
    stress = _body(surface_drop, F)
    r = surface_drop.solve(F)
    for x in (-5e-3, -1e-3, -2e-4, 2e-4, 1e-3, 5e-3):
        xm, body = stress(x)
        jump = np.array([p.stress for p in r.point_stresses(xm)])
        assert np.abs(jump - body).max() < 2e-3 * np.abs(body).max()


def test_near_field_exposures_exceed_the_saint_venant_ones(surface_drop):
    from anisotropic_section_model.ply_failure import exposures, material_strength

    st = material_strength(1500e6, 1200e6, 50e6, 200e6, 70e6)
    F = np.array([2e4, 0, 0, 0, 0, 0.0])
    r = surface_drop.solve(F)
    near = r.exposures(-1e-4, st)["exposure"]
    sv = exposures(np.array([p.stress_material for p in surface_drop.before.point_stresses(F)]), st)["exposure"]
    assert near.shape == sv.shape
    assert near.max() > 1.05 * sv.max()
