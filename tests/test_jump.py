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


# ---------------------------------------------------------------------------------------- #
# Part 2: the delamination release, the ply-end corner, a web end
# ---------------------------------------------------------------------------------------- #
def _graded_strip(n_u, n_v, ratio, material=GR_EP, angles=(0, 45, -45, 0)):
    """The strip graded through the thickness toward the top ply's lower face (z = 3 H)."""
    from anisotropic_section_model.solid.structured import graded

    pats = []
    for k, a in enumerate(angles):
        toward = "end" if k == 2 else ("start" if k == 3 else "both")
        p = rectangle_patch(-B / 2, k * H, B, H, n_u, n_v, lambda u, v, a=a: (1, a, 0.0))
        pats.append(graded(p, 1.0, ratio if k >= 2 else 1.0, "both", toward))
    return structured_mesh(pats, {1: material}, "Q8")


def _ply_end(mesh, forces=np.array([1e3, 0, 0, 0, 0, 0.0])):
    from anisotropic_section_model.solid.jump import ply_end_field

    after, node_map = drop_mesh(mesh, removed=_layer(mesh, 3))
    r = SectionJump(SolidSectionAnalysis(mesh), SolidSectionAnalysis(after), node_map=node_map).solve(forces)
    node = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] - 3 * H)))
    return ply_end_field(r, node, radius=0.3 * H)


def test_ply_end_of_one_isotropic_material_is_williams_re_entrant_corner():
    iso = SolidMaterial.isotropic(70e9, 0.3)
    f = _ply_end(_graded_strip(4, 2, 4.0, material=iso))
    lams = sorted(m.lam.real for m in f.modes)
    assert np.allclose(lams, [0.544484, 2.0 / 3.0, 0.908529], atol=2e-5)      # Williams (1952), 270 degrees
    assert np.allclose(f.frame, [[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    assert f.residual < 1e-2


def test_refusals_of_part_two():
    from anisotropic_section_model.solid.jump import delamination_release, interface_length, ply_end_field

    mesh = _strip(4, 1)
    an = SolidSectionAnalysis(mesh)
    ident = np.arange(mesh.nodes.shape[0])
    with pytest.raises(ValueError):
        interface_length(mesh, range(len(mesh.elements)))
    with pytest.raises(ValueError):
        delamination_release(an, _layer(mesh, 3), UNIT, width=0.0)
    r = SectionJump(an, an, node_map=ident).solve(UNIT)
    with pytest.raises(ValueError):
        ply_end_field(r, 0)                    # nothing is dropped at a jump to the same section


def test_interface_length_is_the_front_of_the_freed_plies():
    from anisotropic_section_model.solid.jump import interface_length

    mesh = _strip(4, 2)
    assert interface_length(mesh, _layer(mesh, 3)) == pytest.approx(B, rel=1e-12)
    assert interface_length(mesh, _layer(mesh, 3) + _layer(mesh, 0)) == pytest.approx(2 * B, rel=1e-12)
    assert interface_length(mesh, _layer(mesh, 1)) == pytest.approx(2 * B, rel=1e-12)


def _box():
    """A 40 x 20 mm aluminium box, 2 mm walls, conforming at the corners."""
    iso = SolidMaterial.isotropic(70e9, 0.3)
    b, h, t = 0.04, 0.02, 0.002

    def d(u, v):
        return (1, 0.0, 0.0)

    pats = [rectangle_patch(-b / 2, h / 2 - t, t, t, 1, 1, d), rectangle_patch(-b / 2 + t, h / 2 - t, b - 2 * t, t, 8, 1, d),
            rectangle_patch(b / 2 - t, h / 2 - t, t, t, 1, 1, d), rectangle_patch(-b / 2, -h / 2, t, t, 1, 1, d),
            rectangle_patch(-b / 2 + t, -h / 2, b - 2 * t, t, 8, 1, d), rectangle_patch(b / 2 - t, -h / 2, t, t, 1, 1, d),
            rectangle_patch(-b / 2, -h / 2 + t, t, h - 2 * t, 4, 1, d),
            rectangle_patch(b / 2 - t, -h / 2 + t, t, h - 2 * t, 4, 1, d)]
    mesh = structured_mesh(pats, {1: iso}, "Q8")
    web = [e for e, c in enumerate(mesh.elements)
           if mesh.nodes[c][:, 0].min() >= b / 2 - t - 1e-12 and np.abs(mesh.nodes[c][:, 1]).max() <= h / 2 - t + 1e-12]
    return mesh, web


@pytest.mark.slow
def test_a_web_end_in_torsion():
    """A box whose web stops: the closed section's shear flow has to turn into the open
    channel's warping torsion, so the stresses next to the web end are tens of times the
    Saint-Venant ones, and the open channel's end effect reaches further."""
    mesh, web = _box()
    after, node_map = drop_mesh(mesh, removed=web)
    B_, A_ = SolidSectionAnalysis(mesh), SolidSectionAnalysis(after)
    F = np.array([0, 0, 0, 0, 0, 10.0])
    r0 = SectionJump(B_, A_, node_map=node_map).solve(F)
    sv = np.abs(np.array([p.stress for p in B_.point_stresses(F)])).max()
    near = np.abs(np.array([p.stress for p in r0.point_stresses(-1e-3)])).max()
    assert near > 20 * sv
    assert r0.residual < 1e-8
    assert r0.decay_length("after") > 2 * r0.decay_length("before")          # the open channel's warping reaches further
    far = np.array([p.stress for p in r0.point_stresses(3 * r0.decay_length("after"))])
    sv_after = np.array([p.stress for p in A_.point_stresses(F + 3 * r0.decay_length("after") * (T_RATE @ F))])
    assert np.abs(far - sv_after).max() < 1e-2 * np.abs(sv_after).max()


@pytest.mark.slow
def test_ply_end_intensity_converges_on_graded_meshes():
    K = [_ply_end(_graded_strip(4, n, ratio)).intensities[0].real for n, ratio in ((8, 16.0), (12, 32.0))]
    lam = _ply_end(_graded_strip(4, 2, 1.0)).modes[0].lam.real
    assert 0.5 < lam < 0.55                                       # near a crack's square root
    assert abs(K[1] - K[0]) < 0.02 * abs(K[1])


def _delamination_body(mesh, plies, forces, a, length=0.15, h=1e-4, ratio=1.08):
    """``1/2 f.u`` of a 3D body of fixed length: the section ``mesh`` clamped at
    ``-length``, the ``plies`` delaminated over ``-a < x < 0`` (their interface nodes doubled),
    dropped after ``x = 0`` and loaded at ``+length`` by the Saint-Venant traction there."""
    import dataclasses

    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    from anisotropic_section_model.solid.jump import _Side

    after, nm = drop_mesh(mesh, removed=plies)
    ply_nodes = np.unique(np.concatenate([mesh.elements[e] for e in plies]))
    rest = np.unique(np.concatenate([c for e, c in enumerate(mesh.elements) if e not in set(plies)]))
    iface = np.intersect1d(ply_nodes, rest)
    nB = mesh.nodes.shape[0]
    dup = {int(i): nB + k for k, i in enumerate(iface)}
    cracked = dataclasses.replace(mesh, nodes=np.vstack([mesh.nodes, mesh.nodes[iface]]),
                                  elements=[np.array([dup.get(int(i), int(i)) for i in c]) if e in set(plies) else c
                                            for e, c in enumerate(mesh.elements)])
    sides = {"B": _Side(SolidSectionAnalysis(mesh), 1), "C": _Side(SolidSectionAnalysis(cracked), 1),
             "A": _Side(SolidSectionAnalysis(after), -1)}
    size = {"B": nB, "C": cracked.nodes.shape[0], "A": after.nodes.shape[0]}
    c_to_b = np.r_[np.arange(nB), iface]

    def graded(x0, x1):
        xs, hh = [x0], h
        while abs(xs[-1] - x0) < abs(x1 - x0):
            xs.append(xs[-1] + np.sign(x1 - x0) * hh)
            hh *= ratio
        xs[-1] = x1
        return xs

    left, mid, right = graded(-a, -length)[::-1], list(np.linspace(-a, 0, int(round(a / h)) + 1)), graded(0, length)
    xs = np.array(left[:-1] + mid + right[1:])
    i_tip, i_0 = len(left) - 1, len(left) + len(mid) - 2
    kind = ["B" if i <= i_tip else ("C" if i <= i_0 else "A") for i in range(xs.size)]
    off = np.cumsum([0] + [3 * size[k] for k in kind])
    g = 0.5 / np.sqrt(3.0)
    rows, cols, vals = [], [], []
    for e in range(xs.size - 1):
        k0, k1 = kind[e], kind[e + 1]
        S = sides[k1]
        i0 = {("B", "C"): c_to_b, ("C", "A"): nm}.get((k0, k1), np.arange(size[k1]))
        d = np.r_[off[e] + (3 * i0[:, None] + np.arange(3)).ravel(), off[e + 1] + np.arange(3 * size[k1])]
        hx = xs[e + 1] - xs[e]
        E, C, M = S.E, S.Cx, S.M
        for s in (0.5 - g, 0.5 + g):
            N, dN = (1 - s, s), (-1 / hx, 1 / hx)
            K = sp.bmat([[0.5 * hx * (N[p] * N[q] * E + N[p] * dN[q] * C + dN[p] * N[q] * C.T + dN[p] * dN[q] * M)
                          for q in range(2)] for p in range(2)]).tocoo()
            rows.append(d[K.row])
            cols.append(d[K.col])
            vals.append(K.data)
    n = off[-1]
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    f = np.zeros(n)
    f[off[-2]:] = sides["A"].saint_venant(forces)[1]
    free = np.arange(3 * nB, n)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free], permc_spec="MMD_AT_PLUS_A")
    return 0.5 * f @ u


@pytest.mark.slow
def test_delamination_release_is_where_a_growing_delamination_in_a_3d_body_goes():
    """Both outer 0 plies of a centred strip drop and delaminate: in a 3D body the release
    rate rises with the delamination's length to the steady value."""
    import dataclasses

    from anisotropic_section_model.solid.jump import delamination_release

    mesh = _strip(4, 1)
    mesh = dataclasses.replace(mesh, nodes=mesh.nodes - np.array([0.0, 2 * H]))
    plies = [e for e, c in enumerate(mesh.elements) if np.abs(mesh.nodes[c][:, 1]).min() >= H - 1e-12]
    F = np.array([1e3, 0, 0, 0, 0, 0.0])
    d = delamination_release(SolidSectionAnalysis(mesh), plies, F)
    assert d.width == pytest.approx(2 * B)
    h = 1e-4
    G = {a: (_delamination_body(mesh, plies, F, a + h) - _delamination_body(mesh, plies, F, a)) / h / d.width
         for a in (5e-4, 3.2e-2)}
    assert G[5e-4] < 0.95 * d.rate
    assert G[3.2e-2] == pytest.approx(d.rate, rel=2e-3)
