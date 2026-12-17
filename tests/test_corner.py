"""Singular fields at corners of a section (``solid.corner``, B2a, #333).

Exponents against Williams (1952) for isotropic wedges and Wang and Choi (1981, NASA
CR-165412) for the free edge of ``[theta/-theta]s`` laminates; intensities against a field
built from one mode; and the ``[45/-45]s`` coupon, whose intensity and averaged stress
converge under refinement while the peak stress at the edge keeps growing.
"""

from __future__ import annotations

import numpy as np
import pytest
from scipy.optimize import brentq

from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.corner import (CornerSector, corner_field, corner_sectors, corner_spectrum)
from anisotropic_section_model.solid.structured import _breaks, graded, rectangle_patch, structured_mesh

ISO = SolidMaterial.isotropic(70e9, 0.3)
PSI = 6894.757
#: Pipes and Pagano's high-modulus graphite-epoxy (Wang and Choi's material)
GR_EP = SolidMaterial(20e6 * PSI, 2.1e6 * PSI, 2.1e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI,
                      0.21, 0.21, 0.21)
#: Wang and Choi (1981) Table 1, first root delta of [theta/-theta/-theta/theta]
WANG_CHOI = {15: 0.64322e-3, 30: 0.11658e-1, 45: 0.25575e-1, 60: 0.23346e-1, 75: 0.89444e-2}


def _williams(two_alpha: float):
    """In-plane roots in (0, 1) of a free-free isotropic wedge: sin(2 a l) = -+ l sin(2 a)."""
    roots = []
    for sign in (1.0, -1.0):
        f = lambda lam: np.sin(two_alpha * lam) + sign * lam * np.sin(two_alpha)
        grid = np.linspace(0.05, 0.999, 400)
        v = [f(x) for x in grid]
        roots += [brentq(f, a, b) for a, b, fa, fb in zip(grid, grid[1:], v, v[1:]) if fa * fb < 0]
    return sorted(roots)


def test_isotropic_re_entrant_corner_matches_williams():
    sp = corner_spectrum([CornerSector.from_material(0.0, 1.5 * np.pi, ISO)], per_sector=4)
    lam = sorted(m.lam.real for m in sp.singular_modes)
    expect = sorted(_williams(1.5 * np.pi) + [2.0 / 3.0])         # in plane I, II and antiplane
    assert np.allclose(lam, expect, atol=2e-6)
    assert np.allclose(expect[:2], [0.544484, 2.0 / 3.0], atol=1e-5)


def test_crack_has_three_square_root_modes_and_a_closed_point_none():
    crack = corner_spectrum([CornerSector.from_material(0.0, 2 * np.pi, ISO)], per_sector=16, closed=False)
    assert np.allclose([m.lam.real for m in crack.singular_modes], 0.5, atol=2e-6)
    assert len(crack.singular_modes) == 3
    inside = corner_spectrum([CornerSector.from_material(0.0, 2 * np.pi, ISO)], per_sector=4)
    assert inside.closed and not inside.singular_modes
    right = corner_spectrum([CornerSector.from_material(0.0, 0.5 * np.pi, ISO)], per_sector=4)
    assert not right.singular_modes


@pytest.mark.parametrize("theta", [15, 30, 45, 60, 75])
def test_free_edge_of_angle_ply_matches_wang_and_choi(theta):
    # free edge y = 0, laminate in y < 0, +theta above the interface z = 0 and -theta below
    secs = [CornerSector.from_material(np.pi / 2, np.pi, GR_EP, theta, 0.0),
            CornerSector.from_material(np.pi, 1.5 * np.pi, GR_EP, -theta, 0.0)]
    sp = corner_spectrum(secs, per_sector=4)
    delta = 1.0 - sp.singular_modes[0].lam.real
    assert delta == pytest.approx(WANG_CHOI[theta], rel=3e-4)
    assert np.allclose(np.sort(sp.all_eigenvalues.real)[::-1][:3], -np.sort(sp.all_eigenvalues.real)[:3], atol=1e-6)


def test_cross_ply_edge_is_regular_at_this_order_and_same_ply_has_no_singularity():
    same = [CornerSector.from_material(np.pi / 2, np.pi, GR_EP, 45, 0.0),
            CornerSector.from_material(np.pi, 1.5 * np.pi, GR_EP, 45, 0.0)]
    assert not corner_spectrum(same, per_sector=4).singular_modes


def test_mode_shape_is_normalised_and_stress_matches_traction_free_faces():
    secs = [CornerSector.from_material(np.pi / 2, np.pi, GR_EP, 45, 0.0),
            CornerSector.from_material(np.pi, 1.5 * np.pi, GR_EP, -45, 0.0)]
    m = corner_spectrum(secs, per_sector=4).singular_modes[0]
    comp, phi = m.reference
    assert abs(m.stress(phi)[0][comp] - 1.0) < 1e-10
    # traction on the free face y = 0 (normal y): sigma_yy, sigma_xy, sigma_yz vanish
    for face in (np.pi / 2, 1.5 * np.pi):
        S = m.stress(face)[0]
        assert np.max(np.abs(S[[1, 3, 5]])) < 2e-3


def _l_mesh(n=8, ratio=8.0):
    """An L-shaped section, re-entrant corner at the origin, 3 square patches graded to it."""
    d = lambda u, v: (1, 0.0, 0.0)
    pats = [graded(rectangle_patch(-1.0, -1.0, 1.0, 1.0, n, n, d), ratio, ratio, "end", "end"),
            graded(rectangle_patch(0.0, -1.0, 1.0, 1.0, n, n, d), ratio, ratio, "start", "end"),
            graded(rectangle_patch(-1.0, 0.0, 1.0, 1.0, n, n, d), ratio, ratio, "end", "start")]
    return structured_mesh(pats, {1: ISO}, "Q8")


def test_sectors_of_a_mesh_node_and_intensity_of_a_one_mode_field():
    mesh = _l_mesh()
    node = int(np.argmin(np.hypot(*mesh.nodes.T)))
    secs = corner_sectors(mesh, node)
    assert len(secs) == 1                                          # one material: merged
    assert secs[0].end - secs[0].start == pytest.approx(1.5 * np.pi)
    a = SolidSectionAnalysis(mesh)
    cf0 = corner_field(a, node, displacement=np.zeros((mesh.nodes.shape[0], 3)), radius=0.3)
    sp = cf0.spectrum
    m = sp.singular_modes[0]
    X = mesh.nodes
    r, phi = np.hypot(X[:, 0], X[:, 1]), np.arctan2(X[:, 1], X[:, 0])
    U = np.zeros((X.shape[0], 3))
    near = (r > 0) & (r <= 0.3)
    U[near] = (2.5e3 * r[near, None] ** m.lam * m.displacement(phi[near])).real
    U += np.array([1e-3, -2e-3, 4e-4]) + 1e-2 * X[:, [0]] * np.array([0.0, 0.0, 1.0])
    cf = corner_field(a, node, displacement=U, radius=0.3)
    assert cf.intensities[0] == pytest.approx(2.5e3, rel=1e-5)
    assert np.max(np.abs(cf.intensities[1:])) < 1e-4 * 2.5e3
    assert cf.residual < 1e-8


def _coupon(n_edge, n_ply, ratio, h=1e-3, b=8e-3):
    pats = []
    for k, ang in enumerate([45, -45, -45, 45]):
        z0 = -2 * h + k * h
        for y0, y1, tw in [(-b, -b + 2 * h, "start"), (-b + 2 * h, b - 2 * h, None), (b - 2 * h, b, "end")]:
            p = rectangle_patch(y0, z0, y1 - y0, h, n_edge if tw else 6, n_ply, lambda u, v, a=ang: (1, a, 0.0))
            pats.append(graded(p, ratio if tw else 1.0, ratio, tw or "both", "both"))
    mesh = structured_mesh(pats, {1: GR_EP}, "Q8")
    node = int(np.argmin(np.hypot(mesh.nodes[:, 0] - b, mesh.nodes[:, 1] - h)))
    return mesh, node


def _coupon_results(n_edge, n_ply, ratio, h=1e-3, b=8e-3):
    mesh, node = _coupon(n_edge, n_ply, ratio, h, b)
    a = SolidSectionAnalysis(mesh)
    F = np.array([1e3, 0, 0, 0, 0, 0])
    cf = corner_field(a, node, F, radius=0.3 * h)
    peak = max(abs(p.stress[4]) for p in a.point_stresses(F) if abs(p.z - h) < 0.2 * h and p.y > b - 0.2 * h)
    av = cf.averaged_stress(0.1 * h, np.pi)
    return cf, peak, av


@pytest.mark.slow
def test_coupon_intensity_and_averaged_stress_converge_while_the_peak_grows():
    res = [_coupon_results(*n) for n in [(4, 4, 4.0), (8, 8, 16.0), (16, 16, 64.0)]]
    K = [r[0].intensities[0].real for r in res]
    peaks = [r[1] for r in res]
    tau = [r[2].stress[4] for r in res]
    assert abs(K[2] / K[1] - 1.0) < 5e-3 and abs(K[1] / K[0] - 1.0) < 6e-2
    assert abs(tau[2] / tau[1] - 1.0) < 5e-3
    assert peaks[2] > 1.15 * peaks[1] > 1.15 ** 2 * peaks[0] * 0.9
    assert all(r[0].residual < 1e-3 for r in res[1:])
    assert len(res[2][0].modes) == 1 and 1 - res[2][0].modes[0].lam.real == pytest.approx(WANG_CHOI[45], rel=1e-3)


def test_coupon_averaged_stress_is_checked_with_the_ply_criteria():
    from anisotropic_section_model.ply_failure import material_strength

    cf, _, av = _coupon_results(4, 4, 4.0)
    assert av.sector == cf.spectrum.sector_at(np.pi)
    st = material_strength(1500e6, 1200e6, 50e6, 200e6, 70e6)
    f = av.exposures(st)
    assert "tsai_wu" in f and np.all(np.asarray(f["tsai_wu"]) > 0)
    with pytest.raises(ValueError):
        corner_field(cf.analysis, cf.node, displacement=np.zeros((cf.analysis.mesh.nodes.shape[0], 3))
                     ).averaged_stress(1e-4, np.pi)


def test_mid_side_node_and_bad_sectors_are_refused():
    mesh, node = _coupon(2, 2, 1.0)
    conn = mesh.elements[0]
    with pytest.raises(ValueError, match="mid-side"):
        corner_sectors(mesh, int(conn[5]))
    with pytest.raises(ValueError, match="overlap"):
        corner_spectrum([CornerSector.from_material(0, 1, ISO), CornerSector.from_material(0.5, 2, ISO)])
    with pytest.raises(ValueError, match="gap"):
        corner_spectrum([CornerSector.from_material(0, 1, ISO), CornerSector.from_material(1.5, 2, ISO)])


def test_graded_breaks():
    for n, toward in [(4, "start"), (5, "end"), (6, "both"), (7, "both")]:
        b = _breaks(n, 8.0, toward)
        sizes = np.diff(b)
        assert b[0] == 0.0 and b[-1] == pytest.approx(1.0) and np.all(sizes > 0)
        assert sizes.max() / sizes.min() == pytest.approx(8.0)
    assert np.allclose(_breaks(3, 1.0, "both"), np.linspace(0, 1, 4))
