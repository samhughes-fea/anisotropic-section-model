"""2D GBT modes: the hoop membrane force of the warping is released per wall station."""

from __future__ import annotations

import numpy as np
import pytest

from laminate_constitutive_model import Ply
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.solid.from_geometry import write_section_mesh_2d
from anisotropic_section_model.solid.mesh import SectionMesh, parse_section_mesh_2d
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants

N_MODES = 4


def _box(nu: float, plies: int = 1):
    E = 70e9
    G = E / (2.0 * (1.0 + nu))
    mat = card_from_constants(E1=E, E2=E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
    b, h = 0.3, 0.12
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    lams = {1: WallLaminate([Ply(mat, 2e-3 / plies, 0.0) for _ in range(plies)])}
    return MidlineGeometry(pts, walls), lams


def _mesh(nu: float, **kw) -> SectionMesh:
    sec, lams = _box(nu, kw.pop("plies", 1))
    return SectionMesh.from_thin_walled(sec, lams, **kw)


def _modes(mesh: SectionMesh) -> SolidCrossSectionModes:
    return SolidCrossSectionModes(SolidSectionAnalysis(mesh), max_modes=N_MODES)


def _pair(mesh: SectionMesh):
    """Modes of ``mesh`` with and without its stations, on the same mode basis (a box has
    repeated eigenvalues, so two solves can return different bases)."""
    sm = _modes(mesh)
    sm0 = SolidCrossSectionModes(sm.analysis, max_modes=N_MODES)
    sm0.__dict__.update(_modes=sm._modes, _warping=sm._warping, _hoop={})
    return sm, sm0


def test_stations_are_columns_across_the_wall():
    m = _mesh(0.3, elements_along=6, rows_per_ply=2, plies=2)
    assert m.stations is not None and len(m.stations) == len(m.elements)
    ids = sorted(set(m.stations))
    assert ids == list(range(4 * 6))
    for st in ids:
        els = [e for e, s in enumerate(m.stations) if s == st]
        assert len(els) == 2 * 2                                   # every row of every ply
        assert len({m.alpha[e] for e in els}) == 1


def test_stations_survive_the_mesh_file(tmp_path):
    m = _mesh(0.3, elements_along=4)
    path = tmp_path / "section_mesh_2d.txt"
    write_section_mesh_2d(str(path), {1: m})
    assert "[Section_Element_Station]" in path.read_text()
    back = parse_section_mesh_2d(str(path), {})[1]
    assert back.stations == m.stations


def test_hoop_force_is_zero_at_every_station():
    m = _mesh(0.3, elements_along=6, rows_per_ply=2)
    sm = _modes(m)
    an = sm.analysis
    P = sm.n_sv_warping
    cols = list(range(6, 6 + P)) + list(range(6 + 2 * P, 6 + 2 * P + N_MODES))     # b' and a''
    force, scale = {}, {}
    for p in an._points:
        H = sm.strain_map(p, N_MODES)[:, cols]
        n, t = sm._wall_strains(p.element)
        sig = p.C @ H
        np.testing.assert_allclose(n @ sig, 0.0, atol=1e-6 * np.abs(sig).max())       # sigma_nn = 0
        st = m.stations[p.element]
        force[st] = force.get(st, 0.0) + p.weight * (t @ sig)                 # N_ss
        scale[st] = scale.get(st, 0.0) + p.weight * np.abs(sig[0])            # |N_xx|
    for st in set(m.stations):
        np.testing.assert_allclose(force[st], 0.0, atol=1e-9 * scale[st].max())


def test_no_change_without_poisson():
    m = _mesh(0.0, elements_along=6)
    sm, sm0 = _pair(m)
    K, K0 = sm.stiffness(N_MODES), sm0.stiffness(N_MODES)
    np.testing.assert_allclose(K, K0, rtol=1e-9, atol=1e-9 * np.abs(K0).max())


def test_release_softens_only_the_warping_strains():
    m = _mesh(0.3, elements_along=6)
    sm, sm0 = _pair(m)
    K, K0 = sm.stiffness(N_MODES), sm0.stiffness(N_MODES)
    P = sm.n_sv_warping
    np.testing.assert_allclose(K[:6, :6], K0[:6, :6], rtol=1e-10)               # beam strains untouched
    b1 = np.arange(6, 6 + P)
    a2 = np.arange(6 + 2 * P, 6 + 2 * P + N_MODES)
    for idx in (b1, a2):
        d, d0 = np.diag(K)[idx], np.diag(K0)[idx]
        assert np.all(d <= d0 * (1.0 + 1e-10))
    # membrane-dominated distortion: up to the plane-stress factor 1 - nu^2 softer
    ratio = np.diag(K)[a2] / np.diag(K0)[a2]
    assert ratio.min() == pytest.approx(1.0 - 0.3 ** 2, abs=0.02)


@pytest.mark.parametrize("t, n", [(2e-3, 24), (4e-3, 24)])
def test_restrained_warping_bends_a_mitred_channel_as_plate_theory_says(t, n):
    """Where the twist rate changes, the flanges stretch along the beam by ``omega theta''`` and narrow by
    Poisson's ratio times that. The strain varies along each wall, which curves the wall in its own plane,
    and the web and flanges turn against each other. By hand, with ``e`` the shear centre's distance from the
    web: ``-nu (0.15 b^2 + e b / 2 + h^2 / 10) theta''``, whatever the thickness. The station lines lean towards
    the mitred corners; with one hoop strain per station that bent the walls 1.59 times too much (D6 GB-024).
    The reference is thin-wall theory, so 2 % is left for the walls' thickness (4 % of their length)."""
    b, h, nu = 0.10, 0.12, 0.3
    pts = {1: (b / 2, -h / 2), 2: (-b / 2, -h / 2), 3: (-b / 2, h / 2), 4: (b / 2, h / 2)}
    geometry = MidlineGeometry(pts, [MidlineWall(i, i, i + 1, 1) for i in (1, 2, 3)])
    mesh = SectionMesh.from_thin_walled(geometry, {1: WallLaminate.isotropic(70e9, nu, t)}, elements_along=n)
    sm = SolidCrossSectionModes(SolidSectionAnalysis(mesh), max_modes=8)
    y, z = mesh.nodes.T
    e = 3 * b * b / (6 * b + h)
    top, bottom = (np.abs(z - s * h / 2) < 1e-9 for s in (1, -1))
    web = np.abs(y + b / 2) < 1e-9
    top, bottom, web = top & (y > -b / 2), bottom & (y > -b / 2), web & (np.abs(z) < h / 2)
    omega = np.where(web, -e * z, np.sign(z) * h / 2 * (y + b / 2 - e))
    mid = top | bottom | web
    Om, D, _, _ = sm._fields(8)
    P = Om.shape[1]
    fit = np.linalg.lstsq(np.column_stack([Om[0::3], np.ones(len(y)), y, z])[mid], omega[mid], rcond=None)[0]
    K, a = sm.stiffness(8), slice(6 + 2 * P + 16, None)
    motion = D @ -np.linalg.solve(K[a, a], K[a, 6:6 + P] @ fit[:P])
    turn = [np.polyfit(y[f], motion[2::3][f], 1)[0] for f in (top, bottom)]
    against_web = np.mean(turn) + np.polyfit(z[web], motion[1::3][web], 1)[0]
    assert against_web == pytest.approx(-nu * (0.15 * b * b + 0.5 * e * b + 0.1 * h * h), rel=0.02)
