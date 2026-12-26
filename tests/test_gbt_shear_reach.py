"""The GBT section's shear stiffness where walls sit off their reference line (R5 section 3.14, D6 GB-008).

A box with thick caps on the inner side of its lines: the webs reach between the caps, so they carry more
shear flow than the shear force spread over the lines' distance.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, _engine_gbt_section_derivative,
                                                                     _engine_section_derivative)

CARBON = card_from_constants(120e9, 8e9, 4.5e9, 0.3, 4.5e9, 3.0e9, rho=1600.0)
GLASS = card_from_constants(40e9, 10e9, 4e9, 0.3, 4e9, 3.0e9, rho=1900.0)
B, H, CAP, WEB = 0.6, 0.3, 0.03, 0.004


def _modes(offset=0.0, cap=CAP, web=WEB, angle=0.0, theory="kirchhoff"):
    """Box ``B`` by ``H`` between its lines; the caps' middle lies ``offset`` inside their lines."""
    points = {1: (-B / 2, -H / 2), 2: (B / 2, -H / 2), 3: (B / 2, H / 2), 4: (-B / 2, H / 2)}
    walls = [MidlineWall(i, i, i % 4 + 1, 1 if i in (1, 3) else 2) for i in range(1, 5)]
    geometry = MidlineGeometry(points, walls)
    inward = -np.sign(geometry.normal(walls[0])[1] * points[1][1])     # the caps' normals both point in or out
    laminates = {1: WallLaminate([make_ply(CARBON, cap, angle)], offset=inward * offset),
                 2: WallLaminate([make_ply(GLASS, web, 0.0)])}
    return CrossSectionModes(ThinWalledSectionAnalysis(geometry, laminates, hoop="restrained", n_sub=2), theory)


def _condensed(modes, n_modes, n_shear):
    """The 6 x 6 of a uniform state: every ``b`` and ``a`` free, their rates zero."""
    K, p = modes.stiffness(n_modes, n_shear), modes.n_warping(n_shear)
    o = 6 + 2 * p
    free = np.r_[6 + p:o, o + 2 * n_modes:o + 3 * n_modes]
    return K[:6, :6] - K[:6, free] @ np.linalg.solve(K[np.ix_(free, free)], K[free, :6])


@pytest.mark.parametrize("offset", [0.0, 0.5 * CAP, CAP, -0.5 * CAP])
@pytest.mark.parametrize("theory, n_modes, n_shear", [("kirchhoff", 0, 0), ("kirchhoff", 3, 2), ("mindlin", 3, 0)])
def test_a_uniform_state_gives_the_section_stiffness(theory, n_modes, n_shear, offset):
    """Without the shear reach the shear stiffness across the caps is 1.22 and 1.54 times the section's inward, 0.82 outward."""
    modes = _modes(offset, theory=theory)
    K = modes.analysis.stiffness
    d = np.sqrt(np.diag(K))
    np.testing.assert_allclose(_condensed(modes, n_modes, n_shear) / np.outer(d, d), K / np.outer(d, d), atol=5e-3)


def test_the_webs_carry_the_shear_force_over_the_distance_between_the_caps():
    """Thin webs, thick caps: the webs' shear flow is ``V`` over the caps' distance, not the lines'."""
    for offset in (0.0, 0.5 * CAP, CAP):
        reach = _modes(offset)._shear_reach[1, 1]
        assert reach == pytest.approx((H - 2.0 * offset) / H, rel=0.02)


@pytest.mark.parametrize("parameter, h", [(LayupParameter(1, 0, "thickness"), 1e-5), (LayupParameter(1, 0, "angle"), 0.02),
                                          (LayupParameter(2, 0, "thickness"), 1e-6)])
def test_layup_derivative_of_the_gbt_stiffness(parameter, h):
    """Against differences of rebuilt sections, with the caps' offset held."""
    name = "angle" if parameter.kind == "angle" else {1: "cap", 2: "web"}[parameter.laminate_id]
    at = {"cap": CAP, "web": WEB, "angle": 10.0}

    def rebuilt(s):
        return _modes(0.4 * CAP, **{**at, name: at[name] + s}).stiffness(0, 0)

    base = _modes(0.4 * CAP, angle=10.0)
    dK = _engine_gbt_section_derivative(base, _engine_section_derivative(base.analysis, parameter), 0, 0)[0]
    fd = (rebuilt(-2 * h) - 8 * rebuilt(-h) + 8 * rebuilt(h) - rebuilt(2 * h)) / (12 * h)
    np.testing.assert_allclose(dK[3:6, 3:6], fd[3:6, 3:6], atol=1e-5 * np.abs(fd[3:6, 3:6]).max())


def test_a_changing_twist_rate_bends_the_walls_about_the_axis_of_twist():
    """D6 GB-010: ``b'`` bends a wall by ``-r_n phi'``, with ``phi`` the twist rate the warping amplitudes stand for.
    The strains do not depend on where the section's axes are, and a shear force brings none."""
    base = _modes(0.5 * CAP, angle=10.0)
    an, points = base.analysis, base.analysis.section.points
    moved = CrossSectionModes(ThinWalledSectionAnalysis(
        MidlineGeometry({k: (y + 0.2, z - 0.1) for k, (y, z) in points.items()}, an.section.walls), an.laminates,
        hoop="restrained", n_sub=2))
    rows = []
    for m in (base, moved):
        q, turn = m._twist_carried
        flex = m.analysis.flexibility
        K, p = m.stiffness(0), m.n_warping(0)
        carried = -np.linalg.solve(K[6 + p:, 6 + p:], K[6 + p:, 3:6])             # b of a uniform beam strain
        phi = q @ m._check_warping(0) @ carried @ flex[3:6, 3:6]                  # per unit V_y, V_z, T
        assert phi[2] == pytest.approx(flex[5, 5], rel=1e-9)
        np.testing.assert_allclose(phi[:2], flex[5, 3:5], atol=1e-9 * flex[5, 5])
        Om = m._check_warping(0)
        rows.append([m._strain_map(g, m._check(0), Om)[0][2, 6:6 + p] @ carried @ flex[3:6, 5] for g in m.analysis._gauss_points])
    assert np.abs(rows[0]).max() > 0.0
    np.testing.assert_allclose(rows[0], rows[1], rtol=1e-7, atol=1e-9 * np.abs(rows[0]).max())


@pytest.mark.parametrize("parameter, h", [(LayupParameter(1, 0, "thickness"), 1e-5), (LayupParameter(3, 0, "thickness"), 1e-6),
                                          (LayupParameter(1, 0, "angle"), 0.02)])
def test_layup_derivative_of_the_axis_of_twist(monkeypatch, parameter, h):
    """Unequal webs and angled caps: the axis of twist, and the warpings that carry a twist, move with a ply."""
    from anisotropic_section_model.thin_walled import layup_sensitivity as ls

    def rebuilt(s):
        plies = {1: (CARBON, CAP, 10.0), 2: (GLASS, WEB, 0.0), 3: (GLASS, 3.0 * WEB, 0.0)}
        material, thickness, angle = plies[parameter.laminate_id]
        plies[parameter.laminate_id] = ((material, thickness, angle + s) if parameter.kind == "angle"
                                        else (material, thickness + s, angle))
        g = _modes().analysis.section
        walls = [MidlineWall(w.wall_id, w.start, w.end, {1: 1, 2: 2, 3: 1, 4: 3}[w.wall_id]) for w in g.walls]
        offsets = {1: 0.4 * CAP * np.sign(-g.normal(g.walls[0])[1] * g.points[1][1]), 2: 0.0, 3: 0.0}
        return CrossSectionModes(ThinWalledSectionAnalysis(
            MidlineGeometry(g.points, walls), {i: WallLaminate([make_ply(*p)], offset=offsets[i]) for i, p in plies.items()},
            hoop="restrained"))

    seen, derivative = [], ls._twist_carried_derivative
    monkeypatch.setattr(ls, "_twist_carried_derivative", lambda *a: seen.append(derivative(*a)) or seen[-1])
    base = rebuilt(0.0)
    _engine_gbt_section_derivative(base, _engine_section_derivative(base.analysis, parameter), 0, 0)
    values = [rebuilt(k * h)._twist_carried for k in (-2, -1, 1, 2)]
    for got, (a, b, c, d) in zip(seen[0], zip(*values)):
        fd = (a - 8 * b + 8 * c - d) / (12 * h)
        assert np.abs(fd).max() > 0.0
        np.testing.assert_allclose(got, fd, atol=1e-5 * np.abs(fd).max())
