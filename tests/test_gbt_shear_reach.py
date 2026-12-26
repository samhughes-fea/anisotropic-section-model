"""The GBT section's shear stiffness where walls sit off their reference line (R5 section 3.13, D6 GB-008).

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
