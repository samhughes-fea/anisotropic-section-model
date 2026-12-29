"""The clamps of open sections with caps of angled plies (D6 GB-029).

- With all shear-lag modes a channel and an I-beam twist as laminated folded plates (code to code, ``benchmarks/gbt_angled_caps``).
- ``SectionAnalysis.from_thin_walled`` warns where the shear-lag modes asked for are too few, and only there.
"""

from __future__ import annotations

import warnings

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
#: points and walls (start, end, laminate): laminate 1 on the caps, 2 on the webs
SHAPES = {"channel": ({1: (0.1, -0.06), 2: (0.0, -0.06), 3: (0.0, 0.06), 4: (0.1, 0.06)}, [(1, 2, 1), (2, 3, 2), (3, 4, 1)]),
          "I": ({1: (-0.05, -0.1), 2: (0.0, -0.1), 3: (0.05, -0.1), 4: (-0.05, 0.1), 5: (0.0, 0.1), 6: (0.05, 0.1)},
                [(1, 2, 1), (2, 3, 1), (4, 5, 1), (5, 6, 1), (2, 5, 2)]),
          "box": ({1: (-0.1, -0.06), 2: (0.1, -0.06), 3: (0.1, 0.06), 4: (-0.1, 0.06)}, [(1, 2, 1), (2, 3, 2), (3, 4, 1), (4, 1, 2)])}
BALANCED = [45.0, -45.0, 0.0, 0.0, -45.0, 45.0]


def _analysis(shape, caps, web, n_sub=1):
    points, walls = SHAPES[shape]
    laminates = {i: WallLaminate([make_ply(CARBON, 4e-3 / len(plies), a) for a in plies]) for i, plies in ((1, caps), (2, web))}
    return ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(k, *w) for k, w in enumerate(walls, 1)]), laminates,
                                     hoop="restrained", n_sub=n_sub)


def _twist(analysis, n_shear, length=1.5, n=48):
    """Twist per unit torque of a beam with its warping held at both ends; elements integrated at their middle, so that they do not lock."""
    K = SectionAnalysis.from_thin_walled(analysis, gbt=True, gbt_shear_modes=n_shear).gbt_stiffness
    p, h = (len(K) - 6) // 2, length / n
    A, B = np.zeros(((n + 1) * (6 + p),) * 2), np.zeros((6 + 2 * p, 2 * (6 + p)))
    for o, D in ((0, -1.0 / h), (6 + p, 1.0 / h)):
        B[:6, o:o + 6] = D * np.eye(6)
        B[0, o + 4], B[1, o + 3] = -0.5, 0.5
        B[6:6 + p, o + 6:o + 6 + p], B[6 + p:, o + 6:o + 6 + p] = D * np.eye(p), 0.5 * np.eye(p)
    for e in range(n):
        s = slice(e * (6 + p), (e + 2) * (6 + p))
        A[s, s] += h * B.T @ K @ B
    free = np.arange(6 + p, len(A) - p)
    return np.linalg.inv(A[np.ix_(free, free)])[-1, -1]


#: shape, web, the plates' twist per unit torque [rad/(N m)] and what GBT without shear-lag modes makes of it
PLATES = [("channel", BALANCED, 1.792e-3, 0.76), ("channel", [45.0, -45.0, 0.01, 0.0, -45.0, 45.0], 1.792e-3, 0.98),
          ("channel", [0.0], 1.656e-3, 0.76), ("I", [0.0], 1.531e-3, 0.53)]


@pytest.mark.parametrize("shape, web, plates, few", PLATES)
@pytest.mark.filterwarnings("ignore:.*GB-029")
def test_all_shear_lag_modes_twist_as_laminated_plates(shape, web, plates, few):
    """Caps of [30]. Tolerance 1 %: the plates' strips, eight to a wall, warp linearly, and twice as many are 0.6 % softer.
    ``few`` holds the open fault: it changes when the default does."""
    an = _analysis(shape, [30.0], web)
    assert _twist(an, CrossSectionModes(an).n_shear_modes) == pytest.approx(plates, rel=0.01)
    assert _twist(an, 0) / plates == pytest.approx(few, abs=0.01)


@pytest.mark.parametrize("n_sub", [1, 2])
@pytest.mark.parametrize("shape, web", [("channel", BALANCED), ("channel", [0.0]), ("I", [0.0])])
def test_too_few_shear_lag_modes_warn(shape, web, n_sub):
    an = _analysis(shape, [30.0], web, n_sub)
    every = CrossSectionModes(an).n_shear_modes
    with pytest.warns(UserWarning, match=f"GB-029.*all {every} shear-lag modes"):
        SectionAnalysis.from_thin_walled(an, gbt=True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        SectionAnalysis.from_thin_walled(an, gbt=True, gbt_shear_modes=every)
        SectionAnalysis.from_thin_walled(an)                       # no GBT, no check


@pytest.mark.parametrize("caps, web", [([0.0], [0.0]), (BALANCED, BALANCED), ([0.0], [45.0, -45.0]), ([20.0, -45.0, 0.0, 0.0], BALANCED)])
@pytest.mark.parametrize("shape", sorted(SHAPES))
def test_harmless_sections_stay_quiet(shape, caps, web):
    """On these a 1.5 m beam twists within 3 % of one with all shear-lag modes, held at both ends."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        SectionAnalysis.from_thin_walled(_analysis(shape, caps, web), gbt=True)


def test_the_excess_is_that_of_all_shear_lag_modes():
    """The length that a clamp takes out of the twist, seen on long beams, where the ends do not meet: the check's one field
    against all shear-lag modes. Tolerance 5 %, the check's own."""
    an = _analysis("I", [30.0], [0.0])
    modes = CrossSectionModes(an)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        few, every = ([_twist(an, k, length, 200) for length in (12.0, 16.0)] for k in (0, modes.n_shear_modes))
    lost = (every[0] - few[0]) / ((every[1] - every[0]) / 4.0) / 2.0              # per clamp
    assert modes.clamp_excess() * np.hypot(0.1, 0.2) == pytest.approx(lost, rel=0.05)
