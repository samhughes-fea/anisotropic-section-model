# tests/test_wall_buckling.py
"""Local buckling of a section's walls by finite strips (R19)."""

import numpy as np
import pytest
import scipy.linalg as sla
from laminate_constitutive_model import FSDTModel

from anisotropic_section_model.thin_walled import (
    MidlineGeometry,
    MidlineWall,
    ThinWalledSectionAnalysis,
    WallLaminate,
    card_from_constants,
    make_ply,
)
from anisotropic_section_model.thin_walled.wall_buckling import Strips, core_shear, wall_buckling

E, NU = 70e9, 0.3
B, T = 0.3, 0.002
CARBON = card_from_constants(140e9, 9e9, 5e9, 0.3, 5e9, 3e9, 1600.0)
FOAM = card_from_constants(60e6, 60e6, 23e6, 0.3, 23e6, 23e6, 60.0)
GLASS = card_from_constants(40e9, 12e9, 4e9, 0.28, 4e9, 4e9, 1900.0)


def _wall(lam):
    return lam.ABD(), core_shear(lam)


def _plate(C, H, force, m=6, clamped=False, b=B, springs=None):
    held = np.zeros((m + 1, 5), bool)
    held[[0, -1], 1] = True                       # the wall runs along z, so its normal is -y
    if clamped:
        held[[0, -1], 3:] = True
    nodes = np.column_stack([np.zeros(m + 1), np.linspace(0.0, b, m + 1)])
    return Strips(nodes, [(i, i + 1) for i in range(m)], [C] * m, [H] * m, [force] * m, held, springs)


def _unit(lam, b=B):
    return np.pi**2 * lam.D()[0, 0] / b**2


@pytest.mark.parametrize("force, clamped, k", [((-1, 0, 0), False, 4.00), ((-1, 0, 0), True, 6.97),
                                               ((0, 0, 1), False, 5.34), ((0, 0, 1), True, 8.98)])
def test_long_isotropic_plates(force, clamped, k):
    # 0.5 %: the coefficients are rounded to 0.1 %, and the plate shears a little at b / t = 150
    lam = WallLaminate.isotropic(E, NU, T)
    found = _plate(*_wall(lam), force, m=8, clamped=clamped).lowest(5 * B, 0.2 * B)
    assert found.load_factor / _unit(lam) == pytest.approx(k, rel=5e-3)
    assert not found.at_longest and not found.at_shortest


def test_strips_converge_from_above():
    lam = WallLaminate.isotropic(E, NU, T)
    k = [_plate(*_wall(lam), (0, 0, 1), m=m).load_factor(1.25 * B) for m in (2, 4, 8, 16)]
    assert k[0] > k[1] > k[2] > k[3]
    assert (k[0] - k[1]) / (k[1] - k[2]) > 8 and (k[1] - k[2]) / (k[2] - k[3]) > 8     # fourth order: 16


def test_orthotropic_plate_in_compression():
    lam = WallLaminate([make_ply(CARBON, 2e-4, a) for a in (0, 90, 90, 0)])
    D = lam.D()
    exact = 2 * np.pi**2 / B**2 * (np.sqrt(D[0, 0] * D[1, 1]) + D[0, 1] + 2 * D[2, 2])
    assert _plate(*_wall(lam), (-1, 0, 0)).lowest(5 * B, 0.2 * B).load_factor == pytest.approx(exact, rel=2e-3)


def test_plate_on_springs():
    lam = WallLaminate.isotropic(E, NU, T)
    unit, a = _unit(lam), np.linspace(0.05, 2, 20001) * B
    k = 20 * np.pi**2 * unit / B**2
    exact = np.min((B / a + a / B) ** 2 + k * (a / np.pi) ** 2 / unit)
    for springs in ([k] * 6, lambda half_wave: k):
        found = _plate(*_wall(lam), (-1, 0, 0), springs=springs).lowest(5 * B, 0.05 * B)
        assert found.load_factor / unit == pytest.approx(exact, rel=5e-3)


@pytest.mark.parametrize("core", [0.01, 0.04])
def test_sandwich_wall_shears_in_its_core(core):
    # exact for a long simply supported plate, equal in all directions: N k^2 = D K^2 / (1 + D K / S), K = k^2 + (pi / b)^2
    face = card_from_constants(E, E, E / 2 / (1 + NU), NU, E / 2 / (1 + NU), E / 2 / (1 + NU), 2700.0)
    lam = WallLaminate([make_ply(face, 1e-3, 0), make_ply(FOAM, core, 0), make_ply(face, 1e-3, 0)])
    C, H = _wall(lam)
    D, S = C[3, 3], H[0, 0]
    assert S == pytest.approx(23e6 * (core + 1e-3) ** 2 / core, rel=0.03)            # G_c d^2 / t_c
    a = np.geomspace(0.02, 2, 20001)
    K = (np.pi / a) ** 2 + (np.pi / B) ** 2
    exact = D * K**2 / (1 + D * K / S) * (a / np.pi) ** 2
    found = _plate(C, H, (-1, 0, 0)).lowest(2.0, 0.02)
    assert found.load_factor == pytest.approx(exact.min(), rel=2e-3)
    thin = np.min(D * K**2 * (a / np.pi) ** 2)
    assert thin > 1.5 * found.load_factor                                             # what thin plates would say
    rough = FSDTModel(5.0 / 6.0).transverse_shear_matrix(lam.laminate)
    assert rough[0, 0] > 5 * S                                                        # and the usual 5/6


def _ritz(D, force, a, b=B, n=14):
    """Lowest load factor of a long simply supported symmetric plate: thin plate theory, polynomials across the width.

    Converged: 10 and 14 terms agree to 1e-5. (Sines are not a reference here: with D26 they are 0.6 % high at 96 terms.)"""
    k = np.pi / a
    x, wt = np.polynomial.legendre.leggauss(40)
    P = np.polynomial.Polynomial
    shapes = [P([1, 0, -1]) * np.polynomial.Legendre.basis(j).convert(kind=P) for j in range(n)]
    W, W1, W2 = (np.sqrt(wt)[:, None] * (2 / b) ** d * np.array([p.deriv(d)(x) if d else p(x) for p in shapes]).T for d in range(3))
    curv = np.stack([k**2 * W, -W2 + 0j, -2j * k * W1])                               # -(w_xx, w_yy, 2 w_xy)
    K = np.einsum("agi,ab,bgj->ij", curv.conj(), D, curv, optimize=True)
    wx = 1j * k * W
    G = force[0] * wx.conj().T @ wx + force[1] * W1.T @ W1 + force[2] * (wx.conj().T @ W1 + W1.T @ wx)
    return 1.0 / sla.eigh(-G, K, eigvals_only=True)[-1]


@pytest.mark.parametrize("force", [(0, 0, 1), (0, 0, -1), (-1, 0, 1), (-1, 0, -1), (-1, -0.2, 0.5)])
def test_bend_twist_coupling_under_combined_load(force):
    # D16 / (D11^3 D22)^(1/4) = 0.75. 0.2 %: the strips' walls also shear a little (0.02 % is left with 100 times the shear stiffness)
    lam = WallLaminate([make_ply(CARBON, 2.5e-4, a) for a in (45, 45, 45, 45)])
    C, H = _wall(lam)
    strips = _plate(C, H, force, m=8)
    for a in (0.6 * B, B, 1.6 * B):
        assert strips.load_factor(a) == pytest.approx(_ritz(C[3:, 3:], force, a), rel=2e-3)


def test_shear_direction_counts_only_with_coupling():
    for angles, same in (((0, 90, 90, 0), True), ((45, 45, 45, 45), False)):
        C, H = _wall(WallLaminate([make_ply(CARBON, 2.5e-4, a) for a in angles]))
        one, other = (_plate(C, H, (0, 0, s)).lowest(5 * B, 0.1 * B).load_factor for s in (1, -1))
        assert (abs(one / other - 1) < 1e-6) == same


def _box(line=0.0, turn=0.0, t=0.012, split=1, lam=None):
    """0.6 x 0.4 m box outside, its walls' lines ``line`` from the mid-planes (inwards)."""
    w, h = 0.3 - t / 2 - line, 0.2 - t / 2 - line
    c, s = np.cos(turn), np.sin(turn)
    corners = [(-w, -h), (w, -h), (w, h), (-w, h)]
    pts, walls = {}, []
    for i in range(4):
        p, q = np.array(corners[i]), np.array(corners[(i + 1) % 4])
        for j in range(split):
            y, z = p + (q - p) * j / split
            pts[len(pts) + 1] = (c * y - s * z, s * y + c * z)
    n = len(pts)
    for i in range(n):
        walls.append(MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1))
    lam = lam or WallLaminate([make_ply(card_from_constants(E, E, E / 2.6, NU, E / 2.6, E / 2.6, 2700.0), t, 0)], offset=-line)
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: lam})


def test_same_box_on_any_lines():
    # GBT modes give 1.5 to 1.7 times the load with the lines on a face (D6 GB-025); here the corners' overlap is all
    area = 2 * (0.588 + 0.388) * 0.012
    stress = [wall_buckling(_box(line), [-1e6 * area, 0, 0, 0, 0, 0], longest=1.0).load_factor for line in (0.0, -0.006, 0.006)]
    assert stress[0] == pytest.approx(129.0, rel=2e-3)
    assert stress[1:] == pytest.approx([stress[0]] * 2, rel=0.03)


def test_turned_and_split_box():
    laminate = WallLaminate([make_ply(GLASS, 1e-3, 45), make_ply(FOAM, 0.02, 0), make_ply(GLASS, 1e-3, 45)])
    force = np.array([-1e5, 0, 0, 0, 0, 2e4])
    a = wall_buckling(_box(lam=laminate), force, longest=0.8)
    b = wall_buckling(_box(lam=laminate, turn=0.7), force, longest=0.8)
    c = wall_buckling(_box(lam=laminate, split=2), force, longest=0.8, strips_per_wall=2)
    assert b.load_factor == pytest.approx(a.load_factor, rel=1e-6)
    assert c.load_factor == pytest.approx(a.load_factor, rel=1e-6)


@pytest.mark.parametrize("half_wave, stress", [(0.04, 223.377e6), (0.08, 132.8e6), (0.4, 110.5e6), (1.4, 77.7e6), (3.0, 22.4e6)])
def test_lipped_channel_against_another_strip_code(half_wave, stress):
    # 1d-fem example 06: thin-plate strips written apart from these. 1 %: its table's digits, and shear of the walls at b / t = 30
    b, h, c, t = 0.06, 0.05, 0.01, 2e-3
    nodes = [(b, h - c), (b, h), (0, h), (0, -h), (b, -h), (b, c - h)]
    y0 = (2 * b * b / 2 + 2 * c * b) / (2 * h + 2 * b + 2 * c)
    pts = {i + 1: (y - y0, z) for i, (y, z) in enumerate(nodes)}
    an = ThinWalledSectionAnalysis(MidlineGeometry(pts, [MidlineWall(i, i, i + 1, 1) for i in range(1, 6)]),
                                   {1: WallLaminate.isotropic(E, NU, t)})
    force = [-stress * t * (2 * h + 2 * b + 2 * c), 0, 0, 0, 0, 0]
    found = wall_buckling(an, force, longest=half_wave, shortest=0.98 * half_wave)
    at = found.load_factors[-1]
    assert at == pytest.approx(1.0, rel=0.01)


def test_bending_buckles_the_compressed_wall():
    an = _box()
    for sign in (1.0, -1.0):
        f = [0, sign * 1e6, 0, 0, 0, 0]
        found = wall_buckling(an, f, longest=1.0)
        s = 0.5 * an.section.length(an.section.wall(found.wall))
        assert an.law_strains_at(found.wall, s, f)[0] < 0 and found.wall in (1, 3)
        assert found.work.sum() == pytest.approx(1.0)
        assert np.abs(found.mode[..., 1:]).max() == pytest.approx(1.0)


def test_a_free_search_is_refused_and_held_joints_are_never_lower():
    an, force = _box(), [-1e6, 0, 0, 0, 0, 0]
    with pytest.raises(ValueError, match="longest half-wave"):
        wall_buckling(an, force)
    held = wall_buckling(an, force, hold_joints=True)
    assert not held.at_longest
    assert held.load_factor >= wall_buckling(an, force, longest=held.half_waves[-1]).load_factor * (1 - 1e-9)
    assert wall_buckling(an, force, longest=30.0).at_longest


def test_tension_does_not_buckle():
    found = wall_buckling(_box(), [1e6, 0, 0, 0, 0, 0], longest=1.0)
    assert found.load_factor == np.inf and found.wall == -1


def test_springs_behind_a_cored_wall_warn():
    laminate = WallLaminate([make_ply(GLASS, 1e-3, 0), make_ply(FOAM, 0.02, 0), make_ply(GLASS, 1e-3, 0)])
    with pytest.warns(UserWarning, match="counted twice"):
        wall_buckling(_box(lam=laminate), [-1e5, 0, 0, 0, 0, 0], longest=1.0, springs={1: 1e7})
    with pytest.raises(ValueError, match="not in the section"):
        wall_buckling(_box(), [-1e5, 0, 0, 0, 0, 0], longest=1.0, springs={9: 1e7})


def test_webs_on_foam_warn():
    # the made-up box of test_web_on_foam.py (D6 TW-016), its web on the foam inside thick glass caps
    def skin(glass, foam, inner):
        plies = [make_ply(GLASS, glass, 0), make_ply(FOAM, foam, 0)] + ([make_ply(GLASS, inner, 0)] if inner else [])
        return WallLaminate(plies, offset=0.5 * (foam + inner))

    pts = {1: (0, -0.15), 2: (0.3, -0.15), 3: (1, -0.15), 4: (1, 0.15), 5: (0.3, 0.15), 6: (0, 0.15)}
    walls = [MidlineWall(i, i, i % 6 + 1, 1) for i in range(1, 7)] + [MidlineWall(7, 2, 5, 2)]
    laminates = {1: skin(6e-3, 0.02, 0), 2: skin(5e-3, 0.02, 5e-3)}
    with pytest.warns(UserWarning, match="TW-016"):
        an = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), laminates)
    with pytest.warns(UserWarning, match=r"webs \[7\] stand on foam"):
        wall_buckling(an, [0, 0, 0, 0, 1e4, 0], longest=0.5)
