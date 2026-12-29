"""Isotropic sections built from geometry agree with ``from_isotropic`` and the closed forms.

ASM is the single source of section properties for 1D-FEM, isotropic sections included.
Given constants (``EA``, ``EI``, ``GJ`` ...) go through ``SectionAnalysis.from_isotropic``;
isotropic geometry goes through the 2D (``solid``) or thin-walled builders. These tests
check that the two routes give the same section for a solid rectangle and a thin-walled
tube, and that an asymmetric (angle) section keeps its couplings and principal axes.

Every section is in frame B (``axes.STRAINS``: ``[gamma_X, gamma_Y, eps, kappa_X, kappa_Y,
kappa_Z]``); the mid-line and mesh coordinates the builders take are the engine's
``(y, z)``, which are B's ``(Y, X)``.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, ThinWalledSectionAnalysis, MidlineWall, WallLaminate

E, NU, RHO = 70e9, 0.3, 2700.0
G = E / (2 * (1 + NU))


def _thin_walled(points, walls, t):
    lam = {1: WallLaminate.isotropic(E, NU, t, rho=RHO)}
    return SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(MidlineGeometry(points, walls), lam, hoop="free"))


def _assert_matches_isotropic(se, iso, rtol, shear=(0, 1)):
    """Same diagonal ``D`` (the ``shear`` rows too), no couplings, same mass per length."""
    D, Di = se.stiffness, iso.stiffness
    scale = np.sqrt(np.outer(np.diag(D), np.diag(D)))
    off = D - np.diag(np.diag(D))
    assert np.max(np.abs(off) / scale) < 1e-9
    for i in (2, 3, 4, 5):
        assert D[i, i] == pytest.approx(Di[i, i], rel=rtol)
    for i in shear:
        assert D[i, i] == pytest.approx(Di[i, i], rel=rtol)
    for k in ("m", "I_XX", "I_YY", "I_p"):
        assert se.mass[k] == pytest.approx(iso.mass[k], rel=rtol)


def test_solid_rectangle_matches_from_isotropic():
    b, h = 0.04, 0.1                     # b along Y (mesh y), h along X (mesh z)
    se = SectionAnalysis.from_solid(SolidSectionAnalysis(
        SectionMesh.rectangle(b, h, 8, 16, SolidMaterial.isotropic(E, NU, RHO))))
    A, I_YY, I_XX = b * h, b * h**3 / 12, h * b**3 / 12
    # Saint-Venant torsion constant of a rectangle (Roark, short side b): J = h b^3 / 3 (1 - 0.63 b/h + 0.052 (b/h)^5)
    r = b / h
    J = h * b**3 / 3 * (1 - 0.63 * r + 0.052 * r**5)
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=A, I_XX=I_XX, I_YY=I_YY, J_t=J, kappa=5 / 6, rho=RHO)
    # the 2D solution's shear coefficient is not exactly 5/6 (next test): shear is checked there
    _assert_matches_isotropic(se, iso, rtol=1e-3, shear=())
    assert se.stiffness[0, 0] == pytest.approx(iso.stiffness[0, 0], rel=1e-2)   # shear along X (the long side)
    assert se.shear_centre == pytest.approx((0.0, 0.0), abs=1e-12)


def test_solid_rectangle_shear_is_only_approximately_five_sixths():
    """Across the short side the 2D shear coefficient drops well below 5/6 (here about 0.74)."""
    b, h = 0.04, 0.1
    se = SectionAnalysis.from_solid(SolidSectionAnalysis(
        SectionMesh.rectangle(b, h, 8, 16, SolidMaterial.isotropic(E, NU, RHO))))
    kappa_Y = se.stiffness[1, 1] / (G * b * h)       # shear across the short side b
    kappa_X = se.stiffness[0, 0] / (G * b * h)
    assert 0.70 < kappa_Y < 0.80
    assert kappa_X == pytest.approx(5 / 6, rel=1e-2)


def test_thin_walled_tube_matches_from_isotropic():
    R, t, n = 0.1, 1e-3, 128
    pts = {i + 1: (R * np.cos(2 * np.pi * i / n), R * np.sin(2 * np.pi * i / n)) for i in range(n)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]
    se = _thin_walled(pts, walls, t)
    A, I, J = 2 * np.pi * R * t, np.pi * R**3 * t, 2 * np.pi * R**3 * t
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=A, I_XX=I, I_YY=I, J_t=J, I_p=J, kappa=0.5, rho=RHO)
    # a 128-sided polygon: perimeter and moments within 0.1 % of the circle
    _assert_matches_isotropic(se, iso, rtol=1e-3)


def test_thin_walled_angle_keeps_its_couplings_and_principal_axes():
    """An equal-leg angle about its centroid: ``I_XX = I_YY = 5 a^3 t / 24``, ``I_XY = -a^3 t / 8``,
    principal ``a^3 t / 3`` and ``a^3 t / 12`` at 45 degrees, shear centre at the corner."""
    a, t = 0.1, 1e-3
    c = a / 4                                             # centroid of the mid-lines
    pts = {1: (a - c, -c), 2: (-c, -c), 3: (-c, a - c)}
    se = _thin_walled(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)], t)
    C = se.classical_stiffness                            # [eps, kappa_X, kappa_Y, kappa_Z]
    assert se.tension_centre == pytest.approx((0.0, 0.0), abs=1e-12)
    assert C[1, 1] == pytest.approx(E * 5 * a**3 * t / 24, rel=1e-3)
    assert C[2, 2] == pytest.approx(E * 5 * a**3 * t / 24, rel=1e-3)
    assert abs(C[1, 2]) == pytest.approx(E * a**3 * t / 8, rel=1e-3)
    assert np.linalg.eigvalsh(C[1:3, 1:3]) == pytest.approx([E * a**3 * t / 12, E * a**3 * t / 3], rel=1e-3)
    assert se.is_coupled
    assert se.shear_centre == pytest.approx((-c, -c), abs=1e-4 * a)   # thin-wall limit; off by O(t^2 / a)
    assert C[3, 3] == pytest.approx(G * 2 * a * t**3 / 3, rel=1e-3)
    # in its principal axes the angle is the uncoupled isotropic section of those moments
    angle, (I_1, I_2) = se.principal_axes()
    assert abs(np.degrees(angle)) == pytest.approx(45.0, abs=1e-6)
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=2 * a * t, I_YY=a**3 * t / 3, I_XX=a**3 * t / 12,
                                         J_t=2 * a * t**3 / 3, rho=RHO)
    assert sorted([I_1, I_2]) == pytest.approx(sorted([iso.mass["I_YY"], iso.mass["I_XX"]]), rel=1e-3)


# ------------------------------------------------------------------ shear-centre offset
def _channel(t=2e-3, b=0.05, h=0.1):
    """A channel (web along z at the left, flanges to +y) with its centroid at the origin."""
    yc = (2 * b * t * (b / 2)) / (t * (h + 2 * b))
    pts = {1: (b - yc, -h / 2), 2: (-yc, -h / 2), 3: (-yc, h / 2), 4: (b - yc, h / 2)}
    return _thin_walled(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1)], t), (t, b, h)


def test_offset_shear_centre_couples_shear_and_twist():
    X_s, Y_s, kappa = -0.02, 0.03, 0.8
    c = dict(E=E, G=G, A=1e-3, I_XX=1e-6, I_YY=2e-6, J_t=1e-8, kappa=kappa, rho=RHO)
    se = SectionAnalysis.from_isotropic(X_sc=X_s, Y_sc=Y_s, **c)
    ref = SectionAnalysis.from_isotropic(**c)
    D, kGA, GJ = se.stiffness, kappa * G * c["A"], G * c["J_t"]
    # about the shear centre gamma_X - Y_s kappa_Z and gamma_Y + X_s kappa_Z carry no twist
    assert D[0, 5] == pytest.approx(-Y_s * kGA) and D[5, 0] == D[0, 5]
    assert D[1, 5] == pytest.approx(X_s * kGA) and D[5, 1] == D[1, 5]
    assert D[5, 5] == pytest.approx(GJ + kGA * (X_s**2 + Y_s**2))
    # axial, bending and the shear diagonal are unchanged; nothing else couples
    keep = np.ones((6, 6), bool)
    keep[[0, 1, 5], 5] = keep[5, [0, 1]] = False
    np.testing.assert_array_equal(D[keep], ref.stiffness[keep])
    # shear-rigid: the coupling condenses out, G J_t again
    np.testing.assert_array_equal(se.classical_stiffness, ref.classical_stiffness)
    # a shear force through (X_s, Y_s) twists nothing: from_matrices finds the same centre
    found = SectionAnalysis.from_matrices(D, se.mass_matrix())
    assert found.shear_centre == pytest.approx((X_s, Y_s), rel=1e-10)
    assert se.shear_centre == (X_s, Y_s)
    # twisting about the shear centre (no shear strain there) stores only G J_t kappa_Z^2 / 2
    phi = 0.7
    eps = np.array([Y_s * phi, -X_s * phi, 0, 0, 0, phi])
    assert eps @ D @ eps == pytest.approx(GJ * phi**2, rel=1e-12)
    # third-order stiffness carries the same 6 x 6 block
    np.testing.assert_array_equal(se.third_order_stiffness[:6, :6], D)


def test_offset_shear_centre_matches_a_thin_walled_channel():
    """A channel's shear-torsion block from the thin-walled model and from from_isotropic with
    the same shear centre, kappa G A and G J_t agree."""
    tw, (t, b, h) = _channel()
    X_s, Y_s = tw.shear_centre
    assert X_s == pytest.approx(0.0, abs=1e-12) and Y_s < 0      # behind the web
    # thin-walled closed form: e = 3 b^2 / (h + 6 b) behind the web mid-line
    yc = (2 * b * t * (b / 2)) / (t * (h + 2 * b))
    assert -yc - Y_s == pytest.approx(3 * b**2 / (h + 6 * b), rel=1e-3)
    A = t * (h + 2 * b)
    D = tw.stiffness
    J_t = (D[5, 5] - D[0, 5] ** 2 / D[0, 0]) / G             # G J_t about the shear centre
    assert J_t == pytest.approx((h + 2 * b) * t**3 / 3, rel=1e-2)
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=A, I_XX=D[3, 3] / E, I_YY=D[4, 4] / E, J_t=J_t,
                                         kappa=D[0, 0] / (G * A), X_sc=X_s, Y_sc=Y_s)
    for i, j in ((0, 0), (0, 5), (5, 5)):
        assert iso.stiffness[i, j] == pytest.approx(D[i, j], rel=1e-9)
    assert iso.stiffness[1, 5] == pytest.approx(0.0, abs=1e-6 * D[5, 5])


# ------------------------------------------------------------------ axial points (D6 SA-004)
def _constants(shape):
    """``(A, I_XX, I_YY)`` [m^2, m^4] and the exact ``int r^4 dA`` [m^6] (``None``: no shape is given)."""
    A = 0.01
    if shape == "rectangle":
        b, h = 0.05, 0.2                       # b along Y, h along X
        return b * h, h * b**3 / 12, b * h**3 / 12, h * b**5 / 80 + b * h**5 / 80 + b**3 * h**3 / 72
    if shape == "circle":
        R = 0.06
        return np.pi * R**2, np.pi * R**4 / 4, np.pi * R**4 / 4, np.pi * R**6 / 3
    if shape == "tube":
        R, t = 0.1, 0.005                      # its mid-line's constants
        return 2 * np.pi * R * t, np.pi * R**3 * t, np.pi * R**3 * t, 2 * np.pi * R**5 * t
    if shape == "cross":
        a, t = 0.1, 0.002                      # two thin strips a x t
        return 2 * a * t, a**3 * t / 12, a**3 * t / 12, a**5 * t / 40
    return {"large b h": (A, A / 900, A / 900, None), "small b h": (A, A / 90000, A / 90000, None),
            "unequal": (A, 2e-6, 9e-5, None)}[shape]


SHAPES = ["rectangle", "circle", "tube", "cross", "large b h", "small b h", "unequal"]


def _given(shape):
    A, I_XX, I_YY, r4 = _constants(shape)
    return SectionAnalysis.from_isotropic(E=E, G=G, A=A, I_XX=I_XX, I_YY=I_YY, J_t=0.3 * (I_XX + I_YY)), \
        (A, I_XX, I_YY, r4)


@pytest.mark.parametrize("shape", SHAPES)
def test_axial_points_carry_the_given_area_and_inertias(shape):
    """The points' moments up to the second are ``E A``, 0, ``E I``: 1e-12, a sum of nine products."""
    sa, (A, I_XX, I_YY, _) = _given(shape)
    X, Y, k = sa.axial_points.T
    a = np.stack([np.ones_like(X), Y, -X])
    scale = np.sqrt([A, I_XX, I_YY])
    np.testing.assert_allclose((a * k) @ a.T / np.outer(scale, scale), E * np.eye(3), rtol=1e-12, atol=1e-12 * E)


@pytest.mark.parametrize("shape, ratio", [("rectangle", 1.0), ("circle", 1.05), ("tube", 1.4), ("cross", 7 / 9)])
def test_axial_points_have_a_rectangles_fourth_moments(shape, ratio):
    """Exact for a rectangle; elsewhere the known ratio to the shape's own ``int r^4 dA`` (R11 section 3.2)."""
    sa, (A, I_XX, I_YY, r4) = _given(shape)
    X, Y, k = sa.axial_points.T
    assert k @ Y**4 == pytest.approx(1.8 * E * I_XX**2 / A, rel=1e-12)
    assert k @ X**4 == pytest.approx(1.8 * E * I_YY**2 / A, rel=1e-12)
    assert k @ (X * Y) ** 2 == pytest.approx(E * I_XX * I_YY / A, rel=1e-12)
    assert k @ (X**2 + Y**2) ** 2 == pytest.approx(ratio * E * r4, rel=1e-12)


@pytest.mark.parametrize("shape", SHAPES)
def test_pretwist_of_a_given_section(shape):
    """The coupling is ``k E (I_XX + I_YY - J_t)`` (R9.2b), here with ``J_t = 0.3 (I_XX + I_YY)``, and the
    twist only stiffens: with extension free the added stiffness is ``0.7^2 k^2 E (int r^4 - I_p^2 / A)``."""
    sa, (A, I_XX, I_YY, _) = _given(shape)
    rate, I_p = 0.7, I_XX + I_YY
    K = sa.with_pretwist(rate).stiffness
    assert K[2, 5] == pytest.approx(rate * E * 0.7 * I_p, rel=1e-12)
    added = K[5, 5] - K[2, 5] ** 2 / K[2, 2] - sa.stiffness[5, 5]
    assert added == pytest.approx((0.7 * rate) ** 2 * E * 0.8 * (I_XX**2 + I_YY**2) / A, rel=1e-9)


@pytest.mark.parametrize("ratio", [1, 2, 5, 20])
def test_pretwist_of_a_given_rectangle_is_the_solved_sections(ratio):
    """D6 SA-005: the coupling of the 2D section solved with its twist, within 1e-3 (the mesh and
    ``(k b)^2``). Its twist stiffness with extension free is an estimate, nearer than (R9.2)'s."""
    b, h, rate = 0.1, 0.1 / ratio, 0.05
    mesh = SectionMesh.rectangle(b, h, 16, 8, SolidMaterial.isotropic(E, NU, RHO))
    straight = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh)).stiffness
    solved = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, rate))).stiffness
    A, I_XX, I_YY = b * h, h * b**3 / 12, b * h**3 / 12
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=A, I_XX=I_XX, I_YY=I_YY, J_t=straight[5, 5] / G)
    K = iso.with_pretwist(rate).stiffness
    assert K[2, 5] == pytest.approx(solved[2, 5], rel=1e-3)
    unit = rate**2 * E * (I_XX + I_YY) ** 2 / A
    added = [(k[5, 5] - k[2, 5] ** 2 / k[2, 2] - straight[5, 5]) / unit for k in (solved, K)]
    r2_only = 0.8 * (I_XX**2 + I_YY**2) / (I_XX + I_YY) ** 2
    assert abs(added[1] - added[0]) < abs(r2_only - added[0])


def test_pretwist_of_a_given_box_is_the_solved_thin_walled_sections():
    """A closed cell: ``J_t`` is 0.6 of ``I_p``. Within 1 % (walls of thickness ``t / b = 0.01``)."""
    b, h, t, rate = 0.4, 0.2, 0.004, 0.005
    geo = MidlineGeometry({1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)},
                          [MidlineWall(i, i, i % 4 + 1, 1) for i in (1, 2, 3, 4)])
    lam = {1: WallLaminate.isotropic(E, NU, t, rho=RHO)}
    K0 = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(geo, lam)).stiffness
    solved = SectionAnalysis.from_thin_walled(
        ThinWalledSectionAnalysis(geo, lam, initial_curvature=(0.0, 0.0, rate))).stiffness
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=K0[2, 2] / E, I_XX=K0[3, 3] / E, I_YY=K0[4, 4] / E,
                                         J_t=K0[5, 5] / G)
    assert iso.with_pretwist(rate).stiffness[2, 5] == pytest.approx(solved[2, 5], rel=1e-2)


@pytest.mark.parametrize("J_over_I_p", [1.0, 1.2])
def test_pretwisting_a_given_circle_changes_nothing(J_over_I_p):
    """``J_t = I_p``: a round bar or tube is the same body pretwisted. A larger ``J_t``, which no
    section has, is taken as this and not as a coupling of the other sign."""
    R, t = 0.1, 0.005
    I = np.pi * R**3 * t
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=2 * np.pi * R * t, I_XX=I, I_YY=I, J_t=J_over_I_p * 2 * I)
    np.testing.assert_allclose(iso.with_pretwist(0.5).stiffness, iso.stiffness, rtol=1e-12, atol=1e-6)


@pytest.mark.parametrize("shape", SHAPES)
def test_curvature_of_a_given_section_couples_by_its_bending_stiffness(shape):
    """First order in the curvature: ``D[eps, kappa_X] = -k E I_XX`` and ``D[eps, eps] = E A + k^2 E I_XX``;
    the next terms are ``(k b)^2`` of these, under 1e-7 at ``k = 1e-4 / b``."""
    sa, (A, I_XX, I_YY, _) = _given(shape)
    k = 1e-4 / np.sqrt(12 * I_XX / A)
    K = sa.with_curvature(k, 0.0).stiffness
    assert K[2, 3] == pytest.approx(-k * E * I_XX, rel=1e-7)
    k = 1e-4 / np.sqrt(12 * I_YY / A)
    K = sa.with_curvature(0.0, k).stiffness
    assert K[2, 4] == pytest.approx(-k * E * I_YY, rel=1e-7)


def test_curvature_of_a_given_circle_is_winklers():
    """A solid circle's ``int dA / (1 + k Y)`` in closed form (Winkler): ``2 A / (1 + sqrt(1 - (k R)^2))``.
    The points give the rectangle's next order, ``(k R)^4`` of the axial stiffness: 1e-4 at ``k R = 0.3``."""
    sa, (A, *_) = _given("circle")
    k = 0.3 / 0.06
    exact = E * A * 2 / (1 + np.sqrt(1 - 0.3**2))
    assert sa.with_curvature(k, 0.0).stiffness[2, 2] == pytest.approx(exact, rel=2e-4)
