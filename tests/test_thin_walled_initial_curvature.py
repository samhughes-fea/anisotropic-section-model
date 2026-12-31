"""Initial twist and curvature in the thin-walled section (``ThinWalledSectionAnalysis(initial_curvature=)``).

- Zero rates give the straight section bit for bit.
- First-order terms of a closed box and an open I-section against the 2D solid section solved
  with the same rates, for pretwist and both curvatures.
- The torsional softening of a twisted closed box against the solid section (the ring).
- Karman's flexibility factor of a curved thin tube (the ring).
- An open section against ``with_pretwist`` (R9.2); a closed one is well below it.
- Mass per unit length of the reference axis, the contract field and the refusals.
"""

import numpy as np
import pytest

from anisotropic_section_model import axes
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, section_derivative

E = 70e9
LAM = {1: WallLaminate.isotropic(E, 0.3, 4e-3, rho=2700.0)}


def _box(width=0.4, depth=0.2, per_side=4):
    corners = [(-width / 2, -depth / 2), (width / 2, -depth / 2), (width / 2, depth / 2), (-width / 2, depth / 2)]
    pts, k = {}, 1
    for i in range(4):
        a, b = np.array(corners[i]), np.array(corners[(i + 1) % 4])
        for j in range(per_side):
            pts[k] = tuple(a + (b - a) * j / per_side)
            k += 1
    n = len(pts)
    return MidlineGeometry(pts, [MidlineWall(i, i, i % n + 1, 1) for i in range(1, n + 1)])


def _ibeam(b=0.2, h=0.3, web=4):
    pts = {1: (-b / 2, h / 2), 2: (0.0, h / 2), 3: (b / 2, h / 2), 4: (-b / 2, -h / 2), 5: (0.0, -h / 2), 6: (b / 2, -h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1)]
    prev, k = 2, 7
    for j in range(1, web):
        pts[k] = (0.0, h / 2 - h * j / web)
        walls.append(MidlineWall(len(walls) + 1, prev, k, 1))
        prev, k = k, k + 1
    walls.append(MidlineWall(len(walls) + 1, prev, 5, 1))
    return MidlineGeometry(pts, walls)


def _first_order(make, rates, k=1e-3):
    """``(K(+k) - K(-k)) / 2k`` (engine order), for ``make(rates)``."""
    plus = make(tuple(k * r for r in rates))
    minus = make(tuple(-k * r for r in rates))
    return (plus - minus) / (2 * k)


def test_zero_rates_are_the_straight_section_bit_for_bit():
    geo = _box()
    a0 = ThinWalledSectionAnalysis(geo, LAM)
    for rates in (None, (0.0, 0.0, 0.0)):
        a = ThinWalledSectionAnalysis(geo, LAM, initial_curvature=rates)
        np.testing.assert_array_equal(a.stiffness, a0.stiffness)
        np.testing.assert_array_equal(a.benscoter_stiffness, a0.benscoter_stiffness)
        assert a.mass_properties == a0.mass_properties
    tiny = ThinWalledSectionAnalysis(geo, LAM, initial_curvature=(1e-9, -1e-9, 1e-9))
    np.testing.assert_allclose(tiny.stiffness, a0.stiffness, rtol=0, atol=1e-7 * np.abs(a0.stiffness).max())


@pytest.mark.parametrize("geometry, tol", [(_box, 0.04), (_ibeam, 0.042)])
@pytest.mark.parametrize("rates", [(0.0, 0.0, 1.0), (1.0, 0.0, 0.0), (0.0, 1.0, 0.0)])
def test_first_order_terms_are_the_solid_sections(geometry, tol, rates):
    geo = geometry()
    mesh = SectionMesh.from_thin_walled(geo, LAM, elements_along=2)
    K0 = SolidSectionAnalysis(mesh).stiffness
    scale = np.sqrt(np.outer(np.diag(K0), np.diag(K0)))
    solid = _first_order(lambda r: SolidSectionAnalysis(mesh, initial_curvature=r).stiffness, rates) / scale
    thin = _first_order(lambda r: ThinWalledSectionAnalysis(geo, LAM, initial_curvature=r).stiffness, rates) / scale
    assert np.abs(solid).max() > 0.1
    assert np.abs(thin - solid).max() < tol * np.abs(solid).max()


def test_twisted_box_softens_in_torsion_as_the_solid():
    """Shear flow on the twisted walls pushes them across their plane: the section distorts
    and the torsional stiffness drops by about (k b^2 / t)^2. A ring that cannot move (or the
    hoop-free walls alone) has none of it."""
    geo = _box()
    mesh = SectionMesh.from_thin_walled(geo, LAM, elements_along=2)
    s0 = SolidSectionAnalysis(mesh).stiffness[5, 5]
    t0 = ThinWalledSectionAnalysis(geo, LAM).stiffness[5, 5]
    for k in (0.02, 0.05):
        solid = SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, k)).stiffness[5, 5] / s0 - 1
        thin = ThinWalledSectionAnalysis(geo, LAM, initial_curvature=(0.0, 0.0, k)).stiffness[5, 5] / t0 - 1
        assert solid < -0.01
        assert thin == pytest.approx(solid, rel=0.25)


@pytest.mark.parametrize("lam", [1.0, 2.0])
def test_curved_thin_tube_has_karmans_flexibility(lam):
    """Karman's factor ``(10 + 12 l^2) / (1 + 12 l^2)`` with ``l = t R / (r^2 sqrt(1 - nu^2))``
    (as the solid section's test)."""
    r, t, nu, n = 0.1, 2e-3, 0.3, 48
    pts = {i + 1: (r * np.cos(2 * np.pi * i / n), r * np.sin(2 * np.pi * i / n)) for i in range(n)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]
    geo = MidlineGeometry(pts, walls)
    lams = {1: WallLaminate.isotropic(E, nu, t, rho=2700.0)}
    R = lam * r * r / t
    straight = ThinWalledSectionAnalysis(geo, lams).flexibility[2, 2]
    curved = ThinWalledSectionAnalysis(geo, lams, initial_curvature=(-1.0 / R, 0.0, 0.0)).flexibility[2, 2]
    lp = lam / np.sqrt(1 - nu**2)
    assert curved / straight == pytest.approx((10 + 12 * lp**2) / (1 + 12 * lp**2), rel=0.01)


def test_open_section_agrees_with_the_station_modifier_and_a_closed_one_does_not():
    k = 0.05
    for geo, low, high in ((_ibeam(), 0.99, 1.01), (_box(), 0.3, 0.5)):
        straight = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(geo, LAM))
        modified = straight.with_pretwist(k).stiffness
        solved = axes.from_engine(ThinWalledSectionAnalysis(geo, LAM, initial_curvature=(0.0, 0.0, k)).stiffness)
        # B order [gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]: extension-twist is (2, 5)
        assert low < solved[2, 5] / modified[2, 5] < high


def test_mass_is_per_unit_length_of_the_reference_axis():
    """The metric ``1 - y k3 + z k2`` weights the wall area: the change from the straight
    section is the solid section's (whose corners hold slightly different area)."""
    geo = _box()
    mesh = SectionMesh.from_thin_walled(geo, LAM, elements_along=2)
    t0 = ThinWalledSectionAnalysis(geo, LAM).mass_properties
    s0 = SolidSectionAnalysis(mesh).mass_properties
    for rates in ((0.0, 0.3, 0.0), (-0.5, 0.0, 0.2)):
        thin = ThinWalledSectionAnalysis(geo, LAM, initial_curvature=rates).mass_properties
        solid = SolidSectionAnalysis(mesh, initial_curvature=rates).mass_properties
        for key in ("m", "I_yy", "I_zz", "I_p"):
            assert thin[key] / t0[key] == pytest.approx(solid[key] / s0[key], rel=2e-4)
        for key in ("y_m", "z_m"):
            assert thin[key] == pytest.approx(solid[key], rel=0.01, abs=1e-12)
        assert max(abs(thin["y_m"]), abs(thin["z_m"])) > 1e-4


def test_contract_field_and_refusals():
    geo = _box()
    rates = (0.2, -0.1, 0.5)
    an = ThinWalledSectionAnalysis(geo, LAM, initial_curvature=rates)
    sa = SectionAnalysis.from_thin_walled(an)
    assert sa.frame == "B"
    assert sa.initial_curvature == rates
    np.testing.assert_allclose(sa.stiffness, axes.from_engine(an.stiffness))
    assert sa.benscoter_stiffness is None and sa.third_order_stiffness is None
    assert SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(geo, LAM)).initial_curvature is None
    with pytest.raises(ValueError, match="count it twice"):
        sa.with_pretwist(0.1)
    with pytest.raises(NotImplementedError, match="GBT"):
        SectionAnalysis.from_thin_walled(an, gbt_modes=2)
    with pytest.raises(NotImplementedError, match="cross-section modes"):
        CrossSectionModes(an)
    assert np.isfinite(section_derivative(an, LayupParameter(1, 0, "thickness")).stiffness).all()
    with pytest.raises(NotImplementedError, match="wall_strains"):
        an.wall_strains(np.ones(6))
    with pytest.raises(NotImplementedError, match="hoop"):
        ThinWalledSectionAnalysis(geo, LAM, hoop="restrained", initial_curvature=rates)
    with pytest.raises(ValueError, match="centre of curvature"):
        _ = ThinWalledSectionAnalysis(geo, LAM, initial_curvature=(-25.0, 0.0, 0.0)).stiffness


@pytest.mark.parametrize("hoop", ["deformable", "free"])
def test_walls_on_one_line_are_refused(hoop):
    """D6 TW-014: such walls carry no shear across their line, and the solve gave round-off without a warning."""
    line = MidlineGeometry({1: (-0.1, -0.05), 2: (0.0, 0.0), 3: (0.1, 0.05)}, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 3, 2, 1)])
    with pytest.raises(ValueError, match="on one line"):
        ThinWalledSectionAnalysis(line, LAM, hoop=hoop, initial_curvature=(0.0, 0.0, 0.001))
    ThinWalledSectionAnalysis(line, LAM, hoop=hoop, initial_curvature=(0.0, 0.0, 0.0))
    bent = MidlineGeometry({**line.points, 2: (0.0, 0.001)}, line.walls)
    assert np.isfinite(ThinWalledSectionAnalysis(bent, LAM, hoop=hoop, initial_curvature=(0.0, 0.0, 0.001)).stiffness).all()
