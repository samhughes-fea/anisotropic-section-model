"""Sections solved to second order in the taper (``taper_order=2``, R9 section 3.6).

- A sandwich strip (faces a tenth of the depth each, a core a thousandth as stiff, nu = 0)
  against a plane-stress model of the whole tapered strip: the first order misses 8 % of the
  change the taper makes to an interior slab's energy, the second order 3e-4.
- The order of the error: halving the taper divides the first order's error by about 4 and
  the second order's by about 8.
- A depth that varies quadratically along the strip: the nodes' accelerations ``d2r/dx2``
  take the second order's error down again.
- A curved and tapered arch, and a pretwisted cone that must equal the untwisted one.
- The operators' rates of ``_taper_jets`` against the closed forms of ``_taper_matrices``.
- Zero rates, the arguments and ``SolidSection``'s frame B.
"""

import numpy as np
import pytest

import test_solid_curved_tapered as arch
import test_solid_taper_solved as strip
from anisotropic_section_model import SolidSection
from anisotropic_section_model.axes import point_to_swapped
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis, _rate_map
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh

LONG, LONG_SLAB = 24.0, (9.0, 15.0)
CORE, FACE = 1e-3, 0.1


@pytest.fixture
def long_strip(monkeypatch):
    """A strip long enough that a soft core's end zones die out before the slab."""
    monkeypatch.setattr(strip, "LENGTH", LONG)
    monkeypatch.setattr(strip, "SLAB", LONG_SLAB)


def _sandwich(h):
    mats = {1: SolidMaterial.isotropic(1.0, 0.0, 1.0), 2: SolidMaterial.isotropic(CORE, 0.0, 1.0)}

    def mesh(x):
        f = FACE * h(x)
        return structured_mesh([rectangle_patch(-0.5, -h(x) / 2, 1, f, 2, 2, lambda u, v: (1, 0.0)),
                                rectangle_patch(-0.5, -h(x) / 2 + f, 1, h(x) - 2 * f, 2, 8, lambda u, v: (2, 0.0)),
                                rectangle_patch(-0.5, h(x) / 2 - f, 1, f, 2, 2, lambda u, v: (1, 0.0))], mats, "Q8")
    return mesh


def _errors(a, b=0.0, accelerations=True):
    """The slab energy's errors against plane stress for depth ``h = 1 - a x/L + b (x/L)^2``:
    ``(first order, second order, the taper's change of the energy)``."""
    L = LONG

    def h(x):
        return 1.0 - a * x / L + b * (x / L) ** 2

    def hp(x):
        return -a / L + 2.0 * b * x / L ** 2

    mesh = _sandwich(h)

    def flexibility(order):
        def at(x):
            m = mesh(x)
            if order == 0:
                return SolidSectionAnalysis(m).flexibility
            rates = strip._strip_rates(m, hp(x), h(x))
            acc = np.zeros_like(m.nodes)
            if accelerations and order == 2:
                acc[:, 1] = m.nodes[:, 1] * (2.0 * b / L ** 2) / h(x)
            return SolidSectionAnalysis(m, taper_rates=rates, taper_order=order,
                                        taper_accelerations=acc if order == 2 else None).flexibility
        return at

    ref = strip._plane_stress_slab_energy(h, L, nx=192, nz=10, modulus=lambda eta: 1.0 if abs(eta) > 1 - 2 * FACE else CORE)
    e0, e1, e2 = (strip._beam_slab_energy(flexibility(k)) for k in range(3))
    return e1 - ref, e2 - ref, ref - e0


@pytest.mark.slow
def test_sandwich_strip_second_order_has_the_plane_stress_energy(long_strip):
    first, second, effect = _errors(0.5)
    first, second = first / effect, second / effect
    assert abs(first) > 0.05                       # 8.5 %: a soft core is where first order fails
    assert abs(second) < 1e-3                      # 3e-4
    assert abs(first) > 100 * abs(second)


@pytest.mark.slow
def test_second_order_error_is_third_order(long_strip):
    """Absolute errors as the taper halves: the first order's fall about 4 times, the second
    order's about 8 times."""
    out = {a: _errors(a) for a in (0.1, 0.2)}
    assert 3.0 < out[0.2][0] / out[0.1][0] < 6.0
    assert out[0.2][1] / out[0.1][1] > 6.5


@pytest.mark.slow
def test_quadratic_depth_needs_the_accelerations(long_strip):
    first, with_acc, effect = _errors(0.8, 0.4)
    _, without, _ = _errors(0.8, 0.4, accelerations=False)
    first, with_acc, without = first / effect, with_acc / effect, without / effect
    assert abs(first) > 0.03
    assert abs(with_acc) < 5e-4 < abs(without)


@pytest.mark.slow
@pytest.mark.parametrize("taper", [0.25, 0.5])
def test_curved_tapered_arch(taper):
    """The arch of ``test_solid_curved_tapered`` (homogeneous, R0 = 3): the second order is
    closer to plane stress than the first, within 1e-3 of the taper's effect."""
    R0, curvature = 3.0, (0.0, 1.0 / 3.0, 0.0)

    def h(x):
        return 1.0 - taper * x / arch.LENGTH

    def solved(x, order):
        m = SectionMesh.rectangle(1.0, h(x), 2, 12, arch.UNIT)
        rates = None if order == 0 else strip._strip_rates(m, -taper / arch.LENGTH, h(x))
        return SolidSectionAnalysis(m, initial_curvature=curvature, taper_rates=rates,
                                    taper_order=max(order, 1)).flexibility

    Tk = _rate_map(SolidSectionAnalysis(SectionMesh.rectangle(1.0, 1.0, 2, 2, arch.UNIT),
                                        initial_curvature=curvature)._rates)
    ref = arch._arch_slab_energy(h, R0)
    e0, e1, e2 = (arch._beam_slab_energy(lambda x, k=k: solved(x, k), Tk) for k in range(3))
    first, second = (e1 - ref) / (ref - e0), (e2 - ref) / (ref - e0)
    assert abs(second) < 1e-3
    assert abs(second) < abs(first)


@pytest.mark.parametrize("material", [
    SolidMaterial.isotropic(1.0, 0.3),
    SolidMaterial(10.0, 1.0, 1.0, 0.4, 0.4, 0.4, 0.25, 0.25, 0.25),       # fibres along the axis
], ids=["isotropic", "axial fibres"])
def test_pretwist_of_a_cone_changes_nothing_at_second_order(material):
    mesh = arch._annulus(0.6, 1.0, material)
    rates = -0.05 * mesh.nodes
    first = SolidSectionAnalysis(mesh, taper_rates=rates).stiffness
    tapered = SolidSectionAnalysis(mesh, taper_rates=rates, taper_order=2).stiffness
    twisted = SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, 0.3), taper_rates=rates, taper_order=2).stiffness
    straight = SolidSectionAnalysis(mesh).stiffness
    scale = np.sqrt(np.outer(np.diag(straight), np.diag(straight)))
    assert np.abs((tapered - first) / scale).max() > 1e-3          # the second order moves it
    assert np.abs((twisted - tapered) / scale).max() < 1e-6


def test_jets_match_the_closed_form_rates():
    """``D_modes`` and ``A`` (no drift in them) against ``_taper_matrices``' closed forms."""
    mesh = SectionMesh.rectangle(0.3, 0.1, 6, 4, SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4),
                                 theta=30.0)
    rates = np.column_stack([0.02 * mesh.nodes[:, 0], -0.05 * mesh.nodes[:, 1]])
    an = SolidSectionAnalysis(mesh, taper_rates=rates, taper_order=2)
    jets, t = an._taper_jets(), an._taper_matrices()
    np.testing.assert_allclose(jets["A"][1], t["A_x"], rtol=0, atol=1e-8 * np.abs(t["A_x"]).max())
    np.testing.assert_allclose(jets["D_modes"][1], t["D_modes_x"], rtol=0, atol=1e-8 * np.abs(t["D_modes_x"]).max())


def test_zero_rates_and_arguments():
    mesh = SectionMesh.rectangle(1.0, 0.5, 2, 4, SolidMaterial.isotropic(1.0, 0.3))
    zero = np.zeros_like(mesh.nodes)
    plain = SolidSectionAnalysis(mesh).stiffness
    assert np.array_equal(SolidSectionAnalysis(mesh, taper_rates=zero, taper_order=2).stiffness, plain)
    assert np.array_equal(SolidSectionAnalysis(mesh, taper_rates=zero, taper_order=2,
                                               taper_accelerations=zero).stiffness, plain)
    with pytest.raises(ValueError, match="taper_order"):
        SolidSectionAnalysis(mesh, taper_order=3)
    with pytest.raises(ValueError, match="second order"):
        SolidSectionAnalysis(mesh, taper_rates=0.1 * mesh.nodes, taper_accelerations=mesh.nodes)
    with pytest.raises(ValueError, match="taper_accelerations must be"):
        SolidSectionAnalysis(mesh, taper_order=2, taper_accelerations=np.zeros((2, 2)))
    # accelerations alone: the section is tapered at second order with no rate at the station
    acc = SolidSectionAnalysis(mesh, taper_order=2, taper_accelerations=0.05 * mesh.nodes)
    assert acc.taper_rates is not None and not np.any(acc.taper_rates)
    assert not np.array_equal(acc.stiffness, plain)


def test_solid_section_takes_accelerations_in_b():
    mesh = SectionMesh.rectangle(0.1, 0.04, 6, 3, SolidMaterial.isotropic(70e9, 0.3, 2700.0))
    rates_b = np.column_stack([-0.05 * mesh.nodes[:, 1], 0.02 * mesh.nodes[:, 0]])
    acc_b = np.column_stack([0.3 * mesh.nodes[:, 1], np.zeros(len(mesh.nodes))])
    sec = SolidSection(mesh, node_rates=rates_b, node_accelerations=acc_b, taper_order=2)
    an = SolidSectionAnalysis(mesh, taper_rates=point_to_swapped(rates_b), taper_order=2,
                              taper_accelerations=point_to_swapped(acc_b))
    assert np.array_equal(sec.analysis.taper_accelerations, point_to_swapped(acc_b))
    np.testing.assert_allclose(sec.analysis.stiffness, an.stiffness, rtol=1e-12, atol=0)
