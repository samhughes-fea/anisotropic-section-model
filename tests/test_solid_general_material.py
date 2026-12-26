"""General anisotropic materials, the third orientation angle (tilt) and helical fibres (A1, #272).

- An orthotropic material given as a 6 x 6 (``GeneralSolidMaterial.from_orthotropic``), and
  a mesh with zero tilt everywhere, give the section bit for bit.
- A homogeneous bar of any material at any three angles stretches by ``S'_xx / A`` per unit
  axial force, its compliance turned to section axes (Saint-Venant extension is a uniform
  stress).
- The tilt derivative, and the angle derivative of a tilted ply, match central differences.
- A pretwisted strip whose fibres are laid on its helical skin (``with_helical_fibres``)
  follows the helical-fibre model of example 41 as the isotropic strip does, where fibres
  left in the section frame are 36 % to 89 % off.
"""

from __future__ import annotations

import numpy as np
import pytest
from laminate_constitutive_model import AnisotropicProperties3D, HygrothermalProperties
from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

from laminate_constitutive_model.laminate_mechanics import Ply
from anisotropic_section_model import axes
from anisotropic_section_model.solid import (GeneralSolidMaterial, SolidMaterial, SolidSectionAnalysis, material_axes,
                                             material_from_card)
from anisotropic_section_model.solid.layup_sensitivity import (TiltParameter, material_derivative,
                                                               point_stress_derivative, solid_section_derivative)
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, laminate_derivative

from test_solid_layup_sensitivity import _check, _exact, _values

CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
ORTHO = SolidMaterial(135e9, 10e9, 9e9, 5e9, 4.5e9, 3.8e9, 0.3, 0.28, 0.45, 1550.0)


def _random_spd(seed: int = 3) -> np.ndarray:
    """A fully populated 6 x 6 stiffness (21 independent constants) near ``ORTHO``'s."""
    rng = np.random.default_rng(seed)
    C = ORTHO.stiffness()
    P = rng.normal(size=(6, 6)) * 0.15
    D = np.sqrt(np.diag(C))
    return C + np.outer(D, D) * 0.5 * (P + P.T) * 0.2


def _box():
    pts = {1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)}
    walls = [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)]
    lams = {1: WallLaminate([Ply(CFRP, 1e-3, a) for a in (30, -30, 0, 30)])}
    return MidlineGeometry(pts, walls), lams


# ---------------------------------------------------------------------- materials and axes
def test_general_material_is_lcm_anisotropic_law():
    C = _random_spd()
    m = GeneralSolidMaterial(C, rho=1600.0)
    assert isinstance(m.elastic, AnisotropicProperties3D)
    assert np.array_equal(m.stiffness(), m.elastic.C)
    assert np.allclose(m.compliance() @ m.stiffness(), np.eye(6), atol=1e-10)
    assert GeneralSolidMaterial.from_compliance(m.compliance(), 1600.0).stiffness() == pytest.approx(C, rel=1e-9)
    assert m == GeneralSolidMaterial(C, rho=1600.0) and hash(m) == hash(GeneralSolidMaterial(C, rho=1600.0))
    with pytest.raises(ValueError):
        GeneralSolidMaterial(-np.eye(6))


def test_orthotropic_as_6x6_is_bit_for_bit():
    g = GeneralSolidMaterial.from_orthotropic(ORTHO)
    assert np.array_equal(g.stiffness(), ORTHO.stiffness())
    for th, al in ((0.0, 0.0), (30.0, 90.0), (-45.0, 17.0)):
        assert np.array_equal(g.stiffness_in_section(th, al), ORTHO.stiffness_in_section(th, al))
    sec, lams = _box()
    mesh = SectionMesh.from_thin_walled(sec, lams, elements_along=3)
    general = SectionMesh.from_thin_walled(sec, lams, elements_along=3)
    general.materials = {k: GeneralSolidMaterial.from_orthotropic(v) for k, v in mesh.materials.items()}
    a, b = SolidSectionAnalysis(mesh), SolidSectionAnalysis(general)
    assert np.array_equal(a.stiffness, b.stiffness)
    sa, sb = a.point_stresses(np.ones(6)), b.point_stresses(np.ones(6))
    assert all(np.array_equal(p.stress_material, q.stress_material) for p, q in zip(sa, sb))


def test_zero_tilt_is_bit_for_bit():
    for th, al in ((0.0, 0.0), (30.0, 90.0), (-45.0, 17.0)):
        assert np.array_equal(material_axes(th, al, 0.0), material_axes(th, al))
    sec, lams = _box()
    mesh = SectionMesh.from_thin_walled(sec, lams, elements_along=3)
    tilted = mesh.with_tilt([0.0] * len(mesh.elements))
    assert np.array_equal(SolidSectionAnalysis(mesh).stiffness, SolidSectionAnalysis(tilted).stiffness)


@pytest.mark.parametrize("th, al, ph", [(0.0, 0.0, 20.0), (30.0, 60.0, -15.0), (90.0, -120.0, 40.0)])
def test_tilted_axes(th, al, ph):
    R = material_axes(th, al, ph)
    assert np.allclose(R.T @ R, np.eye(3), atol=1e-14) and np.linalg.det(R) == pytest.approx(1.0)
    a, p = np.deg2rad(al), np.deg2rad(ph)
    s, n = np.array([0.0, np.cos(a), np.sin(a)]), np.array([0.0, -np.sin(a), np.cos(a)])
    d1 = np.cos(p) * np.array([1.0, 0.0, 0.0]) + np.sin(p) * n
    t = np.deg2rad(th)
    assert R[:, 0] == pytest.approx(np.cos(t) * d1 + np.sin(t) * s, abs=1e-14)
    assert R[:, 2] == pytest.approx(np.cross(d1, s), abs=1e-14)       # the ply normal turns with the tilt


def test_general_card_gives_a_general_material():
    from laminate_constitutive_model import MaterialCard

    card = MaterialCard(name="general", elastic=AnisotropicProperties3D(_random_spd()), strength=None,
                        density=1600.0)
    m = material_from_card(card)
    assert isinstance(m, GeneralSolidMaterial) and m.rho == 1600.0
    assert np.array_equal(m.stiffness(), card.elastic.C)
    with pytest.raises(TypeError, match="general elastic law"):
        SolidMaterial.from_material_card(card)


# ---------------------------------------------------------------------- closed forms
@pytest.mark.parametrize("general", [False, True])
@pytest.mark.parametrize("th, al, ph", [(0.0, 0.0, 30.0), (25.0, 0.0, -20.0), (40.0, 70.0, 15.0)])
def test_homogeneous_bar_axial_stiffness_is_one_over_the_turned_compliance(general, th, al, ph):
    mat = GeneralSolidMaterial(_random_spd()) if general else ORTHO
    b, h = 0.04, 0.02
    mesh = SectionMesh.rectangle(b, h, 6, 4, mat, theta=th, alpha=al).with_tilt([ph] * 24)
    F = np.linalg.inv(SolidSectionAnalysis(mesh).stiffness)          # axial force alone: uniform sigma_xx
    S = np.linalg.inv(mat.stiffness_in_section(th, al, ph))
    assert 1.0 / F[0, 0] == pytest.approx(b * h / S[0, 0], rel=1e-10)


def test_tilted_free_strain_is_the_turned_tensor():
    ht = HygrothermalProperties.from_vectors([2e-6, 3e-5, 3.2e-5, 1e-6, -2e-6, 4e-6], [0.0, 4e-3, 4e-3, 0, 0, 0])
    mat = GeneralSolidMaterial(_random_spd(), hygrothermal=ht)
    th, al, ph = 30.0, 50.0, 20.0
    eps = mat.free_strain_in_section(10.0, 0.01, th, al, tilt_deg=ph)
    # the stress of the free strain held is the material-axis stress turned by the Bond matrix
    m = np.asarray(ht.alpha_vector()) * 10.0 + np.asarray(ht.beta_vector()) * 0.01
    T = bond_matrix_3d(material_axes(th, al, ph))
    assert mat.stiffness_in_section(th, al, ph) @ eps == pytest.approx(T @ (mat.stiffness() @ m), rel=1e-10)


# ---------------------------------------------------------------------- derivatives
def _tilted_box(ply_tilt: float, d: float = 0.0, ply: int = 1):
    sec, lams = _box()
    mesh = SectionMesh.from_thin_walled(sec, lams, elements_along=3)
    tilt = [ply_tilt + (d if t == (1, ply) else 0.0) for t in mesh.plies]
    return mesh.with_tilt(tilt)


def test_material_tilt_derivative_matches_finite_differences():
    mat = GeneralSolidMaterial(_random_spd())
    for kind in ("angle", "tilt"):
        h = 1e-3
        dC = material_derivative(mat, 30.0, 40.0, 15.0, kind)
        args = [(30.0 + h, 40.0, 15.0), (30.0 - h, 40.0, 15.0)] if kind == "angle" else \
            [(30.0, 40.0, 15.0 + h), (30.0, 40.0, 15.0 - h)]
        fd = (mat.stiffness_in_section(*args[0]) - mat.stiffness_in_section(*args[1])) / (2 * h)
        assert np.abs(dC - fd).max() <= 1e-7 * np.abs(fd).max()


def test_section_tilt_derivative_matches_finite_differences():
    h = 1e-2
    an = SolidSectionAnalysis(_tilted_box(12.0))
    d = solid_section_derivative(an, TiltParameter(1, 1), benscoter=True, geometric=True)
    plus, minus = (_values(SolidSectionAnalysis(_tilted_box(12.0, s))) for s in (h, -h))
    _check(_exact(d), plus, minus, h, 1e-5)
    assert d.parameter.label == "L1.p2.tilt"


def test_angle_derivative_of_a_tilted_ply_matches_finite_differences():
    h = 1e-2
    mesh = _tilted_box(12.0)
    an = SolidSectionAnalysis(mesh)
    d = solid_section_derivative(an, LayupParameter(1, 1, "angle"))

    def turned(s):
        m = _tilted_box(12.0)
        m.theta = [t + (s if p == (1, 1) else 0.0) for t, p in zip(m.theta, m.plies)]
        return SolidSectionAnalysis(m)

    plus, minus = _values(turned(h)), _values(turned(-h))
    ex = _exact(d)
    _check({k: ex[k] for k in ("stiffness", "mass")}, plus, minus, h, 1e-5)


def test_tilt_stress_derivative_matches_finite_differences():
    h = 1e-3
    an = SolidSectionAnalysis(_tilted_box(12.0))
    ds = point_stress_derivative(an, TiltParameter(1, 1))
    F = np.array([1e3, 2e2, -3e2, 50.0, 80.0, 40.0])
    sp, sm = (SolidSectionAnalysis(_tilted_box(12.0, s)).point_stresses(F) for s in (h, -h))
    fd = np.array([(p.stress_material - q.stress_material) / (2 * h) for p, q in zip(sp, sm)])
    ex = ds @ F
    assert np.abs(ex - fd).max() <= 1e-5 * np.abs(fd).max()


def test_thin_walls_refuse_a_tilt():
    _, lams = _box()
    with pytest.raises(ValueError, match="tilt"):
        laminate_derivative(lams[1], TiltParameter(1, 0))


# ---------------------------------------------------------------------- helical fibres
STRIP_B, STRIP_T, E = 0.1, 0.001, 70e9
EPS, K_Z = 2, 5                                         # frame B rows of example 41


def _helical_model(k):
    """Example 41's helical-fibre model: each fibre at ``y`` on its helix, ``tan a = k y``."""
    y, w = np.polynomial.legendre.leggauss(60)
    y, w = y * STRIP_B / 2, w * STRIP_B / 2 * STRIP_T
    c = 1.0 / (1.0 + (k * y) ** 2) ** 2
    return E * np.sum(w * c), E * np.sum(w * k * y * y * c), E * np.sum(w * (k * y * y) ** 2 * c)


def test_helical_tilt_of_a_strip_and_a_tube():
    mesh = SectionMesh.rectangle(STRIP_B, STRIP_T, 10, 1, ORTHO)
    tilt = mesh.helical_tilt((0.0, 0.0, 2.0))
    y = np.array([mesh.nodes[c].mean(axis=0)[0] for c in mesh.elements])
    assert tilt == pytest.approx(np.degrees(np.arctan(-2.0 * y)), abs=1e-12)   # k1 = -k_Z
    assert mesh.helical_tilt((0.3, -0.2, 0.0)) == [0.0] * 10                      # curvature alone tilts nothing


@pytest.mark.parametrize("kb, tol", [(0.1, 2e-3), (0.5, 2e-3), (1.0, 1.5e-2)])
def test_pretwisted_strip_with_helical_fibres_follows_the_helical_model(kb, tol):
    """Fibres stiff along ``1``, the strip held in its plane by ``E2`` (its width), every other
    modulus a thousandth: the helical fibres carry the strip as the isotropic one's do."""
    r = 1e-3
    fibre = SolidMaterial(E, E, r * E, r * E, r * E, r * E, 0.0, 0.0, 0.0)
    mesh = SectionMesh.rectangle(STRIP_B, STRIP_T, 80, 1, fibre)
    K0 = axes.from_engine(SolidSectionAnalysis(mesh).stiffness)
    k = kb / STRIP_B
    ic = (0.0, 0.0, k)
    EA, C, D = _helical_model(k)
    K = axes.from_engine(SolidSectionAnalysis(mesh.with_helical_fibres(ic), initial_curvature=ic).stiffness)
    assert K[EPS, EPS] == pytest.approx(EA, rel=tol)
    assert K[EPS, K_Z] == pytest.approx(C, rel=tol)
    assert K[K_Z, K_Z] - K0[K_Z, K_Z] == pytest.approx(D, rel=tol)
    # fibres left in the section frame miss the helix
    Ks = axes.from_engine(SolidSectionAnalysis(mesh, initial_curvature=ic).stiffness)
    assert Ks[EPS, EPS] < 0.7 * EA


# ---------------------------------------------------------------------- writers
def test_writers_refuse_what_their_formats_cannot_hold(tmp_path):
    from anisotropic_section_model.external.becas import write_becas
    from anisotropic_section_model.solid.from_geometry import write_section_mesh_2d

    general = SectionMesh.rectangle(0.04, 0.02, 2, 2, GeneralSolidMaterial(_random_spd()))
    tilted = SectionMesh.rectangle(0.04, 0.02, 2, 2, ORTHO).with_tilt([5.0] * 4)
    for mesh, word in ((general, "general"), (tilted, "tilt")):
        with pytest.raises(ValueError, match=word):
            write_becas(mesh, tmp_path / "becas")
        with pytest.raises(ValueError, match=word):
            write_section_mesh_2d(str(tmp_path / "mesh.txt"), {1: mesh})
