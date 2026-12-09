"""laminate-constitutive-model plugs into the section code: laminates, materials and failure."""

from pathlib import Path

import numpy as np
import pytest

from laminate_constitutive_model import (
    ElasticProperties3D,
    Laminate,
    MaterialCard,
    StrengthProperties3D,
    integrate_abd,
)
from laminate_constitutive_model.laminate_kinematics import integrate_shear

from anisotropic_section_model.ply_failure import PlyStrength, exposures
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.thin_walled.laminate import PlyMaterial, WallLaminate

ELASTIC = ElasticProperties3D(E1=135e9, E2=9.5e9, E3=9.8e9, v12=0.30, v23=0.42, v13=0.29,
                              G12=5.2e9, G23=3.3e9, G13=5.0e9)
CARD = MaterialCard("cfrp", ELASTIC, StrengthProperties3D(Xt=1500e6, Xc=900e6, Yt=27e6, Yc=200e6, S12=80e6),
                    density=1550.0)


def test_wall_laminate_from_lcm_laminate_has_the_same_stiffness():
    lam = Laminate.from_angles(CARD, [0, 45, -45, 90, 30], 0.25e-3)
    wall = WallLaminate.from_laminate(lam)
    abd = integrate_abd(lam)
    assert np.allclose(wall.ABD(), abd, rtol=1e-13, atol=1e-12 * np.abs(abd).max())
    swap = np.array([[0, 1], [1, 0]])  # LCM [gamma_yz, gamma_xz] -> wall [gamma_xn, gamma_sn]
    assert np.allclose(wall.H(), wall.shear_correction * swap @ integrate_shear(lam) @ swap, rtol=1e-13)
    assert wall.mass_per_area == pytest.approx(1550.0 * lam.thickness)
    assert [p.angle for p in wall.plies] == [0, 45, -45, 90, 30]
    assert wall.plies == tuple(lam.plies)  # the LCM plies, as they are


def test_offset_laminates_keep_their_eccentricity():
    """The wall law is about the laminate's reference surface, as the shell's ABD is."""
    lam = Laminate.from_angles(CARD, [0, 90], 1e-3, offset=1e-3)
    wall = WallLaminate.from_laminate(lam)
    assert wall.offset == 1e-3
    abd = integrate_abd(lam)
    assert np.allclose(wall.ABD(), abd, rtol=1e-12, atol=1e-12 * np.abs(abd).max())
    centred = WallLaminate.from_laminate(lam.with_offset(0.0))
    assert np.allclose(wall.A(), centred.A(), rtol=1e-13)
    assert np.allclose(wall.B(), centred.B() + 1e-3 * centred.A(), rtol=1e-12, atol=1e-12 * np.abs(wall.B()).max())


def test_materials_from_lcm():
    ply = PlyMaterial.from_material_card(CARD)
    assert np.allclose(ply.reduced_stiffness(), ELASTIC.reduced_stiffness(), rtol=1e-14)
    solid = SolidMaterial.from_material_card(CARD)
    assert solid.rho == 1550.0
    assert np.allclose(solid.stiffness(), ELASTIC.stiffness_matrix(), rtol=1e-12)


def test_strength_from_lcm():
    st = PlyStrength.from_strength_properties(CARD.strength, p_TT=0.3)
    assert (st.Xt, st.Yc, st.S12, st.s23, st.p_TT) == (1500e6, 200e6, 80e6, 80e6, 0.3)


def test_exposures_match_the_criteria_moved_from_1d_fem():
    """The criteria now come from laminate-constitutive-model. The reference is what 1d-fem's
    own implementation gave (``tests/data/ply_failure_1dfem.npz``, made before the swap)."""
    ref = np.load(Path(__file__).parent / "data" / "ply_failure_1dfem.npz")
    s = ref["stress"]
    for i, kw in enumerate(({}, {"S23": 60e6, "Zt": 40e6, "F_star": 0.2, "p_TL_t": 0.35, "p_TL_c": 0.3})):
        new = exposures(s, PlyStrength(Xt=1500e6, Xc=900e6, Yt=27e6, Yc=200e6, S12=80e6, **kw))
        for key in ("max_stress", "tsai_wu", "hashin", "puck", "puck_angle", "exposure"):
            assert np.allclose(new[key], ref[f"{i}_{key}"], rtol=1e-12, atol=0.0), key
        for key in ("max_stress_mode", "hashin_mode", "puck_mode"):
            assert list(new[key]) == list(ref[f"{i}_{key}"]), key


def test_deprecated_ply_classes_warn_and_give_the_same_wall():
    """``PlyMaterial`` and ``Ply`` are deprecated for LCM's ``MaterialCard`` and ``Ply``; a wall
    built from them keeps them in ``plies`` and is the same as one built from LCM plies."""
    from laminate_constitutive_model import Ply as LcmPly

    from anisotropic_section_model.thin_walled.laminate import Ply, card_from_constants

    with pytest.warns(DeprecationWarning, match="0.19.0"):
        mat = PlyMaterial(135e9, 9.5e9, 5.2e9, 0.30, 5.0e9, 3.3e9, rho=1550.0)
    with pytest.warns(DeprecationWarning, match="0.19.0"):
        old = [Ply(mat, a, 0.25e-3) for a in (0, 45, -45, 90)]
    wall_old = WallLaminate(old)
    assert wall_old.plies == tuple(old)
    card = card_from_constants(135e9, 9.5e9, 5.2e9, 0.30, 5.0e9, 3.3e9, rho=1550.0)
    wall_new = WallLaminate([LcmPly(card, 0.25e-3, a) for a in (0, 45, -45, 90)])
    assert np.array_equal(wall_old.ABD(), wall_new.ABD())
    assert np.array_equal(wall_old.H(), wall_new.H())
    assert wall_old.mass_per_area == wall_new.mass_per_area
    assert [p.angle for p in wall_old.lcm_plies] == [0, 45, -45, 90]


def test_lcm_strengths_give_the_ply_strength_exposures():
    """``StrengthProperties3D`` with the ``tsai_wu_interaction`` and ``puck`` keywords gives what
    a ``PlyStrength`` with the same parameters gives."""
    from laminate_constitutive_model.laminate_ply_exposure import PuckParameters

    from anisotropic_section_model.ply_failure import exposure_gradients

    ref = np.load(Path(__file__).parent / "data" / "ply_failure_1dfem.npz")
    s = ref["stress"]
    old = PlyStrength(Xt=1500e6, Xc=900e6, Yt=27e6, Yc=200e6, S12=80e6, S23=60e6, Zt=40e6, F_star=0.2,
                      p_TL_t=0.35, p_TL_c=0.3)
    new = StrengthProperties3D(Xt=1500e6, Xc=900e6, Yt=27e6, Yc=200e6, S12=80e6, S23=60e6, Zt=40e6)
    params = {"tsai_wu_interaction": 0.2, "puck": PuckParameters(0.35, 0.3, 0.25)}
    a, b = exposures(s, old), exposures(s, new, **params)
    for key in ("max_stress", "tsai_wu", "hashin", "puck", "puck_angle", "exposure"):
        assert np.array_equal(a[key], b[key]), key
        assert np.allclose(b[key], ref[f"1_{key}"], rtol=1e-12, atol=0.0), key
    ga = exposure_gradients(s, old, ("tsai_wu", "puck"))
    gb = exposure_gradients(s, new, ("tsai_wu", "puck"), **params)
    assert np.array_equal(ga["tsai_wu_gradient"], gb["tsai_wu_gradient"])
    assert np.array_equal(ga["puck_gradient"], gb["puck_gradient"])
    # without the keywords an LCM strength takes LCM's defaults (F_star = -1/2)
    assert not np.allclose(exposures(s, new)["tsai_wu"], b["tsai_wu"])


def test_make_ply_is_an_lcm_ply():
    from laminate_constitutive_model import Ply as LcmPly

    from anisotropic_section_model.thin_walled.laminate import make_ply

    p = make_ply(CARD, 0.25e-3, 45)
    assert isinstance(p, LcmPly) and (p.material, p.thickness, p.angle) == (CARD, 0.25e-3, 45.0)


def test_material_strength_replaces_ply_strength():
    """``material_strength`` gives LCM's ``MaterialStrength`` with ``PlyStrength``'s defaults, and
    the same exposures; ``PlyStrength`` is deprecated and converts to it."""
    from laminate_constitutive_model import MaterialStrength, PuckParameters

    from anisotropic_section_model.ply_failure import is_strength, material_strength

    ref = np.load(Path(__file__).parent / "data" / "ply_failure_1dfem.npz")
    s = ref["stress"]
    args = dict(Xt=1500e6, Xc=900e6, Yt=27e6, Yc=200e6, S12=80e6, Zt=40e6, F_star=0.2, p_TL_t=0.35, p_TL_c=0.3)
    with pytest.warns(DeprecationWarning, match="0.19.0"):
        old = PlyStrength(**args)
    new = material_strength(**args)
    assert isinstance(new, MaterialStrength) and is_strength(new)
    assert new == old.material_strength()
    assert new.strength.S23 == pytest.approx(200e6 / 2.5) and new.strength.S13 == 80e6
    assert (new.tsai_wu_interaction, new.puck) == (0.2, PuckParameters(0.35, 0.3, 0.25))
    assert material_strength(**{**args, "F_star": -0.5}).tsai_wu_interaction == "tsai-wu"
    a, b = exposures(s, old), exposures(s, new)
    for key in ("max_stress", "tsai_wu", "hashin", "puck", "puck_angle", "exposure"):
        assert np.array_equal(a[key], b[key]), key
    # a MaterialStrength keeps its own settings, as PlyStrength did
    c = exposures(s, new, tsai_wu_interaction="hoffman")
    assert np.array_equal(c["tsai_wu"], b["tsai_wu"])
    with pytest.raises(ValueError):
        material_strength(**{**args, "F_star": 1.0})


def test_wall_rotations_are_lcm_rotations():
    """The solid wall rotation and the thin-walled ply rotations are LCM's, equal to the
    formulas this package had."""
    from laminate_constitutive_model import bond_matrix_3d

    from anisotropic_section_model.solid.material import bond_matrix, material_axes
    from anisotropic_section_model.thin_walled.laminate import shear_rotation, strain_rotation

    for th, al in ((0.0, 0.0), (30.0, 73.0), (-45.0, 200.0), (90.0, -35.0)):
        t, a = np.deg2rad(th), np.deg2rad(al)
        x, s_ = np.array([1.0, 0, 0]), np.array([0.0, np.cos(a), np.sin(a)])
        e1, e2 = np.cos(t) * x + np.sin(t) * s_, -np.sin(t) * x + np.cos(t) * s_
        assert np.allclose(material_axes(th, al), np.column_stack([e1, e2, np.cross(x, s_)]), atol=1e-15)
        c, s = np.cos(t), np.sin(t)
        assert np.allclose(strain_rotation(t), [[c * c, s * s, c * s], [s * s, c * c, -c * s],
                                                [-2 * c * s, 2 * c * s, c * c - s * s]], atol=1e-15)
        assert np.allclose(shear_rotation(t), [[c, s], [-s, c]], atol=1e-15)
    R = material_axes(30.0, 73.0)
    with pytest.warns(DeprecationWarning, match="bond_matrix_3d"):
        assert np.array_equal(bond_matrix(R), bond_matrix_3d(R))
