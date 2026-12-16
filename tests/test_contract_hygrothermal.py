"""Thermal and moisture loads in the section contract (step 6.3, contract 3.7):
``SectionAnalysis.hygrothermal`` and the matching ``mode_basis.loads``.

- Thin walls and a 2D mesh: each named load's free beam strains and forces are the engine's,
  mapped to B like the strains, and ``forces = stiffness @ free_strains`` in B.
- Linear in the load: a doubled state gives doubled fields (a beam code scales by amplitude).
- With a mode basis the same names' load vectors are in ``mode_basis.loads``, mapped with it.
- ``with_pretwist`` and ``with_taper`` refuse a section that carries loads; a section without
  loads has ``hygrothermal is None``.
"""

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model import SECTION_API_VERSION, axes
from anisotropic_section_model.section_analysis import SectionAnalysis, SectionHygrothermal
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

HOT = HygrothermalState(delta_temperature=100.0)


def _iso(E, nu, a):
    G = E / (2 * (1 + nu))
    return card_from_constants(E, E, G, nu, G, G, hygrothermal=HygrothermalProperties(a, a))


def _box():
    w, h = 0.4, 0.2
    pts = {1: (-w / 2, -h / 2), 2: (w / 2, -h / 2), 3: (w / 2, h / 2), 4: (-w / 2, h / 2)}
    return MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 2 if i == 1 else 1) for i in range(1, 5)])


@pytest.fixture(scope="module")
def thin():
    lams = {1: WallLaminate([make_ply(_iso(70e9, 0.3, 23e-6), 4e-3)]),
            2: WallLaminate([make_ply(_iso(200e9, 0.3, 12e-6), 3e-3)])}
    return ThinWalledSectionAnalysis(_box(), lams)


@pytest.fixture(scope="module")
def strip():
    lam = WallLaminate([make_ply(_iso(200e9, 0.3, 12e-6), 1e-3), make_ply(_iso(70e9, 0.3, 23e-6), 1.5e-3)])
    geo = MidlineGeometry({1: (-0.01, 0.0), 2: (0.01, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=6, rows_per_ply=1))


def test_contract_minor_is_3_7():
    assert SECTION_API_VERSION >= (3, 7)


def test_thin_walled_loads_are_the_engine_free_beam_in_b(thin):
    field = LinearSectionField(10.0, (300.0, -150.0))
    sa = SectionAnalysis.from_thin_walled(thin, hygrothermal={"hot": HOT, "gradient": field})
    assert set(sa.hygrothermal) == {"hot", "gradient"}
    for name, load in (("hot", HOT), ("gradient", field)):
        h = sa.hygrothermal[name]
        assert isinstance(h, SectionHygrothermal)
        r = thin.hygrothermal(load)
        np.testing.assert_allclose(h.free_strains, axes.from_engine(r.free_strains), rtol=0, atol=1e-18)
        np.testing.assert_allclose(h.forces, sa.stiffness @ h.free_strains, rtol=1e-9,
                                   atol=1e-9 * np.abs(h.forces).max())
    # a stiffer bottom wall under a uniform change bends the free box: not just a stretch
    assert np.abs(sa.hygrothermal["hot"].free_strains[[3, 4]]).max() > 1e-6


def test_fields_are_linear_in_the_load(thin):
    sa = SectionAnalysis.from_thin_walled(thin, hygrothermal={
        "one": LinearSectionField(10.0, (300.0, -150.0), 0.01, (0.1, 0.0)),
        "two": LinearSectionField(20.0, (600.0, -300.0), 0.02, (0.2, 0.0))})
    one, two = sa.hygrothermal["one"], sa.hygrothermal["two"]
    np.testing.assert_allclose(two.free_strains, 2 * one.free_strains, rtol=1e-12, atol=1e-20)
    np.testing.assert_allclose(two.forces, 2 * one.forces, rtol=1e-12, atol=1e-9)


def test_solid_loads_and_mode_basis_vectors(strip):
    sa = SectionAnalysis.from_solid(strip, mode_basis="beam", hygrothermal={"hot": HOT})
    h = sa.hygrothermal["hot"]
    r = strip.hygrothermal(HOT)
    np.testing.assert_allclose(h.free_strains, axes.from_engine(r.free_strains), rtol=0, atol=1e-18)
    np.testing.assert_allclose(h.forces, sa.stiffness @ h.free_strains, rtol=1e-9, atol=1e-9 * np.abs(h.forces).max())
    # the basis' vector is the engine one, mapped with the basis
    engine = solid_mode_basis(strip, "beam", loads={"hot": HOT})
    assert set(sa.mode_basis.loads) == {"hot"}
    want = sa.mode_basis.loads["hot"]
    from anisotropic_section_model.section_analysis import B_FRAME, _D6

    np.testing.assert_allclose(want, engine.mapped(_D6, B_FRAME).loads["hot"], rtol=0, atol=0)
    # the axial row on q' (u_Z') is the eigenstress resultant int tau_T: for isotropic layers
    # of one Poisson ratio that is the held force N_T over (1 - 2 nu), the basis' plane fields
    # carrying no Poisson contraction (R14.10); the beam's own N_T has the section relax in plane
    assert want[2] == pytest.approx(h.forces[2] / (1 - 2 * 0.3), rel=1e-9)


def test_no_loads_means_none(thin, strip):
    assert SectionAnalysis.from_thin_walled(thin).hygrothermal is None
    sa = SectionAnalysis.from_solid(strip, mode_basis="beam")
    assert sa.hygrothermal is None and sa.mode_basis.loads == {}


def test_station_modifiers_refuse_a_section_with_loads(thin):
    sa = SectionAnalysis.from_thin_walled(thin, hygrothermal={"hot": HOT})
    with pytest.raises(NotImplementedError, match="with_pretwist"):
        sa.with_pretwist(0.05)
    # without loads the modifier works as before
    assert SectionAnalysis.from_thin_walled(thin).with_pretwist(0.05).hygrothermal is None


def test_the_contract_carries_a_tapered_section_s_loads(strip):
    """A tapered section's free beam (R14 section 3f) goes into the contract as a station's;
    its mode basis carries the load vectors' rates along the beam."""
    tapered = SolidSectionAnalysis(strip.mesh, taper_rates=np.full(strip.mesh.nodes.shape, 0.01))
    h = SectionAnalysis.from_solid(tapered, hygrothermal={"hot": HOT}).hygrothermal["hot"]
    r = tapered.hygrothermal(HOT)
    assert np.abs(np.asarray(h.forces)).max() > 0.0
    assert np.linalg.norm(h.forces) == pytest.approx(np.linalg.norm(r.forces), rel=1e-12)
    mb = SectionAnalysis.from_solid(tapered, hygrothermal={"hot": HOT}, mode_basis="beam").mode_basis
    assert set(mb.load_rates) == {"hot"} and mb.stiffness_rate is not None
