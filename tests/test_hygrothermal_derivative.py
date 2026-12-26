"""Layup derivatives of the free beam under a thermal load and of superposed thermal exposures (B3, R8 section 3.11).

- Exposure derivatives with a thermal load superposed on section forces, against five-point
  differences of the rebuilt check, for a ply's angle and thickness.
- A parameter that tags no element gives zeros.
- A distributed load's block is the load solver's derivative in material axes (B3.3).
The derivative grid (``tests/test_coverage_grid.py``) checks the free beam and the superposed
stresses on every geometry, tapered ones included.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from laminate_constitutive_model.laminate_mechanics import Ply
from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.solid.section_loads import SectionLoad
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter


_PLIES = [(30.0, 1e-3), (-30.0, 1e-3), (0.0, 1e-3), (60.0, 1e-3)]
_GEOMETRY = MidlineGeometry({1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)},
                            [MidlineWall(w, w, w % 4 + 1, 1) for w in range(1, 5)])
_STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
_FIELD = LinearSectionField(50.0, (300.0, -800.0))
_FORCES = np.array([2e3, -1e3, 5e4, 3e3, -2e3, 1e3])


def _mesh(param=None, h=0.0) -> SectionMesh:
    cfrp = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
    plies = [(a + (h if param is not None and param.kind == "angle" and j == param.ply else 0.0),
              t + (h if param is not None and param.kind == "thickness" and j == param.ply else 0.0))
             for j, (a, t) in enumerate(_PLIES)]
    mesh = SectionMesh.from_thin_walled(_GEOMETRY, {1: WallLaminate([Ply(cfrp, t, a) for a, t in plies])},
                                        elements_along=2)
    hp = HygrothermalProperties(-0.5e-6, 30e-6)
    return dataclasses.replace(mesh, materials={k: dataclasses.replace(m, hygrothermal=hp)
                                                for k, m in mesh.materials.items()})


def _check(param=None, h=0.0, **kw) -> SectionStrength:
    return SectionStrength.from_solid(SolidSectionAnalysis(_mesh(param, h), **kw), _STRENGTH, loads={"hot": _FIELD})


@pytest.mark.parametrize("param, h", [(LayupParameter(1, 0, "angle"), 0.5), (LayupParameter(1, 2, "thickness"), 6e-5)])
def test_superposed_exposure_derivative_matches_differences(param, h):
    loads = {"hot": 0.7}
    d = _check().derivative(param, _FORCES, loads=loads, criteria=("tsai_wu",))
    ex = {s: _check(param, s * h).evaluate(_FORCES, loads=loads).exposures["tsai_wu"] for s in (-2, -1, 1, 2)}
    fd = (ex[-2] - 8.0 * ex[-1] + 8.0 * ex[1] - ex[2]) / (12.0 * h)
    assert np.abs(d.d_exposures["tsai_wu"] - fd).max() <= 1e-5 * np.abs(fd).max()
    ds = _check().stress_derivative(param, _FORCES, loads=loads)
    np.testing.assert_allclose(ds, d.d_stress, rtol=0, atol=1e-12 * np.abs(ds).max())


@pytest.mark.parametrize("param, h", [(LayupParameter(1, 0, "angle"), 0.5), (LayupParameter(1, 2, "thickness"), 6e-5)])
def test_free_strain_derivative_of_a_section_that_turns_and_tapers(param, h):
    at = _mesh().nodes
    V = 0.05 * np.column_stack([-at[:, 1] + 0.2 * at[:, 0], at[:, 0]])
    d = hygrothermal_derivative(SolidSectionAnalysis(_mesh(), taper_rates=V), _FIELD, param).free_strains
    psi = {s: SolidSectionAnalysis(_mesh(param, s * h), taper_rates=V).hygrothermal(_FIELD).free_strains
           for s in (-2, -1, 1, 2)}
    fd = (psi[-2] - 8.0 * psi[-1] + 8.0 * psi[1] - psi[2]) / (12.0 * h)
    assert np.abs(fd[5]) > 1e-3 * np.abs(fd).max()
    np.testing.assert_allclose(d, fd, rtol=0, atol=1e-5 * np.abs(fd).max())


def test_parameter_that_tags_nothing_gives_zeros():
    an = SolidSectionAnalysis(_mesh())
    d = hygrothermal_derivative(an, HygrothermalState(delta_temperature=80.0), LayupParameter(7, 0, "angle"))
    assert not np.any(d.free_strains) and not np.any(d.stresses_material)


def test_distributed_load_block_is_the_load_solvers_derivative():
    from anisotropic_section_model.solid.section_loads_derivative import section_load_derivative

    mesh = _mesh()
    an = SolidSectionAnalysis(mesh)
    weight = SectionLoad.gravity(mesh, (0.0, -9.81, 0.0))
    check = SectionStrength.from_solid(an, _STRENGTH, loads={"weight": weight})
    param = LayupParameter(1, 0, "angle")
    ref = section_load_derivative(an, weight, param).stresses_material
    np.testing.assert_allclose(check.load_influence_derivative(param)["weight"], ref, rtol=0,
                               atol=1e-12 * np.abs(ref).max())
