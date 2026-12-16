"""Layup derivatives of the free beam under a thermal load and of superposed thermal exposures (B3, R8 section 3.11).

- Exposure derivatives with a thermal load superposed on section forces, against five-point
  differences of the rebuilt check, for a ply's angle and thickness.
- A parameter that tags no element gives zeros; a tapered section and a distributed load
  refuse with the package that will add them (B3.3).
The derivative grid (``tests/test_coverage_grid.py``) checks the free beam and the superposed
stresses on every untapered geometry.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.ply_failure import material_strength
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis
from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.solid.section_loads import SectionLoad
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.laminate import Ply, PlyMaterial
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

pytestmark = pytest.mark.filterwarnings("ignore::DeprecationWarning")

_PLIES = [(30.0, 1e-3), (-30.0, 1e-3), (0.0, 1e-3), (60.0, 1e-3)]
_GEOMETRY = MidlineGeometry({1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)},
                            [MidlineWall(w, w, w % 4 + 1, 1) for w in range(1, 5)])
_STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
_FIELD = LinearSectionField(50.0, (300.0, -800.0))
_FORCES = np.array([2e3, -1e3, 5e4, 3e3, -2e3, 1e3])


def _mesh(param=None, h=0.0) -> SectionMesh:
    cfrp = PlyMaterial(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
    plies = [(a + (h if param is not None and param.kind == "angle" and j == param.ply else 0.0),
              t + (h if param is not None and param.kind == "thickness" and j == param.ply else 0.0))
             for j, (a, t) in enumerate(_PLIES)]
    mesh = SectionMesh.from_thin_walled(_GEOMETRY, {1: WallLaminate([Ply(cfrp, a, t) for a, t in plies])},
                                        elements_along=2)
    hp = HygrothermalProperties(-0.5e-6, 30e-6)
    return dataclasses.replace(mesh, materials={k: dataclasses.replace(m, hygrothermal=hp)
                                                for k, m in mesh.materials.items()})


def _check(param=None, h=0.0, **kw) -> SectionStrength:
    return SectionStrength.from_solid(SolidSectionAnalysis(_mesh(param, h), **kw), _STRENGTH, loads={"hot": _FIELD})


@pytest.mark.parametrize("param, h", [(LayupParameter(1, 0, "angle"), 0.5), (LayupParameter(1, 2, "thickness"), 3e-6)])
def test_superposed_exposure_derivative_matches_differences(param, h):
    loads = {"hot": 0.7}
    d = _check().derivative(param, _FORCES, loads=loads, criteria=("tsai_wu",))
    ex = {s: _check(param, s * h).evaluate(_FORCES, loads=loads).exposures["tsai_wu"] for s in (-2, -1, 1, 2)}
    fd = (ex[-2] - 8.0 * ex[-1] + 8.0 * ex[1] - ex[2]) / (12.0 * h)
    assert np.abs(d.d_exposures["tsai_wu"] - fd).max() <= 1e-5 * np.abs(fd).max()
    ds = _check().stress_derivative(param, _FORCES, loads=loads)
    np.testing.assert_allclose(ds, d.d_stress, rtol=0, atol=1e-12 * np.abs(ds).max())


def test_parameter_that_tags_nothing_gives_zeros():
    an = SolidSectionAnalysis(_mesh())
    d = hygrothermal_derivative(an, HygrothermalState(delta_temperature=80.0), LayupParameter(7, 0, "angle"))
    assert not np.any(d.free_strains) and not np.any(d.stresses_material)


def test_tapered_section_and_distributed_load_refuse():
    mesh = _mesh()
    an = SolidSectionAnalysis(mesh, taper_rates=0.1 * mesh.nodes)
    with pytest.raises(NotImplementedError, match="B3.3"):
        hygrothermal_derivative(an, _FIELD, LayupParameter(1, 0, "angle"))
    check = SectionStrength.from_solid(SolidSectionAnalysis(mesh), _STRENGTH,
                                       loads={"weight": SectionLoad.gravity(mesh, (0.0, -9.81, 0.0))})
    with pytest.raises(NotImplementedError, match="B3.3"):
        check.load_influence_derivative(LayupParameter(1, 0, "angle"))
