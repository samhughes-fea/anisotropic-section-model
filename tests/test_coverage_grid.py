"""Coverage grid of the solid engine (G0, A2 of the parity plan): every output on every
section geometry.

One rate-dependent operator serves straight, curved, twisted and tapered sections in any
combination, so no output may refuse a geometry. Each cell builds one output on one
geometry and checks that it is finite. A refusal (``NotImplementedError``) fails the grid
unless the cell is in ``EXCLUDED``, whose entries say why and where the work is planned.
They are strict expected failures, so an excluded cell that starts to work fails too, and
the entry must then be removed.

Not in the grid: layup derivatives on curved and tapered sections (parity plan B3, a
package of its own) and the thin-walled engine (phase 3).
"""

from __future__ import annotations

import dataclasses
from typing import Callable, Dict, Tuple

import numpy as np
import pytest
from laminate_constitutive_model import DampingProperties, HygrothermalProperties, HygrothermalState

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.hygrothermal_rate import hygrothermal_gradient
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_loads import SectionLoad, SectionLoads
from anisotropic_section_model.solid.spectrum import SectionSpectrum

CARBON = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0),
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6),
                             damping=DampingProperties.uniform(0.01))
MESH = SectionMesh.rectangle(0.3, 0.1, 6, 3, CARBON, theta=30.0)
HOT = HygrothermalState(delta_temperature=100.0)
RATE = HygrothermalState(delta_temperature=20.0)

#: initial rates (engine frame) and whether the section is tapered
GEOMETRIES: Dict[str, Tuple[Tuple[float, float, float], bool]] = {
    "straight": ((0.0, 0.0, 0.0), False),
    "curved": ((0.0, -1.0, 0.5), False),
    "twisted": ((0.8, 0.0, 0.0), False),
    "curved and twisted": ((0.8, -1.0, 0.5), False),
    "tapered": ((0.0, 0.0, 0.0), True),
    "tapered, curved and twisted": ((0.8, -1.0, 0.5), True),
}


def _rates():
    return 0.1 * np.column_stack([0.15 * MESH.nodes[:, 0], -0.3 * MESH.nodes[:, 1]])


def _analysis(geometry: str) -> SolidSectionAnalysis:
    k, tapered = GEOMETRIES[geometry]
    return SolidSectionAnalysis(MESH, initial_curvature=k if any(k) else None,
                                taper_rates=_rates() if tapered else None)


def _load_kw(an):
    taper = getattr(an, "taper_rates", None)
    kw = {"taper_rates": taper} if taper is not None else {}
    k = getattr(an, "initial_curvature", None)
    if k is not None and any(k):
        kw["initial_curvature"] = k
    return kw


def _gravity(an):
    return SectionLoads(an).response(SectionLoad.gravity(MESH, (0.0, 0.0, -9.81), **_load_kw(an))).stresses


def _prestress(an):
    spin = SectionLoad.centrifugal(MESH, 1.0, (0.0, 0.0, 1.0), radius=10.0, **_load_kw(an))
    mb = solid_mode_basis(an, "spectral", 2, geometric=True, prestress_loads={"spin": spin})
    return mb.geometric, mb.load_geometric["spin"]


def _spin(an):
    mb = solid_mode_basis(an, "spectral", 2)
    return mb.spin_softening(1.0, (0.0, 0.0, 1.0)), mb.gyroscopic(1.0, (0.0, 0.0, 1.0))


def _stresses(an, **kw):
    return [s.stress for s in an.point_stresses(**kw)]


def _with_thermal(an):
    return _stresses(an, forces=np.zeros(6), hygrothermal=an.hygrothermal(HOT))


#: output -> what it builds from a section
OUTPUTS: Dict[str, Callable] = {
    "6 x 6 and mass": lambda an: (an.stiffness, list(an.mass_properties.values())),
    "Benscoter stiffness": lambda an: an.benscoter_stiffness,
    "stresses of forces": lambda an: _stresses(an, forces=np.ones(6)),
    "stresses of Benscoter strains": lambda an: _stresses(an, benscoter=1e-4 * np.ones(8)),
    "stress at a point": lambda an: an.stress_at(0, 0.2, -0.3, forces=np.ones(6)).stress,
    "damping matrix": lambda an: an.damping_matrix,
    "spectrum": lambda an: [m.lam for m in SectionSpectrum(an, n_modes=2).modes],
    "lateral loads": _gravity,
    "thermal free beam": _with_thermal,
    "thermal end zone": lambda an: HygrothermalEndZone(an, HOT, n_modes=4).traction_residual,
    "thermal varying along the beam": lambda an: hygrothermal_gradient(an, HOT, RATE).free_strains,
    "beam mode basis": lambda an: solid_mode_basis(an, "beam", loads={"hot": HOT}).stiffness,
    "spectral mode basis": lambda an: solid_mode_basis(an, "spectral", 2).stiffness,
    "solid GBT mode basis": lambda an: solid_mode_basis(an, "solid_gbt", 2).stiffness,
    "GBT matrices": lambda an: SolidCrossSectionModes(an, max_modes=2).stiffness(2),
    "section contract": lambda an: SectionAnalysis.from_solid(an, hygrothermal={"hot": HOT}).stiffness,
    "section contract with GBT": lambda an: SectionAnalysis.from_solid(an, gbt_modes=2).gbt_stiffness,
    "section contract with a mode basis": lambda an: SectionAnalysis.from_solid(an, mode_basis="spectral",
                                                                                mode_basis_modes=2).stiffness,
    "prestress geometric stiffness": _prestress,
    "spin softening and Coriolis": _spin,
    "spectrum at a frequency": lambda an: [(m.lam, m.lam_rate) for m in
                                           SectionSpectrum(an, n_modes=2, omega=50.0).modes],
    "cut-on frequencies and frequency limit": lambda an: (SectionSpectrum(an).cut_on_frequencies(3),
                                                          solid_mode_basis(an, "spectral", 2).frequency_limit),
}

_CURVED = ("curved", "twisted", "curved and twisted", "tapered, curved and twisted")
_TAPERED = ("tapered", "tapered, curved and twisted")

#: (output, geometry) -> why it is refused and where the work is planned
EXCLUDED: Dict[Tuple[str, str], str] = {
    **{(o, g): "R5 section 3.10: GBT's kinematics over-stiffen a curved beam's distortion; the spectral "
       "mode basis is the curved route" for g in _CURVED for o in ("GBT matrices", "section contract with GBT")},
}


def _finite(value) -> bool:
    if isinstance(value, (list, tuple)):
        return all(_finite(v) for v in value)
    a = np.asarray(value)
    return a.size > 0 and bool(np.all(np.isfinite(a)))


@pytest.fixture(scope="module")
def analyses():
    return {g: _analysis(g) for g in GEOMETRIES}


@pytest.mark.parametrize("geometry", list(GEOMETRIES))
@pytest.mark.parametrize("output", list(OUTPUTS))
def test_every_output_on_every_geometry(analyses, output, geometry):
    """A cell in ``EXCLUDED`` must still refuse (and is reported as an expected failure);
    every other cell must build a finite output."""
    reason = EXCLUDED.get((output, geometry))
    if reason is not None:
        with pytest.raises(NotImplementedError):
            OUTPUTS[output](analyses[geometry])
        pytest.xfail(f"excluded: {reason}")
    assert _finite(OUTPUTS[output](analyses[geometry]))


def test_the_exclusions_name_cells_of_the_grid():
    for output, geometry in EXCLUDED:
        assert output in OUTPUTS and geometry in GEOMETRIES
