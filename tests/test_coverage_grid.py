"""Coverage grid of the solid engine (G0, A2 of the parity plan): every output on every
section geometry.

One rate-dependent operator serves straight, curved, twisted and tapered sections in any
combination, so no output may refuse a geometry. Each cell builds one output on one
geometry and checks that it is finite. A refusal (``NotImplementedError``) fails the grid
unless the cell is in ``EXCLUDED``, whose entries say why and where the work is planned.
They are strict expected failures, so an excluded cell that starts to work fails too, and
the entry must then be removed.

A second grid (``test_every_derivative_on_every_geometry``) checks the layup derivatives
of the outputs B3 of the parity plan has built so far against differences of rebuilt
sections. Not in the grid: the thin-walled engine (phase 3).
"""

from __future__ import annotations

import dataclasses
from typing import Callable, Dict, Optional, Tuple

import numpy as np
import pytest
from laminate_constitutive_model import DampingProperties, HygrothermalProperties, HygrothermalState

from laminate_constitutive_model.laminate_mechanics import Ply  # noqa: E402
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

#: initial rates (engine frame), whether the section is tapered, and how its material changes
#: along the beam (R18 section 3.8: a steered ply angle or a graded stiffness)
GEOMETRIES: Dict[str, Tuple[Tuple[float, float, float], bool, Optional[str]]] = {
    "straight": ((0.0, 0.0, 0.0), False, None),
    "curved": ((0.0, -1.0, 0.5), False, None),
    "twisted": ((0.8, 0.0, 0.0), False, None),
    "curved and twisted": ((0.8, -1.0, 0.5), False, None),
    "tapered": ((0.0, 0.0, 0.0), True, None),
    "tapered, curved and twisted": ((0.8, -1.0, 0.5), True, None),
    "steered": ((0.0, 0.0, 0.0), False, "steered"),
    "graded": ((0.0, 0.0, 0.0), False, "graded"),
    "steered, graded, tapered, curved and twisted": ((0.8, -1.0, 0.5), True, "both"),
}


def _rates():
    return 0.1 * np.column_stack([0.15 * MESH.nodes[:, 0], -0.3 * MESH.nodes[:, 1]])


def _material_rates(kind: Optional[str]) -> dict:
    """A ply angle turning 10 degrees/m, and the elements of the top row stiffening by 20 %/m."""
    out: dict = {}
    if kind in ("steered", "both"):
        out["angle_rates"] = np.full(len(MESH.elements), 10.0)
    if kind in ("graded", "both"):
        top = MESH.nodes[:, 1].max()
        out["stiffness_rates"] = np.array([0.2 * MESH.element_stiffness(e) if MESH.nodes[c][:, 1].max() >= top - 1e-12
                                           else np.zeros((6, 6)) for e, c in enumerate(MESH.elements)])
        out["loss_stiffness_rates"] = 0.01 * out["stiffness_rates"]
    return out


def _analysis(geometry: str) -> SolidSectionAnalysis:
    k, tapered, material = GEOMETRIES[geometry]
    return SolidSectionAnalysis(MESH, initial_curvature=k if any(k) else None,
                                taper_rates=_rates() if tapered else None, **_material_rates(material))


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


def _second_order(an):
    mb = solid_mode_basis(an, "spectral", 2, geometric_tensor=True, brazier=True)
    return mb.geometric_tensor, mb.brazier[0], mb.brazier[1]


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
    "general prestress and Brazier terms": _second_order,
    "spin softening and Coriolis": _spin,
    "spectrum at a frequency": lambda an: [(m.lam, m.lam_rate) for m in
                                           SectionSpectrum(an, n_modes=2, omega=50.0).modes],
    "cut-on frequencies and frequency limit": lambda an: (SectionSpectrum(an).cut_on_frequencies(3),
                                                          solid_mode_basis(an, "spectral", 2).frequency_limit),
    "spinning spectrum and whirl": lambda an: (
        [(m.lam, m.lam_rate) for m in SectionSpectrum(an, n_modes=2, omega=50.0, spin=(20.0, (1.0, 0.0, 0.0))).modes],
        SectionSpectrum(an, spin=(20.0, (1.0, 0.0, 0.0))).cut_on_frequencies(3)),
}

_CURVED = ("curved", "twisted", "curved and twisted", "tapered, curved and twisted")
_TAPERED = ("tapered", "tapered, curved and twisted")
_MATERIAL = ("steered", "graded", "steered, graded, tapered, curved and twisted")

#: (output, geometry) -> why it is refused and where the work is planned
EXCLUDED: Dict[Tuple[str, str], str] = {
    **{(o, g): "R5 section 3.10: GBT's kinematics over-stiffen a curved beam's distortion; the spectral "
       "mode basis is the curved route" for g in _CURVED + _MATERIAL[2:] for o in ("GBT matrices", "section contract with GBT")},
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


# ---------------------------------------------------------------------- layup derivatives (B3)
#: B3 of the parity plan: every output's layup derivative on every geometry, from the one
#: operator derivative (``solid.operator_derivative``), against central differences of the
#: section rebuilt with the changed ply. B3.1 built the 6 x 6, mass, Benscoter and second-order
#: terms and the ply stresses; B3.2 the damping matrix, loads and thermal outputs; B3.3 the beam
#: and spectral mode bases, the spectrum (with a tapered mode's first-order terms), lateral
#: loads, thermal end zones and a prestress load's geometric stiffness (the solid-GBT basis
#: follows in #344).
from anisotropic_section_model.ply_failure import material_strength  # noqa: E402
from anisotropic_section_model.section_strength import SectionStrength  # noqa: E402
from anisotropic_section_model.solid.layup_sensitivity import (TiltParameter,  # noqa: E402
                                                               solid_section_derivative)
from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative  # noqa: E402
from anisotropic_section_model.solid.mode_basis_derivative import mode_basis_derivative  # noqa: E402
from anisotropic_section_model.solid.end_zone_derivative import end_zone_derivative  # noqa: E402
from anisotropic_section_model.solid.section_loads_derivative import section_load_derivative  # noqa: E402
from anisotropic_section_model.solid.spectrum_derivative import _area, spectrum_derivative  # noqa: E402
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, section_analysis_derivative  # noqa: E402

_CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
_STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
_PLIES = [(30.0, 1e-3), (-30.0, 1e-3), (0.0, 1e-3), (60.0, 1e-3)]
_GEOMETRY = MidlineGeometry({1: (-0.1, -0.05), 2: (0.1, -0.05), 3: (0.1, 0.05), 4: (-0.1, 0.05)},
                            [MidlineWall(w, w, w % 4 + 1, 1) for w in range(1, 5)])

#: (initial rates in frame B, tapered, taper order) of the derivative grid
D_GEOMETRIES = {
    "straight": (None, False, 1),
    "curved": ((0.0, -1.0, 0.5), False, 1),
    "twisted": ((0.0, 0.0, 0.8), False, 1),
    "curved and twisted": ((0.3, -1.0, 0.8), False, 1),
    "tapered": (None, True, 1),
    "tapered, curved and twisted": ((0.3, -1.0, 0.8), True, 1),
    "tapered to second order": (None, True, 2),
    "tapered to second order, curved and twisted": ((0.3, -1.0, 0.8), True, 2),
}
PARAMETERS = {"angle": (LayupParameter(1, 1, "angle"), 0.5), "thickness": (LayupParameter(1, 1, "thickness"), 3e-6),
              "tilt": (TiltParameter(1, 2), 0.1)}


def _box_mesh(param=None, h=0.0) -> SectionMesh:
    plies = [(a + (h if param is not None and param.kind == "angle" and j == param.ply else 0.0),
              t + (h if param is not None and param.kind == "thickness" and j == param.ply else 0.0))
             for j, (a, t) in enumerate(_PLIES)]
    mesh = SectionMesh.from_thin_walled(_GEOMETRY, {1: WallLaminate([Ply(_CFRP, t, a) for a, t in plies])},
                                        elements_along=2)
    if param is not None and param.kind == "tilt":
        tag = (param.laminate_id, param.ply)
        mesh = mesh.with_tilt([h if t is not None and tuple(t) == tag else 0.0 for t in mesh.plies])
    return mesh


_BASE = _box_mesh()
_TAPER = _BASE.nodes * np.array([0.1, -0.2])


def _box(geometry: str, param=None, h=0.0, jet_step=None) -> SolidSectionAnalysis:
    k, tapered, order = D_GEOMETRIES[geometry]
    an = SolidSectionAnalysis(_box_mesh(param, h), initial_curvature=k, taper_rates=_TAPER if tapered else None,
                              taper_order=order)
    if jet_step is not None:
        # the second-order jets difference the operators along the beam with a step that scales
        # with the section's size; the derivative is that of the jets at a held step
        an._JET_STEP = jet_step * float(np.abs(_TAPER).max()) / float(np.ptp(an.mesh.nodes, axis=0).max())
    return an


def _jet_step(an) -> float:
    return an._JET_STEP * float(np.ptp(an.mesh.nodes, axis=0).max()) / float(np.abs(_TAPER).max())


def _section_values(an):
    mp = an.mass_properties
    return {"stiffness": an.stiffness, "benscoter": an.benscoter_stiffness, "geometric": an.geometric_terms,
            "mass": np.array([mp["m"], mp["m"] * mp["y_m"], mp["m"] * mp["z_m"]])}


def _section_derivative(an, param):
    d = solid_section_derivative(an, param, benscoter=True, geometric=True)
    from anisotropic_section_model.section_analysis import _FIELD_MAPS

    return {"stiffness": _FIELD_MAPS["stiffness"](d.stiffness, False),
            "benscoter": _FIELD_MAPS["benscoter_stiffness"](d.benscoter_stiffness, False),
            "geometric": _FIELD_MAPS["geometric_terms"](d.geometric_terms, False),
            "mass": np.array([d.mass["m"], d.mass["mY"], d.mass["mX"]])}


def _engine(name: str, value):
    """A frame-B derivative field in the engine frame, as the solid analysis gives its values."""
    from anisotropic_section_model.section_analysis import _FIELD_MAPS

    return _FIELD_MAPS[name](value, False)


#: the loss factors and expansion of the derivative grid box's twins
_LOSS = DampingProperties.transversely_isotropic(0.002, 0.010, 0.015)
_EXPANSION = HygrothermalProperties(-0.5e-6, 30e-6)
#: a temperature field linear over the section, so a moving point sees a new temperature
_FIELD = LinearSectionField(50.0, (300.0, -800.0))


def _free_beam(an):
    r = an.hygrothermal(_FIELD)
    return {"free_strains": r.free_strains, "forces": r.forces,
            "stresses": np.array([s.stress_material for s in an.point_stresses(hygrothermal=r)])}


def _heated_check(an) -> SectionStrength:
    """A strength check of the heated twin with the field superposed as load ``"hot"``."""
    return SectionStrength.from_solid(_twin(an, hygrothermal=_EXPANSION), _STRENGTH, loads={"hot": _FIELD})


def _free_beam_derivative(an, param):
    d = hygrothermal_derivative(an, _FIELD, param)
    return {"free_strains": d.free_strains, "forces": d.forces, "stresses": d.stresses_material}


def _twin(an, **material) -> SolidSectionAnalysis:
    """``an`` with ``material`` fields set on its material (same geometry, taper order and jet step)."""
    mesh = dataclasses.replace(an.mesh, materials={k: dataclasses.replace(m, **material)
                                                   for k, m in an.mesh.materials.items()})
    out = SolidSectionAnalysis(mesh, initial_curvature=an.initial_curvature, taper_rates=an.taper_rates,
                               taper_order=an.taper_order)
    if "_JET_STEP" in an.__dict__:
        out._JET_STEP = an._JET_STEP
    return out


def _beam_basis(an):
    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    b = solid_mode_basis(an, "beam", loads={"hot": _FIELD}, geometric=True)
    out = {"stiffness": b.stiffness, "mass": b.mass, "damping": b.damping, "mass_blocks": b.mass_blocks,
           "geometric": b.geometric}
    if b.stiffness_rate is not None:
        out.update(stiffness_rate=b.stiffness_rate, mass_rate=b.mass_rate, mass_blocks_rate=b.mass_blocks_rate)
    out.update({f"load {k}": v for k, v in b.loads.items()})
    out.update({f"load rate {k}": v for k, v in b.load_rates.items()})
    return out


def _beam_basis_derivative(an, param):
    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    d = mode_basis_derivative(an, param, "beam", loads={"hot": _FIELD}, geometric=True)
    out = {"stiffness": d.stiffness, "mass": d.mass, "damping": d.damping, "mass_blocks": d.mass_blocks,
           "geometric": d.geometric}
    if d.stiffness_rate is not None:
        out.update(stiffness_rate=d.stiffness_rate, mass_rate=d.mass_rate, mass_blocks_rate=d.mass_blocks_rate)
    out.update({f"load {k}": v for k, v in d.loads.items()})
    out.update({f"load rate {k}": v for k, v in d.load_rates.items()})
    return out


_SPECTRUM_MODES = 4
#: a tapered spectrum mode's first-order terms (R13 sections 6c, 6d)
_FIRST_ORDER = ("lam_rate", "lam_shift", "transport")


def _spectrum(an):
    spec = SectionSpectrum(an, n_modes=_SPECTRUM_MODES)
    ms = spec.modes
    # the area operator of int |g|^2 dA, to turn a rebuilt section's modes to these phases
    out = {"lam": np.array([m.lam for m in ms]), "phi": np.array([m.phi for m in ms]),
           "area": _area(spec.analysis)}
    if spec.tapered is not None:
        out.update({key: np.array([getattr(m, key) for m in ms]) for key in _FIRST_ORDER})
    return out


def _spectrum_derivative(an, param):
    d = spectrum_derivative(SectionSpectrum(an, n_modes=_SPECTRUM_MODES), param)
    out = {"lam": d.lam, "phi": d.phi}
    if d.lam_rate is not None:
        out.update(lam_rate=d.lam_rate, lam_shift=d.lam_shift, transport=d.transport)
    return out


def _matched_spectrum(base, values):
    """``values`` (a rebuilt section's spectrum) in ``base``'s mode order, each mode turned to
    its base mode's phase (the derivative holds the phase, ``spectrum_derivative``)."""
    lam, phi = values["lam"], values["phi"]
    idx = [int(np.argmin(np.abs(lam - lam0))) for lam0 in base["lam"]]
    lam, phi = lam[idx], phi[idx].copy()
    for j in range(len(idx)):
        c = np.vdot(base["phi"][j], base["area"] @ phi[j].ravel())
        phi[j] *= np.conj(c) / abs(c)
    out = {"lam": lam, "phi": phi}
    out.update({key: values[key][idx] for key in _FIRST_ORDER if key in values})
    return out


#: a body force with a rate along the beam, its nodal forces held (built once on the box)
_LATERAL = SectionLoad.body_force(_BASE, (0.0, 2e4, -3e4), rate=(1e3, 0.0, 5e3))


def _lateral(an):
    r = SectionLoads(an).response(_LATERAL)
    return {"force_rate": r.force_rate, "strain_offset": r.strain_offset, "displacement": r.displacement,
            "stresses": np.array([st[3] for st in r.stresses])}


def _lateral_derivative(an, param):
    d = section_load_derivative(an, _LATERAL, param)
    return {"force_rate": d.force_rate, "strain_offset": d.strain_offset, "displacement": d.displacement,
            "stresses": d.stresses}


_ZONE_AT = (0.0, 0.01)


def _end_zones(an):
    an = _twin(an, hygrothermal=_EXPANSION)
    return {end: HygrothermalEndZone(an, _FIELD, n_modes=_SPECTRUM_MODES, end=end) for end in ("free", "clamped")}


def _end_zone(an):
    return {f"{end} at {x}": z.point_stresses(x) for end, z in _end_zones(an).items() for x in _ZONE_AT}


def _end_zone_derivative(an, param):
    out = {}
    for end, z in _end_zones(an).items():
        d = end_zone_derivative(z, param)
        out.update({f"{end} at {x}": d.point_stresses(x) for x in _ZONE_AT})
    return out


_SPECTRAL_MODES = 2


def _basis_values(b, Q=None):
    n = b.mass.shape[0]
    Q = np.eye(n) if Q is None else Q
    Q2 = np.kron(np.eye(2), Q)
    out = {"stiffness": Q2.T @ b.stiffness @ Q2, "mass": Q.T @ b.mass @ Q, "damping": Q2.T @ b.damping @ Q2,
           "mass_blocks": np.einsum("ai,klab,bj->klij", Q, b.mass_blocks, Q),
           "geometric": np.einsum("ai,fab,bj->fij", Q2, b.geometric, Q2)}
    if b.stiffness_rate is not None:
        out.update(stiffness_rate=Q2.T @ b.stiffness_rate @ Q2, mass_rate=Q.T @ b.mass_rate @ Q,
                   mass_blocks_rate=np.einsum("ai,klab,bj->klij", Q, b.mass_blocks_rate, Q))
    out.update({f"load {k}": Q2.T @ v for k, v in b.loads.items()})
    out.update({f"load rate {k}": Q2.T @ v for k, v in b.load_rates.items()})
    out.update({f"load geometric {k}": Q2.T @ v @ Q2 for k, v in b.load_geometric.items()})
    return out


def _spectral_basis(an):
    from anisotropic_section_model.solid.mode_basis import _Operators

    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    b = solid_mode_basis(an, "spectral", _SPECTRAL_MODES, loads={"hot": _FIELD}, geometric=True,
                         prestress_loads={"lateral": _LATERAL})
    out = _basis_values(b)
    # to turn a rebuilt basis's decaying fields to these (their phase is the solver's)
    out["_basis"], out["_metric"] = b, _Operators(an).metric
    return out


def _spectral_basis_derivative(an, param):
    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    d = mode_basis_derivative(an, param, "spectral", _SPECTRAL_MODES, loads={"hot": _FIELD}, geometric=True,
                              prestress_loads={"lateral": _LATERAL})
    out = {"stiffness": d.stiffness, "mass": d.mass, "damping": d.damping, "mass_blocks": d.mass_blocks,
           "geometric": d.geometric}
    if d.stiffness_rate is not None:
        out.update(stiffness_rate=d.stiffness_rate, mass_rate=d.mass_rate, mass_blocks_rate=d.mass_blocks_rate)
    out.update({f"load {k}": v for k, v in d.loads.items()})
    out.update({f"load rate {k}": v for k, v in d.load_rates.items()})
    out.update({f"load geometric {k}": v for k, v in d.load_geometric.items()})
    return out


def _matched_basis(base, values):
    """A rebuilt spectral basis with its decaying fields turned (orthogonal Procrustes in the
    base's metric) to the base's: the parallel transport ``mode_basis_derivative`` follows."""
    b0, b = base["_basis"], values["_basis"]
    nd = sum(1 for lab in b0.labels if lab.kind == "decaying")
    n = b0.mass.shape[0]
    W, _, Vt = np.linalg.svd(b.fields[:, n - nd:].T @ (base["_metric"] @ b0.fields[:, n - nd:]))
    Q = np.eye(n)
    Q[n - nd:, n - nd:] = W @ Vt
    return _basis_values(b, Q)


_GBT_MODES = 2


def _gbt_basis(an):
    from anisotropic_section_model.solid.mode_basis import _Operators

    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    b = solid_mode_basis(an, "solid_gbt", _GBT_MODES, loads={"hot": _FIELD}, geometric=True)
    out = _basis_values(b)
    out["_basis"], out["_metric"] = b, _Operators(an).metric
    return out


def _gbt_basis_derivative(an, param):
    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    d = mode_basis_derivative(an, param, "solid_gbt", _GBT_MODES, loads={"hot": _FIELD}, geometric=True)
    out = {"stiffness": d.stiffness, "mass": d.mass, "damping": d.damping, "mass_blocks": d.mass_blocks,
           "geometric": d.geometric}
    if d.stiffness_rate is not None:
        out.update(stiffness_rate=d.stiffness_rate, mass_rate=d.mass_rate, mass_blocks_rate=d.mass_blocks_rate)
    out.update({f"load {k}": v for k, v in d.loads.items()})
    out.update({f"load rate {k}": v for k, v in d.load_rates.items()})
    return out


def _matched_groups(base, values):
    """A rebuilt solid-GBT basis with each group's fields turned (orthogonal Procrustes in the
    base's metric) to the base's: the parallel transport of each group's span."""
    b0, b = base["_basis"], values["_basis"]
    kinds = [lab.kind for lab in b0.labels]
    assert kinds == [lab.kind for lab in b.labels]
    n = b0.mass.shape[0]
    Q = np.eye(n)
    for kind in dict.fromkeys(kinds[6:]):
        idx = [i for i in range(6, n) if kinds[i] == kind]
        W, _, Vt = np.linalg.svd(b.fields[:, idx].T @ (base["_metric"] @ b0.fields[:, idx]))
        Q[np.ix_(idx, idx)] = W @ Vt
    return _basis_values(b, Q)


#: output -> (its values on a section, their derivative for a parameter)
#: what ``SectionAnalysis.from_solid`` is asked for in the contract row: the beam basis with
#: its geometric stiffness and the heated load, on the damped and heated twin
_CONTRACT = {"mode_basis": "beam", "hygrothermal": {"hot": _FIELD}, "mode_basis_geometric": True}
_CONTRACT_FIELDS = ("stiffness", "classical_stiffness", "benscoter_stiffness", "geometric_terms", "damping",
                    "mass_matrix", "warping_inertia")
_BASIS_FIELDS = ("stiffness", "mass", "mass_blocks", "geometric", "damping", "stiffness_rate", "mass_rate",
                 "mass_blocks_rate")


def _contract_out(sa, d=None):
    """The frame-B fields of a station's ``SectionAnalysis`` (``d is None``) or of its
    ``SectionAnalysisDerivative`` ``d``, keyed alike."""
    src = sa if d is None else d
    out = {k: np.asarray(src.mass_matrix() if (d is None and k == "mass_matrix") else getattr(src, k),
                         dtype=np.float64) for k in _CONTRACT_FIELDS}
    hot = src.hygrothermal["hot"]
    out.update({"free_strains": hot.free_strains, "forces": hot.forces})
    mb = src.mode_basis
    out.update({f"basis {k}": np.asarray(getattr(mb, k)) for k in _BASIS_FIELDS if getattr(mb, k) is not None})
    out.update({f"basis load {k}": v for k, v in mb.loads.items()})
    out.update({f"basis load rate {k}": v for k, v in mb.load_rates.items()})
    return out


def _contract(an):
    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    return _contract_out(SectionAnalysis.from_solid(an, **_CONTRACT))


def _contract_derivative(an, param):
    an = _twin(an, damping=_LOSS, hygrothermal=_EXPANSION)
    sa = SectionAnalysis.from_solid(an, **_CONTRACT)
    d = solid_section_derivative(an, param, benscoter=True, geometric=True, **_CONTRACT)
    return _contract_out(sa, section_analysis_derivative(sa, d))


D_OUTPUTS: Dict[str, Tuple[Callable, Callable]] = {
    "6 x 6, mass, Benscoter and second-order terms": (_section_values, _section_derivative),
    "ply stresses": (lambda an: {"influence": SectionStrength.from_solid(an, _STRENGTH).influence},
                     lambda an, p: {"influence": SectionStrength.from_solid(an, _STRENGTH).influence_derivative(p)}),
    "damping matrix": (lambda an: {"damping": _twin(an, damping=_LOSS).damping_matrix},
                       lambda an, p: {"damping": _engine("damping",
                                                         solid_section_derivative(_twin(an, damping=_LOSS), p).damping)}),
    "thermal free beam": (lambda an: _free_beam(_twin(an, hygrothermal=_EXPANSION)),
                          lambda an, p: _free_beam_derivative(_twin(an, hygrothermal=_EXPANSION), p)),
    "superposed thermal ply stresses": (
        lambda an: {"load": _heated_check(an).load_influence["hot"]},
        lambda an, p: {"load": _heated_check(an).load_influence_derivative(p)["hot"]}),
    "beam mode basis": (_beam_basis, _beam_basis_derivative),
    "spectrum": (_spectrum, _spectrum_derivative),
    "lateral loads": (_lateral, _lateral_derivative),
    "thermal end zone": (_end_zone, _end_zone_derivative),
    "spectral mode basis": (_spectral_basis, _spectral_basis_derivative),
    "solid-GBT mode basis": (_gbt_basis, _gbt_basis_derivative),
    "section contract (frame B)": (_contract, _contract_derivative),
}

#: outputs whose rebuilt values are matched to the base's before differencing
D_MATCHED = {"spectrum": _matched_spectrum, "spectral mode basis": _matched_basis,
             "solid-GBT mode basis": _matched_groups}

#: steps other than ``PARAMETERS``'s: the spectral basis' decaying fields have a large fifth
#: derivative in the angle on a curved and twisted section (the truncation at 0.5 degrees is
#: 6e-5, at 0.25 degrees 4e-6). The solid-GBT basis keeps an axial warping field that is
#: nearly dependent on the others (1e-5 of its size), whose span turns fast with the ply: the
#: truncation is 1e-2 at 0.5 degrees of angle and 2e-2 at 0.01 degrees of tilt, falling as h^4
D_STEPS = {("spectral mode basis", "angle"): 0.25, ("solid-GBT mode basis", "angle"): 0.05,
           ("solid-GBT mode basis", "tilt"): 1.5e-3}

#: cells the derivatives do not reach yet, and the issue that adds them
D_REFUSED: Dict[Tuple[str, str], str] = {}

#: the round-off of an output's solves relative to its value (the loss part of a complex solve
#: carries the elastic part's round-off, about 1e-8 of the loss on a curved section; a free
#: beam's strains and forces that the parameter does not change are round-off, 1e-10; a
#: tapered mode's first-order terms are ratios of near-cancelling sums, round-off 1e-9 of
#: their size, which a tilt, changing them by 1e-5, reaches, and the transport also holds the
#: left vector of ``mode_basis._eigenspace``, whose shift 1e-9 off the eigenvalue leaves 1e-7
#: of it, which moves with the scipy version; the mass blocks, which a tilt
#: changes only through the solid-GBT basis' fields, see their round-off at its small step,
#: which varies with the BLAS threads: 2e-10 of the blocks on one thread; the warping
#: inertia, which a tilt on a twisted section changes by 1e-5 of itself per degree, is the
#: torsion warping's solve, round-off 1e-10 of it)
D_NOISE = {"damping": 3e-8, "free_strains": 1e-9, "forces": 1e-9, "lam": 3e-10,
           "force_rate": 1e-13, "lam_rate": 3e-9, "lam_shift": 3e-9, "transport": 1e-7,
           "mass_blocks": 5e-10, "warping_inertia": 3e-10}

#: the same on a tapered section, whose first-order part is solved for a hundredth of the taper and scaled
#: up (R15 section 6b): a hundred times the round-off, 4e-9 of the twist (one standard deviation)
D_NOISE_TAPERED = {"free_strains": 2e-8, "forces": 2e-8, "strain_offset": 2e-8, "force_rate": 2e-8,
                   "displacement": 2e-8, "stresses": 2e-8,
                   "load geometric lateral": 5e-8}


@pytest.mark.parametrize("parameter", list(PARAMETERS))
@pytest.mark.parametrize("geometry", list(D_GEOMETRIES))
@pytest.mark.parametrize("output", list(D_OUTPUTS))
def test_every_derivative_on_every_geometry(output, geometry, parameter):
    """Each derivative against five-point central differences of the rebuilt section. The
    steps (0.5 degrees of angle, 0.1 degrees of tilt, whose fourth derivative is large, and
    3 micrometres, 0.3 % of the ply) keep the truncation and the solves' round-off below the
    tolerance."""
    param, h = PARAMETERS[parameter]
    h = D_STEPS.get((output, parameter), h)
    values, derivative = D_OUTPUTS[output]
    an = _box(geometry)
    if (output, geometry) in D_REFUSED:
        with pytest.raises(NotImplementedError, match=D_REFUSED[output, geometry]):
            derivative(an, param)
        return
    exact = derivative(an, param)
    step = _jet_step(an) if D_GEOMETRIES[geometry][2] == 2 else None
    base = values(an)
    vals = {s: values(_box(geometry, param, s * h, step)) for s in (-2, -1, 1, 2)}
    if output in D_MATCHED:
        vals = {s: D_MATCHED[output](base, v) for s, v in vals.items()}
    for key, ex in exact.items():
        fd = (vals[-2][key] - 8.0 * vals[-1][key] + 8.0 * vals[1][key] - vals[2][key]) / (12.0 * h)
        # a derivative that vanishes (the mass under an angle) is compared with the value's size
        scale = max(np.abs(fd).max(), 1e-5 * np.abs(base[key]).max())
        noise = D_NOISE.get(key, D_NOISE.get(key.rsplit(" ", 1)[-1], 0.0))
        if geometry.startswith("tapered"):
            noise = max(noise, D_NOISE_TAPERED.get(key, 0.0), D_NOISE_TAPERED.get(key.rsplit(" ", 1)[-1], 0.0))
        noise *= np.abs(base[key]).max() / h
        assert np.abs(ex - fd).max() <= 3e-5 * scale + noise, f"{key}: {np.abs(ex - fd).max() / scale:.1e}"
