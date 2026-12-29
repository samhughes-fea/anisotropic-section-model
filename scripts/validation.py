"""Measure the error of every V-manual check and write the tables in docs/v/measured/.

    python scripts/validation.py            # measure and rewrite the tables
    python scripts/validation.py --check    # exit 1 if a measured error exceeds its tolerance

Two kinds of rows:

- **Measured here.** The check is computed by this script on the code being documented,
  against a closed form, an independent computation or a published value. The error is a
  relative one, ``|computed - reference| / |reference|``, unless the row says otherwise.
  The tolerance is the one the named test asserts.
- **Example checks.** Every worked example with saved results is run with ``--reuse``,
  which re-checks its saved results against its references (closed forms, published
  values, shell models) and writes the checks out (``ASM_EXAMPLES_CHECKS``). CI's
  ``examples`` job re-solves them in full.

The docs workflow runs this script before the build, so the published tables show the
errors of the code the site documents. It needs the test environment (shell-fem and the
implicit geometry kernel for the examples, matplotlib).
"""

from __future__ import annotations

import argparse
import json
import math
import os
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, List, Optional

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
# the VABS/BECAS benchmark's run.py must win over becas_same_mesh's (both are imported by name)
sys.path.insert(0, str(ROOT / "benchmarks" / "becas_same_mesh"))
sys.path.insert(0, str(ROOT / "benchmarks" / "vabs_becas"))

from laminate_constitutive_model import Ply
from anisotropic_section_model import axes  # noqa: E402
from anisotropic_section_model.beam import TimoshenkoBeam, euler_bernoulli_beam  # noqa: E402
from anisotropic_section_model.closed_form import channel_properties, rectangle_properties  # noqa: E402
from anisotropic_section_model.ply_failure import exposures, material_strength  # noqa: E402
from anisotropic_section_model.section_strength import SectionStrength  # noqa: E402
from anisotropic_section_model.solid.material import SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import (  # noqa: E402
    MidlineGeometry,
    MidlineWall,
    ThinWalledSectionAnalysis,
    WallLaminate,
)
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter, section_derivative  # noqa: E402
from anisotropic_section_model.thin_walled.section_analysis import stiffness_about  # noqa: E402

OUT = ROOT / "docs" / "v" / "measured"
EXAMPLES = ROOT / "examples"


def rel(computed, reference) -> float:
    """max|computed - reference| / max|reference| (absolute when the reference is zero)."""
    c, r = np.asarray(computed, dtype=float), np.asarray(reference, dtype=float)
    scale = np.abs(r).max()
    return float(np.abs(c - r).max() / (scale if scale > 0 else 1.0))


@dataclass
class Row:
    key: str
    check: str
    reference: str
    error: float
    tolerance: float
    test: str
    unit: str = "rel."

    @property
    def passed(self) -> bool:
        return math.isfinite(self.error) and self.error <= self.tolerance


@dataclass
class Check:
    key: str
    check: str
    reference: str
    measure: Callable[[], float]
    tolerance: float
    test: str
    unit: str = "rel."


CHECKS: List[Check] = []


def check(key, text, reference, tolerance, test, unit="rel."):
    def register(fn):
        CHECKS.append(Check(key, text, reference, fn, tolerance, test, unit))
        return fn
    return register


# --- V1 Closed forms -------------------------------------------------------------------------

ISO = SolidMaterial.isotropic(1.0, 0.3)


@check("V1", "Rectangle 0.05 × 0.05 torsion constant J_t, closed form against the solid section",
       "Roark series (R1.14)", 5e-3, "test_rectangle_torsion_constant_matches_the_solid_section")
def _():
    b = h = 0.05
    G = 1.0 / 2.6
    J = SolidSectionAnalysis(SectionMesh.rectangle(b, h, 12, 12, ISO)).stiffness[5, 5] / G
    return rel(rectangle_properties(b, h)["J_t"], J)


@check("V1", "Rectangle 0.02 × 0.1 torsion constant J_t, closed form against the solid section",
       "Roark series (R1.14)", 5e-3, "test_rectangle_torsion_constant_matches_the_solid_section")
def _():
    b, h = 0.02, 0.1
    G = 1.0 / 2.6
    J = SolidSectionAnalysis(SectionMesh.rectangle(b, h, 12, 60, ISO)).stiffness[5, 5] / G
    return rel(rectangle_properties(b, h)["J_t"], J)


def _channel():
    b, h, t_f, t_w = 0.1, 0.2, 0.002, 0.003
    c = channel_properties(b, h, t_f, t_w)
    pts = {1: (b, h / 2), 2: (0.0, h / 2), 3: (0.0, -h / 2), 4: (b, -h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1)]
    lams = {1: WallLaminate.isotropic(1.0, 0.3, t_f), 2: WallLaminate.isotropic(1.0, 0.3, t_w)}
    a = ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), lams, hoop="free")
    return c, a


@check("V1", "Channel EI_y and EI_z (E = 1), thin-walled analysis against the closed form",
       "closed form", 1e-6, "test_channel_matches_the_thin_walled_analysis")
def _():
    c, a = _channel()
    K = stiffness_about(a.stiffness, *a.tension_centre)
    return max(rel(K[1, 1], c["I_y"]), rel(K[2, 2], c["I_z"]))


@check("V1", "Channel shear-centre offset from the centroid, thin-walled analysis against (R1.15)",
       "closed form (R1.15)", 1e-3, "test_channel_matches_the_thin_walled_analysis")
def _():
    c, a = _channel()
    return rel(a.shear_centre[0] - a.tension_centre[0], c["y_sc"])


def _box(E=70e9, nu=0.3, t=2e-3, b=0.2, h=0.1):
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    return ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: WallLaminate.isotropic(E, nu, t)})


@check("V1", "Isotropic box GJ against Bredt, 4A²G/∮ds/t, plus the walls' own G∮t³ds/3", "Bredt (R1.9)", 1e-9, "test_box_bredt_with_two_thicknesses")
def _():
    E, nu, t, b, h = 70e9, 0.3, 2e-3, 0.2, 0.1
    G = E / (2 * (1 + nu))
    a = _box(E, nu, t, b, h)
    bredt = 4 * (b * h) ** 2 * G * t / (2 * (b + h))
    # the thin-walled analysis adds the walls' own St Venant share, G b t^3 / 3 per wall
    own = G * 2 * (b + h) * t ** 3 / 3
    return rel(a.stiffness[5, 5], bredt + own)


@check("V1", "Isotropic box EA and EI_y against Et∮ds and the thin-wall second moment",
       "closed form", 1e-12, "")
def _():
    E, t, b, h = 70e9, 2e-3, 0.2, 0.1
    K = _box(E, 0.0, t, b, h).stiffness
    EA = E * t * 2 * (b + h)
    # the flanges' own bending, E b t^3 / 12 each, enters through the wall curvature
    EI = E * t * (2 * b * (h / 2) ** 2 + 2 * h ** 3 / 12) + 2 * E * b * t ** 3 / 12
    return max(rel(K[0, 0], EA), rel(K[1, 1], EI))


# --- V2 BECAS on the same mesh ---------------------------------------------------------------

def _becas_built():
    from becas_cases import BUILT

    return {name: build(1) for name, build in BUILT.items()}


_BUILT: Dict[str, object] = {}


def _built(name):
    if not _BUILT:
        _BUILT.update(_becas_built())
    return _BUILT[name]


def _becas_round_trip(name):
    from anisotropic_section_model.external.becas import read_becas, write_becas

    mesh = _built(name)
    with tempfile.TemporaryDirectory() as tmp:
        back = read_becas(write_becas(mesh, Path(tmp) / name))
    K = SolidSectionAnalysis(mesh).stiffness
    Kb = SolidSectionAnalysis(back).stiffness
    return float((np.abs(Kb - K) / np.sqrt(np.abs(np.outer(np.diag(K), np.diag(K))))).max())


for _name in ("mh104", "box_cus", "box_cas", "layered_cylinder"):
    check("V2", f"{_name}: 6 × 6 after the BECAS input writer and reader", "same mesh, written and read back",
          1e-12, "test_becas_writer_round_trip", unit="scaled")(lambda n=_name: _becas_round_trip(n))


def _becas_built_against_stored(name):
    ref = json.loads((ROOT / "benchmarks" / "becas_same_mesh" / "becas_reference.json").read_text())[name]
    a = SolidSectionAnalysis(_built(name))
    P = [3, 4, 0, 1, 2, 5]  # ASM -> BECAS order
    K, R = a.stiffness[np.ix_(P, P)], np.asarray(ref["K"])
    return float((np.abs(K - R) / np.sqrt(np.abs(np.outer(np.diag(R), np.diag(R))))).max())


if (ROOT / "benchmarks" / "becas_same_mesh" / "becas_reference.json").exists():
    for _name in ("mh104", "box_cus", "box_cas", "layered_cylinder"):
        check("V2", f"{_name}: 6 × 6 against BECAS run on the same mesh", "BECAS (stored by run.py --becas)",
              1e-6, "test_built_against_becas", unit="scaled")(lambda n=_name: _becas_built_against_stored(n))


def _becas_mass_against_stored(name):
    from becas_interpolation import mass_properties

    from anisotropic_section_model.axes import _mass_matrix_swapped

    ref = json.loads((ROOT / "benchmarks" / "becas_same_mesh" / "becas_reference.json").read_text())[name]
    M, R = _mass_matrix_swapped(mass_properties(_built(name))), np.asarray(ref["M"])
    return float((np.abs(M - R) / np.sqrt(np.outer(np.diag(R), np.diag(R)))).max())


if (ROOT / "benchmarks" / "becas_same_mesh" / "becas_reference.json").exists():
    for _name in ("mh104", "box_cus", "box_cas", "layered_cylinder"):
        check("V2", f"{_name}: mass matrix against BECAS on the same mesh, at BECAS's points",
              "BECAS (stored by run.py --becas)", 1e-9, "test_built_mass_against_becas",
              unit="scaled")(lambda n=_name: _becas_mass_against_stored(n))


_STRESSES: Dict[str, object] = {}


def _stress_bench():
    if not _STRESSES:
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "becas_same_mesh_stresses", ROOT / "benchmarks" / "becas_same_mesh" / "stresses.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        _STRESSES["bench"] = mod
        _STRESSES["stored"] = json.loads(mod.REFERENCE.read_text())
    return _STRESSES["bench"]


def _becas_stress_case(name, key):
    bench = _stress_bench()
    if name not in _STRESSES:
        _STRESSES[name] = bench.compare(name, bench.run_one(name, {}, can_run=False), _STRESSES["stored"][name])
    r = _STRESSES[name]
    if not r["same_input"]:
        raise ValueError("the stored BECAS numbers were made on other input")
    return max(r["stress_global"], r["stress_material"]) if key == "stress" else max(r["index"], r["exposure"])


if (ROOT / "benchmarks" / "becas_same_mesh" / "becas_stress_reference.json").exists():
    for _name, _tol in _stress_bench().TOLERANCE.items():
        _ts, _te = _tol["stress"], _tol["exposure"]
        check("V2", f"{_name}: element-centre stresses, section and material axes, against BECAS on the same mesh",
              "BECAS (stored by stresses.py --becas)", _ts, "test_same_mesh_stresses_and_exposures",
              unit="of max")(lambda n=_name: _becas_stress_case(n, "stress"))
        check("V2", f"{_name}: Tsai-Wu index and exposure against BECAS on the same mesh",
              "BECAS (stored by stresses.py --becas)", _te, "test_same_mesh_stresses_and_exposures",
              unit="of max")(lambda n=_name: _becas_stress_case(n, "exposure"))


# --- V8 PreComp on the same section -----------------------------------------------------------

def _precomp_bench():
    import importlib.util
    spec = importlib.util.spec_from_file_location(
        "precomp_same_section_run", ROOT / "benchmarks" / "precomp_same_section" / "run.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _precomp_against_stored(case):
    bench = _precomp_bench()
    rows = bench.compare()["cases"][case]
    return max(abs(rows[q]["difference"]) for q in bench.QUANTITIES)


if (ROOT / "benchmarks" / "precomp_same_section" / "precomp_reference.json").exists():
    for _name in ("iso_tube", "ud_tube", "pm45_tube", "pm45_unsym_tube"):
        check("V8", f"{_name}: EA, EI and GJ against PreComp, after its outer perimeter and per-ply "
              "hoop condensation", "PreComp (stored by run.py --precomp)", 2e-3,
              "test_asm_against_recorded_precomp")(lambda n=_name: _precomp_against_stored(n))


_FLATBACK: Dict[str, object] = {}


def _flatback_bench():
    if not _FLATBACK:
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "precomp_flatback_run", ROOT / "benchmarks" / "precomp_flatback" / "run.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        _FLATBACK["bench"] = mod
        _FLATBACK["cases"] = mod.compare()["cases"]
    return _FLATBACK["bench"], _FLATBACK["cases"]


def _flatback_worst(key, layup):
    bench, cases = _flatback_bench()
    return max(abs(v) for name, r in cases.items() if bench.CASES[name][0] == layup for v in r[key].values())


if (ROOT / "benchmarks" / "precomp_flatback" / "precomp_reference.json").exists():
    check("V8", "Flatback, six face heights: PreComp's EA and EI against the once-counted section plus its "
          "double count", "PreComp (stored by run.py --precomp)", 1e-9,
          "test_recorded_precomp_is_the_predicted_double_count")(
        lambda: _flatback_worst("precomp_difference", "isotropic"))
    check("V8", "Flatback, six face heights: the once-counted solid section's EA and EI", "area integrals",
          1e-6, "test_solid_section_counts_the_material_once")(
        lambda: _flatback_worst("solid_difference", "isotropic"))
    check("V8", "Composite flatback: the once-counted solid section's EA and EI", "area integrals of each ply",
          5e-3, "test_solid_section_counts_the_material_once")(
        lambda: _flatback_worst("solid_difference", "composite"))


# --- V9 ANBA4 on the same mesh ----------------------------------------------------------------

_ANBA4: Dict[str, object] = {}


def _anba4_case(case):
    if not _ANBA4:
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "anba4_same_mesh_run", ROOT / "benchmarks" / "anba4_same_mesh" / "run.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        spec.loader.exec_module(mod)
        _ANBA4["bench"] = mod
        _ANBA4["stored"] = json.loads((ROOT / "benchmarks" / "anba4_same_mesh" / "anba4_reference.json").read_text())
    bench, ref = _ANBA4["bench"], _ANBA4["stored"][case]
    if case not in _ANBA4:
        _ANBA4[case] = bench.asm(bench.mesh_for(case), ref["load"], ref["stress_cells"])
    return bench, ref, _ANBA4[case]


def _anba4_K(case):
    bench, ref, A = _anba4_case(case)
    return max(bench.scaled(A["K"], ref["K"]), bench.scaled(A["M"], ref["M"]))


def _anba4_stress(case):
    bench, ref, A = _anba4_case(case)
    return max(bench.stress_error(A["global"], ref["global"]), bench.stress_error(A["local"], ref["local"]))


if (ROOT / "benchmarks" / "anba4_same_mesh" / "anba4_reference.json").exists():
    for _name in ("S1", "S2", "S3_22.5", "C2", "tube", "pipe", "layered_cylinder", "box_cus", "box_cas", "mh104"):
        check("V9", f"{_name}: 6 × 6 and mass matrix against ANBA4 on the same mesh",
              "ANBA4 (stored by run.py --anba4)", 1e-8, "test_asm_matches_anba4_on_the_same_mesh",
              unit="scaled")(lambda n=_name: _anba4_K(n))
        check("V9", f"{_name}: cell-mean stresses, section and material axes, against ANBA4",
              "ANBA4 (stored by run.py --anba4)", 1e-8, "test_asm_matches_anba4_on_the_same_mesh",
              unit="of max")(lambda n=_name: _anba4_stress(n))


# --- V17 layup derivatives against ANBA4's finite differences ---------------------------------

_DERIVATIVES: Dict[str, dict] = {}


def _anba4_derivative(section, quantity):
    if section not in _DERIVATIVES:
        import importlib.util

        folder = ROOT / "benchmarks" / "anba4_layup_derivatives"
        spec = importlib.util.spec_from_file_location("anba4_layup_derivatives_run", folder / "run.py")
        bench = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bench)
        _DERIVATIVES[section] = bench.compare(section, json.loads((folder / "anba4_reference.json").read_text())[section])
    return max(row[quantity] for row in _DERIVATIVES[section].values())


for _name, _what in (("box", "two-cell box, 2 angles and 2 thicknesses"), ("shell", "closed curved wall, 2 angles and 1 thickness"),
                     ("strip", "tilted strip, 1 angle, 2 tilts and 1 thickness")):
    for _q, _text in (("K", "6 × 6"), ("M", "mass matrix"), ("stress", "cell-mean ply stresses")):
        check("V17", f"{_what}: derivatives of the {_text}",
              "Seven-point differences of ANBA4 (stored by run.py --anba4)", 1e-7,
              "test_layup_derivatives_match_anba4_differences",
              unit="of max")(lambda n=_name, q=_q: _anba4_derivative(n, q))


# --- V18 section damping against ANBA4's solution ---------------------------------------------

_DAMPING: Dict[str, dict] = {}


def _anba4_damping(section):
    if section not in _DAMPING:
        import importlib.util

        folder = ROOT / "benchmarks" / "anba4_damping"
        spec = importlib.util.spec_from_file_location("anba4_damping_run", folder / "run.py")
        bench = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bench)
        _DAMPING[section] = bench.compare(section, json.loads((folder / "anba4_reference.json").read_text())[section])
    return _DAMPING[section]


for _name, _what in (("box", "Two-cell box, 7 plies"), ("shell", "Closed curved wall, 3 plies"), ("strip", "Strip, 4 plies")):
    check("V18", f"{_what}: loss of each ply under axial force, bending and torque",
          "Strain energies of ANBA4's solution (stored by run.py --anba4)", 1e-7, "test_damping_matches_anba4",
          unit="of max")(lambda n=_name: max(_anba4_damping(n)["plies"].values()))
    check("V18", f"{_what}: whole damping matrix, shear included",
          "ANBA4's stiffness at six changed layups, continued to complex moduli", 1e-7, "test_damping_matches_anba4",
          unit="of max")(lambda n=_name: _anba4_damping(n)["damping"])


# --- V19 section dynamics against CalculiX --------------------------------------------------

def _calculix_waves():
    import importlib.util

    folder = ROOT / "benchmarks" / "calculix_section_waves"
    spec = importlib.util.spec_from_file_location("calculix_section_waves_run", folder / "run.py")
    bench = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = bench
    spec.loader.exec_module(bench)
    return bench, json.loads((folder / "calculix_reference.json").read_text())


_WAVES, _WAVES_STORED = _calculix_waves()
for _name, _case in _WAVES.CASES.items():
    check("V19", _name[0].upper() + _name[1:], "CalculiX on a slab of the same mesh (stored by run.py --calculix)",
          _case.tolerance, "test_frequencies_match_calculix")(lambda n=_name: _WAVES.compare(n, _WAVES_STORED[n])["error"])


# --- V10 OpenSG on the same mesh and on tapered and pretwisted segments ---------------------

_OPENSG_BENCH: list = []


def _opensg_bench():
    """The OpenSG benchmark's run.py, loaded once under its own name. Its folder leaves
    sys.path again, so other benchmarks' ``run`` and ``cases`` modules still resolve."""
    if not _OPENSG_BENCH:
        import importlib.util
        folder = str(ROOT / "benchmarks" / "opensg_same_mesh")
        before = list(sys.path)
        spec = importlib.util.spec_from_file_location("opensg_same_mesh_run", Path(folder) / "run.py")
        mod = importlib.util.module_from_spec(spec)
        sys.modules[spec.name] = mod
        try:
            sys.path.insert(0, folder)
            spec.loader.exec_module(mod)
        finally:
            sys.path[:] = before
        _OPENSG_BENCH.append((mod, json.loads((Path(folder) / "opensg_reference.json").read_text())))
    return _OPENSG_BENCH[0]


def _opensg_section(name):
    from anisotropic_section_model.external import opensg as osg
    bench, ref = _opensg_bench()
    mesh = bench.SECTIONS[name]()
    return bench.scaled(bench.section_stiffness(mesh), osg.to_engine(ref[name]["const_law"]))


def _opensg_segment(name, what):
    from anisotropic_section_model.external import opensg as osg
    bench, ref = _opensg_bench()
    seg = bench.SEGMENTS[name]()
    A = bench.asm_segment(seg)["law"]
    R = osg.to_engine_classical(ref[name]["const_law"])
    if what == "coupling":
        return abs(A[0, 3] / R[0, 3] - 1)
    if what == "ea_gj":
        return max(abs(A[i, i] / R[i, i] - 1) for i in (0, 3))
    return float(np.abs(np.diag(A) / np.diag(R) - 1).max())


if (ROOT / "benchmarks" / "opensg_same_mesh" / "opensg_reference.json").exists():
    for _name in ("iso_rectangle", "carbon_rectangle_30", "layered_rectangle", "composite_box"):
        check("V10", f"{_name}: 6 x 6 on the same Q4 mesh", "OpenSG (stored by run.py --opensg)", 1e-12,
              "test_same_mesh_matches_opensg_to_round_off", unit="scaled")(lambda n=_name: _opensg_section(n))
    for _name, _text in (("strip_taper_05", "depth slope 0.05"), ("strip_taper_10", "depth slope 0.1")):
        check("V10", f"Tapered strip, {_text}: classical segment law, every diagonal term",
              "OpenSG 3D segment (stored)", 5e-3, "test_tapered_strip_matches_opensg")(
            lambda n=_name: _opensg_segment(n, "diag"))
    for _name, _text in (("strip_twist_02", "0.2"), ("strip_twist_04", "0.4")):
        check("V10", f"Pretwisted strip, {_text} rad per width: extension-twist coupling",
              "OpenSG 3D segment (stored)", 1e-3, "test_pretwisted_strip_matches_opensg")(
            lambda n=_name: _opensg_segment(n, "coupling"))
        check("V10", f"Pretwisted strip, {_text} rad per width: EA and GJ",
              "OpenSG 3D segment (stored)", 5e-3, "test_pretwisted_strip_matches_opensg")(
            lambda n=_name: _opensg_segment(n, "ea_gj"))


_CAMPAIGN: Dict[str, object] = {}


def _module_at(name, *parts):
    """A benchmark script loaded once under its own name, with sys.path left as it was."""
    if name not in _CAMPAIGN:
        import importlib.util
        before = list(sys.path)
        spec = importlib.util.spec_from_file_location(name, ROOT.joinpath("benchmarks", *parts))
        mod = importlib.util.module_from_spec(spec)
        sys.modules[name] = mod
        try:
            spec.loader.exec_module(mod)
        finally:
            sys.path[:] = before
        _CAMPAIGN[name] = mod
    return _CAMPAIGN[name]


def _recovery(case, what):
    mod = _module_at("opensg_recovery", "opensg_same_mesh", "recovery.py")
    if ("recovery", case) not in _CAMPAIGN:
        anba = json.loads((mod.ANBA4 / "anba4_reference.json").read_text())
        _CAMPAIGN["recovery", case] = mod.compare_case(case, json.loads(mod.REFERENCE.read_text())[case], anba[case])
    r = _CAMPAIGN["recovery", case]
    if what == "thermal":
        return max(r["thermal_strain"], r["thermal_stress"])
    return max(r[what].values())


for _name in ("S2", "pipe", "box_cus", "box_cas", "mh104"):
    for _what, _text in (("stress", "stresses under each section force, largest difference"),
                         ("thermal", "free thermal strains and residual stresses"),
                         ("exposure", "Tsai-Wu (Hoffman), Hashin and maximum-stress exposures")):
        check("V10", f"{_name}: {_text}", "OpenSG on ANBA4's mesh (stored by recovery.py --opensg)", 1e-8,
              "test_recovery_matches_opensg", unit="of max")(lambda n=_name, w=_what: _recovery(n, w))


def _walls(case, terms, key="thin_opensg"):
    mod = _module_at("opensg_same_walls_run", "opensg_same_walls", "run.py")
    if ("walls", case) not in _CAMPAIGN:
        ref = json.loads(mod.REFERENCE.read_text())[case]
        _CAMPAIGN["walls", case] = mod.compare_case(case, ref, solid=False)
    return max(abs(_CAMPAIGN["walls", case][key][i]) for i in terms)


for _name in ("tube", "box", "two_cell", "channel", "box_cus", "box_cas", "box_unsymmetric", "channel_angle_ply",
              "box_sandwich"):
    # Kirchhoff walls leave out the sandwich core's shear
    _tol, _tol_shear = (5e-2, 2.3e-2) if _name == "box_sandwich" else (4e-4, 1e-3)
    check("V10", f"Thin-walled {_name}: EA, EI and GJ", "OpenSG shell walls (stored by run.py --opensg)", _tol,
          "test_thin_walled_section_matches_opensg_shell_walls")(lambda n=_name: _walls(n, (0, 1, 2, 5)))
    check("V10", f"Thin-walled {_name}: GA", "OpenSG shell walls (stored by run.py --opensg)", _tol_shear,
          "test_thin_walled_section_matches_opensg_shell_walls")(lambda n=_name: _walls(n, (3, 4)))


for _name in ("tube", "box", "two_cell", "channel", "box_cus", "box_cas", "box_unsymmetric", "channel_angle_ply",
              "box_sandwich"):
    check("V10", f"Shear-deformable walls, {_name}: the six diagonal stiffnesses",
          "OpenSG shell walls (stored by run.py --opensg)", 3e-3 if _name == "box_sandwich" else 6e-4,
          "test_shear_deformable_walls_match_opensg_shell_walls")(
              lambda n=_name: _walls(n, range(6), "walls_opensg"))


# --- V11 Whole beams in 3D solid elements -----------------------------------------------------

def _solid_beam(case, program):
    mod = _module_at("solid_beam_3d_run", "solid_beam_3d", "run.py")
    if ("solid", case) not in _CAMPAIGN:
        _CAMPAIGN["solid", case] = mod.compare_case(case, json.loads(mod.REFERENCE.read_text()))
    r = _CAMPAIGN["solid", case][program]
    return max(*map(abs, r["solved"]), r["solved_coupling"])


for _program, _title in (("calculix", "CalculiX"), ("abaqus", "Abaqus")):
    if _program not in json.loads((ROOT / "benchmarks" / "solid_beam_3d" / "solid_beam_reference.json").read_text()):
        continue
    for _name, _text, _tol in (
            ("layered_rectangle", "Uniform layered carbon rectangle: full 6 x 6", 5e-3),
            ("composite_box", "Uniform carbon box, walls at 30 deg: full 6 x 6", 5e-3),
            ("alu_box_taper", "Tapered aluminium box: slab energies, all pairs of section forces", 5e-3),
            ("composite_box_taper", "Tapered carbon box: slab energies, all pairs of section forces", 3.5e-2),
            ("strip_twist", "Twisted carbon strip: slab energies, all pairs of section forces", 5e-3)):
        check("V11", _text, f"{_title}, C3D20R (stored by run.py --{_program})", _tol,
              "test_sections_match_the_solid_beams")(lambda n=_name, p=_program: _solid_beam(n, p))


# --- V12 VABS ---------------------------------------------------------------------------------

def _vabs_public(terms):
    mod = _module_at("vabs_same_mesh_run", "vabs_same_mesh", "run.py")
    if "vabs" not in _CAMPAIGN:
        _CAMPAIGN["vabs"] = mod.published()
    return max(abs(_CAMPAIGN["vabs"][t]) for t in terms)


for _text, _terms, _tol in (
        ("EA, EI_y, EI_z, GA_y and GJ", ("EA", "EI_y", "EI_z", "GA_y", "GJ"), 1e-9),
        ("GA_z (8-node against 9-node elements)", ("GA_z",), 1e-4),
        ("Gauss-point stresses under N, M_y, M_z, V_y and T", tuple(f"stress {f}" for f in ("N", "M_y", "M_z", "V_y", "T")), 1e-9),
        ("Gauss-point stresses under V_z (8-node against 9-node elements)", ("stress V_z",), 1e-2)):
    check("V12", f"Isotropic rectangle, two cells: {_text}", "VABS 4.1, published with OpenSG's tests", _tol,
          "test_published_vabs_run")(lambda t=_terms: _vabs_public(t))


# --- V14 shell-fem's reference cases ----------------------------------------------------------

def _shell_case(case, name, model, terms):
    r = json.loads((ROOT / "benchmarks" / "shell_reference_cases" / "results.json").read_text(encoding="utf-8"))[case][name]
    if "shell" in r:
        return max(rel(a, b) for t in terms for a, b in zip(np.ravel(r[model][t]), np.ravel(r["shell"][t])))
    return max(abs(r[model][t]) for t in terms)


_MOTIONS = ("fx", "fy", "fz", "mz")
for _text, _args, _tol, _test in (
        ("R2, [20]4 tube, curved and pretwisted: tip motion along each load, mode basis",
         ("R2", "off_axis/curved_pretwisted", "modes", _MOTIONS), 1.3e-2, "test_tip_motions_agree_on_the_mode_basis"),
        ("R2, [45/−45]s tube, pretwisted: the same", ("R2", "angle_ply/pretwisted", "modes", _MOTIONS), 1.3e-2,
         "test_tip_motions_agree_on_the_mode_basis"),
        ("R3, tapered sandwich tube: the same", ("R3", "sandwich/tapered", "modes", _MOTIONS), 1.3e-2,
         "test_tip_motions_agree_on_the_mode_basis"),
        ("R3, tapered sandwich tube: tapered 6 × 6 stations", ("R3", "sandwich/tapered", "6x6", _MOTIONS), 1.2e-2,
         "test_the_6x6_leaves_out_end_effects_and_needs_the_taper"),
        ("R4, heated [20]4 tube: tip extension and twist, mode basis",
         ("R4", "off_axis/heated", "modes", ("extension", "twist")), 1.3e-2, "test_heated_and_moist_tubes_extend_and_twist_alike"),
        ("R6, cylinder with a carbon tape: extension and both twists, mode basis",
         ("R6", "cylinder", "modes", ("axial_extension", "axial_twist", "torque_twist")), 5e-3,
         "test_the_tape_carries_the_rules_angle")):
    check("V14", _text, "shell-fem (stored by `benchmarks/shell_reference_cases/run.py`)", _tol, _test)(
        lambda a=_args: _shell_case(*a))


# --- V3 Published BECAS and VABS results -----------------------------------------------------

def _vabs():
    import cases
    import reference
    import run

    return cases, reference, run


def _published(case, n, kind, skip=()):
    cases, reference, run = _vabs()
    a = SolidSectionAnalysis(cases.CASES[case](n, kind))
    p = reference.BECAS_FROM_ASM if reference.PUBLISHED[case]["order"] == "becas" else reference.VABS_FROM_ASM
    K = a.stiffness[np.ix_(p, p)]
    terms = reference.PUBLISHED[case]["terms"]
    return a, K, {k: abs(run.term(K, k) / v - 1.0) for k, v in terms.items() if k not in skip}


for _case in ("S1", "S2", "S3_0", "S3_22.5", "S3_90"):
    def _sq(case=_case):
        _, reference, run = _vabs()
        _, _, errs = _published(case, 1, "Q4")
        # error beyond the printed rounding of each published term
        return max(0.0, max(e - run.rounding(reference.PUBLISHED[case]["terms"][k]) for k, e in errs.items()))
    check("V3", f"BECAS square {_case} on BECAS's 10 × 10 Q4 mesh, every published term",
          "BECAS user guide", 2e-4, "test_becas_squares_on_becas_mesh", unit="beyond the printed rounding")(_sq)

for _case in ("C1", "C2"):
    check("V3", f"BECAS cylinder {_case}, every published term (Q8)", "BECAS user guide", 2e-3,
          "test_becas_cylinders")(lambda case=_case: max(_published(case, 1, "Q8")[2].values()))


@check("V3", "Aluminium tube, every published term except GJ (Q8)", "VABS, Chen et al.", 5e-4, "test_vabs_aluminium_tube")
def _():
    return max(_published("tube", 1, "Q8", skip=("K44",))[2].values())


@check("V3", "Aluminium tube GJ against the exact G·π(r_o⁴ − r_i⁴)/2", "closed form", 1e-4, "test_vabs_aluminium_tube")
def _():
    _, reference, run = _vabs()
    _, K, _ = _published("tube", 1, "Q8")
    return rel(run.term(K, "K44"), run.exact("tube")["K44"])


@check("V3", "Composite pipe, main terms (2-level Q8 mesh)", "VABS, Yu et al. 2012", 2.5e-3, "test_vabs_composite_pipe")
def _():
    return max(v for k, v in _published("pipe", 2, "Q8")[2].items() if k not in ("K14", "K25", "K36"))


@check("V3", "Composite pipe, couplings K14, K25, K36 (2-level Q8 mesh)", "VABS, Yu et al. 2012", 1e-2,
       "test_vabs_composite_pipe")
def _():
    return max(v for k, v in _published("pipe", 2, "Q8")[2].items() if k in ("K14", "K25", "K36"))


@check("V3", "CUS box, every term with the couplings K14, K25, K36, mitred corners (Q8)", "VABS, Yu et al. 2012",
       5e-3, "test_vabs_cus_box")
def _():
    return max(_published("box_cus", 1, "Q8")[2].values())


def _pretwist_errors():
    _, reference, run = _vabs()
    r = run.pretwist("strip", levels=(1,))
    pub = reference.PRETWIST["strip"]["terms"]
    return {row["term"]: abs(row["first_order"] / pub[row["term"]] - 1.0) for row in r["rows"]}


@check("V3", "Pretwisted strip, terms that do not depend on the twist (first-order model, Q8)",
       "VABS, Yu et al. 2005", 1e-4, "test_vabs_pretwisted_strip")
def _():
    return max(v for k, v in _pretwist_errors().items() if k not in ("S12", "S13"))


@check("V3", "Pretwisted strip, extension-twist coupling S12 from the twist k1 = 0.1 / in",
       "VABS, Yu et al. 2005", 2e-3, "test_vabs_pretwisted_strip")
def _():
    return _pretwist_errors()["S12"]


# --- V5 Reference beams ----------------------------------------------------------------------

EA, EI, GA, GJ, L = 1.0e6, 2.0e3, 5.0e4, 1.5e3, 3.0
KB = np.diag([GA, GA, EA, EI, EI, GJ])


@check("V5", "Cantilever, tip force: tip deflection against PL³/3EI + PL/GA (3 elements)", "closed form",
       1e-10, "test_cantilever_tip_force")
def _():
    s = TimoshenkoBeam(KB, L, 3).clamp(0.0).add_force(L, [0.0, 1.0, 0.0]).solve()
    return rel(s.node_displacement(L)[1], L ** 3 / (3 * EI) + L / GA)


@check("V5", "Cantilever, uniform load: tip deflection against qL⁴/8EI + qL²/2GA (1 element)", "closed form",
       1e-10, "test_uniform_load_exact_with_one_element")
def _():
    s = TimoshenkoBeam(KB, L, 1).clamp(0.0).add_distributed([0.0, 1.0, 0.0]).solve()
    return rel(s.node_displacement(L)[1], L ** 4 / (8 * EI) + L ** 2 / (2 * GA))


@check("V5", "Simply supported, uniform load: mid-span deflection against 5qL⁴/384EI + qL²/8GA", "closed form",
       1e-10, "test_simply_supported_uniform_load")
def _():
    s = TimoshenkoBeam(KB, L, 2).pin(0.0).pin(L, axial=False).add_distributed([0.0, 1.0, 0.0]).solve()
    return rel(s.node_displacement(L / 2)[1], 5 * L ** 4 / (384 * EI) + L ** 2 / (8 * GA))


@check("V5", "Euler–Bernoulli limit: tip deflection against PL³/3EI", "closed form", 1e-10,
       "test_euler_bernoulli_drops_the_shear")
def _():
    s = euler_bernoulli_beam(KB, L, n_elements=3).clamp(0.0).add_force(L, [0.0, 1.0, 0.0]).solve()
    return rel(s.node_displacement(L)[1], L ** 3 / (3 * EI))


# --- V6 Strength and layup derivatives -------------------------------------------------------

CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
LAYUPS = {1: [(30.0, 1e-3), (0.0, 1e-3), (-60.0, 0.8e-3)], 2: [(45.0, 1.5e-3), (-45.0, 1.5e-3)]}


def _coupled_box(param: Optional[LayupParameter] = None, h: float = 0.0):
    lams = {}
    for lid, plies in LAYUPS.items():
        out = []
        for j, (angle, t) in enumerate(plies):
            if param is not None and (param.laminate_id, param.ply) == (lid, j):
                angle, t = (angle + h, t) if param.kind == "angle" else (angle, t + h)
            out.append(Ply(CFRP, t, angle))
        lams[lid] = WallLaminate(out)
    pts = {1: (-0.08, -0.03), 2: (0.12, -0.03), 3: (0.12, 0.07), 4: (-0.08, 0.07)}
    geometry = MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 1),
                                     MidlineWall(4, 4, 1, 2)])
    return ThinWalledSectionAnalysis(geometry, lams)


@check("V6", "Every criterion's exposure is 1 at each uniaxial strength", "definition (R7.9)", 1e-9,
       "test_every_criterion_is_one_on_a_uniaxial_strength")
def _():
    worst = 0.0
    for i, s in ((0, STRENGTH.strength.Xt), (0, -STRENGTH.strength.Xc), (1, STRENGTH.strength.Yt), (1, -STRENGTH.strength.Yc), (5, STRENGTH.strength.S12)):
        sig = np.zeros(6)
        sig[i] = s
        ex = exposures(sig, STRENGTH)
        for c in ("max_stress", "tsai_wu", "hashin", "puck"):
            worst = max(worst, abs(float(ex[c]) - 1.0))
    return worst


@check("V6", "Exposures scale linearly with the section forces (×2.5)", "homogeneity (R7.9)", 1e-9,
       "test_exposures_scale_linearly_and_match_ply_failure")
def _():
    st = SectionStrength.from_thin_walled(_coupled_box(), STRENGTH, points_per_wall=3)
    f = np.array([2e3, -1e3, 5e4, 300.0, -800.0, 150.0])
    a, b = st.evaluate(f), st.evaluate(2.5 * f)
    return rel(b.exposure("exposure"), 2.5 * a.exposure("exposure"))


for _p in (LayupParameter(1, 0, "angle"), LayupParameter(2, 1, "angle"), LayupParameter(1, 2, "thickness")):
    def _dK(param=_p):
        h = 1e-4 if param.kind == "angle" else 1e-8
        d = section_derivative(_coupled_box(), param).stiffness
        fd = (_coupled_box(param, h).stiffness - _coupled_box(param, -h).stiffness) / (2 * h)
        return rel(d, axes.from_engine(fd))      # the derivative is in B, the solver in its engine frame
    check("V6", f"Section 6 × 6 derivative, {_p.label}, against central differences", "finite differences",
          1e-5, "test_section_analysis_derivative_matches_central_differences")(_dK)

for _p in (LayupParameter(1, 0, "angle"), LayupParameter(1, 2, "thickness")):
    def _dS(param=_p):
        h = 1e-3 if param.kind == "angle" else 1e-8     # degrees: round-off grows below, truncation above
        build = lambda q=None, hh=0.0: SectionStrength.from_thin_walled(  # noqa: E731
            _coupled_box(q, hh), STRENGTH, points_per_wall=4, points_per_ply=3)
        d = build().influence_derivative(param)
        fd = (build(param, h).influence - build(param, -h).influence) / (2 * h)
        idx = [0, 1, 5]  # in-plane ply stresses
        return rel(d[:, idx], fd[:, idx])
    check("V6", f"In-plane ply-stress influence derivative, {_p.label}, against rebuilt sections",
          "finite differences", 1e-8, "test_influence_derivative_matches_rebuilt_sections")(_dS)


# --- Example checks --------------------------------------------------------------------------

#: which V document each example's checks belong to
EXAMPLE_V = {"03": "V4", "04": "V4", "05": "V4", "06": "V4", "07": "V5", "08": "V1", "09": "V4",
             "10": "V4", "11": "V3", "14": "V6", "15": "V6", "16": "V1", "17": "V1",
             "18": "V1", "12": "V1", "40": "V4", "41": "V1", "42": "V4", "43": "V1", "44": "V6", "45": "V1", "13": "V1", "19": "V1", "46": "V8"}


def run_examples() -> Dict[str, dict]:
    """Run every example with saved results (``--reuse``) and collect its checks."""
    out: Dict[str, dict] = {}
    with tempfile.TemporaryDirectory() as tmp:
        figs, checks = Path(tmp) / "figures", Path(tmp) / "checks"
        env = dict(os.environ, MPLBACKEND="Agg", ASM_EXAMPLES_FIGURES=str(figs), ASM_EXAMPLES_CHECKS=str(checks))
        for data in sorted(EXAMPLES.glob("[0-9][0-9]_*/data/results.json")):
            folder = data.parent.parent
            script = next(folder.glob("[a-z]*.py"))
            res = subprocess.run([sys.executable, str(script), "--reuse"], env=env, capture_output=True, text=True,
                                 encoding="utf-8", timeout=900)
            if res.returncode != 0:
                print(res.stdout[-2000:], res.stderr[-2000:], file=sys.stderr)
            found = sorted(checks.glob(folder.name[:2] + "_*.json"))
            if found:
                d = json.loads(found[-1].read_text())
                d["folder"] = folder.name
                out[folder.name[:2]] = d
            else:
                out[folder.name[:2]] = {"name": folder.name, "folder": folder.name, "checks": [], "failed_to_run": True}
            for f in found:
                f.unlink()
    return out


def example_rows(examples: Dict[str, dict]) -> Dict[str, List[Row]]:
    rows: Dict[str, List[Row]] = {}
    for num, ex in examples.items():
        key = EXAMPLE_V.get(num)
        if key is None:
            continue
        for c in ex["checks"]:
            if c["error"] is None:
                err, tol, unit = (0.0 if c["passed"] else math.inf), 0.0, "holds"
            else:
                err, tol, unit = float(c["error"]), float(c["tolerance"]), "rel."
            rows.setdefault(key, []).append(Row(key, f"{num}: {c['label']}", c["source"] or "", err, tol,
                                                f"example {num}", unit))
    return rows


# --- Tables ----------------------------------------------------------------------------------

def fmt(x: float) -> str:
    if not math.isfinite(x):
        return "fails"
    return "0" if x == 0 else f"{x:.1e}"


def table(rows: List[Row]) -> str:
    lines = ["| Check | Reference | Measured error | Tolerance | Test |", "|---|---|---|---|---|"]
    for r in rows:
        if r.unit == "holds":
            lines.append(f"| {r.check} | {r.reference} | {'holds' if r.passed else 'fails'} | — | {r.test} |")
            continue
        test = r.test if r.test.startswith("example") else (f"`{r.test}`" if r.test else "this script")
        lines.append(f"| {r.check} | {r.reference} | {fmt(r.error)} ({r.unit}) | {r.tolerance:.1e} | {test} |")
    return "\n".join(lines)


def becas_stored_table() -> str:
    data = json.loads((ROOT / "benchmarks" / "becas_same_mesh" / "results.json").read_text())
    lines = ["| Case | Mesh | Reference | 6 × 6 | Mass matrix | Mass matrix, at BECAS's points |", "|---|---|---|---|---|---|"]
    for case, v in data.items():
        comps = v.get("comparisons") or {}
        if not comps:
            lines.append(f"| {case} | {v.get('source', '')} | none on the same mesh yet | — | — | — |")
        for name, c in comps.items():
            ms = c.get("max_scaled")
            lines.append(f"| {case} | {v.get('source', '')} | {name} | {fmt(ms) if ms is not None else 'see RESULTS.md'} | "
                         + " | ".join(fmt(c[k]) if c.get(k) is not None else "—"
                                      for k in ("mass_max_scaled", "mass_as_becas_max_scaled")) + " |")
    return "\n".join(lines)


def examples_table(examples: Dict[str, dict]) -> str:
    lines = ["| Example | Checks | Passed | Worst error / tolerance | V document |", "|---|---|---|---|---|"]
    for num, ex in sorted(examples.items()):
        cs = ex["checks"]
        ratios = [c["error"] / c["tolerance"] for c in cs if c["error"] is not None and c["tolerance"]]
        worst = f"{max(ratios):.2f}" if ratios else "—"
        link = f"[{ex['folder']}](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples/{ex['folder']})"
        passed = "did not run" if ex.get("failed_to_run") else f"{sum(c['passed'] for c in cs)}"
        lines.append(f"| {link} | {len(cs)} | {passed} | {worst} | {EXAMPLE_V.get(num, '—')} |")
    return "\n".join(lines)


HEADER = "<!-- Written by scripts/validation.py; do not edit by hand. -->\n\n"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true", help="compare only; do not rewrite the tables")
    args = parser.parse_args()

    rows: Dict[str, List[Row]] = {}
    for c in CHECKS:
        try:
            err = float(c.measure())
        except Exception as exc:  # report, do not hide
            print(f"{c.key} {c.check}: {exc!r}", file=sys.stderr)
            err = math.inf
        rows.setdefault(c.key, []).append(Row(c.key, c.check, c.reference, err, c.tolerance, c.test, c.unit))
    examples = run_examples()
    ex_rows = example_rows(examples)

    failed = [r for rs in list(rows.values()) + list(ex_rows.values()) for r in rs if not r.passed]
    failed += [Row("V7", ex["folder"], "", math.inf, 0.0, "") for ex in examples.values() if ex.get("failed_to_run")]
    for r in failed:
        print(f"FAIL {r.key}: {r.check}: {fmt(r.error)} > {r.tolerance:.1e}", file=sys.stderr)

    if not args.check:
        OUT.mkdir(parents=True, exist_ok=True)
        for key in ("V1", "V2", "V3", "V4", "V5", "V6", "V8", "V9", "V10", "V11", "V12", "V14", "V17", "V18", "V19"):
            text = HEADER
            if rows.get(key):
                text += "Measured by `scripts/validation.py` on the code this site documents:\n\n" + table(rows[key]) + "\n"
            if ex_rows.get(key):
                text += ("\nRe-checked by the worked examples from their saved results (`--reuse`):\n\n"
                         + table(ex_rows[key]) + "\n")
            if key == "V2":
                text += ("\nStored by `benchmarks/becas_same_mesh/run.py` where BECAS's meshes and outputs were "
                         "available (largest difference over all 36 terms, each scaled as $|\\Delta K_{ij}|/\\sqrt{K_{ii}K_{jj}}$):\n\n"
                         + becas_stored_table() + "\n")
            (OUT / f"{key}.md").write_text(text, encoding="utf-8")
        (OUT / "V7.md").write_text(HEADER + examples_table(examples) + "\n", encoding="utf-8")
        n = sum(len(v) for v in rows.values()) + sum(len(v) for v in ex_rows.values())
        print(f"wrote {OUT.relative_to(ROOT)}: {n} rows, {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
