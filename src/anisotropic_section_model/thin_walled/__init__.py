# anisotropic_section_model/thin_walled/__init__.py
"""Thin-walled anisotropic sections: wall laminates, condensed wall laws, mid-line geometry, Saint-Venant analysis.

The mid-line geometry is ``MidlineGeometry`` (walls ``MidlineWall``); its names before
0.9.0, ``ThinWalledSection`` and ``Wall``, still resolve here with a
``DeprecationWarning`` until 1.0. The section class with laminate walls and public-frame
results is the top-level ``anisotropic_section_model.ThinWalledSection``.
"""

from anisotropic_section_model.thin_walled.fields import (
    FORMULATION_CSV_SCHEMA,
    FormulationWriter,
    GaussField,
    PlyField,
    SectionField,
    WallField,
)
from anisotropic_section_model.thin_walled.laminate import (
    DEFAULT_SHEAR_CORRECTION,
    WallLaminate,
    card_from_constants,
    make_ply,
)
from anisotropic_section_model.thin_walled.section_analysis import (
    FORCES,
    STRAINS,
    ThinWalledSectionAnalysis,
    stiffness_about,
)
from anisotropic_section_model.thin_walled.thin_walled_geometry import (
    MidlineGeometry,
    MidlineWall,
)
from anisotropic_section_model.thin_walled.wall_stiffness import (
    WALL_RESULTANTS,
    WALL_STRAINS,
    WallStiffness,
    beam_wall_stiffness,
    condense,
    condensed_wall_stiffness,
    gbt_wall_stiffness,
)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.from_geometry import thin_walled_from_cut
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.junctions import trimmed_walls, wall_ends, webs_on_foam
from anisotropic_section_model.thin_walled.layup_sensitivity import (
    LayupParameter,
    gbt_section_derivative,
    missing_warping_fields,
    section_analysis_derivative,
    section_derivative,
)
from anisotropic_section_model.thin_walled.matched_walls import matched_sections
from anisotropic_section_model.thin_walled.pressure import (
    BeamPressure,
    PressureResponse,
    end_thrust,
    outside_walls,
)
from anisotropic_section_model.thin_walled.skin_contact import TouchingSkins
from anisotropic_section_model.thin_walled.stress_recovery import (
    SaintVenantRecovery,
    WallPointStress,
    wall_point_stress,
)
from anisotropic_section_model.thin_walled.taper import (
    SectionTaper,
    section_taper_from_geometry,
)
from anisotropic_section_model.thin_walled.tapered_walls import TaperedWalls, ply_slopes, wall_slopes

from anisotropic_section_model.thin_walled.gbt_taper import TaperedCrossSectionModes
from anisotropic_section_model.thin_walled.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.thin_walled.layup_sensitivity import SectionDerivative
from anisotropic_section_model.thin_walled.stress_derivative import wall_point_stress_derivative
from anisotropic_section_model.thin_walled.taper import taper_derivative

__all__ = [
    "DEFAULT_SHEAR_CORRECTION",
    "FORMULATION_CSV_SCHEMA",
    "FormulationWriter",
    "GaussField",
    "PlyField",
    "SectionField",
    "WallField",
    "WallLaminate",
    "FORCES",
    "STRAINS",
    "ThinWalledSectionAnalysis",
    "stiffness_about",
    "MidlineGeometry",
    "MidlineWall",
    "WALL_RESULTANTS",
    "WALL_STRAINS",
    "WallStiffness",
    "beam_wall_stiffness",
    "condense",
    "condensed_wall_stiffness",
    "gbt_wall_stiffness",
    "card_from_constants",
    "make_ply",
    "CrossSectionModes",
    "thin_walled_from_cut",
    "LinearSectionField",
    "LayupParameter",
    "gbt_section_derivative",
    "missing_warping_fields",
    "section_analysis_derivative",
    "section_derivative",
    "matched_sections",
    "BeamPressure",
    "PressureResponse",
    "end_thrust",
    "outside_walls",
    "trimmed_walls",
    "wall_ends",
    "webs_on_foam",
    "TouchingSkins",
    "SaintVenantRecovery",
    "WallPointStress",
    "wall_point_stress",
    "SectionTaper",
    "TaperedWalls",
    "section_taper_from_geometry",
    "ply_slopes",
    "wall_slopes",
    "SectionDerivative",
    "TaperedCrossSectionModes",
    "hygrothermal_derivative",
    "taper_derivative",
    "wall_point_stress_derivative",
]

# the names before 0.9.0, gone in 1.0 (docs/u/U6_stability.md)
__deprecated__ = {"ThinWalledSection": "MidlineGeometry", "Wall": "MidlineWall"}


def __getattr__(name: str):
    from anisotropic_section_model.thin_walled import thin_walled_geometry as _geometry

    if name in _geometry._DEPRECATED:
        return _geometry.deprecated_name(__name__, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
