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
    Ply,
    PlyMaterial,
    WallLaminate,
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

__all__ = [
    "DEFAULT_SHEAR_CORRECTION",
    "FORMULATION_CSV_SCHEMA",
    "FormulationWriter",
    "GaussField",
    "Ply",
    "PlyField",
    "PlyMaterial",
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
]


def __getattr__(name: str):
    from anisotropic_section_model.thin_walled import thin_walled_geometry as _geometry

    if name in _geometry._DEPRECATED:
        return _geometry.deprecated_name(__name__, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
