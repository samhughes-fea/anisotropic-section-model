"""2D finite-element analysis of beam cross-sections (thick, solid and laminated sections)."""

from anisotropic_section_model.solid.compare import (
    ABSENT,
    StationComparison,
    TermComparison,
    compare_analyses,
    compare_cut,
    compare_thick_stations,
    named_stiffness,
    published_from_record,
)
from anisotropic_section_model.solid.corner import (CornerField, CornerMode, CornerSector, CornerSpectrum,
                                                    corner_field, corner_sectors, corner_spectrum)
from anisotropic_section_model.solid.jump import (
    DelaminationRelease,
    JumpResponse,
    PlyEndField,
    SectionJump,
    delamination_release,
    drop_mesh,
    interface_length,
    ply_end_field,
)
from anisotropic_section_model.solid.from_geometry import section_mesh_from_cut, write_section_mesh_2d  # noqa: F401
from anisotropic_section_model.solid.material import (GeneralSolidMaterial, SolidMaterial, material_axes,
                                                      material_from_card)
from anisotropic_section_model.solid.mesh import SectionMesh, parse_section_mesh_2d, read_gmsh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.wall_mesh import WallMesh
from anisotropic_section_model.solid.section_dynamics import gyroscopic, prestress_stiffness, spin_softening
from anisotropic_section_model.solid.section_loads import LoadResponse, SectionLoad, SectionLoads
from anisotropic_section_model.solid.spectrum import (CoupledModes, SectionSpectrum, SpectralMode,
                                                      benscoter_decay_rates, gbt_decay_rates)
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
from anisotropic_section_model.solid.taper import solid_section_taper, solid_taper_derivative

from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.solid.from_kernel import kernel_layer_split, kernel_stack_split
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone
from anisotropic_section_model.solid.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.solid.hygrothermal_rate import hygrothermal_gradient
from anisotropic_section_model.solid.layup_sensitivity import TiltParameter, point_stress_derivative
from anisotropic_section_model.solid.mode_basis import ModeBasis, solid_mode_basis
from anisotropic_section_model.solid.nodal_operators import NodalOperators, nodal_operators
from anisotropic_section_model.solid.section_loads_derivative import section_load_derivative
from anisotropic_section_model.solid.structured import arc_patch, graded, rectangle_patch, structured_mesh

__all__ = [
    "ABSENT",
    "CornerField",
    "CornerMode",
    "CornerSector",
    "CornerSpectrum",
    "corner_field",
    "corner_sectors",
    "corner_spectrum",
    "JumpResponse",
    "DelaminationRelease",
    "PlyEndField",
    "delamination_release",
    "interface_length",
    "ply_end_field",
    "SectionJump",
    "drop_mesh",
    "SolidMaterial",
    "GeneralSolidMaterial",
    "StationComparison",
    "TermComparison",
    "compare_analyses",
    "compare_cut",
    "compare_thick_stations",
    "material_axes",
    "material_from_card",
    "named_stiffness",
    "parse_section_mesh_2d",
    "published_from_record",
    "read_gmsh",
    "LoadResponse",
    "SectionLoad",
    "SectionLoads",
    "SectionMesh",
    "SectionSpectrum",
    "SpectralMode",
    "CoupledModes",
    "benscoter_decay_rates",
    "gbt_decay_rates",
    "SolidSectionAnalysis",
    "WallMesh",
    "gyroscopic",
    "prestress_stiffness",
    "spin_softening",
    "solid_section_derivative",
    "solid_section_taper",
    "solid_taper_derivative",
    "write_section_mesh_2d",
    "HygrothermalEndZone",
    "ModeBasis",
    "NodalOperators",
    "SolidCrossSectionModes",
    "TiltParameter",
    "arc_patch",
    "graded",
    "hygrothermal_derivative",
    "hygrothermal_gradient",
    "kernel_layer_split",
    "kernel_stack_split",
    "nodal_operators",
    "point_stress_derivative",
    "rectangle_patch",
    "section_load_derivative",
    "solid_mode_basis",
    "structured_mesh",
]

# still offered, but not in __all__ (docs/u/U6_stability.md)
__deprecated__ = {"section_mesh_from_cut": "SectionMesh.from_kernel"}
