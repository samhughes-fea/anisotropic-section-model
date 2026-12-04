"""anisotropic_section_model - beam section theory for anisotropic thin-walled sections.

Public API overview
-------------------
Section         ThinWalledSection (Saint-Venant shear flows and GJ, warping function,
                shear centre, EΓ; Timoshenko 6 x 6 and Timoshenko-Vlasov 7 x 7 from
                thin-wall theory), Wall, condensed_wall_stiffness
Torsion         RestrainedTorsionBeam (Benscoter / Vlasov: bimoment, warping torque),
                TorsionResponse
GBT             GeneralizedBeam and SectionModes (generalized beam theory: warping and
                cross-section distortion, ribs; shear lag and, with extensible walls,
                hoop strain and Poisson end effects), GBTSolution
Beams           TimoshenkoBeam (exact Timoshenko / Euler-Bernoulli beam elements from a
                6 x 6 or 4 x 4 section stiffness, all couplings), BeamSolution,
                euler_bernoulli_beam
Strength        SectionStrength (ply stresses and maximum-stress, Tsai-Wu, Hashin and Puck
                exposures over a thin-walled or 2D-meshed section, critical ply and point),
                SectionStrengthResult, CriticalPoint
Blade export    BeamDynBlade (a spanwise sweep of a BladeGeometry, or sections, into
                OpenFAST BeamDyn primary and blade files and windIO 2.0 elastic
                properties; reads both)
Closed form     rectangle_properties, i_section_properties, channel_properties,
                section_properties_from_geometry, reduced_section_from_integrals,
                principal axes of the full section (not only the reduced one)

Axes            ``axes``: the one public frame, the geometry kernel's blade frame B
                (X flapwise to the suction side, Y edgewise to the trailing edge, Z root to
                tip, right-handed; BeamDyn's strain order and twist) and every conversion
                out of it; SolidSection (2D finite-element sections in it)

Engine subpackages, moved from 1d-fem's ``section_integration``. They work in the engine
frame (beam axis x, section axes (y, z); ``axes.from_engine`` converts), and the classes
above give their results in the public frame:

- ``anisotropic_section_model.thin_walled``: wall laminates, condensed wall laws and the
  thin-walled section analysis (Saint-Venant, Benscoter warping, GBT modes, ply stress
  recovery, layup derivatives, taper);
- ``anisotropic_section_model.solid``: 2D finite-element sections for thick, solid and
  laminated cross-sections;
- ``section_analysis`` (the common ``SectionAnalysis`` result, in 1d-fem's beam axis x
  and strain order ``[eps_x, kappa_y, kappa_z, gamma_xy, gamma_xz, phi_x]``),
  ``ply_failure``, ``gbt_alignment``, ``closed_form``, ``geometry_to_properties``.

Walls are laminates: this package takes ``Laminate`` and ``integrate_abd`` from
``laminate_constitutive_model``, and its array ply-failure exposures for ``ply_failure``;
LCM laminates and materials plug into the moved code through ``from_laminate`` and
``from_material_card``. It never
extracts properties from a shell model; that is
``shell_fem.beam_section_properties``, and the two meet only in
tests and examples.
"""

from .thin_wall import ThinWalledSection, Wall, condensed_wall_stiffness
from .thin_walled.fields import (
    FORMULATION_CSV_SCHEMA,
    FormulationWriter,
    GaussField,
    PlyField,
    SectionField,
    WallField,
)
from .torsion import RestrainedTorsionBeam, TorsionResponse
from .gbt import GBTSolution, GeneralizedBeam, SectionModes
from .beam import BeamSolution, TimoshenkoBeam, euler_bernoulli_beam
from .beamdyn import BeamDynBlade
from .solid_section import SolidSection
from . import axes
from .section_analysis import SECTION_API_VERSION
from .section_strength import CriticalDerivative, CriticalPoint, SectionStrength, SectionStrengthDerivative, SectionStrengthResult
from .closed_form import channel_properties, i_section_properties, rectangle_properties
from .geometry_to_properties import (
    ReducedBeamSection,
    principal_axes_from_mass,
    principal_axes_from_moments,
    reduced_section_from_integrals,
    section_properties_from_geometry,
)

__version__ = "0.11.0"

__all__ = [
    "axes",
    "BeamDynBlade",
    "BeamSolution",
    "CriticalDerivative",
    "CriticalPoint",
    "FORMULATION_CSV_SCHEMA",
    "FormulationWriter",
    "GBTSolution",
    "GaussField",
    "GeneralizedBeam",
    "PlyField",
    "RestrainedTorsionBeam",
    "SectionField",
    "SectionModes",
    "SolidSection",
    "SECTION_API_VERSION",
    "SectionStrength",
    "SectionStrengthDerivative",
    "SectionStrengthResult",
    "ThinWalledSection",
    "TimoshenkoBeam",
    "TorsionResponse",
    "Wall",
    "WallField",
    "channel_properties",
    "condensed_wall_stiffness",
    "euler_bernoulli_beam",
    "i_section_properties",
    "ReducedBeamSection",
    "rectangle_properties",
    "principal_axes_from_mass",
    "principal_axes_from_moments",
    "reduced_section_from_integrals",
    "section_properties_from_geometry",
]
