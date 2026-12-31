# R · Reference theory

The R manual derives what the package computes. Every formula the code evaluates is
derived here, equation by equation, from a stated definition or a cited result; the
other manuals cite these documents by key, [R2], and their equations by number,
(R2.4), rather than restating them.

## Documents

| Key | Title | Implemented in | Status |
|---|---|---|---|
| [R0](R0_notation.md) | Notation, frames and bibliography | all modules, `axes` | Written |
| [R1](R1_thin_wall.md) | Classical thin-wall theory: shear flows, GJ, the warping function, centres, EΓ, closed forms | `ThinWalledSection.classical`, `closed_form`, `geometry_to_properties` | Written |
| [R2](R2_coupled_thin_walled.md) | The coupled thin-walled section analysis: wall laws, the 6 × 6, centres, EΓ, the mass matrix; walls that shear through their thickness | `thin_walled.ThinWalledSectionAnalysis`, `condensed_wall_stiffness`, `solid.WallMesh` | Written |
| [R3](R3_solid_section.md) | The solid section: 2D finite-element warping and the fully coupled 6 × 6 | `solid.SolidSectionAnalysis` | Written |
| [R4](R4_restrained_torsion.md) | Restrained torsion: Benscoter and Vlasov | `RestrainedTorsionBeam` | Written |
| [R5](R5_gbt.md) | Generalised beam theory: warping, shear lag, distortion | `GeneralizedBeam`, `SectionModes` | Written |
| [R6](R6_timoshenko_beam.md) | Exact Timoshenko and Euler–Bernoulli beams | `TimoshenkoBeam` | Written |
| [R7](R7_stress_recovery_failure.md) | Stress recovery and failure exposures | `SectionStrength`, `thin_walled.stress_recovery`, `ply_failure` | Written |
| [R8](R8_layup_derivatives.md) | Layup derivatives of the section and of its ply stresses and exposures | `thin_walled.layup_sensitivity`, `thin_walled.stress_derivative`, `solid.layup_sensitivity` | Written |
| [R9](R9_pretwist_taper.md) | Station modifiers: pretwist and taper | `SectionAnalysis.with_pretwist`, `with_taper`, `thin_walled.taper`, `SolidSectionAnalysis(taper_rates=)` | Written |
| [R10](R10_beamdyn_windio.md) | BeamDyn and windIO section tables | `BeamDynBlade`, `axes` | Written |
| [R11](R11_second_order_terms.md) | Second-order, buckling and Brazier terms for beam codes | `SectionAnalysis.geometric_terms`, `axial_points`, `gbt_geometric_terms`, `gbt_brazier_terms` | Written |
| [R12](R12_initial_curvature.md) | Initial twist and curvature: the section on a curved beam | `solid.SolidSectionAnalysis(initial_curvature=)`, `ThinWalledSectionAnalysis(initial_curvature=)` | Written |
| [R13](R13_section_spectrum.md) | The decaying spectrum of a section (straight, curved, twisted; tapered to leading order) | `solid.SectionSpectrum` | Written |
| [R14](R14_hygrothermal_sections.md) | Thermal and moisture loads: free beam strains, thermal section forces, residual wall and ply stresses, end zones | `ThinWalledSection.hygrothermal`, `SolidSection.hygrothermal`, `solid.hygrothermal`, `solid.hygrothermal_rate` | Written |
| [R15](R15_section_loads.md) | Lateral loads and body forces: Giavotto's load-dependent solutions | `solid.SectionLoads`, `solid.SectionLoad` | Written |
| [R16](R16_section_damping.md) | Section damping from ply loss factors: the complex section, the mode basis, BeamDyn's coefficients | `solid.SolidSectionAnalysis.damping_matrix`, `ModeBasis.damping`, `beamdyn.stiffness_proportional_damping` | Written (2D meshes and `WallMesh`) |
| [R17](R17_section_dynamics.md) | Section dynamics: prestress, spin softening and Coriolis terms, waves and frequency limits | `solid.section_dynamics`, `ModeBasis.geometric`, `load_geometric`, `mass_blocks`, `SectionAnalysis.mass_blocks`, `SectionSpectrum(omega=, spin=, prestress=)` | Written (2D meshes and `WallMesh`) |
| [R18](R18_corners_and_jumps.md) | Singular fields at corners, free edges and jumps: exponents, intensities, averaged stress, matched spectra at a ply drop, material that changes along the span | `solid.corner`, `solid.jump` | Written (solid engine) |
| [R19](R19_wall_buckling.md) | Local buckling of a section's walls by finite strips | `thin_walled.wall_buckling` | Draft: optional, waits for a decision on the package boundary (#657) |

## Thin-walled sections, in reading order

The thin-walled derivations are spread over several documents, because each adds one effect to a theory
that the solid section shares. This is the order in which they build on each other; the recipes are in
[U9](../u/U9_thin_walled_how_to.md).

**Walls that do not shear through their thickness** (`ThinWalledSection`):

| Step | Derived in |
|---|---|
| Shear flow, torsion, warping and centres by hand | R1 sections 3.1 to 3.8 |
| The wall law and the coupled 6 × 6 | R2 sections 3.1 to 3.9 |
| The section moves in its own plane | R2 section 3.10 |
| Walls that end at each other's faces, and the trailing-edge bond | R2 section 3.11, R1 section 3.9 |
| Curved and twisted beams | R12 section 8 |
| Thermal and moisture loads | R14 |
| Taper as a coupling of the station | R9 |
| Restrained torsion, then shear lag and distortion | R4, R5 sections 3.1 to 3.5 |
| Distortion of a section that changes along the beam | R5 section 3.12 |
| Ply stresses, then layup derivatives | R7 sections 3.1 to 3.5, R8 sections 3.1 to 3.4 and 3.17 to 3.20 |

**Walls that do** (`solid.WallMesh`). They reuse the 2D section's operators (R3), so what is derived there for a
2D mesh holds for them once R2 section 3.12 has said how a wall's unknowns move the section's points:

| Step | Derived in |
|---|---|
| The walls' unknowns, and straight, curved and twisted beams | R2 section 3.12 |
| Corners and joints that change their angle | R2 sections 3.13 and 3.17 |
| Curved walls, walls that thicken, walls that end at faces | R2 sections 3.14, 3.18 and 3.16 |
| Tapered beams, with their loads, heat and decaying modes | R2 sections 3.15 and 3.20 |
| Damping, steered and tilted fibres, general materials | R2 section 3.19 |
| Spin and prestress | R2 section 3.21 |
| Decaying modes, loads along the beam | R13, R15 |
| Layup derivatives | R8 section 3.21 |

## Document template

Each R document has eight parts, in this order: problem; definitions and
assumptions; derivation; algorithm; implementation; limits; verification;
references. The rules for derivations, equations and citations are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#r-documents).

```{toctree}
:maxdepth: 1
:caption: R documents

R0_notation
R1_thin_wall
R2_coupled_thin_walled
R3_solid_section
R4_restrained_torsion
R5_gbt
R6_timoshenko_beam
R7_stress_recovery_failure
R8_layup_derivatives
R9_pretwist_taper
R10_beamdyn_windio
R11_second_order_terms
R12_initial_curvature
R13_section_spectrum
R14_hygrothermal_sections
R15_section_loads
R16_section_damping
R17_section_dynamics
R18_corners_and_jumps
R19_wall_buckling
```
