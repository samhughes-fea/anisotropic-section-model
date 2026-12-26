# U0 · Introduction

anisotropic-section-model (ASM) answers *what is this cross-section?* Given a beam
cross-section, as laminate walls along a midline, as a 2D finite-element mesh or as a
table of matrices, it returns the section's stiffness, mass, centres and warping, the
stress in every ply under the six section forces, the failure exposure of each ply,
and the derivatives of all of these with respect to ply angles and thicknesses. It
works on one section at a time: there is no span coordinate, no beam element and no
beam mesh. Walls are laminates of
[laminate-constitutive-model](https://samhughes-fea.github.io/laminate-constitutive-model/).

## What it computes

| Capability | Main names | Theory |
|---|---|---|
| Thin-walled sections from laminate walls: multi-cell shear flows, GJ, the warping function, shear and tension centres, EΓ, the 6 × 6 Timoshenko and 7 × 7 Timoshenko–Vlasov stiffness, the mass matrix | `ThinWalledSection`, `Wall`, `condensed_wall_stiffness` | [R1](../r/R1_thin_wall.md), [R2](../r/R2_coupled_thin_walled.md) |
| Solid and thick sections on a 2D finite-element mesh, fully coupled | `SolidSection`, `solid.SolidSectionAnalysis`, `solid.SectionMesh` | [R3](../r/R3_solid_section.md) |
| Solid sections on curved, twisted and tapered beams | `SolidSection(initial_curvature=, node_rates=)` | [R12](../r/R12_initial_curvature.md), [R9](../r/R9_pretwist_taper.md) |
| Thermal, moisture and residual loads: free beam strains and self-balancing stresses | `ThinWalledSection.hygrothermal`, `SolidSection.hygrothermal` | [R14](../r/R14_hygrothermal_sections.md) |
| Pressure, weight and centrifugal loads spread along the beam | `solid.SectionLoads` | [R15](../r/R15_section_loads.md) |
| End effects: the decaying modes of a section, and mode bases for a beam code | `solid.SectionSpectrum`, `SectionAnalysis.from_solid(mode_basis=)` | [R13](../r/R13_section_spectrum.md), [R5](../r/R5_gbt.md) |
| Section damping, prestress stiffness, waves and cut-on frequencies | `SolidSectionAnalysis.damping_matrix`, `SectionSpectrum(omega=)`, `ModeBasis.geometric` | [R16](../r/R16_section_damping.md), [R17](../r/R17_section_dynamics.md) |
| Stresses at free edges, corners, ply drops and web ends | `solid.corner_field`, `solid.SectionJump` | [R18](../r/R18_corners_and_jumps.md) |
| Restrained torsion (Benscoter, Vlasov): bimoment, warping stress, the split of the torque | `RestrainedTorsionBeam`, `TorsionResponse` | [R4](../r/R4_restrained_torsion.md) |
| Generalised beam theory: warping, shear lag, distortion, ribs, end effects | `GeneralizedBeam`, `SectionModes`, `GBTSolution` | [R5](../r/R5_gbt.md) |
| Exact prismatic Timoshenko and Euler–Bernoulli beams from a 6 × 6 or 4 × 4, as reference checks | `TimoshenkoBeam`, `BeamSolution` | [R6](../r/R6_timoshenko_beam.md) |
| Ply stresses and maximum-stress, Tsai–Wu, Hashin and Puck exposures over a section; the critical ply and point | `SectionStrength`, `SectionStrengthResult` | [R7](../r/R7_stress_recovery_failure.md) |
| Layup derivatives of the section and of its ply stresses and exposures | `thin_walled.layup_sensitivity`, `solid.solid_section_derivative`, `SectionStrength.derivative` | [R8](../r/R8_layup_derivatives.md) |
| Station modifiers: pretwist, curvature and taper | `SectionAnalysis.with_pretwist`, `with_curvature`, `with_taper` | [R9](../r/R9_pretwist_taper.md) |
| Closed-form isotropic sections and section properties from area integrals | `rectangle_properties`, `section_properties_from_geometry` | [R1](../r/R1_thin_wall.md) |
| BeamDyn and windIO 2.0 section tables of a blade | `BeamDynBlade` | [R10](../r/R10_beamdyn_windio.md) |
| The section contract a beam code reads | `section_analysis.SectionAnalysis`, `SECTION_API_VERSION` | [D10](../d/D10_package_boundary.md) |

The [R manual](../r/index.md) derives each one, and the [V manual](../v/index.md) gives
the measured errors.

## What it does not do

A function belongs here only if it can be written for one cross-section
([scope](../../SCOPE.md), [D10](../d/D10_package_boundary.md)). Anything solved
along the span, such as beam elements, assembly, supports, load cases and
envelopes, belongs to 1d-fem. The `RestrainedTorsionBeam`, `GeneralizedBeam` and
`TimoshenkoBeam` here are frozen reference checks of a section against closed forms
and shell models; they get no new features.

| Package | Holds | Depends on |
|---|---|---|
| **anisotropic-section-model** (this one) | the properties, stress recovery and layup derivatives of one cross-section | laminate-constitutive-model, NumPy, SciPy |
| [laminate-constitutive-model](https://samhughes-fea.github.io/laminate-constitutive-model/) | materials, plies, laminates, ABD, failure criteria and their stress gradients | NumPy |
| [implicit-geometry-kernel](https://samhughes-fea.github.io/implicit-geometry-kernel/) | blade and section geometry, the blade frame B and section cuts | NumPy, Shapely, Numba |
| [shell-fem](https://github.com/samhughes-fea/shell-fem) | shell and solid models of the whole blade, `beam_section_properties` from a shell | the geometry kernel and the constitutive model |
| [1d-fem](https://github.com/samhughes-fea/1d-fem) | beam elements and solves along the span; reads its sections from this package | this package |

ASM imports laminate-constitutive-model and nothing else of the suite. It reads a
geometry-kernel cut by its attributes, so it does not import the kernel; shell-fem
appears only in the tests and examples, where shell models are the reference.

## How to cite

Cite the release you used. The repository's [`CITATION.cff`](../../CITATION.cff)
holds the details, and GitHub's **Cite this repository** button formats them.

## Licence

MIT.
