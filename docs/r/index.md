# R · Reference theory

The R manual derives what the package computes. Every formula the code evaluates is
derived here, equation by equation, from a stated definition or a cited result; the
other manuals cite these documents by key, [R2], and their equations by number,
(R2.4), rather than restating them.

## Documents

| Key | Title | Implemented in | Status |
|---|---|---|---|
| R0 | Notation, frames and bibliography | all modules, `axes` | Planned |
| R1 | Classical thin-wall theory: shear flows, GJ, the warping function, centres, EΓ, closed forms | `ThinWalledSection.classical`, `closed_form`, `geometry_to_properties` | Planned |
| R2 | The coupled thin-walled section analysis: wall laws, the 6 × 6 and 7 × 7, the mass matrix | `thin_walled.ThinWalledSectionAnalysis`, `condensed_wall_stiffness` | Planned |
| R3 | The solid section: 2D finite-element warping and the fully coupled 6 × 6 | `solid.SolidSectionAnalysis` | Planned |
| R4 | Restrained torsion: Benscoter and Vlasov | `RestrainedTorsionBeam` | Planned |
| R5 | Generalised beam theory: warping, shear lag, distortion | `GeneralizedBeam`, `SectionModes` | Planned |
| R6 | Exact Timoshenko and Euler–Bernoulli beams | `TimoshenkoBeam` | Planned |
| R7 | Stress recovery and failure exposures | `SectionStrength`, `thin_walled.stress_recovery`, `ply_failure` | Planned |
| R8 | Layup derivatives of the section and of its ply stresses and exposures | `thin_walled.layup_sensitivity`, `thin_walled.stress_derivative`, `solid.layup_sensitivity` | Planned |
| R9 | Station modifiers: pretwist and taper | `SectionAnalysis.with_pretwist`, `with_taper`, `thin_walled.taper` | Planned |
| R10 | BeamDyn and windIO section tables | `BeamDynBlade`, `axes` | Planned |

Until a document is written, the README's
[theory sections](../../README.md#torsion-saint-venant-restrained-warping-and-distortion)
and the docstrings in the [API reference](../api/index.md) are the reference.

## Document template

Each R document has eight parts, in this order: problem; definitions and
assumptions; derivation; algorithm; implementation; limits; verification;
references. The rules for derivations, equations and citations are in the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#r-documents).
