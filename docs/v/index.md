# V · Validation

The V manual is the evidence that the package computes what the
[R manual](../r/index.md) derives. Each V document evaluates the code against a
closed form, an independent computation or a published solution, states the error
measured and the tolerance asserted, and names the test that keeps the check in CI.
Each R document links to the V document that checks it, and each V document links
back.

## Documents

| Key | Title | Checks | R | Tests |
|---|---|---|---|---|
| [V1](V1_closed_forms.md) | Closed forms | Rectangle J_t, channel EI and shear centre, Bredt GJ of a box; example 08's tubes, I-beams and rectangles; the web shear of a two-cell box | R1–R3 | `test_closed_form.py`, `test_thin_walled_section_analysis.py`, `test_isotropic_sections.py`, examples 08, 41 and 45 |
| [V2](V2_becas_same_mesh.md) | BECAS on the same mesh | The solid section against BECAS run on identical meshes, 23 cases; the BECAS writer and reader | R3 | `test_benchmark_becas_same_mesh.py`, `benchmarks/becas_same_mesh` |
| [V3](V3_published_becas_vabs.md) | Published BECAS and VABS results | Every published term, couplings included; converged comparisons | R3 | `test_benchmark_vabs_becas.py`, `benchmarks/vabs_becas`, example 11 |
| [V4](V4_shell_models.md) | Shell models | Sections, restrained torsion, GBT, couplings and taper against shell models and the solid section | R2–R5, R9 | `test_beam_stiffness.py`, `test_torsion.py`, `test_coupled_torsion.py`, examples 01–06, 09, 10, 40, 42 |
| [V5](V5_beams_beamdyn.md) | Reference beams and BeamDyn | `TimoshenkoBeam` against closed forms; BeamDyn and windIO against BeamDyn and independently written files | R6, R10 | `test_timoshenko_beam.py`, `test_beamdyn_export.py`, example 07 |
| [V6](V6_strength_derivatives.md) | Strength and layup derivatives | Exposures at the strengths, linearity, derivatives against finite differences, ply stresses against a shell model | R7, R8 | `test_ply_failure.py`, `test_strength_checks.py`, `test_strength_layup_derivative.py`, `test_solid_layup_sensitivity.py`, examples 14, 15 and 44 |
| [V7](V7_examples.md) | The worked examples | Each example's checks, count and margin | all | `test_examples.py`, CI's `examples` job |
| [V8](V8_precomp_same_section.md) | PreComp on the same section | The thin-walled section against PreComp (through WISDEM) on four tubes, after PreComp's outer perimeter and per-ply hoop condensation; PreComp's double count at a flatback against the solid section | R2, R3 | `test_benchmark_precomp_same_section.py`, `test_benchmark_precomp_flatback.py` |
| [V9](V9_anba4_same_mesh.md) | ANBA4 on the same mesh | The solid section against ANBA4 run on identical triangle meshes, 10 cases: 6 × 6, mass matrix, centres and cell-mean stresses; converged meshes | R3, R7 | `test_benchmark_anba4_same_mesh.py`, `benchmarks/anba4_same_mesh` |
| [V10](V10_opensg.md) | OpenSG on the same mesh, on 3D segments and on shell walls | The solid section against OpenSG on the same meshes (6 x 6, mass, stresses, thermal loads, failure); tapered and pretwisted segments; the thin-walled section against OpenSG's shell walls | R2, R3, R7, R9, R14 | `test_benchmark_opensg.py`, `benchmarks/opensg_same_mesh`, `benchmarks/opensg_same_walls` |
| [V11](V11_solid_beams_3d.md) | Whole beams in 3D solid elements | Uniform, tapered and twisted beams against CalculiX, with one deck that Abaqus reads too | R3, R9, R12 | `test_benchmark_solid_beam_3d.py`, `benchmarks/solid_beam_3d` |
| [V12](V12_vabs.md) | VABS | A published VABS 4.1 run; the same-mesh cases that wait for a licence | R3, R7, R12 | `test_benchmark_vabs_same_mesh.py`, `benchmarks/vabs_same_mesh` |
| [V13](V13_code_coverage.md) | Every check against every code | What each code has checked, what differs and why, what is missing | all | – |
| [V14](V14_shell_reference_cases.md) | shell-fem's reference cases | Clamped boxes and tubes solved as shells: pressure, gravity, rotation, pretwist, curvature, taper, sandwich walls, heat and moisture, a clamp, a ply drop, a steered tape, a general material | R2, R3, R12, R13 | `test_benchmark_shell_reference_cases.py`, `benchmarks/shell_reference_cases` |
| [V15](V15_shear_deformable_walls.md) | Exit test of the shear-deformable walls | Every output of `solid.WallMesh`, and its stiffness, mass, decay rates and taper against the 2D mesh, before it can become the thin-walled default; what still fails | R2 | `test_wall_mesh_exit.py` |
| [V16](V16_trailing_edge.md) | The trailing edge of a blade cut | Pressed skins, the bond and an own bond laminate on thin walls against the solid section: stiffness, mass, ply stresses, thickness derivatives | R1, R3, R8 | `test_trailing_edge_thin_vs_solid.py`, `test_thin_walled_trailing_edge_bond.py` |
| [V17](V17_anba4_derivatives.md) | Layup derivatives against ANBA4 | The solid section's exact derivatives for a ply's angle, tilt and thickness (6 × 6, mass matrix, ply stresses) against finite differences of ANBA4, 11 parameters on 3 sections | R8 | `test_benchmark_anba4_layup_derivatives.py`, `benchmarks/anba4_layup_derivatives` |
| [V18](V18_anba4_damping.md) | Section damping against ANBA4 | The damping matrix against the energy each ply loses in ANBA4's solution, and against ANBA4's stiffness continued to complex moduli, 3 sections | R16 | `test_benchmark_anba4_damping.py`, `benchmarks/anba4_damping` |
| [V19](V19_calculix_section_waves.md) | Section dynamics against CalculiX | Waves along the beam and cut-on frequencies of laminated sections, at rest, under a steady stress and spinning, 8 cases on 3 sections | R17 | `test_benchmark_calculix_section_waves.py`, `benchmarks/calculix_section_waves` |

Each page states its method and shows a table of checks: the reference, the error
measured, the tolerance and the test. The tables are written by
`scripts/validation.py`, which the docs workflow runs before every build and which
fails the build if an error exceeds its tolerance, so the published errors are those
of the code the site documents. Run it locally with `python scripts/validation.py`
(rewrite the tables) or `--check` (compare only); it needs the test environment.

The pretwist coupling (R9.2) and the curved and twisted section (R12) are checked in
`test_solid_initial_curvature.py` against the pretwisted strip and the exact curved bar, and
the thin-walled section on a curved beam in `test_thin_walled_initial_curvature.py` against the
solid section and von Kármán's factor (R12 section 8); the
taper solved in the section (R9 section 3.5) and the tapered-box closed form (R9.5) in
`test_solid_taper_solved.py`, against a plane-stress model of a tapered strip. The
thermal and moisture loads of R14 in `test_thin_walled_hygrothermal.py` against closed forms
(Timoshenko's bimetal strip, a helical box, CLT) and in example 47 against a shell model;
on 2D meshes in `test_solid_hygrothermal.py` against the same closed forms, the thin-walled
section and the equilibrium of a cross-ply strip's free-edge stresses. The
second-order, GBT buckling and Brazier terms of R11 are checked in 1d-fem, where the beams
use them, and against closed forms in example 43 (V1).

## External section codes

The codes the section model is compared with, where their documentation is, and how to
cite them. The adapters to them are this package's (`anisotropic_section_model.external`,
[U5](../api/external.md)), under the suite's rule that a tool owns the adapters its own
checks use
([G-0024](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/G-0024-local-and-global-verification-and-validation.md)).
The documents are linked and cited, never committed: a manual whose terms restrict it to
licence holders, as BECAS's does, is kept only with the local installation.

| Code | What it is | Licence | Documentation | Used in |
|---|---|---|---|---|
| OpenSG | Multiscale constitutive modelling by the mechanics of structure genome: beam, plate and 3D solid properties with ply stresses; an open alternative to BECAS and VABS {cite:p}`bagla2025opensg` | Apache-2.0 | [manual](https://wenbinyugroup.github.io/OpenSG/index.html), [source](https://github.com/wenbinyugroup/OpenSG) | [V10](V10_opensg.md) |
| VABS | Variational asymptotic beam sectional analysis {cite:p}`yu2002` | proprietary | [vabs-doc](https://github.com/wenbinyugroup/vabs-doc), the most complete VABS documentation (Sphinx sources) | [V3](V3_published_becas_vabs.md), [V12](V12_vabs.md) |
| BECAS | Cross-section analysis of anisotropic, inhomogeneous sections of any geometry {cite:p}`blasques2012manual` | licensed (DTU agreement) | user's manual, cited, readable only with a BECAS licence | [V2](V2_becas_same_mesh.md), [V3](V3_published_becas_vabs.md) |
| ANBA4 | Anisotropic beam section analysis by generalised eigenvectors {cite:p}`morandini2010` | open source | [source](https://github.com/ANBA4/anba4) | [V9](V9_anba4_same_mesh.md), [V17](V17_anba4_derivatives.md), [V18](V18_anba4_damping.md) |
| PreComp | Thin-wall blade section properties {cite:p}`bir2006` | free (NREL) | user's guide | [V8](V8_precomp_same_section.md) |
| CalculiX | General finite elements; whole beams and slabs of a beam in 3D solids | GPL-2.0 | [site](http://www.calculix.de/) | [V11](V11_solid_beams_3d.md), [V19](V19_calculix_section_waves.md) |
| Abaqus | General finite elements; whole beams in 3D solids | proprietary | with the installation | [V11](V11_solid_beams_3d.md) |

OpenSG's report derives its beam models (shell cross-sections, tapered beams, panel
buckling), verifies them against VABS, SwiftComp and direct numerical simulation, and
works its examples on a wind turbine blade. It describes the FEniCSx implementation;
the current manual describes the 2.x release, installed with `pip install opensg`.

```{toctree}
:maxdepth: 1
:caption: V documents

V1_closed_forms
V2_becas_same_mesh
V3_published_becas_vabs
V4_shell_models
V5_beams_beamdyn
V6_strength_derivatives
V7_examples
V8_precomp_same_section
V9_anba4_same_mesh
V10_opensg
V11_solid_beams_3d
V12_vabs
V13_code_coverage
V14_shell_reference_cases
V15_shear_deformable_walls
V16_trailing_edge
V17_anba4_derivatives
V18_anba4_damping
V19_calculix_section_waves
```
