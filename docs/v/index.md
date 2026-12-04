# V · Validation

The V manual is the evidence that the package computes what the
[R manual](../r/index.md) derives. Each V document evaluates the code against a
closed form, an independent computation or a published solution, states the error
measured and the tolerance asserted, and names the test that keeps the check in CI.
Each R document links to the V document that checks it, and each V document links
back.

## Documents

| Key | Title | Checks | Tests | Status |
|---|---|---|---|---|
| V1 | Closed forms | Bredt GJ, Benscoter warping, EΓ and Ip of a box; open GJ and Γ of an I-beam; the channel's shear centre; thin tubes; isotropic rectangles and thick tubes in the solid section | `test_closed_form.py`, `test_beam_stiffness.py`, `test_isotropic_sections.py` | Planned |
| V2 | BECAS on the same mesh | The solid section against BECAS run on identical meshes, term by term | `test_benchmark_becas_same_mesh.py`, `benchmarks/becas_same_mesh` | Planned |
| V3 | Published BECAS and VABS results | Every published validation case, term by term | `test_benchmark_vabs_becas.py`, `benchmarks/vabs_becas` | Planned |
| V4 | Shell models | Thin-walled and solid sections, restrained torsion and GBT against shell-fem models of the same structure | `test_section_from_geometry.py`, `test_beam_stiffness.py`, examples 01 to 06 | Planned |
| V5 | Reference beams and BeamDyn | `TimoshenkoBeam` against closed-form beams; BeamDyn decks against `TimoshenkoBeam` and the IEA 15 MW files | `test_timoshenko_beam.py`, `test_beamdyn_export.py`, example 07 | Planned |
| V6 | Strength and layup derivatives | Ply stresses against shell models; derivatives against finite differences | `test_strength_checks.py`, `test_strength_layup_derivative.py`, `test_solid_layup_sensitivity.py`, example 14 | Planned |
| V7 | The worked examples | Each example's checks, with its references and tolerances | `test_examples.py`, CI's `examples` job | Planned |

Until a document is written, the README's
[verification list](../../README.md#verification), the
[benchmarks](../../benchmarks/) and the [worked examples](../../examples/README.md)
summarise the checks.
