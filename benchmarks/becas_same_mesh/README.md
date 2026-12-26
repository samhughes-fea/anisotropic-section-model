# ASM's solid section against BECAS on the same meshes

`solid.SolidSectionAnalysis` and BECAS solve the same cross-section problem (Giavotto et al.;
Blasques and Stolpe 2012). On the same mesh, with the same element and materials, they should
give the same 6 x 6 stiffness matrix and the same shear and tension centres to round-off. This
benchmark checks that, term by term and couplings included, on:

- **BECAS's own validation meshes** (`becas_cases.EXAMPLES`): the squares, the cylinders C1 to
  C4 (C3 at six stiffness contrasts, C4 the layered cylinder), the three-cell sections T1 to
  T3, the Yu et al. composite pipe (W3) and BECAS's wind-turbine airfoil section. They are read
  from a local, licensed BECAS (`BECAS_HOME`); nothing of BECAS is copied here.
- **Composite sections built here** (`becas_cases.BUILT`), written to BECAS input by
  `anisotropic_section_model.external.becas.write_becas`: an MH-104-style two-web blade section, CAS and CUS box beams and a
  layered composite cylinder. Their geometry, materials and layups are this benchmark's own
  (stated in each builder) and chosen to exercise every coupling; they are not reproductions of
  published specimens and are not compared with published values.

```bash
export BECAS_HOME=/path/to/BECAS        # local licensed copy; optional
python benchmarks/becas_same_mesh/run.py            # rewrites RESULTS.md and results.json
python benchmarks/becas_same_mesh/run.py --becas    # also runs BECAS (MATLAB or Octave on PATH)
pytest tests/test_benchmark_becas_same_mesh.py
```

When BECAS can be run, `run.py` calls it through ASM's adapter
(`anisotropic_section_model.external.becas.run_becas`, with our driver `run_becas.m`) on every case and
stores the resulting numbers (6 x 6, mass matrix, centres) in `becas_reference.json`. Only those numbers are
kept: BECAS's code, documents, example inputs and output files never enter this repository
(`_work/`, where the generated input and BECAS's output go, is git-ignored). The file's `_provenance`
says which BECAS and runtime made the numbers, when, with which command, and holds the SHA-256 of
the input our writer gave BECAS for each built case; a test fails if the writer would now write
anything else, so the numbers are rerun (`--becas`, `golden-change`) rather than silently stale.
Set `BECAS_VERSION` from your copy when recording: BECAS does not report its version.

## Stresses and Tsai-Wu (`stresses.py`)

    python benchmarks/becas_same_mesh/stresses.py            # ASM against the stored BECAS numbers
    python benchmarks/becas_same_mesh/stresses.py --becas    # rerun BECAS (BECAS_HOME, Octave)

Element-centre stresses (section and material axes) and BECAS's Tsai-Wu index for a general load,
on the built cases and on a blade cut (`blade_cut`, its mesh stored in `blade_cut_mesh.npz`), with the benchmark's own generic
strengths (`STRENGTHS`). BECAS's index is `a + b`, so each case runs at the load and twice the load
to recover the exposure. Numbers are in `becas_stress_reference.json`, results in
`STRESS_RESULTS.md`. BECAS reads element-centre values at the natural centre `(0, 0)`; its
material order is `[11, 22, 12, 13, 23, 33]` with `1` the fibre, and `FAILMAT.in`'s strengths pair
with material `1, 2, 3` (read from `BECAS_CalcStrainsElementCenter` and `BECAS_TsaiWu`).
Straight walls agree to round-off. Curved `Q8` elements differ by up to 5e-4 because BECAS places the
point slightly off there (next section); with ASM's strains taken at BECAS's point the gap falls
to 2e-6 or less (`STRESS_RESULTS.md`).
On Windows, `.gitignore`'s `**/BECAS*/` licence rule matches this folder (case folding): add
regenerated numbers with `git add -f`. They are BECAS results only, never BECAS code.

## What the comparison shows

ASM agrees with BECAS on the same mesh to round-off on every case (`RESULTS.md`; "max scaled"
is `|ΔK_ij| / sqrt(K_ii K_jj)` over all 36 terms, centres as a fraction of the section size).
BECAS 3.3 was run under GNU Octave 11.3 through `run_becas.m`:

| case | max scaled | largest term difference | centres |
| --- | --- | --- | --- |
| MH-104-style two-web section | 1.3e-10 | 5.7e-9 relative, on K24 (a coupling 1.7e-3 of its diagonals) | 4e-12 |
| CAS box beam | 7.6e-12 | 2.4e-9 relative, on K16 (a coupling 2e-4 of its diagonals) | 3e-13 |
| CUS box beam | 8.9e-12 | 9e-12 | 8e-15 |
| layered composite cylinder | 2.5e-13 | 1.5e-12 | 5e-15 |
| BECAS's 19 example meshes (squares, C1 to C4, T1 to T3, pipe, WT airfoil) | 6e-13 to 5e-11 | 1e-10 or better | 3e-13 or better |

Every one of the significant terms agrees to 6e-9 relative or better; the largest differences
are on small couplings, where round-off in either solver shows most. The test gate is 1e-6
scaled, and the stored BECAS numbers (`becas_reference.json`) let it run without BECAS.

Earlier references, kept in `RESULTS.md`:

| reference on the same mesh | cases | max scaled | centres |
| --- | --- | --- | --- |
| BECAS's output shipped with the example | S2 (E1/E2 = 10), S3 0°, C1, C2, C4 | 2e-12 to 1e-11 | 1e-13 of the section size or better |
| BECAS's output, S1 | S1 | 8e-6, explained below | 2e-16 |
| VABS's output shipped with the example | C3 at E1/E2 = 1 to 1e5 | 4e-13 to 6e-10 | 2e-11 or better |
| BECAS user guide tables (3 to 5 digits) | C3, C4, T1, T2, T3 | within the printed rounding (largest 0.26 %) | within the printed rounding |
| VABS, Yu 2005 (pipe, W3 mesh) | W3 | within 0.13 % on all nine terms | |

The fibre and fibre-plane angle conventions in `anisotropic_section_model.external.becas` are fixed by the data: T2's
-45° flanges and the pipe's ±45° walls give BECAS's and VABS's coupling signs only with them
(`test_angle_signs_are_fixed_by_the_data`).

The writer's angle conventions on curved walls (the airfoil's skin and caps follow the
loft) are confirmed by the MH-104-style case: BECAS reproduces ASM's couplings there,
signs included.

## Where BECAS puts a point in a curved element

BECAS 3.3's mass matrix agrees with ASM's to round-off on every mesh with straight elements. On the
three with curved `Q8` elements (`layered_cylinder`, `mh104` and the pipe W3) its rotary terms differ by
up to 1.8e-4. The cause is BECAS's: when it locates a point inside an 8-node element, the mid-side
node's departure from a straight third edge gets half its weight. `becas_interpolation.py` moves
ASM's own integration points by that offset, and the difference goes to 1.2e-12 or less on all three.
The same offset accounts for the stress gap on curved elements, which was put down to
discretisation until the mass matrix was compared. The 6 x 6 is not affected. The effect falls as
the mesh is refined, because the elements get straighter.

## BECAS's 3D functions

BECAS 3.3 also ships functions for a one-element-thick solid slice (names starting `BECAS_3d`). On
2026-12-24 they did not run as shipped: SHEFE v0.2, which they call, lacks a routine they need,
and one of them no longer matches BECAS's own solver. The central step, given the stiffness of our
own 8-node slice, returned BECAS's 2D 6 x 6 to 1e-11 on the squares S1 and S3_45. It assumes that both faces of
the slice are the same, so it has no taper or twist, and repeats the 2D answer. It is therefore not
used as a check. V11's whole beams and OpenSG's 3D segments are the solid checks.

## Data problems found in BECAS's example folders

Found by running ASM on every example mesh; each is evidenced in `RESULTS.md`.

- `S2_1/BECASresults.txt` is the E1/E2 = 10 result: S2_1's two materials are identical, and the
  file matches ASM on the `S2_10` mesh to 1e-11.
- `S3_22.5/` and `S3_45/BECASresults.txt` are both the 0° square's result (they match ASM on
  `S3_0` to 1e-11 and have no couplings).
- `S1/BECASresults.txt` was made with G = 41.667; `S1/MATPROPS.in` now holds G = E / 2.4 =
  41.6667. The G-dependent terms differ by exactly 41.6667 / 41.667 - 1 = -8.0e-6; the others
  agree to 1e-9.
- The user guide's C3 table columns headed `K11, K22, K33, K44 = K55, K66` hold `K22, K33,
  K11, K66, K44 = K55`, and its T1 rows `K26` and `K35` are swapped (`becas_published.py` has
  the evidence and the corrected labels).
- T2's `MATPROPS.in` swaps G13 / G23 and nu13 / nu23 of orthotropic #1 relative to T3 and the
  guide's material table (ASM uses the file as given; T2 and T3 differ by under 1 %).

## Provenance

- BECAS: Blasques, *User's Manual for BECAS*, Risø-R-1785 (DTU), validation section; results
  computed with BECAS cite Blasques J.P., Stolpe M., *Multi-material topology optimization of
  laminated composite beam cross sections*, Composite Structures 94(11) (2012) 3278-3289.
- MH 104 coordinates: UIUC airfoil coordinates database (`mh104.dat`).
- VABS pipe values: `benchmarks/vabs_becas/reference.py` (Yu 2005 via the PreVABS documentation).
