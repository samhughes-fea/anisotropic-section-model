# V14 · shell-fem's reference cases

Checks [R2](../r/R2_coupled_thin_walled.md), [R3](../r/R3_solid_section.md),
[R12](../r/R12_initial_curvature.md), [R13](../r/R13_section_spectrum.md) and the tapered and thermal
sections against whole shell models. shell-fem solves seven clamped beams, R1 to R7, for section
models to compare with. ASM takes nothing from them but the geometry, the materials and the loads.

## Method

`benchmarks/shell_reference_cases` builds each beam from ASM's sections in two ways.

| Model | What it is | What it leaves out |
|---|---|---|
| `6x6` | Section forces from equilibrium, strains from the stations' 6 × 6 flexibility, integrated along the span | Everything the clamp, the free end and a change of section do to the section's shape |
| `modes` | A cantilever on the section's spectral mode basis, every amplitude held at the root | Decaying modes beyond the 24 slowest (48 for R5) |

Boxes and the straight tubes of R4 and R6 use shear-deformable walls (`solid.WallMesh`), the shell's
own idealisation. The tubes of R2 and R3 use the 2D mesh. The shell's numbers are stored in
`shell_reference.json` with the shell-fem commit they come from.

Two conventions have to match before the numbers can.

- **The plies' 0° direction.** shell-fem projects the global span axis on each element. ASM takes the
  local beam axis, and on a tapered section the lines the mesh nodes follow. On a bent or tapered tube
  these differ by a small angle that changes round the section, and the benchmark turns ASM's plies
  by it. Without that, curved composite tubes are 3 to 9 % off and the tapered sandwich 2.4 %.
- **The Bredt torque.** Uniform torque acts as a constant shear flow round the section, as in the shell
  model, so it does not flatten the tube.

## Results

```{include} measured/V14.md
```

Every number is in the benchmark's
[RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/shell_reference_cases/RESULTS.md).

| Case | `modes` against the shell | `6x6` against the shell |
|---|---|---|
| R1 boxes under gravity, rotation and pressure; pressurised tube | within 0.3 % | 2 % too soft |
| R2 straight, pretwisted and curved tubes, four walls | direct motions within 1.2 %, couplings within 1.5 % | straight within 4 %; pretwisted 8 to 29 % soft in torsion; curved up to 28 % soft |
| R3 tapered and sandwich tubes | within 0.8 % | within 1.1 % with the stations' taper; 11 % soft with prismatic stations |
| R4 heated and moist tubes | extension within 1.1 %, twist of the off-axis tube 1.1 % | extension 2.0 %, twist 1.2 % |
| R5 stress at a clamp and through a ply drop | within 1.4 %, but 9 % at the clamp's own section | not in the model |
| R6 tape at a rule's angle, cylinder | extension 0.4 %, twists 0.2 %, extension under torque 3 % | extension 2 % stiff, coupled twist 24 % high |
| R7 general anisotropic material | – | equal to the turned plies to round-off |

## Findings

- **The mode basis reproduces the shell.** What the 6 × 6 misses in R1, R2, R5 and R6 is end effects:
  the clamp stops the section changing shape, and in curved and pretwisted tubes that restraint reaches
  most of a span five chords long. A 6 × 6 beam is therefore too soft there, by up to 29 %.
- **A tapered section needs its taper.** Prismatic stations make the tapered sandwich 11 % too soft in
  bending; `taper_rates` brings it within 0.2 %.
- **On a tapered layered section, say which way 0° points.** With ASM's own convention (0° along the
  lines the nodes follow) and shell-fem's (the projected span axis) the same tapered sandwich differs by
  2.4 % in bending. Neither is wrong; they are different layups.
- **A curved layered wall changes shape when heated; a shell wall does not.** On the 2D mesh the heated
  [0/90]s tube's section grows 2.3 times as much as the shell's and distorts by 1e-3. The laminate expands
  far more through its thickness than round the section, so a curved wall changes its curvature. The mesh is
  converged in the number of walls, and the change follows the through-thickness expansion coefficient.
  `WallMesh`, whose bends between straight walls carry their own laminate, has 0.4 to 0.7 of it. The shell
  has none, which also explains the heated off-axis tube's distortion (461 × 10⁻⁶ in the shell, 680 on walls
  and 662 on the mesh). Tip extension is hardly affected.
- **R6 needs the rule's angles.** With Clairaut's angle at each station the cone's coupled twist is
  0.9 % lower than with a constant 15° (0.6 % in the shell).
- **R7:** the off-axis wall as a general anisotropic material gives the section of the turned plies.

Three defects came out of the comparison:

- `solid.WallMesh` misread a temperature gradient through the wall (SM-025, fixed).
- Curved walls drawn as many straight ones did not converge on a pretwisted `WallMesh` section
  (SM-026, fixed). R2 uses the 2D mesh.
- shell-fem's R6 tube had no glass wall under its tape. It is fixed there, and the numbers here are the
  corrected ones.

## Limits

- **At the clamp itself** 48 modes give 0.90 of the beam stress at the wall's centre where the shell has
  0.82. The value still falls as modes are added (0.99 with 24); 0.1 m away they agree within 0.3 %.
- **Through-wall gradients on coupled walls** cause twists under 2 % of the heated off-axis tube's, and
  the models disagree on them ([45/−45]s: 94 µrad in the shell, 103 on walls, 149 on the 2D mesh). The
  shell's stored section distortion there has the opposite sign to ASM's; shell-fem's own curved mesh has
  ASM's sign.
- The R6 cone is compared through the 6 × 6 only.
- Uniform loads, linear statics, one tube section.
