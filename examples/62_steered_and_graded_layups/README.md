# 62 · Steered and graded layups

A blade's plies are not all straight: a ply's angle can turn along the span (steered fibres,
or a gradual layup change), and a material can grade along it. At a station the section then
sits on a beam whose stiffness changes with x even where its shape does not. The first-order
tapered operator ([R13](../../docs/r/R13_section_spectrum.md) section 6d) carries each
point's stiffness rate `dC/dx` beside the node velocities
([R18](../../docs/r/R18_corners_and_jumps.md) section 3.8):
`SolidSectionAnalysis(mesh, angle_rates=...)` for turning plies (deg/m, per element) and
`stiffness_rates=` (and `loss_stiffness_rates=`) for a graded material. Every tapered output
follows: stiffness and stresses, the spectrum's first-order terms, mode bases, GBT matrices,
lateral and thermal loads.

The example takes a 300 × 100 mm carbon block, its top half at +30° turning at `r` deg/m
and its bottom half at −30° turning at `−r/2`, as a 2 m cantilever under end forces, and
compares the mid-span stresses with the 3D body solved along the span (each station's own
section fields, linear elements along x, 400 of them). It then grades a sandwich strip's
bottom face along the span and checks two exact properties.

![Mid-span stresses less the 3D body's, along the depth at mid-width](figures/steered_block.png)

## What it checks

| Check | Result |
|---|---|
| Steered block, 10 deg/m: mid-span stresses against the 3D body | within 1.6e-3 of the peak; the prismatic station is off by 1.2e-2 |
| Steered block, 20 deg/m | 6.4e-3 against 1.5e-2: the error left grows as the rate squared (first order) |
| Sandwich strip whose bottom face stiffens to 1.5 times over 6 m: energy in the middle half against plane-stress elasticity | 7.9e-7; the prismatic station misses 2.7e-4 |
| A uniformly heated graded aluminium section | stress free to 1.7e-5 of E α ΔT, falling 4 times when the grading halves |
| One loss factor on the steered block | damping = η × stiffness to 5e-15 |

## How to read the results

- **A ply that turns along the span changes the section's stiffness the way a taper does.**
  The prismatic station at mid-span is the right section with the wrong beam: it ignores that
  the stiffness changes along x, so the warping that carries the change is missing. At
  10 deg/m that is about 1 % of the peak stress; the first-order section takes it down to the
  level of the 3D body's own discretisation.
- **First order means the error left grows as the rate squared.** Doubling the steering
  rate quadruples what is left. Up to about 10 deg/m on a section this size (a degree of turn
  per tenth of the section's width) the first-order section is enough; much faster steering
  wants a jump or a finer description along the span.
- **A ply that stops is a jump, not a rate.** Use `solid.jump` (examples 57 and 58) for a
  drop; `angle_rates` and `stiffness_rates` describe gradual change.
- **Layup derivatives of a section with material rates are not built yet** (they are
  refused); the per-point stiffness rates are kept as their own field for them.
