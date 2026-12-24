# V1 · Closed forms

Checks [R1](../r/R1_thin_wall.md) and [R2](../r/R2_coupled_thin_walled.md) on isotropic
sections, and the solid section of [R3](../r/R3_solid_section.md) where a closed form exists.

## Method

Each check builds a section whose stiffness is known in closed form and compares the
package's value with it: the torsion constant of a rectangle (Roark's series, (R1.14))
against the solid section's $K_{66}/G$; the channel's second moments and shear-centre offset
(R1.15) against the thin-walled analysis; a box's $GJ$ against Bredt's formula plus the walls'
own Saint-Venant share; its $EA$ and $EI$ against the thin-wall integrals. Example 08 adds
the thin tube (Bredt–Batho), the slit tube, rectangles, I-beams and thick tubes, each by
the thin-walled and the solid section. Example 16 checks the shear coefficient: 5/6 for
rectangles at ν = 0, the energy of Love's exact flexure stresses for a solid circle, 1/2
for a thin tube at every ν, and thin-wall against solid on example 03's box. Example 12 checks the centres: the tension, mass and area centres of a
box against their weighted-wall closed forms, and its shear centre against the solid
section. Example 13 checks the reference coupling of the 6 × 6, EA times the
offset from the tension centre, and its removal at the centres and in principal axes.
Example 18 checks the out-of-plane
warping: Bredt and Benscoter's corner warping of single-cell boxes, and the lowest shear-lag
eigenvalue of a thin tube, (Ā₆₆/Ā₁₁)(2/R)², converging at second order. Example 43 checks
the second-order terms of R11: the Wagner term N I_p / A, the quartic quadrature, the GBT
geometric matrix under uniform strain, and Brazier's ovalisation of a long tube. Example 19 checks the distortional stiffness of
rectangular boxes, 2304 D₂₂/(Et b²h²(b + h)²). Errors are relative; the tolerances are those the
tests assert.

Example 17 adds solution verification: the grid convergence index (Celik et al. 2008,
computed by the suite's `gci` package) of every 6 × 6 term under uniform refinement. On
an isotropic square the observed order is the element's (Q8 h⁴, Q4 h²) and the
extrapolated values match the closed forms; on the CAS and CUS boxes the re-entrant inner
corners set it to about h^(4/3), and every term's GCI on the finest mesh is below 1e-3.
The thin-walled engine integrates straight walls exactly, so a box does not depend on its
segment count; on curved walls it converges at h², and the extrapolated tube matches the
thin-ring formulas.

## Results

```{include} measured/V1.md
```

## What it shows

On closed sections the thin-walled analysis reproduces the thin-wall closed forms to
round-off, because it contains them exactly. Where the closed form itself is an
approximation (Bredt–Batho on a thick tube, Roark's series truncated) the error measured is
the approximation's, and it shrinks as the wall gets thinner, as example 08's thickness
sweep shows.

## Web shear in a two-cell box, and the rigid section

`benchmarks/two_cell_web_shear` solves an aluminium two-cell box under a vertical shear force by
textbook shear flow, by ASM's thin-walled section, by the same thin walls free to move in the
section plane, and by the solid section. Differences of the left / inner / right web's
mid-height shear stress, in %:

| Poisson's ratio | wall [mm] | rigid thin-walled against textbook | rigid thin-walled against solid | deformable thin-walled against solid |
|---:|---:|---|---|---|
| 0 | 4 | -0.012 / -0.011 / -0.009 | -0.11 / +0.33 / -0.25 | -0.11 / +0.33 / -0.25 |
| 0 | 2 | -0.003 / -0.003 / -0.002 | -0.06 / +0.18 / -0.13 | -0.06 / +0.18 / -0.13 |
| 0.15 | 4 | -0.012 / -0.011 / -0.009 | -2.00 / +5.44 / -4.22 | +0.03 / +0.53 / -0.06 |
| 0.15 | 2 | -0.003 / -0.003 / -0.002 | -1.95 / +5.25 / -4.10 | +0.09 / +0.35 / +0.06 |
| 0.3 | 4 | -0.012 / -0.011 / -0.009 | -3.41 / +9.73 / -7.07 | +0.13 / +0.69 / +0.09 |
| 0.3 | 2 | -0.003 / -0.003 / -0.002 | -3.35 / +9.52 / -6.95 | +0.19 / +0.50 / +0.22 |

ASM's thin-walled section gives textbook shear flow, so its 10 % on the inner web is not an error
in the code. The gap goes with Poisson's ratio, and what is left at zero is the walls' thickness. At
0.3 it stays as the walls get thinner, and it closes once the section may deform in its own plane.
The cause is therefore the rigid section ([R2](../r/R2_coupled_thin_walled.md), A1), not thin walls
as such. This has been checked on one isotropic section. The solid section is the one to use for
web shear in a multi-cell section; no correction is applied.
