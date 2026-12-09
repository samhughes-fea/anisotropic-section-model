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
eigenvalue of a thin tube, (Ā₆₆/Ā₁₁)(2/R)², converging at second order. Example 19 checks the distortional stiffness of
rectangular boxes, 2304 D₂₂/(Et b²h²(b + h)²). Example 43 checks
the second-order terms of R11: the Wagner term N I_p / A, the quartic quadrature, the GBT
geometric matrix under uniform strain, and Brazier's ovalisation of a long tube. Errors are relative; the tolerances are those the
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
