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
textbook shear flow, by ASM's thin-walled section kept rigid in its own plane (`hoop="free"`), by
its standard thin-walled section, which deforms, and by the solid section. Differences of the
left / inner / right web's mid-height shear stress, in %:

| Poisson's ratio | wall [mm] | rigid thin-walled against textbook | rigid thin-walled against solid | deformable thin-walled against solid |
|---:|---:|---|---|---|
| 0 | 4 | -0.012 / -0.011 / -0.009 | -0.12 / +0.10 / -0.04 | -0.12 / +0.10 / -0.04 |
| 0 | 2 | -0.003 / -0.003 / -0.002 | -0.07 / +0.07 / -0.03 | -0.07 / +0.07 / -0.03 |
| 0.15 | 4 | -0.012 / -0.011 / -0.009 | -2.03 / +5.23 / -4.06 | -0.15 / +0.19 / -0.10 |
| 0.15 | 2 | -0.003 / -0.003 / -0.002 | -1.97 / +5.16 / -4.03 | -0.08 / +0.12 / -0.07 |
| 0.3 | 4 | -0.012 / -0.011 / -0.009 | -3.45 / +9.54 / -6.94 | -0.17 / +0.26 / -0.14 |
| 0.3 | 2 | -0.003 / -0.003 / -0.002 | -3.38 / +9.44 / -6.89 | -0.09 / +0.16 / -0.09 |

The rigid section gives textbook shear flow, so its 10 % on the inner web is not an error in the
code. The gap goes with Poisson's ratio and stays as the walls get thinner: it is the assumption
that the section is rigid ([R2](../r/R2_coupled_thin_walled.md), A1). Without it the errors are
under 0.3 % at every Poisson's ratio and fall with the thickness, so what is left is the walls'
thickness.

Composite walls on the same box, against a solid mesh whose elements meet at the joints. Errors in
% of the shear stiffnesses `1 / F[V, V]` and, under a vertical force, of the worst web's shear flow
as a share of the largest:

| walls | wall [mm] | GA_y rigid | GA_y deformable | GA_z rigid | GA_z deformable | web shear rigid | web shear deformable |
|---|---:|---:|---:|---:|---:|---:|---:|
| aluminium | 4 | -0.5 | -0.5 | -0.2 | -0.9 | 9.0 | 0.3 |
| aluminium | 2 | -0.3 | -0.3 | +0.3 | -0.4 | 9.0 | 0.2 |
| carbon 0 | 4 | -0.5 | -0.5 | -0.9 | -0.9 | 1.0 | 0.2 |
| carbon 0 | 2 | -0.3 | -0.3 | -0.5 | -0.5 | 0.9 | 0.1 |
| carbon 0/90 | 4 | -0.5 | -0.5 | -0.8 | -0.8 | 0.3 | 0.2 |
| carbon 0/90 | 2 | -0.2 | -0.2 | -0.4 | -0.4 | 0.3 | 0.1 |
| carbon quasi-isotropic | 4 | +0.1 | +0.1 | +1.5 | +0.8 | 9.1 | 0.1 |
| carbon quasi-isotropic | 2 | +0.1 | +0.1 | +1.1 | +0.4 | 9.1 | 0.1 |
| glass triax 0/+-45 | 4 | -0.3 | -0.3 | +1.9 | -0.4 | 15.3 | 0.3 |
| glass triax 0/+-45 | 2 | -0.1 | -0.1 | +2.1 | -0.2 | 15.2 | 0.2 |
| carbon +-30 | 4 | +0.4 | +0.4 | +36.4 | +0.9 | 50.5 | 0.4 |
| carbon +-30 | 2 | +0.2 | +0.2 | +35.8 | +0.4 | 50.7 | 0.2 |
| carbon +-45 | 4 | +0.6 | +0.6 | +136.2 | -0.7 | 79.2 | 1.8 |
| carbon +-45 | 2 | +0.3 | +0.3 | +136.0 | -0.7 | 79.5 | 1.2 |
| carbon 0 flanges, +-45 webs | 4 | -1.0 | -1.0 | -1.4 | -1.5 | 2.7 | 0.9 |
| carbon 0 flanges, +-45 webs | 2 | -0.5 | -0.5 | -0.7 | -0.8 | 2.3 | 0.4 |
| quasi-isotropic flanges, +-45 webs | 4 | -0.3 | -0.3 | +3.7 | +1.6 | 15.3 | 0.3 |
| quasi-isotropic flanges, +-45 webs | 2 | -0.1 | -0.1 | +2.8 | +0.8 | 15.2 | 0.2 |
| carbon 20 all round, +-45 inner web | 4 | +2345.2 | -2.2 | +0.9 | -0.1 | 6.5 | 0.1 |
| carbon 20 all round, +-45 inner web | 2 | +9483.1 | -1.2 | +0.8 | -0.2 | 6.0 | 0.5 |

In the last rows the 20° plies couple the flanges' stretching with their shear, and only the walls'
bending round the section holds the movement that follows, so the rigid section's error grows as
they get thinner. No correction factor is applied to either model. Except for the single-ply walls, each laminate is one
layer with its in-plane stiffness, so that the solid mesh has no ply interfaces at the joints.
