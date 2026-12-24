# 44 · Layup derivatives of the stiffness and mass

Layup optimisation of a blade needs the derivative of every section property with respect
to each ply angle and ply thickness. ASM computes them exactly, by differentiating each step
of the section solution ([R8](../../docs/r/R8_layup_derivatives.md)), with no finite
differences:

- `thin_walled.layup_sensitivity.section_derivative` on a thin-walled section;
- `solid.layup_sensitivity.solid_section_derivative` on a section meshed in 2D;
- `section_analysis_derivative`, which turns either one into the derivative of the
  station's `SectionAnalysis` in frame B, as the contract hands it to a beam code.

[Example 15](../15_strength_layup_derivatives/) differentiates the strength results. This
example covers the stiffness and mass that a structural or aeroelastic optimiser needs.

![Derivatives of the diagonal terms, and exact against rebuilt sections](figures/layup_derivatives.png)

## The model

The box is a 0.4 × 0.2 m composite spar (mid-line), T300/5208 carbon/epoxy from
laminate-constitutive-model's library:

| Laminate | Wall | Plies, bottom face first |
|---|---|---|
| 1 | bottom flange | 45/−45/0/−45/45, 0.5 mm each and the 0° ply 2 mm |
| 2 | webs | 45/−45/−45/45, 1 mm each |
| 3 | top flange | 0/30/−30: 1.5, 0.5 and 0.5 mm |

The walls differ in thickness, so the 2D mesh (8 elements along each wall, one row per ply)
butt-joins them at the corners. Five parameters:

| Parameter | Ply |
|---|---|
| L1.p3.thickness | the bottom flange's 2 mm 0° ply |
| L1.p1.thickness | the bottom flange's outer 45° ply |
| L2.p1.thickness | a web's outer 45° ply |
| L3.p2.angle | the top flange's 30° ply |
| L2.p1.angle | a web's outer 45° ply |

Each exact derivative is compared with a central difference of two sections rebuilt with
the ply changed: 1e-3 degree for an angle, 1 µm for a thickness. The comparison covers the
6 × 6 stiffness, the classical 4 × 4, the 6 × 6 mass matrix, the Benscoter 8 × 8 and the
second-order terms (example 43), all in frame B about the origin.

## Results

**Exact against rebuilt.** The largest error in each matrix, over its largest derivative:

| | thin-walled | solid, angles | solid, the 0° ply's thickness | solid, outer plies' thickness |
|---|---:|---:|---:|---:|
| 6 × 6 stiffness | 1e-9 to 9e-7 | 4e-7 to 3e-6 | 2e-9 | 3e-7 to 2e-6 |
| classical 4 × 4 | 5e-11 to 7e-8 | 1e-7 to 4e-7 | 6e-10 | 4e-8 to 9e-8 |
| mass matrix | 4e-13 | 0 | 1e-11 | 1e-11 |
| Benscoter 8 × 8 | 1e-9 to 9e-7 | 5e-7 to 3e-6 | 2e-9 | 3e-7 to 2e-6 |
| second-order terms | 1e-9 to 8e-7 | 3e-6 to 5e-5 | 2e-7 | 8e-7 to 2e-6 |

All the derivatives are exact to the central difference's own precision. On the 2D mesh
the thickness of an **outer ply of a wall that meets another at a butt joint** was off by
up to 0.3 % in the stiffness and 0.9 % in the second-order terms until bug log SM-003
([#155](https://github.com/samhughes-fea/anisotropic-section-model/issues/155)) was fixed:
the web's end-edge node on its own mid-line landed on the flange's outer corner node, the
two were merged, and the derivative moved the merged node at the mean of the two walls'
rates while the rebuilt mesh split them. The mesh now keeps such nodes apart and ties the
other wall's node into the master strip, as the rebuilt mesh does, and where the tied node
sits on a ply interface the tie's rate is the mean of its two one-sided rates. The mass
rate is now ρ times the flange's meshed length (0.404 m, as the flange runs on under the
webs' butt ends) for the derivative as for the rebuilt section.

**Closed forms.** A ply thickness adds ρ per metre of wall to the mass: 1600 × 0.4 = 640
kg/m² for a ply of either flange or of the two webs, on the thin-walled section exactly.
Turning the 0° ply of the bottom flange by a degree moves its wall's axial and bending
stiffness by nothing (the wall law is stationary at 0°), so the section's diagonal terms
move by under 2e-4 per degree, against 1.4 % for its bending–twist coupling. They move at
all only because the section is already coupled.

**Thin-walled against solid.** The derivatives agree as the sections do. Per mm of the
0° ply: EA +0.21 and EI_YY +0.23 of their values on both; dEA, dEI_YY within 1 %, dEI_XX
3 %, and the rate of the torque per twist with the beam free to bend, 1 / F_ZZ, within 1 %. The
rate of the 6 × 6's own GJ term is what is left of two large, opposite effects, the ply's
stiffness and its bending–twist coupling: −1.0 MN m² per metre on the thin walls, as OpenSG's
shell walls give, and −2.8 on the solid, a gap of 5 % of the rate of 1 / F_ZZ.

## What it means

A gradient-based layup optimiser can use the derivatives of either engine as they are, for
ply angles and ply thicknesses, with mitred or butt-jointed corners.

## Running

```bash
python examples/44_stiffness_mass_layup_derivatives/layup_derivatives.py           # solve, about 20 s
python examples/44_stiffness_mass_layup_derivatives/layup_derivatives.py --reuse   # re-check from data/results.json
```

## Checks

69 checks:
- every matrix of every parameter against the rebuilt section: 1e-6 thin-walled, 1e-5 solid
  (1e-4 for its second-order terms);
- the mass rates against ρ times the wall lengths (the meshed flange lengths on the 2D
  mesh, for the derivative and the rebuilt section);
- the 0° ply's thickness raising EA and EI_YY;
- turning the 0° ply moving every diagonal term by under 1e-3 per degree and the coupling by
  over 1 %;
- the two engines' rates for the 0° ply within 5 % (torsion as 1 / F_ZZ).

## References

- R8, [Layup derivatives](../../docs/r/R8_layup_derivatives.md).
