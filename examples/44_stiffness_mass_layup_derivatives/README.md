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
| 6 × 6 stiffness | 1e-9 to 9e-7 | 3e-7 to 2e-6 | 2e-9 | 2e-4 to 3e-3 |
| classical 4 × 4 | 5e-11 to 7e-8 | 2e-7 | 5e-10 | 2e-4 to 3e-4 |
| mass matrix | 4e-13 | 0 | 1e-11 | 2e-4 |
| Benscoter 8 × 8 | 1e-9 to 9e-7 | 3e-7 to 2e-6 | 2e-9 | 2e-4 to 3e-3 |
| second-order terms | 1e-9 to 8e-7 | 2e-6 to 3e-5 | 2e-7 | 2e-3 to 9e-3 |

The thin-walled derivatives, and the solid ones for angles and for the flange's middle ply,
are exact to the central difference's own precision. On the 2D mesh the thickness of an
**outer ply of a wall that meets another at a butt joint** is off by up to 0.3 % in the
stiffness and 0.9 % in the second-order terms. The rebuilt section's mass rate is ρ times
the flange's meshed length (0.404 m, as the flange runs on under the webs' butt ends), and
the derivative's is 0.1 kg/m² short. At a butt joint the web's end-edge node on its own
mid-line lands on the flange's outer corner node, and the two merge. The derivative moves the
merged node at the mean of the two walls' rates, but the rebuilt mesh splits them and ties
the web's node into the flange. This is bug log SM-003,
[#155](https://github.com/samhughes-fea/anisotropic-section-model/issues/155). Mitred
corners and T-junctions are unaffected (`tests/test_solid_layup_sensitivity.py`).

**Closed forms.** A ply thickness adds ρ per metre of wall to the mass: 1600 × 0.4 = 640
kg/m² for a ply of either flange or of the two webs, on the thin-walled section exactly.
Turning the 0° ply of the bottom flange by a degree moves its wall's axial and bending
stiffness by nothing (the wall law is stationary at 0°), so the section's diagonal terms
move by under 2e-4 per degree, against 1.4 % for its bending–twist coupling. They move at
all only because the section is already coupled.

**Thin-walled against solid.** The derivatives agree as the sections do. Per mm of the
0° ply: EA +0.21 and EI_YY +0.23 of their values on both; dEA, dEI_YY within 1 %, dEI_XX
3 %, and dGJ 7 % (a small, negative rate: −3.0 MN m² per metre against −2.8).

## What it means

A gradient-based layup optimiser can use the thin-walled derivatives, and the solid ones
for ply angles, as they are. For ply thicknesses on a 2D-meshed section with butt-jointed
corners, the outer plies' derivatives carry an error of up to 0.3 % until #155 is fixed;
mitring the corners (equal ply thicknesses in walls that meet) avoids it.

## Running

```bash
python examples/44_stiffness_mass_layup_derivatives/layup_derivatives.py           # solve, about 20 s
python examples/44_stiffness_mass_layup_derivatives/layup_derivatives.py --reuse   # re-check from data/results.json
```

## Checks

67 checks:
- every matrix of every parameter against the rebuilt section: 1e-6 thin-walled, 1e-5 solid
  (1e-4 for its second-order terms), and under 1 % for the outer plies at butt joints
  (#155);
- the mass rates against ρ times the wall lengths;
- the 0° ply's thickness raising EA and EI_YY;
- turning the 0° ply moving every diagonal term by under 1e-3 per degree and the coupling by
  over 1 %;
- the two engines' rates for the 0° ply within 5 % (10 % for GJ).

## References

- R8, [Layup derivatives](../../docs/r/R8_layup_derivatives.md).
