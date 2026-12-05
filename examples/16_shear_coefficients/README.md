# 16 · Shear coefficients: definitions, methods and what ASM computes

A Timoshenko beam needs a shear stiffness κGA. A section loaded in shear warps, so it
has no single shear strain or rotation, and κ depends on how they are defined. The
classical definitions give different numbers for the same section, and two of them move
in opposite directions with Poisson's ratio. Taking κ = 5/6 for any rectangle, or any
fixed value for a blade section, assumes one definition and one shape without saying so.

This example computes κ with the solid section where the definitions can be told apart,
shows which one the package implements, and uses it to explain the shear gap that
[example 03](../03_timoshenko_vlasov_stiffness/) finds against its shell model.

![κ of rectangles against Poisson's ratio, and of a solid circle and a thin tube against the energy and Cowper definitions](figures/shear_coefficient_definitions.png)

![Example 03's box: thin-wall and shell terms against the solid section](figures/box_thin_solid_shell.png)

## The definitions

| Definition | κ from | Rectangle | Solid circle | Thin tube | With ν |
|---|---|---:|---:|---:|---|
| Uniform shear | κ = 1, or GA = G A_web for thin-walled I and box sections | 1 | 1 | 1 | none |
| Timoshenko (1921) | mean over centroid shear stress | 2/3 | 3/4 | 1/2 | none |
| Energy, elementary stresses | complementary energy of the Jourawski / shear-flow stresses | 5/6 | 9/10 | 1/2 | none |
| **Energy, exact flexure** (this package, BECAS, VABS) | complementary energy of the exact Saint-Venant flexure stresses | 5/6 at ν = 0, then shape-dependent | 6/7 at ν = 0 | 1/2 | κ falls |
| Cowper (1966) | section-averaged displacement and rotation in the 3D equations | 10(1+ν)/(12+11ν) | 6(1+ν)/(7+6ν) | 2(1+ν)/(4+3ν) | κ rises |
| Dynamic matching (Mindlin) | first thickness-shear frequency of 3D elasticity | π²/12 (plate) | – | – | mode-dependent |

The energy definition is

$$\frac{1}{\kappa G A} = \frac{1}{V^2}\int_A \frac{\tau_{xy}^2 + \tau_{xz}^2}{G}\,dA ,$$

with τ the exact flexure stresses. It is the one that keeps the beam's strain energy
equal to the section's, which is why every 6 × 6 in the package (thin-walled and solid,
[R2](../../docs/r/R2_coupled_thin_walled.md) and [R3](../../docs/r/R3_solid_section.md))
gives it: the flexibility is the energy of the Saint-Venant solution under unit forces.
For an anisotropic section there is no scalar κ: the shear block K₁₁, K₂₂, K₁₂ of the
6 × 6 and its couplings take its place, about the shear centre.

## The models

| Item | Value |
|---|---|
| Rectangles | 0.1 m wide, depth from 4 widths to a tenth of a width, shear along the depth; Q8, at least 8 elements a side |
| Solid circle | R = 0.05 m, four Q8 arc patches of 16 × 16 round a pin-hole of 10⁻⁴ R |
| Thin tube | R = 0.1 m, t = 2 mm (r/t = 50), four Q8 arc patches of 24 × 2 |
| Material | isotropic, E = 70 GPa, ν from 0 to 0.49 |
| Box spar | example 03's: carbon caps [0₂/45/−45/−45/45/0₂], glass webs [±45]s, 0.5 mm plies, 0.5 × 0.25 m on the mid-line; thin walls (8 per side) and a solid Q8 mesh with a row per ply; also with every ν set to zero |

Love's reference for the circle is computed in the script: the complementary energy of
his exact flexure stresses, by quadrature in polar coordinates.

```bash
python examples/16_shear_coefficients/shear_coefficients.py           # about 1 minute
python examples/16_shear_coefficients/shear_coefficients.py --reuse   # figures and checks from data/results.json
```

## Results

**Rectangles** (κ, shear along the depth):

| depth / width | ν = 0 | ν = 0.1 | ν = 0.2 | ν = 0.3 | ν = 0.4 | ν = 0.49 |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | 0.8333 | 0.8333 | 0.8333 | 0.8333 | 0.8333 | 0.8333 |
| 2 | 0.8333 | 0.8333 | 0.8331 | 0.8329 | 0.8327 | 0.8325 |
| 1 | 0.8333 | 0.8325 | 0.8307 | 0.8282 | 0.8255 | 0.8230 |
| 0.5 | 0.8334 | 0.8254 | 0.8071 | 0.7845 | 0.7607 | 0.7397 |
| 0.25 | 0.8334 | 0.7815 | 0.6814 | 0.5837 | 0.5034 | 0.4460 |
| 0.1 | 0.8334 | 0.5319 | 0.2869 | 0.1791 | 0.1263 | 0.0990 |

- At ν = 0 every rectangle gives 5/6: the exact flexure stresses are then the parabolic
  elementary ones. A deep rectangle stays at 5/6 for any ν.
- With ν > 0 a wide section's bending stress contracts it across its width
  (anticlastic curvature), and the shear stresses that keep it compatible gather at the
  edges. Their energy makes the section softer in shear: κ falls to 0.58 at a depth of
  a quarter of the width and ν = 0.3, and to 0.18 at a tenth. The wide case converges
  (0.17913 on 160 × 8 and 640 × 16 elements). Cowper's κ instead rises with ν, and
  has no dependence on the aspect ratio.

**Circle and tube.** The solid section matches the energy of Love's exact solution to
better than 10⁻⁶ at every ν (0.8571 at ν = 0, 0.8507 at 0.3, 0.8441 at 0.49), so it
implements the energy definition exactly. Cowper's value rises from the same 6/7 to
0.886 at ν = 0.3. The thin tube gives the energy's 1/2 for every ν; Cowper's is 6 %
higher at ν = 0.3 and 7.5 % at ν = 0.4, the gap example 03 finds at the IEA 15 MW root
tube.

**Example 03's box.** Thin-wall theory and the solid section agree within 0.4 % in both
shear stiffnesses, GJ and EΓ, with Poisson's ratio and without it. The solid section has
the Poisson coupling and the in-plane warping in full, so thin-wall theory does not miss
them in the shear stiffness. The shell model of example 03 is 3 to 4 % above both in GA:
it reads the shear strain from the section's averaged motion over the middle fifth of a
cantilever, a Cowper-type definition, which rises with ν. Its EΓ, 6 % above, is fitted
to a twist curve that fixes ρ/k (Benscoter's restraint ratio over the decay rate) well
but EΓ and S only together.

**What to use.** Name the definition. For a beam model fed by a 6 × 6, the energy
definition is the consistent one, and it is the one the section stiffness already
carries: read κ (or the shear block) from the section, do not assume it. A shear
stiffness extracted from a shell or 3D model by averaged displacements is a different
quantity; to compare like with like, take it from the strain energy of the segment with
the bending part removed.

## Checks

31 checks: 5/6 for every rectangle at ν = 0 and for the deep one at ν = 0.49; the wide
rectangle well below 5/6; κ falling with ν for every rectangle while Cowper's rises; the
circle against Love's energy at six values of ν, and Love's energy against 6/7; the thin
tube against 1/2 at six values of ν; Cowper 6 % above it at ν = 0.3; and example 03's box,
thin-wall against solid in GA_X, GA_Y, GJ and EΓ, with and without Poisson's ratio.

## References

Timoshenko (1921); Cowper, G. R. (1966), *The shear coefficient in Timoshenko's beam
theory*, J. Appl. Mech. 33; Love, A. E. H., *A treatise on the mathematical theory of
elasticity*, flexure of a circular bar; Mindlin (1951) for the plate value; Giavotto et
al. (1983) and Blasques and Stolpe (2012) for the energy-consistent section stiffness.
