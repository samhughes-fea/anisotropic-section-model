# 17 · Solution verification: the GCI of every 6 × 6 term

A solid section's stiffness comes from a 2D finite-element mesh, so it carries a
discretisation error. *Code verification* shows the solver converges to the right answer
where an exact one exists ([example 08](../08_isotropic_sections/),
[example 11](../11_solid_sections_vs_becas_vabs/)). *Solution verification* estimates the
error of a result where no exact answer exists, from the result itself on a sequence of
refined meshes. This example does that for every term of the 6 × 6, for the solid engine
and for the thin-walled one, with the grid
convergence index (GCI), computed by the suite's
[gci](https://github.com/samhughes-fea/gci) package (`gci.grid_convergence_index`). This
package does not compute it.

![Error against element size: the isotropic square against its exact values, the CAS and CUS boxes against their extrapolated values](figures/convergence.png)

![GCI of every term and coupling of the CAS and CUS boxes on the finest mesh](figures/box_gci.png)

![Thin-walled engine: relative error against segment size for the tube and the two-cell ellipse](figures/thin_walled_convergence.png)

## The method

With three meshes of sizes h₁ < h₂ < h₃ (fine first) and a result φ on each, the procedure
of Celik et al. (2008), which ASME V&V 20 adopts, gives:

- the **observed order** p, from the ratio of the two differences φ₃ − φ₂ and φ₂ − φ₁;
- the **Richardson-extrapolated value** φ_ext = (r^p φ₁ − φ₂) / (r^p − 1), with r = h₂/h₁;
- the **GCI**, a relative error band on the fine-mesh value:
  GCI = 1.25 |(φ₁ − φ₂)/φ₁| / (r^p − 1).

The meshes must refine systematically: the same topology, every element size scaled by the
same factor. Four meshes give two three-mesh windows. When the two windows give the same p,
the meshes are in the asymptotic range and the GCI can be trusted.

## The models

| Case | Meshes | Reference |
|---|---|---|
| Isotropic square, side 0.1 m, ν = 0 | Q8 at 8, 16, 32 elements a side; Q4 at 8, 16, 32 | GA = 5/6 G A (exact at ν = 0); GJ from the Saint-Venant series; EA and EI exact |
| CAS and CUS boxes at 15° ([examples 09](../09_composite_box_couplings/) and [10](../10_coupled_torsion/), Chandra et al. 1990 size, AS4/3501-6) | `_shared.composite_box.solid` at refine 1, 2, 3 and 4 (Q8, one element row per ply at refine 1) | none: the GCI is the estimate |

| Thin-walled CAS and CUS boxes | `_shared.composite_box.thin` at 2, 4 and 8 segments a wall | each other: straight walls should give the same 6 × 6 |
| Thin-walled aluminium tube, R = 0.1 m, t = 2 mm | regular polygon of 16, 32, 64, 128 segments | thin ring: EA = 2πERt, EI = πER³t, GJ = 2πGR³t + 2πGRt³/3 |
| Thin-walled carbon tube, same size, AS4/3501-6 [30]₄ | 16, 32, 64, 128 segments | none: the GCI is the estimate |
| Thin-walled two-cell ellipse, 1.0 × 0.24 m, skin [20/20/−45/45], web [45/−45/−45/45] at mid-chord | 32, 64, 128, 256 skin segments, web at n/8 | none: the GCI is the estimate |

The thin-walled engine integrates each straight wall segment exactly, so its only
discretisation error is the geometry: a curved wall drawn as a polygon. Refining means more,
shorter segments on the same curve.

Every diagonal term is reported, and every coupling with |K_ij| / √(K_ii K_jj) above 0.05.

## Results

**Isotropic square**

| Element | Term | Observed p | GCI (fine) | Extrapolated / exact |
|---|---|---:|---:|---:|
| Q8 | GA | 4.00 | 2.0e-7 | 1.000000000 |
| Q8 | GJ | 3.75 | 6.3e-7 | 0.999999985 |
| Q4 | GA | 2.00 | 1.0e-3 | 1.000000222 |
| Q4 | GJ | 1.98 | 1.1e-3 | 0.999987903 |

- The observed orders are the elements' nominal ones, h⁴ for Q8 and h² for Q4. The
  extrapolated values land on the exact ones, and on every term the GCI is larger than the
  fine mesh's true error, as it should be.
- EA and EI are exact on every mesh, because their displacement field is linear. Their
  differences are zero to round-off and the GCI reports them as converged (GCI 0).

**CAS and CUS boxes** (coarse window, then fine window)

| Box | Term | ρ | p | GCI (fine) |
|---|---|---:|---|---:|
| CAS | GA_X | | 1.33, 1.36 | 5.1e-4 |
| CAS | GJ | | 1.33, 1.33 | 3.2e-4 |
| CAS | EI_Y–GJ (bending–twist) | +0.53 | 1.39, 1.42 | 1.3e-4 |
| CUS | GA_X | | 1.32, 1.33 | 5.5e-4 |
| CUS | GJ | | 1.33, 1.34 | 3.2e-4 |
| CUS | EA–GJ (extension–twist) | −0.65 | 1.35, 1.39 | 1.9e-4 |

The full table, for every term and coupling, is printed by the script.

- **The boxes converge at about h^(4/3), not h⁴.** The box's inner corners are re-entrant
  (270°). There the Saint-Venant warping is singular, with stresses like r^(λ−1) and
  λ = 2/3 for torsion, and the energy and so the stiffness converge at h^(2λ) = h^(4/3).
  GJ shows exactly that in both windows (1.333, 1.332 on CAS). The other terms converge at
  1.3 to 1.7, because ply interfaces and corners contribute singularities of their own.
- **So the element's nominal order overstates the accuracy** of any section with corners,
  which every box spar and multi-cell blade section has. The GCI comes from the observed
  order, so it accounts for this. On the finest mesh every term and coupling is within
  0.06 %, and the two windows agree in p, so the meshes are in the asymptotic range.
- Uniform refinement is the costly way to get there. A mesh graded toward the inner corners
  would recover a higher rate, but its sizes no longer scale by one factor, so the GCI would
  need a representative size per mesh.

**Thin-walled engine**

| Section | Term | p (coarse, fine window) | GCI (fine) | Extrapolated vs exact |
|---|---|---|---:|---:|
| CAS, CUS boxes | all | none: 2, 4 and 8 segments agree to 2e-14 | | |
| Al tube | EA | 2.00 | 1.3e-4 | 5e-8 |
| Al tube | EI | 2.00 | 6.3e-4 | 3.9e-5 |
| Al tube | GJ | 1.99 | 8.8e-4 | 3.0e-6 |
| +30° carbon tube | GJ | 1.99, 1.99 | 8.8e-4 | |
| +30° carbon tube | EA–GJ | 2.00, 2.00 | 5.0e-4 | |
| Two-cell ellipse | GJ | 2.00, 2.00 | 2.2e-4 | |
| Two-cell ellipse | GA_X | 2.08, 2.02 | 1.6e-4 | |
| Two-cell ellipse | EA–GJ | 2.00, 2.00 | 1.3e-4 | |

- **Straight walls are exact.** Splitting a box's straight walls into more segments changes
  nothing beyond round-off, so on a box the thin-walled result has no discretisation error
  at all; its error against the solid model is the thin-wall modelling error, which mesh
  refinement cannot reduce.
- **Curved walls converge at h².** A polygon inscribed in a curve misses its length and
  enclosed area by O(h²), and every term, coupling and cell inherits that order. The two
  windows agree to 0.005 in p (0.06 for the ellipse's GA_X), so the GCI is reliable, and on the Al tube it bounds the true
  error on every term.
- **The ellipse bends in its own plane.** Its skin is unbalanced and thin, so a flapwise shear
  force moves the walls in the section plane. GA_X (1 / F_XX) is 2.1 MN here; a section kept
  rigid in its plane gives over 80 MN. OpenSG's shell walls agree with the first within 1 %.
- The extrapolated tube lands on the thin-ring formulas within 4e-5. The remainder is
  O((t/R)²), the wall's own bending through the thickness, which the thin-ring formulas leave
  out; it is a modelling difference, not a discretisation one.
- So for a blade section the thin-walled error budget is the airfoil's curvature over the
  segment length, which the GCI measures directly, and the thin-wall assumption itself, which
  only the solid engine or a shell model can measure.

## Checks

133 checks, about 80 s: the square's observed orders, extrapolated values and GCI bounds;
the boxes' GJ order within 0.05 of 4/3, every diagonal term's order in both windows, the
GCI on the finest mesh below 1e-3 for every term and coupling, and the GCI falling with
refinement; the thin-walled boxes' independence of segment count, the tubes' and ellipse's
order within 0.05 of 2 in the fine window (0.15 in the coarse one), the Al tube's extrapolated values on the thin ring
with its GCI bounding the true error, and every thin-walled GCI below 1e-3.

## Running it

```bash
pip install "gci @ git+https://github.com/samhughes-fea/gci@9ead20a74d83139d2f72c2bb44eb5cf380572eed"
python examples/17_solution_verification_gci/solution_verification_gci.py           # solve (about 80 s)
python examples/17_solution_verification_gci/solution_verification_gci.py --reuse   # redraw and re-check
```

## References

- Celik, I. B., Ghia, U., Roache, P. J., Freitas, C. J., Coleman, H. and Raad, P. E. (2008).
  Procedure for estimation and reporting of uncertainty due to discretization in CFD
  applications. *Journal of Fluids Engineering* 130(7), 078001.
- Roache, P. J. (1994). Perspective: a method for uniform reporting of grid refinement
  studies. *Journal of Fluids Engineering* 116(3), 405–413.
- Chandra, R., Stemple, A. D. and Chopra, I. (1990). Thin-walled composite beams under
  bending, torsional, and extensional loads. *Journal of Aircraft* 27(7), 619–626.
