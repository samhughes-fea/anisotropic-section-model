# 13 · Where the couplings of a 6 × 6 come from

A section's 6 × 6 stiffness has off-diagonal terms for different reasons. Two codes can
report very different couplings for the same section only because they took the matrix
about different points or axes. This example separates the sources. It takes a 6 × 6
about an arbitrary point, moves it to the tension centre, turns it to the principal
bending axes, and reads what is left.

![Normalised couplings of three sections at each stage](figures/coupling_stages.png)

Each panel shows |K_ij| / √(K_ii K_jj), in B and BeamDyn's order: shear forces F_X and F_Y,
axial force N, bending moments M_X and M_Y, and torque M_Z.

## The sources

| Source | Example terms | Removed by |
|---|---|---|
| Reference | N–M (K_N,M = EA e), F–M_Z | taking the matrix about the tension centre (N–M) or the shear centre (F–M_Z) |
| Geometric | M_X–M_Y (EI_XY), F_X–F_Y | turning to the principal bending axes (M_X–M_Y). The shear block has its own principal axes |
| Material | N–M_Z (extension-twist), M–M_Z (bending-twist), F–N (extension-shear), F–M (shear-bending) | nothing: off-axis, unbalanced plies |
| Symmetry | which of the above can be non-zero | a mirror-symmetric geometry has no reference or geometric terms across its symmetry axis; a mirrored layup flips the sign of every material term |

The tension and shear centres are different points on an asymmetric or composite
section (example [12](../12_section_centres/)). So no single reference point removes
both N–M and F–M_Z. A code that reports about the tension centre keeps F–M_Z terms set
by the offset of the shear centre. Those terms are reference couplings, not material
ones.

## The models

| Item | Value |
|---|---|
| Aluminium box | 0.4 × 0.2 m on the mid-line, 6061-T6. Top flange and right web 4 mm, the other walls 2 mm. Arbitrary reference point (X, Y) = (0.05, −0.12) m |
| Carbon box | The same box in T300/5208, 0.5 mm plies. Top flange [+20]₈ and bottom flange [−20]₄ in their own axes, which is the same fibre direction seen from outside, as on a bend-twist (CAS) box. Webs [45/−45/−45/45], balanced. Also at −20° and 0° |
| Blade section | Three-cell NACA 2418, 1 m chord, built by the geometry kernel (webs at 0.18 and 0.48 chord, carbon caps). Glass skins [0/45/−45/−45/45/0], or [0/20₄/0] and [0/−20₄/0]. The 6 × 6 starts about the pitch-axis origin |

```bash
python examples/13_coupling_sources/coupling_sources.py           # about 10 s
python examples/13_coupling_sources/coupling_sources.py --reuse
```

## Results

**Aluminium box.**
- About the arbitrary point, N–M_X is 0.69 and N–M_Y is 0.31 (normalised), and F_X–M_Z is 0.52.
- About the tension centre (22, 22) mm, the N–M terms vanish to round-off. Each equals EA times the offset when the point is moved, exactly.
- Turning by 1.96° to principal axes removes EI_XY (0.04).
- F_X–M_Z and F_Y–M_Z stay at 0.09 and 0.11, because the shear centre is at (40, 48) mm, 31 mm away. At the shear centre, a shear force gives no twist.
- No extension-twist or bending-twist term appears at any stage: the walls are isotropic.

**Carbon box.**
- About the arbitrary point the matrix looks like the aluminium box's with more terms.
- Moved and turned (principal angle 7.8°), it keeps a bending-twist M_Y–M_Z of 0.70 and an extension-shear F_Y–N of 0.68. These are the two couplings a CAS layup is built for. Smaller extension-twist, shear-bending and shear-twist terms of 0.03 to 0.11 come with them.
- Every material term flips sign with the ply angle, to 3 × 10⁻⁴.
- At 0° every material term is below 1.3 × 10⁻⁵. The residual is the webs' plate bending-twist stiffness D₁₆: a [±45] laminate is balanced in its membrane terms but not in bending. It is also why the sign flip is not exact, since the webs do not flip.

**Blade section.**
- With balanced skins, every material term is below 10⁻⁶. All the couplings at the pitch axis are reference and geometric ones.
- With skins at 20°, the same angle on both surfaces in their own axes, the fibres wind round the section as one helix. That leaves an extension-twist N–M_Z of 0.12, as on a CUS box, plus edgewise bending-twist (0.06) and shear-bending (0.11, 0.09) terms. The flapwise bending-twist is only 0.003. A bend-twist blade needs the suction and pressure skins (or caps) at opposite angles in their own axes, as on the carbon box.

**What it means for comparing codes.** Move every code's 6 × 6 to the same point and axes
before comparing coupling terms. Report the material couplings only after moving to the
tension centre and turning to principal axes. Report the F–M_Z terms with the shear-centre
offset that explains them. The IEA 15 MW benchmark of the thesis compares the codes in
this form.

## Checks

26 checks.
- **Aluminium box:**
  - N–M coupling present about the arbitrary point and zero about the tension centre;
  - |K_N,M| against EA |d| about a moved point;
  - EI_XY present in the box's axes and zero in principal axes;
  - no extension-twist or bending-twist term;
  - no twist from a shear force at the shear centre.
- **Carbon box:**
  - bending-twist left in principal axes;
  - each material term flipping sign with the ply angle (to 10⁻³, the webs' D₁₆);
  - each zero at 0° (to 10⁻⁴).
- **Blade:**
  - no material term with balanced skins;
  - each flipping sign with the skin angle;
  - extension-twist left with the skins at 20°.

## References

Hodges, D. H. (2006), *Nonlinear composite beam theory*, the reference line and the
transformation of the 6 × 6; Chandra, R., Stemple, A. D. and Chopra, I. (1990), CAS and
CUS box beams; Lekhnitskii and Jones, *Mechanics of composite materials*, D₁₆ of angle-ply
laminates; example [09](../09_composite_box_couplings/) for the ply-angle sweep of the
CAS and CUS couplings.
