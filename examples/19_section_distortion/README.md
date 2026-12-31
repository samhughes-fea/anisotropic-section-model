# 19 · In-plane distortion: the modes, the wall bending that resists them, and how far they reach

A section can change shape in its own plane. Its walls keep their length but rotate at the
corners, so a box becomes a parallelogram and an aerofoil's trailing-edge cell flattens.
Nothing in the 6 × 6 resists this. The walls resist it by bending across their width, in
their own transverse bending stiffness D₂₂: in-plane distortion of the section is
out-of-plane bending of its walls. The distortion also warps the section along the beam,
which the walls' axial stiffness resists. GBT puts both into each distortional mode k:

$$C_k a'''' - D_k a'' + B_k a = q_k ,$$

with C the warping stiffness, D the shear and twisting stiffness and B the frame
(transverse wall-bending) stiffness. This is a beam on an elastic foundation: a
distortion started by an eccentric load, a gap between ribs or a ply drop dies out along
the beam over a length set by C, D and B. This example checks the frame stiffness in
closed form, then compares how far distortion reaches with how far restrained warping
reaches (example [18](../18_out_of_plane_warping/)). Examples [01](../01_box_spar_torsion/),
[02](../02_blade_torsion_hierarchy/) and [04](../04_box_spar_bending_axial/) show the
loaded response with GBT against shell models.

![Distortional modes of a box and of the three-cell blade section](figures/distortional_modes.png)

![Decay length of distortion against restrained warping on three 0.4 × 0.2 m boxes](figures/box_decay_lengths.png)

## Closed form

On a rectangular box (width b, depth h, walls with the same law), the inextensible
distortional mode turns the box into a parallelogram. Its corners warp by ±U, so each wall
translates along itself by 2U over its length, and the shear angle is γ = 8U/(bh). The
walls bend in double curvature between rigid corners. With the corner rotations free and
the wall end moments in equilibrium, the frame energy is 12 D₂₂ γ²/(b + h). The warping is
linear along each wall, with energy (1/3) Et U² (b + h). The eigenvalue is

$$\lambda_d = \frac{B}{C} = \frac{2304\, D_{22}}{Et\, b^2 h^2 (b+h)^2} ,$$

with Et and D₂₂ taken from the GBT wall law (the hoop force released). It leaves out the
walls' bending along the beam, which adds D₁₁ w″² to C, a (t/b)² term. With D = 0 the decay
length is (4/λ)^{1/4}.

## The models

| Item | Value |
|---|---|
| Boxes | 0.4 × 0.2 and 0.3 × 0.3 m on the mid-line, 4 segments a wall. Walls of 2 mm or 1 mm aluminium 6061-T6, T300/5208 [0/90]s or [45/−45]s of 0.5 mm plies |
| Blade section | Example 18's: NACA 0024, 1 m chord, webs at 0.18 and 0.48 chord, glass skins and webs, carbon caps, cut at mid-span by the geometry kernel on 31, 41 and 61 aerofoil points |

The blade's cut uses fewer points than the kernel's default (161), which is enough: the two
lowest eigenvalues agree within 0.12 % on 31 to 61 points, and within 0.2 % of the cuts on 81
and 161 points (2.388 and 20.77 1/m⁴ at 161). Before geometry kernel 0.9.12 the finer cuts had
sliver walls beside the spar caps, and their eigenvalues were wrong (D6 GB-005, #125).

```bash
python examples/19_section_distortion/section_distortion.py           # about 10 s
python examples/19_section_distortion/section_distortion.py --reuse   # figures and checks from data/results.json
```

## Results

**Boxes.** The lowest distortional eigenvalue matches the closed form within 2 × 10⁻⁴ for
all eight boxes.

| Walls | 0.4 × 0.2: λ [1/m⁴] | closed form | distortion decay [m] | Benscoter decay [m] |
|---|---:|---:|---:|---:|
| Al 2 mm | 0.37405 | 0.37407 | 1.80 | 0.14 |
| Al 1 mm | 0.09352 | 0.09352 | 2.56 | 0.14 |
| carbon [0/90]s | 0.11035 | 0.11035 | 2.45 | 0.32 |
| carbon [45/−45]s | 0.7538 | 0.7539 | 1.51 | 0.06 |

- Halving the wall divides λ by 4: D₂₂/Et scales with t². The decay length grows as 1/√t.
- The [45/−45] wall has seven times the [0/90] wall's frame stiffness, from its larger D₂₂,
  and less axial stiffness, so its distortion dies out soonest.
- Distortion reaches 6 to 25 times as far as restrained torsional warping on the same box.
  The frame resists distortion only through the walls' bending, which is far softer than
  their in-plane shear. The term D in GBT shortens the decay by less than 1 %.
- A square box with equal walls does not warp in torsion, so its Benscoter length is
  infinite. Its distortional mode is the same shape as on the rectangle.

**Blade section.** The lowest three distortional modes have λ = 2.39, 20.7 and 150 1/m⁴,
and decay over 1.12, 0.65 and 0.40 chords. The Benscoter torsional warping decays over 0.22
chords, and the slowest shear-lag mode over 0.29 (example 18).
- Mode 1 flattens the trailing-edge cell: its long, thin glass panels are the softest frame.
- Mode 2 bends the aft panels the same way.
- Mode 3 squeezes the nose cell.

**What is missing here.** The section has three cells, and they can also rack against each
other while their walls shear. Thin-walled GBT leaves this motion out, because its modes keep
the walls free of membrane shear (D6 GB-013, #470). The 2D section has it
(`SectionSpectrum`, elements of 10 mm): its two slowest end effects decay over 4.3 and 1.4
chords, both further than the distortion above. Its next three lengths, 1.05, 0.59 and 0.35
chords, belong to the three modes above, whose lengths leave out the walls' shear.

**What it means.** In-plane deformation reaches further than restrained warping: several box
widths along a spar, about a chord along this blade section for the modes above, and more
than four chords where its cells rack against each other. For the end effects of a section
with several cells, use the 2D section. A beam model with only the
6 × 6 is right only where distortion has died out, or where ribs and webs stop it. Near
the root, at load introductions and at web terminations, the section needs either a GBT
or shell model or a diaphragm closer than about a decay length. The trailing-edge panel
distorts first, which is where trailing-edge buckling and adhesive failures start on large
blades. Thicker skins or sandwich cores (a later example) raise D₂₂ as t³ and shorten the
reach.

## Checks

19 checks.
- The lowest distortional eigenvalue of eight boxes against the closed form (2 × 10⁻⁴, the
  neglected wall bending along the beam).
- Halving the wall dividing λ by 4, on both shapes.
- Distortion reaching further than the Benscoter warping on every rectangular box.
- The blade cut having three cells at each resolution.
- The two lowest blade eigenvalues on the 41-point cut against the 61-point cut (5 × 10⁻³).
- The eigenvalues ascending on every cut.
- The first blade mode reaching further than the Benscoter warping.

## References

Wright, R. N., Abdel-Samad, S. R. and Robinson, A. R. (1968), *BEF analogy for analysis of
box girders*, J. Struct. Div. ASCE 94; Schardt, R. (1989), *Verallgemeinerte Technische
Biegetheorie*; Davies, J. M. and Leach, P. (1994), *First-order generalised beam theory*,
J. Constr. Steel Res. 31; Gonçalves, R. and Camotim, D. on GBT for closed sections.
