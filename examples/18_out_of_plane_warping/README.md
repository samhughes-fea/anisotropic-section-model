# 18 · Out-of-plane deformation: warping modes and how far they reach

A section deforms out of its own plane by warping: points move along the beam axis, so
plane sections do not stay plane. The Saint-Venant 6 × 6 carries the warping of a
uniform twist and a uniform shear force, solved once per section. What it does not
carry is warping that changes along the beam, which appears wherever the Saint-Venant
state is disturbed: at a clamp, a point load, a ply drop or a change of section. This
example separates the kinds of warping, computes the modes beyond Saint-Venant on a
three-cell blade section, and asks how far from a disturbance each one reaches.

![Torsional warping and the first five shear-lag modes of the blade section](figures/blade_warping_modes.png)

![Decay length of each mode, in chords](figures/decay_lengths.png)

![Thin tube: the lowest shear-lag eigenvalue against its closed form](figures/tube_shear_lag_convergence.png)

## Three kinds of warping

| Kind | Produced by | In the 6 × 6? | Where it matters |
|---|---|---|---|
| Saint-Venant torsional warping ω | a uniform twist rate | yes, through GJ | restrained at a clamp it gives the bimoment and warping stresses (Vlasov, Benscoter; [01](../01_box_spar_torsion/), [02](../02_blade_torsion_hierarchy/)) |
| Shear (flexural) warping | a uniform shear force | yes, through the shear block and κ ([16](../16_shear_coefficients/)) | shear deflection of short or soft-cored beams |
| Shear-lag modes | a disturbance of the Saint-Venant state | no | stress near clamps, load introductions and ply drops; decays along the beam |

`CrossSectionModes` finds the shear-lag modes from the generalised eigenproblem
E x = μ A x, the walls' membrane shear stiffness against their axial stiffness, with the
Saint-Venant fields removed. Mode j decays along the beam as exp(−√μⱼ x), so
ℓⱼ = 1/√μⱼ is its decay length. The Benscoter torsional decay length 1/k, with
k² = GJ S / (EΓ (GJ + S)) and S Benscoter's warping shear stiffness, is the same quantity
for the torsional warping.

## The models

| Item | Value |
|---|---|
| Blade section | example 02's: NACA 0024, 1 m chord, webs at 0.18 and 0.48 chord, built by the geometry kernel (`BladeGeometry.section_at`) and passed to `ThinWalledSection.from_geometry` |
| Laminates | E-glass/epoxy skins [0/45/−45/−45/45/0] and webs [45/−45/−45/45] of 0.5 mm plies; T300/5208 caps [0]₁₆ |
| Box | 0.4 × 0.2 m single cell, 8 segments a side: aluminium with equal walls; aluminium with webs half the flange thickness; carbon flanges [0/45/−45/90]s and [±45]s webs of 0.25 mm plies |
| Tube | R = 0.1 m polygon of 32, 64, 128 and 256 segments: aluminium 6061-T6 and T300/5208 [45/−45]s |

```bash
python examples/18_out_of_plane_warping/out_of_plane_warping.py           # about 1 minute
python examples/18_out_of_plane_warping/out_of_plane_warping.py --reuse   # figures and checks from data/results.json
```

## Results

**Box torsional warping.** At the corners of a single-cell box, Bredt's shear flow and
Benscoter's warping give

$$|\omega_c| = \frac{bh}{4}\,\frac{\left|b/(Gt)_f - h/(Gt)_w\right|}{b/(Gt)_f + h/(Gt)_w},$$

with alternating signs round the cell. The package matches it to round-off in all three
cases: 0.0066667 m² for the equal-wall aluminium box, 0.0053655 m² for the composite box,
and zero when b/(Gt)_f = h/(Gt)_w (webs half as thick as the flanges on a box twice as
wide as deep), the warping-free box.

**Tube shear lag.** On a thin tube the lowest shear-lag mode is the n = 2 cosine warping,
with μ₂ = (Ā₆₆/Ā₁₁)(2/R)², Ā the wall's membrane stiffnesses with the hoop force released.
The polygon converges to it at second order in the segment length (2.001 for both walls),
within 5 × 10⁻⁵ on 256 segments: 150.38 against 150.376 m⁻² for aluminium and 743.99 against
743.95 m⁻² for the [45/−45]s wall. The two error curves coincide because the error is the
polygon's chord error, which does not depend on the material. The [±45] wall's shear-lag
modes decay √(744/150) ≈ 2.2 times faster than the aluminium's: its shear stiffness is high
against its axial stiffness.

**Blade section.** The cut has three cells and three Saint-Venant warping modes. The five
lowest shear-lag modes decay over 0.30, 0.28, 0.20, 0.18 and 0.15 chords, against the
Benscoter torsional decay of 0.22 chords. Mode 1 is a trailing-edge-cell mode: the upper and
lower aft panels warp in opposite senses while the nose and caps barely move. Mode 2 moves
the nose against the trailing edge, mode 3 the nose against the webs.

**What it means for a beam model.** Every out-of-plane mode beyond Saint-Venant dies out
within about a third of a chord of the disturbance that excites it. A 6 × 6 beam model is
then accurate away from clamps, load introductions and ply drops; within a third of a chord
of them the stresses need the restrained-warping or shell solution, though the stiffness
of a long blade changes little. The slowest mode is a trailing-edge-cell mode, so the aft
panel is where a section-level model misses most near a disturbance.

## Checks

23 checks: the corner warping of the three boxes against the closed form (12) and its sign
alternation (3); the tube's μ₂ on 256 segments and its order of convergence for both walls
(4); the blade cut having three cells, its shear-lag eigenvalues ascending, every decay
length within half a chord, and the slowest shear-lag mode within twice the Benscoter
torsional decay length (4).

## References

Benscoter, S. U. (1954), *A theory of torsion bending for multicell beams*, J. Appl.
Mech. 21; Vlasov, V. Z. (1961), *Thin-walled elastic beams*; Reissner, E. (1946) on shear
lag in box beams; Schardt, R. (1989), *Verallgemeinerte Technische Biegetheorie*, for the
generalised beam theory modes; Jönsson, J. (1999), *Distortional warping functions and
shear distributions of thin-walled beams*, Thin-Walled Struct. 33.
