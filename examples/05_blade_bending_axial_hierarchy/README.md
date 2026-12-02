# 05 · Blade bending and axial load: shear, shear lag, distortion and diffusion

Example 04 took bending and axial load beyond Euler-Bernoulli on a rectangular box.
This example does the same on the three-cell blade section of shell-fem's [example 20](https://github.com/samhughes-fea/shell-fem/tree/main/examples/20_blade_beam_properties) and example 02
(NACA 0024, 1 m chord, glass skins and webs, 16-ply carbon spar caps), where the caps
are 22 times stiffer per unit length than the skins and the section is far from rigid
in its plane. Everything is checked against a shell model of the same blade: the
geometry kernel's curved 8-node shell mesh, FSDT, skins on their mid-surface, the caps
stacked on the skin.

1. **Euler-Bernoulli → Timoshenko**, with the 6 × 6 from thin-wall theory and the
   shell's own 6 × 6 from `beam_section_properties`, solved with `TimoshenkoBeam`.
2. **Shear lag** (GBT warping modes): the axial stress across the spar cap at the
   clamped root.
3. **Distortion** (GBT distortional modes): suction on the upper skin, and ribs.
4. **Diffusion**: an axial load fed into the caps alone, as at a root insert or a cap
   termination, spreading into the skins along the span.

![Tip deflection by theory, the deflection along the span, and the axial stress across the upper cap at the root](figures/blade_bending.png)

![Suction on the upper skin: skin and web deflection against the number of distortional modes, the distorted tip section, and the effect of ribs](figures/blade_skin_suction.png)

![An axial load fed into the caps spreading into the skins along the span and round the section](figures/blade_axial_diffusion.png)

## The model

| Item | Value |
|---|---|
| Section | NACA 0024, 1 m chord, pitch axis at 0.3c, 3 m long (L/chord = 3), root clamped; built by the geometry kernel (`BladeGeometry`, layout `2D-F-LC-0R`) |
| Skins | [0/±45/∓45/0] E-glass (3 mm) all round |
| Caps | [0]₁₆ T300/5208 (8 mm) between the webs, stacked on the skin |
| Webs | [±45]s E-glass (2 mm) at 0.18c and 0.48c |
| Shell | The kernel's curved shell mesh (`quadratic_shell_mesh`, 6 cm round the section), FSDT on the skins' mid-surface, caps and skin stacked in one laminate offset inward, 16 elements along the span, tip left open |
| GBT | 32 elements, graded towards the clamp and the ribs |
| Loads | 5 kN flapwise at the tip through a tip rib; 2 kPa suction on the upper skin; 50 kN axial into the caps alone at the tip |

Section: EI_flap = 11.51 MN m², GA_flap = 11.74 MN (thin-wall) and 12.68 MN (the
shell's own 6 × 6 on this segment; the Poisson effect of example 03).

```bash
python examples/05_blade_bending_axial_hierarchy/blade_bending_axial_hierarchy.py           # about 6 min
python examples/05_blade_bending_axial_hierarchy/blade_bending_axial_hierarchy.py --reuse   # redraw from data/results.json
```

## Results

**Flapwise tip force** (5 kN through a tip rib, tip deflection):

| Model | Tip [mm] | / shell |
|---|---:|---:|
| Euler-Bernoulli | 3.911 | 0.756 |
| Timoshenko, thin-wall 6 × 6 | 5.189 | 1.002 |
| Timoshenko, shell 6 × 6 | 5.095 | 0.984 |
| GBT, plane sections | 5.054 | 0.976 |
| GBT + all shear-lag modes | 5.170 | 0.999 |
| GBT + distortion | 5.175 | 1.000 |
| Shell | 5.177 | |

- At L/chord = 3 the shear deflection is a quarter of the total, and Euler-Bernoulli
  misses all of it. Thin-wall theory's 6 × 6 lands within 0.2%, and the shell's own
  6 × 6 is 1.6% stiff (its GA, measured on this short segment, is 8% higher: the Poisson
  effect of example 03 and the segment's ends, but it only changes a quarter of the
  answer).
- GBT with plane sections is 2.4% stiff and with the shear-lag modes within 0.1%. Distortion adds 0.1%: a tip shear through a rib hardly distorts the
  section.

**Shear lag across the upper spar cap** at the first Gauss line (z = 0.040 m, N_zz
[kN/m], compression):

| | Range across the cap |
|---|---|
| Plane sections | −219 to −194 (a straight line in x) |
| GBT + all shear-lag modes | −237 to −200 |
| Shell | −220 to −199 |

- Plane sections put the peak at the leading edge of the cap and the minimum at the
  trailing edge, following the chordwise position alone. With shear lag the stress
  peaks at both web joints, where the shear flow feeds it in, and the shape follows
  the shell. GBT overshoots the forward peak by 8% at the very first Gauss line, and
  the two agree within a few percent from the second row on.
- The correction is worth 10% of the cap stress at a clamped root. It decays within
  about a chord.

**Suction on the upper skin** (2 kPa, tip u_y, skin point at x = 0.18 m):

| Ribs | Shell: skin / webs | GBT, all modes | GBT, rigid section |
|---|---:|---:|---:|
| none | 3.824 / 2.276 | 3.823 / 2.389 | 2.789 / 2.659 |
| every 0.75 m | 2.750 / 2.483 | 2.850 / 2.599 | 2.789 / 2.659 |

(Timoshenko gives 2.660 mm.)

- Unlike the box of example 04, the blade section's beam deflection and its distortion
  are the same order: the skin moves 44% more than the beam does and the webs 14% less,
  because the suction also pulls the section open between the webs. A beam model gives
  neither number.
- 2 distortional modes already give 91% of the extra skin deflection and 4 give 92%;
  the rest is spread thinly over the remaining modes. The curved skins have no single
  soft mode like the box's racking mode.
- Ribs every 0.75 m bring the skin and the webs back to within 7% of the Timoshenko
  deflection. GBT tracks the shell within 5% with ribs and without.

**An axial load into the caps alone** (50 kN at the tip, mean N_zz in the
trailing-edge skin, each model scaled by its own far-field value):

| Distance from the load | Shell | Plane sections | + shear lag | + shear lag, extensible |
|---|---:|---:|---:|---:|
| 0.28 m | 0.39 | 1.07 | 0.05 | 0.37 |
| 0.66 m | 0.75 | 1.00 | 0.64 | 0.75 |
| 1.03 m | 0.94 | 1.00 | 0.91 | 0.94 |
| 1.41 m | 1.01 | 1.00 | 1.02 | 1.01 |
| 2.91 m | 1.13 | 1.00 | 1.08 | 1.12 |

Far-field skin stress: shell 1.86 kN/m, extensible GBT 1.86, GBT with shear lag 1.83,
plane sections 1.99 kN/m.

- The load takes about 1.4 m, well over a chord, to reach the skins. That is much
  further than the box spar's half metre in example 04, because the skins are so much
  softer than the caps: the shear lag length grows with the stiffness ratio. A cap
  termination or a root insert needs that much span before plane sections hold.
- Round the section (middle and right panels) the shell and GBT agree point for point
  once the shear-lag modes are in; plane sections put a straight line across the chord
  and miss both the plateau in the caps and the near-zero skins.
- Hoop stress matters near the load. The caps sit on the skin, offset inward, so the
  axial load in them also bends the skin across the contour where it enters; the
  inextensible run cannot stretch the walls round the section to follow, and puts almost
  nothing into the trailing-edge skin in the first row (0.05 of its far field, against
  the shell's 0.39). From a metre on the two runs agree within 3%, and the extensible run
  follows the shell within 0.02 everywhere.

## Notes

- The shell's Gauss points are assigned to the wall whose mid-point is nearest, so the
  stiff caps do not leak into the skin average: with a radius-based mask instead, the
  "skin" stress comes out nearly three times too high.
- `TimoshenkoBeam` and the GBT loads are checked against closed forms in
  `tests/test_timoshenko_beam.py`.
- The section is prismatic and the analysis linear static. The shell is the reference
  here, not an exact solution.
