# 12 · Centres and axes of a section

A beam model puts a section on one reference point, but four points of a section matter,
and on a composite section none of them coincide. Every coupling term of a 6 × 6 or mass
matrix taken about another point is an offset of one of them. Each section code also
reports its matrices about a different point. This example defines the four, computes them
on a box and on a blade section, checks them against closed forms and the solid section,
and shows what moves them. A last part separates the two torsion constants that are most
often confused, J_t and I_p, and the principal axes of mass and of bending.

![The four centres of a box with three top flanges](figures/box_centres.png)

![The four centres of the three-cell blade section with carbon caps](figures/blade_centres.png)

![Chordwise position of each centre as the rear web moves aft, with glass and carbon caps](figures/centres_against_web.png)

![J_t against I_p on six sections, and the mass and bending principal axes of a box with no symmetry](figures/axes_and_inertia.png)

## The definitions

| Centre | Where | Weighted by | In the package |
|---|---|---|---|
| Geometric centroid | centroid of the wall area | t | computed here from the walls |
| Tension (elastic) centre | an axial force there stretches the section without bending it | E t (axial stiffness) | `centroid`, `tension_centre` |
| Shear centre | a transverse force there bends the section without twisting it | G t (shear stiffness), through the shear flow | `shear_centre` |
| Mass centre | the inertia force of a translation acts there | ρ t | `mass_matrix` (m X_c, m Y_c) |

The tension and shear centres are read from the 6 × 6 compliance: the tension centre is
where an axial force gives no curvature, and the shear centre where a shear force gives no
twist rate. For an anisotropic section they come from the full compliance, couplings
included, and the shear centre is not where the bending-twist coupling vanishes.

The **elastic axis** is the line of shear centres along the span. A force on it bends
the blade without twisting it, so it is a property of the blade, and only of a prismatic
or slowly varying one. The pitch axis and the reference axis are chosen, not computed,
and are not any of these.

### J_t and I_p

| Constant | Definition | Units | Reference point | What it gives | In the package |
|---|---|---|---|---|---|
| Torsion constant J_t | Saint-Venant: the torque per unit G and twist rate, from the warping solution | m⁴ | none: the same about any point, with the twist taken about the shear centre | torsional stiffness G J_t [N m²] | `stiffness[5, 5]` (= G J_t), `ThinWalledSection.GJ`, `from_isotropic(J_t=)` |
| Polar second moment I_p | ∫ (X² + Y²) dA | m⁴ | the mass centre (the centroid of an isotropic section) | twist rotary inertia ρ I_p [kg m] and the Wagner term I_p / A | `mass["I_p"]` and `mass_matrix()[5, 5]` (ρ I_p, about the reference), `from_isotropic(I_p=)` |

They are equal only for a circular section, solid or hollow. Anywhere else the warping
relieves the shear and J_t < I_p. `ThinWalledSection.Ip` is neither: it is Benscoter's
polar shear stiffness Σ G t b r_n² [N m²], used in restrained torsion (R4).

## The models

| Item | Value |
|---|---|
| Box | 0.4 × 0.2 m on the mid-line, 2 mm aluminium 6061-T6 webs and bottom flange. Three top flanges: 4 mm aluminium; T300/5208 [0]₈; T300/5208 [45/−45/−45/45]₂ (0.5 mm plies, 4 mm). Thin walls with 8 segments per web and 16 per flange; a Q8 solid mesh with walls centred on the mid-lines and a row per top-flange ply |
| J_t and I_p | aluminium 6061-T6: a thick tube 0.05 to 0.15 m (solid, 96 × 4 Q8); a thin tube and a slit tube, R = 0.1 m, t = 2 mm (256 thin walls); a square 0.1 m and a 0.2 × 0.05 m rectangle (solid, 32 Q8 along each side); the box above in 2 mm aluminium all round |
| Box with no symmetry | the box above with 2 mm aluminium bottom flange and −Y web, a 6 mm aluminium +Y web and a T300/5208 [0]₈ top flange |
| Blade section | example 02's: NACA 0024, 1 m chord, pitch axis at 0.3 chord, front web at 0.18 chord, built by the geometry kernel and cut at mid-span. Glass skins and webs. Caps of [0]₁₆ in E-glass or T300/5208 between the webs. Rear web from 0.36 to 0.66 chord |

```bash
python examples/12_section_centres/section_centres.py           # about 20 s
python examples/12_section_centres/section_centres.py --reuse   # figures and checks from data/results.json
```

## Results

**Box.** The geometric centroid of all three boxes is the same, 25 mm above the mid-depth,
because the top flange is 4 mm thick in each.

| Top flange | E t, G t of the top flange [MN/m] | Tension centre X [mm] | Shear centre X [mm] | Mass centre X [mm] |
|---|---|---:|---:|---:|
| Al 4 mm | 276, 104 | +25.0 | +36.7 (solid +36.8) | +25.0 |
| carbon [0]₈ | 724, 29 | +58.6 | −64.2 (solid −64.6) | +5.8 |
| carbon [±45]₂ₛ | 100, 186 | −10.0 | +64.1 (solid +63.5) | +5.8 |

The other walls have E t = 138 and G t = 52 MN/m.

- The tension centre follows the axial stiffness E t, and the mass centre follows ρ t. Both
  match the weighted wall centroid, the mass centre exactly and the tension centre within 3e-7 of
  the depth: walls that contract differently bend each other a little.
- The shear centre follows the shear stiffness G t. The unidirectional carbon flange is
  five times stiffer axially than the aluminium bottom flange, but half as stiff in shear.
  It pulls the tension centre 59 mm above the mid-depth and pushes the shear centre 64 mm
  below it: 123 mm apart, 60 % of the depth. The ±45 flange does the opposite.
- So on a composite section the tension and shear centres can sit on opposite sides of the
  geometric centroid. A beam model that puts both on one reference point without the offsets
  misses a coupling of axial force with bending and of shear with torsion.
- The thin-walled and solid sections agree within 0.3 % of the depth on every centre. Every
  centre also moves rigidly with the section when it is translated, which checks that each
  is a property of the section and not of the axes.

**Blade section.** The section is symmetric about its chord, so every centre is on the chord
(X = 0). Along the chord:

| Rear web [chord] | 0.36 | 0.48 | 0.60 | 0.66 |
|---|---:|---:|---:|---:|
| Geometric centroid | 0.400 | 0.407 | 0.428 | 0.442 |
| Tension centre, glass caps | 0.378 | 0.389 | 0.418 | 0.436 |
| Tension centre, carbon caps | 0.311 | 0.348 | 0.397 | 0.424 |
| Shear centre, glass caps | 0.266 | 0.308 | 0.347 | 0.363 |
| Shear centre, carbon caps | 0.257 | 0.303 | 0.349 | 0.370 |
| Mass centre, carbon caps | 0.404 | 0.411 | 0.430 | 0.444 |

- The shear centre sits in the spar box. It moves aft by about 0.1 chord as the rear web
  moves aft by 0.3 chord, whatever the caps are made of. The webs carry most of a flapwise
  shear force, so they decide where the shear centre is.
- The tension centre is pulled forward towards the spar caps, by 0.02 chord with glass caps
  and up to 0.09 chord with carbon caps. It moves aft with the rear web because the caps
  span the webs.
- The mass centre stays within 0.005 chord of the geometric centroid. Glass and carbon have
  similar densities, so the materials move the stiffness centres much more than the mass
  centre.
- With carbon caps and the rear web at 0.48 chord, the tension centre is 0.06 chord ahead of
  the mass centre and the shear centre 0.11 chord ahead of it. That offset between the mass
  and shear centres couples flap and twist in the blade's dynamics and drives flutter.

**J_t and I_p.** Both tubes have J_t = I_p, to 2 × 10⁻⁴ for the thin one (its polygon).
The square's J_t is 0.843 I_p, the box's 0.593 I_p, the 4:1 rectangle's 0.198 I_p, and the
slit tube's 1.3 × 10⁻⁴ I_p: slitting the tube leaves I_p and the rotary inertia as they were
and takes 7,500 times off J_t. A beam code that takes ρ J_t as the rotary inertia, or
G I_p as the torsional stiffness, is wrong by these factors.
`SectionAnalysis.from_isotropic` keeps them apart: its `stiffness[5, 5]` is G J_t and its
`mass_matrix()[5, 5]` is ρ I_p, to round-off.

**Principal axes.** On the box with no symmetry the major principal axis of the mass
moments is 89.3° from X and that of the bending stiffness 84.8°, 4.5° apart, through
different centres. The carbon flange is about 4 times stiffer than the aluminium for
its density, so it pulls the bending axes more than the mass axes. Both match their
closed forms from walls weighted by ρ t and by E t.

## Checks

84 checks.
- **Box, for each top flange:**
  - the X of the tension, mass and geometric centres against their weighted-centroid closed forms (to 10⁻⁹ of the depth);
  - every centre on the axis of symmetry;
  - the tension, shear and mass centres against the solid section (within 1 % of the depth);
  - the tension centre on the side of the flange with more E t, and the shear centre on the side with more G t;
  - every centre moving rigidly with the section.
- **Blade:**
  - three cells at every web position;
  - the shear centre moving aft with the rear web, with both cap materials;
  - every centre inside the chord;
  - carbon caps pulling the tension centre further from the geometric centroid than glass caps.
- **J_t and I_p, on six sections:**
  - J_t against Saint-Venant's series, Bredt-Batho and the thin rings, and I_p against the polar second moment (within 10⁻⁴ for the solid sections and 3 × 10⁻⁴ for the thin-walled ones);
  - `mass_matrix()[5, 5]` equal to ρ I_p;
  - J_t = I_p on both tubes, and J_t below I_p by the margins above on the others;
  - `from_isotropic` giving G J_t and ρ I_p back.
- **Box with no symmetry:** the mass and bending principal angles and centres against the weighted walls, `SectionAnalysis.principal_angle` against `principal_axes_from_mass`, and the two axes more than 1° apart.

## References

Megson, T. H. G., *Aircraft structures for engineering students*, shear centre of closed
sections; Hodges, D. H. (2006), *Nonlinear composite beam theory*, the reference line and
the offsets of the 6 × 6; Bisplinghoff, Ashley and Halfman (1955), *Aeroelasticity*, the
elastic axis and the inertia-axis offset in flutter.
