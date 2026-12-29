# V16 · The trailing edge of a blade cut

At a blade's trailing edge the two skins are pressed together, with a bond behind the point where their
mid-lines meet ([R1](../r/R1_thin_wall.md) section 3.9). This page checks the thin walls there against the
solid section, with the bond the skins make and with a bond laminate of the caller's (`bond_laminate=`).

**Result.** Axial and bending stiffness, mass, torsion, shear, the shear centre and the stresses in the bond are right, on thin walls
and on shear-deformable ones (`solid.WallMesh`). The solid section's ply-thickness derivatives with the geometry kernel's node rates
are not (D6 SM-036, open).

## Method

A made-up section: a NACA 0012 of 1 m chord with 9 mm glass skins [0/45/−45]s and nothing else. The trailing edge is
its only joint, and the bond is long: 25 mm, 9 mm high where it starts. The reference is the solid section (R3) on the geometry
kernel's mesh of the same cut, with 20 mm elements; halving them on a NACA 0024 moved the comparison by 0.05 % in GJ. Both
are models of this package, so this checks the numerics. It is no code-to-code check and no validation. The equations are checked separately.

The mesh is checked first. Its area is that of the points within a skin's thickness of the outline, counted on a grid from the closed
form of the NACA 0012, within 0.1 %. An own bond goes into the solid section by giving the bond's elements that material.

## Checks

| Check | Kind | Reference | Measured | Tolerance and why |
|---|---|---|---|---|
| Area and mass of the solid mesh | numerics | points counted from the closed-form outline | within 0.1 % | 0.1 %, the grid's own error |
| The two skins given as an own bond | equations | the default bond | round-off | 1e-12, the same walls |
| `EA` and mass of an own bond | equations | $\Delta E\,\sum hL$ and $\Delta\rho\,\sum hL$ | round-off | 1e-6 and 1e-9 |
| `EA`, `EI`, mass, pressed bond | numerics | solid section | 0.08 % | 0.2 %, straight walls between points |
| Tension centre, pressed bond | numerics | solid section | 0.3 mm | 0.5 mm |
| Change of `EA`, chordwise `EI`, tension centre and mass with an adhesive or a carbon bond | numerics | the same change of the solid section | 4 % | 6 %, the bond's walls stop where the section is two plies thin |
| Sign of an own bond's angle | numerics | shear–extension coupling of the solid section | sign right, size 12 % off | 20 %, a small coupling that feels how the skins hold the bond |
| Axial stress half-way along an adhesive bond, under N and chordwise bending | numerics | solid section | 0.7 % | 2 % |
| Thickness derivatives of the solid section with the node rates of a mesh built again | numerics | the section built again | 0.4 % | 1 %, the difference's step |
| `GJ`, flapwise shear stiffness and shear centre, pressed, pinched and with a blunt base 12 mm high | numerics | solid section | 0.13 %, 0.26 % and 1.2 mm | 1 % and 5 mm (0.5 % of the chord), a thin wall's own accuracy where it is two skins thick |
| The same on shear-deformable walls | numerics | solid section | 0.14 %, 0.39 % and 1.4 mm | as above, without the shear stiffness |
| Shear strain of a line between shear-deformable walls, on curved, twisted and tapered beams | equations | a linear displacement field | round-off | 1e-10 |
| Stiffness across touching skins, (R1.19) | equations | the strip of (R1.18), solved by finite differences | 0.02 % | 0.5 %, two grids extrapolated |
| Length over which skins touch, sharp and blunt edges | equations | the geometry of two straight skins | round-off | 1e-6 |
| A leaning base numbered either way round, and mirrored | equations | itself | round-off | 1e-9 in `GJ` |
| Torsion of a wedge whose skins touch | equations | Bredt's cell closed where the flow has crossed, and the skins as one plate behind it | 0.2 % | 0.5 %, the walls' own twisting where the cell ends |
| **Thickness derivatives of the solid section with the kernel's node rates** | numerics | the section built again | **39 %** (`GA_X`), 10 % (`GJ`), 7 % (chordwise `EI`) | 1 %: **fails**, SM-036 |

The adhesive bond (3 GPa) lowers the solid section's chordwise bending stiffness by 2.2 %, and a carbon one raises it by 18 %, so
what is in the bond matters for that stiffness. It does not change the torsional stiffness (less than 0.01 %).

## Other sections

Thin walls against the solid section, in percent, and in millimetres for the shear centre. 1 m chord, quasi-isotropic glass skins.
"Before" is without the lines across the touching skins (R1 section 3.10), which is 0.25.0. `EA` and `EI` are the same with and without them:

| Section | EA | EI flap | GA flap before | after | GJ before | after | Shear centre before | after |
|---|---|---|---|---|---|---|---|---|
| NACA 0012, 9 mm skin | −0.02 | −0.05 | −6.23 | +0.26 | −3.40 | +0.13 | −27.9 | −1.2 |
| NACA 0012, 9 mm skin, pinched | +0.05 | −0.05 | −4.29 | +0.26 | −2.34 | +0.13 | −19.7 | −1.2 |
| NACA 0012, 3 mm skin | −0.10 | −0.02 | −1.72 | +0.29 | −1.11 | +0.09 | −10.3 | −1.5 |
| NACA 0024, 9 mm skin | 0.00 | −0.04 | −2.60 | −0.06 | −1.49 | −0.01 | −11.7 | −0.5 |
| NACA 0024, 3 mm skin | −0.05 | −0.01 | −0.85 | −0.03 | −0.53 | −0.04 | −4.3 | −0.6 |
| NACA 4418, 15 mm skin | +0.01 | −0.08 | −6.70 | −0.08 | −3.53 | +0.06 | −27.1 | −0.4 |
| NACA 0024, 9 mm skin, two webs, 8 mm carbon caps | +0.44 | +0.49 | −4.68 | −3.97 | −1.94 | −0.67 | −7.8 | −3.0 |
| NACA 0018, 6 mm skin, two webs, 8 mm carbon caps, pinched | +0.48 | +0.48 | −6.08 | −5.79 | −1.88 | −1.18 | −5.9 | −3.8 |
| NACA 4418, 9 mm skin, two webs, 8 mm carbon caps | +0.56 | +0.69 | −5.61 | −4.68 | −2.51 | −0.76 | −13.0 | −6.7 |

The same with a blunt base, on the NACA thickness forms opened up by a wedge. The solid meshes are from the geometry kernel's main after
0.9.19, whose mesher holds the regions' areas there (within 6 mm² of 6000 or more):

| Section | EA | EI flap | GA flap before | after | GJ before | after | Shear centre before | after |
|---|---|---|---|---|---|---|---|---|
| 12 % thick, 9 mm skin, 10 mm base | −0.16 | −0.05 | −4.20 | +0.20 | −2.20 | +0.11 | −19.7 | −1.4 |
| the same, pinched | +0.35 | −0.04 | −3.10 | +0.21 | −1.63 | +0.11 | −15.1 | −1.4 |
| 12 % thick, 9 mm skin, 10 mm base, one corner 4 mm ahead of the other | −0.16 | −0.05 | −3.76 | +0.18 | −1.95 | +0.10 | −17.7 | −1.5 |
| 12 % thick, 9 mm skin, 14 mm base | −0.07 | −0.05 | −1.23 | +0.26 | −0.61 | +0.15 | −7.2 | −1.1 |
| 12 % thick, 9 mm skin, 17 mm base: the skins do not touch | +0.02 | −0.05 | −0.16 | −0.16 | −0.08 | −0.08 | −2.9 | −2.9 |
| 12 % thick, 3 mm skin, 5 mm base | 0.00 | −0.02 | +0.04 | +0.30 | −0.05 | +0.09 | −2.6 | −1.5 |
| 24 % thick, 9 mm skin, 10 mm base | −0.14 | −0.03 | −1.42 | −0.06 | −0.78 | −0.01 | −6.5 | −0.5 |
| 24 % thick, 9 mm skin, two webs, 8 mm carbon caps, 10 mm base | +0.39 | +0.49 | −4.27 | −3.90 | −1.32 | −0.64 | −5.4 | −2.9 |
| 18 % thick, 6 mm skin, two webs, 8 mm carbon caps, 8 mm base, pinched | +0.48 | +0.48 | −5.81 | −5.69 | −1.41 | −1.12 | −4.5 | −3.6 |

What is left with webs is where they meet the thick caps, not the trailing edge. `junctions="faces"` changes every "before" and
"after" by about the same (0.15 % in GJ with webs, 0.02 % without).

Shear-deformable walls (`solid.WallMesh`) of the same sections:

| Section | GA flap before | after | GJ before | after | Shear centre before | after |
|---|---|---|---|---|---|---|
| NACA 0012, 9 mm skin | −6.79 | +0.39 | −3.82 | +0.14 | −31.2 | −1.4 |
| NACA 0012, 9 mm skin, pinched | −4.16 | +0.40 | −2.34 | +0.13 | −19.9 | −1.4 |
| NACA 0024, 9 mm skin, two webs, 8 mm carbon caps | −5.61 | −4.71 | −2.64 | −1.02 | −8.9 | −2.7 |
| 12 % thick, 9 mm skin, 10 mm base | −5.21 | +0.32 | −2.94 | +0.11 | −25.3 | −1.7 |
| 24 % thick, 9 mm skin, 10 mm base | −2.02 | −0.04 | −1.20 | −0.04 | −9.6 | −0.7 |

On the first one, on a beam pretwisted by 0.2 rad/m, the change of the 6 × 6 with the pretwist is within 0.14 % of its diagonal for
shear and torsion (2.6 % before).

**Thin-walled thickness derivatives.** Those of the walls that are not pressed, added up, leave out the pressed ones. For the first ply of
both skins of the NACA 0012 they are 6 % below the section built again in the chordwise bending stiffness and 10 % below in GJ (R8 section 6).

## Tests

`tests/test_trailing_edge_thin_vs_solid.py` holds every row of the checks' table but those of the lines across, which are in
`tests/test_skin_contact.py`; the one that fails is an expected failure with its
bug's number. `tests/test_thin_walled_trailing_edge_bond.py` holds the rule for the pressed skins. The tables under "Other sections" were
run once, on main after 0.25.0 with geometry kernel 0.9.19, and are not repeated in CI.
