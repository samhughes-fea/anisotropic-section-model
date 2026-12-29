# V16 · The trailing edge of a blade cut

At a blade's trailing edge the two skins are pressed together, with a bond behind the point where their
mid-lines meet ([R1](../r/R1_thin_wall.md) section 3.9). This page checks the thin walls there against the
solid section, with the bond the skins make and with a bond laminate of the caller's (`bond_laminate=`).

**Result.** Axial and bending stiffness, mass and the stresses in the bond are right. Torsion, flapwise shear and
the shear centre are not where the skins touch (D6 TW-011), and neither are the solid section's ply-thickness derivatives with
the geometry kernel's node rates (D6 SM-036). Both faults are open.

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
| **GJ and shear centre, pressed bond** | numerics | solid section | **3.4 % and 28 mm** | 1 % and 5 mm: **fails**, TW-011 |
| **Thickness derivatives of the solid section with the kernel's node rates** | numerics | the section built again | **39 %** (`GA_X`), 10 % (`GJ`), 7 % (chordwise `EI`) | 1 %: **fails**, SM-036 |

The adhesive bond (3 GPa) lowers the solid section's chordwise bending stiffness by 2.2 %, and a carbon one raises it by 18 %, so
what is in the bond matters for that stiffness. It does not change the torsional stiffness (less than 0.01 %).

## Other sections

Thin walls against the solid section, in percent, and in millimetres for the shear centre. 1 m chord, quasi-isotropic glass skins:

| Section | EA | EI chord | EI flap | GA flap | GJ | Shear centre |
|---|---|---|---|---|---|---|
| NACA 0024, 3 mm skin, no webs | −0.05 | −0.14 | −0.01 | −0.85 | −0.53 | −4 |
| NACA 0024, 9 mm skin, no webs | 0.00 | −0.01 | −0.04 | −2.60 | −1.49 | −12 |
| NACA 4418, 15 mm skin, no webs | +0.01 | 0.00 | −0.09 | −6.70 | −3.53 | −27 |
| NACA 0024, 9 mm skin, two webs, 8 mm carbon caps | +0.44 | +0.09 | +0.49 | −4.68 | −1.94 | −8 |
| NACA 4418, 9 mm skin, two webs, 8 mm carbon caps | +0.56 | +0.31 | +0.59 | −5.61 | −2.51 | −13 |

Shear-deformable walls (`solid.WallMesh`) of the NACA 0012 with 9 mm skins have the same fault: −3.8 % in GJ and −31 mm.
With webs the caps' joints add to the difference, so these rows are not the trailing edge's alone.

**Thin-walled thickness derivatives.** Those of the walls that are not pressed, added up, leave out the pressed ones. For the first ply of
both skins of the NACA 0012 they are 6 % below the section built again in the chordwise bending stiffness and 10 % below in GJ (R8 section 6).

## Tests

`tests/test_trailing_edge_thin_vs_solid.py` holds every row of the checks' table; the two that fail are expected failures with their
bug's number. `tests/test_thin_walled_trailing_edge_bond.py` holds the rule for the pressed skins. The table under "Other sections" was
run once, on 0.25.0 with geometry kernel 0.9.19, and is not repeated in CI; its flapwise shear, torsion and shear centre without webs are printed by the script in
[#542](https://github.com/samhughes-fea/anisotropic-section-model/issues/542).
