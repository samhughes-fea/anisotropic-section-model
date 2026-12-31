# 64 · Corner boxes

Two boxes of 0.4 m x 0.2 m with 4 mm carbon walls and 1 bar inside: one with sharp corners,
one with corners of 30 mm radius. The pressure bends the flat walls. In a laminate with
off-axis plies that bending also twists the walls, and how much of it turns the section depends
on the corners: a laminate that turns a corner changes the corner's angle when it strains,
because it strains along the wall and through it by different amounts. The example compares
shear-deformable walls whose corners are rigid points with the same walls whose corners change
their angle (`WallMesh.from_thin_walled(corners="straining")`,
[R2](../../docs/r/R2_coupled_thin_walled.md) section 3.13), against the 2D solid section.

![Twist of both boxes over the solid section's, with rigid and with straining corners](figures/corner_boxes.png)

## What it checks

| Check | Result |
|---|---|
| Twist rate, straining corners, sharp box, five layups | within 2.5 % of the solid section, 3.1 % with [30/−10] |
| Twist rate, straining corners, box with curved corners | within 1.5 %, 4 % with [30/−10] |
| Strain along the beam, both boxes | within 5e-6 of the solid section |
| Twist with rigid sharp corners, the three symmetric angle-ply layups | 2 to 7 % of the solid section's |
| Torsional stiffness | within 1 %: the corners matter for bending of the walls, not for torque |

## How to read the results

- **A rigid corner loses the twist, and thinner walls don't bring it back.** Both sections' twists
  grow alike as the walls get thinner, so the gap is a missing term, not a thickness effect.
- **Curved corners follow from laminate theory alone.** The plies' thickening stretches a
  curved wall round the contour (R2 section 3.14). A sharp corner has its own stress field, a thickness or two wide; its law comes
  from a small 2D solve of the corner, about half a second for each different corner.
- **Unsymmetric laminates need it most.** On the curved box the [30/−10] walls with rigid
  corners twist three times too far.
- **The solid mesh must resolve the corner.** Its elements are about a third of the thickness
  there. With elements three times the thickness its own twist is 20 to 80 % off.
