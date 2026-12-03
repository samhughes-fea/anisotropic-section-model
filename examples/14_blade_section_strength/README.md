# 14 · Strength check of blade sections

A strength check runs in three steps: the section forces at a cut, the ply stresses those
forces put in every ply of the section, and the failure criteria on each ply. This example
runs the last two at every cut of a blade, with the forces from statics, and checks each
against a shell model of the same blade.

The section check is ASM's. Running it along a beam whose forces come from a beam solve,
with an envelope over load cases, is 1d-fem's (`ply_strength.txt`).

```bash
python examples/14_blade_section_strength/blade_section_strength.py          # about 1 min
python examples/14_blade_section_strength/blade_section_strength.py --reuse  # redraw and re-check
```

![Largest exposure at each cut for both load cases](figures/exposure_at_each_cut.png)

## The blade and the loads

The three-cell NACA 0024 blade of examples 02 and 05: 1 m chord, 3 m long, glass skins
[0/45/−45]s, carbon spar caps [0]₁₆ stacked on the skin between the webs, two glass shear
webs [45/−45]s at 18 % and 48 % chord. The geometry kernel builds it (`BladeGeometry`, layout
`2D-F-LC-0R`). It is clamped at the root and loaded through a tip rib at the shear centre in two cases:

| Case | F_X (flapwise) | F_Y (edgewise) | M_Z (torque) |
|---|---:|---:|---:|
| flapwise | 30 kN | 3 kN | −4 kN m |
| edgewise | −6 kN | −40 kN | 3 kN m |

The loads are in the geometry kernel's blade frame B: X points to the suction side, Y to
the trailing edge and Z to the tip, right-handed. The ply
strengths are laminate-constitutive-model's library values for T300/5208 and E-glass/epoxy.

## The check

```python
from anisotropic_section_model import SectionStrength, ThinWalledSection

section = ThinWalledSection.from_blade_mesh(blade, z=1.5)
check = SectionStrength.from_thin_walled(section)          # strengths from the plies' materials
result = check.evaluate(cut_forces(z, tip, section.shear_centre))   # [F_X, F_Y, N, M_X, M_Y, M_Z]
critical = result.critical()      # wall, ply, position, criterion, mode, exposure
```

1. **Section forces.** A cantilever is statically determinate, so `[F_X, F_Y, N, M_X, M_Y, M_Z]`
   at every cut follow from the tip load by statics (`cut_forces` in the script). They would
   for a tapered blade too.
2. **Ply stresses.** `SectionStrength.from_thin_walled` takes the coupled Saint-Venant wall
   strains of the section (the same solution that gives its 6 × 6 stiffness), sets the
   released wall resultants to zero, and recovers the stress in every ply through each wall
   laminate, with the interlaminar stresses from 3D equilibrium. Here that is three points
   along each of the 100 walls and three heights in each ply: 8 568 points.
3. **Failure exposures.** Maximum stress, Tsai-Wu, Hashin and Puck (`ply_failure`) at every
   point. An exposure is the factor by which a proportional load is past (above 1) or short of
   (below 1) the failure surface, so the reserve factor is 1 / exposure.

Stresses are linear in the section forces. Each section is solved once for six unit forces,
and any number of cuts and load cases after that cost a matrix product and the criteria.
The section check knows nothing about the span, so any source of section forces works: a
beam solve in 1d-fem, or an aeroelastic run's section loads.

## Against the shell

The shell model is the geometry kernel's curved shell mesh of the blade
(`quadratic_shell_mesh`: 8-node quads with their mid-side nodes on the surface, 6 cm round
the section, 16 along the span), read by shell-fem (`BladeBuilder.from_shell_mesh`) as FSDT
elements on the skin mid-surface. Where a spar cap lies on the skin, the element carries cap
and skin stacked, offset inward by half the cap thickness, as the kernel gives it. The tip
closure is left out (`exclude=("tip_closure",)`) and the same tip rib added. Its ply stresses
come from shell-fem's exact recovery at the centre of every element, at the middle of every
ply. An element's centre lies on a section point of `ThinWalledSection.from_blade_mesh` (to
0.02 mm: the curved mid-side nodes follow the surface), so the two are compared at the same
points: 476 per element row.

![Ply stresses of the section check against the shell at mid-span](figures/ply_stresses_vs_shell.png)

At mid-span every in-plane ply stress (σ₁₁, σ₂₂, τ₁₂) in the caps, skins and webs agrees with
the shell within 5 % RMS of its largest value (0.5 % for σ₁₁ in the caps).

The left plot at the top compares the largest exposure in each element row. Away from the
clamp and the tip rib (the unshaded band) the section check is within 2.1 % of the shell for
every criterion, and both pick the same critical part and criterion at every row: the aft web
under the flapwise load, the trailing-edge skin under the edgewise load. Both name the root
as the critical cut. Under the edgewise load the two middle −45° plies of the skin (one
double ply) trade places as the critical ply from row to row, at nearly equal exposures, so
the ply check counts them as one.

At the root the shell sees more than Saint-Venant: the clamp stops the section warping and
contracting. The flapwise case's root row is 3 % above the section check. The edgewise case's
is 55 % above it, at the sharp trailing edge, where the clamp holds the thin skins against
the in-plane bending they would otherwise take. A check at a root or any other restraint
needs a model of that restraint: GBT (examples 04 and 05) or a local shell or solid model.

![Exposure over the root section with its critical point](figures/root_section_exposure.png)

## Thin-walled against solid

`SectionStrength.from_solid` does the same on a section meshed in 2D
(`SolidSectionAnalysis`), with the 3D stresses at every quadrature point in ply axes. At
mid-span, more than 5 cm from the wall junctions, its critical exposure is within 4 % of the
thin-walled one in both cases (1 % edgewise), by the same criterion. The solid strips follow
each wall's laminate, cap stacks offset inward included. Where a web meets a cap its strip
overlaps the 11 mm stack, which the mid-line model does not see: the solid section is a
little stiffer in flapwise bending, and its critical exposure 3 % higher at the junctions.

## Checks

49 checks: the saved forces against statics; σ₁₁, σ₂₂ and τ₁₂ in each part against the
shell (RMS within 5 % of the part's largest value); every criterion's largest exposure at
the valid cuts within 5 % of the shell; the same critical part and criterion at every valid
row and the same ply (or double ply) at three quarters of them or more; the root as the
critical cut; and the solid section within 5 % of the thin-walled one away from the
junctions.
