# 15 · Layup derivatives of the strength results

How much does the most exposed ply of a section gain or lose when one ply gets thicker or
turns? `SectionStrength.derivative` gives that exactly, for one ply angle or thickness, with
the section forces held fixed. This example computes it for every failure criterion on a
thin-walled and a 2D-meshed box spar, and checks each value against two sections rebuilt
with the ply changed.

The section derivative is ASM's. How the section forces themselves change with the layup
along a beam, and aggregating exposures over points, stations and load cases, are 1d-fem's
(`layup_sensitivity.txt`).

```bash
python examples/15_strength_layup_derivatives/strength_layup_derivatives.py          # about 20 s
python examples/15_strength_layup_derivatives/strength_layup_derivatives.py --reuse  # redraw and re-check
```

![Critical-point exposure derivatives, exact and by finite differences](figures/strength_layup_derivatives.png)

## The section and the load

A carbon/epoxy box, 0.4 m edgewise by 0.2 m flapwise on the mid-line, with different
flanges so that no two points tie by symmetry:

| Wall | Layup (bottom face first) |
|---|---|
| top flange (suction side, X > 0) | [0 / 30 / −30], 1.5 + 0.5 + 0.5 mm |
| bottom flange (pressure side, X < 0) | [45 / −45 / 0 / −45 / 45], 0.5 mm plies and a 2 mm 0° ply |
| webs | [45 / −45 / −45 / 45], 1 mm plies |

It carries all six section forces at once, in the geometry kernel's blade frame B:
`[F_X, F_Y, N, M_X, M_Y, M_Z] = [20, 10, 200, 40, 20, 15]` kN and kN m. The 2D-meshed
section is the same box meshed through each wall with one element row per ply
(`SectionMesh.from_thin_walled`).

## The derivative

```python
from anisotropic_section_model.ply_failure import GRADIENT_CRITERIA
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

check = SectionStrength.from_thin_walled(analysis, strength)        # or from_solid(...)
p = LayupParameter(3, 0, "thickness")                                # laminate 3, ply 0
d = check.derivative(p, forces, criteria=GRADIENT_CRITERIA)
crit = d.critical("puck")   # exposure, d_exposure (per metre or per degree), near_tie, gaps
```

`d exposure / d p = (d exposure / d stress) · (d stress / d p)` at every sampling point.
The stress gradient is laminate-constitutive-model's (maximum stress, Tsai-Wu, Hashin and
Puck since its 0.5.0). The stress derivative is ASM's: the derivative of the section
solution and of the ply stress recovery, interlaminar stresses included, with the forces
held fixed. Maximum stress and Tsai-Wu are the default criteria; Hashin and Puck are asked
for by name, since Puck's search for the fracture plane costs more.

`critical()` takes the most exposed point. Its derivative is one-sided when that point is
about to change: another point within `tol` (relative) of it, another criterion, or a
switch of the criterion's own mode (a max-stress component, a Hashin mode or stress sign,
a Puck mode or fracture plane). It flags that as `near_tie` and gives the three gaps. At the
point itself the derivative stays exact unless the mode switches there.

## Results

The four parameters are the thickness of each flange's 0° ply, the angle of the top
flange's 30° ply and the angle of a web +45° ply. Each derivative at its criterion's most
exposed point agrees with the central difference of rebuilt sections, at that same point,
to 4e-8 on the thin-walled section and 2e-5 on the meshed one, whose sparse solves need a
larger step (a ply angle that hardly moves the exposure is checked against 1 % of the exposure
per degree, as its difference is round-off).

- A thicker 0° ply in either flange lowers every criterion's critical exposure, in both
  section models.
- Turning the top flange's 30° ply further off axis raises the thin-walled section's Tsai-Wu
  exposure, whose critical ply is that 30° ply.
- The two models do not agree on where the criteria peak. The meshed box has butted corners,
  the webs standing on the flanges, and every criterion peaks at the edge of a joint, where the
  stress has a concentration that the thin walls do not see and that grows as the mesh is
  refined. Read those exposures as a place to look at in detail, not as a strength; the
  derivatives at the points are exact either way.

## Checks

34 checks: the 32 derivatives against finite differences (a point whose criterion is at a
mode switch is only checked for its `near_tie` flag; none is here) and, for each model, that
a thicker top-flange 0° ply lowers every critical exposure that lies in that flange.
