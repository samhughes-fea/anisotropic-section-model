# V13 · Every check against every code

What each external code has checked, and what is missing. The figures are the largest errors
measured, and the pages give the method, tolerance and test. "Same mesh" means both codes
solve the same discrete problem, so they should agree to round-off.

## Solid section

| Quantity | BECAS ([V2](V2_becas_same_mesh.md)) | ANBA4 ([V9](V9_anba4_same_mesh.md)) | OpenSG ([V10](V10_opensg.md)) | VABS ([V12](V12_vabs.md), [V3](V3_published_becas_vabs.md)) | 3D solids ([V11](V11_solid_beams_3d.md)) |
|---|---|---|---|---|---|
| 6 × 6 | same mesh, 23 cases | same mesh, 10 cases | same mesh, 14 cases | published run, published values | within 0.4 % |
| Mass matrix | driver ready, not run yet | same mesh | same mesh | ready | – |
| Stresses under each section force | general loads | general load | same mesh | published run | – |
| Failure | Tsai–Wu | – | Tsai–Wu (Hoffman), Hashin, maximum stress | – | – |
| Thermal strains and stresses | – | – | same mesh | – | – |
| Pretwist | – | – | 3D segment, 0.4 % | published strip; ready | within 0.4 % |
| Initial curvature | – | – | – | **ready, waits for a licence** | – |
| Taper | – | – | 3D segment, homogeneous strips 0.3 % | – | thin boxes, 0.4 to 3 % |

A dash means that the code does not offer the quantity for a section, or that its check would
repeat one already made.

## Thin-walled section

| Quantity | PreComp ([V8](V8_precomp_same_section.md)) | OpenSG shell walls ([V10](V10_opensg.md)) | ASM's solid section |
|---|---|---|---|
| EA, EI, GJ | four tubes | nine sections, within 0.21 % | within 1.7 % at 4 mm walls (V10) |
| GA | – | within 0.5 %, but 0.7 % on a two-cell box (TW-004) and 1.1 % on a sandwich box | within 3.7 % (V10) |
| Wall strains | – | nine sections | – |

## Differences found, and whose they are

| Difference | Finding |
|---|---|
| OpenSG's stresses under a shear force carry other section forces too (up to 110 % of the general load's on a two-material square) | OpenSG's recovery; its changelog describes it. With it taken off all three codes agree ([V10](V10_opensg.md)) |
| OpenSG gives no free shear strain under a temperature change | OpenSG's Timoshenko model; the axial, bending and twist strains agree |
| OpenSG's tapered segments leave out a thin box's loss of torsional stiffness | OpenSG's segment law; the 3D solids agree with ASM ([V11](V11_solid_beams_3d.md)) |
| ASM's thin-walled section gives an inner web 10 % too much of a shear force | **ASM, open**: [D6](../d/D6_bug_log.md) TW-004. The solid section is right |
| ASM's taper on a thin carbon box is 3 % off, and its second order far worse | ASM's expansion; documented limit (R9 section 6) |

## Still to run

- Abaqus on the 3D beams of V11 (the deck and reader are ready; CalculiX has solved them).
- BECAS's mass matrix (`benchmarks/becas_same_mesh/run.py --becas` now records it), and its 3D
  solid route (`BECAS_3d`).
- VABS on the same meshes, with initial twist and curvature, once there is a licence.
