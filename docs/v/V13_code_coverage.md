# V13 · Every check against every code

What each external code has checked, and what is missing. The figures are the largest errors
measured, and the pages give the method, tolerance and test. "Same mesh" means both codes
solve the same discrete problem, so they should agree to round-off.

## Solid section

| Quantity | BECAS ([V2](V2_becas_same_mesh.md)) | ANBA4 ([V9](V9_anba4_same_mesh.md)) | OpenSG ([V10](V10_opensg.md)) | VABS ([V12](V12_vabs.md), [V3](V3_published_becas_vabs.md)) | 3D solids ([V11](V11_solid_beams_3d.md)) |
|---|---|---|---|---|---|
| 6 × 6 | same mesh, 23 cases | same mesh, 10 cases | same mesh, 14 cases | published run, published values | within 0.4 % |
| Mass matrix | same mesh, 23 cases | same mesh | same mesh | ready | – |
| Stresses under each section force | general loads | general load | same mesh | published run | – |
| Failure | Tsai–Wu | – | Tsai–Wu (Hoffman), Hashin, maximum stress | – | – |
| Thermal strains and stresses | – | – | same mesh | – | – |
| Pretwist | – | – | 3D segment, 0.4 % | published strip; ready | within 0.4 % |
| Initial curvature | – | – | – | **ready, waits for a licence** | – |
| Layup derivatives (angle, tilt, thickness) | – | finite differences, 11 parameters ([V17](V17_anba4_derivatives.md)) | – | – | – |
| Damping matrix | – | from its elastic solution, 3 sections ([V18](V18_anba4_damping.md)) | – | waits for a licence | – |
| Taper | – | – | 3D segment, homogeneous strips 0.3 % | – | thin boxes, 0.4 to 3 % |
| Waves and cut-on frequencies | – | – | – | – | same mesh, 2 sections ([V19](V19_calculix_section_waves.md)) |
| Geometric stiffness of a steady stress | – | – | – | trapeze term, waits for a licence | same mesh, waves of 2 sections (V19) |
| Spin: softening, centrifugal stress, Coriolis | – | – | – | – | same mesh, a cross-ply tube about its own axis (V19) |

A dash means that the code does not offer the quantity for a section, or that its check would
repeat one already made.

## Thin-walled section

| Quantity | PreComp ([V8](V8_precomp_same_section.md)) | OpenSG shell walls ([V10](V10_opensg.md)) | ASM's solid section |
|---|---|---|---|
| EA, EI, GJ | four tubes | nine sections, within 0.04 %, but GJ 4.6 % on a sandwich box | within 1.9 %, but GJ 3.2 % on a sandwich box, at 4 mm walls (V10) |
| GA | – | within 0.08 %, but 2.2 % on a sandwich box (its core's shear) | within 3.1 % (V10) |
| Wall strains | – | nine sections | – |

## Differences found, and whose they are

| Difference | Finding |
|---|---|
| OpenSG's stresses under a shear force carry other section forces too (up to 110 % of the general load's on a two-material square) | OpenSG's recovery; its changelog describes it. With it taken off all three codes agree ([V10](V10_opensg.md)) |
| OpenSG gives no free shear strain under a temperature change | OpenSG's Timoshenko model; the axial, bending and twist strains agree |
| OpenSG's tapered segments leave out a thin box's loss of torsional stiffness | OpenSG's segment law; the 3D solids agree with ASM ([V11](V11_solid_beams_3d.md)) |
| BECAS's mass matrix differs by up to 1.8e-4, and its stresses by up to 4e-4, on curved 8-node elements | BECAS places points slightly off there; moving ASM's points the same way closes the gap ([V2](V2_becas_same_mesh.md)) |
| ASM's thin-walled section, kept rigid in its own plane, gives an inner web 10 % too much of a shear force | The assumption, not an error in the code: ASM gave the textbook shear flows. The standard section now moves in its plane and the gap closes; the rigid one is an option ([V1](V1_closed_forms.md)) |
| ASM's taper on a thin carbon box is 3 % off, and its second order far worse | ASM's expansion; documented limit (R9 section 6) |

## Not used

- BECAS's 3D solid slice (`BECAS_3d`). It assumes identical end faces, so it has no taper or
  twist and repeats BECAS's 2D answer (tried on two squares, equal to 1e-11). Its shipped functions
  also do not run with the SHEFE v0.2 they call
  ([README](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/becas_same_mesh/README.md)).

## Still to run

- Abaqus on the 3D beams of V11 (the deck and reader are ready; CalculiX has solved them).
- Section dynamics that no separate code has checked: the Coriolis term with off-axis plies or a spin axis
  across the beam, a steady shear force, curved, twisted and tapered sections, and shear-deformable walls
  ([V19](V19_calculix_section_waves.md) says why).
- VABS on the same meshes, with initial twist and curvature, once there is a licence.
