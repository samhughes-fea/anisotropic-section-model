# V12 · VABS

Checks [R3](../r/R3_solid_section.md) and [R7](../r/R7_stress_recovery_failure.md) against VABS
{cite:p}`yu2002`. This is check C2 of the parity plan. VABS is licensed and the project has no
licence yet, so the page has two parts: a VABS run that others have published in full, and the
adapter and cases that are ready to run.

## Published VABS 4.1 run

OpenSG's tests publish a VABS 4.1 run of an isotropic 1 × 2 rectangle meshed with two cells: the
6 × 6 to 11 digits and the stresses at every Gauss point under six unit loads
(`benchmarks/vabs_same_mesh/vabs_public_reference.json`, with its source). VABS solved 9-node
quadrilaterals; ASM solves the same two cells with its 8-node ones.

```{include} measured/V12.md
```

On this section the two elements give the same answer for every load but one: the shear force
along the long side, where the 9-node element carries a term the 8-node one does not (3e-5 on
GA and 0.5 % on the largest stress of a two-element mesh). Everything else agrees to about
1e-11, the number of digits VABS prints. The run also fixes the adapter's orders and signs of
forces and stresses. Its sections are isotropic, so it does not check the ply angles, which
follow VABS's documentation.

More published VABS results are in [V3](V3_published_becas_vabs.md).

## Ready for a licence

`anisotropic_section_model.external.vabs` ([API](../api/external.md)) writes VABS input from any
section mesh, runs VABS (`VABS_PATH`) and reads its stiffness, mass and Gauss-point stresses.
`python benchmarks/vabs_same_mesh/run.py --vabs` then runs:

- ANBA4's ten `T6` meshes ([V9](V9_anba4_same_mesh.md)): the 6 × 6, the mass matrix and the stresses
  under each section force;
- the CUS box and the MH-104-style blade section with an initial twist, and the box with initial
  curvatures. No other code used here solves a curved or twisted section, so this is the check
  that [R12](../r/R12_initial_curvature.md) waits for.

VABS's input, output and examples are never committed (`.gitignore` blocks them).
VABS's thermal, damping and trapeze options are not in the adapter, because the public
documentation does not give the layout of their output.
