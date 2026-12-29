# V9 · ANBA4 on the same mesh

Checks [R3](../r/R3_solid_section.md) and the stress recovery of
[R7](../r/R7_stress_recovery_failure.md) against ANBA4 {cite:p}`morandini2010`, an
independent open-source code for the same prismatic cross-section problem (Saint-Venant
solutions of the anisotropic section, from the generalised eigenvectors of the section
operator, with DOLFIN finite elements). On the same mesh, with the same element and
materials, the two must give the same 6 × 6, mass matrix, centres and 3D stresses to round-off.

## Method

`benchmarks/anba4_same_mesh` takes ten sections: the BECAS user guide's isotropic,
two-material and 22.5° orthotropic squares and half tube, Chen et al.'s thick aluminium tube
and Yu et al.'s composite pipe (from `benchmarks/vabs_becas`), and the layered cylinder, the
CUS and CAS box beams and the MH-104-style two-web blade section built for
[V2](V2_becas_same_mesh.md). ANBA4 meshes are straight-sided triangles, so each section's
mesh is cut into straight `T6` triangles (`external.anba4.straight_t6`): ANBA4's quadratic
Lagrange element on them is ASM's `T6` with its mid-side nodes at the edge midpoints, and
both codes integrate every term exactly on that mesh.

ANBA4 runs through ASM's adapter `anisotropic_section_model.external.anba4`
([API](../api/external.md)) and its driver `run_anba4.py`, in an interpreter that has ANBA4
and DOLFIN (`ANBA4_PYTHON`); neither is a dependency. Its numbers are stored in
`anba4_reference.json` with their provenance (ANBA4 commit, DOLFIN and Python versions,
date, command and a fingerprint of each input), under the shared standard's
[external-codes](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/verification_and_validation/external-codes.md)
rule, and the tests gate ASM against them on every build. Stresses are compared as ANBA4
reports them, as each component's mean over a cell, for one general load with all six
section forces, in section axes and in material axes, at up to 96 cells per section.

The angle conventions of the adapter are fixed by ANBA4 itself: with the fibre angle or the
plane angle flipped the composite pipe's 6 × 6 moves off ANBA4's by 8 % and 41 %
(`test_angle_signs_are_fixed_by_anba4`).

## Results

```{include} measured/V9.md
```

Refined, ANBA4's 6 × 6 converges on ASM's converged quadratic-quadrilateral one, at second
order: on the composite pipe the largest scaled difference falls from 6.4e-3 to 3.8e-4 as
the triangles are halved twice, and on the CUS and CAS boxes from 3.5e-3 to 2e-4. The table
for every case is in the benchmark's
[RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/anba4_same_mesh/RESULTS.md).

## What it shows

ASM and ANBA4 reach the same discrete solution from two different formulations: ASM solves
Giavotto's equations for the warping, ANBA4 builds the Saint-Venant solutions from Jordan
chains of the section operator. Every 6 × 6 term, couplings included, the mass matrix, both
centres and all six stress components in both axes agree to between 1e-14 and 1e-9 of the
largest value, on isotropic, orthotropic, layered and blade sections. ANBA4 models straight,
prismatic sections only, so it checks neither twist, curvature, taper nor thermal loads.
ANBA4's finite differences also check the layup derivatives ([V17](V17_anba4_derivatives.md)).
