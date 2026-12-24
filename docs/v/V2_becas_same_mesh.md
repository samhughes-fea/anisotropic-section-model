# V2 · BECAS on the same mesh

Checks [R3](../r/R3_solid_section.md): `solid.SolidSectionAnalysis` and BECAS
{cite:p}`blasques2012` solve the same cross-section problem {cite:p}`giavotto1983`, so on the
same mesh, element and materials they must give the same $6\times6$ and centres to round-off.

## Method

`benchmarks/becas_same_mesh` reads BECAS's own validation meshes from a local, licensed
BECAS (`BECAS_HOME`) and compares ASM with the BECAS and VABS outputs shipped with them, term by
term, couplings included. The difference is scaled per term,
$|\Delta K_{ij}|/\sqrt{K_{ii}K_{jj}}$, so that a small coupling is not judged against itself.
It also builds composite sections of its own (an MH-104-style two-web section, CAS and CUS
boxes, a layered cylinder), writes them as BECAS input and runs BECAS on them and on every
example mesh (`run.py --becas`, with Octave). BECAS is not in this repository and cannot run
in CI, so its numbers are stored in `becas_reference.json` with their provenance (BECAS and
runtime versions, date, command, and a hash of each built case's input), and the tests gate
them. BECAS is driven through ASM's adapter `anisotropic_section_model.external.becas`
([U5](../api/external.md)), under the shared standard's
[external-codes](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/verification_and_validation/external-codes.md)
rule. On
every build ASM is recomputed on the built sections and compared with those stored numbers,
and a section written as BECAS input and read back keeps its $6\times6$ exactly.

## Results

```{include} measured/V2.md
```

The full tables, with every term and the data problems found in BECAS's example folders,
are in the benchmark's
[RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/becas_same_mesh/RESULTS.md).

## What it shows

ASM and BECAS agree to round-off on every mesh, the 23 cases including the built
composite sections with all their couplings: the largest scaled difference is
about $10^{-10}$, on the MH-104-style section. The one larger difference against the output
shipped with a BECAS example, S1 at $8\times10^{-6}$, comes from that output having been made
with a different shear modulus from the one now in its material file; BECAS rerun on the same
input agrees to $10^{-11}$ (the benchmark's README gives the evidence).

## Stresses and Tsai-Wu

`benchmarks/becas_same_mesh/stresses.py` (parity check C1) compares what is recovered from the
solution: the 3D stresses at the element centres, in section and in material axes, and BECAS's
Tsai-Wu failure index, for a general load on the built composite cases and on a composite blade
cut meshed by `solid.from_geometry.section_mesh_from_cut`. The adapter writes `FAILMAT.in`
(`write_failmat`) and the driver reads BECAS's element-centre values (`run_becas(loads=)`).
BECAS's Tsai-Wu index is the failure function $a + b$ itself, so it is run at the load and at twice
the load: the two indices give $a$ and $b$ per element and the exposure $f$ with
$f^2 - bf - a = 0$, which is what ASM reports from laminate-constitutive-model. The strengths are
generic values for the benchmark; the numbers BECAS returned are stored in
`becas_stress_reference.json`.

On the straight-walled boxes ASM and BECAS agree to round-off ($10^{-10}$). On curved `Q8`
elements they differ by $8\times10^{-6}$ (layered cylinder) to $4\times10^{-4}$ (MH-104-style section),
with the $6\times6$ still at $10^{-11}$: only the strains that multiply the point's position by a
curvature or the twist differ. The next section gives the cause, and with ASM's strains taken at
BECAS's point the gap is $2\times10^{-6}$ or less. The gates are round-off on the boxes, about twice
the recorded gap on the curved cases, and $3\times10^{-6}$ or tighter at BECAS's point. The table is in the benchmark's
[STRESS_RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/becas_same_mesh/STRESS_RESULTS.md).

## Mass matrix, and where BECAS puts a point in a curved element

BECAS's $6\times6$ mass matrix agrees with ASM's to $10^{-11}$ on the 20 meshes whose elements are
straight. On the three with curved elements, the layered cylinder, the MH-104-style section and
the pipe W3, the rotary terms differ by $0.5$ to $1.8\times10^{-4}$. This is BECAS's: when it locates a point
$(\xi,\eta)$ inside an 8-node element, the mid-side node of the third edge counts for half of what it
should where it lies off the straight edge, so the point is placed

$$\Delta\mathbf x = -\tfrac12 N_7(\xi,\eta)\left(\mathbf x_7 - \tfrac12(\mathbf x_3+\mathbf x_4)\right)$$

away from its true position. ASM's own integration with its points moved by $\Delta\mathbf x$ gives BECAS's
mass matrix to $1.2\times10^{-12}$ or better on all three. The same offset explains the stresses above.
The stiffness does not use it, and the effect falls as the mesh is refined.
