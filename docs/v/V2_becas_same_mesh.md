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
