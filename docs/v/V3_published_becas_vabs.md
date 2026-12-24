# V3 · Published BECAS and VABS results

Checks [R3](../r/R3_solid_section.md) against the values BECAS {cite:p}`blasques2012` and
VABS publish for their validation sections.

## Method

`benchmarks/vabs_becas` rebuilds each published section: the BECAS user guide's squares
(isotropic, two-material, orthotropic at 0°, 22.5° and 90°) and cylinders, the aluminium
tube of Chen et al., Yu et al.'s multi-layer composite pipe and CUS box beam, and Yu et
al.'s pretwisted composite strip, solved on the twisted section and compared with VABS's
classical model to first order in the twist On BECAS's own
$10\times10$ bilinear mesh the squares must reproduce every published term to the digits
printed: the row reports the error beyond that rounding. The other cases run on quadratic
meshes and are compared term by term, couplings included. The aluminium tube's published
$GJ$ is 2.0 % above the exact value, which ASM matches, so that term is checked against the
closed form instead. Example 11 runs the converged comparisons, with mesh refinement, and
its checks are listed second.

## Results

```{include} measured/V3.md
```

## What it shows

ASM reproduces BECAS's published squares on BECAS's mesh to the printed digits, and the
composite pipe's and the CUS box's extension–twist and shear–bending couplings with VABS's
signs and within 1 % (the box within 0.4 % once its corners are mitred, as VABS meshes them).
On the pretwisted strip the extension–twist coupling the twist creates agrees to 0.13 %. The published BECAS values carry their coarse mesh's error: converged, ASM's shear and
torsion terms are about 0.85 % below them and equal to Saint-Venant's series
([benchmark README](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/vabs_becas/README.md)).
