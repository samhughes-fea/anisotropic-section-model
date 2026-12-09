# V8 · PreComp on the same section

Checks [R2](../r/R2_coupled_thin_walled.md): ASM's thin-walled section
(`thin_walled.ThinWalledSectionAnalysis`) and PreComp {cite:p}`bir2006` are both thin-wall
section models, so on the same section and laminate they must give the same EA, EI and GJ
once their two known modelling differences are taken out.

## Method

`benchmarks/precomp_same_section` builds four public, synthetic tubes of 1 m outer diameter:
an isotropic aluminium wall, a 0° carbon wall, a symmetric [+45/−45/+45] carbon wall and an
unsymmetric [+45/−45] one. PreComp runs on them through WISDEM (`run.py --precomp`) by ASM's
adapter `anisotropic_section_model.external.precomp` ([U5](../api/external.md)); ASM runs on a
256-sided polygon tube on the wall's mid-line, with the hoop resultant free. PreComp's numbers
are stored in `precomp_reference.json` with their provenance (WISDEM version, date, command
and the SHA-256 of each case's inputs), under the shared standard's
[external-codes](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/verification_and_validation/external-codes.md)
rule, and the tests gate ASM against them on every build.

The two modelling differences, both predicted before comparing:

- **Outer perimeter.** PreComp measures the laminae inward from the outer surface but
  integrates along the outer perimeter, so on a tube its EA, EI and GJ exceed the mid-line
  values by $R_o/R_m = 1 + t/(2R_m)$.
- **Per-ply hoop condensation.** PreComp condenses the hoop stress out of each ply on its own,
  $\tilde Q_{66} = \bar Q_{66} - \bar Q_{26}^2/\bar Q_{22}$, and sums the plies. ASM condenses
  the hoop resultant once for the whole wall. On a wall whose plies carry no shear–hoop
  coupling (isotropic, 0°, 90°) the two are the same; on a ±45° wall each ply gives up the
  shear stiffness its coupling carries even where its neighbour cancels it, so PreComp's GJ is
  0.33 of ASM's on the symmetric wall and 0.67 on the unsymmetric one.

## Results

```{include} measured/V8.md
```

The table with the perimeter factor and the shear ratio of every case is in the benchmark's
[RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/precomp_same_section/RESULTS.md).

## What it shows

With the outer-perimeter factor and the per-ply condensation taken out, ASM and PreComp agree
within 0.012 % on every stiffness of every tube (the polygon's 256 sides). The ±45° walls
show why PreComp's torsional stiffness of off-axis skins sits well below ASM's, the solid
section's and a shell model's: that gap is PreComp's ply-by-ply condensation, not a
difference in the laminate.

[Worked example 46](https://github.com/samhughes-fea/anisotropic-section-model/tree/main/examples/46_thin_walled_vs_precomp)
takes the same adapter to thick tubes and a two-web blade section. On the tubes, PreComp's GJ is
also missing the walls' own Saint-Venant torsion, G S t³ / 3. On the blade section, PreComp's
torsion is the outer cell's alone, so it leaves out the webs, and the shear centre it reports is
its tension centre. Together with the per-ply condensation, that makes its GJ half of the solid
section's.
