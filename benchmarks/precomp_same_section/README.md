# ASM's thin-walled section against PreComp on the same tubes

PreComp (Bir 2006, NREL/TP-500-38929) and ASM's `thin_walled.ThinWalledSectionAnalysis` are
both thin-wall section models. This benchmark runs them on the same public, synthetic tubes
(1 m outer diameter) and checks that they agree once their two known modelling differences
are taken out:

| Case | Wall |
|---|---|
| `iso_tube` | aluminium-like isotropic, 10 mm |
| `ud_tube` | one 0° carbon ply set, 8 mm |
| `pm45_tube` | symmetric [+45/−45/+45] carbon, 2/4/2 mm |
| `pm45_unsym_tube` | unsymmetric [+45/−45] carbon, 4/4 mm |

```bash
python benchmarks/precomp_same_section/run.py            # compare with the recorded numbers, rewrite RESULTS.md
python benchmarks/precomp_same_section/run.py --precomp  # rerun PreComp (needs `pip install wisdem`) and record it
pytest tests/test_benchmark_precomp_same_section.py
```

PreComp runs through ASM's adapter `anisotropic_section_model.external.precomp` on WISDEM's
`wisdem.precomp` (Apache-2.0). WISDEM is not a dependency, so the numbers are recorded in
`precomp_reference.json` with their provenance: the WISDEM version, the date, the command, the
adapter and the SHA-256 of each case's inputs (9 significant digits, so CPUs whose `np.cos`
differs in the last bits hash the same inputs alike). The tests gate ASM against those numbers
on every build and rerun PreComp only where WISDEM is installed.

## The two modelling differences

**Outer perimeter.** PreComp measures each lamina inward from the outer surface but integrates
along the outer perimeter. On a tube of outer radius `R_o` and wall `t` its EA, EI and GJ are
the mid-line values times `R_o / R_m = 1 + t / (2 R_m)`, `R_m = R_o - t/2` (1.0101 for the
10 mm wall, 1.0081 for the 8 mm ones). ASM's wall sits on its mid-line.

**Per-ply hoop condensation.** Both codes let the wall's hoop stress vanish. PreComp does it ply
by ply (WISDEM `precomp.properties.q_tildas`): each ply's shear stiffness becomes
`Q66~ = Q66 - Q26^2 / Q22` in the wall axes, and the plies are summed. ASM condenses the hoop
resultant once, from the whole wall's `A` matrix (`hoop="free"`). Where no ply couples shear to
hoop strain (isotropic, 0° and 90° plies) the two agree. A ±45° ply couples them strongly, so
under PreComp's rule each ply gives up that share of its shear stiffness even where the next
ply's opposite coupling cancels it at wall level: PreComp keeps 0.333 of ASM's wall shear
stiffness on `pm45_tube` and 0.666 on `pm45_unsym_tube` (`run.precomp_shear_ratio`). This is a
modelling choice in PreComp, not an error in either code; it is why PreComp's GJ of off-axis
skins sits well below a shell model's or a solid section's.

The benchmark predicts both effects from ASM's own wall (`run.expected_ratio`) and compares
`PreComp / (expected x ASM) - 1`, within 0.2 %.

## Results

See [RESULTS.md](RESULTS.md) (written by `run.py`). With both effects taken out, every EA, EI
and GJ agrees within 0.012 %, the residual being ASM's 256-sided polygon.
