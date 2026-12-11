# 49 · GBT and Benscoter against the exact spectrum

Every restrained mode of a beam theory decays along the beam at a rate of its own: the
exponential solutions `X e^{λx}` of its section matrices. Example 48 computes the exact
rates of a section on its 2D mesh (`SectionSpectrum`, [R13](../../docs/r/R13_section_spectrum.md)).
This example computes the beam theories' rates from their section stiffness alone and
matches the two, so the number of GBT modes a section needs is measured, not chosen.

- `gbt_decay_rates(stiffness, n_modes)` solves the polynomial eigenproblem of a GBT beam
  on the strains `[ψ6, b′, b, a″, a′, a]` ([R5](../../docs/r/R5_gbt.md)), thin-walled
  (`CrossSectionModes.stiffness`) or 2D (`SolidCrossSectionModes.stiffness`).
- `benscoter_decay_rates(benscoter_stiffness)` does the same for Benscoter's 8 × 8
  ([R4](../../docs/r/R4_restrained_torsion.md)).
- `SectionSpectrum.compare(rates)` gives, for each exact mode, the nearest model rate and
  its relative error.

![Error of the slowest and third exact modes against the number of GBT modes, 2D and thin-walled](figures/gbt_against_spectrum.png)

## What it checks

| Section | Result |
|---|---|
| aluminium I-section 0.1 × 0.2 m, 2 mm walls | Benscoter from the 2D section has the slowest mode (Vlasov's restrained torsion) to 4e-5, from the thin-walled section to 0.3 %. Without distortional modes GBT misses the flange end effects behind it (> 95 %); the 2D GBT with 2 modes has the first three exact modes within 0.8 %. |
| aluminium box 0.4 × 0.2 m, 2 mm walls | The slowest mode is distortion. Benscoter's rate (7.1 1/m) is 50 % from any of the six slowest exact modes: the torsional warping rides on the distortion (example 48). The 2D GBT with 2 modes has the distortion pair to 0.2 % and all six modes within 2 %; the thin-walled GBT has the distortion to 2.7 % and the next four 12 % off at any mode count. |
| carbon [45/−45]s box, same shape | The 2D GBT with 2 modes has the distortion pair to 0.27 % and the third mode to 1.5 %; the next three are 50 % off at 6 modes. Benscoter's rate is 68 % from any exact mode. |

For all three sections the 2D GBT needs no more modes than the thin-walled one to bring
the two slowest exact modes within 2 %.

## How to read the results

- **Benscoter is exact where its one warping field is the end effect**: in open sections.
  In a box without diaphragms there is no mode at its rate.
- **Thin-walled GBT's distortion is 2.7 % fast on the aluminium box**: its Kirchhoff walls
  and sharp corners, which the 2D mesh does not have (example 48's convergence study puts
  the 2D root within 6e-4 of its mesh limit).
- **Some exact modes no GBT basis here reaches** (the I-section's fourth and fifth, the
  carbon box's fourth to sixth): in-plane fields that the deformation modes of a midline
  with these nodes do not span. More GBT modes do not help; a spectral basis cut from the
  exact modes (P2b) does. The spectrum names them, which is the point.
- The rates compare decay along an infinite beam. They do not say how much of a given end
  load each mode carries; that needs the fields (a follow-up of #212).

## Running

```bash
python examples/49_gbt_against_spectrum/gbt_against_spectrum.py           # about 10 s
python examples/49_gbt_against_spectrum/gbt_against_spectrum.py --reuse   # re-check from data/results.json
```

12 checks.
