# 51 · Spectral mode basis

1d-fem's general mode-basis beam carries any section fields `Φ` with their own amplitudes
`q(x)` (contract 3.5, [R5 §3.6](../../docs/r/R5_gbt.md)). Its end effects decay at the
roots of the projected equation `(λ²A + λ(B − Bᵀ) − C) c = 0`, so they are only as good
as the fields. `solid_mode_basis(analysis, "spectral", n)` (P2b) cuts the fields from the
section's exact decaying spectrum (`SectionSpectrum`, example 48): the plane-section
motions, the Saint-Venant warping, and the real and imaginary parts of the `n` slowest
decaying modes and of their partners at `−λ` (the same mode decaying from the other end).
The labels carry `λ`, decay length, wavelength and each field's real or imaginary partner.

This example builds the basis for `n` = 1, 2, 4 and 6 on the three sections of
[example 49](../49_gbt_against_spectrum/) and matches the beam's roots with the exact
spectrum, beside the solid GBT basis with nothing slaved (`"solid_gbt"`, 4 modes).

![The beam's nearest root to each of the six slowest exact modes, spectral bases and the solid GBT basis](figures/spectral_mode_basis.png)

## What it checks

| Check | Result |
|---|---|
| every kept λ, −λ and their conjugates make the projected pencil singular | σ_min/σ_max ≤ 3e-12 on all three sections |
| 6 kept modes: the beam's roots against the six slowest exact modes | within 1e-5 (the accuracy of the computed spectrum) |
| the same against the solid GBT basis with 4 modes (27 to 36 fields) | spectral closer on every mode; GBT 0.2 % to 50 % off |
| condensing every generalised strain but the classical ones | the section's classical stiffness to 5e-12 |

## How to read the results

- **A kept mode is exact; the next one is not.** With `n` modes kept the beam has the
  first `n` exact modes and misses the rest by 10 to 80 %, as a GBT basis does with the
  modes it lacks. Keep the modes slower than the shortest length the beam must resolve.
- **Fewer fields than GBT.** The spectral basis with 6 modes has 24 to 26 fields, the solid
  GBT basis with 4 modes 27 to 36.
- **Roots are found after scaling.** The fields' stiffnesses span many decades; the dense
  solver needs the diagonal scaling in `roots` to resolve roots near the twelvefold root
  at zero.

Run: `python spectral_mode_basis.py` (about 25 s; `--reuse` reads `data/results.json`).
