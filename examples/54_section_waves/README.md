# 54 · Section waves and the frequency limit of a beam model

At a frequency `ω` the section's spectrum ([R17](../../docs/r/R17_section_dynamics.md)
section 3.6) gains the section's inertia. The twelve central solutions of the static
section ([R13](../../docs/r/R13_section_spectrum.md)) become the beam's waves, and the
decaying modes slow down until, at a **cut-on frequency**, one of them stops decaying and
travels too. A beam model whose section basis lacks that deformation is wrong above it,
however fine its span mesh: `ModeBasis.frequency_limit` is the first cut-on a basis misses
(R17 section 3.7).

![Wavenumbers of the travelling waves of a 0.1 × 0.05 m aluminium rectangle against frequency: the section (dots), Timoshenko bending and the bar's extension (lines); the vertical lines are the first two cut-on frequencies](figures/section_waves.png)

## What it checks

| Check | Result |
|---|---|
| Thick aluminium tube (radii 0.08 and 0.10 m): antiplane cut-ons `n = 1` to `4` against the Bessel roots of the free annulus | 1.3e-7 to 1.5e-5 |
| Thin tube (`R/h = 25`): ovalisation `n = 2, 3` and breathing cut-ons against ring theory | 0.2 %, 0.1 %, 0.02 % |
| Rectangle at 2 % of its first cut-on: extension, torsion and bending waves against `ω√(m/EA)`, `ω√(ρI_p/GJ)` and Timoshenko | 7e-6, 6e-5, 3e-4 |
| Rectangle at 20 % of its first cut-on: bending against Timoshenko | 3.3e-3 |
| Waves just below and just above the first cut-on | 4 and 5 |
| Thin tube: the beam basis is limited by the first ovalisation cut-on | 52.7 Hz exactly |
| Thin tube: GBT with 4 and 8 modes and a spectral basis with 16 reach higher | 285.5, 675.3, 675.3 Hz |
| Every basis' own cut-ons bound the section's from above, in order | minimax |

## How to read the results

- **The antiplane cut-ons are exact elasticity.** At `λ = 0` the axial motion of an
  isotropic section decouples from the in-plane one, so its cut-ons solve a membrane
  problem with free edges. On an annulus that is a Bessel equation: these are the cut-offs
  of the axial-shear family of Pochhammer-Chree waves.
- **Timoshenko is a beam's best, and the section shows where it ends.** Below the first
  cut-on the section's bending wave follows Timoshenko's dispersion on the same 6 × 6 and
  rotary inertia, to 0.03 % at low frequency and 1.3 % just below the cut-on, where the
  section's own first deformation (an antiplane warping mode) joins the motion.
- **The frequency limit is a property of the basis.** A thin tube ovalises at 52.7 Hz. A
  beam basis has no ovalisation field, so its limit is 52.7 Hz whatever the span mesh; a
  GBT basis with four distortion modes carries the first two ovalisation pairs and reaches
  285.5 Hz. 1d-fem reads `frequency_limit` from the section contract to warn a modal or
  transient run that goes past it.
