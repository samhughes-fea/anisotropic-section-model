# 55 · A spinning section: whirl and a Campbell diagram

A section in a frame spinning at `Ω` carries its centrifugal prestress, the spin softening
and the Coriolis term ([R17](../../docs/r/R17_section_dynamics.md) section 3.8).
`SectionSpectrum(spin=, prestress=)` solves the section's spectrum with all three, and
`cut_on_frequencies` its cut-ons: the Coriolis term splits each pair of equal cut-ons of the
still section into a backward and a forward whirl.

![Cut-on frequencies of a thin aluminium tube (R = 0.5 m, h = 0.02 m) spinning about its own axis, in the rotating frame, against the spin rate: the section (dots) and the inextensional ring (dashed) for ovalisation n = 2 and 3; the rigid whirl at ω = Ω](figures/campbell.png)

## What it checks

| Check | Result |
|---|---|
| Thin tube spinning about its own axis with its hoop stress, `Ω` up to 150 rad/s: backward and forward whirl of `n = 2, 3` against the inextensional ring in the rotating frame | worst 2e-4 |
| Half the gap between forward and backward whirl against Bryan's `2nΩ/(n²+1)` | worst 1.3e-3 |
| Rigid translation normal to the axis whirls at `ω = Ω` (5 rad/s) | a Jordan pair, mean exact |
| Rectangle under a 1 MN axial force: bending waves against `EI k⁴ + N k² = m ω²`, both planes | 1e-6, 2e-5 |
| Tension shortens the bending waves | against the unstressed section |
| Reversing the spin reverses the waves: the spectrum at `−Ω` is that at `Ω` with `λ → −λ` | 2e-13 |

## How to read the results

- **The ring theory takes the still section's cut-on.** The inextensional ring's
  rotating-frame frequencies are written about `ω₀ₙ`, the still ring's cut-on, which the
  example takes from the section at `Ω = 0` (0.2 % from thin-ring theory, example 54). The
  check is then on what the spin adds: the hoop tension, the spin softening and the
  Coriolis coupling.
- **Bryan's split is the Coriolis term.** To first order in `Ω` the forward and backward
  whirl differ by `±2nΩ/(n²+1)` whatever the prestress: the hoop tension raises both, the
  spin softening lowers both, and only the Coriolis term separates them.
- **The rigid whirl is defective.** A translation normal to the spin axis is free in the
  still section; spinning, it whirls at `ω = Ω` as a Jordan pair, which the eigensolver
  splits by the square root of round-off (±0.16 % here) about the exact value.
- **What a beam code takes from here.** The section contract carries the mass blocks and
  geometric stiffness of a mode basis (example 53); 1d-fem forms its spin and prestress
  terms from them. This spectrum is the section's own check of those terms and of where a
  spinning beam model's basis stops.
