# 63 · Turning points

Along a tapered beam each restrained mode's decay rate λ changes with the section, and two
branches can meet. Here two real decay rates of a carbon block (300 mm wide, plies at 30°)
merge into a complex pair, an oscillating decay, as the block deepens past about 199 mm.
Near that point a single mode's first order fails: its rate along the beam and its
transport grow as the gap closes. `SectionSpectrum` finds such groups
(`SectionSpectrum.coupled`, a `CoupledModes` each;
[R13](../../docs/r/R13_section_spectrum.md) section 6f) and carries them together in a basis
of their span. The group's `branches(x)` follow both roots through the turning point;
`amplitudes` and `basis + x basis_rate` give the field along the beam.

![The two roots through the turning point: frozen stations, the group's branches and single modes](figures/turning_points.png)

## What it checks

| Check | Result |
|---|---|
| The group's branches from the station at 200 mm against the frozen stations' roots, 195 to 205 mm (beam deepening at 0.1 m/m) | within 0.03 /m on both sides of the meeting point; each single mode's λ + x λ′ is off by up to 0.5 /m, over 10 times as much |
| The frozen stations' two modes in the carried span `basis + x basis_rate` | within 5e-3 (the station's own span: 0.03) |
| A body deepening at 25 mm/m from 195 mm, solved along its span and started with one of the two real modes: amplitudes at the station | within 5e-3 of the body, 5 times closer than the branches alone |

## How to read the results

- **At a turning point the modes stop being separate.** Before 199 mm the block has two
  real decay rates; after it one oscillating pair. A single mode cannot be followed through
  that point: its λ′ is infinite there. The pair's span is smooth, so the group is carried
  as a 2 × 2 system, `a' = (generator + x generator_rate) a`.
- **The first order is local.** Its terms are taken at the station. Near a meeting point
  the second-order terms are large (the expansion parameter is the taper over the gap
  squared), so the amplitudes are best within a few centimetres of the station and on gentle
  tapers. On a steep beam, or far from the station, put a station nearer.
- **Most tapered sections have no turning point.** `coupled` is empty when the modes stay
  apart (by default a mode must pick up a tenth of another within its own decay length).
