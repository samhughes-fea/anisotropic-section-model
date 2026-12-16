# 52 · End zones along a tapered beam

A tapered section has no `e^{λx}` solutions. `SectionSpectrum` of a tapered analysis
returns the modes of the frozen station, the prismatic section at that point. Each mode
carries `lam_rate = dλ/dx`, which is the leading order of a WKB expansion
([R13 §6c](../../docs/r/R13_section_spectrum.md)). Each mode also carries the first order
in the taper ([R13 §6d](../../docs/r/R13_section_spectrum.md)):

- `lam_shift`: the shift of λ by the fibre tilt and the warping's drift.
- `transport`: the amplitude's `a'/a`.
- `local_rate = λ + lam_shift + transport`: a mode runs along the beam as
  `φ(x) exp ∫ local_rate dx`.

This example solves a tapered carbon block (0.3 × 0.1 m, plies at 30°) along the span as a
3D body, with no WKB in it. The body is a Kantorovich model on the station meshes moved to
each of 240 nodes over 0.8 m, linear in `x`. The slowest end mode starts at `x = 0`, and
the example reads the mode's amplitude along the span with the station's
biorthogonality. The taper is `r' = s (0.15 y, −0.3 z)`, so the width and the depth both
shrink, at three scales `s`.

![Local decay rate and amplitude error along the span: body (dashed), leading order (dotted), first order (dots)](figures/tapered_end_zones.png)

## What it checks

| Check | Result |
|---|---|
| Local decay rate `d ln a/dx`, first order against the body | 0.015, 0.003 and 0.0004 per metre at s = 1, 0.5, 0.25: 40 to 400 times closer than the leading order (0.64, 0.31, 0.15) |
| Halving the taper | divides the first-order error by 5 to 8 (second order); the leading order's by 2.0 |
| Amplitude after 0.22 m, first order | within 0.3 %, 0.05 % and 0.004 %; the leading order is 13 %, 6.6 % and 3.3 % off |

## How to read the results

- **Use `local_rate`, not `λ`, to follow a mode's amplitude along a tapered beam.** The
  leading order misses the first-order term, and that term is as large as the change of `λ`
  itself. `local_rate` is `d ln a/dx` for `φ` normalised by `∫ g·g dA = 1` at each station;
  another normalisation (a stress or a peak displacement) changes `transport` by that
  measure's own rate along the beam. So read an end zone's reach in the measure you need:
  with the mode's normalisation it sets the amplitude to within a few per cent over two
  decay lengths here.
- **Transport is almost all of the first order here.** The amplitude grows as the section
  narrows. The fibre tilt and the drift move λ by less than 1 % of the transport.
- **Measure near the end.** In the body, the slowest mode feeds a small Saint-Venant part at
  first order. That part does not decay, so further along the span it shows in the
  projection. The checks use the first half of the stations.

Run: `python tapered_end_zones.py` (2 to over 10 min, depending on the machine; `--reuse` reads `data/results.json`).
