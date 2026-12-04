# U7 · Known limitations and performance

## Limitations

- **Linear and small-deflection.** Every section property is linear elastic, and the
  stress recovery assumes small strains and rotations.
- **One section at a time.** Nothing here runs along a span. A tapered or twisted
  blade is handled one cut at a time, with the station modifiers (`with_pretwist`,
  `with_taper`) adding the coupling of the local taper and pretwist rate; the beam
  is 1d-fem's ([D10](../d/D10_package_boundary.md)).
- **Thin-walled sections** have straight walls between section points. Curved walls
  are approximated by short straight ones, as `from_geometry` and `from_blade_mesh`
  do. The coupled section analysis keeps every off-axis wall coupling (bend–twist,
  extension–twist, shear–bending); the classical thin-wall values in
  `section.classical` drop them and agree only for balanced, symmetric walls. For
  thick walls or solid sections use `SolidSection` ([example 08](../../examples/08_isotropic_sections/)
  shows where thin-wall theory stops).
- **The reference beams** `TimoshenkoBeam`, `RestrainedTorsionBeam` and
  `GeneralizedBeam` are prismatic and are kept as checks of a section; they get no new
  features. `RestrainedTorsionBeam` has the twist as its only degree of freedom: it
  takes `GJ_free` (the default) or `GJ`, and for coupled bending and twist along the
  span use `TimoshenkoBeam` or `GeneralizedBeam`. GBT's distortional modes are made
  free of work with the classical Saint-Venant shear flows.
- **Strength is evaluated, not followed.** `SectionStrength` reports the exposures at
  one load case; there is no progressive damage, and envelopes over load cases and
  stations are 1d-fem's. Its layup derivatives are taken at fixed section forces, and
  are exact for the smooth criteria (maximum stress and Tsai–Wu) away from a tie;
  `near_tie` flags where the maximum is about to move.
- **Pretwist** leaves out the helical stretch of the warping and distortional fields,
  which is second order in k r for slender blades.
- **Not on PyPI.** Install from a release tag ([U1](U1_installation.md)).

## Performance

A thin-walled section is a small sparse problem: building the tutorial's four-wall
box takes a few milliseconds, and a three-cell blade section of a few hundred walls
well under a second. A `SolidSection` costs as much as its mesh: a blade section with
a few thousand quadratic elements takes seconds. A strength check stores an influence
matrix per sampling point, so `evaluate` for another load case is one matrix product;
evaluate many load cases from the same `SectionStrength` rather than rebuilding it.
The [example index](../../examples/README.md) gives the run time of each worked
example.
