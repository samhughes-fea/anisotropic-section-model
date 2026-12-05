# U7 · Known limitations and performance

## Limitations

- **Linear section, nonlinear ingredients.** Every section property is linear elastic,
  and the stress recovery assumes small strains. ASM still supplies what a beam code needs
  for geometric nonlinearity and stability, as integrals over the section: the
  second-order terms (preload stiffening and the Wagner, or trapeze, term), the quartic
  axial points, the GBT geometric terms (local, distortional and global buckling) and the
  Brazier terms (flattening under bending). 1d-fem's buckling, prestressed vibration,
  rotating-frame and corotational solves use them ([R11](../r/R11_second_order_terms.md)).
  The section itself is not re-analysed in its deformed shape.
- **One section at a time.** Nothing here runs along a span. A tapered or twisted
  blade is handled one cut at a time, with the station modifiers (`with_pretwist`,
  `with_taper`) adding the coupling of the local taper and pretwist rate, or a 2D
  section solved with its rates (`initial_curvature`, `taper_rates`); the beam
  is 1d-fem's ([D10](../d/D10_package_boundary.md)). On solid sections `with_taper`'s
  Resal coupling overstates the first-order taper (about twice, on a tapered strip);
  solve the section with `taper_rates` instead ([R9](../r/R9_pretwist_taper.md) section 3.5).
- **Thin-walled sections** have straight Kirchhoff walls between section points: a
  wall's own transverse shear is left out, which matters most for sandwich walls with
  foam or balsa cores. Curved walls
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
  are exact for every criterion away from a tie, including a switch of mode;
  `near_tie` flags where the maximum is about to move.
- **Pretwist and curvature.** A solid section can be solved on the curved and twisted
  beam (`initial_curvature`, [R12](../r/R12_initial_curvature.md)), warping included. The
  station modifier `with_pretwist`, which thin-walled sections use, leaves out the helical
  stretch of the warping and distortional fields, second order in k r for slender
  blades. GBT matrices and layup derivatives of a curved solid section are not available
  yet.
- **Not modelled.** Nonlinear material, damage and fatigue are out of scope; oblique
  sections are not planned ([0009](../decisions/0009-modelling-scope.md)).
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
