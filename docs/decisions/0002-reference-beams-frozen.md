# 0002. The reference beams are frozen

*Decided by the maintainer on 2026-11-19, with [0001](0001-package-boundary.md).*

**Decision.** `beam.TimoshenkoBeam`, `torsion.RestrainedTorsionBeam` and
`gbt.GeneralizedBeam` stay, as exact prismatic beams for checking a section in the
examples and tests, and get no new features.

**Why.** They are the shortest route from a section to a response that a shell model or
a closed form can confirm, which makes them the package's own validation tools
([V4](../v/V4_shell_models.md), [V5](../v/V5_beams_beamdyn.md)). Growing them would rebuild
1d-fem inside ASM.

**Follows.** Tapered beams, dynamics, buckling, sensitivities along the span and load
cases are 1d-fem's.
