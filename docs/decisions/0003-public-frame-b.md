# 0003. The public frame is the geometry kernel's blade frame B

*Adopted in #61 on 2026-12-04, for release in 0.11.0, following the implicit-geometry-kernel's decision 0025.*

**Decision.** Every public vector and matrix is reported in the blade frame B: $X$
flapwise towards the suction side, $Y$ edgewise towards the trailing edge, $Z$ from root to
tip, right-handed. The engines keep their engine frame E (called A in the manual from 2026-12-09, as E is the geometry kernel's laminate frame); `axes` holds every conversion.

**Why.** One frame across the suite (geometry kernel, ASM, 1d-fem, BeamDyn) removes the
reflection between the kernel's Cartesian order and B that every caller had to apply, and
B is BeamDyn's own frame, so export needs only the twist taken off.

**Follows.** A breaking change: points swap their first two components, and moments,
rotations, curvatures and twist rates also change sign ([R0](../r/R0_notation.md),
[U6](../u/U6_stability.md)). The swapped-order names stay one release with a warning.
Section contract 2.x keeps engine-frame matrices; v3 moves them to B
([0004](0004-section-contract-versions.md)).
