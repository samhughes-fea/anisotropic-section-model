# 0005. Strength derivatives are per point, with the forces fixed

*Decided by the maintainer on 2026-12-03 (forces fixed, per point) and 2026-12-04 (Hashin
and Puck).*

**Decision.** `SectionStrength` gives the exact derivative of each sampling point's ply
stresses and exposures for one ply angle or thickness, with the section forces held fixed.
The critical point's derivative carries a `near_tie` flag where another point, criterion or
mode is within a tolerance. Hashin and Puck join maximum stress and Tsai–Wu in the
derivatives, with their mode switches flagged in the same way. How the forces change along
the beam, and the aggregation over points, stations and load cases, are the beam solver's.

**Why.** The section knows its stresses for given forces; only the beam knows how the
forces move with the layup in a statically indeterminate structure. A per-point exact
derivative with an explicit tie flag lets the optimiser choose its own aggregation.

**Follows.** [R8](../r/R8_layup_derivatives.md) §3.7–3.8; 1d-fem chains
$\partial f/\partial\mathbf{F}$ with its own $\mathbf{F}'$.
