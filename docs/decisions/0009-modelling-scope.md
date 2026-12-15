# 0009. What ASM does not model

*Decided by the maintainer on 2026-12-05; temperature-dependent stiffness added on 2026-12-15.*

**Decision.**

- Nonlinear material, damage and fatigue are out of scope. ASM evaluates the strength of
  a linear section; it does not follow damage.
- Temperature-dependent stiffness is out of scope (added 2026-12-15). Ply properties are
  those of one temperature: a thermal or hygral load changes the free strains, never the
  stiffness. Picking cards for an operating temperature is the caller's (shell-fem's
  `apply_operating_temperature`, or the material cards handed in).
- Oblique sections (a cut that is not normal to the beam axis) are not planned: blade
  cuts are normal to the blade axis.
- The GBT signature curve (the critical stress of each mode against the half-wavelength)
  belongs to 1d-fem. A sinusoidal mode along the span is a solution along the span; it
  reads ASM's existing GBT stiffness and geometric terms.
- Brazier flattening, the trapeze (Wagner) effect, preload stiffening and GBT buckling are
  built: ASM supplies the section terms ([R11](../r/R11_second_order_terms.md)) and 1d-fem
  solves with them.

**Why.** Each item either has no use for blade sections or sits on the span side of the
package boundary ([0001](0001-package-boundary.md)).

**Follows.** `SCOPE.md` lists the out-of-scope items. A proposal to model one of them is
not raised until the maintainer reopens this record.
