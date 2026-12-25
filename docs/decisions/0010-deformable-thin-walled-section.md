# 0010. The standard thin-walled section deforms in its own plane

*Decided by the maintainer on 2026-12-24.*

**Decision.**

- ASM's standard thin-walled section moves in its own plane, its walls bending as a frame
  (`hoop="deformable"`, [R2](../r/R2_coupled_thin_walled.md) section 3.10).
- The section kept rigid in its own plane stays as an option (`hoop="free"` or
  `"restrained"`). It is textbook thin-walled theory and is checked against it.
- What a model leaves out is reported as the model's error. No correction factors.

**Why.** On a two-cell box with composite walls the rigid section's shear stiffness was up to
136 % too high, over 20 times for one unbalanced layup, and the shear flow of its webs up to
79 % off. The same thin walls free to move were within 2.3 % of 2D solid sections and of
OpenSG on every layup tried ([V1](../v/V1_closed_forms.md)). The rigid section's error does not
fall as the walls get thinner.

**Follows.** Stored thin-walled results moved once, on purpose (#381). GBT sections keep the rigid
section, because their distortion modes carry the movement. A caller that passes `hoop="free"`
explicitly keeps the rigid section.
