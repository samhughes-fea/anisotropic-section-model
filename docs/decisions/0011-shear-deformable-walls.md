# 0011. Thin walls reach the solid engine's results as shear-deformable walls on its operators

*Decided by the maintainer on 2026-12-25.*

**Decision.**

- The thin-walled engine gets the solid engine's outputs (spectrum, mode bases, loads, dynamics,
  derivatives, on straight, curved, twisted and tapered sections) through one set of operators.
  Its walls become a mesh for the solid engine's solver: shear-deformable (Reissner–Mindlin)
  walls, each ply integrated through its own thickness (`solid.WallMesh`,
  [R2](../r/R2_coupled_thin_walled.md) section 3.12).
- These walls are opt-in while they are built and checked, one output at a time. What is not yet
  checked on them is refused by name.
- Whether they replace the Kirchhoff walls as the standard thin-walled section is decided when
  the coverage grid passes on them, with the measured differences in hand.
- Curved walls are planned on the same elements. This replaces the earlier position that curved
  thin walls were not planned.

**Why.** Kirchhoff walls bend with second derivatives, along the beam too, so the solutions that
decay along the beam do not fit the solid engine's quadratic pencil; every output built on it
would need a second implementation. Shear-deformable walls have first derivatives only, and they
carry a sandwich core's shear, which Kirchhoff walls leave out (4.6 % in the torsional stiffness
of a box with 20 mm foam cores, against 0.3 % for these walls).

**Follows.** No stored result moves while the walls are opt-in. Open sections lose 2 to 4 % of
their torsional stiffness at wall corners with these walls, as other shell-wall section models
do; that is stated as the model's limit (R2 section 6) and weighed when the default is decided.
