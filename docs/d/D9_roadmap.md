# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

The modelling-gaps plan ([0008](../decisions/0008-one-general-engine.md),
[0009](../decisions/0009-modelling-scope.md)). Done: the section terms for nonlinear and
buckling solves ([R11](../r/R11_second_order_terms.md)) and the modelling scope; the solid
engine solved with initial twist, curvature and taper (R12, R9 section 3.5); and the
measurement of where the thin-walled engine is good enough
([example 40](../../examples/40_thin_walled_range_of_use/), range of use in
[U7](../u/U7_limitations.md)). Next, in order:

1. Laminate theory and ply stiffness from laminate-constitutive-model, with every golden
   number unchanged, so the walls' transverse shear and the ply expansion coefficients come
   from there. Done in ASM: the wall law, the solid ply stiffness and the ply
   strengths are LCM's, and `PlyMaterial` and `Ply` are deprecated for LCM's classes
   (removed in 0.21.0). The per-material criterion settings, the 3D constants from ply
   constants and the wall rotation are LCM's too (`MaterialStrength`,
   `ElasticProperties3D.from_ply_constants`, `ply_axes_3d` / `bond_matrix_3d`), so
   `PlyStrength` and `solid.bond_matrix` are deprecated (removed in 0.21.0). 1d-fem moves
   to the LCM classes next.
2. The suite boundary's small items. Done: explicit wall laminates (the region and kind
   fallback is deprecated, removed in 0.21.0), the engine frame called A in the manual, the
   ply-angle map from the kernel's laminate frame named and tested against the kernel's
   frames, a tapered `SolidSection`'s node rates taken in B, `SCOPE.md` matching the
   suite boundary. Left: `section_taper_from_geometry` cuts two stations until the kernel
   gives exact span rates of a cut (its gap G33).
3. Thin-walled: shear-deformable (Reissner–Mindlin) walls, opt-in first. Example 40 shows
   why: Kirchhoff walls overstate a cored box's distortion modes by 12 % to over four times.
   Done for the cross-section modes (`gbt_wall_theory="mindlin"`, R5 §3.5, with the
   sandwich shear stiffness from laminate-constitutive-model): a sandwich ring within 4 %.
   Left: the corner of two sandwich walls (a joint flexibility; the box's lowest mode stays
   up to 80 % stiff) and the layup derivatives of Mindlin modes.
4. Thin-walled: pretwist and curvature solved in the section. Done:
   `ThinWalledSectionAnalysis(initial_curvature=)` (R12 section 8), with a ring that lets the
   walls move in the section plane, within 4 % of the solid section on homogeneous walls and
   with its torsional softening of twisted closed cells and von Kármán's factor. Left: a
   Mindlin ring for sandwich walls, ply-level terms of `±45°` stacks, and the wall strains,
   GBT matrices and layup derivatives of a curved thin-walled section.
5. Thermal and hygral section loads and residual ply stresses, last. Done for thin-walled
   sections: `ThinWalledSection.hygrothermal` (R14), free beam strains, thermal section forces
   and residual wall and ply stresses, within 0.03 % of a shell box. Next: the solid section
   (cure stresses a beam never sees, through the 2D mesh), then the contract fields and
   1d-fem's loads along the span, then layup derivatives of the thermal results.

The generalised section model: a basis of section fields that a 1d-fem element carries with
strains `[q', q]`, so no mode is slaved or split to fit the beam. The contract fields are
specified in [D10](D10_package_boundary.md) (planned mode basis). In order: the basis-to-matrices
step on today's bases (beam, thin and solid GBT) so 1d-fem can build its element; the exact
decaying spectrum of the solid section and the spectral basis cut from it; second-order terms,
Brazier terms and the alignment between stations; then lateral, body and thermal loads on the
basis. Each step ships as a contract minor with its 1d-fem pair. The checks along the span run
in 1d-fem; the reference beams stay frozen ([0002](../decisions/0002-reference-beams-frozen.md)).

Curved thin walls are not planned while sections are drawn with at least 5 straight walls
per radian of turn: example 40 has the polygon within 1 % there.

The GBT signature curve and the corotational GBT element's local modes are 1d-fem's.

## Later

- **Checks for the station modifiers.** The pretwist coupling (R9.2) and the tapered-box
  closed form (R9.5) have no check of their own ([V](../v/index.md)).
- **Typing.** Raise `thin_walled`, then `solid`, then the top-level modules to typing level
  3 (`pyproject.toml`).

## Not planned

- PyPI and version 1.0, for now ([0006](../decisions/0006-no-pypi-no-1-0-yet.md)).
- Anything along the span: beam elements, solves, load cases, aggregation of exposures over
  stations ([0001](../decisions/0001-package-boundary.md)).
- New features in the reference beams ([0002](../decisions/0002-reference-beams-frozen.md)).
