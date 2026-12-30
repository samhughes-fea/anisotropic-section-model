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
  A mode basis of such a section has two descriptions: ask for `mode_basis_description="rebuilt"`
  when the beam takes one section per element ([R5](../r/R5_gbt.md) section 3.16).
  `with_taper` has no coupling of bending with twist, so a bending moment twists a tapered section wrongly, on some far too
  little, unless the section and its taper are symmetric about the bending axis (D6 SA-006). Solve it with `taper_rates` where the twist matters.
  `with_taper` keeps the section rigid, and leaves out how the warping changes along the beam: on an open thin
  section with GBT matrices it warns, and `gbt_neighbours` with `gbt=True` carries it (D6 GB-023). A thin section that changes shape along the beam also
  distorts; `from_thin_walled(gbt_modes=, gbt_neighbours=, gbt_step=)` carries that
  ([R5](../r/R5_gbt.md) section 3.12).
- **GBT modes of walls off their reference lines** are too stiff: local buckling loads can come out up to 1.8 times too
  high, on the unsafe side (D6 GB-025). The section warns. Draw the lines on the walls' mid-planes. Shear-lag modes are no cure: with
  `gbt_shear_modes=4` a box is still 12 to 22 % too high, and a wing with offset spar caps 29 % (39 % without them).
- **GBT sections without shear-lag modes** can be far too stiff in torsion near a clamp on open sections whose caps have angled plies only, by up to 47 % on a
  1.5 m I-beam with [30] caps (D6 GB-029). The section warns. Ask for all of them there: `gbt_shear_modes=CrossSectionModes(analysis).n_shear_modes`.
- **Thin-walled sections** have straight Kirchhoff walls between section points: a
  wall's own transverse shear is left out, which matters most for sandwich walls with
  foam or balsa cores. The cross-section modes can take Mindlin walls instead
  (`gbt_wall_theory="mindlin"`), which shear in ring bending. Shear-deformable walls for the
  section's stiffness, mass and stresses are opt-in (`solid.WallMesh.from_thin_walled`,
  [R2](../r/R2_coupled_thin_walled.md) section 3.12), on straight, curved, twisted and tapered sections,
  with thermal and moisture loads, loads along the beam, decaying modes, spin and prestress (four elements along a wall for a
  prestress by a torque, R2 section 3.21), layup derivatives ([R8](../r/R8_layup_derivatives.md) section 3.21) and mode bases
  (`from_thin_walled(mode_basis=)`; mode bases not on tapered ones). Thick caps under
  webs need `junctions="faces"` there too (R2 section 3.16; not on tapered sections yet). Pressure on
  a box with off-axis plies needs corners that change their angle (`corners="straining"`, R2
  section 3.13, [example 64](../../examples/64_corner_boxes/)): the default rigid ones lose most of the twist it gives. With straining
  corners the twist is within 4 % of a 2D mesh's on thin walls and where a 4 mm wall meets a 10 mm one, and up to about 15 % on
  a 0.4 m x 0.2 m two-cell box with 20 to 50 mm caps or webs (R2 section 6). On a
  box with a web and ±45° walls rigid ones also lose 15 % of the shear stiffness. Decay rates are within 3 % of a 2D mesh's on solid laminates; on a sandwich
  box, whose corners give, they are up to 19 % high with rigid corners and within 7 % with straining ones. With straining corners the ply stresses of sandwich
  walls near a joint are up to a third off: read them with rigid corners, or with short elements and four wall thicknesses away (R2 section 6). Tapered sections with
  sandwich walls at sharp corners or joints are refused with them (D6 SM-045). On open sections
  they are 2 to 4 % soft in torsion. With rigid corners a sandwich web with its face laminate on one side of the core, or mostly on one side, loses up to half
  or more of its shear stiffness (between skins of ±45° plies only, the section is up to 50 % too stiff in shear instead), and a box drawn at its walls' faces with `junctions="points"` up to a quarter or more, with a `UserWarning` (R2 (R2.37), D6 SM-040): use straining corners, thin walls or a 2D mesh there. Rigid corners do not spring in with temperature as a
  solid corner does (`corners="straining"` ones do). Curved walls
  are approximated by short straight ones, as `from_geometry` and `from_blade_mesh`
  do; shear-deformable ones can be curved (`curves=`, R2 section 3.14) where you give points on them,
  and their laminate can thicken along them (`ramps=`, section 3.18). They take loss factors, steered and tilted fibres and any 6 x 6 material (section 3.19). The coupled section analysis keeps every off-axis wall coupling (bend–twist,
  extension–twist, shear–bending); the classical thin-wall values in
  `section.classical` drop them and agree only for balanced, symmetric walls. For
  thick walls or solid sections use `SolidSection` ([example 08](../../examples/08_isotropic_sections/)
  shows where thin-wall theory stops).
- **Foam that fills the cells** is not in thin walls. Under section forces the skin beside a web came out 11 % too low and the webs up to 27 % too high on a
  made-up aerofoil (D6 TW-019). Draw the foam as strips ([U9](U9_thin_walled_how_to.md)), or use a 2D mesh.
- **Webs on foam.** Where a web stands on the foam of a skin whose glass, all or most of it, lies beyond, thin walls and shear-deformable walls with
  rigid corners join it as if it stood on the glass: on a made-up box 22 % too stiff in torsion and on another 61 % in shear along the web. A `UserWarning` names such
  webs (R2 section 3.11, D6 TW-016). Use a 2D mesh or `WallMesh` with `corners="straining"`. The same can happen at a corner of two walls with different laminates, where one may stand on the other's foam or run through it to the
  glass. Thin walls take it as joined to the glass, and `SectionMesh.from_thin_walled` stands the later wall on the earlier one's face. No warning is given there, since the walls
  do not say which is built.
- **Kernel-meshed sections.** `SolidSection.from_kernel_mesh` reads the geometry
  kernel's own solid mesh and carries the ply tags, the wall stations and the
  ply-thickness velocities, so it gives ply-angle and ply-thickness derivatives and the
  2D GBT hoop release. The velocities are the kernel's and follow its convention: a
  skin or a cap keeps its **outer mould line** and a ply that thickens pushes the plies
  inside it inward; a web grows about its mid-line. `SolidSection.from_cut` keeps the
  skin's mid-line instead (the outer face moves out by half the change), so the two
  give different thickness derivatives of the same section: each is the exact derivative
  of its own family of sections. Per-ply velocities need geometry kernel 0.9.16; on
  0.9.15 a kernel mesh whose walls have several plies carries none.
  Plies that end inside a wall need a kernel with `section_solid_mesh(extents=)` and
  `laminate_for=` ([U3](U3_how_to.md)). A layer key that has different plies in different
  stacks leaves the mesh without thickness velocities (ply angles still have derivatives),
  and the kernel's fibre angles along a wall are not read (#493): every ply has the angle its
  laminate gives it, and a layer with a fibre rule (`LayerExtent.fibre`) gives a warning.
  With geometry kernel 0.9.19 and before, check the areas of a section with a blunt trailing
  edge up to about two skins high: the kernel can give part of one trailing skin to the other,
  or leave out a small triangle at the base, without an error (its BG-246). Compare the
  mesh's area region by region with `cut.solid_regions()`. Thin-walled sections and sharp
  trailing edges are not affected.
  Ply-thickness derivatives of a skin are wrong on any kernel mesh whose skins are pressed into the
  trailing edge (D6 SM-036): 10 % in the torsional stiffness on one section. Build the section again instead.
- **Lines off the laminates.** With the default `junctions="points"` a skin drawn on its outside is too soft in torsion: by 2 to 6 %
  on a 1.2 m x 0.4 m sandwich box with a 10 to 40 mm core, and alike on solid laminates of the same thickness. The laminates then do not
  meet at the corners. Draw the lines on the mid-planes, or use `junctions="faces"`: both are within 1 % of the 2D section
  (`tests/test_sandwich_box_torsion.py`, #591).
- **Trailing edges of thin walls.** Where the two skins touch, thin walls are too soft in torsion and
  flapwise shear, by 0.5 to 3.4 % and 0.9 to 6 % on sections of skins alone ([V16](../v/V16_trailing_edge.md),
  D6 TW-011). Use the solid section where the shear centre matters. `bond_laminate=` is for the
  thin-walled section only: the kernel's mesh has the skins' plies in its bond.
- **Where the thin-walled engine is good enough.** Measured against the solid section on
  the same walls ([example 40](../../examples/40_thin_walled_range_of_use/)), it is within
  1 % on the 6 × 6 and 5 % on the lowest distortion mode when all of these hold:

  | Condition | Limit |
  |---|---|
  | Wall thickness over section depth (EA, EI) | ≤ 1/10 |
  | Wall thickness over section depth (GA, GJ) | ≤ 1/30 |
  | Curved walls | ≥ 5 straight walls per radian of turn |
  | Wall laminates | symmetric (an unsymmetric 4 mm wall was 4 % soft in GA and GJ) |
  | Sandwich walls with foam or balsa cores | 6 × 6 with any walls. Distortion modes: Kirchhoff walls overstate them, and so local and distortional buckling, by 12 % (5 mm balsa) to over four times (40 mm foam); Mindlin walls (`gbt_wall_theory="mindlin"`, [R5](../r/R5_gbt.md) §3.5) bring a sandwich ring within 4 %, but a box whose corners join two sandwich walls stays up to 80 % stiff in its lowest mode (the core in the corner is not modelled) |
  | Pretwist and curvature rates | k ≤ 0.03 1/m and k b² / t ≤ 0.2 for the widest flat wall |

  The thin-walled section deforms in its own plane. The option that keeps it rigid
  (`hoop="free"`, textbook shear flow) shares a shear force wrongly between the webs of a section with
  several cells, however thin the walls: 10 % on the inner web of an aluminium two-cell box, and up
  to 79 % with ±45° carbon walls, whose GA it also makes 136 % too high
  ([V1](../v/V1_closed_forms.md)). GBT sections keep a rigid 6 × 6, because their distortion modes
  carry the movement.

  The thin-walled section is on the soft side for thick walls. Outside these limits use the
  solid section.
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
- **Pretwist and curvature.** Solid and thin-walled sections can be solved on the curved
  and twisted beam (`initial_curvature`, [R12](../r/R12_initial_curvature.md)), warping and
  in-plane distortion included. The station modifier `with_pretwist` is first order and
  rigid in the section plane. It also leaves out the warping, so its extension–twist coupling is too large unless
  the walls are thin, open and of balanced plies: 2.5 times on a closed box twice as wide as deep, 4 on a square one,
  6.4 on a square bar. It warns there (D6 SA-005). The bending–twist coupling, through which an edgewise load twists a blade, is
  nearly right on wide sections whose centroid is off the beam axis (1.01 times on a 1 m chord 0.2 m deep) and as wrong as the
  other on nearly round ones (4 times). On a closed cell it misses the torsional softening of a twisted cell, which grows as
  `(k b^2 / t)^2` (a 0.4 m box with 4 mm walls loses 1.6 % of its GJ at 0.02 rad/m). The
  thin-walled section's ring walls are Kirchhoff (a sandwich ring distorts more), and its corners are rigid: on a
  **closed cell with off-axis plies** its extension–twist coupling from `initial_curvature` is too small, by up to 45 % with
  `[45/-45]s` carbon walls. `WallMesh` with `corners="straining"` is within 2 % (R12 section 8).
  The thin-walled engine gives no wall strains, stresses or thermal loads on a curved section; the
  solid engine does, on a 2D mesh or on shear-deformable walls (`solid.WallMesh`). Neither engine gives GBT matrices there, by design in the solid one, since GBT's
  kinematics over-stiffen a curved beam ([R5](../r/R5_gbt.md) section 3.10): use its spectral mode
  basis. Both engines' curved sections have their layup derivatives (R8 sections 3.9 and 3.17).
- **Thermal and moisture loads** ([R14](../r/R14_hygrothermal_sections.md)) have
  temperature-independent ply properties. 2D-meshed sections (`SolidSection.hygrothermal`) take them
  on straight, curved, twisted and tapered beams, also when they vary linearly along the beam, and
  give the zone near a free or clamped end (`HygrothermalEndZone`). Thin-walled sections
  (`ThinWalledSection.hygrothermal`) take them on straight beams, uniform along the beam. The
  station modifiers refuse a section that carries a thermal load: solve it with its rates instead.
  Free-edge interlaminar stresses on a 2D mesh are singular, so their peaks grow with the mesh; use
  the average over a distance ([U8](U8_solid_how_to.md#read-stresses-at-free-edges-and-corners)). The
  free beam's results are those of a long beam, whose section deforms with its walls. A clamp or rib
  stops that movement, so walls with thermal twisting moments (antisymmetric angle-ply webs)
  distort the section near it, over metres on a 0.4 m box ([example 47](../../examples/47_thermal_and_moisture/)).
  The contract carries each named load's free beam (3.7) and its layup derivatives (3.17,
  R8 sections 3.11 and 3.18).
- **What the solid engine leaves out.** On a 2D mesh everything it gives is available on straight, curved,
  twisted and tapered sections, checked by a test that runs every output on every geometry, except:
  - GBT matrices of curved and twisted sections (above);
  - corners, ply drops and web ends: `SectionJump` and `delamination_release` take straight,
    prismatic sections with conforming meshes. The jump is a dense solve whose cost grows with the
    cube of the nodes, so mesh a strip of a blade's wall, not the whole section
    ([R18](../r/R18_corners_and_jumps.md) section 6);
  - materials that change along the beam (`angle_rates`, `stiffness_rates`): first order only, and
    without layup derivatives;
  - layup derivatives of a mode basis' geometric tensor and Brazier terms
    ([R17](../r/R17_section_dynamics.md) section 6), and of a thermal load that varies along the beam.

  Taper is solved to first order, or to second order for the 6 × 6, stresses and their derivatives
  (`taper_order=2`, [R9](../r/R9_pretwist_taper.md) section 3.6). Prestress and spin act on the
  undeformed section: centrifugal untwist is the beam code's.
- **Known defects.** The [bug log](../d/D6_bug_log.md) lists the open ones.
- **Numbers of fields along a blade.** A `"solid_gbt"` mode basis can have one warping field fewer
  where that field vanishes, and `align_mode_basis` then refuses the pair. Its message gives the number to build
  every station with (`n_warping=`, or `mode_basis_warping=` of `SectionAnalysis.from_solid`). Layup
  derivatives do not take that number.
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
