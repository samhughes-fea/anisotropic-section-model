# D6 · Bug log

**Audience: internal.** The curated record of defects, by area, under the shared
[bug log rules](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md#bug-and-feature-logs):
an entry is written when the defect is found, completed when it is fixed, and never
deleted. GitHub Issues stays the live tracker ([D8](D8_tracker.md)). An intended design
change, such as the public frame B ([0003](../decisions/0003-public-frame-b.md)) or the
2D GBT warping's hoop release (#68), is not a bug.

The log starts with the documentation site (2026-12-04). Earlier defects are recorded
from the changelog's "Fixed" sections, with what it says; their evidence is in the pull
requests.

| ID | Area | Summary | Status | PR | Release |
|---|---|---|---|---|---|
| [SA-001](#sa-001) | section analysis | `from_isotropic(y_sc=, z_sc=)` recorded the shear centre but did not couple shear and twist about it | Fixed | – | 0.6.1 |
| [SA-002](#sa-002) | section analysis | `with_pretwist` and `with_taper` added their coupling again when called on a section that already carried it | Fixed | #312 | 0.22.0 |
| [SA-003](#sa-003) | section analysis | `principal_axes_from_mass`, and the sections' `principal_axes`, returned the wrong angle | Fixed | #434 | 0.23.0 |
| [TW-012](#tw-012) | thin-walled | With `junctions="faces"` a corner of a wall on its mid-line and one off it hung from two points | Fixed | #548 | – |
| [TW-010](#tw-010) | thin-walled | `junctions="faces"` cut a web at the edge of a cap back to the cap's inner face | Fixed | #534 | Unreleased |
| [TW-009](#tw-009) | thin-walled | `junctions="faces"` did nothing, without a warning, where a web is drawn in short pieces | Fixed | #534 | Unreleased |
| [TW-001](#tw-001) | thin-walled | `from_blade_mesh` refused in-plane elements and named walls by layer labels | Fixed | #50 | 0.8.1 |
| [TW-008](#tw-008) | thin-walled | Through-thickness stresses inside a very short wall, and their layup derivatives, were round-off | Fixed | #501 | 0.24.0 |
| [TW-007](#tw-007) | thin-walled | One wall far shorter than the section gave the deformable section, and any curved one, a wrong stiffness and wrong strains | Fixed | #499 | 0.24.0 |
| [TW-006](#tw-006) | thin-walled | A deformable section kept its matrices dense, 263 MB for a detailed blade section | Fixed | #386 | 0.22.0 |
| [TW-005](#tw-005) | thin-walled | The through-thickness stress of the deformable section was round-off in walls far shorter than they are thick | Fixed | #384 | 0.22.0 |
| [TW-004](#tw-004) | thin-walled | The thickness derivative of a linear thermal load's free shear strain was wrong on some computers | Fixed | #382 | 0.22.0 |
| [TW-003](#tw-003) | thin-walled | The thin-walled engine left out an eigenstrain's through-thickness parts without a warning | Fixed | #306 | 0.22.0 |
| [TW-002](#tw-002) | thin-walled | `from_section_jet` read a jet on the plane normal to the axis as a section in frame B | Fixed | #304 | 0.22.0 |
| [SM-001](#sm-001) | solid mesh | `SectionMesh.from_thin_walled` centred every stack on the mid-line, ignoring the laminate offset | Fixed | #50 | 0.8.1 |
| [SM-002](#sm-002) | solid engine | The section solved on its tapered beam misses 4 to 6 % of the taper's effect on a layered section | Fixed | #184 | 0.20.0 |
| [SM-003](#sm-003) | solid engine | Ply-thickness derivatives of a 2D-meshed section are off by up to 0.3 % for outer plies at butt-jointed corners | Fixed | #182 | 0.20.0 |
| [SM-004](#sm-004) | solid mesh | `SectionMesh.from_thin_walled` folds elements where a thick stack turns a blunt trailing edge | Fixed | #223 | 0.22.0 |
| [SM-005](#sm-005) | solid mesh | `section_mesh_from_cut` returns an inverted curved Q8 beside a short blunt trailing edge | Fixed | #224 | 0.21.0 |
| [SM-006](#sm-006) | solid mesh | `external.becas.write_becas` writes a tied mesh without its ties, and without a warning | Fixed | #193 | 0.20.0 |
| [SM-007](#sm-007) | solid engine | `SolidSectionAnalysis` with `initial_curvature` cannot factor its coupled six-case system on blade sections (SuperLU error or `MemoryError`) | Fixed | #194 | 0.20.0 |
| [SM-008](#sm-008) | solid engine | Solid and thin-walled GA_X disagree on a blade section with thick caps | Open | – | – |
| [SM-010](#sm-010) | solid engine | `stress_at` of a curved, twisted or tapered section gave another 3D state than `point_stresses` at the same point | Fixed | #275 | 0.22.0 |
| [SM-011](#sm-011) | solid engine | `HygrothermalEndZone` and the spectral mode basis drop modes that share an eigenvalue | Fixed | #299 | 0.22.0 |
| [SM-012](#sm-012) | solid engine | The tapered spectrum's first-order terms are wrong at a repeated eigenvalue | Fixed | #300 | 0.22.0 |
| [SM-013](#sm-013) | solid mesh | Tied junction nodes sit off the master point their weights interpolate, so `SectionLoads` refuses blade meshes | Open | – | – |
| [SM-014](#sm-014) | solid mesh | `SectionMesh.from_thin_walled` ties nodes across real gaps (stack-change wedges, a skin end facing a thinner stack) | Open | – | – |
| [SM-015](#sm-015) | solid mesh | `SectionMesh.from_thin_walled` ties step-face nodes that join nothing | Open | – | – |
| [SM-016](#sm-016) | solid mesh | `SectionMesh.from_thin_walled` strips overlap where webs cross caps and skin, counting that area twice | Open | – | – |
| [SM-017](#sm-017) | solid engine | `SectionSpectrum` grew a straight section's central space past 12 dimensions on thin composite and high-contrast sections, and returned no modes | Fixed | #325 | 0.22.0 |
| [SM-018](#sm-018) | solid engine | `damping_matrix` of a section with `taper_order=2` is the first-order taper's | Fixed | #331 | 0.22.0 |
| [SM-019](#sm-019) | strength | Superposed ply-failure stresses of distributed loads, eigenstresses and mode states ignore the fibre tilt | Fixed | #341 | 0.22.0 |
| [SM-020](#sm-020) | solid engine | A prebent, pretwisted and tapered blade cut's 6 × 6 carries round-off of 3e-5 of itself | Fixed | #440 | 0.23.0 |
| [SM-021](#sm-021) | solid engine | `SectionSpectrum(omega=)` raises when its Newton refinement factors an exactly singular pencil | Fixed | #355 | 0.22.0 |
| [SM-022](#sm-022) | solid mesh | `SectionMesh.from_thin_walled` is too stiff in shear where webs are tied to the skins | Fixed | #387 | 0.22.0 |
| [SM-023](#sm-023) | solid mesh | `SectionMesh.from_thin_walled` is too stiff in shear where a thin wall listed first carries on into a thicker one | Fixed | #394 | 0.22.0 |
| [SM-024](#sm-024) | solid engine | A tapered mode basis's stiffness is not usable along a span: 12 % off with its rates over a member, 2 to 4 % per element | Fixed | #433 | 0.23.0 |
| [SM-025](#sm-025) | solid engine | A temperature or moisture gradient through the walls is misread on a `WallMesh` section | Fixed | #418 | 0.22.0 |
| [SM-026](#sm-026) | solid engine | Curved walls drawn as many straight ones do not converge on a pretwisted `WallMesh` section | Fixed | #442 | 0.22.0 |
| [SM-028](#sm-028) | solid engine | A solid-GBT mode basis changes its number of fields between neighbouring stations | Fixed | #530 | – |
| [SM-029](#sm-029) | solid engine | A heated section that turns along a tapered beam gets a false twist | Fixed | #457 | 0.23.0 |
| [SM-030](#sm-030) | solid mesh | A layer's fibre rule is ignored without a warning (its plies keep their laminate's angle) | Fixed | #495 | 0.24.0 |
| [SM-031](#sm-031) | solid mesh | A `WallMesh` wall of one quadratic element between two corners locks when the section changes shape, without a warning | Fixed | #504 | 0.25.0 |
| [SM-032](#sm-032) | solid engine | Round-off on the translations in a mode basis' matrices is an elastic foundation under a long beam | Fixed | #521 | Unreleased |
| [SM-033](#sm-033) | solid mesh | `SectionMesh.from_thin_walled` ties web feet, without a warning, where walls are drawn in short pieces | Fixed | #546 | – |
| [GB-001](#gb-001) | GBT | GBT wall stiffness taken about the laminate's mid-plane, not the wall's reference line | Fixed | #50 | 0.8.1 |
| [GB-002](#gb-002) | restrained torsion | Vlasov `RestrainedTorsionBeam.solve` used a penalty whose round-off (~1e-5) made a test fail intermittently | Fixed | #84 | 0.13.0 |
| [GB-003](#gb-003) | restrained torsion | The solid section's Benscoter shear stiffness S is about 5.5 times the thin-walled one on a thin closed box | Fixed | #183 | 0.20.0 |
| [GB-004](#gb-004) | GBT | Thin-walled warping modes kept round-off as a Saint-Venant mode on a circular tube, absorbing one of the n = 2 shear-lag pair | Fixed | #117 | 0.19.0 |
| [GB-005](#gb-005) | GBT | Thin-walled distortion modes are wrong, unordered or fail on a section with very short walls | Fixed | #438 | 0.23.0 |
| [GB-006](#gb-006) | restrained torsion | Since GB-003 the solid section's Benscoter stiffness couples the twist rate with the warping deviation (0.4 GJ on an isotropic I-beam) | Fixed | #208 | 0.21.0 |
| [GB-007](#gb-007) | GBT | The 2D section's distortional modes were Ritz approximations on a curved section (3e-5) and changed sign from run to run | Fixed | #346 | 0.22.0 |
| [GB-008](#gb-008) | GBT | The GBT section of walls offset from their lines was too stiff in shear (1.3 times on an aerofoil with thick caps) | Fixed | #413 | 0.22.0 |
| [GB-009](#gb-009) | GBT | A tapered GBT section with `junctions="faces"` failed where a wall is a sliver at a neighbouring station | Fixed | #426 | 0.22.0 |
| [GB-010](#gb-010) | GBT | GBT walls left out their bending where the twist rate changes along the beam (4.4 % too much twist on a box with thick caps) | Fixed | #453 | 0.23.0 |
| [GB-011](#gb-011) | restrained torsion | The thin-walled Benscoter stiffness and warping inertia left out the bending of the walls (0.60 of the solid section with 70 mm caps inside their lines) | Fixed | #467 | 0.24.0 |
| [GB-012](#gb-012) | GBT | `align_gbt_pair` turned a section's GBT modes by an orthogonal matrix, which is inexact for modes of unequal size | Fixed | #490 | 0.25.0 |
| [GB-013](#gb-013) | GBT | Thin-walled GBT modes miss the slowest end effect of a section with several cells (the cells racking against each other), without a warning | Open | – | – |
| [GB-014](#gb-014) | GBT, restrained torsion | With `junctions="faces"` the warping shear and GBT shear stiffnesses grow with the number of elements | Fixed | #541 | – |
| [GB-015](#gb-015) | restrained torsion | The warping shear stiffness is too small where a wall's laminate is offset from its line (25 % with 70 mm caps inside their lines) | Fixed | #549 | – |
| [GB-017](#gb-017) | restrained torsion | The Benscoter couplings of the warping deviation with the beam strains depend on where a wall's line is drawn | Fixed | #541, #549 | – |
| [GB-018](#gb-018) | cross-section modes | The number of thin-walled warping fields depends on where the axes are; a slit tube lacks one | Fixed | #549 | – |
| [GB-019](#gb-019) | cross-section modes | GBT end effects of an L or a triangle with angled plies are up to hundreds of metres long and depend on the direction of the axes | Fixed | #549 | – |
| [CF-001](#cf-001) | closed forms | `i_section_properties` and `channel_properties` mixed the axes; `rectangle_properties` J_t used max·min³ the wrong way round | Fixed | #59 | 0.9.0 |
| [DS-001](#ds-001) | documentation site | The docs build failed on unresolved references in the thermal and moisture docstrings | Fixed | #222 | 0.21.0 |
| [DC-001](#dc-001) | docs | `SectionAnalysisDerivative` said its angle derivatives were per radian; they are per degree | Fixed | this site | 0.11.0 |
| [DC-002](#dc-002) | docs | `PrecompResult.x_sc, y_sc` read as PreComp's shear centre; WISDEM returns its first-pass tension centre | Fixed | #167 | 0.20.0 |
| [EX-001](#ex-001) | examples, tests | `run_all.py` and the import-boundary test read sources in the locale encoding and failed on Windows | Fixed | #142 | 0.19.0 |
| [EX-002](#ex-002) | examples | Example 44's 1 % bound on the known #155 butt-joint error failed on CI from platform round-off | Fixed | #167 | 0.20.0 |
| [EX-003](#ex-003) | examples, tests | Example 50 fails on Windows: its check report and the example test use the cp1252 locale encoding | Fixed | #257 | 0.22.0 |

Areas: `SA` section analysis and the contract, `TW` thin-walled engine, `SM` solid engine
and meshes, `GB` GBT and restrained torsion, `CF` closed forms, `ST` strength and
derivatives, `EX` examples and benchmarks, `DC` documentation, `PK` packaging and releases.

## Section analysis (SA)

### SA-001

**Status:** Fixed in 0.6.1.

**Symptom.** A section built by `SectionAnalysis.from_isotropic` with a shear centre away
from the centroid twisted under a shear force through that centre.

**Root cause.** The shear centre was recorded but the stiffness about the centroid did not
carry the shear–twist coupling it implies.

**Fix.** With the shear strains at the shear centre, the centroid stiffness gets
$D_{46} = -z_{sc}\,kGA$, $D_{56} = y_{sc}\,kGA$ and $D_{66} = GJ_t + kGA\,(y_{sc}^2 + z_{sc}^2)$.

**Verification.** On a thin-walled channel the block matches the thin-walled model's to
$10^{-9}$, and `from_matrices` recovers the centre (`tests/test_isotropic_sections.py`).

### SA-002

**Status:** Fixed (#311, #312).

**Symptom.** `with_taper(t).with_taper(t)` held twice the taper's 6 x 6, and
`with_pretwist(k1).with_pretwist(k2)` held the coupling of $k_1 + k_2$ plus
$2 k_1 k_2 \int E r^4\,dA$ in the twist stiffness, with no error. Found by the 12 Dec 2026
review of #241, where `with_curvature` had the same gap.

**Root cause.** The modifiers add to the stiffnesses of the section they are given and
nothing on the result said a modifier had been applied (`tapered` was set but not checked).

**Fix.** New optional field `pretwist` (contract 3.14) records the rate `with_pretwist`
applied; `with_pretwist` refuses a section that carries it and `with_taper` a section that is
`tapered`, as `with_curvature` refuses one that carries `curvature`.

**Verification.** `tests/test_station_modifiers_applied_once.py`: the field is set and kept
through the other modifiers, second calls are refused, and one call of each still composes.

### SA-003

**Status:** Fixed (#430, #434).

**Symptom.** `principal_axes_from_mass`, and with it `SectionAnalysis.principal_axes()`,
`principal_angle` and both engines' `principal_axes`, gave the right moments with the wrong
angle: 90° off for a section aligned with its axes, and an axis tilted the wrong way otherwise.
Only an axis at ±45° was right.

**Evidence.** The larger moment of a thin strip lying 20° from X toward Y is about the axis at
−70°, across the strip. The function returned −20°, neither along the strip nor across it.
Example 12 drew both principal axes of its box from the same slip, 1.4° and 10.5° from their
places once the 90° is taken off, and its closed form repeated it.

**Root cause.** `principal_axes_from_moments(ixx, iyy, ixy)` takes the moment about the first
axis first (`ixx = ∫ y²`). `principal_axes_from_mass` passed `∫ ρ X²` there, which is the moment
about Y. The tests used sections at 45° or on their axes, or compared the function with itself.

**Fix.** The two moments change places in both frames, and in example 12.

**Verification.** `tests/test_reduced_section_from_integrals.py`: strips at seven angles in both
frames, off the origin. `tests/test_thin_walled_section_analysis.py`: the moment about the
returned axis of an unequal angle section is the larger one. Example 12's closed form is now an
eigenvector of the weighted walls' moments.

## Thin-walled engine (TW)

### TW-001

**Status:** Fixed in 0.8.1 (#50).

**Symptom.** A blade cut at its tip failed, and walls took names such as
`skin_suction_surface:bay_0`.

**Root cause.** `ThinWalledSection.from_blade_mesh` refused elements lying in the section
plane (ribs, a tip closure) and named each wall after its longest element set, which was a
layer label.

**Fix.** In-plane elements are skipped; walls take the kernel's region names.

### TW-003

**Status:** Fixed 2026-12-16 ([#305](https://github.com/samhughes-fea/anisotropic-section-model/issues/305), [#306](https://github.com/samhughes-fea/anisotropic-section-model/pull/306)); found by the 2026-12-12 review of #249.

**Symptom.** A `ThroughThicknessProfile` whose eigenstrain has `33`, `23` or `13` parts gave
the same thin-walled result as one without them, and said nothing.

**Root cause.** LCM's in-plane free-strain polynomial keeps rows `11`, `22`, `12` (turned to
the wall axes): a wall is a plane-stress laminate, where the through-thickness parts strain
the ply freely and change no in-plane stress. Leaving them out is right for that model, but
it was silent.

**Fix.** The thin-walled engine warns (`RuntimeWarning`) when a profile carries them, naming
the solid engine (a section meshed through its plies) as the model that keeps them; R14
section 3b says so.

**Verification.** `tests/test_general_free_strains.py::test_the_thin_walls_say_they_leave_out_through_thickness_eigenstrains`:
the warning, and the free strains equal those of the in-plane parts alone to 1e-12. It fails
before the fix.

### TW-012

**Status:** Fixed in #548, found 2026-12-29 ([#547](https://github.com/samhughes-fea/anisotropic-section-model/issues/547)).

**Affected versions.** 0.22.0, the first with the option, to 0.25.0, all run; `WallMesh.from_thin_walled(junctions="faces")` from
0.24.0, its first. No default uses the option.

**Symptom.** Where two walls meet at a corner, one with its mid-plane on its reference line and one off it, the shear and torsional
stiffnesses are wrong, without a warning. Moving the first wall by one nanometre gives the right ones. A one-cell box, 1 m by 0.2 m,
with 30 mm caps drawn on their outer faces and 10 mm webs on their mid-lines, against the 2D section:

| | flapwise shear stiffness | torsional stiffness |
|---|---|---|
| thin-walled, before | +32.8 % | +18.2 % |
| `WallMesh`, before | -8.4 % | -3.1 % |
| both, fixed | -0.5 % | +0.2 % |

The error grows as the box gets shallower beside the caps' thickness: 4 % in both on a box of 0.66 m with the same caps. Axial and
bending stiffnesses and mass are right to 0.2 %.

On a section without symmetry `CrossSectionModes` also loses the two sideways shifts: `n_rigid` is 1 in place of 3, and the shifts
come back as two distortion modes without stiffness, ahead of the real ones.

**Evidence.** The script in #547.

**Root cause.** The two walls of a corner end where their mid-planes meet and hang from that point along their normals, by the height
`WallEnd.rise` of the point over their reference lines. The code took `rise == 0` to mean that the end is not at a corner, and hung a
centred wall from the section point. The other wall hung from the right point, so the joint had two places, and a rigid turn of the
section strained it.

**Fix.** `WallEnd.corner` says that the end is at a corner; no rule reads it off `rise` any more (R2 section 3.11).
`CrossSectionModes` refuses a section that cannot shift sideways without straining its walls, where it left the shift out.

**Stored results.** None: no example or benchmark of this repository uses the option.

**Why the tests missed it.** The boxes at which two walls meet in a corner had one laminate all round, so both walls were off their
lines or neither was.

**Similar code.** The same reading of `rise` was in the walls' shear flow across an arm, in the wall mesh, in the rule for crowded
joints and in the comparison of a tapered beam's stations. All five read `corner` now. The 2D mesh does not use these ends.

**Regression tests.** `tests/test_thin_walled_junctions.py::test_a_corner_of_a_centred_wall_and_one_off_its_line`,
`::test_gbt_keeps_both_rigid_shifts_of_a_box_without_symmetry` and `::test_gbt_refuses_walls_that_do_not_meet`, and
`tests/test_wall_mesh_faces.py::test_a_corner_of_a_centred_wall_and_one_off_its_line`.

### TW-010

**Status:** Fixed in #534, found 2026-12-29 ([#538](https://github.com/samhughes-fea/anisotropic-section-model/issues/538)) by the check of #534.

**Affected versions.** 0.22.0, the first with the option, to 0.25.0, all run. No default uses the option.

**Symptom.** With `junctions="faces"` a web that stands where the wall under it changes laminate, at the edge of a spar cap, was
cut back to the inner face of the thicker laminate. Such a web has the cap on one side only and runs on beside it to the skin. On a made-up
section (NACA 0024, 2 m chord, 6 mm skin, 25 mm caps, 6 mm webs at the caps' edges) the webs lost 28 mm at each end in place of 3 mm.
Shear-deformable walls against the geometry kernel's 2D section:

| | flapwise shear stiffness | torsional stiffness | mass |
|---|---|---|---|
| `"points"` | -8.9 % | -3.6 % | +0.28 % |
| `"faces"`, before | -18.4 % | -6.9 % | -0.91 % |
| `"faces"`, fixed | -8.1 % | -3.3 % | +0.15 % |

The rest of the shear error is the web's bond to the side of the cap, which walls on mid-lines do not have.

**Evidence.** The script in #538.

**Root cause.** Where the two walls under a web differ, the rule took the thicker one to lie under the foot. The web's mid-line is at
the change of laminate, so half of it at most has the thicker one below it. Its end also hung from the normal of whichever wall it
leans towards, here the 6 mm skin. On walls drawn as a blade section's are, [TW-009](#tw-009) hid it: nothing was cut.

**Fix.** Where the two walls differ in thickness, the web ends at the nearer of their two faces (`junctions._joint`, R2 section 3.11).

**Stored results.** None: no example or benchmark of this repository uses the option.

**Why the tests missed it.** Every test with webs had one laminate on both sides of a foot.

**Similar code.** `SectionMesh.from_thin_walled` also runs the thicker wall under the web. There it is a choice of where the material is,
with nothing counted twice or left out, and it is the mesh's default, so it is left as it is.

**Regression tests.** `tests/test_walls_in_pieces.py::test_a_web_at_the_edge_of_a_cap_runs_beside_it_to_the_skin`.

### TW-009

**Status:** Fixed in #534, found 2026-12-28 ([#526](https://github.com/samhughes-fea/anisotropic-section-model/issues/526)).

**Affected versions.** 0.22.0, the first with the option, to 0.25.0; `WallMesh.from_thin_walled(junctions="faces")` from
0.24.0, its first. No default uses the option.

**Symptom.** `junctions="faces"` ends a web at the face of the wall it stands on. Where the web was drawn in short
straight pieces it did nothing, and said nothing: the section was that of `junctions="points"`, with the webs' feet
counted twice. A box of 1.4 m by 0.66 m with 70 mm caps and two upright 20 mm webs, every wall in `n` equal pieces:

| `n` | mass [kg/m] | flapwise shear stiffness [N] | torsional stiffness [N m^2] |
|---|---|---|---|
| 1 to 7 | 353.12 | 2.516e8 | 6.196e7 |
| 8 and more, before | 363.76 (+3.0 %) | 2.154e8 (-14 %) | 5.578e7 (-10 %) |
| 8 and more, fixed | 353.12 | 2.516e8 | 6.196e7 |

With webs that lean 0.25 m each way the errors were +3.7 %, -18 % and -12 %. Shear-deformable walls had 19 % too little
flapwise shear stiffness.

Two more cases had the same cause. Where only the cap was in short pieces, a leaning web was cut and the mass was right, but its foot was put
in the wrong place: with 30 mm caps in 33 pieces or more the flapwise shear stiffness was 3.8 % low with thin walls and 1.8 % with
shear-deformable ones. And a web on a tight bend, whose own short pieces have no room to end on the bisectors of their turns, was not cut either. Nor was a corner whose wall
turns a little within the depth of the cut, as a blunt trailing edge does: a box of 1.0 m by 0.1 m with 30 mm walls was 2.9 % too heavy and 7.5 % too stiff edgewise.

**Evidence.** The script in #526, on public made-up numbers. Reported from a use of the option on finely drawn sections.

**Root cause.** A joint is left as it is where a wall would keep less than a fifth of its length
(`junctions._crowded`). The length was that of the drawn piece at the joint, not of the web. A cut deeper than the
piece could not be made at all, since each piece was cut on its own. The foot of a web that leans was looked for on the one
piece of cap at the joint too, and fell back to the section point beyond it.

**Fix.** Pieces of one laminate that run on, each within 30° of the one before, are one wall, and it is that wall that needs the room
(R2 section 3.11). The points between its pieces slide along it onto its own material, and a foot is found
along the pieces under it (`junctions.trimmed_walls`). Where a wall really has no room the joint is still left as it
is, now with a `UserWarning` that names the section points. Where it is only the bend of the two walls that carry on that has no room, a web there still
ends at their face. What remains uncut: a wall that
keeps less than a fifth of its whole length, one that turns by more than 30° within the depth of the cut, and three or more walls with no two that
carry on, or two walls within about 17° of each other. The last kind gave no warning at first; since #541 it does, with no result moved, and since #549 only where the two walls' overlap is at least 0.1 % of the walls' area. A warning and not an error, because sections with such a joint
have been solved so far, and the rest of the section is trimmed. Sections whose joints all had room keep their results
bit for bit.

**Stored results.** None in this repository: no example or benchmark uses the option, and of its tests only two hit the fault, on a joint
that really has no room (`tests/test_gbt_taper.py`, a sliver of a wall). Their results do not change. tidalshell checked its stored blade beams. No result it is judged on is affected; stored
beams that use `junctions="faces"` without section distortion are, and will be solved again after the fix.

**Why the tests missed it.** Every test section had one piece per wall. The test with more elements along a wall used `n_sub`,
which divides a wall inside the analysis.

**Similar code.** `SectionMesh.from_thin_walled` has the same rule and the same fault, [SM-033](#sm-033). The other rules that
compare with a wall's length were read too: the fold of a curved wall's face (`solid.wall_mesh._folds`) is about
each piece by nature, and the least element of the GBT frame is measured against the section. The new test also showed
[GB-014](#gb-014).

**Regression tests.** `tests/test_walls_in_pieces.py`: 2 to 33 pieces per wall against one, for mass, stiffness, warping, stresses,
layup derivatives, curved beams, GBT modes and shear-deformable walls.

### TW-008

**Status:** Fixed 2026-12-27 ([#500](https://github.com/samhughes-fea/anisotropic-section-model/issues/500), [#501](https://github.com/samhughes-fea/anisotropic-section-model/pull/501)).

**Symptom.** Inside a wall far shorter than it is thick, with every `wall_bending`. On an aerofoil section of 1 m chord
with a 4 mm skin the thickness derivative of `sigma_33` was wrong from a wall of 1e-4 m, and larger than the
in-plane one from 1e-6 m. `sigma_33` itself was 1.3 kPa instead of 6 Pa at 1e-6 m and 1.6 GPa at
5e-9 m, where `tau_sn` was wrong too. The in-plane stresses, their derivatives and the walls beside it were right.

**Root cause.** The wall strains are differences over the wall's length, and `sigma_nn` takes two more rates along it.
`wall_point_stress_derivative` still took them from the stencil 0.001 of the wall wide that [TW-005](#tw-005)
replaced for the stresses. Below about 1e-6 m the strains' round-off is all that is left of the rates, however
they are taken.

**Fix.** The derivative takes its rates from the same polynomial as the stress. The strains of an element shorter than 1e-3 of
the wall's thickness are taken as linear along it, and of one shorter than 2e-5 as uniform (`stress_recovery._field_rates`,
R7 section 3.5). What that leaves out was at most 4e-5 of the in-plane stress in `sigma_33` and 3e-3 in the transverse shears on
that section.

**Regression tests.** `tests/test_thin_walled_tiny_walls.py::test_through_thickness_stresses_inside_a_tiny_wall` fails before the fix.

### TW-007

**Status:** Fixed 2026-12-27 ([#498](https://github.com/samhughes-fea/anisotropic-section-model/issues/498), [#499](https://github.com/samhughes-fea/anisotropic-section-model/pull/499)).

**Symptom.** A 1 m round cut of the geometry kernel with two walls of 5.2e-9 m had an `EA` of 2.21e6 N with
`wall_bending="deformable"`, the default, and 4.83e8 N with the rigid options. No warning. The strains go
wrong before the stiffness: with a wall of 1e-6 of the chord beside the trailing edge of an aerofoil section,
the stiffness was within 0.05 % while the skin's strains were 6 % off and the web's 54 %. With
`initial_curvature`, whatever `wall_bending`, the stiffness was 1.5 % off from a wall of 1e-5 of the section.

**Root cause.** Round-off. The section moves in its plane as a frame, and a frame element's bending stiffness
grows as `1 / length^3`. On the unknowns its ends share with longer walls it swamped their stiffness. The
solver only looked for a singular matrix. The frame came with #382 (0.22.0), and with the curved
sections' ring before that.

**Fix.** The far end of an element shorter than 1e-3 of the section takes as unknowns its movement relative to
the near end carried rigidly (`thin_walled.in_plane.FrameNodes`, R2 (R2.17a)), so nothing large stands on a
shared unknown. The curved section's system is also scaled before it is factored. Sections without such walls keep
their results to round-off.

The through-thickness stresses inside such a wall are [TW-008](#tw-008).

**Regression tests.** `tests/test_thin_walled_tiny_walls.py`; all but its check of the 2D section fail before the fix.

### TW-006

**Status:** Fixed 2026-12-24 ([#385](https://github.com/samhughes-fea/anisotropic-section-model/issues/385), [#386](https://github.com/samhughes-fea/anisotropic-section-model/pull/386)).

**Symptom.** A beam model of a blade with one detailed section per element ran out of memory on a
16 GB computer once the standard section became the deformable one. A section of 81 walls held
263 MB, where the rigid section held 34 MB.

**Root cause.** `ThinWalledSectionAnalysis` kept its matrices dense, although a wall element couples
only its own nodes. The deformable section has three times the unknowns, so nine times the memory.

**Fix.** The matrices are assembled and kept sparse. That section now holds 14 MB, and the rigid one 6 MB.
Results are the same to round-off.

**Verification.** `tests/test_deformable_section.py::test_a_section_of_thousands_of_unknowns_keeps_little_memory`
fails before the fix.

### TW-005

**Status:** Fixed 2026-12-24 ([#383](https://github.com/samhughes-fea/anisotropic-section-model/issues/383), [#384](https://github.com/samhughes-fea/anisotropic-section-model/pull/384)).

**Symptom.** In a wall 0.04 mm long and 31 mm thick on a blade section, `SaintVenantRecovery` of the
deformable section gave a through-thickness stress `sigma_nn` of 3 × 10¹¹ Pa, and a ply check
there an exposure in the thousands. `tau_sn` in that wall was wrong too. Stiffness and in-plane stresses
were right.

**Root cause.** `kappa_ss` was evaluated from the wall ends' absolute movement in the plane, so the
round-off of the rigid part was divided by the square of the wall's length. The `s` rates then came
from a stencil 0.001 of the wall wide, and the second rate divided that round-off by the square of
the step.

**Fix.** The rigid movement of the wall's first end is taken off before the strains are evaluated
(`_GaussPoint.warping_strains`), and the `s` rates are those of the polynomial through points over
the whole wall element, which is exact for the element's fields (`stress_recovery._field_rates`).
On the blade section `sigma_nn` in that wall is now 8 Pa.

**Verification.** `tests/test_deformable_section.py::test_a_wall_far_shorter_than_it_is_thick_keeps_its_through_thickness_stress`
fails before the fix.

### TW-004

**Status:** Fixed 2026-12-24 ([#382](https://github.com/samhughes-fea/anisotropic-section-model/pull/382)).

**Symptom.** `hygrothermal_derivative` gave a wrong shear strain rate for a ply thickness under a
load linear over the section (up to 27 % of the largest component), on Windows only. Every other
component was right.

**Root cause.** The rate of the warping constraint was built from a second singular value
decomposition of a matrix summed in another order. A round-off difference can turn the sign of a
singular vector, and the rate then belonged to another basis than the constraint itself.

**Fix.** The section keeps the transformation of its constraint's basis, and the rate uses it.

**Verification.** `tests/test_thin_walled_derivatives.py::test_thermal_derivative_whatever_the_signs_of_the_singular_vectors`
turns the signs at random and fails before the fix with the numbers seen on Windows.

### TW-002

**Status:** Fixed 2026-12-16 ([#303](https://github.com/samhughes-fea/anisotropic-section-model/issues/303), [#304](https://github.com/samhughes-fea/anisotropic-section-model/pull/304)); found by the 2026-12-12 review of #243.

**Symptom.** `ThinWalledSection.from_section_jet` accepted a jet probed with
`plane="normal"` and returned it as a section in frame B.

**Root cause.** The kernel's normal-plane jet has its points in the plane's own
rotation-minimising basis, measured from the axis point (kernel decision 0044); only the
`"z"` plane's points are blade-frame `x, y`. The reader checked the jet's version, not its
plane, so on a prebent or swept blade the section's axes and origin were wrong.

**Fix.** A jet whose `plane` is not `"z"` is refused with a message naming the plane. The
test module no longer skips when the kernel lacks `probe` (the pinned kernel has it).

**Verification.** `tests/test_section_from_jet.py::test_a_jet_on_the_normal_plane_is_refused`
fails before the fix.

## Solid engine and meshes (SM)

### SM-001

**Status:** Fixed in 0.8.1 (#50).

**Symptom.** A spar cap stacked on a skin sat too far out in the 2D mesh.

**Root cause.** `SectionMesh.from_thin_walled` centred every stack on the mid-line,
ignoring the laminate's `offset`.

**Fix.** The plies are meshed from `offset - h/2` to `offset + h/2` along the wall normal.

### SM-002

**Status:** Fixed (#184), found 2026-12-09 ([#150](https://github.com/samhughes-fea/anisotropic-section-model/issues/150)).

**Symptom.** `SolidSectionAnalysis(taper_rates=)` (R9 section 3.5) has the plane-stress
strain energy of a homogeneous tapered strip to $2\times10^{-7}$, but on a strip with stiff
faces (10 % of the depth each) and a softer core it misses the energy of an interior slab by
4 % (core modulus 0.5 of the faces') to 6 % (0.1 and 0.01) of the change the taper makes.

**Evidence.** Worked example 42 against a plane-stress Q8 model of the whole cantilever. The
gap does not change when either mesh is refined twice over or the slab is shortened, the
same strips without taper match to $5\times10^{-5}$, and it scales linearly with the taper, so it is a
first-order term the solved section leaves out, not the second-order terms R9.6 drops.

**Root cause.** `SolidSectionAnalysis._solution` took the prismatic branch whenever the
section had no initial curvature, so `_tapered_solution` (R9.7: the rates of the operators
along the beam and the change $\mathbf{G}_x$ of the section's own warping) was never called.
A tapered section was solved as a prismatic one with only the warping's drift and the
fibre tilt, which happens to be exact on a homogeneous strip. `_tapered_solution` also
carried the rate $\partial_x\mathbf{M}_x\,\mathbf{g}'$ with the wrong sign.

**Fix.** A section with `taper_rates` takes `_tapered_solution`, with the sign of
$\partial_x\mathbf{M}_x$ as (R9.7) has it. The layered strips now have the plane-stress
energy to $2\times10^{-7}$ (core 0.5) and $5\times10^{-6}$ (core 0.1); on a core of 0.01
they miss 0.6 % of the taper's effect, which grows as the square of the taper (second
order). The solved coupling on thin boxes moves from 0 to 11 % below Resal's to 0.4 to 19 %
above; a shell model of a tapered box is still to settle which is right there.

**Verification.** `test_tapered_layered_strip_has_the_plane_stress_energy` (fails before the
fix) and the box test of `tests/test_solid_taper_solved.py`; worked example 42 checks the
layered strips to $10^{-5}$ (under 1 % of the taper's effect on the softest core), 46 of 46.

### SM-003

**Status:** Fixed (#182), found 2026-12-09 ([#155](https://github.com/samhughes-fea/anisotropic-section-model/issues/155)).

**Symptom.** On a box meshed by `SectionMesh.from_thin_walled` whose walls differ in
thickness (butt-jointed corners), `solid_section_derivative` for the thickness of an outer
ply of a flange or a web differs from the rebuilt section by up to 0.3 % in the 6 × 6
stiffness and 0.9 % in the second-order terms, and the mass rate is 0.1 kg/m² short (650.3
against 650.4). Angles, and the flange's middle ply, match to 1e-9.

**Evidence.** Worked example 44. The error does not fall as the mesh is refined along the
walls; the mass error halves with two rows per ply. At the butt joint the web's end-edge
node on its mid-line coincides with the flange's outer corner node and they merge; the
derivative moves the merged node at the mean of the two walls' rates (`_merged_velocity`),
while the rebuilt mesh splits them (one more node) and ties the web's node into the flange.

**Root cause.** `_merge_nodes` merged every pair of coincident nodes, including nodes of
different walls that coincide only for the current ply thicknesses. A thickness change moves
them apart, so the rebuilt mesh has one node more than the mesh the derivative works on.
The same happened at T-junctions, where the web's mid-line end node merged with the flange's
mid-line node (2e-4 in the mass rate on the two-cell box of
`tests/test_solid_layup_sensitivity.py`, which compared against moved, not rebuilt, meshes
and so did not see it). Where such a node, once kept apart and tied, sits on a ply interface
of the master strip, it passes into one element or the other as the thickness changes, and
the tie weights have a kink there.

**Fix.** `from_thin_walled` merges two coincident nodes of different walls only if they
move together for every ply thickness (mitred corners keep their shared nodes); the other
node is tied into the master strip, as in the rebuilt mesh. The tie's natural-coordinate
rate at a node or edge two master elements share is the mean of its two one-sided rates,
which is what a central difference of rebuilt sections gives. The section's values do not
change (a node tied onto a coincident node moves with it).

**Verification.** `test_ply_thickness_derivatives_at_butt_joints_match_the_rebuilt_section`
(the issue's box, fails before the fix at 1.2e-3 and passes at 3e-7) and
`test_ply_thickness_derivatives_through_tied_junctions`, now against rebuilt sections.
Worked example 44 checks every thickness derivative to 1e-5 (1e-4 for the second-order
terms) and the mass rate to ρ times the meshed flange length, 69 of 69 checks.

### SM-004

**Status:** Fixed (#223), found 2026-12-10 ([#187](https://github.com/samhughes-fea/anisotropic-section-model/issues/187)).

**Symptom.** `SectionMesh.from_thin_walled` folds elements at a blunt trailing edge. On a
blade cut by the geometry kernel, the skin mid-line turns sharply within a length much
shorter than the stack there (trailing-edge reinforcement and skin). The straight mitred
strips fold their inner faces over each other, and the 2D solid section can't be built.

**Evidence.** Found by a section benchmark on a reference blade. Refining the mesh does not
help. `solid.from_geometry.section_mesh_from_cut` fills the trailing-edge wedge, but it binds
one laminate per wall, so it can't carry a windIO layup. Reproduced on main at two
stations: the inverted elements are on walls much shorter than the stack is thick, beside the
corners of the blunt face. A box with one corner rounded to 3 mm under a 12 mm stack shows it too.

**Root cause.** On a run of mitred walls the stack's faces and ply interfaces are offset
curves of the mid-line, and each strip ends on the bisector of its corner. Where the stack
reaches deeper than the mid-line's radius of turn, neighbouring bisectors cross inside the
stack: the offset curve on the inner side runs backwards over a short wall and loops back on
itself, so that wall's strip inverts and its neighbours overlap. The mitre assumes the stack
is thin next to the turn.

**Fix.** `from_thin_walled` finds, for each run of mitred walls, the offset edges that run
backwards at the stack's deepest rows and collapses them as an offset does (the two
neighbouring edges meet where their lines cross; repeated until no edge runs backwards,
`_trim_local_loops`). The section points between the last bisectors that do not cross keep
their walls, but on every row of the stack their nodes are spread along that row's trimmed
offset in proportion to their arc length on the mid-line (`_TurnFill`). The walls on either
side are meshed as before and share their mitred end nodes with the turn, so the turn is
covered once, with no ties. Node velocities in the turn are central differences of the same
placement. Two parts of a run that close on each other with no backward edge between them
are left as they were, and a fold that would reach the butt-jointed end of an open run is
refused with the walls named.

**Verification.** `tests/test_solid_section_mesh.py`: a box with one corner rounded to 3 mm
under a 12 mm stack meshes (it inverted before), and its area converges from below to the
exact band's (−0.6 %, −0.2 %, −0.06 % at 2, 4 and 8 elements a wall: straight element edges
cut the inner face's corner), never above it as an overlap would; the walls away from the
turn keep their nodes; the turn's node velocities match the mesh rebuilt with a ply changed;
an open run folding at its end is refused. The blade sections that
failed now mesh at both refinements tried. On one of them the flapwise shear GA_X still
differs from the thin-walled section's, which is not the filled turn (SM-008).

### SM-005

**Status:** Fixed (#224), found 2026-12-10 ([#188](https://github.com/samhughes-fea/anisotropic-section-model/issues/188)).

**Symptom.** `solid.from_geometry.section_mesh_from_cut` returns a Q8 element (element 3) with a
non-positive Jacobian at its quadrature points on a blade's tip section, whose blunt trailing edge
is very short. The section can't be solved on that mesh.

**Evidence.** Found by a section benchmark's same-mesh check on a reference blade, which ran at
the blade's other stations. The element's corner areas are all positive. Reproduced on main at
three element sizes: the inverted element is always a skin element
beside the trailing-edge station, here the first suction-side one, in the innermost ply.

**Root cause.** Not the mid-side placement as first thought, but the trailing-edge column's
direction. Every skin column runs along the loop's outward normal, taken from a tangent
stencil a quarter of an element wide either side. The trailing-edge station lies on the
loop's corner, so its stencil straddles the corner. At the tip the trailing edge is a blunt
face shorter than the stencil, and the stencil's normal tilts
towards the pressure side, past the chord of the suction-side element: that element's
column at the trailing edge runs back along the element instead of across it, so its
through-thickness direction reverses along it and the Jacobian changes sign. Elsewhere the
stencil sits on a smooth part of the loop.

**Fix.** The trailing-edge column takes the bisector of the two skin elements that meet
there, the mitre of their chords' outward normals (`_bisector`), which lies inside the wedge
they enclose. Its trailing-edge depth scale and its thickness velocities use the same
direction. Every other column is unchanged.

**Verification.** `tests/test_solid_cut_trailing_edge.py` meshes a skin wedge with a 1 mm
blunt trailing edge at 0.5 and 1 % of chord; on main the 1 % mesh has an inverted element
next to the trailing edge, now every Jacobian is positive, and the bisector lies outside both
chords. The blade section that failed now meshes at every size tried.

### SM-006

**Status:** Fixed (#193), found 2026-12-10 ([#189](https://github.com/samhughes-fea/anisotropic-section-model/issues/189)).

**Symptom.** `external.becas.write_becas` writes a `SectionMesh` with ties (`mesh.ties`) as if it
had none. BECAS's input has no ties, so BECAS solves a mesh whose tied walls have come apart,
and no warning says so.

**Evidence.** Found by a section benchmark on a reference blade. `SectionMesh.from_thin_walled`
ties nodes at every butt joint and web foot, so every section with webs has some. On untied
meshes BECAS and ASM agree to round-off ([V2](../v/V2_becas_same_mesh.md)).

**Root cause.** `write_becas` wrote nodes, elements and materials only; it never looked at
`mesh.ties`. A tied node is a node of its own wall that lies on another wall's edge, so the
mesh is not conforming without the tie, and BECAS's input has no way to carry one.

**Fix.** `write_becas` refuses a mesh with ties: it raises `ValueError` with the number of
tied nodes and the first ten of them, before it writes any file. A tied node generally sits
part-way along its master's edge, so merging it into the master would not give a
conforming mesh. To compare with BECAS, mesh the section conformingly, such as with
`solid.from_geometry.section_mesh_from_cut`.

**Verification.** `tests/test_becas_writer.py` writes an untied two-element mesh and reads it
back, and checks that the same mesh with two tied nodes is refused, naming them, with no file
written (it failed before the fix). The same-mesh BECAS tests are unchanged.

### SM-007

**Status:** Fixed (#194), found 2026-12-10 ([#192](https://github.com/samhughes-fea/anisotropic-section-model/issues/192)).

**Symptom.** `SolidSectionAnalysis` with `initial_curvature` stops in `_curved_solution` with a
SuperLU "invalid arguments" error or a `MemoryError` on blade sections that the straight solve
handles in seconds. The curved solve builds the six load cases as one Kronecker system, six
times the size of the saddle matrix, and factors it with `splu`; its fill-in runs out of memory.

**Evidence.** Found by a section benchmark on a reference blade. Pretwist with prebend failed on
the coarsest mesh, pretwist alone on some sections, and nothing solved on the next finer mesh.
So the solved pretwist value on a blade section cannot be mesh-converged.

**Root cause.** The six load cases couple through the rate map `T` of the initial rates,
`S X - N1 X T - N2 X T^2 = J`. `_curved_solution` wrote this as one sparse system
`I x S - T^T x N1 - (T^2)^T x N2` and factored it whole. The coupling blocks join the six
copies of the saddle matrix, so the factor's fill-in is far more than six times that of
`S`. The tapered solve (`_tapered_solution`) built the same Kronecker system with the
straight rate map and had the same growth.

**Fix.** `_solve_rate_system` puts `T` in complex Schur form, `T = Q U Q^H` (Bartels and
Stewart). With `Y = X Q` the system is triangular in the columns, so column `j` solves
`(S - u_jj N1 - (U^2)_jj N2) y_j` with the earlier columns on the right-hand side. Only
matrices the size of `S` are factored, one at a time: once for the straight rate map of a
tapered section, up to six times (complex where the shift is) for curved rates. This is a
direct solve, not an iteration. The curved and tapered solves both use it.

**Verification.** On a 3,200-element Q8 strip with all three rates, peak memory falls from
3.0 GB to 0.8 GB and the time from 44 s to 28 s. The stiffness agrees with the Kronecker solve
to 1e-13 (curved) and 1e-15 (tapered). `tests/test_solid_initial_curvature.py` checks that
neither solve factors a matrix larger than the saddle matrix, and that the result matches
the Kronecker solve on a small mesh (it failed before the fix); the curvature and taper
tests pass unchanged. The blade stations of the benchmark are still to be re-run with the
fix.

### SM-008

**Status:** Open, found 2026-12-11 ([#228](https://github.com/samhughes-fea/anisotropic-section-model/issues/228)).

**Symptom.** On one outboard section of a reference blade, with thick caps and a layup per
segment, the solid section's flapwise shear stiffness GA_X (frame B, `K[0, 0]`) is well above
the thin-walled section's on the same segments and stacks, and the gap grows with refinement
rather than closing. The other diagonal terms agree, and so does GA_X at the blade's other
stations. The box in the first update below shows the same effect without the blade.

**Evidence.** Found by a section benchmark while fixing SM-004. It isn't SM-004's
trailing-edge fill: with the trailing-edge layers given a foam's stiffness in both models
the ratio does not change. GA_X is much smaller than GA_Y here, so the term may be sensitive
to a local detail.

**Root cause.** Not known yet. Candidates are the web feet and cap butt joints (tied
nodes) and the thin-walled model's energy shear stiffness at this station.
Expected: the two models agree to the order of t/b, as at the other stations, or the
difference is explained.

**Update 2026-12-25 (#387).** Not the ties (SM-022), and not the caps' eccentricity. The mid-lines
stay on the skin's mid-surface and a cap enters as an offset in its laminate's A, B and D, by design
(geometry kernel decision 0004), and that gives the bending stiffnesses to 0.1 % on a generic box with
70 mm caps. The offset does not reach the webs: their laminate shears over the whole height
between the skins' mid-surfaces, while the solid's webs shear only between the caps' inner
faces. On that box the solid's flapwise shear stiffness is 1 % above the thin-walled one with 4 mm
caps, 5 % with 20 mm and 23 % with 70 mm. With the ties gone the difference is larger,
because the tied webs overlapped the caps. Open: the part of a web inside a cap is still to be
put into the web's constitutive law, with the geometry left as it is.

**Update 2026-12-25 (#388).** `ThinWalledSectionAnalysis(junctions="faces")` does that
([R2](../r/R2_coupled_thin_walled.md) section 3.11): on generic boxes with caps up to 120 mm the
flapwise shear stiffness is within 3.4 % of the solid's. The rest of the difference was the solid
mesh's (SM-023): the thin panels beside the caps, listed first, held the caps' end faces. With the
thicker wall as master the solid no longer moves with its mesh, and on this section the
thin-walled section with `"faces"` agrees with it, while the one with walls run to the section
points is still too soft. Open until `"faces"` is
the default and SM-023 is fixed.

### SM-010

**Status:** Fixed 2026-12-15 ([#275](https://github.com/samhughes-fea/anisotropic-section-model/pull/275)).

**Symptom.** On a curved, twisted or tapered `SolidSectionAnalysis`, `stress_at(element, xi,
eta)` at a quadrature point gave a different 3D state from `point_stresses` at the same
point (by up to 1e8 Pa on a curved strip under unit-order forces).

**Evidence.** `tests/test_hygrothermal_curved.py::test_stress_at_a_quadrature_point_is_point_stresses`,
on a curved strip with and without taper rates.

**Root cause.** `stress_at` built its point without the curvature rates and without the
taper's tilt and drift, so it used the straight prismatic strain operators while the
displacement field came from the curved or tapered solve. It now builds the point as the
analysis's own points are built.

### SM-011

**Status:** Fixed 2026-12-16 ([#297](https://github.com/samhughes-fea/anisotropic-section-model/issues/297), [#299](https://github.com/samhughes-fea/anisotropic-section-model/pull/299)); found by the 2026-12-12 review of #253.

**Symptom.** On a symmetric section, where decaying modes come in pairs that share an
eigenvalue, `HygrothermalEndZone` used fewer modes than it was given: on an isotropic
square meshed 3 x 3 with its whole spectrum (114 modes, 14 repeated pairs) it used 86, and
missed the free and clamped end conditions by 52 % and 64 % instead of round-off; with
`n_modes=12` it used 9. `solid_mode_basis(kind="spectral")` on an orthotropic square lost
the repeated real roots (`lambda = -13.75`, `-17.73`, `-22.41` per metre, each double): its
projected pencil was not singular at them.

**Root cause.** Three places treated an eigenvalue as naming one mode. The end zone skipped
a mode whose `lambda` it had already used; the partners at `-lambda` (`side="end"`, and the
spectral basis) came from inverse iteration on one fixed starting vector, which returns
the same vector for every mode of the eigenspace; and the spectral basis skipped a real
repeated root as the conjugate of itself.

**Fix.** A mode is skipped only if its vector lies in the span of the vectors already used
at that eigenvalue (`mode_basis._in_span`). The partners are the whole eigenspace at
`-lambda`, by block inverse iteration with one starting vector per mode sharing `lambda`
(`mode_basis._eigenspace`), and only a complex root is skipped as a conjugate.

**Verification.** The square's whole spectrum meets both end conditions at either end to
round-off and the end zone keeps 12 independent modes out of 12
(`tests/test_hygrothermal_end_zone.py::test_modes_that_share_an_eigenvalue_are_all_used`);
the orthotropic square's spectral basis is singular at every kept root to the root's
multiplicity (`tests/test_spectral_mode_basis.py::test_a_repeated_eigenvalue_keeps_every_partner`).
Both fail before the fix. Sections without repeated eigenvalues give the same modes.

### SM-012

**Status:** Fixed 2026-12-16 ([#298](https://github.com/samhughes-fea/anisotropic-section-model/issues/298), [#300](https://github.com/samhughes-fea/anisotropic-section-model/pull/300)); found by the 2026-12-12 review of #252.

**Symptom.** On a tapered section whose spectrum has a repeated eigenvalue, the
`SpectralMode` first-order terms came out as arbitrary numbers. A carbon square (4 x 4,
fibres along the beam) has double roots at -13.75 and -17.73 per metre: under a taper that
splits them, `lam_rate` was 0.04 and -0.91 where the moved station gives 0.358 and -0.770,
and `transport` was 2e13 and 4e12; scaled uniformly (similar sections, where every mode
has one transport, 0.025), the two modes of a double root had 0.015 and 0.030.

**Root cause.** `_first_order` assumes a simple eigenvalue. The left vector came from
inverse iteration at `-lambda` on one fixed starting vector, so at a repeated eigenvalue it
was one arbitrary vector of the left eigenspace; the bordered solve for `phi'` was singular,
since the pencil keeps another null vector; and nothing guarded `phi^T A phi` near zero.

**Fix.** The modes of a repeated eigenvalue are treated together by degenerate
perturbation on the eigenspace (R13 section 6e): the rates are the eigenvalues of the
reduced problem and the modes are turned to its eigenvectors, the transport solves the
pencil bordered by every mode of the eigenspace. Where a mode's own first order does not
exist (a defective eigenvalue, coupled shifts, a taper that splits the eigenvalue, for the
transport, or a bilinear norm near zero) its terms are NaN with a `RuntimeWarning`.

**Verification.** `tests/test_section_spectrum_tapered.py::test_a_repeated_eigenvalue_of_similar_sections_has_the_simple_modes_terms`
and `::test_a_repeated_eigenvalue_split_by_the_taper`, both failing before the fix. Simple
eigenvalues are unchanged (the other tapered-spectrum tests, the slow body check included).

### SM-013

**Status:** Open, found 2026-12-15 ([#301](https://github.com/samhughes-fea/anisotropic-section-model/issues/301)).

**Symptom.** On blade cuts (ASM c29f60c, geometry kernel v0.9.12) a tied
junction node does not sit at the point of the master element that its tie weights
interpolate, and the distance is largest where the chord is. The in-plane rigid rotation is
then not a null vector of the in-plane stiffness, and `SectionLoads` refuses most blade meshes
(their residual is above its 1e-8 check). The same ties constrain the 6 x 6; that effect is not
measured.

**Evidence.** The 2026-12-12 review's addendum (2026-12-15), from a section
benchmark on a reference blade; `SectionMesh.ties` against the master elements' shape functions
at the tie coordinates.

**Root cause.** Not established. The tie model is to be deprecated for a conforming mesh
(Sam, 2026-12-15): the geometry kernel's partition-conformal solid mesher (kernel decision
0049). A conforming Q8 mesh of the same strip elements has no ties, and on it BECAS and
OpenSG agree with ASM.

### SM-014

**Status:** Open, found 2026-12-15 ([#301](https://github.com/samhughes-fea/anisotropic-section-model/issues/301)).

**Symptom.** `SectionMesh.from_thin_walled` ties nodes across real gaps instead of closing
them: stack-change wedges at a blade's root, and a skin end facing a
thinner stack some distance away further out. Left open, the root wedges are slits that
lower GJ and GA_Y.

**Evidence.** As SM-013.

**Root cause.** The strip mesher joins walls by ties wherever stacks change, with no
filler for the gap the change leaves. Superseded by the conforming mesh (SM-013).

### SM-015

**Status:** Open, found 2026-12-15 ([#301](https://github.com/samhughes-fea/anisotropic-section-model/issues/301)).

**Symptom.** `SectionMesh.from_thin_walled` ties nodes on the step faces of a stack change
that join nothing, on several blade cuts.

**Evidence.** As SM-013.

**Root cause.** As SM-014: the tie search does not check that a step face meets another
element. Superseded by the conforming mesh (SM-013).

### SM-016

**Status:** Open, found 2026-12-15 ([#301](https://github.com/samhughes-fea/anisotropic-section-model/issues/301)).

**Symptom.** Where webs cross the spar caps and the skin, the strips of
`SectionMesh.from_thin_walled` overlap and that area is counted twice.

**Evidence.** As SM-013. A Gmsh-fragmented conforming mesh of the same strips removes the
overlap.

**Root cause.** Each wall is meshed as its own strip, with no fragmenting where strips
cross. Superseded by the conforming mesh (SM-013).

Since #387 a web at a T-junction ends on the face it meets (SM-022), so it no longer overlaps
the cap; other crossings still do.

### SM-017

**Status:** Fixed 2026-12-16 ([#324](https://github.com/samhughes-fea/anisotropic-section-model/issues/324), #325). [#323](https://github.com/samhughes-fea/anisotropic-section-model/issues/323) reported the same defect on thin composite and high-contrast sections and was closed with it.

**Symptom.** `SectionSpectrum` on a straight section returned a central space of 17 to 42
dimensions instead of 12 on thin composite walls and high-stiffness-contrast meshes, and
then no decaying mode, with no warning (every eigenvalue came back as the shift). A
T300/5208 box 0.4 x 0.2 m with 1 mm walls meshed by `from_thin_walled` at four elements per
wall: 29 dimensions ([45/-45]s) and 39 ([30]4), central flexibility off by 1 % and 87 %,
0 modes. Also CUS and CAS composite boxes (17), full-layup blade sections with carbon and
foam and a three-cell aerofoil (26, flexibility 18 % off).

**Root cause.** The straight central space was grown chain by chain from the rigid motions:
each pass solved `E phi = M w_2 - G w_1` for every column of the basis again, kept the
combinations whose right-hand side was orthogonal to the rigid motions by a rank tolerance
(`1e-9 max|rhs|`), and stopped when the basis stopped growing. Round-off in the solve,
amplified along the chains, left directions above the `1e-9` cut of the orthonormalisation,
so each pass added one. Nothing compared the result with the known dimension or with the
section's flexibility.

**Fix.** The central space is read off the section's own Saint-Venant solution, as the
curved and twisted branch already did: the states `[R, W] y` and `[R, W] A y` with the
generator `A` at zero rates (nilpotent), 12 columns by construction (R13 section 4, step
3). The spectrum raises if the 12 are not independent, if `central_flexibility` differs from
the section's flexibility by more than 1e-6, or if no decaying eigenvalue is found.

**Verification.** `tests/test_section_spectrum_central_space.py`: both boxes have 12
dimensions, the flexibility to 1e-10, and the slowest roots of the dense pencil (the slow
distortion pair to 1e-6); all fail before the fix. The other spectrum, end-zone,
section-loads and mode-basis tests pass unchanged. On composite boxes meshed with
`structured_mesh` (66 600 unknowns) the base, CUS and CAS layups give 12 dimensions and the
flexibility to 1e-13.

### SM-018

**Status:** Fixed, found 2026-12-16 ([#332](https://github.com/samhughes-fea/anisotropic-section-model/issues/332)).

**Symptom.** With one loss factor $\eta$ on every material, `damping_matrix` must be
$\eta$ times `stiffness`. With `taper_order=2` it was off by $9\times10^{-6}$ of the
largest stiffness term on a tapered box, and by $5\times10^{-4}$ on the box also curved and
twisted: the size of the second-order taper terms.

**Root cause.** `_loss_twin` built the complex-moduli twin without `taper_order` or
`taper_accelerations`, so it was solved to first order. Two more defects were behind that one:
`_taper_jets` built its moved stations real, which dropped their loss part, and
`_RateSolver` cast its factors and its result to real.

**Fix.** The twin takes the section's taper order, accelerations and jet step. The moved
stations take the twin's dtype, and `_RateSolver` stays complex when its operator is
complex. The two boxes now give $4\times10^{-14}$ and $3\times10^{-11}$, and
`test_one_loss_factor_gives_eta_times_stiffness` covers the second-order taper.

### SM-019

**Status:** Fixed, found 2026-12-17 ([#343](https://github.com/samhughes-fea/anisotropic-section-model/issues/343)).

**Symptom.** On a tilted ply, `SectionStrength.from_solid` gave a distributed load's
`load_influence` in axes other than the force block's. On a rectangle at
$\theta = 30^\circ$ with a $6^\circ$ tilt under a body force, it differed from the load's
`SectionLoads` stresses in the tilted material axes. On the B3 derivative-grid box with a
$5^\circ$ tilt the difference was 5.8 % of the largest stress. The superposed stresses then
added blocks in two sets of axes, so the exposures of tilted plies were wrong.

**Root cause.** `section_strength._to_material` turned stresses with
`material_axes(theta, alpha)`. It predates the fibre tilt (A1, #272) and never took it.
`PointStress.stress_material`, used by the force and thermal blocks, does include the tilt.
The distributed-load, eigenstress and mode-basis blocks went through `_to_material`.

**Fix.** `_to_material` uses `material_axes(theta, alpha, tilt)`.
`test_distributed_load_and_eigenstress_blocks_on_tilted_plies` fails before the fix.
Found while differentiating distributed loads (B3.3, #340).

### SM-020

**Status:** Fixed (#440), found 2026-12-17 ([#348](https://github.com/samhughes-fea/anisotropic-section-model/issues/348)).

**Symptom.** A blade cut from `section_mesh_from_cut` (a 2 m tapered NACA 0024 segment,
734 nodes, worked example 59) solved with `initial_curvature=(0, -0.05, -0.052)` and its
`taper_rates` changes its 6 × 6 by 2.8e-5 of the largest entry when every node moves by
1e-13 m. With only some of the three it is quieter: tapered 2e-7; tapered and prebent 3e-7
(its thermal forces 3e-5); tapered and pretwisted 6e-8; prebent and pretwisted without a
taper 1e-8. Differences of rebuilt stations cannot check a derivative of that 6 × 6 below
about 1e-3. The coverage grid's box, whose rates are large for its size, does not show it.

**Root cause.** The mesh, not the solver. `section_mesh_from_cut` pushes a cap edge out from
under a web until the web's foot lies inside the cap, and stopped as soon as the edge was
0.16 µm past it. On this cut it landed 3 µm past, so a column of elements 2 mm long and 3 µm
wide ran through the skin and cap. Their stiffness entries are hundreds of times their
neighbours' and more than double over a centimetre of span, and round-off in the operators'
rates acts as a load on the section's soft distortion. The round-off follows the column's width
along the blade: 1e-7 at 107 µm (z = 0.7 m), 6e-7 at 33 µm, 2e-6 at 7 µm.

The first suspicion, solves near the Saint-Venant cluster at the shifts `±i|k|`, was wrong: the
shifted system is as well conditioned as the unshifted one (smallest singular values within
3 %), and solving every step in extended precision at best halves the round-off.

**Fix.** The edge ends at least 2 % of the cap's thickness beyond the web's foot (`_CAP_MARGIN`,
0.16 mm here), always, so the column also keeps its width along the blade. The ply-thickness
velocities carry the margin's own rate. Meshes of cuts whose caps reach under a web move by up
to that margin.

**Regression test.** `tests/test_solid_cut_cap_edges.py`: the narrowest column at four stations,
and the 6 × 6 of this cut within 1e-6 when the nodes move by 1e-13 m (3e-8 now).

### SM-021

**Status:** Fixed (#355), found 2026-12-18 ([#371](https://github.com/samhughes-fea/anisotropic-section-model/issues/371)).

**Symptom.** Worked example 54 fails in CI on main at 26ab89f and on #355's merged head:
`SectionSpectrum(rect, n_modes=8, omega=...).modes` raises `RuntimeError: Factor is exactly
singular`.

**Evidence.** Examples shard 3, job 155202922267 (main) and 155233186024 (#355): the trace
ends in `spla.splu` called from `SectionSpectrum._refine`. The same example passed on
b17fab0 (#338) and earlier heads of #355.

**Root cause.** The Newton refinement of each eigenpair (R17 section 3.6, #338) factors
`Q(mu)` at its current estimate. When an estimate is exact to round-off, SuperLU meets a
zero pivot and raises instead of returning a factor; which eigenvalue lands there depends on
the mesh's operators to the last bit, so a change elsewhere (#366) exposed it.

**Fix.** The refinement stops at an exactly singular factorisation: the estimate is already
exact.

**Verification.** `test_refinement_stops_at_an_exactly_singular_pencil` forces the singular
factorisation inside the refinement and fails before the fix; example 54 passes its 15
checks after it.

### SM-022

**Status:** Fixed (#387), found 2026-12-24 ([#379](https://github.com/samhughes-fea/anisotropic-section-model/issues/379)).

**Symptom.** On a two-cell box with ±45° carbon walls the mesh of `SectionMesh.from_thin_walled`
is up to 26 % stiffer in shear than one whose elements meet at the joints, at any wall thickness.
A blade-like section with unidirectional caps is not affected. The web listed first gives
5 % more than the web listed last.

**Evidence.** The composite study of #381, against a conforming mesh of the same walls and against
OpenSG's shell walls.

**Root cause.** Two things, of which only the first is an error.

1. *The ties.* A web's strip ran to the flange's mid-line and was tied there, so half a flange
   thickness of web lay inside the flange, and the web held the flange at its middle instead of at
   its face. The relative movement of the webs is resisted only by the flanges' bending, so the
   small angle this puts into the flange at the joint moves the shear stiffness by an amount
   that does not depend on the thickness: 6 % here, and 11 % with the web listed first.
2. *The corners.* The rest is the box's own. `from_thin_walled` mitres the corners, so
   the plies turn with the wall, as in a wrapped box; the reference mesh runs the flanges through
   and butts the webs. Plies that turn change the angle of the corner by
   $(\varepsilon_{nn} - \varepsilon_{ss})\sin\theta$ at any thickness
   ([R3 section 6](../r/R3_solid_section.md)). Giving the walls the same Poisson strain along and
   through them makes the two meshes agree within 0.2 %.

**Fix.** Webs, and walls at a corner that cannot be mitred, end on the face of the wall they
meet, which has a node at each of theirs: conforming, with no overlap.
`junctions="butt"` butts the corners too; it is the mesh to compare with the thin-walled
section, which has no turning plies. What is still tied is a wall that ends against a
thicker one under a web, joints of four or more walls, and joints with no room for this.

**Verification.** `tests/test_wall_feet.py`: the shear stiffnesses are those of an independent
tensor-grid mesh within 1 %, with 4 mm and with 30 mm flanges; the order of the walls no
longer matters; the corner's angle in closed form.

### SM-030

**Status:** Fixed in #495 by a warning, found 2026-12-27 ([#494](https://github.com/samhughes-fea/anisotropic-section-model/issues/494)).
Reading the angles is [#493](https://github.com/samhughes-fea/anisotropic-section-model/issues/493).

**Symptom.** `SectionMesh.from_kernel` gives a ply its laminate's angle where the layer's fibres follow a rule
in the geometry (`LayerExtent.fibre`), and says nothing. A NACA 0024 section with 8 mm carbon caps laid 30° off the span by a
rule, whose laminate says 0°, has 2.7 times the right EA, 3.3 times the flapwise EI and 0.87 of GJ.

**Root cause.** The kernel's solid section mesh reports no fibre angles, as its shell mesh and its section cuts do, and
ASM did not look at the rule.

**Fix.** A `UserWarning` names the layers. It is not an error: such calls ran before, the rest of the section is right,
and a laminate may hold the rule's angle at this section on purpose. No result changes.

**What the full fix needs.** From the kernel: an angle for each wall element of `section_solid_mesh`, and its rates along the
span and with the layup. Here: that angle in `SectionMesh.theta`, `laminate_for(..., angles=)` for each column of
elements as in `segment_laminates`, and every reader of a ply's angle (stresses, failure, eigenstrains,
ply-angle derivatives, exports) taking the element's instead of the laminate's.

**Regression test.** `tests/test_solid_section_layer_extents.py::test_a_fibre_rule_is_not_ignored_in_silence`.

### SM-031

**Status:** Fixed in #504 by a warning, found 2026-12-28 ([#503](https://github.com/samhughes-fea/anisotropic-section-model/issues/503)).

**Symptom.** `WallMesh.from_thin_walled(order=2)` with one element per wall gives a section that is far too stiff
when it changes shape, and says nothing. Slowest decay length of `SectionSpectrum` on a 1.2 m by 0.6 m box with 8 mm
aluminium walls (ring and warping stiffness of the racking shape by hand: 4.7 m):

| `order` | `elements_along` | slowest decay length |
|---|---|---|
| 2 | 1 | 0.93 m |
| 2 | 2 | 4.34 m |
| 2 | 8 | 4.65 m |
| 3 | 1 | 4.66 m |
| 4 | 1 | 4.66 m |

The 6 × 6 of the first row is within 3 % of the others, so nothing else gives it away.

**Evidence.** A dense solve of the same pencil has no root that `SectionSpectrum` leaves out, so the eigen solver is
right and the mesh has no slow root. The error grows as the wall thins: 0.45, 0.20, 0.10 and 0.05 of the right length
at 40, 8, 2 and 0.5 mm. With two or more quadratic elements per wall, or one of order 3 or more, it does not depend on
the thickness.

**Root cause.** Shear locking. A wall's displacement and the turn of its normal have the same order along the wall
(R2 section 3.12). A box racks by bending each wall with a curvature that changes sign between its corners, which
without transverse shear takes a turn of second order and a deflection of third. One quadratic element has the turn
and not the deflection, so the wall bends only by shearing through its thickness.

**Fix.** A `UserWarning` names the walls that are one quadratic element between two corners: no wall carries on
smoothly from either end, and neither end is free. It is not an error: such calls ran before, and the 6 × 6 of such a
mesh is usable. No result changes. The default order is 4.

**What the full fix needs.** The transverse shear across the wall taken one order lower along it than the
displacement (reduced integration of that term alone, or an assumed strain), on straight, curved, tilted and
thickening walls. It moves every stored result of a quadratic `WallMesh`.

**Regression test.** `tests/test_wall_mesh.py::test_a_wall_of_one_quadratic_element_does_not_lock_in_silence`.

### SM-032

**Status:** Fixed in #521, found 2026-12-28 ([#520](https://github.com/samhughes-fea/anisotropic-section-model/issues/520)).

**Symptom.** A long beam on `ModeBasis.stiffness` is too stiff or too soft, by an amount that depends on the linear
algebra library. Tip deflection of a cantilever, a laminated box of 0.3 m by 0.12 m: 6e-6 off at 10 m, 7 % at 100 m,
97 % at 400 m.

**Root cause.** The rows and columns of the translation amplitudes $u$, $v$, $w$ are zero on a straight section.
The products $\boldsymbol\Phi^{\mathsf T}\mathbf K\boldsymbol\Phi$ left round-off there, about 3e-13 of the largest entry.
Such an entry is an elastic foundation, whose effect grows with $k L^4/EI$. The loss stiffness, the rates along a
tapered beam, the load vectors, the geometric stiffness and the layup derivatives had the same entries. In the
geometric stiffness the effect is small (buckling load of the same cantilever: 3e-8 at 100 m).

**Fix.** The entries are set from those of $u'$, $v'$, $w'$ and the frame's rates (R5 section 3.7), in every one of these.
They are exactly zero on straight sections. On curved and twisted ones, where they are real (up to 1 % of the largest
entry in the stiffness), they keep their values to round-off.

**Regression test.** `tests/test_mode_basis_translations.py`.

### SM-033

**Status:** Fixed, not yet released, found 2026-12-29 ([#528](https://github.com/samhughes-fea/anisotropic-section-model/issues/528)).

**Affected versions.** 0.22.0 to 0.25.0. Before 0.22.0 every web was tied ([SM-022](#sm-022)).

**Symptom.** The mesh's default, `junctions="auto"`, stands a web on the face of the wall it meets. Where the walls are drawn
in short straight pieces it ties the web's foot into that wall instead, without a warning. On the box of [TW-009](#tw-009) with
8 pieces per wall the mass is 3.0 % too high, the flapwise shear stiffness 17 % and the torsional stiffness 12 % too low. With
leaning webs it starts at fewer pieces (7 there, not 4), and the errors are 3.7 %, 20 % and 13 %.

**Evidence.** The script in #528.

**Root cause.** `solid.mesh._wall_feet` leaves a joint to the ties where a wall would keep less than a fifth of its length,
and takes the length of the drawn piece at the joint. A leaning web's foot also has to fit on one piece of the wall under it.

**Fix.** Pieces of one laminate that carry on through mitred points, each within 30° of the one before, are one wall here too, and the whole
wall has to have the room (`solid.drawn_pieces`). The points between its pieces slide along it so that every piece keeps a strip of its own. Where a slid piece
would fold on the inside of a tight bend the foot is left to the ties, as before. Walls that overlap and are tied are now named in a `UserWarning`: joints without room,
three or more walls with no two that carry on, four or more walls. Meshes whose feet all had room are the same, bit for bit.

| Box of [TW-009](#tw-009), flapwise shear stiffness [N] | before | after |
|---|---|---|
| upright webs, 1 to 7 pieces per wall | 2.504e8 to 2.509e8 | the same |
| upright webs, 8 | 2.074e8 | 2.504e8 |
| upright webs, 16 and 33 | tied | 2.491e8, 2.486e8 |
| leaning webs, 7 | 1.554e8 | 1.920e8 |

The rest of the spread is the finer mesh along the walls.

**Stored results.** Worked example 46 (thin walls against PreComp) moves. Its section is drawn in 470 walls, and both feet of the front web stood on pieces of 2 to 7 mm, tied. Its 2D reference is now
0.3 % lighter, 0.3 to 0.4 % softer in extension and bending, 1.1 % in torsion and 2.9 % in flapwise shear, and its shear centre moves by 10 mm. Every check of the example still holds at
its tolerance. No other example, no V page, no golden number and no tolerance rests on such a mesh: every test file that calls the mesher and the 24 examples that
use it were run with a trace. Whether a stored tidalshell result does is not known yet.

**Why the tests missed it.** They mesh walls drawn in one piece; the joint without room in `tests/test_wall_feet.py` was there on purpose.

**Regression tests.** `tests/test_walls_in_pieces.py`: 4 to 16 pieces per wall against one, feet on curved walls, the nodes' velocities with the ply thicknesses, the warning.

**Workaround.** Before the fix: draw each straight wall in one piece and use `elements_along`.

## GBT and restrained torsion (GB)

### GB-001

**Status:** Fixed in 0.8.1 (#50).

**Symptom.** A spar cap stacked on a skin was too soft in bending and distortion in GBT.

**Root cause.** `SectionModes` and `GeneralizedBeam` built each wall's stiffness about the
laminate's own mid-plane.

**Fix.** The stiffness is taken about the wall's reference line, keeping the offset
($\mathbf{B} = e\mathbf{A}$, $\mathbf{D} = \mathbf{D}_0 + e^2\mathbf{A}$).

### GB-002

**Status:** Fixed, found 2026-12-04.

**Symptom.** `test_restrained_torsion_closed_form_and_fe` failed intermittently on the
Vlasov case (`S=None`): the tip twist on the default 80-element mesh differed from the
closed form by about $10^{-5}$, by different amounts on different CPUs.

**Root cause.** `solve` imposed Vlasov's $\varphi = \theta'$ with a penalty
$S = 10^6\,GJ\max(1, E\Gamma/(GJ L^2))$. The penalty made the stiffness matrix
ill-conditioned, and the round-off grew with refinement: the tip twist error was
$1.4\times10^{-7}$ on 40 elements, $7\times10^{-6}$ on 80 and $3.5\times10^{-5}$ on 160, and
a $3\times10^{-16}$ change of $GJ$ moved the 80-element twist by $1.1\times10^{-5}$.
Benscoter's theory, with the section's own $S$, was unaffected (round-off $10^{-12}$).

**Fix.** The constraint is imposed exactly with a Lagrange multiplier, quadratic and
discontinuous between elements, which is the warping torque (R4.10 in
[R4](../r/R4_restrained_torsion.md)). The error now falls at fourth order
($5\times10^{-7}$, $3\times10^{-8}$, $2\times10^{-9}$ on 40, 80, 160 elements), the same input
change moves the twist by $10^{-11}$, and $T_{sv} + T_w$ equals the applied torque to
round-off. `test_vlasov_fe_is_exact_and_converges` checks all three.

### GB-003

**Status:** Fixed (#183), found 2026-12-09 ([#143](https://github.com/samhughes-fea/anisotropic-section-model/issues/143)).

**Symptom.** On a thin isotropic closed box (0.3 × 0.15 m, walls 1 to 4 mm), the solid
section's `benscoter_stiffness[6, 6]`, the shear stiffness $S$ of the warping deviation, is
about 5.5 times the thin-walled engine's. The thin-walled $S$ is Benscoter's
$I_p^G - J$ (R4.2), checked against shell models in example 01. The warping constants
agree within 1 to 4 %, so the solid section's restrained-warping decay length
$\sqrt{E\Gamma/S}$ is 0.043 m against 0.100 m.

**Evidence.** The difference is $G t \int r_t^2\,ds$ to within 1 % at every thickness
($r_t$ the tangential distance from the shear centre): the deviation $d$ scales the solid
section's whole warping, its through-thickness (secondary) part included, so it also
strains each wall in through-thickness shear, $\gamma_{xn} \approx -r_t\,d$. In thin-wall
theory the secondary warping follows the twist rate, not the warping amplitude.

**Root cause.** `SolidSectionAnalysis._benscoter_operator` strained the section with the
whole torsional warping times $d$. In a thin wall the warping's through-thickness part
follows the twist rate: the wall's normals stay normal, so $\gamma_{xn}$ costs only bending,
of order $t^3$, and a 3D or shell model pays no through-thickness shear for it. The same held
on open sections (an I-section's $S$ was 1.42 times too large).

**Fix.** In an element of a wall (`SectionMesh.stations`, which `from_thin_walled` and
`section_mesh_from_cut` fill) the strain of $d$ keeps $\gamma_{xs}$ and leaves out
$\gamma_{xn}$ in the wall axes of the element's `alpha` (`_primary_shear`). The layup
derivatives apply the same projection. A mesh without stations keeps the whole strain, as a
thick solid section should; the 6 × 6, $E\Gamma$ and the warping are unchanged.

**Verification.** `tests/test_solid_benscoter.py`: on the box and on an I-section the
solid $S$ and decay length against the thin-walled engine (box within 6 % and 1 %, the
I-section within 1e-3; both fail before the fix), and the same box mesh without stations
against $S + G t \oint r_t^2\,ds$. Worked example 08 checks the box at 1, 2 and 4 mm.

### GB-004

**Status:** Fixed, found 2026-12-06 (#116).

**Symptom.** On a thin circular tube (R = 0.1 m), `CrossSectionModes.n_sv_warping` was 2
on 32 segments and 3 on 64 or more. The third "Saint-Venant" mode was one of the n = 2
shear-lag pair (its $\mu$ about 4 times the closed form, harmonics mixed), so only one of
the pair was left among the shear-lag modes.

**Root cause.** `_warping_basis` dropped a Saint-Venant field only when its $A$-norm was
below $10^{-12}$ of the largest field's. A tube has no torsional warping, so that field is
round-off (about $10^{-20}$), and its largest field, the flexural warping, is itself a
polygon residue that falls as $h^2$. From 64 segments the ratio passed the test and the
round-off was normalised into a mode.

**Fix.** Each field is measured by its shear energy against its force's compliance,
$W_0^T E W_0 / F_{ii}$ (and $W_1^T E W_1 / (F_{ii} L^2)$ with $L$ the section size), a
ratio that does not depend on the section, and fields below $10^{-10}$ are dropped. On the
tube the round-off field is at $10^{-31}$ and the real ones at $5\times10^{-5}$ or more; the
three-cell blade section of example 02 keeps its three Saint-Venant modes (dropped fields
$3\times10^{-14}$ or less, kept ones $3\times10^{-2}$ or more).

**Verification.** `tests/test_warping_modes_tube.py`: two Saint-Venant modes and the n = 2
pair equal to $(A_{66}/A_{11})(2/R)^2$ within 0.5 % on 32, 64 and 128 segments. It failed
on 64 and 128 before the fix.

### GB-005

**Status:** Fixed (#438), found 2026-12-08 (#125).

**Symptom.** `CrossSectionModes` returned wrong distortional modes, with no warning, on a
section with a wall far shorter than its neighbours. On a 0.3 x 0.2 m aluminium box with
12 segments a side, an extra 0.01 mm segment beside each point gave unordered eigenvalues
(21.8, 13.97, 1.03, ... against 0.9377, 20614, ...), and a 0.001 mm one a `LinAlgError`
(B not positive definite). On example 18's three-cell section cut by the geometry kernel at
81 aerofoil points it gave spurious modes; at 161, unordered and partly negative ones.

**Evidence.** Found by the distortion example's thread. The kernel cuts carried sliver walls
down to 41 µm (kernel SG-042, issue #226 there); merging the walls under 1 mm gave the
lowest mode 2.388 at 41, 81 and 161 points.

**Root cause.** Two parts. `_admissible` takes the null space of the constraint matrix with
a tolerance of $10^{-10}\max|G|$; the no-shear rows carry $1/l_e$, so the shortest wall sets
the tolerance and vectors that violate the constraints get in (residual $6\times10^{-3}$ at
161 points). And a wall's transverse bending stiffness goes as $1/l_e^3$, so a 10 µm wall puts
entries about $10^{15}$ times the lowest mode's energy into $B$ and the low eigenvalues are
lost to round-off, even with exact constraints.

**Fix.** Both parts, so such walls are solved rather than refused. The constraint rows have unit
length, and so does the test of which rigid motions are admissible. The modes come from the walls'
strains instead of their energies: the singular values of the ring-bending strains over the axial
ones, whose entries grow only as the square root of the energies', and the layup derivative of the
modes projects strains in the same way. A frame element shorter than $10^{-6}$ of the section is
refused with a `ValueError` that names its wall.

On the box above the lowest five eigenvalues are now within $10^{-6}$ of the plain box's with
extra segments of 0.1 mm, 0.01 mm and 0.001 mm. On example 19's blade cut the lowest is
2.3877 at 41, 81 and 161 aerofoil points (2.3944 at 161 before, walls down to 0.19 mm).

**Regression test.** `tests/test_gbt_short_walls.py`: eigenvalues, their order, the GBT stiffness and
the modes' layup derivative on closed boxes, Kirchhoff and Mindlin walls, and the eigenvalues
on an open one.

### GB-006

**Status:** Fixed (#208), found 2026-12-11 ([#207](https://github.com/samhughes-fea/anisotropic-section-model/issues/207)) by 1d-fem's `test_benscoter_stiffness_of_an_isotropic_i_beam` when it moved to 0.20.0.

**Symptom.** On an isotropic, doubly symmetric I-beam meshed by
`SectionMesh.from_thin_walled`, `benscoter_stiffness[5, 6]` was 97.6 N m² against a
torsional stiffness of 242.8 N m², whatever the mesh. The thin-walled engine gives zero,
and so did the solid section in 0.19.0. A closed box showed the same kind of term.

**Root cause.** GB-003 (#183) took the through-thickness shear $\gamma_{xn}$ out of the
strain of $d$ in wall elements, and the cross terms $K[:6, 6]$ came from that reduced strain
too. The Saint-Venant fields are energy-orthogonal to the whole warping strain
$B\,\omega$, by their own equilibrium, but not to it without $\gamma_{xn}$. The cross term
became $-\int \tau_{xn}\,\partial\omega/\partial n\,dA$: the Saint-Venant shear that turns
round at the wall ends and junctions, which on a thin strip carries half its torque.

**Fix.** $K[6, 6]$ keeps the primary warping's shear (GB-003), and the couplings of $d$ with
the six beam strains, $K[:6, 6]$, take all of $B\,\omega$. The layup derivatives do the
same. A mesh without wall stations is unchanged, and so are the 6 × 6, $S$, $E\Gamma$, the
stresses and every committed example number.

**Verification.** `tests/test_solid_benscoter.py::test_no_twist_warping_shear_coupling_on_a_symmetric_section`
on the I-section and the box: $K[:6, 6]$ below 1e-9 of $\sqrt{K_{ii} S}$ and $S$ as before.
Both cases fail on 0.20.0. 1d-fem's I-beam test passes again.

### GB-007

**Status:** Fixed, found 2026-12-17 ([#345](https://github.com/samhughes-fea/anisotropic-section-model/issues/345)).

**Symptom.** On a curved section the distortional modes of `SolidCrossSectionModes` (and so
the `solid_gbt` mode basis) were off by 1.3e-5 to 3.1e-5 of the field and 1e-7 of the
eigenvalue on the B3 derivative-grid box, and their layup derivatives disagreed with
differences of rebuilt sections by 2e-4. On a symmetric section a distortional field could
change sign from one run to the next.

**Root cause.** The modes solve the in-plane problem on the complement of the rigid in-plane
motions. `_modes` took the Ritz pairs of that problem in the span of `eigsh`'s unconstrained
eigenvectors. On a straight section the rigid motions are in the in-plane stiffness's null
space, so the Ritz pairs are exact; on a curved one they are not ($|KR|/|K| = 7\times10^{-5}$),
and the span does not hold the constrained eigenvectors. Separately, `eigsh` started from a
random vector, and each mode's sign is fixed by its largest entry, which a symmetric section
holds twice with opposite signs.

**Fix.** `cross_section_modes._refined` takes each Ritz pair to the constrained eigenpair by
Newton on the bordered system (two steps; the residual falls from 7e-7 to 2e-15), and `eigsh`
starts from a seeded vector. Straight sections change by round-off. The derivative grid's
solid-GBT cells (`tests/test_coverage_grid.py`) fail before the fix. Found while
differentiating the solid-GBT basis (B3.3, #344).

### GB-008

**Status:** Fixed, found 2026-12-26 ([#411](https://github.com/samhughes-fea/anisotropic-section-model/issues/411)).

**Symptom.** With every warping and distortion amplitude released, the GBT stiffness of a
thin-walled section did not give back the section's own shear stiffness where the walls'
laminates sit off their reference lines: 1.3 times it in flap on an aerofoil with 20 mm caps
inside the skin line. A clamped beam of 1d-fem's GBT elements on that section, 3.3 chords long,
was 8.5 % too stiff in flap against a shell model; the beam on the 6 × 6 was within 1.2 %.

**Root cause.** The shear force is the walls' shear flow plus the slope of their own bending
moment. The Saint-Venant solution has both; the GBT strains hold no rate of the shear strain,
so the second part was missing and the webs reached between the reference lines instead of
between the caps.

**Fix.** `CrossSectionModes._shear_reach` turns the shear strains so that the shear flow has the
resultant the Saint-Venant solution gives it (R5 section 3.14). It enters the stiffness, the wall
strains, the geometric and Brazier terms, the stiffness of sections that change shape and the
layup derivatives. Sections of thin centred walls change little.

**Verification.** `tests/test_gbt_shear_reach.py`; its box fails by 22 % and 54 % before the fix.

### GB-009

**Status:** Fixed, found 2026-12-26 ([#425](https://github.com/samhughes-fea/anisotropic-section-model/issues/425)).

**Symptom.** A tapered GBT section with `junctions="faces"` stopped with "The leading minor of
order N of B is not positive definite", though each of its five stations solves on its own.

**Root cause.** A joint is left as it is where a wall there would keep less than a fifth of its
length. The stations took the middle one's answer to that. A wall long enough there can be a
sliver at a neighbour, which was then cut back by more than its whole length and had a negative
stiffness and mass. Separately, `SectionAnalysis.from_thin_walled` solves a deformable section
again for the GBT matrices and did not pass `junctions` on, so they fell back to `"points"`.

**Fix.** `junctions.shared_joints` leaves a joint as it is at all five stations where one of them has
no room for it. The middle station is rebuilt to match, and the contract's other GBT matrices are taken on
the same basis. `junctions` is passed on.

**Verification.** `test_a_wall_that_is_a_sliver_at_one_station_keeps_its_length_there` in
`tests/test_gbt_taper.py` and `test_the_contract_keeps_the_junctions_under_its_gbt_matrices` in
`tests/test_thin_walled_junctions.py`; both fail before the fix.

### GB-010

**Status:** Fixed, found 2026-12-26 ([#435](https://github.com/samhughes-fea/anisotropic-section-model/issues/435)).

**Symptom.** A clamped 12 m box with 70 mm caps, their lines on the outer faces, twisted 4.4 % more
under a torque than its 3D solid model, with flap and edge within 0.1 %. With the lines through the caps'
middle it was within 1 %.

**Root cause.** The GBT wall strains left out the bending of a wall where the twist rate changes along
the beam, $\kappa_{xx} = -r_n\varphi'$. (This entry first said that the Benscoter stiffness has it. It did not:
[GB-011](#gb-011).)

**Fix.** The warping amplitudes carry it (`CrossSectionModes._twist_carried`, R5 section 3.15), with its
rate on sections that change along the beam and its layup derivative.

**Verification.** `tests/test_gbt_shear_reach.py`
(`test_a_changing_twist_rate_bends_the_walls_about_the_axis_of_twist`,
`test_layup_derivative_of_the_axis_of_twist`); R5 section 7 has the solid models.

### GB-011

**Status:** Fixed, found 2026-12-27 ([#464](https://github.com/samhughes-fea/anisotropic-section-model/issues/464)).

**Symptom.** After GB-010 a GBT cantilever of a thin isotropic I-beam twisted 4.2e-5 less under a torque
than a Benscoter one. On a box with caps inside their reference lines (`junctions="faces"`) the thin-walled
Benscoter `K[7, 7]` was 0.88 (20 mm caps) and 0.60 (70 mm) of the solid section's, and `warping_inertia`
0.92 and 0.60.

**Root cause.** The Benscoter wall strains stretched the walls by $\omega\varphi'$ but left out their bending,
$\kappa_{xx} = -r_n\varphi'$. R4 listed it as a limit, true to the wall thickness squared for centred walls
only: a laminate off its line brings its offset into $B$ and $D$.

**Fix.** `_benscoter_field` has the bending, so `K[7, 7]` is `warping_constant`, and the warping inertia takes
the wall's first and second mass moments; the layup derivatives follow.

**Verification.** `tests/test_thin_walled_junctions.py`
(`test_the_benscoter_warping_of_caps_off_their_lines_is_the_solid_sections`,
`test_layup_derivatives_of_the_benscoter_warping_of_caps_off_their_lines`) and
`tests/test_thin_walled_section_analysis.py`
(`test_the_benscoter_warping_stiffness_of_an_i_beam_has_the_secondary_warping`). On the boxes the stiffness
is within 0.7 % of the solid section's and the inertia within 2.6 %.

### GB-012

**Status:** Fixed, found 2026-12-27 ([#471](https://github.com/samhughes-fea/anisotropic-section-model/issues/471), [#490](https://github.com/samhughes-fea/anisotropic-section-model/pull/490)).

**Symptom.** A GBT beam whose section changes along it did not join the same fields at its nodes. A
tube 0.1 % out of round whose long axis jumps by 37° at mid-span (16 walls, 2 modes, prismatic elements,
pinched at the tip) did 1.5 % less work than the tube with a fixed axis, at any number of elements.

**Root cause.** The turn between two sections was orthogonal, and the modes are not orthonormal: each is
scaled to a unit largest displacement, so the two modes of a pair with nearly one eigenvalue come
out at any angle and in other sizes on the next section. The same turn was used at the joints
(`align_gbt_pair`) and inside a section that changes shape (`TaperedCrossSectionModes`). The two
belong together: re-scaling at the joints alone makes the amplitudes drift from the fields the
element's rates are for (0.2 of a mode over a laminated two-cell box, at 20, 40 and 80 elements).

**Fix.** One turn for both, `gbt_alignment.metric_turn` (R5.23), exact where two sets of modes span
one space. Two elements are joined at the station they share, where both hold the same modes
(`SectionAnalysis.gbt_ends`, contract 3.24), so what one element's rates assume is what its neighbour
takes over.

**Verification.** `tests/test_gbt_alignment.py` (`test_modes_of_unequal_size_are_turned_exactly`,
`test_tapered_elements_are_joined_without_drift`,
`test_a_beam_does_not_depend_on_the_bases_its_sections_were_built_with`) and `tests/test_gbt_taper.py`
(`test_the_stations_own_bases_do_not_matter`). The tube is within 0.2 % for both kinds of element.

### GB-013

**Status:** Open, found 2026-12-27 ([#470](https://github.com/samhughes-fea/anisotropic-section-model/issues/470)).

**Affected versions.** Every version with the thin-walled GBT modes (`CrossSectionModes`, from 0.2.0), up to
0.25.0 and main. Reproduced on 0.23.0 and on main after 0.25.0; the versions before were not run.

**Symptom.** On a section with more than one cell, `CrossSectionModes` has no decay rate near the slowest one
of the 2D section, with any number of modes and without a warning.

**Effect on results.** On a carbon two-cell box, 1.2 m wide and 0.6 m deep at the web, `SectionSpectrum` gives
-0.113 per metre (a decay length of 8.8 m), and the nearest of `gbt_decay_rates` is 99 to 247 % off with 1 to 12
modes. With 8 mm aluminium walls it is 234 % off with 6 modes. A GBT beam therefore gets the rotation of one
cell against the other wrong, most where a load acts on one web or one cell. The next pair of rates is within
3 %, and with the web removed the slowest rates are within 2 %. The 6 x 6 does not use these modes.

**How to reproduce.** The script in [#470](https://github.com/samhughes-fea/anisotropic-section-model/issues/470), which needs no data beyond itself.

**Root cause.** In the missing mode the cells rack in opposite senses while the walls shear. The GBT modes keep
the walls free of membrane shear, so they hold that motion with warping stiffness.

**Why the tests missed it.** No test compares these modes' decay rates with the 2D section's on more than one cell. Example 49
compares an I-section and single-cell boxes, and the box of
`tests/test_thin_walled_junctions.py::test_the_slowest_end_effect_of_a_gbt_beam_follows_the_solid_section` has two
webs but one closed cell. No test catches it yet.

**Similar code.** `TaperedCrossSectionModes`, and whatever is built on the thin-walled modes, uses the same fields
and has the same gap. The solid section's modes (`SolidCrossSectionModes`) do not: on the carbon box they are
within 1 to 2 % of the slowest rate with 2, 6 and 12 modes (34 % off with one).

**Fix.** Not merged yet. Proposed in [#478](https://github.com/samhughes-fea/anisotropic-section-model/pull/478), which is open and has a known fault on braced cells.
Until then, where the end effects of a section with several cells matter, use the solid engine: its GBT modes with
two or more modes, or its spectrum (`SectionSpectrum`, or `solid_mode_basis(kind="spectral")`).

### GB-014

**Status:** Fixed, not yet released, found 2026-12-29 ([#531](https://github.com/samhughes-fea/anisotropic-section-model/issues/531)).

**Affected versions.** 0.22.0, 0.23.0, 0.24.0 and 0.25.0, all run, with the same numbers. 0.22.0 is the first with the option. Shear-deformable
walls (`WallMesh`) are not affected: their values settle, within 1 % from one element per wall to sixteen.

**Symptom.** With `junctions="faces"` two results do not converge as the walls get more elements, but grow in
proportion to their number, whether from `n_sub` or from walls drawn in pieces: `benscoter_stiffness[6, 6]` and the
shear and torsion entries of the GBT stiffness, tapered or not. On the box of [TW-009](#tw-009) with 1, 4 and 16 elements per wall the first is
4.16e7, 4.99e7 and 8.40e7 N m^2, where the 2D section has 5.19e7, and the GBT flapwise shear entry 3.20e8, 3.94e8 and 7.00e8 N.
The 6 x 6, the warping stiffness, the mass and `junctions="points"` are not affected.

**Evidence.** The script in #531.

**Root cause.** A wall's end follows its joint by a rigid arm, which adds to its warping by (R2.12). The warping
deviation of the Benscoter section leaves that part out, and the GBT stiffness gives it to the beam strains
instead of to the warping amplitudes. Either way the warping jumps over the wall's first element, and the strain energy of the jump
goes as one over the element's length.

**Fix.** The arms follow the warping itself, the deviation in the Benscoter section and the warping amplitudes in the GBT one, so that no
warping jumps beside a joint (R4 section 2, R5 section 3.13). The shear of an arm that follows the amplitudes and not the beam strains counts
with its own stress only: the walls' flow runs on through the arm, which does not shear, and does no work on it.

The first version of the fix left out the work between an arm's shear and the axial strains of the warping and the modes, which laminates that couple stretch with
shear have, and compared the amplitudes with others than the uniform beam's. The GBT stiffness was then negative for some states on 12 of 100 random
closed sections with such laminates (balanced ones were not affected). It was never released. The stiffness is now a sum of squares by construction (R5.15a). The second version took the uniform beam's strains without their growth
under a shear force. That made entries at held warping too large with unbalanced plies, twice on a flat strip, and stopped with an error on some strips. It was not
released either. The check that catches both: walls on their lines, which have no arms, give the same with `"faces"` and `"points"`. A third form
held that growth but not the work its axial stress does on the warping; the same check found it before it was pushed.

| Box above, elements per wall | before: 1, 4, 16 | after: 1, 4, 16 |
|---|---|---|
| Benscoter warping shear stiffness [N m^2] | 4.16e7, 4.99e7, 8.40e7 | 4.143e7 at all three |
| GBT flapwise shear entry [N] | 3.20e8, 3.94e8, 7.00e8 | 2.965e8, 2.966e8, 2.966e8 |
| GBT torsion entry [N m^2] | 1.036e8, 1.119e8, 1.460e8 | 1.034e8 at all three |
| warping inertia [kg m^4 / m] | 1.2351, 1.2372, 1.2380 | 1.2402, 1.2389, 1.2384 |

With 10 mm caps the first is within 1 % of the 2D section's. With 70 mm caps it was 20 % below it, for another reason, [GB-015](#gb-015).

**Why the tests missed it.** The tests of the option ran the Benscoter and GBT sections with one element per wall, where the error is smallest (8 % on the GBT
shear entry), and the $GA$ and $GJ$ that are compared with solids do not hold it.

**Similar code.** The third-order shear warping had the same omission, and moves by less than 2 %. Shear-deformable walls do not. The tapered GBT section gave
the arms' rate along the beam to the beam strains; it goes with the amplitudes now.

**Regression tests.** `tests/test_walls_in_pieces.py`: one to sixteen elements per wall, upright and leaning webs; the GBT section
with its warping free is the 6 x 6; the warping shear stiffness against the 2D section; tapered GBT sections in pieces.
`tests/test_faces_coupled_laminates.py`: the GBT stiffness of random sections with tilted, unbalanced plies has no negative eigenvalue.

**Stored results.** No judged tidalshell result changes. None in this repository uses the option.

**Workaround.** One element per wall comes closest.

### GB-015

**Status:** Fixed in #549, found 2026-12-29 ([#539](https://github.com/samhughes-fea/anisotropic-section-model/issues/539)). Defaults moved.

**Affected versions.** 0.22.0, 0.23.0, 0.24.0 and 0.25.0, all run, with the same number. Earlier ones: not run. The default is affected.

**Symptom.** The warping shear stiffness of thin walls, `benscoter_stiffness[6, 6]` and `ThinWalledSection.S_warping`, was too small where a
laminate is offset from its reference line, and depended on where the line is drawn. The GBT section lacked as much in its
torsional entry. On a 1.4 m by 0.66 m box with two 20 mm webs, against the 2D section's `benscoter_stiffness[6, 6]`:

| caps | `"points"`, before | fixed | `"faces"`, before | fixed |
|---|---|---|---|---|
| 70 mm, inside their lines | -25.0 % | -0.2 % | -20.3 % | +3.4 % |
| 70 mm, webs leaning 0.25 m | -24.5 % | +1.0 % | -21.3 % | +3.0 % |
| 30 mm at 20°, inside their lines | -10.1 % | -0.2 % | -9.1 % | +1.0 % |
| 30 mm, inside their lines | -6.9 % | +0.9 % | -4.4 % | +3.2 % |
| 70 mm, on their lines | -1.0 % | -0.3 % | +2.2 % | +2.8 % |
| 10 mm, inside their lines | +1.3 % | +2.0 % | +0.2 % | +0.9 % |

The $6 \times 6$, the warping stiffness and the mass are not affected. In a beam it shows in restrained torsion near a clamp.

**Evidence.** The script in #539.

**Root cause.** The torsional warping varies along a wall and through it, by $-n\,r_n$, and $r_n$ grows along the wall. The deviation
of the warping amplitude from the twist rate therefore also twists the walls, $\Delta\kappa_{xs} = -d$ on a straight wall and less on a curve. Both sections had only its shear of the walls' mid-lines.

**Fix.** The term is in `benscoter_stiffness` (R4 section 3.1), in the prismatic and tapered GBT sections (R5.19a), in their strains, and in the layup
derivatives of both. The beam's own stress does no work on it. The first version
took every wall as straight, and the shell check of a tube that changes from a circle to an ellipse caught it (torque 4.0 % off in place of 3.5 %): a round tube does not
warp. Straight walls that carry on now take the curvature of the curve they draw (R4.1a). Two more faults of earlier versions of the
fix, none of them released: a wall's curvature came from its own length, so slivers of a blade cut (5 nm) counted as sharp bends and made $S$ wrong; and the GBT section stopped
with an error with `junctions="faces"` where every wall is centred on its line. The curvature now comes from the turn between two walls over the length of both. And with laminates that couple stretch
with shear the stiffness could be negative and its entries at held amplitudes up to 2.6 times too large. It is a sum of squares now (R5.19b). An independent review then found three more, not released
either. The factor of a curve was taken at the reference line and not at the laminate, so that $S$ of ellipses with laminates off their lines was further off than before the fix. A flat strip stopped with an error. And $S$ of near-round
tubes jumped where the turn between two pieces passed 30°. The check of the corrections found that the entries at held amplitudes depended on the section's axes with off-axis plies on open sections: the fit of (R5.19a) was made
force by force, and to the flexibility's twist rate in place of the walls'. The factor is now taken at the laminate (R4.1a, R4.1c), the uniform beam's strains hold their growth under a shear force (R5.15a), and the part of a turn that
counts as curve falls to nothing between 30° and 45°. The repeat of that review found that $S$ of slim ellipses with off-axis plies and walls run to the section points was still up to 4 % further
off than in 0.25.0: two errors had cancelled there. The laminates of such walls do not close where the lines do, and (R4.1c) now closes them on every section, corners included. It also found that the stiffness of a
tapered GBT section could be negative. What its energy leaves out was taken on the prismatic strains.

**Stored results.** Six worked examples, stored again; all their checks pass at their tolerances. $S$ of the isotropic boxes of 03 and 08 moves by up to 0.11 %, towards the 2D section.
In 10 the beam's twist rate moves by at most 0.003 %. The restrained-warping decay length of the blade section of 18 and 19 goes from 0.22 to 0.21 chords. In 19 a square
box with equal walls had $S = 0$ to round-off and a decay length of $10^{12}$ m; it is now 0.14 m, the rectangle's. In 49 the thin-walled GBT rates move by up to 0.8 %.

**Why the tests missed it.** The checks against the 2D section compared $S$ for walls centred on their lines only. For caps off their lines
they compared the warping stiffness and inertia ([GB-011](#gb-011)), not $S$. No test drew one section on two sets of lines and compared more than the $6 \times 6$.

**Similar code.** The GBT section had the same fault. The solid engine has the strain in full. The term was in the axial strain of both sections already (GB-011).

**Regression tests.** In `tests/test_thin_walled_junctions.py`: `test_the_warping_shear_of_caps_off_their_lines_is_the_solid_sections`,
`test_the_warping_stiffness_does_not_depend_on_where_the_lines_are`, `test_the_warping_shear_of_a_curved_wall_in_straight_pieces` and `test_the_gbt_section_has_the_benscoter_warping_shear`; in
`tests/test_thin_walled_derivatives.py`: `test_gbt_matrices_of_walls_off_their_lines`; `tests/test_curved_off_lines.py`. For the faults of the earlier versions: `tests/test_line_curvature.py`,
`tests/test_thin_walled_tiny_walls.py::test_the_section_is_the_one_without_them` and `tests/test_thin_walled_junctions.py::test_gbt_of_a_box_with_every_wall_on_its_line`.

### GB-017

**Status:** Fixed for `junctions="faces"` in #541 and for the default in #549, found 2026-12-29 ([#561](https://github.com/samhughes-fea/anisotropic-section-model/issues/561)).

**Affected versions.** 0.22.0 and 0.25.0, both run, with the same numbers. Those between and earlier ones: not run. The default is affected.

**Symptom.** `benscoter_stiffness[6, :6]`, the couplings of the warping deviation `d` with the six beam strains, are wrong where a laminate is offset from its
reference line, and depend on where the line is drawn. On a made-up box without symmetry, 1 m by 0.25 m with walls of 6 to 30 mm, over the
square root of the two diagonal entries, they are up to 0.13 off the 2D section's. With balanced laminates they should be zero and are up to 0.07. The $6 \times 6$ and
the diagonal are not affected.

**Evidence.** The table in #561.

**Root cause.** The work of the beam strains' stress on $d$ was summed over the walls' lines. That leaves out what the walls' bending moments do on the warping
through their thickness, and with `junctions="faces"` what the flow does over the rigid arms.

**Fix.** The couplings follow from equilibrium (R4.1b), and so do their layup derivatives. #541 has it for `junctions="faces"` and #549 for the default, whose results move
where a laminate that is not balanced, or sits off its line, couples stretch with shear or bending with twist.

**Stored results.** None hold a coupling that moves.

**Why the tests missed it.** They compared the diagonal of the $8 \times 8$, or sections with symmetry, where most couplings are zero.

**Similar code.** The 2D section has the couplings from its own fields. The GBT section holds the rate of the axial stress in its amplitudes.
It had the matching fault for the lag of its amplitudes: it was measured from the amplitudes that balance the walls' shear alone, which with coupled laminates are not
those of a uniform beam. They are now measured from the uniform beam's (R5.15b). In the default this moves the entries at held amplitudes by up to 8 %.

**Regression tests.** `tests/test_faces_coupled_laminates.py::test_the_benscoter_couplings_are_the_2d_sections` and `tests/test_two_drawings.py`,
which draws random sections on two sets of lines.

### GB-018

**Status:** Fixed in #549, found 2026-12-29 ([#571](https://github.com/samhughes-fea/anisotropic-section-model/issues/571)). Defaults moved.

**Affected versions.** 0.22.0, 0.24.0 and 0.25.0, all run, with the same numbers. Those between and earlier ones: not run. The default is affected.

**Symptom.** `CrossSectionModes.n_sv_warping`, and with it the size of the thin-walled GBT matrices, can change when the section's axes are moved. A Z section with plies at 25° has
5 fields about its middle and 4 with its axes moved by (0.4, -0.3) m. A slit elliptical tube has 2 in place of 3. Of 384 random sections the 32 slit tubes are affected about their
own axes, and no other. The $6 \times 6$ and the Benscoter stiffness are not affected. With the warping free, the flexibility under constant forces stays exact, and shear entries of the Z
section move by under 1e-4 of their scale.

**Evidence.** The script in #571.

**Root cause.** Each section force's field was tested by itself, then scaled to one size, and the fields that were alike were thinned out by a second tolerance. Far from the shear
centre the shear forces and the torque all warp a section almost alike. What tells them apart, which is another field, fell under that tolerance.

**Fix.** The fields are combined first, over section forces whose strain energies add up (`warping_lag.energy_axes`). Those combinations do not depend on the axes, and the ones that the
section does not have come out at 1e-15 of the energy, against 1e-5 and more for the others.

**Stored results.** None move.

**Why the tests missed it.** They count the fields of sections about their own axes, and none of a slit tube.

**Similar code.** The rule for the solid section's fields ([SM-028](#sm-028)) is another one and was not changed here.

**Regression tests.** `tests/test_two_drawings.py::test_the_gbt_stiffness_does_not_depend_on_the_axes` and `test_a_slit_tube_has_three_warping_fields`.

### GB-019

**Status:** Fixed in #549, found 2026-12-29 ([#581](https://github.com/samhughes-fea/anisotropic-section-model/issues/581)). Defaults moved.

**Affected versions.** 0.23.0, 0.24.0 and 0.25.0, all run, with the same numbers. 0.21.0 and 0.22.0 are right. The default is affected.

**Symptom.** Slowest end effect of the thin-walled GBT section of an L, legs of 0.4 m, with plies at 25° in one and 10° in the other, by the direction of the section's axes:

| Version | 0 | 0.6 rad | 1.1 rad |
|---|---|---|---|
| 0.21.0, 0.22.0 | 0.254 m | 0.254 m | 0.254 m |
| 0.23.0 to 0.25.0 | 463 m | 67.7 m | 31.9 m |
| fixed | 0.254 m | 0.254 m | 0.254 m |

Of 352 random sections 19 are affected: every L and triangle with laminates that couple stretch and shear and walls run to the section points, and one L and one X (both ways) besides. The bending of the walls by a changing warping amplitude was up to a
thousand times too stiff. The $6 \times 6$, the Benscoter stiffness and the entries at held amplitudes of the beam strains are not affected.

**Evidence.** The script in #581.

**Root cause.** A warping field stands for the twist rate that is 1 on the torque's warping and 0 on the shear forces' (R5 section 3.15, added in 0.23.0). Where the torque's warping is a combination of
theirs there is no such field. The code then left out one shear force, the second in the section's axes, and measured the twist by the small rest.

**Fix.** Such a section has no field for the twist, as one whose torque does not warp it has none.

**Stored results.** None move.

**Why the tests missed it.** The tests of the term use boxes and channels, whose torque has a warping of its own, and no test turned a section's axes.

**Similar code.** The Benscoter section takes the torque's warping as a field of its own and is not affected. The solid section's fields are not chosen this way.

**Regression tests.** `tests/test_two_drawings.py::test_the_end_effects_do_not_depend_on_the_direction_of_the_axes`.

## Closed forms (CF)

### CF-001

**Status:** Fixed in 0.9.0 (#59). Golden numbers moved on purpose.

**Symptom.** `i_section_properties` returned the strong axis as `I_z`;
`channel_properties` put the shear centre between the centroid and the web; a non-square
rectangle's torsion constant was far too large.

**Root cause.** Swapped axes in the I-section and channel; the channel also left out the
flanges' parallel-axis term in `I_y`; the rectangle's `J_t` used `min * max^3` instead of
`max * min^3`.

**Fix.** `I_y = ∫z²` is the strong axis throughout; the channel uses the thin-walled
mid-line idealisation, with the shear centre outside the web.

**Verification.** `tests/test_closed_form.py` and [V1](../v/V1_closed_forms.md): the
rectangle's `J_t` within 0.5 % of the solid section, the channel against the thin-walled
analysis.

## Documentation (DC)

### DC-001

**Status:** Fixed, found 2026-12-04 while writing [R8](../r/R8_layup_derivatives.md).

**Symptom.** The `SectionAnalysisDerivative` docstring said its fields were per unit
change of the parameter "rad for an angle".

**Evidence.** `laminate_derivative` scales by $\pi/180$, and
`test_section_analysis_derivative_matches_central_differences` differences in degrees.

**Fix.** The docstring says per degree. No behaviour change.

### DC-002

**Status:** Fixed, found 2026-12-09 while writing worked example 46
([#171](https://github.com/samhughes-fea/anisotropic-section-model/issues/171)).

**Symptom.** `external.precomp.PrecompResult` has fields `x_sc, y_sc`, and the module
docstring says PreComp returns "the centres". Neither says what WISDEM's shear-centre output is.

**Evidence.** WISDEM's `precomp.properties` sets `y_sc = q11ya / eabar` (properties.py line
312): the modulus-weighted centroid of a first pass, not a shear centre. On example 46's
two-web blade section it is within 1 mm of PreComp's tension centre and 7 cm from the
solid section's shear centre.

**Fix.** The `PrecompResult` docstring says what `x_sc, y_sc` are, and that PreComp's GJ
leaves out the webs. No behaviour change.

### EX-001

**Status:** Fixed, found 2026-12-09 in the full suite on Windows
([#173](https://github.com/samhughes-fea/anisotropic-section-model/issues/173)).

**Symptom.** `tests/test_import_boundary.py` (two tests) and `examples/run_all.py` failed on
Windows with `UnicodeDecodeError: 'charmap' codec can't decode byte 0x81`.

**Evidence.** Both call `Path.read_text()` without an encoding, so Windows reads with cp1252.
`geometry_to_properties.py` and the example scripts hold UTF-8 characters. Linux CI reads
UTF-8 and never saw it.

**Fix.** `read_text(encoding="utf-8")` in both (#142). The two tests and `run_all.py --reuse`
pass on Windows without `PYTHONUTF8`.

### EX-002

**Status:** Fixed, found 2026-12-09 on GitHub CI
([#172](https://github.com/samhughes-fea/anisotropic-section-model/issues/172)).

**Symptom.** The full solve of worked example 44 failed on CI (Linux, Python 3.12) at
`solid L2.p1.thickness: d geometric within 1 % of the rebuilt section (#155)`.

**Evidence.** That check bounds the known SM-003 error, which is 0.91 % on the second-order
terms with Python 3.13. The central difference of those terms moves with platform round-off,
so a 1 % bound has too little margin.

**Fix.** The bound is 2 % (#167). It still catches a regression of the butt-joint error well
past what SM-003 records.

### EX-003

**Status:** Fixed (#257), found 2026-12-12 in the full suite on Windows
([#254](https://github.com/samhughes-fea/anisotropic-section-model/issues/254)).

**Symptom.** `tests/test_examples.py::test_example_rechecks_its_results[50_section_loads]` fails
on Windows. Without `PYTHONIOENCODING`, the example's check report raises
`UnicodeEncodeError: 'charmap' codec can't encode character '\u2212'`
(`examples/_shared/checks.py`, line 77). With `PYTHONIOENCODING=utf-8`, the example exits 0 but
the test fails with `TypeError: argument of type 'NoneType' is not iterable`.

**Evidence.** The example's stdout is a pipe, which Python encodes in the locale's code page
(cp1252) on Windows, and one of example 50's check labels holds a Unicode minus. The test's
`subprocess.run(text=True)` has no encoding either, so it decodes the child's UTF-8 output as
cp1252; the reader fails and `stdout` comes back as None. The same run fails on main. Linux CI
uses UTF-8 throughout and never sees it. `PYTHONIOENCODING=cp1252` reproduces it on Linux.

**Fix.** `examples/_shared/checks.py`, which every example imports, switches stdout to UTF-8 when
it is in another encoding. `tests/test_examples.py` and `scripts/validation.py` read the child's
output with `encoding="utf-8"`.

**Verification.** With `PYTHONIOENCODING=cp1252`, example 50 `--reuse` raised the error before
the fix and passes its 15 checks after it, and the example test passes.

### DS-001

**Status:** Fixed (#222), found 2026-12-11 ([#221](https://github.com/samhughes-fea/anisotropic-section-model/issues/221)).

**Symptom.** The docs `build` job fails on main from #216 (fe908fa): `sphinx-build -W` stops on
7 references it cannot resolve. Every pull request opened after it inherits the red job.

**Evidence.** The job log of run 48893558573 lists `HygrothermalSectionResponse`,
`HygrothermalState` and `LinearSectionField` in `ThinWalledSection.hygrothermal`,
`ThinWalledSectionAnalysis.hygrothermal` and `HygrothermalBeamLoad`. The same build fails
locally on fe908fa.

**Root cause.** The site is nitpicky. Those docstrings named their types by short names that
Sphinx cannot find from the page that documents them, and `HygrothermalSectionResponse` had no
API entry. The cloud session that wrote #216 did not run the docs build before it merged.

**Fix.** The docstrings name the types by their full paths, the API page documents
`HygrothermalSectionResponse`, and `docs/conf.py` ignores the module's type aliases in field
annotations.

**Verification.** `sphinx-build -W --keep-going -b html docs` builds clean.

### SM-023

**Status:** Fixed in #394, found 2026-12-25 ([#391](https://github.com/samhughes-fea/anisotropic-section-model/issues/391)).

**Symptom.** A box of 18 mm panels that carry on into 72 mm caps, the panels listed first, with
two sandwich webs on the caps: the mesh of `SectionMesh.from_thin_walled` is 30 % too stiff in
flapwise shear and 12 % in torsion with 6 elements along a wall, 43 % and 17 % with 12. The same
box with no thickness step is within 0.1 %.

**Evidence.** A tensor grid of the same material with no ties, converged to 0.1 %; found while
checking `junctions="faces"` (#388) on the section of SM-008.

**Root cause.** `_junction_ties` takes the first wall listed at a section point as the master
and clamps a slave node outside the master's strip into its nearest element. With the thinner
wall as master, the thicker wall's end face beyond it is tied to the thinner wall's corner.

**Fix.** Where two walls in line with different thicknesses are tied, the thicker one is the
master whichever is listed first (`_thicker_first`): the thinner wall's end edge lies on the
thicker one's, so every tied node is on its master. The box is within 0.7 % of the grid with 6
elements along a wall. `junctions="tie"` keeps the listing order, as documented.

**Regression test.** `tests/test_solid_section_mesh.py::test_a_thin_wall_listed_first_does_not_hold_the_end_of_the_thicker_wall_it_carries_on_into`
(the listing order and the mesh size no longer matter; 37 % apart before).

### SM-024

**Status:** Fixed in #433, found 2026-12-25 ([#397](https://github.com/samhughes-fea/anisotropic-section-model/issues/397)).

**Symptom.** A beam on a tapered section's mode basis (`solid_mode_basis` on
`SolidSectionAnalysis(taper_rates=)`, contract 3.13) misses the beam on the same stations' 6 × 6.
Box 0.3 × 0.12 m with 2 mm walls, cantilever 4 m, 16 two-node elements of 1d-fem's
`LinearGeneralisedModeBeamElement3D`, depth changing 1 %/m, beam basis; tip errors against
Timoshenko elements on each station's tapered 6 × 6:

| Scheme | w | θx | θy |
|---|---|---|---|
| One station basis, `stiffness + (x − x_s) stiffness_rate` over the member | +12 % | −2.2 % | −12 % |
| the same at 4 %/m | −200 % | −11 % | +236 % |
| A tapered basis per element (station at its centre) | −3.0 % | −2.2 % | +3.9 % |
| One basis, each station's exact tapered operators on its carried fields | −0.08 % | −12 % | +1.9 % |
| A prismatic basis per element | −0.10 % | −0.22 % | −0.03 % |

`reach` is 28 m at 4 %/m, so it does not flag the first scheme.

**Evidence.** 1d-fem's span check of its R23 step 4 (its #269); a prismatic 6 × 6 per station
agrees with the tapered one to 0.2 %, so the reference is not in question.

**Root cause.** The tapered basis keeps the
station's fields and writes its stiffness for those fields carried with the material points.
Carried fields are plane-section motions only at the station: a rigid rotation of a moved
section is outside their span unless the taper is a similarity, and the first-order rates give
such motions spurious, partly negative energy. A beam code that rebuilds the basis at each
station has plane-section amplitudes everywhere, but the station's stiffness (tilt and drift)
is not written for fields rebuilt per station, so the two differ at first order in the taper.

**Fix.** `solid_mode_basis(description="rebuilt")` and
`SectionAnalysis.from_solid(mode_basis_description="rebuilt")` (contract 3.23) give the tapered
station's matrices for fields rebuilt at every station, `U' = Φ q' + Φ_x q` with `Φ_x` the rate of
the station's own fields as `align_mode_basis` continues them
([R5](../r/R5_gbt.md) §3.16). The default stays the carried description, which is
the local first-order equation about one station and is now documented as that; it is not
for a span.

**Verification.** The third scheme of the table with 1d-fem's own element (beam basis, 16
elements), tip errors against the same reference:

| Depth rate | Basis | w | θx | θy |
|---|---|---|---|---|
| 1 %/m | carried | −3.0 % | −2.2 % | −3.9 % |
| 1 %/m | rebuilt | −0.12 % | −0.22 % | 0.01 % |
| 4 %/m | carried | −10.8 % | −10.6 % | −14.3 % |
| 4 %/m | rebuilt | −0.10 % | −3.5 % | 0.04 % |

The twist left at 4 %/m is the beam basis', which has no distortion for the taper to load (a
prismatic one gives the same). With two distortional modes the rebuilt basis is within 0.1 % of
the whole tapered body in twist, where a prismatic one is 2 % off (R5 §3.16).

**Regression test.** `tests/test_mode_basis_rebuilt.py::test_a_rigid_motion_strains_nothing` and
`::test_along_a_span_it_is_the_tapered_body`.

### SM-025

**Status:** Fixed in #418, found 2026-12-26 ([#417](https://github.com/samhughes-fea/anisotropic-section-model/issues/417)).

**Symptom.** On a section of shear-deformable walls (`solid.WallMesh`), a state that varies
through the wall is read at the wrong height: an aluminium tube with +25 K on its outer face and
−25 K on its inner one extends as if it were cooled by 25 K (−5.9e-4 where the 2D mesh gives
5e-6). States uniform through each ply are right.

**Evidence.** shell-fem's reference case R4 (heated elliptical tubes) and the 2D mesh of the same
walls.

**Root cause.** `PlyCoordinates` took a ply's faces from the extent of its elements' nodes along
the wall normal. The rows of a `WallMesh` are reference points and unit normals in turn, so the
extent is not the ply's thickness.

**Fix.** On a mesh with `heights`, the faces are those heights above the wall's reference line.

**Regression test.** `tests/test_wall_mesh_curved.py::test_a_temperature_gradient_through_the_walls_is_read_at_each_plys_own_height`
(free strains equal to the thin-walled engine's within 1e-4, symmetric, unsymmetric and off-axis
walls, on and off their reference lines).

### SM-026

**Status:** Fixed in #442, found 2026-12-26 ([#419](https://github.com/samhughes-fea/anisotropic-section-model/issues/419)).

**Symptom.** On shear-deformable walls (`solid.WallMesh`) the 6 × 6 of a pretwisted section whose
curved wall is drawn as many straight ones does not settle as the walls get shorter. Twist
flexibility (1e-7 rad/(N m²)) of an elliptical tube 0.4 × 0.2 m, 8 mm T300/5208 walls, twist 15°/m:

| Wall | | 32 walls | 64 | 128 | 2D mesh |
|---|---|---|---|---|---|
| [45/−45]s | before | 3.89 | 4.26 | 4.56 | 3.32 |
| | fixed | 3.31 | 3.30 | 3.30 | |
| [20]4 | before | 17.0 | 17.6 | 18.2 | 16.0 |
| | fixed | 16.0 | 16.0 | 16.0 | |

A curve drawn by a face of its wall (a laminate with an `offset`, as blade skins are) was wrong on a
straight beam too, and more so with more walls. Shear stiffness over the 2D mesh's, round tube of
mean radius 0.2 m, one 20° ply of T300/5208, reference line on the outer face:

| Wall | | 32 walls | 64 |
|---|---|---|---|
| 4 mm | before | 0.79 | 0.62 |
| | fixed | 1.00 | 1.00 |
| 30 mm | before | 0.33 | 0.28 |
| | fixed | 1.00 | 1.00 |

On the same tubes the axial and bending stiffnesses were 11 to 35 % low and the torsional one 21 to
62 %; all are within 0.2 % now.

**Evidence.** shell-fem's reference case R2 (pretwisted tubes) and the 2D mesh of the same walls.

**Root cause.** At a point where walls do not run in one line they share a full rotation vector.
Its part about the walls' mean normal turns their normals apart along the beam, by the sine of half
the turn, and only the walls' twisting moments resist it. They therefore vanish at every vertex
however small its turn, over about a third of a thickness on each side, and the number of vertices
grows with refinement. A wall whose material stands off its reference line carries its shear flow at
a distance from it, which is a twisting moment there, so the vertices cut the shear flow as well.

**Fix.** Two walls that turn by less than 30° share one tilted normal, on the line that halves the
turn (R2 section 3.12, (R2.18a)). Drawn corners are unchanged (R2 section 6).

**Regression tests.** `tests/test_wall_mesh_curved.py::test_a_pretwisted_curve_drawn_as_straight_walls_converges_to_the_solid_section`
and `test_a_round_tube_drawn_by_a_face_is_the_solid_tube`.

### SM-028

**Status:** Fixed in #530, found 2026-12-26 ([#431](https://github.com/samhughes-fea/anisotropic-section-model/issues/431)).

**Affected versions.** All with the `"solid_gbt"` mode basis, up to 0.25.0.

**Symptom.** `solid_mode_basis(kind="solid_gbt")` drops a pair of fields where a Saint-Venant
warping column happens to vanish, so two neighbouring stations can carry different numbers of
fields and `align_mode_basis` refuses them.

**Effect on results.** None wrong: the pair is refused with an error. Each section's own matrices
are right with either number of fields.

**Evidence.** A 0.3 × 0.12 m box of two 1 mm plies at 30° (`elements_along=4`, two modes) has 28
fields; with its nodes' depth scaled by 0.96 to 0.999 or 1.001 to 1.04, which makes the flanges
thinner or thicker than the webs, it has 30. The `"beam"` basis has 12 throughout.
`tests/test_mode_basis_alignment.py` builds these sections.

**Root cause.** The box has six Saint-Venant warping fields. Where its walls are equally thick, one is a
combination of the others but for 1e-6 of its size, and changes sign there; it is 1.7e-3 at a scale
of 1.04. `cross_section_modes._orthonormal` drops a direction below 1e-5 (1e-10 in the Gram
matrix), and its Poisson companion goes with it. No tolerance cures this. With a lower one the field
is kept at every depth, but about the depth where it vanishes it is another field: the bases of 0.999
and 1.0 then match by 0.49 only, and the twist's ply-angle derivative of a beam of 15° plies is off by a factor of 3.

**Fix.** The number is the caller's to fix along a beam. `solid_mode_basis(n_warping=)` and
`SectionAnalysis.from_solid(mode_basis_warping=)` keep that many warping fields, the best determined
ones (R5 section 3.6), and `align_mode_basis` says in its refusal which number to give. The rate
of the fields in a rebuilt basis (R5 section 3.16) takes the station's own number at the stations either
side, so it is no longer refused at such a depth. The defaults, and with them every result, are unchanged.

**Verification.** `tests/test_mode_basis_alignment.py::test_a_vanishing_warping_field_leaves_the_number_of_fields`
(numerics: with five warping fields the box has 28 fields at all nine depths, and the bases of 0.999, 1.0
and 1.001 match by more than 0.999), `test_a_vanishing_warping_field_on_a_rebuilt_basis` and
`test_number_of_warping_fields_in_the_contract_and_its_refusals`. Examples 43, 51 and 54 give the same results before
and after, to the round-off between two runs.

**Why the tests missed it.** They joined stations of boxes drawn anew at each size, whose walls stay
equally thick, and only with the `"beam"` and `"spectral"` bases. A box scaled in one direction was
tested on balanced walls only.

**Similar code.** The thin-walled `CrossSectionModes` drops directions by the same tolerance; its field count goes
into the GBT matrices, where the beam code fills a missing field with zeros, so nothing is
refused. `SolidCrossSectionModes` gives the GBT matrices of the 2D mesh the same way. A round tube's solid GBT fields
have the same symptom from another cause, round-off
([#529](https://github.com/samhughes-fea/anisotropic-section-model/issues/529), open).

**Left.** Layup derivatives of a basis with `n_warping` are not built (`mode_basis_derivative` gives the default
basis').

### SM-029

**Status:** Fixed in #457, found 2026-12-26 ([#456](https://github.com/samhughes-fea/anisotropic-section-model/issues/456)).

**Symptom.** The free strains of a tapered section (`SolidSectionAnalysis(taper_rates=)`, `hygrothermal`) under
heat, moisture or a residual strain hold a false twist where the section's nodes turn about the beam axis.
Free twist (1e-6 rad/m) of a 0.3 m x 0.02 m fibre block, 100 K, whose stations turn along the beam:

| Turn [rad/m] | before | fixed | exact `2 (a1 - a2) k` |
|---|---|---|---|
| 0.002 | -4.1 | -12.2 | -12.2 |
| 0.02 | 2015 | -122.0 | -122.0 |
| 0.05 | 31717 | -305.0 | -305.0 |
| 0.02, growing by 5 % per metre | 1994 | -122.0 | -122.0 |

The residual stress of the second row was 5.6 MPa, and is 0.01 MPa now (exact: none). Tapers whose
sections grow or shrink without turning change little.

**Evidence.** Shear-deformable walls and the 2D mesh disagreed by a factor of 3.5 on a cooled box that turns.

**Root cause.** Three, all in the first-order solution of R14 section 3f. (a) The growth of the eigenstress's
work along the beam, `x r_s'`, was given to the zeroth-order equation, and what balances it, `x E_x g`, to the
first. Each has a large torque. The state that the first one makes was carried on through `E_x`, which left a
term of higher order in the taper times a factor of 1e2 to 1e4. (b) The free beam strains are those of the
state's mass-weighted rigid fit, and the rate of its weights as the points move was left out (first order).
(c) The first-order state's section forces were taken with the tapered station's operators, while its equation has the
prismatic ones, and the lean of a pressed surface was solved with the zeroth order. Each leaves products of two
first-order terms without the rest of their order. They are torques of the fibres' stiffness against a small `GJ`: a block that
turns and grows kept a false twist of 1500e-6 with (a) and (b) alone. `SectionLoads` had it too: under pressure the twist of
the block that turns and grows was 32 % low, and 11 % high without growth.

**Fix.** The zeroth order takes the prismatic station's load alone, and all the taper changes of the load goes with
the operators' rates. The fit's rate is included. The solution is strictly of first order, from a hundredth of the taper scaled
up (R15 section 6b). The same in `hygrothermal_gradient`, `SectionLoads` and the layup derivatives.

**Regression tests.** `tests/test_hygrothermal_tapered.py::test_a_section_that_turns_along_the_beam_keeps_its_fibres_in_place`,
`tests/test_hygrothermal_derivative.py::test_free_strain_derivative_of_a_section_that_turns_and_tapers`
and `tests/test_section_loads_tapered.py::test_pressure_on_a_fibre_block_that_turns_along_the_beam`.
