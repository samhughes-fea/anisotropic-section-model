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
| [TW-015](#tw-015) | thin-walled | `junctions="faces"` cut a short wall at a curved trailing edge back past its own end | Fixed | #639 | Unreleased |
| [SA-005](#sa-005) | section analysis | `with_pretwist` makes the extension–twist coupling too large unless the section is thin and open: 6.4 times on a square bar, 2.4 on a 2:1 box | Open, warns | #631 | – |
| [SA-007](#sa-007) | strength | `SectionStrength.from_thin_walled(laminates=)` is accepted and ignored | Open | – | – |
| [SA-006](#sa-006) | section analysis | `with_taper` has no coupling of bending with twist: a bending moment twisted three made-up tapered boxes 4 to 46 times too little | Open, warns | #649 | – |
| [TW-010](#tw-010) | thin-walled | `junctions="faces"` cut a web at the edge of a cap back to the cap's inner face | Fixed | #534 | Unreleased |
| [TW-009](#tw-009) | thin-walled | `junctions="faces"` did nothing, without a warning, where a web is drawn in short pieces | Fixed | #534 | Unreleased |
| [TW-001](#tw-001) | thin-walled | `from_blade_mesh` refused in-plane elements and named walls by layer labels | Fixed | #50 | 0.8.1 |
| [TW-021](#tw-021) | thin-walled | With foam in the cells, a wall's interlaminar stresses under pressure depend on which way it is drawn | Open | – | – |
| [TW-020](#tw-020) | thin-walled | `slopes=` left out laminates that change along the beam: webs beside caps that thin read up to 17 % too low, without a warning | Fixed | #687 | Unreleased |
| [TW-018](#tw-018) | thin-walled | `pressure(fill=)` read the skin's stresses up to 62 % too low at the foot of a web thicker than the skin | Fixed | #674 | Unreleased |
| [TW-019](#tw-019) | thin-walled | Foam in the cells is missing from the walls' stresses under section forces: up to 11 % too low beside a web, webs up to 27 % too high | Open, way round tested | #681 | – |
| [TW-016](#tw-016) | thin-walled | A web that lands on foam with the glass beyond it is joined too stiffly, without a warning | Open, warns | #648 | – |
| [TW-014](#tw-014) | thin-walled | A curved or twisted section with all walls on one line returned round-off instead of an error | Fixed | #680 | Unreleased |
| [TW-013](#tw-013) | thin-walled | With the fix of TW-011, skins that part and touch again ahead of the trailing edge are joined over the first stretch only | Open | – | – |
| [TW-012](#tw-012) | thin-walled | With `junctions="faces"` a corner of a wall on its mid-line and one off it hung from two points | Fixed | #587 | – |
| [TW-011](#tw-011) | thin-walled | Too soft in torsion and flapwise shear at a trailing edge whose skins touch, with the shear centre too far forward | Fixed | #550 | Unreleased |
| [TW-008](#tw-008) | thin-walled | Through-thickness stresses inside a very short wall, and their layup derivatives, were round-off | Fixed | #501 | 0.24.0 |
| [TW-007](#tw-007) | thin-walled | One wall far shorter than the section gave the deformable section, and any curved one, a wrong stiffness and wrong strains | Fixed | #499 | 0.24.0 |
| [TW-006](#tw-006) | thin-walled | A deformable section kept its matrices dense, so a detailed one took far too much memory | Fixed | #386 | 0.22.0 |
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
| [SM-033](#sm-033) | solid mesh | `SectionMesh.from_thin_walled` ties web feet, without a warning, where walls are drawn in short pieces | Fixed | #586 | – |
| [SM-034](#sm-034) | solid engine | Round-off gave some round tubes a solid-GBT warping field they do not have | Fixed | #540 | Unreleased |
| [SM-035](#sm-035) | solid engine | `corners="straining"` makes joints of sandwich walls with off-axis faces far too stiff in shear, and leaves webs with a face on one side far too soft, without a warning | Fixed | #573 | Unreleased |
| [SM-036](#sm-036) | solid engine | Ply-thickness derivatives on a geometry kernel mesh are wrong where the skins are pressed into the trailing edge, without a warning | Open | – | – |
| [SM-037](#sm-037) | solid engine | Taking plies off a `WallMesh` section (`drop_mesh`, `delamination_release`) gives wrong numbers without a warning; other corner and ply-end calls stop with a bare `KeyError` | Fixed | #572 | Unreleased |
| [SM-038](#sm-038) | solid mesh | `section_mesh_from_cut` leaves the skins of a sharp or pinched trailing edge apart where they touch: too soft in torsion and flapwise shear | Open | – | – |
| [SM-039](#sm-039) | solid engine | Heat on tapered shear-deformable walls keeps the corners' laws of the station, so the free strains are wrong, without a warning | Fixed | #573 | Unreleased |
| [SM-040](#sm-040) | solid engine | Shear-deformable walls are too soft in shear where a sandwich web has its face on one side of the core: the web loses half of its shear stiffness or more | Open, warns | #580 | – |
| [SM-041](#sm-041) | solid mesh | The ANBA4 and OpenSG writers drop a tilted ply's tilt without a warning | Fixed | #575 | Unreleased |
| [SM-042](#sm-042) | solid engine | A section solved on its tapered beam is several times too soft where a thin tube changes its shape fast along the beam, without a warning | Fixed | #583 | Unreleased |
| [SM-043](#sm-043) | solid engine | Restrained warping of walls with `corners="straining"` leaves out the joints' energy: the stiffness hangs on the element length, up to 5 times too high | Fixed | #573 | Unreleased |
| [SM-044](#sm-044) | solid engine | A taper's effect on sandwich walls with `corners="straining"` hangs on the element length | Fixed | #573 | Unreleased |
| [SM-045](#sm-045) | solid engine | A tapered section with sharp corners or joints of sandwich walls comes out wrong with `corners="straining"` | Fixed | #636 | Unreleased |
| [SM-046](#sm-046) | solid engine | `gbt_decay_rates` and `benscoter_decay_rates` return false slow rates that move with `scale`, and can miss true ones at a small `scale` | Fixed | #616 | Unreleased |
| [SM-047](#sm-047) | solid engine | Ply and wall stresses, ply failure and interface stresses of a section solved on its tapered beam are read in axes that do not lean with the fibre, without a warning | Fixed | #620 | – |
| [SM-048](#sm-048) | solid mesh | `SectionMesh.from_thin_walled` left a corner open, without a warning, where two walls have different laminate offsets: far too soft in torsion | Fixed | #624 (refused since #623) | Unreleased |
| [SM-049](#sm-049) | solid mesh | `SectionMesh.from_thin_walled` counts material twice, without a warning, where walls lie inside each other away from their joints: too stiff and too heavy | Fixed, warns or refuses | #634 | Unreleased |
| [SM-050](#sm-050) | solid engine | A tapered section with solid walls comes out up to 7 % too soft with `corners="straining"`, without a warning | Fixed | #636 | never released |
| [SM-051](#sm-051) | solid engine | Derivatives of tapered walls with `corners="straining"` depend on the processor type | Fixed | #642 | Never released |
| [SM-052](#sm-052) | solid mesh | `SectionMesh.from_thin_walled` refuses a blunt trailing edge shorter than its skin as "inverted", by the number of plies and elements | Fixed | #651 | Unreleased |
| [SM-053](#sm-053) | solid mesh | `SectionMesh.from_thin_walled` refuses sharp edges between curved skins drawn in short pieces | Fixed | #655 | Never released |
| [SM-054](#sm-054) | solid mesh | A mesh with a wall shorter than its stack, tied at both ends, cannot be solved for some orders of the walls | Fixed | #666 | Unreleased |
| [SM-055](#sm-055) | solid mesh | The 2D mesh of a thick blunt trailing edge can have elements inverted at a corner, without a warning | Fixed | #671 | Unreleased |
| [SM-056](#sm-056) | solid mesh | `SectionMesh.from_thin_walled` refuses a turn that the stack is too thick for where the plies change between two walls in line | Fixed | #670 | Unreleased |
| [SM-057](#sm-057) | solid mesh | `SectionMesh.from_thin_walled` refuses a turn that the stack is too thick for as "inverted", by the number of elements along the walls | Fixed | #670 | Unreleased |
| [SM-058](#sm-058) | solid mesh | The 2D mesh of `SectionMesh.from_thin_walled` is too stiff in shear at 8 elements along a wall where plies couple shear with twist | Open, way round | – | – |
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
| [GB-014](#gb-014) | GBT, restrained torsion | With `junctions="faces"` the GBT shear stiffnesses and the Benscoter warping shear stiffness grew with the number of elements | Fixed | #596, #593 | – |
| [GB-015](#gb-015) | GBT, restrained torsion | The warping shear stiffness is too small where a wall's laminate is offset from its line (25 % with 70 mm caps inside their lines) | Fixed | #596, #601 | – |
| [GB-016](#gb-016) | GBT | Tapered GBT sections with `junctions="faces"` compared the arms of different walls where an arm vanishes at one station | Fixed | #557 | – |
| [GB-017](#gb-017) | GBT, restrained torsion | The Benscoter couplings of the warping with the beam strains, and the GBT stiffness at held warping, depend on where a wall's line is drawn | Fixed | #596, #593, #601 | – |
| [GB-018](#gb-018) | GBT | The number of thin-walled warping fields depends on where the axes are; a slit tube lacks one | Fixed | #596 | – |
| [GB-019](#gb-019) | GBT | End effects of an L or a triangle with angled plies are up to hundreds of metres long and depend on the direction of the axes | Fixed | #596 | – |
| [GB-020](#gb-020) | restrained torsion | With `junctions="faces"` and a web on a face, the warping shear stiffness depended on the section's axes and the number of elements | Fixed | #593 | – |
| [GB-021](#gb-021) | GBT | A clamped L with angled plies twists up to 1.8 times as much as a free one | Fixed | #596 | – |
| [GB-022](#gb-022) | GBT | With `junctions="faces"` the first distortional mode of an L or a Z with laminates off their lines is a rigid rotation | Fixed | #603 | Unreleased |
| [GB-023](#gb-023) | GBT | GBT elements without distortion modes on tapered open sections are up to 1.9 times too soft, without a warning | Fixed | #600 | Unreleased |
| [GB-024](#gb-024) | GBT | The 2D section's GBT modes bent the walls 1.6 times too much where the twist rate changes, on meshes with mitred corners | Fixed | #599 | Unreleased |
| [GB-025](#gb-025) | GBT | Thin-walled GBT modes depended on where the walls' reference lines are drawn: the first by up to 9 %, local ones 3.5 times, and local buckling loads came out up to 1.8 times too high | Fixed | #608 | next |
| [GB-026](#gb-026) | GBT | The signs of the GBT modes and warping fields of a symmetric section depended on round-off | Fixed | #606 | Unreleased |
| [GB-027](#gb-027) | GBT | Angle derivatives of thin-walled GBT sections are wrong, by a few per cent up to the size of the rate, where the ply's turn breaks a symmetry of the layup | Open (warned) | – | – |
| [GB-028](#gb-028) | GBT, 6 x 6 | With `junctions="faces"` a web whose reference line is off its middle is tied beside its own foot: modes and 6 x 6 move by about 1 % and 0.1 %, at worst 16 % and 3 % | Open | – | – |
| [GB-029](#gb-029) | GBT | Without shear-lag modes, open sections with caps of angled plies only are up to 47 % too stiff in torsion near a clamp | Open (warned) | – | – |
| [GB-030](#gb-030) | GBT | A GBT section on neighbouring sections (`gbt_neighbours`) twists wrongly under bending where its width changes along the beam | Open | – | – |
| [GB-031](#gb-031) | GBT | Where a warping field hardly lags behind the beam, the GBT stiffness held round-off of up to 1e-4 of its scale that depends on the processor | Fixed | #601 | Unreleased |
| [CF-001](#cf-001) | closed forms | `i_section_properties` and `channel_properties` mixed the axes; `rectangle_properties` J_t used max·min³ the wrong way round | Fixed | #59 | 0.9.0 |
| [DS-001](#ds-001) | documentation site | The docs build failed on unresolved references in the thermal and moisture docstrings | Fixed | #222 | 0.21.0 |
| [DC-001](#dc-001) | docs | `SectionAnalysisDerivative` said its angle derivatives were per radian; they are per degree | Fixed | this site | 0.11.0 |
| [DC-002](#dc-002) | docs | `PrecompResult.x_sc, y_sc` read as PreComp's shear centre; WISDEM returns its first-pass tension centre | Fixed | #167 | 0.20.0 |
| [DC-003](#dc-003) | docs | `external.precomp` said PreComp's `EI_flap` and `EI_edge` are about the tension centre; WISDEM takes them about the surfaces' centroid without the webs | Fixed | #544 | – |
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

### SA-005

**Status:** Open, warned about since #631. Found 2026-12-29 ([#628](https://github.com/samhughes-fea/anisotropic-section-model/issues/628)).

**Affected.** 0.2.0, the first release with `with_pretwist`, to 0.25.0. Sections from
`from_isotropic`, `from_thin_walled` and `from_solid`. Sections solved with their twist
(`initial_curvature`) are right.

**Symptom.** The modifier adds the extension–twist coupling $k\int E r^2 dA$, $k E I_p$ for an
isotropic section. The right first-order term is $k E (I_p - J_t)$. Given over right: 6.4 on a square
bar, 2.2 on a 2:1 rectangle, 1.04 at 10:1, 1.00 on a thin strip; 4.0 on a square box, 2.4 on a box of
0.4 m × 0.2 m, 1.4 on 0.8 m × 0.2 m. A round bar or tube gets a coupling and should have none.

**Effect on results.** A pretwisted beam untwists too much under tension and stretches too much under
torque, by about the same factor. The twist stiffness the modifier adds, $k^2\int E r^4 dA$, has the
same cause. `EA`, `EI` and `G J_t` of the straight section are right.

**Reproduction.** The script in #628.

**Root cause.** The modifier takes the fibre strain as $k r^2 \phi$ and leaves out the warping. The warping
pattern turns with the section, which strains the fibres by $k\,(z\,\omega_{,y} - y\,\omega_{,z})\,\phi$ in all.
That equals $k r^2 \phi$ only where the walls are thin and open. The docstring called the
warping's part second order in $k$; it is first order.

**Why the tests missed it.** The closed-form checks (Rosen's strip, example 41) use thin strips.
Example 40 compares boxes in normalised terms at 0.003 rad/m, where the coupling itself is under 1 %.
`test_open_section_agrees_with_the_station_modifier_and_a_closed_one_does_not` measured the gap on a
box and took it for a limit of the modifier, as U7 and R12 did.

**Warning.** `with_pretwist` warns where the warping's share, `J_t / I_p` or its like in shear stiffness, is above 5 %, and
where unbalanced plies shear under extension, which the modifier leaves out too (2.2 times too large on a channel of [30]
plies). It says which solve to use instead. Thin open walls of balanced plies are right within 1 % and do not warn.

**Similar code.** `with_curvature` has no such term to first order: extension and bending of an
isotropic section have no axial warping of their own. The quartic term is of rigid sections by definition (R11).

### SA-007

**Status:** Open, found 2026-12-31 ([#686](https://github.com/samhughes-fea/anisotropic-section-model/issues/686)) by reading.

**Affected versions.** 0.5.0, where the parameter appears, to main. Only main was run.

**Symptom.** `laminates` is a parameter of `SectionStrength.from_thin_walled` that nothing reads and the documentation does not name. Whoever gives it
gets the check of the section's own laminates, without a warning.

**Effect on results.** None in this repository: no example, benchmark or test gives it. Wrong for whoever relied on it.

**How to reproduce.** The script in #686.

**Fix.** Not made yet: deprecate the parameter, with a warning, then remove it.

**Why the tests missed it.** None gives the parameter.

**Similar code.** Not known yet.

### SA-006

**Status:** Open, found 2026-12-30; `with_taper` warns since #649 ([#644](https://github.com/samhughes-fea/anisotropic-section-model/issues/644)).

**Affected.** `section_taper` and `with_taper` from 0.2.0, `solid_section_taper` from 0.5.0, both to 0.25.0 and
main. 0.25.0 and main were run; the formula is the same in the releases before. Sections solved on their tapered beam (`taper_rates`) are right.

**Symptom.** The Resal coupling (R9.3) stretches a sloping fibre by $y'\gamma_{xy} + z'\gamma_{xz}$ and has no
entry between the twist rate and the axial and bending strains. A bending moment on a tapered section then twists it
wrongly, without a warning. The error vanishes only where the section, its taper and its walls are symmetric about the
bending axis.

**Effect on results.** Twist per unit bending moment on boxes 0.4 m wide with 10 mm caps and 3 mm webs, both web
depths falling by 2 % per metre, against the 2D section solved with its taper: 3.8 times too small with webs
0.24 m and 0.12 m deep, 3.7 with 0.20 m and 0.16 m, 46 with 0.20 m and 0.05 m. The bending stiffness and the shear strains
barely change. On cantilevers of 10 m whose first box halves its depth, or its depth and its width, a tip force moves the tip as the 2D sections say
within 0.1 %; the tip's twist is 0.10 and 0.26 mrad out, a third of it in the second case.

**Reproduction.** The script in #644.

**Root cause.** The derivation lets the section move sideways by the shear strains and leaves out that it turns, that its
torsional warping changes along the beam, and that a wall whose points slide along it shears its fibres when it stretches.
All three are of first order in the slope. The first alone, $(y z' - z y')\,\phi$, is not a fix: it is within 3 % where
the depth of a box falls, and 3 times too large where its width does.

**Why the tests missed it.** Every check of the coupling against an independent result is on a section and a taper symmetric about the bending axis
(`tests/test_taper.py`, example 42), where it is zero.

**Similar code.** `solid_section_taper` (R9.11) has the same formula, and `taper_derivative` its derivative.
`with_pretwist` leaves out the warping in the same way (SA-005): a turning section is one case of a moving one.

**A shell model of the same boxes** (6 m long, bent by a moment at the tip, twist rate at the middle) gives the first
three -4.6, -1.7 and -7.9 [1e-10 rad/m per N m], against -4.7, -1.6 and -9.5 for the 2D section solved with its taper. Where the
width falls by 2 % per metre from one side instead, it gives -3.1, -3.6 and -3.3 against -3.6, -4.8 and -2.4: a finite beam's
section also distorts, which no 6 × 6 shows. The GBT stiffness on neighbouring sections (`gbt_neighbours`), without distortional modes, gives
-4.7, -1.6 and -9.8 where the depth falls, and -1.7, -2.6 and +1.0 where the width does. It is a way round in the
first case only (GB-030, #653).

**Warning.** `with_taper` warns where the torque of the sloping walls under extension or bending is more than 0.001 of the
geometric mean of the two stiffnesses it joins (`tests/test_taper_twist_warning.py`). A `SectionTaper` read from a file's nine columns does not
know that torque, so it does not warn. No result changes.

**Fix.** Not done. All three parts together, from the walls' own solution at two stations, are within 10 % of the 2D
section's twist per unit moment on eight tapers of 1 % per metre. `SectionTaper` holds a 3 x 2 and a 2 x 2 block, which do
not fit them, and a beam code reads both from a file of nine columns. Until then solve the section with its
`taper_rates`, on a 2D mesh or on `WallMesh`, where the twist of a tapered beam matters.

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
carry on. The last gives no warning, as before. A warning and not an error, because sections with such a joint
have been solved so far, and the rest of the section is trimmed. Sections whose joints all had room keep their results
bit for bit.

The first form of this fix, never on `main`, told a corner from a turn by the height of the joint, which is 0 at a corner for a wall on its mid-line
([TW-012](#tw-012)). A corner with no room between such a wall and one off its line was then left for one of the two only. A box of 1.0 m by 36 mm with 30 mm caps
on their outer faces came out 31 % too stiff in edgewise shear and more than twice in torsion and flapwise shear. It reads `WallEnd.corner` now, and that box is as it was without the option.

**Stored results.** None in this repository: no example or benchmark uses the option, and of its tests only two hit the fault, on a joint
that really has no room (`tests/test_gbt_taper.py`, a sliver of a wall). Their results do not change. Stored blade beams were checked downstream. No result that is judged there is affected; stored
beams that use `junctions="faces"` without section distortion are, and will be solved again after the fix.

**Why the tests missed it.** Every test section had one piece per wall. The test with more elements along a wall used `n_sub`,
which divides a wall inside the analysis.

**Similar code.** `SectionMesh.from_thin_walled` had the same rule and the same fault, [SM-033](#sm-033), fixed in #586. The other rules that
compare with a wall's length were read too: the fold of a curved wall's face (`solid.wall_mesh._folds`) is about
each piece by nature, and the least element of the GBT frame is measured against the section. The new test also showed
[GB-014](#gb-014).

**Regression tests.** `tests/test_walls_in_pieces.py`: 2 to 33 pieces per wall against one, for mass, stiffness, warping, stresses,
layup derivatives, curved beams, GBT modes and shear-deformable walls. `::test_a_corner_with_no_room_is_left_whole_where_one_wall_is_centred` has the box above.

### TW-021

**Status:** Open, found 2026-12-31 ([#684](https://github.com/samhughes-fea/anisotropic-section-model/issues/684)) by drawing the same section's walls the other way round.

**Affected versions.** Commits 9bc9753 (#665) to main. No release, and nothing without `fill=`.

**Symptom.** The interlaminar stresses are integrated from a wall's bottom face, where they start at the pressure on it. The foam's traction is left out, so the stress at
one of the faces is wrong, and which one depends on the wall's direction.

**Effect on results.** Up to 0.13 MPa in `sigma_nn` and 0.08 MPa in shear at a pressure of 0.1 MPa, on a made-up aerofoil whose in-plane ply stresses reach
8 MPa. The error is about the size of the foam's traction. In-plane stresses are not touched.

**How to reproduce.** The script in #684.

**Fix.** Not made yet: start the integration at the traction that `PressureResponse.traction` knows, on whichever face the foam is.

**Stored results.** None.

**Why the tests missed it.** The interlaminar stresses of #674 are checked in the middle of the skin and on walls drawn one way.

**Similar code.** Hollow walls are right: a pressure on either face closes the balance through the wall.

### TW-020

**Status:** Fixed in #687, found 2026-12-31 ([#683](https://github.com/samhughes-fea/anisotropic-section-model/issues/683)) by comparing a made-up box with caps that thin along the beam with the 2D section.

**Affected versions.** Commits 2fd1812 (#656) to the fix. No release, and nothing without `slopes=`.

**Symptom.** A check with `slopes=` took the laminates as constant along the beam. A cap that gets thinner sheds axial force into the shear flows beside it; without
that the webs carry too little shear, on the unsafe side where the moment grows towards the thicker end. `slopes_to` has both sections' laminates and said nothing.
R9 section 6 had the limit in one line and the user manual did not.

**Effect on results.** Shear flow in the webs of a 1.0 m x 0.25 m box with 30 mm caps that lose 2 mm per metre, over the 2D section solved with its `taper_rates`:

| Box | Load | `slopes=` alone | with `ply_slopes=` |
|---|---|---|---|
| aluminium | 10 m outboard | -4 %, -3 % | +1 %, +1 % |
| the same, depth -2 % per metre | 10 m outboard | -4 %, -4 % | +2 %, +1 % |
| glass skins, carbon caps | 10 m outboard | -10 %, -10 % | -1 %, 0 % |
| glass skins, carbon caps | 20 m outboard | -17 %, -17 % | -1 %, 0 % |

The error grows with the moment for a given shear force. The skins between the webs read up to 20 % too high, and are within 7 % with the fix.

**How to reproduce.** The script in #683.

**Root cause.** The sections to either side of the station, whose difference gives the rates along the beam, were built with the station's laminates.

**Fix.** `ply_slopes=`, how far each ply surface moves along its wall's normal per metre (R9 section 3.10), and `ThinWalledSection.taper_to`, which gives both kinds of slopes. `slopes_to` warns
where the laminates differ. The plies' interlaminar stresses hand on what a sloping ply surface carries. Without `ply_slopes=` no result changes. A ply that ends is refused.

**Stored results.** None: no example, benchmark or golden value uses `slopes=`.

**Why the tests missed it.** Every tapered section of `tests/test_tapered_walls.py` kept its laminates, the 2D ones too.

**Similar code.** The 2D section takes it with its `taper_rates`, and tapered GBT sections have each station's laminates. `section_taper` and `with_taper` take one set of laminates too: their
coupling follows the slope of the fibres alone, and what a change of thickness adds to the 6 x 6 is not known yet.

**Regression tests.** `tests/test_tapered_walls.py`: `test_webs_beside_caps_that_thin_against_the_2d_tapered_section`, `test_a_wall_that_thins_hands_its_axial_force_on`,
`test_a_reference_line_that_crosses_a_uniform_plate_changes_nothing`, `test_laminates_that_change_are_taken_along_or_warned_about`.

### TW-019

**Status:** Open, found 2026-12-30 ([#679](https://github.com/samhughes-fea/anisotropic-section-model/issues/679)). The way round is documented and tested (#681).

**Affected versions.** Every version with thin walls; 280e862 and 1379b7b were run. The 2D mesh with the foam in it is right.

**Symptom.** Thin walls leave out foam that fills the cells, and say nothing, since the section does not hold it. Largest ply exposure over the 2D section's,
on a made-up aerofoil of 1 m chord with 8 mm glass skins, two webs, solid carbon caps and foam with a shear modulus of 50 MPa, and the same with the way round (strips 30 mm apart):

| Load | Tail skin | with strips | Front web | with strips | Rear web | with strips |
|---|---|---|---|---|---|---|
| Torque | -10 % | +1 % | +7 % | +2 % | +27 % | +4 % |
| Combined | -11 % | 0 % | +11 % | +2 % | +23 % | +3 % |

Flapwise shear stiffness is 12.7 % too low and torsion 3.7 %.

**Root cause.** The foam carries shear along the depth. It hands it to the skin near a web and takes it off the skin further away, so the skin's shear flow is not even along a cell.
`pressure(fill=)` has the foam under pressure only.

**Way round.** Walls of foam from skin to skin, as thick as they are apart (U9). They leave out the foam's shear along the chord. Peaks at the webs' feet stay outside the walls' theory.

**Similar code.** GBT and Benscoter sections take the same walls and leave the foam out too; not run with strips.

**Why the tests missed it.** The foam checks of #665 and #674 are under pressure.

**Check.** `tests/test_foam_fill.py::test_foam_drawn_as_strips_carries_its_shear_under_section_forces`.

### TW-018

**Status:** Fixed in #674, found 2026-12-30 ([#673](https://github.com/samhughes-fea/anisotropic-section-model/issues/673)) by comparing the foam fill of #665 with the 2D section.

**Affected versions.** Commits 9bc9753 (#665) to the fix. No release, and nothing without `fill=`.

**Symptom.** With foam in the cells, pressure bent the skin too little beside a web, without a warning. Bending stress of a 4 mm aluminium skin on foam of 60 MPa at the web's face, 1 bar:

| web | 2D section | before | fixed |
|---|---|---|---|
| 8 mm | 19.9 MPa | 16.5 MPa | 19 MPa |
| 24 mm | 20.4 MPa | 9.5 MPa | 20 MPa |

On a made-up aerofoil with 2 mm skins on 16 mm webs the largest ply exposure at the webs' feet was 0.08 where the 2D section has 0.16. The web's own stress at its foot was up to half too low. The shear stress through a skin
hung on the number of elements the wall is drawn in: up to 1.8 times too low.

**Evidence.** The script in #673.

**Root cause.** Two. The walls' joint is one point on their mid-lines and the foam ends at the web's face, so the skin over the web's thickness hung free between them. Its bending dies out over $(2D/E_f)^{1/3}$, so
at the web's face much of it had gone. And the pressure is solved on walls split finely round the foam, while the stress recovery took the rates along the wall from one polynomial over the element as drawn.

**Fix.** The part of a wall inside a joint beside foam does not bend round the section, but for the last $3t/2\pi$ at a web (R2 section 3.22), and reads the strains at the joint's face, so that evenly spaced points
do not miss the largest. The recovery takes the rates on the elements that were solved.

**Stored results.** None.

**Why the tests missed it.** The box of the comparison with the 2D section had walls and web of one thickness, 8 mm, that bend on the foam over 34 mm, and it compared bending and not shear.

**Similar code.** Hollow walls under pressure are frames on their mid-lines, whose moment at the joint's middle is above the one at its face: safe, and not changed. Local wall buckling refuses `fill=`.

**Regression tests.** `tests/test_foam_fill.py`: `test_skin_at_the_face_of_a_thick_web_against_the_2d_section`, `test_a_skin_in_short_pieces_over_the_web`, `test_shear_through_the_skin_on_unsplit_walls`.

### TW-015

**Status:** Fixed in #639, found 2026-12-30 ([#632](https://github.com/samhughes-fea/anisotropic-section-model/issues/632)) in a use of the option on a finely drawn section.

**Affected versions.** None released: 0.22.0, 0.23.0, 0.24.0 and 0.25.0, all run, cut no wall so. It came with the fix of [TW-009](#tw-009) (#534). `WallMesh` has it with
the same option. The default `junctions="points"` and the 2D mesh's default do not have it.

**Symptom.** Where two skins that curve meet at a sharp edge and are drawn in short pieces, the first piece's material starts beyond its
end, for example from 18.7 mm to 15.9 mm along it. The section is solved, without a warning. Only `point_at` stops, with "is outside wall 1".

**Effect on results.** Made-up section: E-glass skins of [45/-45/-45/45] on their inner side of the lines, which leave the edge at 35° to the chord, curl to 5° on a radius of 70 mm in `n` pieces
and run on straight for 0.45 m. Torsional stiffness [kN m2]:

| Skin, `n` | thin walls, before | fixed | `WallMesh`, before | fixed | pieces cut so |
|---|---|---|---|---|---|
| 10 mm, 4 | 243.9 | 244.0 | 243.5 | 243.6 | 0 |
| 10 mm, 30 | 243.7 | 243.7 | 243.1 | 243.3 | 2 |
| 10 mm, 60 | 243.7 | 243.7 | 178.0 | 243.3 | 2 |
| 20 mm, 4 | 343.1 | 343.2 | 339.9 | 340.5 | 2 |
| 20 mm, 12 | 342.3 | 342.4 | 249.5 | 339.9 | 2 |
| 20 mm, 30 | 342.1 | 342.5 | 265.0 | 339.9 | 4 |

The derivative for a ply thickness that grows from one face of the laminate was wrong by factors of 100 and more in every section with such a piece. It
was also up to 0.1 % off without one, because it held the points that slide.

Sections with no such piece move too, by up to about 1 % of a diagonal entry, where the cut takes a whole curve and part of a long piece behind it. The pieces shared what was left
evenly, so the curve's points went out along the long piece and the curve was lost. Skins that leave a sharp edge at 35° and 14° and curl to 20° and 8° on a radius of 120 mm, 16 mm thick, in `n` pieces, against 48 pieces:

| `n` | mass, before | fixed | chordwise shear, before | fixed | flapwise shear, before | fixed |
|---|---|---|---|---|---|---|
| 3 | −0.98 % | −0.24 % | −1.35 % | −0.32 % | +1.25 % | +0.29 % |
| 6 | −0.65 % | −0.01 % | −0.89 % | −0.02 % | +0.82 % | +0.02 % |
| 12 | −0.32 % | −0.01 % | −0.43 % | −0.01 % | +0.39 % | +0.01 % |

The edgewise bending stiffness about the section's own neutral axis was 3.1, 2.1 and 1.0 % too low with 3, 6 and 12 pieces and is 0.75, 0.04 and 0.02 % too low now.

Against the exact area of such sections the mass is within 0.33 % now and was within 0.38 %. The 2D section does not tell the two apart: thin walls differ from it by 1 % to 4 % in the shear stiffnesses there, more
than the fix moves, and each is the closer one in some entries.

**How to reproduce.** The script in #632.

**Root cause.** The points between short pieces slide along the wall onto its own material. The first piece then ran from the corner, which stayed, to a point farther
round the curve, so it had another direction than before. The cut depends on the direction, was worked out again on the moved section, and could come out longer than the
piece. Even where it did not, the piece met the next one at a kink the skin does not have, where both were cut once more.

**Fix.** The corner is found where the mid-planes of the pieces that are there meet, and its section point moves so that both walls keep their direction
(`junctions._meeting`, R2 section 3.11). The pieces share the wall in the proportions they are drawn in, no longer evenly, so a long straight piece does not stretch the curve. Room is checked on the section
as moved. Skins that curve until they are less than 17° apart are left at the section point, with a warning, as 36 mm skins on that section are. A wall that still has no
material raises `ValueError`. The error alone was not enough: finely drawn sections whose stiffness was right to 0.1 % would have been refused. Thickness derivatives move the points too.

**Why the tests missed it.** The tests of #534 had straight walls, one bend, or a curl of too large an angle, which is left alone. None read the walls' own lengths on a curved corner,
and none drew one finer and finer.

**Similar code.** `WallMesh`, the tapered GBT stations and the thickness derivatives use the same rules and are fixed with them. A web whose own foot curves within the depth of the cut keeps its
section point, so its first piece is still a chord. It is now left at the point, with a warning, where that costs a piece its room.

**Check.** `tests/test_walls_in_pieces.py`: the curl in 4 to 60 pieces with thin and shear-deformable walls, against the 2D section, its thickness derivatives and a tapered beam, a 0.5 mm piece in a
34 mm wall, a curl in 6 and 24 pieces, pieces that keep 1 mm to 0.1 µm of material, and the error.

### TW-016

**Status:** Open, found 2026-12-30 ([#643](https://github.com/samhughes-fea/anisotropic-section-model/issues/643)). A warning names such webs (#648), since #682
also where a thin layer of glass lies under the web: from 30 % of its shear stiffness lost, not 50 %. With 2 mm of the skin's 6 mm of glass under it, a box was 11 % too stiff in shear along the web and no web was named.

**Affected versions.** 0.20.0, 0.22.0, 0.24.0 and 0.25.0, all run, the same number in each. `ThinWalledSectionAnalysis` with either `junctions=`, and `WallMesh` with rigid corners, its default. With `corners="straining"`
0.24.0 and 0.25.0 had it too; the joints' law of #573 cures it. The 2D mesh is not affected.

**Symptom.** A web stands on the foam inside a skin whose glass lies on the far side. The walls are joined as if it stood on the glass, so the section is too stiff in torsion and in shear along the web.

**Effect on results.** A made-up box of 1.0 m x 0.3 m, isotropic glass and foam, one web (code to code, against this package's 2D mesh). Torsional stiffness in MN m²:

| | web on foam | web on glass |
|---|---|---|
| 2D mesh | 5.22 | 6.30 |
| thin walls, `points` / `faces` | 6.35 / 6.00 | 6.24 / 6.25 |
| `WallMesh`, rigid / straining corners | 6.34 / 5.25 | 6.23 / 6.28 |

The shear stiffness along a web suffers more: a 0.7 m x 0.3 m box with a web in the middle, over the 2D mesh: 1.61 with 20 mm of foam, 1.34 with 5 mm, 1.23 with 1 mm of glass
inside the 20 mm, 1.03 with half of the glass inside. No result moves. The warning names no web in worked examples 42, 46 and 62, which have sandwich skins.

**How to reproduce.** The box is in #643 and in `tests/test_web_on_foam.py`.

**Root cause.** The web's shear flow crosses the foam under a foot as wide as the web and slips there. The walls have no such slip. `junctions="faces"` has that of the skin's turn under the foot (R2 (R2.13)), a part of it.

**Not [SM-040](#sm-040).** There the web itself has its face on one side of its core, and the section is too soft.

**Workaround.** The 2D mesh, or `WallMesh` with `corners="straining"`.

**What a fix needs.** The slip of (R2.38) at each foot. That moves default results, so it needs the maintainer's yes.

**Why the tests missed it.** Their sandwich skins have glass on both sides of the core, which spreads the flow, or webs on solid caps.

**Similar code.** A corner of two walls with different laminates can have it too. The walls do not say which of them runs through, so it is not named (U7). On the first box with a rear wall that ends on the
caps' foam, thin walls are 83 % too stiff in torsion against the 2D mesh.

**Check.** `tests/test_web_on_foam.py`: the warning names these webs and no others, and its estimate is within a quarter of the solved joint's.

### TW-014

**Status:** Fixed in #680, found 2026-12-29 ([#630](https://github.com/samhughes-fea/anisotropic-section-model/issues/630)).

**Affected versions.** 0.21.0, the first release with `initial_curvature` on thin walls, to 0.25.0 and main.

**Symptom.** Walls all on one line have no shear stiffness across it. The straight `ThinWalledSectionAnalysis` refuses
their 6 × 6. With `initial_curvature` the stiffness and flexibility come back without a warning: right at some rates and
round-off at others, between nine times and many powers of ten off.

**Effect on results.** Only sections that are a single straight line. An L, a channel and a line bent by 1 mm in 200 mm
agree with the 2D section within 2 %.

**Reproduction.** The script in #630.

**Root cause.** The check of the straight 6 × 6 (`_straight_stiffness`) is not made on the curved one.

**Why the tests missed it.** The curved solve is tested on boxes, I-sections and tubes.

**Fix.** `initial_curvature` refuses a section whose walls are all on one line, to 1e-6 rad, for either `hoop`. The straight section is as
before. No other result changes.

**Stored results.** None.

**Similar code.** Shear-deformable walls (`WallMesh`) and the 2D mesh carry shear across the line.

**Check.** `tests/test_thin_walled_initial_curvature.py::test_walls_on_one_line_are_refused`, which also solves a line bent by 1 mm.

### TW-013

**Status:** Open, fix in draft #568. Found 2026-12-29 ([#567](https://github.com/samhughes-fea/anisotropic-section-model/issues/567)) by a downstream check of #550.

**Affected versions.** No release. It is in the fix of TW-011 (#550), which is not merged. 0.25.0 and main have no lines across touching skins at all.

**Symptom.** Skins that are thin at the trailing edge and thicker just ahead can part and touch again. The lines that let shear flow cross stop where the
skins first part, and skins apart at the base but touching farther forward get none, without a warning. The section is too soft in torsion and flapwise shear.

**Effect on results.** Made-up section 0.6 m long whose skins touch over 20 mm and again over 120 mm, against the solid section: GJ -16 %, flapwise shear
stiffness -28 %, shear centre 49 mm off (-20 %, -32 % and 62 mm with no lines at all). The answer also jumps by 5 % in GJ where the thin skins just part.
Sections whose skins touch over one stretch are not affected.

**How to reproduce.** The script in [#567](https://github.com/samhughes-fea/anisotropic-section-model/issues/567), on the branch of #550.

**Root cause.** The search for the contact walks forward from the edge and ends at the first gap.

**Why the tests missed it.** All of them have skins of one thickness, which part once.

**Similar code.** `solid.WallMesh` takes the same contacts (#554) and has the same fault.

**Fix.** In #568: look at every piece between two wall ends of either skin. GJ is then within 1.2 % of the solid section and the shear centre within 4 mm,
with thin and shear-deformable walls alike.

**Check.** `tests/test_skin_contact_stretches.py`, in #568: the stretches against closed-form lengths, and the stiffness against a solid section.

### TW-012

**Status:** Fixed in #587, found 2026-12-29 ([#547](https://github.com/samhughes-fea/anisotropic-section-model/issues/547)).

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

### TW-011

**Status:** Fixed in #550 for thin-walled sections, open for `solid.WallMesh`. Found 2026-12-29 ([#542](https://github.com/samhughes-fea/anisotropic-section-model/issues/542)) by the check of the trailing edge against the solid section ([V16](../v/V16_trailing_edge.md)).

**Affected versions.** 0.25.0 and main, both run. The walls of a pinched trailing edge, which have the fault too, are older; versions before 0.25.0 were not run.

**Symptom.** Where the two skins of a closed section touch at its trailing edge, thin walls are too soft in torsion and in
flapwise shear, and put the shear centre too far forward, without a warning. EA, the bending stiffnesses and the mass are within 0.2 %.

**Effect on results.** Made-up sections of 1 m chord with glass skins and nothing else, against the solid section:

| Section | GJ | flapwise shear stiffness | shear centre |
|---|---|---|---|
| NACA 0024, 3 mm skin | -0.5 % | -0.9 % | -4 mm |
| NACA 0024, 9 mm skin | -1.5 % | -2.6 % | -12 mm |
| NACA 0012, 3 mm skin | -1.1 % | -1.7 % | -10 mm |
| NACA 0012, 9 mm skin | -3.4 % | -6.2 % | -28 mm |
| NACA 0012, 9 mm skin, pinched | -2.3 % | -4.3 % | -20 mm |
| 12 % thick, 9 mm skin, 10 mm blunt base | -2.2 % | -4.2 % | -20 mm |

**How to reproduce.** The script in [#542](https://github.com/samhughes-fea/anisotropic-section-model/issues/542).

**Root cause.** In the solid section the shear flow crosses from one skin to the other where they touch. On thin walls it runs on
to the vertex where the mid-lines meet, through skins that get thinner. Walls put across between the two skins there, stiff in shear only,
take the NACA 0012 with 9 mm skins to +0.5 % in GJ, +0.8 % in shear and +1 mm.

**Why the tests missed it.** The bond's rule (#441) was checked against the solid section by how far it moves the stiffness (0.1 to 0.5 % in GJ),
and R1 recorded that, not the whole difference. The shear centre was not compared.

**Similar code.** `solid.WallMesh`, still open there, takes the same walls and has the same fault (NACA 0012, 9 mm skin: GJ -3.8 %, shear centre -31 mm). The solid section does not have it.

**Fix.** Lines across between the two skins wherever they touch, stiff in shear only, with a stiffness that follows from the exact
solution of a strip whose flow leaves through one face ([R1](../r/R1_thin_wall.md) section 3.10, `thin_walled.skin_contact`). The wall strains of a tapered
section have the lines too ([R9](../r/R9_pretwist_taper.md) section 3.10), and the warping shear stiffness leaves them out as the 2D section does ([R4](../r/R4_restrained_torsion.md) section 3.1). It moves the default
results of sections whose skins touch at a trailing edge, sharp or blunt, pressed or pinched. `trailing_edge_bond="omit"` is unchanged.
On the sections above GJ is within 0.13 %, the shear stiffness within 0.3 % and the shear centre within 1.5 mm.
The classical values and GBT's distortional modes keep the old path.

**Check.** `tests/test_trailing_edge_thin_vs_solid.py::test_the_torsion_and_shear_of_the_trailing_edge` against the solid section, medial and
pinched and with a blunt base, which fails before the fix, and `tests/test_skin_contact.py`.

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

**Symptom.** A beam model of a blade with one detailed section per element ran out of memory
once the standard section became the deformable one. Its memory grows with the square of the
number of unknowns, and is about nine times the rigid section's.

**Root cause.** `ThinWalledSectionAnalysis` kept its matrices dense, although a wall element couples
only its own nodes. The deformable section has three times the unknowns, so nine times the memory.

**Fix.** The matrices are assembled and kept sparse. The memory now grows with
the number of walls: a section of over 1500 unknowns keeps under 20 MB. Results are the same to
round-off.

**Verification.** `tests/test_deformable_section.py::test_a_section_of_thousands_of_unknowns_keeps_little_memory`
fails before the fix.

### TW-005

**Status:** Fixed 2026-12-24 ([#383](https://github.com/samhughes-fea/anisotropic-section-model/issues/383), [#384](https://github.com/samhughes-fea/anisotropic-section-model/pull/384)).

**Symptom.** In a wall far shorter than it is thick, as near a blade's trailing edge,
`SaintVenantRecovery` of the deformable section gave a through-thickness stress `sigma_nn` that was
all round-off, many orders of magnitude too large, and so was a ply check there. `tau_sn` in that
wall was wrong too. Stiffness and in-plane stresses were right.

**Root cause.** `kappa_ss` was evaluated from the wall ends' absolute movement in the plane, so the
round-off of the rigid part was divided by the square of the wall's length. The `s` rates then came
from a stencil 0.001 of the wall wide, and the second rate divided that round-off by the square of
the step.

**Fix.** The rigid movement of the wall's first end is taken off before the strains are evaluated
(`_GaussPoint.warping_strains`), and the `s` rates are those of the polynomial through points over
the whole wall element, which is exact for the element's fields (`stress_recovery._field_rates`).
A cut corner with a very short wall now gives the uncut corner's stress.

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

**Update 2026-12-30 (#677).** It reaches strength checks: the default walls give webs in 50 mm caps 3 to 12 % too little shear flow, the
unsafe side. `"faces"` is right there, and since #678 on tapered sections too (`SectionStrength.from_thin_walled(slopes=)`).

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
in short straight pieces it ties the web's foot into that wall instead, without a warning. On the box of #526 (70 mm caps, two 20 mm webs) with
8 pieces per wall the mass is 3.0 % too high, the flapwise shear stiffness 17 % and the torsional stiffness 12 % too low. With
leaning webs it starts at fewer pieces (7 there, not 4), and the errors are 3.7 %, 20 % and 13 %.

**It also happens at sharp edges.** Where two skins meet at 18° to 37° with no web, one stands on the other's face, and drawn in short pieces it was tied as well: both skins run to the point and their
material counts twice there. With 20 mm skins 0.4 m long that meet at 20°, 30 pieces each (#655), the area is 7 % too large, the flapwise shear stiffness about 40 % and the torsional stiffness about 20 % too low.

**And in thin walls with `corners="straining"`** (0.24.0 and 0.25.0): the small 2D corner that gives the joint's law draws each wall in three pieces, so its edge was tied too, at 20° to 30°, with 9.1, 7.4 and 6.3 % too much area at
20°, 25° and 30° (right at 16° and 40°). It hardly moves a result. On a triangle 0.3 m long with 10 mm walls, isotropic, ±45° glass and 0/45 carbon, the section's stiffnesses with that corner and with one drawn whole differ by at most 3e-4
(isotropic: not at all). What else changed in those stiffnesses since 0.25.0, up to 16 % in flapwise shear, is the new law of the joints ([SM-035](#sm-035)), not this.

**Evidence.** The script in #528.

**Root cause.** `solid.mesh._wall_feet` leaves a joint to the ties where a wall would keep less than a fifth of its length,
and takes the length of the drawn piece at the joint. A leaning web's foot also has to fit on one piece of the wall under it.

**Fix.** Pieces of one laminate that carry on through mitred points, each within 30° of the one before, are one wall here too, and the whole
wall has to have the room (`solid.drawn_pieces`). The points between its pieces slide along it so that every piece keeps a strip of its own. Where a slid piece
would fold on the inside of a tight bend the foot is left to the ties, as before. Walls that overlap and are tied are now named in a `UserWarning`: joints without room,
three or more walls with no two that carry on, four or more walls. Meshes whose feet all had room are the same, bit for bit.

| That box, flapwise shear stiffness (one over its flexibility) [N] | before | after |
|---|---|---|
| upright webs, 1 to 7 pieces per wall | 2.504e8 to 2.509e8 | the same |
| upright webs, 8 | 2.074e8 | 2.504e8 |
| upright webs, 16 and 33 | tied | 2.491e8, 2.486e8 |
| leaning webs, 7 | 1.554e8 | 1.920e8 |

The rest of the spread is the finer mesh along the walls.

**Stored results.** Worked example 46 (thin walls against PreComp) moves. Its section is drawn in 470 walls, and both feet of the front web stood on pieces of 2 to 7 mm, tied. Its 2D reference is now
0.3 % lighter, 0.3 to 0.4 % softer in extension and bending, 1.1 % in torsion and 2.9 % in flapwise shear, and its shear centre moves by 10 mm. Every check of the example still holds at
its tolerance. No other example, no V page, no golden number and no tolerance rests on such a mesh: every test file that calls the mesher and the 24 examples that
use it were run with a trace. Whether a stored result downstream does is not known yet.

**Why the tests missed it.** They mesh walls drawn in one piece; the joint without room in `tests/test_wall_feet.py` was there on purpose.

**Regression tests.** `tests/test_mesh_walls_in_pieces.py`: 4 to 16 pieces per wall against one, feet on curved walls, the nodes' velocities with the ply thicknesses, the warning.

**Workaround.** Before the fix: draw each straight wall in one piece and use `elements_along`.

### SM-035

**Status:** Fixed in #573, found 2026-12-29 ([#532](https://github.com/samhughes-fea/anisotropic-section-model/issues/532)).

**Affected versions.** 0.24.0, the first with the law of a joint of three walls (#476), and 0.25.0. Only
`WallMesh.from_thin_walled(corners="straining")`; no default.

**Symptom.** Against the 2D mesh, on made-up sections:

| | before | fixed |
|---|---|---|
| two-cell box of 0.4 m by 0.2 m, 1 mm T300/5208 faces at 45° on a 10 mm foam core: edgewise shear stiffness | +58 % | -1.1 % |
| the same: slowest decay rate | +14 % | 0.0 % |
| the same with another carbon: edgewise shear stiffness | +38 % | -2.8 % |
| two-cell box of 1.2 m by 0.4 m, a web with its face on one side of the core: flapwise shear stiffness | -20 to -26 % | -0.1 % |

**Evidence.** The script in #532.

**Root cause.** The law of a corner was a small 2D section of it less laminate theory. Next to its end a wall's normal turns
along the beam over a length of 0.3 thicknesses in a solid laminate and 3 to 4 in a sandwich (R2.24f). Shear-deformable walls do that
themselves, so the law counted it twice. A term meant to take it off again (`_layer`) was wrong for walls that run through a joint. And nothing
held the end of a web's normal to the wall it stands on, so the web's twisting moment dropped to zero there.

**Fix.** The small section is compared with the same corner made of shear-deformable walls, by the work of the forces at its ends (R2.24e), and
the normals are bonded to the walls they meet (R2.24g). Every sharp corner and joint of three walls uses it (`solid.wall_joint_cell`).
A joint of three walls that cannot be drawn as a 2D section, a web between unlike skins for example, keeps its angles but has the bonds and
the walls' part of the law; on the box of #570 with unlike skins its web was 31 % too soft and is within 1 %. A `UserWarning` names such joints, and those of four or more walls.

**Stored results.** Example 64: the twist of its five sharp boxes under pressure moves by up to 1.5 %. No golden value.

**Why the tests missed it.** The joint tests with straining corners had solid laminates only, and the sandwich case of `tests/test_wall_mesh_faces.py`
has rigid corners. No test had a web with one face.

**Similar code.** Corners in small steps (`CornerLaw`) come from laminate theory and have no such term. Rigid corners have the second half of the
fault, [SM-040](#sm-040). The Kirchhoff walls have no normals that turn on their own.

**Regression tests.** `tests/test_wall_joint_sandwich.py`.

### SM-039

**Status:** Fixed in #573, found 2026-12-29 ([#569](https://github.com/samhughes-fea/anisotropic-section-model/issues/569)) by the check of SM-035.

**Affected versions.** 0.25.0, the first in which tapered walls take thermal loads (#507). Only `corners="straining"` with `taper_rates` and a
thermal or moisture load, where the angle between two walls changes along the beam.

**Symptom.** On a 0.4 m by 0.2 m box with 4 mm [20/−20]s walls whose upper wall slides sideways by 5 mm per metre, cooled by 100 K, the taper gives
a twist rate of −34.8e-6 rad/m, against −50.0e-6 on the 2D mesh. Fixed: −50.3e-6.

**Evidence.** The script in #569. A field of free strains that a tapered box can follow without stress has to come back as it is; it did not.

**Root cause.** `SolidSectionAnalysis._moved` made the sections a step ahead and behind with `dataclasses.replace`, which keeps the
corners' laws. The stiffness side takes their change along the beam.

**Fix.** The mesh makes its own moved copy (`SectionMesh._with`), and walls find their laws again.

**Stored results.** None.

**Why the tests missed it.** `test_cooling_a_tapered_box` allowed 1.2e-6 per metre and was 0.9e-6 off, a fifth of what it measures. It now allows 0.05e-6. It also left the twist rate out.

**Similar code.** Every other place that copies a mesh with moved nodes was read. The second-order taper keeps the laws on purpose (R2 section 3.19). The derivatives of
walls draw the walls anew.

**Regression tests.** `tests/test_wall_mesh_tapered.py::test_cooling_a_tapered_box` and `::test_free_strains_a_tapered_box_can_follow_make_no_stress`.

### SM-036

**Status:** Open, found 2026-12-29 ([#543](https://github.com/samhughes-fea/anisotropic-section-model/issues/543)) by the check of the trailing edge ([V16](../v/V16_trailing_edge.md)).

**Affected versions.** 0.25.0 and main, both run, with geometry kernel 0.9.19. 0.22.0 is the first that reads these rates.

**Symptom.** The derivative of a kernel-meshed section (`SectionMesh.from_kernel`) for a skin ply's thickness is wrong, without a warning, where
the skins are pressed into the trailing edge, bonded or pinched.

**Effect on results.** NACA 0012 of 1 m chord with 9 mm glass skins, first ply of both skins, against the section built again: 39 % off in the flapwise
shear stiffness, 10 % in GJ, 7 % in the chordwise bending stiffness, 1.7 % in EA. Stiffness, stresses and ply-angle derivatives do
not use the rates. No stored result of this repository is known to be affected.

**How to reproduce.** The script in [#543](https://github.com/samhughes-fea/anisotropic-section-model/issues/543).

**Root cause.** The mesh's node rates (`SectionMesh.velocities`) are the kernel's `thickness_velocities`, which do not follow the pressed skins
(its BG-274, [implicit-geometry-kernel#675](https://github.com/samhughes-fea/implicit-geometry-kernel/issues/675)). With the rates of a mesh built again
the derivative is right within 0.4 %, so the derivative itself is not at fault.

**Why the tests missed it.** The derivatives on kernel meshes were checked with the kernel's own rates, never against a section built again at its trailing edge.

**Similar code.** `SectionMesh.from_thin_walled` moves its own nodes and does not press skins. The thin-walled engine's derivatives leave out what a
pressed laminate does (R8 section 6, a stated limit).

**Fix.** In the kernel, not made yet. Until then take a skin's thickness derivative by building the section again.

**Check.** `tests/test_trailing_edge_thin_vs_solid.py::test_the_solid_derivative_with_the_kernels_node_rates`, an expected failure. It is not strict, because it
passes as soon as the kernel is right.

### SM-037

**Status:** Fixed (#572), found 2026-12-29 ([#562](https://github.com/samhughes-fea/anisotropic-section-model/issues/562)).

**Affected versions.** 0.22.0 to 0.25.0, all four run.

**Symptom.** On shear-deformable walls (`solid.WallMesh`) `drop_mesh` returns a mesh whose section is wrong, and
`delamination_release(..., width=)`, which uses it, a wrong rate, without a warning. `corner_field`, `corner_sectors`, `interface_length` and
`delamination_release` without `width=` stop with `KeyError: 'wall'`, and `SectionJump` says that both sides must be straight and
prismatic when they are.

**Effect on results.** The release rate of the first ply of two [0/45/0] caps of 1, 2 and 1 mm on a 0.4 m x 0.2 m box is 40 % too low
(0.078 against the 2D mesh's 0.131 J/m²). The error falls where all the plies are equally thick. 2D meshes are right. No stored result of
this repository is affected: the examples and benchmarks take plies off 2D meshes only.

**How to reproduce.** The script in [#562](https://github.com/samhughes-fea/anisotropic-section-model/issues/562).

**Root cause.** `drop_mesh` takes the elements out of the lists a 2D mesh has. A `WallMesh` also keeps the plies' heights and shear factors, one
per element, and these were left as they were, so each ply after a dropped one got the height and thickness of the one before it. The other
calls look up a 2D element's corners or edges, which walls do not have. None asked the mesh first (`SectionMesh.require`).

**Why the tests missed it.** No test took plies off a `WallMesh`.

**Similar code.** The other places that copy a mesh with changes keep every element. The only other use of the corner and edge look-ups is
a 2D mesh's `SectionMesh.outline`, which `WallMesh` replaces with its own.

**Fix.** Each call asks the mesh first and raises a `NotImplementedError` that names it and points to the 2D mesh.

**Check.** `tests/test_wall_mesh.py::test_corners_and_jumps_are_refused_by_name`.

### SM-038

**Status:** Open, found 2026-12-29 ([#565](https://github.com/samhughes-fea/anisotropic-section-model/issues/565)) while checking TW-011. It warns since #566.

**Affected versions.** 0.25.0 and main, both run. Older versions were not run. The mesher is deprecated since 0.22.0.

**Symptom.** The solid section of `section_mesh_from_cut`, and so of `SolidSection.from_cut` and of `compare_cut` without `mesh=`, is too soft
in torsion and flapwise shear, with its shear centre too far forward, where the skins touch ahead of a sharp or pinched trailing edge.

**Effect on results.** Against the geometry kernel's section mesh of the same cut. NACA 0012 of 1 m chord with 9 mm glass skins, 20 mm elements:
GJ -4.2 %, flapwise shear stiffness -10 %, shear centre 32 mm forward, mass and EA -1.2 %, chordwise bending -3.5 %. A finer mesh is worse:
on a NACA 0024 with 3 mm isotropic skins the shear centre is 1.8 mm off with 20 mm elements and 4.5 mm with 4 mm ones. No worked example uses this mesher.

**How to reproduce.** The script in [#565](https://github.com/samhughes-fea/anisotropic-section-model/issues/565).

**Root cause.** The two skins share nodes only in the column at the tip. That column is no deeper than the skin half an element away, so the length
they are joined over shrinks with the element. Ahead of it their nodes reach the middle line but are not joined, and no shear flow crosses there.

**Why the tests missed it.** The mesh was checked against the thin-walled section, which had the same fault (TW-011), so the two agreed. Refinement was
checked on EA, flapwise bending and GJ, not on the shear centre.

**Similar code.** The kernel's own mesh joins the skins there: its shear centre moves by 0.1 mm from 10 mm elements to 5 mm ones.

**Fix.** None planned: the mesher is to be removed for the kernel's. Until then it warns where the skins touch and names the kernel's mesh
(`SectionMesh.from_kernel(section_solid_mesh(...))`). No result moves.

**Check.** `tests/test_solid_cut_touching_skins.py`: the warning, through all three ways into the mesher, and none where the skins stay apart.
`tests/test_solid_section_from_geometry.py::test_the_shear_centre_of_both_solid_meshes` measures the fault, a strict expected failure.

### SM-040

**Status:** Open, found 2026-12-29 ([#570](https://github.com/samhughes-fea/anisotropic-section-model/issues/570)) by the check of #532. A warning names such webs (#580).

**Affected versions.** 0.22.0 to 0.25.0, all four run, the same size in each. `WallMesh` only, with either `junctions=`, and with either `corners=` since that option came in 0.24.0.
`ThinWalledSectionAnalysis` and the 2D mesh are not affected.

**Fixed for `corners="straining"`** by #573. Rigid corners, the default, still have it.

**Symptom.** A sandwich web with all or most of its face laminate on one side of the core is too soft in shear on shear-deformable walls, and the section's shear stiffness is off. So is a wall whose reference line is not near its mid-plane.

**Effect on results.** The shear stiffness along the web only; bending, torsion and the shear stiffness across it move by less than 0.5 %. The web by itself, 0.5 m
high with 4 mm of ±45° glass, loses 55 % on 20 mm of foam, 67 % on 40 mm, 20 % on 10 mm, 7 % with 3 mm and 1 mm on its two sides, and nothing with 2 mm on each. The
section loses the web's share of that: 27 % on the carbon box of #570, 33 % on a glass box whose web carries half of the shear, 15 % where it carries a quarter.
No stored result of this repository has such a web.

Between skins of ±45° plies only, the default corners have a second error, the other way, and it is the larger one: a box of 1.2 m x 0.4 m with 3 mm
of ±45° carbon on each side of 20 mm of foam is 17 % too stiff in flapwise shear, one 0.2 m high about 50 %, one 0.8 m high 1.5 % too soft. With 0° plies in
the skins the same box is 22 to 27 % too soft. The cause of the second error is not known yet. The law of #573 cures both, to 2 %. Thin walls are within 9 % on these boxes.

Walls drawn at one of their faces have it too: with `junctions="points"` a 0.4 m x 0.2 m box of 10 mm aluminium is 9 % too soft along its height and one of 8 mm
[30/−20/10] carbon 15 to 28 %, and webs drawn off their mid-plane with either `junctions=`.

**How to reproduce.** The script in [#570](https://github.com/samhughes-fea/anisotropic-section-model/issues/570).

**Root cause.** The shear flow of such a web acts beside its mid-plane and makes a twisting moment there. A solid joint passes that moment on. In the walls each
wall's normal is free to turn along the beam at its ends, so the moment drops to zero and the web bends out of its plane (R2 (R2.37)).

**Workaround.** `corners="straining"`, the 2D mesh, or thin walls.

**What a fix needs.** The normals of walls that meet must be held together along the beam. That moves results of the default, so it needs the maintainer's yes.

**Why the tests missed it.** No test had a web with one face. That walls lose a twisting moment at their ends was known, and thought to matter on open sections only (R2 section 6).

**Similar code.** Kirchhoff walls have no normals that turn on their own.

**Check.** `tests/test_wall_mesh_web_beside_its_line.py`: the warning names these webs and no others, and its number is right to 1 % of the section's stiffness.

### SM-041

**Status:** Fixed (#575), found 2026-12-29 ([#574](https://github.com/samhughes-fea/anisotropic-section-model/issues/574)).

**Affected versions.** 0.22.0 to 0.25.0, from reading the code; run on main after 0.25.0.

**Symptom.** `external.anba4.write_anba4`, `external.opensg.write_opensg_section` and `write_opensg_segment` write a mesh whose plies are
tilted out of the wall plane (`SectionMesh.tilt`) as if they were not, without a warning. `straight_t6` drops the tilt too. The outside
program then solves another section.

**Effect on results.** ASM's own results are right. A comparison with ANBA4 or OpenSG on a tilted section shows a difference that belongs to
neither code: the diagonal of the 6 × 6 of a unidirectional carbon strip tilted by 10° is between 0.66 and 1.29 times what it should be. No
stored result is affected: none of the benchmarks' sections is tilted.

**How to reproduce.** The script in [#574](https://github.com/samhughes-fea/anisotropic-section-model/issues/574).

**Root cause.** Both writers read `theta` and `alpha` only, and the tilt came in beside them.

**Why the tests missed it.** The tests of what each writer refuses did not include a tilted mesh.

**Similar code.** The BECAS and VABS writers refuse a tilted mesh, and the 3D solid deck of `external.solid_beam` writes the tilt.

**Fix.** Both writers raise a `ValueError` that names the tilt, and `straight_t6` keeps it. `write_anba4` also refuses a general anisotropic
material by name, where it stopped with a bare `AttributeError`.

**Check.** `tests/test_benchmark_anba4_same_mesh.py::test_the_writer_refuses_tilted_and_general_plies` and
`tests/test_benchmark_opensg.py::test_the_writer_refuses_tilted_plies`.

### SM-042

**Status:** Fixed (#583), found 2026-12-29 ([#582](https://github.com/samhughes-fea/anisotropic-section-model/issues/582)). The fix is a warning:
the limit is the theory's and stays.

**Affected versions.** 0.20.0 to 0.25.0, all run. In 0.18.0 and 0.19.0 the tapered solve was not reached (SM-002).

**Symptom.** `SolidSectionAnalysis(mesh, taper_rates=)` on a steep, thin closed section gives compliances that are
several times too large, without a warning. `SolidSectionAnalysis.between` does the same.

**Effect on results.** A made-up thin elliptical tube with a chord slope of up to 0.68 and walls of 6, 12 and 24 mm (R9
section 3.9): its tip deflection under its own weight is 1.4 to 2.0 times a shell model's edgewise and 1.01 flapwise, against a shell whose
sections keep their shape. The compliances peak sharply at a few stations, so the ratio depends on where the integration points fall. At
2.15 m from the root the edgewise bending compliance is 9 to 40 times the prismatic section's, by the number of walls, and the twist
compliance over 100 times. `taper_order=2` gives 1.2 to 1.5, and with `taper_accelerations` it can be wrong by orders of magnitude where the taper
starts. Prismatic sections with `solid_section_taper` or `section_taper` are not affected (1.01), but have an error of
their own on steep tapers, which R9 section 3.9 now states.

**How to reproduce.** The script in [#582](https://github.com/samhughes-fea/anisotropic-section-model/issues/582).

**Root cause.** The solve expands the section's change of shape in the taper, each station deforming as if its neighbours did the
same. That needs the section to change slowly against its slowest end effect. Here its shape changes at 0.55 per metre and that end effect
decays at 0.51. Walls of unequal thickness are needed too: they make the taper load the change of shape in bending. With 6 mm all
round the same tube is within 1 %. Below a tenth of the rate the error falls as the taper squared, on 2D meshes and on `WallMesh`
alike, so the equations are right to their order. `corners="rigid"` and `"straining"` differ by a tenth.

**Why the tests missed it.** They check gentle tapers of thicker sections: the shape changes at less than a tenth of the slowest decay rate.

**Similar code.** The tapered mode bases, end zones and load corrections start from the same solution, so they raise the same
warning. The layup derivatives of a tapered section are those of the solution it warns about.

**Fix.** The solve finds the slowest decay rate where the taper's own warping has more than a tenth of a section force's energy, and warns if the
section changes its shape faster than a tenth of it, or the root of the taper's own change is. The message names the section forces and what to use instead. No result changes. R9 section 3.9 gives the
limit, its evidence and the error of the Resal coupling.

**Check.** `tests/test_taper_too_fast.py`.

### SM-043

**Status:** Fixed (#573), found 2026-12-29 ([#589](https://github.com/samhughes-fea/anisotropic-section-model/issues/589)) by the review of #573.

**Affected versions.** 0.24.0, the first with `corners=`, and 0.25.0, both run. `corners="straining"` only.

**Symptom.** `SolidSectionAnalysis.benscoter_stiffness` and `warping_constant` of shear-deformable walls hang on the length of the elements.

**Effect on results.** 0.4 m x 0.2 m boxes with 45° faces on a 10 mm core, two and eight elements to a wall, against the 2D mesh. Shear part $S$: one cell -0.5 and +69 %, two cells
+25 and +170 %, two cells that lean by 30° +86 and +452 %; $E\Gamma$ of the last two +19 and +76 %, +13 and +165 %. After the fix $S$ is within 1 % and $E\Gamma$ within 1 %
(3 % on the leaning box). With ±45° faces $S$ is 3 % low on that box, 17 % on one of 0.16 m x 0.12 m. No stored result of this repository uses it.

**How to reproduce.** The script in #589.

**Root cause.** The sum took the plies' strain energy only. A joint's law has an energy of its own, negative where short elements spread its slip.

**Fix.** The joints' points of the strain energy are in the sum for $E\Gamma$. In $S$ they nearly cancel the walls' own energy (+467 and -368 % of $S$ on a 45° box), so $S$ hung on the
element length still and came out negative on small ±45° boxes; it is taken from the same walls with rigid corners.

**Why the tests missed it.** They compared it on solid laminates, where the joints slip little.

**Similar code.** The 6 x 6, mode bases, decaying modes, loads and thermal response sum over the joints already. Solid GBT refuses these walls. The energy of a web's foot (R2 section 3.16) is
still left out of $E\Gamma$, for the default corners too: a part in 1e4 of the couplings.

**Regression test.** `tests/test_wall_joint_sandwich.py::test_restrained_warping_does_not_hang_on_the_element_length`.

### SM-044

**Status:** Fixed (#573), found 2026-12-29 ([#590](https://github.com/samhughes-fea/anisotropic-section-model/issues/590)) by the review of #573.

**Affected versions.** 0.25.0, run; 0.24.0 cannot run the script. `corners="straining"` only.

**Symptom.** The part of a sandwich box's flexibility that comes from its taper hangs on the length of the elements.

**Effect on results.** A 0.4 m x 0.2 m box with 45° faces on a 10 mm core whose upper wall slides by 25 mm per metre: that part was off by up to 39 % of the
flexibility's diagonal with two elements to a wall, 1.4 % with four and 0.7 % with sixteen, where its largest term is 2.1 %. Now 0.2 to 0.5 % (rigid corners: 0.6 %). That is the part that is odd in the slope. The part that is even in it is not cured on sandwich walls,
which is [SM-045](#sm-045). On 4 mm solid walls it is 0.02 % (rigid corners: 0.11 %).
No stored result of this repository uses it.

**How to reproduce.** The script in #590.

**Root cause.** The law of a joint holds in the axes of the joint's line, which slopes on a tapered beam. It was read from strains along the beam.

**Fix.** The strains are turned to the joint's axes (R2.25a).

**Why the tests missed it.** The tapered tests had solid laminates.

**Similar code.** The laws of shallow corners (R2.23) are still read along the beam. They hold two strains near zero and store no energy, so nothing grows on short elements; what the slope changes there is not known yet.

**Regression test.** `tests/test_wall_joint_sandwich.py::test_what_a_slide_does`.

### SM-045

**Status:** Fixed (#636), found 2026-12-29 ([#597](https://github.com/samhughes-fea/anisotropic-section-model/issues/597)) by the second and third reviews of #573, which refused sections with sandwich walls with an error.

**Affected versions.** 0.25.0, which returns the numbers without a warning. `corners="straining"` only. Solid walls have it from #573 on ([SM-050](#sm-050)).

**Symptom.** What a taper changes in a section's flexibility is wrong, and hangs on the length of the elements, where a sandwich wall ends at a sharp corner or a joint of three walls.

**Effect on results.** A one-cell 0.4 m x 0.2 m box with 45° faces on a 10 mm core that slides up: the edgewise bending flexibility is 4.4 % too high at 10 mm per metre and 5.3 % too low at 25 mm with two
elements to a wall, +1.8 and -7.9 % with eight. The 2D mesh changes by 0.03 % at most, rigid corners by 0.3 %. A height that grows by 10 % per metre: 7.6 % in torsion. Two-cell 0.4 m x 0.2 m boxes on a 10 mm core with the fix of SM-044. 45° faces, sliding up by 25 mm per metre: the flapwise bending flexibility is 8 % off with two
elements to a wall, 1.6 % with three, 0.3 % with eight. [20/−70] faces, sliding sideways: 0.4 % of the diagonal with two, 3.8 % with eight. Rigid corners: within 1.3 % in all four of these cases. No stored result of this repository uses it.

**How to reproduce.** #597.

**Root cause.** The law of a joint takes the stiffness of the walls' end elements against the joint's slip out again, and what is left is a small part of either. On a tapered section the
two did not match, in three ways. The joint read each ply's own transverse shear strain where the element has the wall's. It turned the strains to its line to first order only. And the station's
operators without the drift, from which the section's change along the beam is solved, had tilted plies in the walls and untilted ones in the joint. The rest is of second order in the slope, but it crossed the
small stiffness at a slope of about 0.013, where the response goes to infinity and changes its sign.

**Fix.** The joint reads the walls' strains as their elements have them, turned by the whole tilt of the plies, in the tapered operators and in the station's (`_station_operators`). The refusal is gone. Fifteen cases,
one and two cells with 45° and [20/−70] faces that slide or grow: within 0.6 % of the diagonal at 10 mm per metre, 1.3 % at 25 mm (rigid corners: 0.8 and 3.5 %), the same with two and six elements to a wall.

**Why the tests missed it.** The test of SM-044 had one cell and took the part that is odd in the slope only, and its walls had one ply.

**Similar code.** Rigid corners have no such law. The laws of shallow corners (R2.23) store no energy. The bonds of the normals (R2.24g) hold strains near zero and read them the same way now.

**Regression test.** `tests/test_wall_joint_sandwich.py::test_what_a_slide_does_to_a_box`.

### SM-046

**Status:** Fixed (#616), found 2026-12-29 ([#615](https://github.com/samhughes-fea/anisotropic-section-model/issues/615)).

**Affected versions.** 0.21.0, where both functions were added, to 0.25.0, by their code.

**Symptom.** `solid.gbt_decay_rates` and `solid.benscoter_decay_rates` return extra decay rates that the beam does not have. They
are slow, so they come first in the list, and they move or vanish when `scale` changes. At a `scale` well below the section's size true rates
can be missing from the list.

**Effect on results.** On 20 made-up sections (aluminium and carbon boxes and I-sections, 0 to 6 distortional modes, `scale` the
section's length or 1.0), a false rate came back in 33 of 200 calls with the 2D mesh's GBT matrices, 69 of 164 with the thin-walled ones and 9
of 80 for Benscoter. Most are under 0.01 per metre. The largest was 0.22 per metre on an aluminium I-section whose slowest true
rate is 0.35.

True rates can be missing too, where `scale` is small. One of the two slowest was over 1 % off or not in the list in 21 of 72 calls at a tenth of the
section's size, 38 at a twentieth and 57 at a hundredth; a few calls returned nothing at all. From a fifth to a half of the size it was
3 of 144, and from the size itself up to twenty times it none, with the true rates within 0.4 %.

**Stored results that were wrong.** Worked example 49. `SectionSpectrum.compare` pairs an exact mode with the nearest rate, so a
false one hides a miss: thin-walled GBT without distortional modes had errors of 0.995, 0.995, 0.999, 1.000, 1.000 and 1.000 for the six
exact modes of the carbon box, and they are 16.13, 16.13, 2.09, 1.39, 1.39 and 1.21. The aluminium I-section's slowest rate with one mode was stored 1.8 % off by round-off and
is 0.09 % off. No sentence or check of the example used them.
The section matrices and `SectionSpectrum` are right.

**How to reproduce.** The script in [#615](https://github.com/samhughes-fea/anisotropic-section-model/issues/615).

**Root cause.** The equation was solved with the beam's rigid motions in it. They give twelve roots at zero that hang together
in chains, and round-off moves such roots by a fractional power of its size. The filter that dropped them, `|lambda scale| < 1e-3`, was
too tight for that, and a wider one would drop true slow rates. It is also what dropped true rates: at a small
`scale` they fall under it, or drown in the scatter.

**Why the tests missed it.** The tests compared the true rates with the nearest in the list. The one that counted the rates used a decoupled
matrix, where the zero roots stay in place.

**Similar code.** `SectionSpectrum` has its own solver, which takes the rigid motions and their chains out first; on the six
sections compared its slowest rate lies beside GBT's. The restrained-torsion and GBT beams solve no such eigenproblem.

**Fix.** The section forces of a decaying solution are zero, so the six beam strains are condensed out first (R13 section 6a). No root at zero is left,
and there is no filter. The rates agree with a 40-digit solution of the full equation on four sections. `initial_curvature` makes
no difference to the rates of a given stiffness and is accepted as before.

**Check.** `tests/test_beam_decay_rates.py::test_no_rate_comes_from_the_rigid_motions` (numerics: the number of rates, no dependence on `scale`, and
each rate put into the full equation), `test_no_true_rate_is_missing` (at `scale` from a hundredth to
twenty times the section's width) and `test_benscoter_has_one_rate`.

### SM-047

**Status:** Fixed (#620), found 2026-12-29 ([#619](https://github.com/samhughes-fea/anisotropic-section-model/issues/619)).

**Affected versions.** 0.16.0, the first with `taper_rates`, to 0.25.0, all run. In 0.16.0 to 0.19.0 the section-axis stresses
were wrong as well, by more (SM-002).

**Symptom.** `PointStress.stress_material` and `stress_wall` of a section solved with `taper_rates`, `SolidSection(node_rates=)` or
`SolidSectionAnalysis.between`, which solves with taper without being given rates, are in the axes of a ply that runs along $x$. No warning.

**Effect on results.** Each is off by about the fibre's lean times the largest stress. On a made-up 0.8 m x 0.4 m carbon box, 12 mm
walls of [45/-45/0/0/-45/45], shrinking by 5 % per metre, the in-plane ply shear is off by 11 % (axial force) to 18 % (torque), rms, and the
largest exposure is 2 to 5 % too high; at single points the exposure is 0.89 to 1.14 of the right one. Also wrong: `interface_stresses`,
`SectionStrength.from_solid` with its loads and exposures, `AveragedStress.stress_material`, and the layup derivatives of the ply stresses.
Not affected: `stress` and `strain` in section axes, every section matrix, and straight, curved and twisted sections.

**How to reproduce.** The script in [#619](https://github.com/samhughes-fea/anisotropic-section-model/issues/619).

**Root cause.** The taper turns each point's stiffness to its leaning fibre, $\mathbf{C} = \mathbf{T}_b\mathbf{C}_0\mathbf{T}_b^\top$. The
recovery turned the stress back by the ply's axes in the section only, not by $\mathbf{T}_b$.

**Why the tests missed it.** The taper tests compared energies, section matrices and section-axis stresses. The derivative tests
compared ply stresses with differences of the same wrong values. No test compared the ply stresses of a tapered section with a reference.

**Similar code.** The same turn was missing in the superposed loads of `SectionStrength`, the corner's averaged stress and four
derivatives (ply stresses, thermal, distributed loads, `WallMesh`); all are fixed here. Second-order taper shares the code. `SectionJump`
refuses tapered sections. The end zones and the ANBA4 comparison use section axes. Thin walls and GBT are not affected: they
have no fibre tilt in their stiffness, and their stresses are in each wall's own axes.

**Fix.** One function, `_stress_turn`, gives the turn wherever stresses go to ply or wall axes, and one, `material_stress_rate`, its
derivative, with the change of the lean. R9 section 3.5.

**Check.** `tests/test_tapered_ply_axes.py`: a straight laminated bar cut obliquely against the same bar cut square, in every component and on
the interfaces (equations); the turn on a box and on `WallMesh` against a tensor turned by hand (equations); derivatives against
differences (numerics). No comparison with a separate code yet.

### SM-048

**Status:** Fixed (#624), found 2026-12-29 ([#622](https://github.com/samhughes-fea/anisotropic-section-model/issues/622)) while checking #601 on random sections. #623 refused such a corner with an error; #624 mitres it.

**Affected versions.** 0.8.1, 0.9.0, 0.12.0, 0.17.0 and 0.19.0 to 0.25.0, all run, with the same numbers. 0.8.0 is not affected: it ignored the offsets ([SM-001](#sm-001)).
#586, not yet released, did not bring it in or change it.

**Symptom.** Two walls meet at a corner, one ending and the next starting there, with the same ply thicknesses but laminates at different
offsets from their lines. `SectionMesh.from_thin_walled` with `"auto"` (the default) or `"mitre"` did not join them, and did not say so. The section was open at that corner, or in several loose parts.

**Effect on results.** Everything that rests on a closed section: torsion and shear above all, and the warping and stresses with them. Box of 1 m by
0.4 m, walls of one 3 mm ply at 45°, torsional stiffness [N m^2]:

| Offsets of the four laminates [mm] | 16 elements along a wall | 32 | thin walls |
|---|---|---|---|
| 0, 0, 0, 0 | 1.534e7 | 1.531e7 | 1.526e7 |
| 1, 1, 1, 1 | 1.521e7 | 1.518e7 | 1.510e7 |
| -1, 0, 0, 0 | 7.21e6 | 2.2e5 | 1.530e7 |
| 1, -1, 1, -1 | 8.6e4 | 3.9e3 | 1.518e7 |

Offsets that differ by whole or half plies, by less than the stack, leave some of the nodes shared, so less is lost and it is harder to see: with walls of three 1 mm plies at 45, -45 and 45° and
offsets of 1, -1, 1 and -1 mm the torsional stiffness is 0.8 to 1.1 % low, and falls as the mesh is refined.
The twist under pressure, which comes from the corners, is wrong by several times even then: on a 0.4 m x 0.2 m box of 4 mm [45/-45]s carbon walls with 1 bar inside
and two of the laminates moved off their lines by 1 mm it was 171e-6 rad/m where the closed section gives -66e-6.

`WallMesh.from_thin_walled(corners="straining")` solves the law of each corner on such a mesh, so it had the fault too: up to 1 % in torsion on that box, and 333e-6 against -65e-6 rad/m in the twist of the box under pressure. Its default, `corners="rigid"`, does not.

A joint of three walls, a corner of walls with different ply thicknesses, `junctions="butt"` where the walls turn by more than 17° and `"tie"` are not affected: on these boxes the last two give 1.52e7 to 1.54e7.

**Stored results.** None in this repository: the tests that use this mesher, the worked examples and the benchmarks have no such corner.

**How to reproduce.** The script in [#622](https://github.com/samhughes-fea/anisotropic-section-model/issues/622).

**Root cause.** A corner is mitred where the two walls have the same ply thicknesses (`mesh._mitre_points`). Their offsets were not compared. Each wall
then ends on the corner's bisector at its own offset, so the two walls' nodes lie apart and are not merged. The step that ties walls together passes over mitred
corners, as their nodes are taken to be shared. A singular or nearly singular section still gives numbers, which move with the mesh. The offsets came into the mesh with the fix of SM-001, and
the test for a mitre was not changed with them.

**Why the tests missed it.** Every tested section with offsets had one offset all round, or walls of different thickness, which stand on each other's faces.

**Similar code.** Where two walls carry on under a web their offsets are compared (`_wall_feet`). Thin walls and `WallMesh` with rigid corners join walls at the section point. The geometry kernel's section meshes do not use laminate offsets.

**Fix.** Each row of plies ends where its line meets that of the same row of the other wall, so the two walls share their nodes at any two offsets. A body drawn on its mid-planes and on any
other lines now has one mesh and one stiffness, to round-off. Walls that turn by less than 17° with two offsets are tied, since their rows cross far away or nowhere. Sections whose corners have one offset keep their mesh bit for bit.

**Check.** `tests/test_wall_feet.py` (numerics): `test_a_corner_of_two_offsets_is_never_left_open` (torsion against thin walls within 2 %, the thickness effect of 3 mm walls being under 1 %),
`test_a_mitred_section_does_not_depend_on_where_its_lines_are_drawn` and `test_the_nodes_of_a_corner_of_two_offsets_move_with_every_ply` (to round-off),
`test_walls_nearly_in_line_with_two_offsets_are_tied` and `test_straining_corners_of_two_offsets` (twist under pressure against the 2D section, within 2 %). The mesher also stops where two mitred walls share no edge.

### SM-049

**Status:** Fixed (#634) by a warning and an error, found 2026-12-29 ([#633](https://github.com/samhughes-fea/anisotropic-section-model/issues/633)) while checking trailing edges with thick skins.

**Affected versions.** With `junctions="butt"`: 0.22.0, which brought it in, 0.23.0, 0.24.0 and 0.25.0, all run. Main has warned at the edge itself since #586, without saying how much.
With any option, the default included, where walls nearly touch between joints: 0.6.0 to 0.25.0, run on eight of these versions. 0.4.0 and 0.5.0 have the same mesher and were not run.

**Symptom.** Each wall is meshed on its own. Where two walls come closer together than they are thick, away from a joint, their strips lie inside each other, and the mesh holds the area twice.

**Effect on results.** Stiffness and mass too high. Two 36 mm skins that meet in a sharp edge, 0.48 m long, with `"butt"`: 17 % of the area is there twice, the axial stiffness is 30 % and the
torsional stiffness 17 % higher than with a mitred edge. With 10 mm skins 1.2 %, 2 % and 6 %. A 0.4 m x 0.1 m box of 20 mm walls whose skins come within 6 mm of each other half-way, default
option: axial stiffness 2.2 % too high. No stored result is affected: none of the
worked examples and benchmarks that use this mesher has such walls.

**How to reproduce.** The script in [#633](https://github.com/samhughes-fea/anisotropic-section-model/issues/633).

**Root cause.** The joints keep strips out of each other only where walls share a point. A mitred edge cuts two skins back to the line between them, however far they touch; a butted one does not.

**Why the tests missed it.** They mesh `"butt"` on boxes with thin walls, and compare areas only at joints.

**Similar code.** Thin walls and `WallMesh` count such an area twice too, as any mid-line model does. The geometry kernel's meshes cut the walls against each other.

**Fix.** `solid/mesh_overlap.py` clips the ply rows of every two walls against each other. From 0.1 % of the section's area on, a `UserWarning` names the walls and the share; from 1 % on
`"butt"` stops, since a mitred edge avoids it. Walls that share a point keep the joints' own warning. A wall that is cut back past its own other end is named, where the error gave an element's number.

**Check.** `tests/test_mesh_overlap.py` (numerics, closed forms of the common area).

### SM-050

**Status:** Fixed (#636), found 2026-12-30 ([#638](https://github.com/samhughes-fea/anisotropic-section-model/issues/638)) while mending [SM-045](#sm-045).

**Affected versions.** No release. main from be7d317a (#573), which brought it in, to #636. 0.24.0 and 0.25.0, both run, are right. `corners="straining"` only.

**Symptom.** What a taper changes in the flexibility of a section with solid walls is wrong, without an error or a warning.

**Effect on results.** A two-cell 0.4 m x 0.2 m box of 4 mm [45/−45] walls that slides up: the flapwise bending flexibility is 1.1 % too high at 10 mm per metre, 7.0 % at 25 mm and 10 % at 30 mm, where the 2D
mesh changes by 0.2 % at most. Eight other cases, one and two cells with [45], [20/−20] and [45/−45] walls that slide or grow, move by 0.2 % at most with the fix. No stored result of this repository uses it.

**How to reproduce.** The regression test below, on be7d317a.

**Root cause.** That of SM-045. To read a taper along a joint's own line, #573 gave the joint each ply's own transverse shear strain where the walls' elements have the wall's.

**Fix.** That of SM-045. The box above is within 0.1 % of the 2D mesh.

**Why the tests missed it.** The tests of #573 for a taper with solid walls had one ply and one cell, and the older ones with a web [20/−20]s walls and only the part that is odd in the slope, where this error is even. Its reviews
slid boxes with a web both ways, but with sandwich walls. They found SM-045 so, and took solid walls to be right from cases that do not show it.

**Similar code.** See SM-045.

**Regression test.** `tests/test_wall_joint_sandwich.py::test_what_a_slide_does_to_a_box`, its case of solid walls: a web, two plies, both ways of the slide, against the 2D mesh.

### SM-051

**Status:** Fixed (#642), found 2026-12-30 ([#641](https://github.com/samhughes-fea/anisotropic-section-model/issues/641)) where a test passed on one processor and failed on another.

**Affected versions.** Main between #573, which brought it in, and #642. No release. `corners="straining"` only.

**Symptom.** The derivative of a tapered box's free twist by a ply's thickness was 0.88469, 0.88542 or 0.88656, by the processor type that OpenBLAS works for.

**Effect on results.** That derivative scattered by 0.2 %; with the fix by 0.003 %. The twist itself scatters by 4.5e-6 of its value, against 3.5e-9 before #573 and 7.5e-9 with the fix. The 6 x 6 is as steady as ever (2e-10).
The derivatives by a ply's thickness of the stresses under cooling scattered by 2e-4 (now 2e-5); by a ply's angle, that of the twist by 7e-5 (4e-7). On straight, curved and twisted walls no derivative scatters by
more than 3e-5, with or without the fix. No stored result of this repository moves (example 64: 1e-8, on main too).

**How to reproduce.** #641.

**Root cause.** A joint's law is the difference of the compliances of two joints (R2 (R2.24e)). That of a wall 97 thicknesses long is 900 times the law. The stiffness matrix has entries up to 1e13 times what bends
such a wall, and with round-off in them the solution was good to 2e-10, the law to 2e-7. The law's rate along a tapered beam is a difference of laws over a step of 1e-3, and a derivative by a ply a difference of those.

**Fix.** The solution was already corrected once by what is left of its equations, but that was taken with the same matrix. It is now taken from the strains at the points, and twice. The law is good to 1e-11.

**Why the tests missed it.** The test compares the derivative with a plain difference on one machine. Its limit is five times what the difference loses there, and the scatter of the derivative itself was not looked at.

**Similar code.** The derivative of a tapered section's bow under its own weight scatters by 3e-4 with these corners, before the fix and after (2e-4 and 3e-4; 4e-7 with rigid corners). It does not come from the laws, whose rates are now
good to 1e-8. It is round-off in the section's own stiffness matrix: changing the last digit of its entries at random moves the bow by 5e-9 to 2e-8 of its size, as two processor types do, all in the section's softest motion, its walls bending
in turn (rigid corners: 3e-10 to 2e-9). The derivative divides that by a step of 3e-4. The joints add large entries that nearly cancel. The same cure would do there, but it would touch the solution of every section, for a scatter a third of what the test allows. Its test allows 1e-3. No other code takes a law as a difference of compliances.

**Regression test.** `tests/test_wall_joint.py::test_a_joints_law_keeps_its_digits`: plies three times as stiff round every number otherwise and must give a third of the compliance, to 1e-9.

### SM-052

**Status:** Fixed (#651), found 2026-12-30 ([#650](https://github.com/samhughes-fea/anisotropic-section-model/issues/650)) while meshing sections with thick walls.

**Affected versions.** 0.22.0 to 0.25.0, the first and the last run. 0.21.0 refuses these sections too, for SM-004.

**Symptom.** "element N is inverted or degenerate" where a thick skin turns a blunt trailing edge that is shorter than, or about as long as, the skin is thick. A 30 mm edge with a 40 mm skin of one ply is
refused with any number of elements; with eight plies only at `elements_along=8`.

**Effect on results.** None is wrong: the section has no mesh.

**How to reproduce.** The script in [#650](https://github.com/samhughes-fea/anisotropic-section-model/issues/650).

**Root cause.** Around the edge every row follows its offset curve with the loop cut off (SM-004), which leaves a kink. A kink inside an element's side takes the side's middle node off the line between its corners, and
the quadratic element is inverted at a corner though its four corners are in order.

**Fix.** Where an element of such a turn is inverted, all elements of that turn get straight sides (`_TurnFill.settle`): the middle nodes, and their velocities by the ply thicknesses, are the means of the corners'.
Every other turn is meshed as before. Of 160 random made-up sections, each with two numbers of elements, all that main meshes have the same nodes, elements and velocities bit for bit.

**Why the tests missed it.** They turn a corner with twelve thin plies, where a kink moves a middle node by little.

**Similar code.** Walls outside a turn have straight rows. The geometry kernel's meshes and `section_mesh_from_cut` do not use the turns. Not mended here: a turn whose laminate changes, or that reaches the end of a run of walls
with equal plies, is refused with a message that says so. A sharp edge drawn in very short walls can be refused on main since #534; that is another fault, with its own fix.

**Regression test.** `tests/test_solid_section_mesh.py::test_a_blunt_edge_shorter_than_its_stack_is_meshed` (numerics): the exact area to 1e-4, the 6 x 6's compliances of the same section in four rows to 0.5 %, and the nodes'
velocities against meshes built anew.

### SM-053

**Status:** Fixed (#658), found 2026-12-30 ([#655](https://github.com/samhughes-fea/anisotropic-section-model/issues/655)) on made-up aerofoils with thick skins.

**Affected versions.** Main since #534. No release: 0.22.0 to 0.25.0 mesh these sections, but wrongly ([SM-033](#sm-033)).

**Symptom.** With the default joints some sharp edges between curved skins drawn in short pieces are refused: "element N is inverted or degenerate", or "the walls ... are cut back past their own other end".

**Effect on results.** An error, not a wrong number, in most cases: 12 of 800 made-up aerofoils. On 3 more an element at the edge was folded over at a corner and the mesh was accepted. With the fix their stiffnesses
move by up to 1.7 %, and by up to 6 % (torsion 4 %) on the 0.4 m section of the check below with 12 pieces a skin. No other mesh changes, and no stored result does.

**How to reproduce.** The script in #655.

**Root cause.** At a corner too sharp to mitre one skin stops at the other's face, further from the point than a drawn piece is long, and `slid_section` makes room by sliding the points between the pieces. On a curved
skin the last piece then turns by a degree or two. The angle between the skins gets smaller, and what the joint takes, worked out again on the new points, can be more than the piece has. It was not checked again.

**Fix.** It is checked on the slid points (`drawn_pieces.short_of_room`). Where it leaves the piece less than 1 %, the drawn points are slid again to make room for the longer cut, up to ten times. If there is still no room
the joint is left to the ties and named in the warning, as before.

**Why the tests missed it.** The tests of #534 have webs on curved walls, whose feet reach a few millimetres. Only an edge between two curved skins has a foot longer than a piece that also turns.

**Similar code.** `junctions="faces"` on thin walls had the same fault ([TW-015](#tw-015)), fixed too.

**Check.** `tests/test_mesh_walls_in_pieces.py` (numerics): the area against the walls' length times their thickness, to 1 %, and no corner of an element folded over.

### SM-054

**Status:** Fixed (#666), found 2026-12-30 ([#659](https://github.com/samhughes-fea/anisotropic-section-model/issues/659)) on sections with thick walls that SM-052 had kept from being meshed.

**Affected versions.** 0.20.0, 0.22.0 and 0.25.0, all run; older ones were not.

**Symptom.** `SectionMesh.from_thin_walled` gives a mesh, and the solver stops with "tied node N is itself a master of another tie".

**Effect on results.** None is wrong: the section cannot be solved. It hangs on the order of the walls: 4 of the 24 orders of a wedge with 20 mm walls and a 10 mm blunt edge.

**How to reproduce.** The script in [#659](https://github.com/samhughes-fea/anisotropic-section-model/issues/659).

**Root cause.** The ties are made one section point after the other. A tied node hangs on the nodes of the nearest element of another wall. Where that wall is shorter than its stack, the element may reach to its far end,
whose nodes are free then and are tied later. The rows that hung on them were not resolved again.

**Fix.** When a node is tied, every row that has it as a master takes the node's own masters instead, and a node that comes to hang on itself is solved for. `solid/layup_sensitivity.py` does the same with the rows' rates.
A mesh without such a chain has the ties it had; one with a chain could not be solved before.

**Why the tests missed it.** Their tied walls are many thicknesses long.

**Similar code.** The ties of `parse_section_mesh_2d` are read as written. The file of such a mesh now holds resolved ones.

**Regression test.** `tests/test_tie_chains.py` (numerics): every order solves, axial stiffness within 0.5 % and the rest within 2 % of each other; the weights of each tie add up to one; the thickness derivatives of the 6 x 6 agree
with sections built anew to 1e-5.

### SM-055

**Status:** Fixed (#671), found 2026-12-30 ([#660](https://github.com/samhughes-fea/anisotropic-section-model/issues/660)) while SM-052 was checked. A few extreme sections keep such elements, now with a warning.

**Affected versions.** 0.22.0 and 0.25.0, both run.

**Symptom.** None that shows. A few elements at the turn of a thick skin round a blunt trailing edge are in order at every integration point and turned inside out at a corner. On some the side between two corners is kinked, on others the four corners really cross.

**Effect on results.** Of 268 random made-up sections with thick walls (four elements along each wall), the cure moves 19 by more than 0.01 %, by at most:

| | axial | bending | shear | torsion |
|---|---|---|---|---|
| stiffness | 0.07 % | 0.37 % | 0.51 % | 0.37 % |

Most move towards a mesh three times as fine along and twice through the plies; three move away from it by 0.1 to 0.4 %. Peak stresses around these elements, on 11 of the 19: 0.94 to 1.35 times what they were, and 0.60 to 1.47 on one. They sit at the
inner corner of the edge, where the peak hangs on the mesh in any case.

**How to reproduce.** The script in [#660](https://github.com/samhughes-fea/anisotropic-section-model/issues/660).

**Root cause.** For the kinked sides that of SM-052, less far off: a kink in a row pulls a side's middle node off the line between its corners. Corners cross where the rows inside a turn are much shorter than the outer ones, and the walls' shares
of them lie far off the walls. The mesh check looked at the integration points only.

**Fix.** A turn is settled with the corners looked at too: straight sides first, on a face without a kink last, since chords cut material off a bent face; then one or two more walls at either end of the turn, which give its rows room. **Those meshes change.**
Of 250 sections with a blunt edge, 2 still have elements whose corners cross. `SectionMesh` now warns of any element turned inside out at a corner, in meshes of other makers too.

**Why the tests missed it.** They took a mesh that is accepted for a sound one.

**Similar code.** Sharp edges have such elements for another reason (#655).

**Regression test.** `tests/test_solid_section_mesh.py::test_a_blunt_edge_leaves_no_element_inverted_at_a_corner` and `::test_an_element_turned_inside_out_at_a_corner_is_named`, and
`tests/test_turns_across_ply_steps.py::test_a_turn_with_crossing_elements_takes_in_more_walls` (numerics).

### SM-056

**Status:** Fixed (#670), found 2026-12-30 ([#668](https://github.com/samhughes-fea/anisotropic-section-model/issues/668)) on random made-up aerofoils with thick walls.

**Affected versions.** 0.22.0 and 0.25.0, both run. 0.20.0 refuses such a section too, but also with one stack all round (SM-052). Older ones were not run.

**Symptom.** "the stack is thicker than the turn of the mid-line and the turn cannot be filled: the offset folds at the end of the run", on a section that meshes when all its walls have the same plies.

**Effect on results.** None is wrong: there is no mesh. A blunt trailing edge with a laminate of its own is the usual place.

**How to reproduce.** The script in [#668](https://github.com/samhughes-fea/anisotropic-section-model/issues/668): one glass skin of one thickness, in four plies, and in three, two or one around the edge.

**Root cause.** A turn is filled along a run of mitred walls. Two walls in line whose plies differ are tied, not mitred, so the run ends between them. The rows of the turn fold back past that end, where there is no wall to trim them against.

**Fix.** Where a turn cannot be filled, it is tried again with the run carried on through such points. The rows are offset curves of the mid-line, whatever the plies, so both walls' ends lie on one line across the turn and are tied on it as before.
On a turn that line has a kink, which few elements through the thickness follow less closely than many. So between two rows that both walls have it is drawn as one parabola, or one straight line, for both: else up to 1.6 % of the area was missing or there twice.
Every section that meshed before keeps its mesh, bit for bit.

**What is still refused.** A fold that reaches a point where the run really ends, such as a web's foot or a corner that cannot be mitred, with the message "the fold reaches the end of the mitred run".

**Why the tests missed it.** Their thick turns had one stack all round.

**Similar code.** Meshes from the kernel (`from_kernel`) do not fill turns this way.

**Regression test.** `tests/test_turns_across_ply_steps.py` (numerics): the same body with another number of plies around the edge keeps its axial stiffness to 2e-5 and its other flexibilities to 0.6 %, its area to 1e-4 wherever the plies change; the
thickness derivatives of the 6 x 6 agree with sections built anew to 1e-4.

### SM-058

**Status:** Open, found 2026-12-31 ([#685](https://github.com/samhughes-fea/anisotropic-section-model/issues/685)) on 24 random made-up sections. The mesher takes no more fixes; the way round is below.

**Affected versions.** Main was run; the even spacing along a wall is as old as the mesher.

**Symptom.** On walls whose plies couple shear or stretch with twist, the section's shear flexibility rises slowly with `elements_along`, without a warning.

**Effect on results.** Shear flexibility of the worst section, thin walls with `junctions="faces"` over the 2D mesh:

| Elements along a wall | 4 | 8 (default) | 16 | 32 | 64 | split walls, 5 each |
|---|---|---|---|---|---|---|
| under V_y | 1.30 | 1.20 | 1.14 | 1.09 | 1.07 | 1.06 |
| under V_z | 1.14 | 1.11 | 1.09 | 1.07 | 1.05 | 1.05 |

Ply stresses in one wall of another section were 75 % off at the default. With the nearly balanced laminates of a blade it is about 1 % or less.

**How to reproduce.** The script in #685.

**Root cause.** Near a joint the walls' warping changes over a length like the wall's thickness, and the elements there are as long as elsewhere.

**Way round.** Give each wall points at 5, 15, 85 and 95 % of its length and mesh with `elements_along=5`.

**Why the tests missed it.** Meshes are refined in the tests on metal and on balanced or symmetric laminates.

**Similar code.** The geometry kernel's section meshes were not run.

### SM-057

**Status:** Fixed (#670), found 2026-12-30 ([#669](https://github.com/samhughes-fea/anisotropic-section-model/issues/669)) on 2 of 500 random made-up sections with thick walls.

**Affected versions.** 0.20.0, 0.22.0 and 0.25.0, all run; older ones were not.

**Symptom.** "element N is inverted or degenerate" with some values of `elements_along` and not with others.

**Effect on results.** None is wrong: there is no mesh.

**How to reproduce.** The script in [#669](https://github.com/samhughes-fea/anisotropic-section-model/issues/669). It is a matter of luck: with a skin 0.5 mm thicker or thinner the section meshes.

**Root cause.** The rows of such a turn are offset curves, trimmed where they cross themselves. Each wall takes its share of a trimmed row's length. Where the curve's sharp corner lies in a wall's share, an element whose sides are cut at an unlucky place
folds over, with straight sides (SM-052) too.

**Fix.** If an element of the turn is still inverted with straight sides, its wall takes the nearest number of elements along it with which none is, between one and twice `elements_along`. The walls meet on lines across them, so each can have its own number.
Every section that meshed before keeps its mesh, bit for bit.

**What is still refused.** A turn with walls of less than about a hundredth of the thickness.

**Why the tests missed it.** SM-052's tests go over plies and elements, but not over the thickness in small steps.

**Similar code.** None: only these turns share out a curve's length.

**Regression test.** `tests/test_turns_across_ply_steps.py::test_a_section_meshes_with_any_number_of_elements_along` (numerics): the section of the issue meshes with one to eight elements along, and its stiffnesses approach those with eight: two elements within 4 %, four within 1.1 %.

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

**Fix.** (Until #596, which replaced it by the rule of R5 section 3.15.) `CrossSectionModes._shear_reach` turned the shear strains so that the shear flow has the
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

**Fix.** The warping amplitudes carried it, with its
rate on sections that change along the beam and its layup derivative. That term caused [GB-019](#gb-019) and [GB-021](#gb-021), and #596 replaced it: the walls bend with the section's own twist rate, as far as that follows the warping (R5 section 3.15). A first form of #596 left the bending out; a clamped channel then distorted 24 to 28 % too much (folded plates, `benchmarks/gbt_channel_distortion`). It was not released.

**Verification.** `tests/test_warping_lag.py`; R5 section 7 has the solid models.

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
On the made-up three-cell blade section of worked example 19 two lengths are missing: the 2D section's slowest end
effects decay over 4.3 and 1.4 chords, and the longest that `CrossSectionModes` finds is 1.1 chords.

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

**Status:** Fixed: the GBT section in #596, `benscoter_stiffness[6, 6]` in #593 ([GB-020](#gb-020)). Found 2026-12-29 ([#531](https://github.com/samhughes-fea/anisotropic-section-model/issues/531)).

**Affected versions.** 0.22.0, the first with the option, to 0.25.0, all run, with the same numbers. `junctions="points"`, the default, is not affected.

**Symptom.** With `junctions="faces"` the shear and torsion entries of the GBT stiffness and the Benscoter warping shear stiffness grow in proportion to the number of elements. On a 1.4 m by 0.66 m
box with 70 mm caps inside their lines, one, four and sixteen elements per wall:

| | 0.22.0 to 0.25.0 | fixed |
|---|---|---|
| GBT flapwise shear entry [N] | 3.199e8, 3.943e8, 7.002e8 | 3.058e8 at all three |
| GBT torsion entry [N m^2] | 1.036e8, 1.119e8, 1.460e8 | 1.151e8 at all three |

The $6 \times 6$ and the mass are not affected.

**How to reproduce.** The script in #531.

**Root cause.** A wall's end follows its joint by a rigid arm, which adds to its warping. The GBT stiffness gave that part to the beam strains and not to the warping amplitudes, so the warping jumped over
the wall's first element, and the energy of a jump goes as one over the element's length.

**Fix.** The arms' part of the warping is in the fields (R5 section 3.15, `WarpingLag`). In the Benscoter section #593 counts it: `benscoter_stiffness[6, 6]` of the box of [TW-009](#tw-009) went from 4.16e7, 4.99e7 and 8.40e7 N m^2 with 1, 4 and 16 elements per wall to 4.14e7 at all three. The rest of its distance from the 2D section's 5.19e7 is [GB-015](#gb-015).

**Why the tests missed it.** The GBT tests of the option had one element per wall, where the error is smallest.

**Similar code.** The tapered GBT section had it and is fixed too. Shear-deformable walls do not.

**Regression tests.** `tests/test_warping_lag.py::test_the_number_of_elements_does_not_matter`.

### GB-015

**Status:** Fixed, not yet released: the GBT section in #596, `benscoter_stiffness[6, 6]` and `ThinWalledSection.S_warping` in #601. Found 2026-12-29 ([#539](https://github.com/samhughes-fea/anisotropic-section-model/issues/539)). The default is affected.

**Affected versions.** 0.22.0 to 0.25.0, all run, with the same number. Earlier ones: not run.

**Symptom.** The warping shear stiffness is too small where a laminate is offset from its reference line and another is not, and depends on where the line is drawn.
The GBT section lacked as much. A clamped 3 m carbon box, 1.0 m by 0.3 m with 30 mm caps drawn on their outer faces, twists 0.7 % less with the fix.
`benscoter_stiffness[6, 6]` of a 1.4 m by 0.66 m box with two 20 mm webs, against the 2D section:

| Caps | `"points"`, before | fixed | `"faces"`, before | fixed |
|---|---|---|---|---|
| 70 mm, inside their lines | -24.9 % | -1.0 % | -20.2 % | +2.7 % |
| 70 mm, webs leaning 0.25 m | -24.4 % | +0.2 % | -21.2 % | +2.2 % |
| 30 mm at 20°, inside their lines | -10.1 % | -0.2 % | -9.0 % | +1.2 % |
| 70 mm, on their lines | -0.8 % | -0.8 % | +2.3 % | +2.4 % |
| 10 mm, inside their lines | +1.3 % | +2.0 % | +0.2 % | +0.8 % |

**Effect on results.** Restrained torsion near a clamp. The $6 \times 6$, the warping stiffness and the mass are not affected.

**How to reproduce.** The script in #539.

**Root cause.** The warping varies through a wall by $-n\,r_n$, and $r_n$ grows along the wall. That part turns with the twist rate and does not lag behind it. The sections gave a lag the slope of the warping of the walls' lines,
which holds a piece of the turning normals wherever a line lies off its wall's layer.

**Fix.** A lag takes the warping that is constant through each wall and slopes as the walls' layers do (R4.1a, R4.1c, R5 section 3.15). Both sections take it from `thin_walled/layer_warping.py`. One section on two sets of lines now gives one result, to round-off.

**Stored results.** The made-up blade section of worked examples 02, 18 and 19 has a Benscoter decay length of 0.21 chords, 0.22 before. In 02 the Benscoter root bimoment goes from -6.83 to -7.14 N m² and the tip twist from 3.1433 to 3.1431 mrad. All checks pass at their tolerances.

**Why the tests missed it.** The checks against the 2D section compared this entry for walls centred on their lines only. For caps off their lines they compared the warping stiffness and inertia ([GB-011](#gb-011)).
No test drew one section on two sets of lines and compared more than the $6 \times 6$.

**Similar code.** The solid engine has the strain in full.

**Regression tests.** `tests/test_warping_lag.py::test_the_lines_of_the_section_do_not_matter` and `tests/test_layer_warping.py`.

### GB-016

**Status:** Fixed, not yet released, found 2026-12-29 ([#556](https://github.com/samhughes-fea/anisotropic-section-model/issues/556)).

**Affected versions.** 0.22.0 (the first with the option) to 0.25.0; 0.22.0 and 0.25.0 run, with the same numbers. Only tapered GBT sections
(`gbt_neighbours`, `TaperedCrossSectionModes`) with `junctions="faces"`.

**Symptom.** The taper terms are wrong, in the 6 x 6 as well as in the GBT stiffness, where a wall's end has an arm to its joint at some
of the stations and none at others. Two pieces of a cap have none where they run in line. Straight pieces that slope can also have an arm of
1e-17 m at one station and exactly none at the next, so a box without anything special about it is affected by chance: 6 of 120 boxes
with straight sloping caps were. The error grows as the stations close in.

| Box with 70 mm caps, flat at the station before; largest ratio to the right value | step 0.4 m | 0.1 m | 0.025 m |
|---|---|---|---|
| 6 x 6, flapwise shear | 1.034 | 1.28 | 4.35 |
| 6 x 6, torsion | 1.015 | 1.13 | 2.53 |
| GBT stiffness, flapwise shear | 1.029 | 1.23 | 3.72 |

There is no largest effect: it has no bound as the step goes to zero. Among the boxes with straight caps the worst was 1.20, at 0.1 m. On three
clamped 12 m beams, where few elements are hit and shear matters little, tip deflections and twist moved by about 0.1 % at most.

**Evidence.** The script in #556.

**Root cause.** Each station listed its arms and left out those of zero length, and the lists of the stations before, at and after were paired
by position. Where they left out different ones, the walls behind the gap were compared with other walls. The difference of two
walls' arms over the step then counted as a rate, and went into the axial strain.

**Fix.** The arms are matched by wall and end, and an arm that a station does not have counts as zero there.

**Why the tests missed it.** In every tapered test section each arm was there at all five stations or at none.

**Similar code.** The warping that relieves the membrane shear (`_relief`) reads the arms of the middle station only; an arm of zero adds nothing
to it, so it is right. The slips are compared in number and by wall when the stations are joined. The GBT frame, the section
solve and the section with initial curvature take each wall's own arms at one station.

**Regression tests.** `tests/test_gbt_taper.py::test_an_arm_that_vanishes_at_one_station_keeps_its_wall`: flat caps before, at or
after the middle station, against caps bent there by 0.1 micrometre.

**Stored results.** None in this repository uses the option. Checked on whole blades downstream: no verdict changes.

**Workaround.** Bend or shift the point by a micrometre, so that every station has every arm.

### GB-017

**Status:** Fixed, not yet released: the GBT section in #596, `benscoter_stiffness[6, :6]` in #593 for `junctions="faces"` and in #601 for the default. Found 2026-12-29 ([#561](https://github.com/samhughes-fea/anisotropic-section-model/issues/561)). The default is affected.

**Affected versions.** 0.22.0 and 0.25.0, both run, with the same numbers. Others: not run.

**Symptom.** The couplings of the warping deviation with the beam strains are wrong where a laminate is offset from its reference line, and depend on where the line is drawn. On a made-up box without symmetry, 1 m by 0.25 m with
walls of 6 to 30 mm, they are up to 0.13 off the 2D section's, over the root of the two diagonal entries. The GBT stiffness at held warping depended on the lines as well.

**Effect on results.** A uniform beam that is free to warp had a false deviation and was too soft, by about the square of that number, 1 to 2 %.

**How to reproduce.** The table in #561.

**Root cause.** The work of the uniform beam's stress on a lag was summed over the walls' lines. That leaves out what the walls' moments and the arms do.

**Fix.** In the GBT section there is no such work to sum: by equilibrium it is zero on the fields of R5 section 3.15. In the Benscoter section the couplings follow from equilibrium (R4.1b), and so do their layup derivatives.
Taken in full they made the stiffness negative on 5 % of random sections of strips from one point with `hoop="free"` or `"restrained"`, which an independent review found before release.
They now go as far towards equilibrium as leaves half of the energy that the walls' sum leaves (R4 section 3.1). Boxes, channels and all sections with the default `hoop` that were tried take them in full.

**Stored results.** None hold a coupling that moves.

**Why the tests missed it.** They compared the diagonal of the 8 x 8, or sections with symmetry, where most couplings are zero.

**Similar code.** The 2D section has the couplings from its own fields.

**Regression tests.** `tests/test_warping_lag.py`: `test_a_uniform_beam_has_the_6x6_and_leaves_the_warping_alone` and `test_the_lines_of_the_section_do_not_matter`. `tests/test_layer_warping.py`:
`test_the_couplings_of_laminates_off_their_lines_are_the_2d_sections` and `test_a_section_does_not_depend_on_its_lines`.

### GB-018

**Status:** Fixed in #596, found 2026-12-29 ([#571](https://github.com/samhughes-fea/anisotropic-section-model/issues/571)). The default is affected.

**Affected versions.** 0.22.0, 0.24.0 and 0.25.0, all run, with the same numbers. Others: not run.

**Symptom.** `CrossSectionModes.n_sv_warping`, and with it the size of the GBT matrices, can change when the section's axes are moved: a Z with plies at 25° has 5 fields about its middle and 4 with its axes moved by (0.4, -0.3) m.
A slit tube has 2 in place of 3. Shear entries of the Z move by under 1e-4 of their scale.

**How to reproduce.** The script in #571. It gives 5 and 5 with the fix.

**Root cause.** Each force's field was tested by itself and the alike ones thinned out by a second tolerance. Far from the shear centre all forces warp a section almost alike, and what tells them apart fell under it.

**Fix.** The fields are combined over section forces of unit energy first, which do not depend on the axes.

**Why the tests missed it.** They count fields about the sections' own axes, and none of a slit tube.

**Similar code.** The solid section's fields follow another rule ([SM-028](#sm-028)) and were not changed.

**Regression tests.** `tests/test_warping_lag.py`: `test_the_axes_do_not_matter` and `test_a_tube_has_a_torsional_warping_only_when_it_is_slit`.

### GB-019

**Status:** Fixed in #596, found 2026-12-29 ([#581](https://github.com/samhughes-fea/anisotropic-section-model/issues/581)). The default is affected.

**Affected versions.** 0.23.0 to 0.25.0, all run, with the same numbers. 0.21.0 and 0.22.0 are not affected.

**Symptom.** Slowest end effect of an L with legs of 0.4 m, plies at 25° in one and 10° in the other: 463 m, 67.7 m and 31.9 m with the section's axes at 0, 0.6 and 1.1 rad. It is 0.29 m at all three with the fix. A 3 m clamped
L with plies at 20° and 10° deflects 10 and 21 % more under the two shear forces with the fix. Of 352 random sections 19 were hit, among them every L and triangle with laminates that couple stretch and shear.

**How to reproduce.** The script in #581.

**Root cause.** A warping field stood for a twist rate (the term of [GB-010](#gb-010)), 1 on the torque's warping and 0 on the shear forces'. Where the torque's warping is a combination of theirs there is no such field, and the code
measured the twist by a small rest.

**Fix.** No field stands for a twist rate. An amplitude carries the warping that can lag. The walls' own bending and twist go with the beam strains, and follow a lag only as far as equilibrium ties the twist to it (R5 section 3.15).

**Why the tests missed it.** They use boxes and channels, whose torque has a warping of its own.

**Similar code.** The Benscoter section takes the torque's warping as a field of its own and is not affected.

**Regression tests.** `tests/test_warping_lag.py`: `test_no_end_effect_is_much_longer_than_the_section` and `test_the_axes_do_not_matter`.

### GB-020

**Status:** Fixed in #593, not yet released, found 2026-12-29 ([#584](https://github.com/samhughes-fea/anisotropic-section-model/issues/584)).

**Affected versions.** 0.22.0, the first with `junctions="faces"` on thin walls, to 0.25.0, all run, with the same numbers. The default is not affected.

**Symptom.** Where a web ends on the face of another wall, `ThinWalledSectionAnalysis.benscoter_stiffness[6, 6]`, the shear stiffness of the torsional warping, depended on where the section's
axes are and grew with the number of elements along the walls. A two-cell section of isotropic walls, 0.9 m by 0.4 m, 12 mm and 8 mm thick (2D section: 4.634e6):

| Axes moved by, elements per wall | `"points"` | `"faces"`, before | fixed |
|---|---|---|---|
| (0, 0), 1 | 4.404e6 | 5.698e6 | 4.388e6 |
| (-0.4, -0.2) m, 1 | 4.404e6 | 4.438e6 | 4.388e6 |
| (3, -2) m, 1 | 4.404e6 | 1.197e8 | 4.388e6 |
| (0, 0), 16 | 4.404e6 | 6.066e6 | 4.391e6 |

The warping stiffness moved by up to 1.6 % with the axes on this section, and by up to 24 % with the elements on one of off-axis plies. The couplings of the warping deviation with the beam strains were up to 0.04
of the diagonal's scale off there, and 0.5 on a T.

**Effect on results.** Restrained torsion near a clamp with the option, where a web stands on a face. The 6 x 6 and the GBT stiffness are not affected, nor sections without such a web.

**Evidence.** The script in [#584](https://github.com/samhughes-fea/anisotropic-section-model/issues/584).

**Root cause.** The torsional warping lacked two things where a wall ends on another's face. The end hangs from its joint by a rigid arm, which warps with the twist rate, and the walls' first elements bridged the
jump that was left, with an energy that goes as one over their length. And the warping is measured from a plane through the section, whose slope was taken off the warping's slope
at every wall point, also at the buried end of the web, whose slip has no such part.

**Fix.** Both are in `omega` and its slope now. The arms take the walls' shear flow on, so the couplings are taken from equilibrium (R4.1b) and not from the walls' work, as far as the shear stiffness allows.

**Stored results.** None: no example or benchmark uses the option.

**Why the tests missed it.** They have the axes in the middle of sections with symmetry, and one element per wall. None compared this entry with the 2D section's for the option.

**Similar code.** The GBT section has the first fault in its shear entries at held warping ([#531](https://github.com/samhughes-fea/anisotropic-section-model/issues/531), open). The wall points of the solid engine's `WallMesh` do not use this warping.

**Regression tests.** `tests/test_benscoter_faces.py`.

### GB-021

**Status:** Fixed in #596, found 2026-12-29 ([#585](https://github.com/samhughes-fea/anisotropic-section-model/issues/585)). The default is affected.

**Affected versions.** 0.23.0 to 0.25.0, all run, with the same numbers. 0.18.0 to 0.22.0, all run, are not affected. Earlier ones: not run.

**Symptom.** Twist of a clamped 2 m beam over the twist with the warping free, for an L with legs of 0.4 m, 12 mm and 8 mm of one ply each:

| Plies, by leg | 0.23.0 to 0.25.0 | fixed | plate model |
|---|---|---|---|
| 0° and 0° | 1.000 | 1.000 | 0.70 |
| 20° and 10° | 1.279 | 1.000 | 1.03 |
| 20° and -10° | 1.781 | 1.000 | 1.18 |

What is left against the plates is a limit of the section model: the bending of the walls by a changing twist rate holds a real L, and the section strains have no such rate (R5 section 3.15).

**How to reproduce.** The script in #585.

**Root cause.** As [GB-019](#gb-019): an amplitude also carried the walls' bending, and on a section that hardly warps nothing ties it to the twist rate. With angled plies the free amplitude releases energy.

**Fix.** As GB-019.

**Why the tests missed it.** No test held the warping of a section that hardly warps.

**Similar code.** The tapered GBT section had the same term and is fixed too.

**Regression tests.** `tests/test_warping_lag.py::test_a_small_bend_in_a_leg_changes_nothing`.

### GB-022

**Status:** Fixed in #603, found 2026-12-29 ([#595](https://github.com/samhughes-fea/anisotropic-section-model/issues/595)).

**Affected versions.** 0.22.0, the first with the option, and 0.25.0, both run. Those between: not run. The default is not affected.

**Symptom.** With `junctions="faces"` and laminates off their lines, the first distortional mode of an L or a Z was the rigid rotation of the section, with zero stiffness (`n_rigid` 3 in place of 4). An offset of a millionth of the thickness was enough.

**Effect on results.** A beam that asked for `n` modes got one real mode fewer, and its twist had two unknowns for one motion, so its matrix was close to singular. The $6 \times 6$ is not affected.

**How to reproduce.** The script in #595.

**Root cause.** The joint of a corner is where the two mid-planes meet. The frame of the modes hung its walls from there, but kept the section point as the joint's position, and turned the section with it.

**Fix.** The frame's node is at the joint. Its rate along the beam goes into `TaperedCrossSectionModes` too: with laminates off their lines the flexibility of tapered closed boxes moves by up to 0.04 %, and by up to 0.8 % with a flange outside the cell.

**Regression test.** `tests/test_thin_walled_junctions.py::test_an_open_section_turns_as_a_rigid_body`.

**Why the tests missed it.** The tests of the option use closed boxes. Their walls shear when they twist, so the rotation is no rigid mode there.

**Similar code.** `ThinWalledSectionAnalysis._frame_node` had the position right. Joints under the foot of a web and walls that carry on sit on their lines.

### GB-023

**Status:** Fixed in #600, found 2026-12-29 ([#594](https://github.com/samhughes-fea/anisotropic-section-model/issues/594)).

**Affected versions.** 0.12.0, 0.18.0, 0.22.0 and 0.25.0, all run. Those between and earlier ones: not run.

**Symptom.** `SectionAnalysis.from_thin_walled` refused `gbt_neighbours` without distortional modes and pointed to `with_taper`. Each element then has a straight section, or one with the taper's part of the $6 \times 6$ only. On a
clamped 2 m channel, against sections that change along their elements, with 32 elements:

| Channel | `V_y` | `V_z` | Torque |
|---|---|---|---|
| both sides shrink to half | 1.01 | 1.55 | 1.00 |
| the same with the taper's part of the $6 \times 6$ | 1.00 | 0.92 | 0.87 |
| flanges shrink, web straight | 1.01 | 1.42 | 1.92 |

No warning was given. A tapered closed box is within 2 % with the taper's part. Beams of other elements were not looked at.

**How to reproduce.** The script in #594.

**Root cause.** The change of the warping along the beam is left out. It does not vanish with shorter elements.

**Fix.** `gbt_neighbours` is taken with `gbt=True` and no distortional modes; `TaperedCrossSectionModes.stiffness(0)` was right already. `with_taper` on an open section with GBT matrices and no distortional modes warns, and
so does `align_gbt_pair` where two such sections differ at the station they share. No result moves.

**Regression tests.** `tests/test_gbt_taper.py::test_an_open_section_that_keeps_its_shape_takes_its_neighbours` (two channels within 4 % of 3D bodies) and `test_only_open_sections_that_change_warn`.

**Why the tests missed it.** The tapered beams of the tests were closed sections.

**Similar code.** Sections with distortional modes and `gbt_neighbours` are right.

### GB-024

**Status:** Fixed, found 2026-12-29 ([#598](https://github.com/samhughes-fea/anisotropic-section-model/issues/598), [#599](https://github.com/samhughes-fea/anisotropic-section-model/pull/599)).

**Affected versions.** 0.11.0 to 0.25.0 (0.11.0, 0.20.0 and 0.25.0 were run). Only the 2D section's GBT modes
(`SolidCrossSectionModes`, `SectionAnalysis.from_solid(gbt_modes=)`), which are opt-in, on meshes whose station lines
lean, as beside the mitred corners of `SectionMesh.from_thin_walled`.

**Symptom.** Where the twist rate changes along the beam, the walls bent about 1.6 times too much, without a warning.

**Effect on results.** On an aluminium channel (0.10 m flanges, 0.12 m web, 1, 2 and 4 mm walls) the flanges turned
against the web by 1.59, 1.60 and 1.58 times the plate-theory value. A 0.5 m cantilever of it under torque, with a rigid tip, had 14 % too little
distortion at a quarter of its length. The decay rates of example 49's aluminium box move by less than 0.1 %,
those of its carbon box by up to 0.25 %. The 6 x 6, the mass, stress
recovery, `solid_mode_basis`, the spectrum and the thin-walled GBT are not affected, nor is anything with zero Poisson's ratio.

**How to reproduce.** The script in [#598](https://github.com/samhughes-fea/anisotropic-section-model/issues/598), which needs no data beyond itself.

**Root cause.** The hoop force of the warping's strain was freed by one hoop strain per wall station. The strain varies
along the wall, and where the station's line leans it varies across the station too. One value makes the force zero but
leaves tension at one face and compression at the other: a bending moment on the wall that is not there.
It does not shrink with the thickness, because the lean and the wall's bending stiffness shrink together.

**Fix.** The freed hoop strain is linear along the wall over each station, `c0 + c1 s`, and still uniform across it (R5 section 3.9).

**Regression test.** `tests/test_solid_gbt_hoop.py::test_restrained_warping_bends_a_mitred_channel_as_plate_theory_says`,
against the value by hand, within 2 %.

**Why the tests missed it.** They checked that the hoop force is zero, which it was, and the stiffness of a box, whose
modes this moves by less than 0.1 %. None looked at how the warping bends the walls, or at an open section.

**Similar code.** The rates of a tapered section (`stiffness_rate`) use the same strains and are fixed with it. The
Benscoter warping of the 2D section frees no hoop strain. The thin-walled modes have no stations across the wall.

### GB-025

**Status:** Fixed, found 2026-12-29 ([#602](https://github.com/samhughes-fea/anisotropic-section-model/issues/602), #608).

**Affected versions.** 0.18.0, 0.22.0 and 0.25.0, all run, default included. Earlier ones: not run.

**Symptom.** The eigenvalues of a section's distortional modes change with the reference lines, for one and the same body. On a 0.6 m by 0.4 m box with 12 mm walls the first moves by 6 to 9 % when the lines go from the mid-planes to a face, and
those of the walls' local modes are about 3.5 times too low.

**Effect on results.** Local buckling loads from GBT modes are too high, on the unsafe side. That box under uniform compression, 12 mm aluminium, ten modes, by the section's own matrices for a wave along a long beam; a wall with clamped edges has 176 MPa:

| Lines on | Modes alone | A beam, no shear-lag modes (default) | A beam, 4 shear-lag modes | Fixed, all three |
|---|---:|---:|---:|---:|
| mid-planes | 131 MPa | 131 | 131 | 131 |
| outer faces | 298 (2.3) | 199 (1.52) | 147 (1.12) | 131 |
| inner faces | 321 (2.5) | 228 (1.74) | 160 (1.22) | 133 (132 with shear-lag modes) |

With 4 mm walls the factors in a beam are 1.6 and 1.7, and with carbon walls ([45/-45/0]s, outer faces) 1.47. The shear-lag modes help less elsewhere: on a made-up wing with spar caps 4 mm off its lines (a 1 m pinned column, 20 elements, 12 modes) the
load is 1.39 times too high by default and still 1.29 times with four of them. Distortion of the whole box moves by a few per cent. Sections with symmetric laminates on their lines, the $6 \times 6$ and beams without distortional modes are right.
Tapered sections had it too: the bending strains that a changing section gives its walls were left out, so the modes' stiffness on two sets of lines differed by up to 37 % (an L whose flanges thin out).

**How to reproduce.** The script in #602.

**Root cause.** A mode's wall neither stretched round the section nor sheared at its reference line. Both belong at the laminate's own planes ($B_{22}/A_{22}$ and $B_{66}/A_{66}$). Set at a line off them, the layers slide as the wall bends and it resists bending along the beam
with $D + A h^2$.

**Fix.** Both conditions hold at the laminate's planes (`free_planes`, R5 section 3.18), in the frame elements, the layup derivatives and the tapered sections. One body now has the same modes on either set of lines, to round-off where the walls end at each
other's faces and no web is involved, or only upright webs drawn on their own middle; other webs still move them by about 1 % (GB-028). Where the section changes along the beam it is within 2 % (steep made-up tapers).

**What gets further from a reference.** The distortion of a channel with Poisson's ratio 0.3 and its lines on a face is up to 15 % off full folded plates, 10 % before: GBT leaves out the walls' free contraction, and the old error partly cancelled that. Against plates without
that contraction it is within 2.6 %, before up to 7 %. A steep tube that changes shape along the beam is 0.8 % stiffer in flap than its shell; before it was equal.

**Regression tests.** `tests/test_gbt_own_planes.py`: the modes, their matrices, the tapered stiffness and the layup derivatives.

**Why the tests missed it.** No test drew one body on two sets of lines and compared its distortional modes.

**Similar code.** The warping of the beam had the same fault (GB-008). `GeneralizedBeam` also keeps its walls' lines from stretching; it has no buckling, and its effect there is not measured.

### GB-026

**Status:** Fixed, found 2026-12-29 ([#605](https://github.com/samhughes-fea/anisotropic-section-model/issues/605), [#606](https://github.com/samhughes-fea/anisotropic-section-model/pull/606)).

**Affected versions.** Every version with the GBT modes up to 0.25.0, on both engines and in the closed-form
`gbt` module. 0.25.0 was run.

**Symptom.** The same symmetric section, solved on another machine or in another release, gave some modes and warping fields the
other way round.

**Effect on results.** None on the stiffness, the decay rates or a beam's displacements. Stored mode shapes and mode amplitudes
changed sign: examples 18 and 19 gave other signs here than the ones stored. A program that mixes the fields of two solves of one
section gets wrong numbers. A beam program's wall stresses on a tapered box went from 37 % over to 101 % under a 3D solid when the thin-walled
engine's matrices became sparse (#386), which only changed a sign.

**How to reproduce.** Move the corners of a box by 1e-14 m and compare the modes, as the regression test does.

**Root cause.** A field is made positive at its largest entry. On a symmetric section several entries tie for it, often with opposite
signs, and round-off chose between them.

**Fix.** Entries within 1e-6 of the largest count as tied, and the first of them decides (`_mode_sign`). Where there is no tie the sign
is what it was. The corner modes of `solid.corner` follow the same rule. Two modes with the same eigenvalue (a square, a round
tube) can still come out mixed: any mix of them is as right as another, and no sign rule can choose. `align_gbt_pair` joins those.

**Regression test.** `tests/test_mode_signs.py::test_moving_a_symmetric_section_by_round_off_turns_no_mode_round`.

**Why the tests missed it.** They compare what does not depend on the sign, or fix the sign themselves. GB-007 made one machine repeat
itself and left the tie in place.

**Similar code.** The spectrum's modes and the mode bases of neighbouring sections are joined by `align_mode_basis`, which does not depend on
the sign.

### GB-027

**Status:** Open, found 2026-12-29 in the review of #596 ([#607](https://github.com/samhughes-fea/anisotropic-section-model/issues/607)). The derivative warns since #610.

**Affected versions.** 0.18.0 and 0.21.0 to 0.25.0, all run with the same numbers. Earlier ones: not run. #596 does not settle it, and makes it worse on I-sections (below).

**Symptom.** A warping field that vanishes by symmetry is no field of the section, and it is there as soon as a ply turns and breaks the symmetry. The angle derivative at the symmetric layup lacks its part, and the beam jumps there. The layups are ordinary ones:
the turning ply's laminate has no coupling of stretch and shear ($A_{16} = 0$), as with all plies at 0° or 90° or with balanced ones, or two walls alike of which one turns.

**Effect on results.** Angle gradients of thin-walled GBT beams at such a layup. Error of a tip compliance's rate on 1.5 m carbon beams whose warping is held at both ends, as a share of the largest rate:

| Section and turning ply | Error |
|---|---|
| Channel, plies at 0° or 90° | 4 to 9 % |
| Channel, 0° ply of [45, -45, 0, 0, -45, 45] side walls on caps of angled plies | 10 to 63 %, with #596 10 to 39 % |
| L; box | 0.1 to 4 %; up to 0.1 % |
| I, one flange turning, [0], [0/90/0] or cross-ply | 14 to 24 %, with #596 16 to 24 % |
| I, one flange turning, balanced or quasi-isotropic, web laid up as the flanges | 1 to 35 %, with #596 14 to 51 % |
| The same with a web of ±45° | 1 to 31 %, with #596 17 to 107 % |

In the last row the twist's own rate is wrong: next to nothing in truth, and as large as the largest rate in #596. The jump of the stiffness is mostly below 1e-2 of the compliance, but 29 % on the second row's side walls with [30] caps:
that is GB-029 (#612, #614). Thickness derivatives and the $6 \times 6$ are not affected. No stored result is.

**Up to #596 also beside such a layup.** The fields were kept by their size against the largest, and one just below that limit was left out: 0.2 % of the rate at 0.5° and 0.04 to 0.06 % at 2° on the side walls above. With that field kept the error is 1e-7. #596 judges a field by the energy of its
lag, keeps this one, and is right at both angles.

**How to reproduce.** The script in #607.

**Root cause.** The field's shear energy grows with the square of the angle, and a field below a fixed share is left out. The derivative holds the fields of the section as it is. A new field changes the beam at first order, because its stiffness goes to zero with it.
With the vanished field put in by hand the jump of #607's channel falls from 6.7e-4 to 3e-7.

**Fix.** None yet: which field is missing depends on the ply that turns, so the section alone cannot know it. Until then `gbt_section_derivative` warns, and `missing_warping_fields` counts the fields that a turn brings. It found every case above 0.05 % of 128 channels, boxes, L and I. It also counts fields that hardly matter: 41 of
the 100 sections it found were less than 0.05 % off.

**Way round.** The mean of the beam's derivatives with the ply 0.1° to either side. With #596 it is within 0.2 % of the largest rate on eleven of these sections. In 0.25.0 it is as good on channels with plies at 0° or 90° and on I-sections, but not always on balanced
side walls: 7 % off, 2 to 4 % on single responses, where the caps couple only through one ply of ten degrees, since the derivative beside the layup is itself off there (above). One side alone can be 11 % off, and shear-lag modes do not help, not even all of them. A central difference on #596 needs steps of
0.5° or more: round-off in the weak fields moves the compliances by up to 1e-6.

**Why the tests missed it.** None compared a channel's angle derivative at a symmetric layup with sections built on both sides. One test of the shear-lag modes takes a quarter of the usual step to stay clear of such a change.

**Test of the warning.** `tests/test_thin_walled_derivatives.py::test_a_ply_whose_turn_brings_a_warping_field`.

**Similar code.** The number of fields may also differ between two stations of a beam. Not looked at. Timoshenko and Benscoter beams have no such choice of fields and are right.

### GB-028

**Status:** Open, found 2026-12-29 ([#609](https://github.com/samhughes-fea/anisotropic-section-model/issues/609)).

**Affected versions.** 0.22.0, the first with the option, and 0.25.0, both run, with the same numbers. `junctions="points"`, the default, ends every wall at the section points and is not affected.

**Symptom.** With `junctions="faces"` one body with a web has slightly different distortional modes and a slightly different $6 \times 6$ for different reference lines. An upright web on its own middle is exact, and so are sections without webs.

**Effect on results.** With GB-025 mended, over 700 random sections: eigenvalues of the modes by about 1 % (median), at worst 10 % on a box with a web and 16 % on a T. Compliance of the $6 \times 6$, over 160 sections: 0.1 % (median), at worst 3 %.
Before GB-025's fix the modes moved by more, for that reason.

**How to reproduce.** The script in #609.

**Root cause.** A web is tied to the wall it stands on where the two reference lines cross, or for a web that leans under the end of its line, and not under its own middle. The section point also stays a node of the wall under the web, so other lines
put the nodes elsewhere.

**Fix.** Not known yet. Placing the web's end and foot by its middle alone was tried and is not enough: the section point has to go out of the wall under the foot as well. This moves the $6 \times 6$ and `WallMesh`, which share the rule.

**Why the tests missed it.** The tests of webs compare a $6 \times 6$ with 2D sections within 1 %, and `tests/test_gbt_own_planes.py` has an upright web on its own middle.

**Similar code.** `WallMesh.from_thin_walled(junctions="faces")` places its feet by the same rule; the effect there is not measured.

### GB-029

**Status:** Open, found 2026-12-29 beside #607 ([#612](https://github.com/samhughes-fea/anisotropic-section-model/issues/612)). The section warns since #614.

**Affected versions.** 0.18.0 to 0.25.0, all run. Earlier ones: not run. #596 does not change it.

**Symptom.** Without shear-lag modes, which is the default, a thin-walled GBT section with caps of angled plies only and a web that hardly couples stretch and shear is far too stiff in torsion near a clamp. On a channel the stiffness also jumps: one ply of a
balanced web at 0.01° instead of 0° brings a warping field (#607) and 29 % more twist on a 1.5 m beam, 12 % on a 4 m one.

**Effect on results.** Twist per unit torque over that of laminated folded plates with the same rigid outline; carbon, 4 mm walls, [30] caps, warping held at the clamp:

| Section, web | Tip | Length | No shear-lag modes | 2 | All |
|---|---|---:|---:|---:|---:|
| Channel, [45, -45, 0, 0, -45, 45] | held | 1.5 m | 0.76 | 1.00 | 1.01 |
| | held | 4 m | 0.89 | 1.00 | 1.00 |
| | warps | 1.5 m | 0.85 | 1.00 | 1.00 |
| The same, one 0° ply at 0.01° | held | 1.5 m | 0.98 | 1.01 | 1.01 |
| I, [0] | held | 1.5 m | 0.53 | 0.66 | 1.00 |
| | held | 4 m | 0.68 | 0.80 | 1.00 |
| | warps | 1.5 m | 0.62 | 0.74 | 1.00 |

The plates twist alike at 0° and 0.01°, so the value at the symmetric layup is the wrong one. The I does not jump and is wrong at both. Of 324 channels, boxes, L and I, nine layups for the caps by nine for the web, 12 differ by more than 5 % from the same section with
all shear-lag modes (1.5 m, warping held at both ends), all with [30] caps. The others differ by less than 4 %. The $6 \times 6$ is not affected. No stored result has been found that is.

**How to reproduce.** `python benchmarks/gbt_angled_caps/laminated_plates.py`.

**Root cause.** The section keeps the warping in which uniform section forces lag. Near a clamp the amplitudes of these fields grow along the beam, and that growth pulls on the caps, which answer in shear where they couple the two. The warping that lets them is in none of the kept fields, unless the web couples too.
It is one field: with it alone the clamp costs the beam as much of its twist as with all shear-lag modes, within 4 % on the ten worst sections below.

**Fix.** None yet. That one field would do it, and it moves results. Until then `SectionAnalysis.from_thin_walled` compares the length that a clamp takes out of the twist with and without that field, and warns where the difference is more than a quarter of the section's size
(a beam of five sizes then twists 5 % too little). Of the 324 sections it finds the ten that are 15 % or more off. Two I-sections with [30] caps that are 6 and 7 % off stay below the limit. The other 312 are less than 4 % off, and the check is silent there. `CrossSectionModes.clamp_excess` is the number. It takes about a second on a section of 354 walls, whose
matrices take six.

**Way round.** All shear-lag modes: `gbt_shear_modes=CrossSectionModes(analysis).n_shear_modes`, within 1 % of the plates. Two are enough only on the channel with one element per wall; with `n_sub=3` they change little.

**Why the tests missed it.** The checks of a clamped end use isotropic walls, or compare a section with itself. None has caps of angled plies only, against another model.

**Test of the way round.** `tests/test_gbt_angled_caps.py::test_all_shear_lag_modes_twist_as_laminated_plates`; of the warning, `test_too_few_shear_lag_modes_warn` and `test_harmless_sections_stay_quiet` there.

**Similar code.** The Benscoter beam has one warping field. Not looked at on such sections.

### GB-030

**Status:** Open, found 2026-12-30 ([#653](https://github.com/samhughes-fea/anisotropic-section-model/issues/653)).

**Affected.** `SectionAnalysis.from_thin_walled(gbt_neighbours=, gbt_step=)`, 0.25.0 and main at 2fc5baf, with the same numbers. The option came in
0.22.0; the releases between were not run.

**Symptom.** On a section whose width changes along the beam, a bending moment twists the GBT section by the wrong amount, without a warning. Where only the depth
changes the twist is right.

**Effect on results.** Twist per unit bending moment on boxes 0.4 m wide with 10 mm caps and 3 mm webs [1e-10 rad/m per N m], width falling by 2 % per
metre with the first web staying where it is. The shell is 6 m long with ribs every 1 m, which hold the section's shape:

| Web depths [m] | GBT, no modes | GBT, 1 mode | 2D section with `taper_rates` | shell |
|---|---|---|---|---|
| 0.24, 0.12 | -1.7 | -2.2 | -3.6 | -3.5 |
| 0.20, 0.16 | -2.6 | -2.9 | -4.8 | -4.6 |
| 0.20, 0.05 | +1.0 | 0.0 | -2.4 | -1.8 |

With the depth falling at the same rate, GBT without modes is within 3 % of the 2D section on all three. A check on whole blades downstream changed no result.

**Reproduction.** The boxes are those of the script in #644, with the numbers of both tapers in #653.

**Root cause.** Poisson's ratio. Under bending the walls contract and the section moves in its own plane, and as the width changes along the beam that movement
changes too and shears the walls. GBT keeps the section rigid under the beam strains, so (R5.14) has no such shear. With a Poisson's ratio of zero GBT without modes, the 2D
section and the shell agree on all three boxes: -1.3, -1.2 and -1.2 on the first with its width falling, -2.0, -1.9 and -1.9 on the second and 0.7, 1.0 and 0.7 on the third. Walls that slide
along themselves, the first suspect, are counted rightly.

**Why the tests missed it.** `tests/test_gbt_taper.py` and `benchmarks/gbt_changing_tube` have no unsymmetric section whose width alone changes, and check no
twist under bending there.

**Similar code.** `with_taper` lacks the same coupling altogether (SA-006, #644).

**Fix.** Not done. Adding the missing shear alone is not enough: on aluminium boxes whose width falls it brings the twist from half the 2D section's to 1.1 times or more, but on
glass boxes with off-axis plies it overshoots by up to 1.2e-9 rad/m per N m. The walls' whole first-order solution, the one that SA-006 needs, is within 0.3e-10 on the aluminium sections tried and 1.1e-10 on the
glass ones (2D: -13e-10 to 0.4e-10), so one fix can serve both. Until then solve the section with its `taper_rates` where the twist under bending matters.

### GB-031

**Status:** Fixed in #601, not yet released, found 2026-12-31 by the full test run of that pull request.

**Affected versions.** Main from #596 on; in no release.

**Symptom.** The channel of `test_a_ply_whose_turn_brings_a_warping_field[cross-ply]` with one ply 0.1° off its 90° has a GBT stiffness that differs between processor types by up to 3e-5 of a column's largest entry, and the tip compliance
of a 1.5 m beam of it by 2e-5 of its scale. The test takes a central difference over 0.2° and failed on some machines of the tests, not on others.

**Effect on results.** Only where a field barely counts as one that lags, a ply a fraction of a degree off a symmetric layup. Of 60 random sections none moves by more than 2e-10 of its scale with the fix.

**How to reproduce.** Run that test with `OPENBLAS_CORETYPE=Haswell` and with `SkylakeX`: the first failed, the second passed.

**Root cause.** The amplitudes that a uniform beam carries per unit force (`WarpingLag.carried`) were solved from normal equations, which square the condition number. The force that goes with a field of unit warping grows as its lag gets
smaller, so round-off of 1e-16 came out as 1e-4.

**Fix.** The solve is done in the axes of the section forces, without the square. The amplitudes that the fields' own forces carry are 1 and 0 to 1e-12 (2e-5 to 7e-5 before).

**Why the tests missed it.** #610, which brought the test, ran on one Python version, on a machine where it passes. No test looked at the amplitudes themselves.

**Similar code.** The projection of the forces that bring no lag (`WarpingLag._kept`) also squares a condition number. Its error on this channel is 1e-18 of the forces.

**Regression tests.** `tests/test_warping_lag.py::test_a_field_that_hardly_lags_is_carried_to_round_off`.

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

### DC-003

**Status:** Fixed, found 2026-12-29 while writing the flatback check of V8
([#436](https://github.com/samhughes-fea/anisotropic-section-model/issues/436)).

**Symptom.** The module docstring of `external.precomp` said PreComp returns the flap and edge
bending stiffnesses about the tension centre.

**Evidence.** WISDEM 4.3.0's `precomp.properties` returns `q11zsqa` and `q11ysqa`, taken about
the first pass's `z_sc` and `y_sc`, which sum the two surfaces and leave the webs out. On the
made-up flatback of `benchmarks/precomp_flatback` the recorded `EI_edge` matches the second
moment about that point to round-off, and is up to 0.03 % above the one about the tension
centre. The difference is `EA` times the square of the two points' distance.

**Fix.** The docstrings say which point the stiffnesses are about. ASM passes WISDEM's numbers
through unchanged, so no result moves.

**Regression test.** `tests/test_benchmark_precomp_flatback.py::test_recorded_precomp_is_the_predicted_double_count`.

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

### SM-034

**Status:** Fixed in #540, found 2026-12-29 ([#529](https://github.com/samhughes-fea/anisotropic-section-model/issues/529)).

**Affected versions.** All with `SolidCrossSectionModes`, up to 0.25.0.

**Symptom.** Some round tubes have one or two warping fields more than others next to them, so
`align_mode_basis` refuses their `"solid_gbt"` bases.

**Effect on results.** The extra fields are round-off scaled up to unit size. A beam with them is at most 1e-7
more flexible:

| Section (2 mm wall) | Fields before | Fields now | Largest change in tip flexibility |
|---|---|---|---|
| isotropic tube, radius 0.08 or 0.102 m | 19 | 19 | none |
| isotropic tube, radius 0.09, 0.10, 0.101 or 0.12 m | 21 | 19 | 9e-8 |
| tube of 30° plies | 28 | 24 | 4e-8 |
| tube of 45°/−45° plies | 30 | 26 | 3e-10 |
| box, plies at 0°, 0.1°, 30°, 45°/−45° or 90° | 21 to 30 | the same | none |
| box, plies at 0.01° | 28 | 28 | 1e-7 |

**Evidence.** Tubes of 48 straight walls, one element each, with two distortional modes
(`tests/test_mode_basis_alignment.py`).

**Root cause.** A round tube has no torsional warping, and the solve returns round-off for it, about 1e-12 of the
bending shear's warping. `cross_section_modes._orthonormal` drops a column below 1e-12 of the
largest, so some tubes kept it. The thinner the wall, the larger the round-off: 2e-10 for a 0.1 mm wall.

**Fix.** As in the thin-walled engine, a column counts when its shear energy is above a fraction (1e-20) of its
force's complementary energy. Round-off gives up to 1e-24 on these tubes and plies 0.1° off the axis 1e-15. The
layup derivatives take the same columns.

**Verification.** `tests/test_mode_basis_alignment.py::test_round_off_is_no_warping_field_of_a_tube` (numerics; fails
before the fix) and `test_a_small_warping_field_is_kept`. Examples 43, 49, 51 and 54 do not move.

**Why the tests missed it.** The tests of tubes checked their results, which the extra field hardly moves, and not their
number of fields. Only the thin-walled engine had that test (`tests/test_warping_modes_tube.py`).

**Similar code.** The thin-walled engine already measures the energy. The `"beam"` and `"spectral"` bases drop fields by
the size of the whole field, in-plane part included, and gave the same number at every tube tried.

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
had the same symptom from another cause, round-off ([SM-034](#sm-034)).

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
