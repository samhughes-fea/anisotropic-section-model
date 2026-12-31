# Changelog

## [Unreleased]

### Added

- `TaperedWalls`, `SaintVenantRecovery(slopes=)` and `SectionStrength.from_thin_walled(slopes=)` take sections with `junctions="faces"`, for webs that stand in thick caps (R9 section 3.10). The webs' shear flows are within 1.1 % of the 2D tapered section's on a made-up box with 50 mm caps, where the default walls have 3 to 12 % too little (part of D6 SM-008). No default and no result changes (#677) (#678).
- Stresses in the foam of a thin-walled section under fluid pressure: `PressureResponse.fill_stresses` gives all six on the foam's edge, and `traction()` the normal and shear stress on its bond to the walls (R2 section 3.22). Crushing is within 1 % of the 2D section's on made-up boxes, the largest shear up to 11 % low. No result changes (#675) (#676).
- `thin_walled.wall_buckling`: an optional check of local wall buckling at one section by finite strips ([R19](docs/r/R19_wall_buckling.md)). It gives the load factor, half-wavelength, wall and mode, and counts the core shear of sandwich walls and fluid pressure. Springs for foam behind a wall are refused where a real foam core showed them far on the unsafe side, and warn near there. No other result changes (#657) (#661).
- Foam in the cells of the default thin walls under fluid pressure (R2 section 3.22, #664): `fill=` of `ThinWalledSection.pressure` and `ThinWalledSectionAnalysis.pressure` takes an isotropic material for every closed cell or for chosen ones. The foam carries the pressure across, so the walls bend far less. Without `fill` no result changes. The foam's own stress is not checked (#665).
- `SectionStrength.from_thin_walled(slopes=)`, `SaintVenantRecovery(slopes=)` and `thin_walled.TaperedWalls`: wall strains and ply stresses of a tapered section on its thin walls, with how far each section point moves along the beam from `wall_slopes` or `ThinWalledSection.slopes_to` (R9 section 3.10). Nothing changes without slopes (#656).
- Fluid pressure on the default thin walls (R2 section 3.22, #647): `ThinWalledSection.pressure` and `ThinWalledSectionAnalysis.pressure` take a pressure round the outside or one for each wall, and give the walls' hoop strains and curvatures, the beam strains and the load's resultant. `SaintVenantRecovery.at(pressure=)` and `SectionStrength.from_thin_walled(loads=)` add its ply stresses to those of the section forces. `thin_walled.end_thrust` gives the thrust on a closed end, which is not added. Hollow cells only. No existing result changes (#652).
- `thin_walled.trimmed_walls`: the section whose walls end at each other's faces, with the pieces of a wall on its own material, the walls' ends and the joints that have no room for it (#534).
- The solid section's dynamics are checked against a separate code for the first time ([V19](docs/v/V19_calculix_section_waves.md), `benchmarks/calculix_section_waves`): waves along the beam and cut-on frequencies of laminated sections, at rest, under axial force, bending and torque, and spinning, agree with CalculiX to 1e-6 (2e-5 under spin) (#611) (#613).
- The torsional stiffness of a three-cell sandwich box is checked against the 2D section (`tests/test_sandwich_box_torsion.py`), and U7 states a limit: thin walls with `junctions="points"` whose lines are on the skin's outside are 2 to 6 % too soft in torsion there. No result changes (#591) (#592).
- The solid section's damping matrix is checked against a separate code for the first time ([V18](docs/v/V18_anba4_damping.md), `benchmarks/anba4_damping`): on three made-up sections the loss of each ply matches its energy in ANBA4's own solution, and the whole 6 x 6 matches ANBA4's stiffness continued to complex moduli, to 3e-9, tolerance 1e-7. `external.anba4.write_anba4(groups=)` asks the driver for the products of the stresses over groups of elements (#578) (#579).
- The solid section's layup derivatives are checked against a separate code for the first time ([V17](docs/v/V17_anba4_derivatives.md), `benchmarks/anba4_layup_derivatives`): the derivatives of the 6 x 6, the mass matrix and the ply stresses for a ply's angle, tilt and thickness agree with finite differences of ANBA4 to 2e-8 on three made-up sections, tolerance 1e-7. `external.anba4.straight_t6` keeps the mesh's ply tags and node velocities, so a layup derivative can be taken on the mesh ANBA4 solves (#576) (#577).
- Exit test of the shear-deformable walls before they can become the thin-walled default ([V15](docs/v/V15_shear_deformable_walls.md), `tests/test_wall_mesh_exit.py`, #533): every output on every geometry, and stiffness, mass, decay rates and taper against the 2D mesh. They do not pass yet, and V15 lists why. One new fault is logged and open: joints of three sandwich walls with `corners="straining"` are far too stiff in shear (D6 SM-035, #532). No default and no result changes (#537).
- Documentation for thin-walled sections: a how-to page ([U9](docs/u/U9_thin_walled_how_to.md)) that says which section model to choose and covers curved, twisted and tapered beams, thermal loads, distortion, shear-deformable walls and layup derivatives; a reading order for the thin-walled derivations ([R](docs/r/index.md)); and every public name in the API reference, with a test that keeps it so. Docs only (#559) (#560).
- Your own laminate for the trailing-edge bond of a blade cut, refs #360 (R1 section 3.9): `ThinWalledSection.from_geometry(bond_laminate=)`, `from_layered_cut` and `thin_walled_from_cut` take a laminate, scaled to the bond's thickness on each wall, or a function of that thickness. The default stays both skins pressed into the room there is, and no result changes. A cut with no bond warns that the laminate is not used (#545).
- The trailing edge on thin walls is checked against the solid section ([V16](docs/v/V16_trailing_edge.md), `tests/test_trailing_edge_thin_vs_solid.py`). Axial and bending stiffness, mass and the stresses in the bond agree. Two faults are logged and open: thin walls are too soft in torsion and flapwise shear where the skins touch (D6 TW-011, #542), and ply-thickness derivatives on a geometry kernel mesh are wrong there (D6 SM-036, #543) (#545).
- Worked example 19 says that thin-walled GBT misses the end effects in which a section's cells rack against each other (D6 GB-013, #470), and how far they reach on its blade section: 4.3 and 1.4 chords. Docs only (#626).

### Fixed

- The interlaminar stresses of thin walls beside foam under pressure (`fill=`) no longer depend on which way a wall is drawn (D6 TW-021, R2 section 3.22): the foam's stress on the wall is counted. They move by about the foam's traction, up to 0.13 MPa at 0.1 MPa on a made-up aerofoil; in-plane stresses and sections without `fill=` do not (#684) (#688).
- `SectionStrength.from_thin_walled(laminates=)` warns that it has no effect and will be removed (D6 SA-007). It never had one (#686) (#688).
- A strength check of a tapered section takes laminates that get thinner or thicker along the beam: `ply_slopes=` of `SectionStrength.from_thin_walled`, `SaintVenantRecovery` and `TaperedWalls`, from `ThinWalledSection.taper_to` or `thin_walled.ply_slopes` (D6 TW-020, R9 section 3.10). `slopes=` alone left out the axial force that a thinning cap sheds: webs read up to 17 % too low on a made-up box with carbon caps. `slopes_to` warns where the laminates differ. Without `ply_slopes=` no result changes (#683) (#687).
- Restrained torsion of thin walls whose laminates lie off their lines (D6 GB-015, GB-017, R4 section 3.1, #539, #561). The warping shear stiffness, `benscoter_stiffness[6, 6]` and `S_warping`, was up to 25 % too small with thick caps drawn on their outer faces, and its couplings with the beam strains depended on where the lines are drawn. **Default results move** on such sections, and with them beam models that read `benscoter_stiffness`; sections whose laminates are symmetric about their lines keep theirs. The 6 x 6, the warping stiffness and the GBT stiffness do not change (#601).
- The stiffness of GBT sections with a warping field that hardly lags, a ply a fraction of a degree off a symmetric layup, no longer holds round-off of up to 1e-4 that depended on the processor (D6 GB-031, main only since #596). Other sections keep theirs to 2e-10 (#601).
- `gbt_section_derivative` warns where an angle derivative is wrong because the ply's turn brings a new warping field, and `thin_walled.missing_warping_fields` counts such fields (D6 GB-027, open). This happens at ordinary layups: a turning ply in a balanced laminate or with all plies at 0 or 90 degrees, or one of two equal flanges turning. **The rates of a GBT beam are then wrong by a few per cent up to their full size**; the mean of the derivatives with the ply 0.1 degrees to either side is right. The fault is in 0.18.0 and 0.21.0 to 0.25.0. No result changes (#607) (#610).
- Thin-walled GBT modes no longer depend on where the walls' reference lines are drawn (D6 GB-025, R5 section 3.18). A mode's wall now keeps from stretching and shearing at its laminate's own planes and not at the line. **Results move, defaults included, where distortional modes are asked for on laminates that sit off their lines or are not symmetric**: local buckling loads were up to 1.8 times too high, on the unsafe side, and the distortion of a whole box moves by a few per cent. Tapered sections also take the walls' own bending as the section changes: up to 0.9 % on a steep tube with its laminates on their lines. Sections with a web that leans or is drawn off its middle still move by about 1 % between lines with `junctions="faces"` (D6 GB-028, open, #609). Straight sections with symmetric laminates on their lines, the 6 x 6 and beams without distortional modes do not move. **Stored results move:** in worked example 19 the blade section's three slowest distortions decay over 1.16, 0.65 and 0.40 chords (1.12, 0.65 and 0.40 before; its caps sit off their lines) (#602) (#608).
- GBT sections of thin walls: one rule for the walls' warping near a clamp or where the section changes (R5 section 3.15, `thin_walled.warping_lag`). A warping amplitude now carries only the warping that can lag behind the beam; the walls' own bending and twist stay with the beam strains. This settles D6 GB-018, GB-019 and GB-021 (#571, #581, #585) and the GBT part of GB-014, GB-015 and GB-017 (#531, #539, #561). **Default results move**: a clamped L or X with angled plies twisted up to 1.8 times as much as a free one, with end effects up to hundreds of metres long; on random made-up sections, clamped and 3 m long, closed boxes with balanced laminates on their lines move by up to 0.2 % at the tip, with angled or unsymmetric ones by up to 6 %, and with laminates off their lines by up to 19 %; triangles and open sections with angled plies or laminates off their lines can move by half and more. **Stored results move:** in worked example 18 the slowest shear-lag mode of the blade section decays over 0.29 chords, not 0.30; in example 49 the errors of thin-walled GBT move by at most 0.4 points in 1613 %. The warping amplitudes may differ in number and scale. The 6 x 6 and the Benscoter stiffness do not change. Stated limits: an L, T or X does not feel a clamp, and **an open section that hardly warps, with angled plies and a torque at a tip that is free to warp, twists up to 24 % too little**, where 0.25.0 was within 2 % on one such section and 17 to 40 % too high on others. D6 also logs GB-022, GB-023 and GB-027, open (#596).
- Ply stresses, wall stresses, interface stresses and ply failure of a solid section solved on its tapered beam (`taper_rates`, `node_rates`, `SolidSectionAnalysis.between`) are read in axes that lean with the fibre, as its stiffness always was (D6 SM-047, R9 section 3.5, #619). **These results move on tapered solid sections**, by about the lean times the largest stress: on a made-up carbon box shrinking by 5 % per metre the in-plane ply shear was 11 to 18 % off and the largest exposure 2 to 5 % too high. Their layup derivatives move with them. Section matrices, section-axis stresses, thin walls and prismatic sections do not (#620).
- The 2D meshes of thick blunt trailing edges no longer have elements inverted at a corner, but for a few extreme sections, and `SectionMesh` warns of any element that is (D6 SM-055). **The meshes of such edges change**: on 268 made-up thick sections axial stiffness by at most 0.07 %, bending and torsion 0.37 %, shear 0.51 %, and peak stresses right at the inner corner of the edge mostly by up to about 35 % (#660) (#671).
- A curved or twisted thin-walled section (`initial_curvature`) whose walls are all on one line is refused with an error (D6 TW-014). It returned round-off without a warning, because such walls carry no shear across their line. No other result changes (#630) (#680).
- D6 bug log: TW-019, foam in the cells is missing from the thin walls' stresses under section forces (#679), open. U9 shows how to draw the foam as strips, and a test holds it against the 2D section. No result changes (#681).
- The warning of webs on foam (D6 TW-016), and `thin_walled.webs_on_foam`, name a web from 30 % of its shear stiffness lost in its feet, not 50 %: also where a thin layer of glass lies between web and foam. No other result changes (#643) (#682).
- `SectionMesh.from_thin_walled` no longer refuses a turn that the stack is too thick for as "inverted or degenerate" with some values of `elements_along` (D6 SM-057): the wall in question takes the nearest number that fits. Every section that meshed before keeps its mesh (#669) (#670).
- `SectionMesh.from_thin_walled` meshes a turn that the stack is too thick for also where the plies change between two walls in line, such as a reinforced blunt trailing edge (D6 SM-056). It stopped with "the stack is thicker than the turn of the mid-line". Every section that meshed before keeps its mesh (#668) (#670).
- `junctions="faces"`: skins that curve where they meet in a corner, as at a trailing edge drawn in short pieces, end where their mid-planes meet (D6 TW-015, R2 section 3.11, #632). Since #534, which is in no release, a short piece could be cut back past its own other end, without a warning: thin walls hardly changed, but `GJ` of `solid.WallMesh` fell by up to 27 % and ply-thickness derivatives were wrong by factors of 100 and more. Pieces that share a wall's end now do so in the proportions they are drawn in, which moves sections with a curved corner and no such piece by up to about 1 %, and a wall that is left without material raises an error that names it. Only `junctions="faces"` on walls drawn in pieces changes; no default uses it (#639).
- A 2D mesh with a wall shorter than its stack that is tied at both ends can be solved whatever the order of its walls, and so can its thickness derivatives (D6 SM-054). Some orders stopped with "tied node N is itself a master of another tie" (#659) (#666).
- `SectionMesh.from_thin_walled` mitres corners of two walls whose laminates have different offsets (D6 SM-048, #622), and ties them where the walls turn by less than 17 degrees. Such a section is no longer refused, and `WallMesh` with `corners="straining"` works on it. One body drawn on two sets of lines gives one mesh. Other meshes do not change (#624).
- `SectionMesh.from_thin_walled` meshes a blunt trailing edge that is shorter than its skin is thick (D6 SM-052). It refused such sections as "inverted or degenerate", depending on the number of plies and elements. No section that was meshed before changes (#650) (#651).
- Pressure on thin walls with foam in the cells (`fill=`, unreleased) holds the skin over the whole thickness of a web, not at its middle, and takes the shear through a wall from the elements it is solved on (D6 TW-018). Beside the foot of a web thicker than the skin, the skin's bending stress was up to 62 % too low; it is now within 6 % of the 2D section's on isotropic boxes, and higher on laminated ones. Nothing changes without `fill=` (#673) (#674).
- D6 bug log: GB-030, a GBT section on neighbouring sections (`gbt_neighbours`) twists wrongly under bending where its width changes along the beam (#653), open. Docs only (#654).
- A `UserWarning` names webs that stand on foam with most of the skin's glass beyond it (D6 TW-016, open, R2 section 3.11). Thin walls, and shear-deformable walls with rigid corners, join them as if they stood on the glass: 22 % too stiff in torsion on a made-up box, 61 % in shear along the web on another. `thin_walled.webs_on_foam` gives the webs and the part of their shear stiffness that is lost. No result changes (#643) (#648).
- `SectionMesh.from_thin_walled` warns where walls lie inside each other away from their joints, with the walls and the share of the area that is there twice, and refuses such a section with `junctions="butt"` from 1 % on (D6 SM-049, #633). At a sharp edge with 36 mm skins `"butt"` gave 17 % of the area twice and an axial stiffness 30 % too high. A wall cut back past its own end is named, where the error only gave an element number. Walls with `corners="straining"` no longer pass on the warnings of the small section that a sharp corner is worked out on; their own warning names the corner. No mesh changes (#634).
- Docs: R12 section 8 and U7 say for which plies a changing GBT section (`gbt_neighbours`) gives a twisted closed cell's extension-twist coupling (isotropic and 0/90 walls within 8 %, down to 0.55 of it with `[45/-45]s`), and that the bending-twist coupling of `with_pretwist` is nearly right on wide sections and not on nearly round ones. A test holds the first; no result changes (#628) (#640).
- `with_pretwist` warns where its extension-twist coupling is too large (D6 SA-005, open, #628). The coupling leaves out the section's warping, which counts to the same order. **It is 2.5 times too large on a closed box twice as wide as deep, 6.4 on a square bar, and should be zero on a round section**; thin open walls of balanced plies are right. The warning says which solve to use instead. R12 and U7 now give the reach of the thin-walled `initial_curvature`: its rigid corners make the coupling up to 45 % too small on closed cells with off-axis plies, where R12 blamed ply-level terms and said uniform walls were within 4 %. The faults are in 0.2.0 and 0.21.0 to 0.25.0. No result changes (#631).
- `with_taper` warns where a taper should couple extension or bending with twist, which it leaves out (D6 SA-006, open, #644). It names the way round: solve the section with `taper_rates`. No result changes (#649).
- D6 bug log: SA-006, `with_taper` has no coupling of bending with twist, so a bending moment twists a tapered section wrongly, on some far too little (#644), open. Docs only (#645).
- D6 bug log: TW-014, a curved or twisted thin-walled section whose walls are all on one line returns round-off instead of an error (#630), open (#631).
- Corners and joints of shear-deformable walls with `corners="straining"` have a new law (D6 SM-035, R2 sections 3.13 and 3.17). **Results of that option change.** Joints of three sandwich walls with off-axis faces made a section up to 58 % too stiff in edgewise shear, and webs with a face on one side of the core only left it 20 to 26 % too soft in flapwise shear; both are within 3 % of the 2D section now. Other stiffnesses of the option move by up to 1 %, the twist of a box under pressure by up to 1.5 %. Walls get one more element beside a sharp corner. A joint of three walls that cannot be drawn as a small 2D section, a web between unlike skins for example, keeps its angles, as does a corner sharper than about 18°: a `UserWarning` names them, and their normals are bonded, so the web keeps its shear stiffness. Rigid corners, the default, do not change (#532) (#573).
- Heat and moisture on tapered walls with `corners="straining"` use the corners' laws of the sections on either side, not the station's (D6 SM-039). On a box whose corner angles change along the beam the twist rate from cooling was 30 % too small and is now within 1 % of the 2D section (#569) (#573).
- Restrained warping of walls with `corners="straining"` counts the joints' energy (D6 SM-043). `benscoter_stiffness` and `warping_constant` hung on the element length and were up to 5 times too high on sandwich boxes. The shear part is now that of the same walls with rigid corners (#589) (#573).
- A taper's effect on solid walls with `corners="straining"` is read along the joints' own sloping lines (D6 SM-044, R2 (R2.25a)). (#590) (#573).
- Tapered sections with `corners="straining"` no longer go wrong where a joint's small stiffness turned singular (D6 SM-045, R2 (R2.25a)). **Results of that option change on tapered sections.** Sandwich boxes were up to 32 % of the flexibility's diagonal off at slopes of 10 to 25 mm per metre; they are within 1.3 % of the 2D section. A two-cell box of solid [45/-45] walls was 7 % off since #573, in no release (D6 SM-050) (#597, #638) (#636).
- The laws of corners and joints with `corners="straining"` keep their digits on long walls (D6 SM-051). Derivatives of tapered walls by a ply depended on the processor type, by 0.2 % for the twist by heat. Only unreleased versions had it (#641) (#642).
- `solid.WallMesh` warns where a sandwich web has its face laminate on one side of the core, or mostly on one side, or a wall is joined at one of its faces, and says how much shear stiffness each such wall loses (D6 SM-040, R2 section 6). The section is then up to a third too soft in shear, or too stiff between skins of ±45° plies only. The fault is in 0.22.0 to 0.25.0 and stays open for rigid corners, the default; `corners="straining"` does not have it any more (#573); 2D meshes and thin walls do not have it. No result changes, refs #570 (#580).
- `SectionMesh.from_thin_walled` meshes sharp edges between curved skins drawn in short pieces (D6 SM-053). Main refused some of them since #534 ("inverted or degenerate"). In 0.22.0 to 0.25.0 such edges, between 18° and 37°, were tied without a warning, with up to 7 % too much material on thick skins (D6 SM-033) (#655) (#658).
- `SectionMesh.from_thin_walled` refuses a corner it cannot join (D6 SM-048, #622). Two walls with the same ply thicknesses and different laminate offsets were mitred, but their plies did not meet: the 2D section was open there, without a warning, and far too soft in torsion. The error names the section points and says what to do: one offset for both laminates, `junctions="butt"`, or `"tie"`. `WallMesh` with `corners="straining"` solved its corner laws on such meshes and refuses them too. No other result changes (#623).
- Tapered GBT sections with `junctions="faces"` compare each wall's arm with its own at the next station (D6 GB-016, #556). Where an arm vanished at one station, walls were compared with other walls: up to 4.4 times the 6 x 6 flapwise shear stiffness on a box with stations 25 mm apart (#557).
- `junctions="faces"` ends a web at the face of the wall it stands on however finely the walls are drawn (D6 TW-009, R2 section 3.11, #526). Where a web's first piece was short beside the depth of the cut, the option did nothing, without a warning: a box with 70 mm caps and webs in 8 or more pieces was 3 % too heavy and 14 % too soft in flapwise shear, as with `"points"`. The same in `WallMesh.from_thin_walled(junctions="faces")`. Such sections change; those whose joints all had room do not, and no default does. A joint that really has no room is left as it is, now with a `UserWarning`. `analysis.section` holds the points between a web's pieces where the analysis has them, moved onto the web's own material (#534).
- `junctions="faces"` ends a web at the edge of a cap at the skin's face, beside the cap, and no longer at the cap's inner face (D6 TW-010, R2 section 3.11, #538). On a made-up section with 25 mm caps and the webs at their edges, the webs were 25 mm too short at each end and shear-deformable walls had 18 % too little flapwise shear stiffness against the 2D section; now 8 %, as with `"points"` or better. No default changes (#534).
- `solid.gbt_decay_rates` and `solid.benscoter_decay_rates` no longer return false slow decay rates (D6 SM-046, R13 section 6a). Round-off in the zero roots of the beam's rigid motions came back as rates of up to 0.22 per metre that moved with `scale`, in about a quarter of the calls on made-up sections, and with a `scale` under a fifth of the section's size true rates could be missing. The fault is in 0.21.0 to 0.25.0. **Stored results move:** in worked example 49 the six errors of thin-walled GBT without distortional modes on the carbon box were measured to false rates; they go from about 100 % each to 1613, 1613, 209, 139, 139 and 121 %. The I-section's slowest rate with one thin-walled mode goes from 1.8 to 0.09 % off, and nothing else moves by more than 0.2 percentage points (#615) (#616).
- The signs of the GBT modes and warping fields of a symmetric section no longer depend on round-off (D6 GB-026). Where several entries tie for the largest, the first now decides. **Some modes of symmetric sections change sign**, and with them their amplitudes and stored shapes. Stiffness, decay rates and displacements do not move (#606).
- The GBT modes of a 2D section no longer bend the walls too much where the twist rate changes along the beam (D6 GB-024, R5 section 3.9). On a mesh with mitred corners, such as `SectionMesh.from_thin_walled`, the walls of a channel bent 1.6 times too much. **This moves results** of `SectionAnalysis.from_solid(gbt_modes=)` and `SolidCrossSectionModes` wherever Poisson's ratio is not zero: a channel's distortion near a clamp by about 15 %, a box's decay rates by up to 0.25 %. The 6 x 6 does not move (#599).
- GBT modes of open sections with `junctions="faces"` and laminates off their lines (D6 GB-022): the first mode of an L or a Z was the section's rigid rotation, without stiffness. **Results with this option move**: such open sections get their real modes, and tapered closed boxes change by up to 0.04 % in flexibility (0.8 % with a flange outside the cell). The default does not change, closes #595 (#603).
- `junctions="faces"`: the Benscoter section of walls that end at each other's faces no longer depends on where the section's axes are, nor on the number of elements along the walls (D6 GB-020, R4 section 3.1, #584). Its warping shear stiffness `benscoter_stiffness[6, 6]` was 30 % too large on a two-cell section and 27 times with the axes 3 m and 2 m away. The couplings with the beam strains follow from equilibrium. Results with the option change where a web stands on a face; no default uses it. Beam models that read `warping_constant` or `benscoter_stiffness` from sections built with the option change with them (#593).
- `junctions="faces"` gives a corner one joint where one wall has its mid-plane on its reference line and the other does not (D6 TW-012, R2 section 3.11, #547). The first wall hung from the section point and the second from where the mid-planes meet. On a 0.2 m deep box with 30 mm caps the thin-walled section was 33 % too stiff in flapwise shear and 18 % in torsion, and `WallMesh` 8 % and 3 % too soft; both are now within 0.5 % of the 2D section. Without symmetry, `CrossSectionModes` took the section's two sideways shifts for distortion modes without stiffness; it keeps them now, and refuses a section that would lose one. Such sections change; others do not, and no default uses the option (#587).
- Round-off is no longer a warping field of a round tube's solid GBT modes (D6 SM-034). A round tube has no torsional warping, but some, depending on their radius, were given one made of round-off, so `align_mode_basis` refused neighbouring tubes. A warping field now counts by its shear energy against its force's compliance, as in the thin-walled engine. Such tubes have 2 to 4 fields fewer in `SectionAnalysis.gbt_stiffness` and in the `"solid_gbt"` mode basis, and their beams' flexibility moves by at most 1e-7. Boxes and the examples do not change (#529) (#540).
- `SectionMesh.from_thin_walled` stands webs on the faces of the walls they meet however finely the walls are drawn (D6 SM-033, #528). Where a wall was drawn in short pieces the web's foot was tied into the other wall and counted twice, without a warning: a box with 70 mm caps and 8 pieces per wall was 3 % too heavy and 17 % too soft in flapwise shear. This is the mesh's default, so results on such sections change; on sections whose joints all had room they do not. Where overlapping walls are still tied a `UserWarning` names the points. Example 46's stored 2D reference moves by 0.3 to 0.4 % in mass, extension and bending, 1.1 % in torsion and 2.9 % in flapwise shear (#586).
- `SectionAnalysis.from_thin_walled` takes `gbt_neighbours` with `gbt=True` and no distortional modes (D6 GB-023). A tapered open section needs them: without, a clamped channel deflects up to 1.5 and twists up to 1.9 times too much. `with_taper` and `align_gbt_pair` now warn where such a section goes without. No result changes, closes #594 (#600).
- `SectionAnalysis.from_thin_walled` warns where a GBT section has too few shear-lag modes and is therefore too stiff in torsion near a clamp (D6 GB-029, open). **Open sections whose caps have angled plies only are up to 47 % too stiff on a 1.5 m beam with the default, no shear-lag modes**; with all of them GBT is within 1 % of laminated folded plates (`benchmarks/gbt_angled_caps`). The fault is in 0.18.0 to 0.25.0. No result changes (#612) (#614).
- D6 bug log: GB-020, the warping shear stiffness depends on the section's axes with `junctions="faces"` and a web on a face, up to many times too large (#584); GB-021, a clamped L with angled plies twists up to 1.8 times as much as a free one in the thin-walled GBT section, by default, since 0.23.0 (#585). Both are open (#588).
- `solid.WallMesh` warns where a sandwich web has its face laminate on one side of the core, or mostly on one side, or a wall is joined at one of its faces, and says how much shear stiffness each such wall loses (D6 SM-040, R2 section 6). The section is then up to a third too soft in shear, or too stiff between skins of ±45° plies only. The fault is in 0.22.0 to 0.25.0 and stays open; 2D meshes and thin walls do not have it. No result changes, refs #570 (#580).
- The ANBA4 and OpenSG writers dropped the tilt of a ply out of the wall plane without a warning, so the outside program solved another section (D6 SM-041). Both now refuse a tilted mesh by name, as the BECAS and VABS writers do, and `write_anba4` refuses a general anisotropic material. No stored result is affected (#574) (#575).
- `SolidSectionAnalysis(taper_rates=)` warns where the section changes its shape too fast along the beam for the tapered solve (D6 SM-042, R9 section 3.9). On a steep thin tube with unequal walls the solved section was several times too soft without a word: 1.4 to 2 times a shell model's edgewise deflection. The warning compares the taper with the section's slowest end effect and says what to use instead. The manual also gives the error of `section_taper` against shells of 20 steep tubes that keep their shape: up to 7 % where it changes the deflection by less than a tenth, up to 28 % where it changes it by more. No result changes (#582) (#583).
- Taking plies off shear-deformable walls gave wrong numbers without a warning: `drop_mesh` and `delamination_release(width=)` on a `WallMesh` now raise `NotImplementedError` and point to the 2D mesh, as do `corner_field`, `corner_sectors`, `interface_length` and `SectionJump`, which stopped with a bare `KeyError` or a wrong reason (D6 SM-037). 2D meshes are not affected (#562) (#572).
- The solid-GBT mode bases of neighbouring sections can be given the same number of fields (D6 SM-028, R5 section 3.6). One warping field of a section can vanish at a station of a beam, a box of unbalanced plies with equally thick walls for example; the basis then had two fields fewer than its neighbours' and `align_mode_basis` refused the pair. `solid_mode_basis(n_warping=)` and `SectionAnalysis.from_solid(mode_basis_warping=)` keep the given number of warping fields, and the refusal says which number to give. A rebuilt basis (`description="rebuilt"`) at such a station is no longer refused. Defaults and results do not change (#431) (#530).
- D6 bug log: GB-013, thin-walled GBT modes miss the slowest end effect of a section with several cells (up to 247 % off on a carbon two-cell box), without a warning. SM-010 has its row in the index, and GB-012 names its pull request. Docs only; GB-013 is open (#470) (#524).
- A mode basis no longer puts an elastic foundation of round-off under a long beam (D6 SM-032, R5 section 3.7). The rows and columns of the translations `u`, `v`, `w` (the amplitudes, not their derivatives) in `ModeBasis.stiffness` are zero on a straight section, but held round-off, about 3e-13 of the largest entry, of either sign: the tip deflection of a cantilever of a 0.3 m by 0.12 m box was 6e-6 off at 10 m and 7 % at 100 m, by amounts that differ between computers. They are now exactly zero on straight sections, tapered or not, and on curved and twisted ones follow exactly from the entries of `u'`, `v'`, `w'`. The same holds for the loss stiffness, the rates along a tapered beam, the thermal load vectors, the geometric stiffness, the Brazier terms and the layup derivatives. Results move by round-off except on such beams: in example 53, whose results are stored again, the first flap frequency of a 12 m strip rises by 2.6e-5 (#520) (#521).

### Changed

- GBT sections of thin walls that change along the beam (`from_thin_walled(gbt_neighbours=, gbt_modes=)`) are built in less than half the time: what a wall's point needs is worked out once. The matrices are the same to the last bit (#617) (#618).
- The bug log gives the cause of GB-030, the wrong twist of a GBT section whose width changes along the beam: how the section contracts sideways under bending is left out (#653, #667).
- `SectionStrength.from_thin_walled` on the default thin walls works out each wall point's strains once instead of once for each ply sample, so building the strength check is several times faster. The results agree to round-off (#662, #663).
- CI: a full test run (`main`, nightly, `full-ci`) splits each Python version's tests over three jobs, balanced by the times in `tests/shard_weights.json`. As one job the Python 3.12 run reached its 90-minute limit. Every test still runs once per version. Coverage on Python 3.12 is measured the faster way, and a push to `main` no longer cancels a waiting nightly run (#563) (#564).
- ASM's own section mesher warns where it leaves the two skins apart although they touch, ahead of a sharp or pinched trailing edge or a low blunt one (D6 SM-038, #565). `solid.from_geometry.section_mesh_from_cut`, `SolidSection.from_cut` and `solid.compare.compare_cut` without `mesh=` are too soft there in torsion and flapwise shear: GJ 4 % low and the shear centre 32 mm out on a 1 m chord with 9 mm skins. The warning names the geometry kernel's section mesh, which joins the skins. No result moves (#566).
- Results computed for a published reference blade leave the repository. Worked example 07 checks the windIO to BeamDyn conversion on a made-up blade whose files are written without the package; `--iea15` compares the IEA 15 MW files locally and stores nothing. The bug log's entries SM-004 to SM-008 and SM-013 to SM-017, V5 and the README keep their findings without that blade's numbers (#525) (#527).
- The bug log's entries TW-005 and TW-006 and worked example 03's README no longer give results for a published blade. Docs only (#535) (#536).
- The numbers beside a published blade's name say where they come from, in `blade-numbers:` comments (#553).
- Worked examples 02, 05, 06 and 14 and one test name each wall's label when they give laminates to shell-fem's `BladeBuilder.build`. The look-up by wall kind goes in shell-fem 0.4.0. No result changes (#462) (#558).

### Added

- V8 checks PreComp at a flatback trailing edge against a solid section that counts each piece of material once (`benchmarks/precomp_flatback`, made-up section). Where both face stacks fit in the face height PreComp's edge stiffness is 1.7 % high there; where they do not it is 7 to 28 % high and no reference. The `external.precomp` docstrings now say that WISDEM's `EI_flap` and `EI_edge` are about the surfaces' centroid without the webs, not the tension centre (D6 DC-003). No result changes (#436) (#544).

## [0.25.0] - 2026-12-28

**Results that change.**

- Beams whose GBT (distortional) sections change along them: neighbouring sections' modes are now joined exactly (#490). A tube 0.1 % out of round whose axis jumps along the beam was 1.5 % off and is within 0.2 %. A section's own prismatic matrices do not change. `gbt_moments` has 120 columns, and `Rw` and `Rm` of `align_gbt_pair` are no longer rotations.
- Sections cut from a blade with geometry kernel 0.9.19, which this release is tested with: its leading-edge fix moves the 6 x 6 by up to 4e-6 and the GBT stiffness by up to 2e-4 on the catalogue layouts, and local stresses near the nose by more (#514).

No default changes. The section contract is 3.25 (3.24 for the GBT fields at an element's ends, 3.25 for `fixed_surface`). With geometry kernel 0.9.18 and 0.9.19, `section_solid_mesh` can give wrong region areas on blunt trailing edges without an error (its BG-246): see U7.

### Added

- Ply-thickness derivatives can keep a face of the laminate in place (#450; contract 3.25, `SECTION_API_VERSION = (3, 25)`). `LayupParameter(..., "thickness", fixed_surface="top")` gives the derivative of a skin or cap whose outer face stays on the outer mould line, as `from_layered_cut` builds it again with a thicker ply; `"bottom"` keeps the other face, and the default `"mid-plane"` holds the laminate's `offset` as before, so existing results do not change. On a section with 8 mm caps, holding the offset put a cap ply's flapwise bending derivative 8 % and its torsion 29 % too high for that. `ThinWalledSection.fixed_surfaces` and `GeometrySection.fixed_surfaces` say which surface each laminate keeps, and `SectionMesh.from_thin_walled(fixed_surfaces=)` moves a 2D mesh's nodes to match. Stiffness, mass, thermal loads, ply stresses and strength, Benscoter and second-order terms, GBT, curved sections, walls that end at faces and shear-deformable walls (`WallMesh`) all follow (R8 sections 2 and 3.21) (#461).
- Layup derivatives on shear-deformable walls (phase 3 of the parity plan; no contract change). Every layup derivative of the solid engine (stiffness, mass, damping, ply stresses and exposures, thermal loads, loads along the beam, decaying modes, mode bases and end zones) takes a `WallMesh`, straight, curved, twisted or tapered, by five-point differences of the walls drawn anew with the ply changed (`WallMesh.with_ply_change`). On a coupled box they are within 2 % of the 2D mesh's for a ply angle and 0.6 % for a thickness in the 6 x 6 (R8 section 3.21, #512).
- Spin and prestress on shear-deformable walls (phase 3 of the parity plan; no contract change). `SectionSpectrum(omega=, spin=, prestress=)`, its cut-on frequencies and the geometric stiffness, geometric tensor and Brazier terms of `solid_mode_basis` take a `WallMesh`. A spinning laminated box has the solid section's cut-on frequencies within 0.2 %. A prestress also works through the corners' laws, a curved wall's thickening and the walls' normals (R2 section 3.21, #509).
- Thermal and moisture loads, loads along the beam and decaying modes of tapered sections on shear-deformable walls (phase 3 of the parity plan; no contract change). `hygrothermal`, `SectionLoads` and `SectionSpectrum` take a `WallMesh` with `taper_rates`. On a coupled box whose points all move, the taper's part of the free curvatures of cooling is within 1.2e-6 per metre of the 2D mesh's (free shortening 170e-6), its part of the strains under pressure within 7 %, and the slowest decay rate and its change along the beam within 3 % and 5 %. New `SolidSectionAnalysis(wall_rates=)` with `mesh.wall_rates(taper_rates)`, on 2D meshes and walls: plies that turn with their walls, in the stiffness, the losses and the free strains (R2 section 3.20, #507).
- General materials on shear-deformable walls (phase 3 of the parity plan; no contract change). `solid.WallMesh` sections give the damping matrix, and take fibres that turn along the beam (`angle_rates`), fibres tilted out of the wall (`with_tilt`, `with_helical_fibres`), any 6 x 6 material and `taper_order=2`. On a coupled box they are within 1.5 % of the 2D mesh when straight and 4 % at a twist of 0.4 rad/m. With no such material, results do not change (R2 section 3.19, #492).

### Changed

- Geometry kernel pin moved to v0.9.19 and shell-fem pin to v0.3.0. The kernel's leading-edge fix (its BG-184) splits the two sides of an aerofoil where the nose is furthest forward, so results on sections cut from a blade move slightly: the 6 x 6 by up to 4e-6 and the GBT stiffness by up to 2e-4 on the catalogue layouts. Local stresses near the nose move more: one point of example 14, where the stress is close to zero, by 0.8 % (1.056 to 1.064 MPa on a panel that peaks at 12.7 MPa). The stored results of examples 05, 06, 12, 13 and 14 are regenerated. shell-fem v0.3.0 changes no result (#513) (#514).
- Worked examples 18 (out-of-plane warping) and 19 (section distortion) have their results stored again. They were older than three intended changes: geometry kernel 0.9.12 (#256), whose skins no longer take the spar caps' points, so the blade cut has 352 walls instead of 508 (example 18) and 158 instead of 314 (example 19) on the same contour; the thin-walled section that deforms in its own plane (#382), which moves the warping stiffness of the blade by 1.9e-4 and the Benscoter decay lengths by up to 1.4e-4; and geometry kernel 0.9.19 (#514). The eigenvalues move by less than 1e-5 and the results on the two pages stay as printed. The page of example 19 no longer warns that finer cuts give wrong modes: that was fixed by the same kernel release and by #438 (#510) (#515).

### Deprecated

- ASM's own section mesher stays past 0.25.0 (#516). `solid.from_geometry.section_mesh_from_cut`, `SolidSection.from_cut` and `solid.compare.compare_cut` without `mesh=` are still deprecated, and go once the geometry kernel's mesher handles the sections they do, not before 0.26.0. The warnings, U3 and U6 say so (#517).

### Fixed

- `WallMesh.from_thin_walled` warns of walls that are one quadratic element between two corners (`order=2` with one element per wall), and names them (D6 SM-031, #503). Such a wall locks when the section changes shape: on a 1.2 m by 0.6 m box with 8 mm walls `SectionSpectrum` then gives a slowest decay length of 0.93 m where 4.66 m is right. Order 3 or more, the default's 4 included, or two elements per wall do not lock. No result changes (#504).
- GBT modes of neighbouring sections are joined exactly (R5 section 3.17, D6 GB-012, contract 3.24, #471). `align_gbt_pair` turned a section's modes by an orthogonal matrix, but each mode is scaled to a unit largest displacement, so modes with nearly one eigenvalue come out in other sizes on the next section. The turn now re-scales too, inside sections that change shape along their element (`gbt_neighbours`) as well as between elements, and two such elements are joined at the station they share (`SectionAnalysis.gbt_ends`). A tube 0.1 % out of round whose axis jumps along the beam is within 0.2 % of the one with a fixed axis (1.5 % off before, on prismatic elements). `Rw` and `Rm` of `align_gbt_pair` are no longer rotations, and `gbt_moments` has 120 columns. A section's own prismatic matrices do not change; results of beams whose GBT sections change along them do (#490).

## [0.24.0] - 2026-12-28

**Results that change.**

- Thin-walled sections with a wall shorter than about 1e-3 of the section, with `wall_bending="deformable"` (the default since 0.22.0) or with `initial_curvature`: they were wrong through round-off and are now right (#499). Round cuts of the geometry kernel had an `EA` about 200 times too low. Beside thin trailing edges, with walls of about 1e-6 of the chord, the stiffness barely moves, but strains and stresses do (up to 54 % in one web). Run such sections again if their results come from 0.22.0 or 0.23.0. Other sections keep their results to round-off.
- The through-thickness stresses `sigma_nn` and `tau_sn` inside a wall far shorter than it is thick, and the layup derivatives of `sigma_nn`, with every `wall_bending` (#500). They were round-off: inside a wall a few nanometres long a strength check could report a false failure, and on a 1 m chord with a 4 mm skin the derivatives were far too large already in a wall of 1e-4 m.
- The Benscoter stiffness of thin-walled sections, with its wall strains, geometric terms and layup derivatives (#467): much where thick caps sit off their lines, about 4e-5 on centred thin walls. The 6 x 6 does not change.

No default changes, and laminate-constitutive-model 0.14.0 is now the lowest version accepted.

### Added

- Fibre angles on wall segments (#423): `segment_laminates` and `ThinWalledSection.from_layered_cut` pass the angles the geometry kernel reports for layers with a fibre rule (`CutLayerAssignment.layer_angles`, kernel decision 0051) on as `laminate_for(keys, thicknesses, z, angles=)`, in radians from the beam axis projected onto the wall, NaN for a layer without a rule. Segments without a rule are asked for as before. (#424)
- 20 more public names (guidelines decision G-0031). `solid` lists `ModeBasis`, `solid_mode_basis`, `SolidCrossSectionModes`, `hygrothermal_derivative`, `point_stress_derivative`, `section_load_derivative`, `HygrothermalEndZone`, `hygrothermal_gradient`, `TiltParameter`, `structured_mesh`, `rectangle_patch`, `arc_patch`, `graded`, `kernel_layer_split` and `kernel_stack_split`; `thin_walled` lists `TaperedCrossSectionModes`, `SectionDerivative`, `hygrothermal_derivative`, `taper_derivative` and `wall_point_stress_derivative`. Importing them from their modules with `from ... import` still works; `import ... .hygrothermal_derivative as m` now gives the function, not its module (#482) (#484).
- Solid sections whose plies end inside a wall (#238): `SectionMesh.from_kernel` and `SolidSection.from_kernel_mesh` take `laminate_for(keys, thicknesses, z)`, the callable of `ThinWalledSection.from_layered_cut`, for a geometry kernel mesh built with `extents`, and `solid.from_kernel.kernel_stack_split` gives that mesh the plies of every stack. Each element has the ply its depth is in, and a ply that runs through several stacks is one design variable. Walls with no ending layer give the per-wall section to 1e-9; on a blade section with drops in skins, caps and webs each skin and cap ply's area is that of its segments to 0.1 % (1 % where a cap's layer ends on its slanted end faces), and a layer's thickness derivatives match rebuilt sections to 2 %. Needs a kernel with `section_solid_mesh(extents=)`; `laminates` works as before and is now optional, since `laminate_for` can take its place (#444).
- The documentation site covers the finished solid engine (#429). U8 is a new page of recipes for solid sections on curved, twisted and tapered beams, thermal and distributed loads, superposed strength checks, end effects, mode bases, frequency limits, free edges, ply drops and their layup derivatives. R3 section 3.5 derives how a section reads the geometry kernel's mesh (ply angles and thickness velocities, and why the kernel's thickness derivatives differ from `from_cut`'s), and R9 section 3.8 the Resal coupling of a meshed section with its layup derivative. U7 and the limits of R5, R7, R12, R14, R15 and R16 no longer list finished work as missing, and U3 binds laminates by label or callable, not by wall kind (#432).
- Walls whose laminate thickens along them, on shear-deformable walls (phase 3 of the parity plan; no contract change). `WallMesh.from_thin_walled(ramps={wall: laminate at its end})` runs each ply's faces straight from the wall's own laminate to the ramp's. A strip that grows from 4 to 12 mm matches the 2D mesh within 0.15 % in every flexibility, and a box whose caps do within 2 % in `EA` and `EI` and 4 % in `GA` and `GJ` (R2 section 3.18, #489).
- Curved elements for shear-deformable walls (phase 3 of the parity plan, T3.1; no contract change). `WallMesh.from_thin_walled(curves=)` draws a wall as a curve through points given between its section points, so that a tube takes a few elements: with eight walls the exact ring's `EA` and `EI` are met to 2e-5 and 5e-5, and laminated tubes agree with a 2D mesh of 128 sides to 0.4 %. One curved wall per corner gives a rounded box's twist under pressure within 1.5 %, 3 % with [30/−10] (R2 section 3.14, #487).
- Joints of three walls that change their angles (phase 3 of the parity plan; no contract change). `WallMesh.from_thin_walled(corners="straining")` now gives a web's joint a law too, from the joint solved once as a small 2D section, so a web that bends twists the section and a cooled joint springs in. On a 0.4 m x 0.2 m box with a web and ±45° walls the vertical shear stiffness goes from 15 % below the 2D mesh's with rigid joints to within 1.5 %, and the twist under pressure in one cell is within 4 % in four layups (half of it was missing), 15 % with 50 mm caps. Joints of four or more walls stay rigid (#476).
- Shear-deformable walls that end at each other's faces (phase 3 of the parity plan; no contract change). `WallMesh.from_thin_walled(junctions="faces")` ends a web at the face of the cap it stands on, and two walls at a corner where their mid-planes meet, on straight, curved and twisted sections. The web hangs from the cap's own normal, so its foot slips by the cap's transverse shear, less for a wide foot. With carbon caps of 20 to 120 mm, sandwich panels and webs leaning up to 37° the shear and torsional stiffness are within 2 % of the 2D solid section's (up to 56 % too soft with walls run to the section points) and the mass is exact. Tapered sections refuse it by name (#474).
- Tapered sections on shear-deformable walls (phase 3 of the parity plan, T1.3 part 2; no contract change). `SolidSectionAnalysis(WallMesh, taper_rates=)` gives the 6 x 6, centres and stresses to first order in the taper, with `stiffness_rates` for plies that turn with their walls; `WallMesh.taper_rates` makes the rates from those of the section points and laminates. Walls that turn along the beam and corners that change their angle are included (R2 section 3.15): on gentle tapers the taper's effect is within 2 to 6 % of the 2D mesh's. Thermal loads, loads along the beam and spectra on tapered walls are refused by name (#469).
- The public names are checked against `main` on every pull request by the suite's shared check (guidelines decision G-0031): 174 names of the package root, `axes`, `section_analysis`, `ply_failure`, `gbt_alignment`, `solid`, `thin_walled` and `external`, recorded in `tests/golden/public-api.json`. The names 1d-fem takes from deeper modules are now offered by the packages: `thin_walled` lists `card_from_constants`, `make_ply`, `CrossSectionModes`, `SaintVenantRecovery`, `WallPointStress`, `wall_point_stress`, `SectionTaper`, `section_taper_from_geometry`, `LinearSectionField`, `thin_walled_from_cut`, `matched_sections`, `LayupParameter`, `section_derivative`, `gbt_section_derivative` and `section_analysis_derivative`; `solid` lists `write_section_mesh_2d`; `ply_failure` lists `ply_stress_from_wall`; `section_analysis` has an `__all__`. No module path changes. `scripts/snapshots.py` is gone (#466).
- Corners of shear-deformable walls that change their angle (phase 3 of the parity plan; no contract change). `WallMesh.from_thin_walled(corners="straining")` lets the angle between two walls follow the strains of their plies, along the wall and through it, under loads and under temperature or moisture (spring-in). Where walls turn gradually the plies' thickening stretches them round the contour (R2 section 3.14), and a sharp corner takes its law from a small 2D solve of that corner (R2 section 3.13). A pressurised box with off-axis plies, whose twist rigid corners all but lose, is within 3 % of the 2D mesh with sharp corners, 6 % where a 4 mm wall meets a 10 mm one, and 1.5 % with curved ones (4 % with [30/−10]), and a cooled pretwisted box within 3 %. The default stays `"rigid"`. New example 64, corner boxes (#452).
- `ThinWalledSectionAnalysis.benscoter_wall_strains_at(wall_id, s)`: the wall strains per unit Benscoter strain, beside `third_order_wall_strains_at`, for a beam code's stress recovery. No result changes; `tests/golden/api.json` gains the name (#459) (#460).

### Changed

- Worked example 07 (BeamDyn and windIO export) has its results stored again, with OpenFAST 5.0's BeamDyn. They were older than the thin-walled section that deforms in its own plane (#382), which lowers the tapered blade's flapwise stiffness by 1.8 % at the root and 0.25 % at the tip (#483) (#485).
- laminate-constitutive-model 0.14.0 is now the lowest version ASM accepts, and every name of it that ASM uses comes from its top-level package (guidelines decision G-0031). The stored results of examples 05 and 14 are regenerated with shell-fem at 5cc060e, whose curved shells no longer bend or shear under a uniform stretch: shell stresses in 14 move by up to 1.5 %. No result of ASM itself changes (#477) (#481).
- Worked example 59 (layup derivatives of a blade cut) solves the geometry kernel's section mesh, not the one of the deprecated `section_mesh_from_cut`. Its checks and limits are the same (#480).
- Geometry kernel pin moved to v0.9.18, whose section meshes take layers that end inside a wall. The tests on kernel meshes now use the kernel's default bonded trailing edge instead of asking for the pinched one (#443) (#479).

### Deprecated

- ASM's own section mesher stays past 0.24.0 (#496). `solid.from_geometry.section_mesh_from_cut`, `SolidSection.from_cut` and `solid.compare.compare_cut` without `mesh=` are still deprecated, and go once the geometry kernel's mesher handles the sections they do, not before 0.25.0. The warnings, U3 and U6 say so (#497).

### Fixed

- The through-thickness stresses inside a very short thin-walled wall, and their layup derivatives, are no longer round-off (R7 3.5, D6 TW-008, #500). On an aerofoil section of 1 m chord with a 4 mm skin the thickness derivative of `sigma_33` was wrong in walls of 1e-4 m and shorter, larger than the in-plane one from 1e-6 m, and `sigma_33` itself was wrong from 1e-6 m. In-plane stresses and their derivatives do not change (#501).
- Thin-walled sections with a wall far shorter than the rest have the right stiffness and strains (R2 3.10, D6 TW-007, #498). With `wall_bending="deformable"`, the default since 0.22.0, and with `initial_curvature`, one such wall lost the other walls' stiffness to round-off, without a warning. A 1 m round cut with two walls of 5e-9 m had 0.5 % of its `EA`; a wall of 1e-6 of the chord at a trailing edge left the stiffness right and a web's strains 54 % off. Sections without walls under 1e-3 of their size keep their results to round-off (#499).
- `SectionMesh.from_kernel` and `SolidSection.from_kernel_mesh` warn when a layer's fibres follow a rule in the geometry (`LayerExtent.fibre`), and name the layers (D6 SM-030, #494). The solid engine does not read those angles: the plies keep the angles of their laminates. No result changes (#495).
- The thin-walled Benscoter stiffness bends the walls where the warping amplitude changes along the beam (R4.1, D6 GB-011, #464), so `benscoter_stiffness[7, 7]` is `warping_constant`, and `warping_inertia` takes the warping through the walls' thickness. It matters where laminates sit off their lines: on a box with caps inside their lines and `junctions="faces"`, `K[7, 7]` goes from 0.88 to 1.005 of the solid section's with 20 mm caps and from 0.60 to 0.994 with 70 mm. On centred thin walls it moves by the thickness squared (4e-5 on an I-beam with 2 mm walls). `benscoter_wall_strains_at`, `benscoter_geometric_terms` and the layup derivatives change with it; the 6 × 6, the Vlasov stiffness, GBT and the solid section do not. The 0.23.0 entry on GBT walls (#453) says that the Benscoter stiffness already bent its walls; it did not (#467).

## [0.23.0] - 2026-12-26

### Added

- Comparison with shell-fem's reference cases R1 to R7 (`benchmarks/shell_reference_cases`, V14): boxes under pressure, gravity and rotation, pretwisted, curved, tapered and sandwich tubes, heated and moist tubes, stresses at a clamp and a ply drop, a tape at a rule's angle and a general anisotropic material. A cantilever on the spectral mode basis is within 1.3 % of the shell on every tip motion of the tubes; a beam on the 6 x 6 alone is up to 29 % too soft on pretwisted and curved tubes, because the clamp stops the section changing shape. On a tapered layered section the direction of 0 degrees (along the walls' generators or the projected span axis) is worth 2.4 %. (#420) (#449).
- A laminate rule for the geometry kernel's medial trailing edge (its default from 0.9.15), refs #360: `ThinWalledSection.from_geometry`, `from_layered_cut` and `thin_walled_from_cut` add the cut's trailing-edge bond as walls named `trailing_edge_bond`, whose laminate is both skin stacks pressed into the bond's thickness `h` (every ply kept, scaled by `h / (T_s + T_p)`, the other skin's plies reversed with their angles negated), and press each trailing-edge skin segment whose available depth is less than its stack into that depth, outer face kept on the mould line (`thin_walled.trailing_edge_bond`, R1 section 3.9). The trailing edge's material is then counted once: on a NACA 0024 with 9 mm skins the trailing-edge walls hold the kernel's region area to 0.01 %, and against the kernel's solid section EA and EI move by 0.1 % or less and GJ by 0.1 to 0.5 % further from it. `trailing_edge_bond="omit"` keeps the walls as before. A section jet (`from_section_jet`) carries no shell graph, so it keeps them too for now. A pinched trailing edge is unchanged, and so is every stored result, since the tests and examples pass `trailing_edge="pinch"`; `tests/golden/api.json` gains the new keyword (additions only). The rule was chosen for now in place of the maintainer and can change (#441).

### Deprecated

- ASM's own section mesher stays past 0.23.0 (#454). `solid.from_geometry.section_mesh_from_cut`, `SolidSection.from_cut` and `solid.compare.compare_cut` without `mesh=` are still deprecated, and go once the geometry kernel's mesher handles the sections they do, not before 0.24.0: it can still fold an element where a thick spar cap ends beside a web. The warnings, U3 and U6 say so. (#455)

### Fixed

- `section_mesh_from_cut` no longer leaves a column of elements a few micrometres wide where a cap edge ends beside a web: the edge ends at least 2 % of the cap's thickness beyond the web's foot. On a tapered, prebent and pretwisted blade cut those elements put 3e-5 of round-off into the 6 × 6; it is now below 2e-7. Meshes of cuts whose caps reach under a web move by up to that margin, and their results with it (bug log SM-020) (#348) (#440).
- `CrossSectionModes` gives the right distortional modes on a section with walls far shorter than their neighbours. A 0.01 mm segment used to give wrong, unordered eigenvalues without a warning, and a 0.001 mm one a `LinAlgError`; both now match the section without them to 1e-6. A wall element shorter than 1e-6 of the section raises a `ValueError` that names the wall (bug log GB-005) (#125) (#438).
- Mode bases of tapered sections along a span (D6 SM-024; contract 3.23, `SECTION_API_VERSION = (3, 23)`). `solid_mode_basis(description="rebuilt")` and `SectionAnalysis.from_solid(mode_basis_description="rebuilt")` give a tapered section's matrices for a beam that takes one basis per element: they count how the station's own fields change along the beam (`ModeBasis.fields_rate`, R5 section 3.16), so a rigid motion strains nothing. On a cantilever box whose depth falls by 4 %/m the tip flexibility is within 0.4 % of the whole tapered body, twist within 0.1 %; the basis as it was is 11 to 14 % off in flap, and a prismatic one 2 % in twist. The loss stiffness, thermal loads, geometric and Brazier terms and ply stresses follow. The default is unchanged. Layup derivatives of the new description are not built (#397) (#433).
- D6 bug log: SM-028, a solid-GBT mode basis can change its number of fields between neighbouring stations. Docs only; open (#431) (#433).
- GBT sections of thin walls bend their walls where the twist rate changes along the beam, as the Benscoter stiffness does (R5 section 3.15, D6 GB-010, #435). It matters where laminates sit off their lines: a clamped 12 m box with 70 mm caps twisted 4.4 % more than its 3D solid model and is now within 0.4 %. GBT stiffnesses change in the rows of `b'`; the tubes of `benchmarks/gbt_changing_tube` twist up to 0.7 % less (#453).
- `principal_axes_from_mass`, and with it `principal_axes` and `principal_angle` of `SectionAnalysis`, `ThinWalledSectionAnalysis` and `SolidSectionAnalysis`, returned the wrong angle: 90° off for a section aligned with its axes, and tilted the wrong way otherwise. The angle is now that of the axis with the larger moment, as documented and as `principal_axes_from_moments` and `reduced_section_from_integrals` already gave. The moments do not change. Example 12's two principal axes are redrawn. D6 SA-003 (#430) (#434).
- The free strains of a tapered 2D section that turns about the beam axis along the beam (`taper_rates`, `hygrothermal`, `hygrothermal_gradient` and their layup derivatives) held a false twist under heat, moisture or a residual strain, up to 100 times the right one. A growth of the thermal load along the beam and what balances it were solved at different orders, the rate of the beam strains' own weights was left out, and products of two first-order terms were kept without the rest of their order. Loads along a tapered beam (`SectionLoads`) had the last two faults: the twist of a thin fibre block under pressure was 11 to 32 % off, and is within 0.5 % of the block solved along the span. Both solutions are now strictly of first order in the taper, which on a thick block with a strong taper leaves more of the second order than before (stresses 0.4 % off in place of 0.14 %). `SectionLoad` has a new field `from_taper` (SM-029, #457).

## [0.22.0] - 2026-12-26

### Added

- Loads along the beam on shear-deformable walls (phase 3 of the parity plan, T2; no contract change). `SectionLoads` (pressure, weight, centrifugal and any body force), `HygrothermalEndZone` and the strength checks that superpose them (`SectionStrength.from_solid(loads=)`) take a `WallMesh`, straight, curved and twisted. A pressure acts on the walls' own faces (`SectionMesh.outline`, `WallMesh.outline`). A pressurised tube of 64 walls has the hoop stress `p R_i / t` (`R_i` its inner radius) to 0.22 %; weight, spin and pressure on an aluminium box, and weight and spin on a coupled one, agree with the 2D mesh. One limit is documented (R2 section 6): under pressure a box with off-axis plies loses most of its twist on these walls, because a corner that is a point does not pass a wall's twisting moment on; use the 2D mesh there (#415).
- 3D stresses from a mode-basis state: `SolidSectionAnalysis.point_stresses`, `stress_at`, `interface_stress` and `interface_stresses` take `mode_basis=` and `modes=` (the amplitudes `[q'; q]` of a beam on a `ModeBasis`, in any frame, turned or not) in place of section forces, so restrained warping, distortion and decaying end fields are in the stresses. With `hygrothermal=` only the free strain is taken off, since the amplitudes hold the expansion. No contract change. R7 section 5, `tests/test_mode_basis_stresses.py` (#407) (#408)
- GBT sections that change along the beam, with walls that end at each other's faces (#228): `TaperedCrossSectionModes` and `SectionAnalysis.from_thin_walled(gbt_neighbours=)` take sections built with `junctions="faces"`. The tilt is that of the walls' own ends, the relief warping reaches them over the rigid arms, and a buried end slips (R5 section 3.13). The five stations take the middle one's joints. A clamped tapered box with 70 mm caps deflects the same within 0.2 % in flap and edge whether the caps' lines are on their outer faces or through their middle. `junctions="points"` is unchanged (#416).
- GBT sections whose walls end at each other's faces (#228): `CrossSectionModes` keeps the `junctions` of its analysis instead of rebuilding it with `"points"`. The section under the modes (`hoop="restrained"`, now allowed with `junctions="faces"`) ends its walls at the faces with the same rigid arms and slips, which are warping unknowns there; the frame of the distortional modes has its elements on each wall's own material and hangs the ends from their joints (R5 section 3.13). On a box with 70 mm caps the slowest end effect is within 5 % of the 2D section's spectrum, against 15 % with the walls run to the section points. The tapered GBT modes and the layup derivatives of the GBT matrices refuse such a section for now. `junctions="points"` is unchanged (#412).
- Curved and twisted beams whose walls end at each other's faces (#228): `ThinWalledSectionAnalysis(junctions="faces", initial_curvature=)`. The ring model of `thin_walled.initial_curvature` ends each wall at the same face as the straight section, hangs it from the same joint and lets the same feet slip, so at zero rates it is the straight section to round-off (R12 section 8). On a box with 70 mm caps and leaning webs the first-order terms of the stiffness in twist and curvature are within 3 % of the 2D section's, against 4 %, 14 % and 39 % with the walls run to the section points. The mass is over each wall's own material. The layup derivatives of such a section refuse for now. `junctions="points"` is unchanged (#412).
- Strength and thermal-load layup derivatives of sections whose walls end at each other's faces (#228): `SectionStrength.influence_derivative`, `load_influence_derivative`, `stress_derivative` and `derivative`, `hygrothermal_derivative` and `section_derivative(hygrothermal=)` take a section built with `junctions="faces"`. Each is its derivative with the walls' ends held plus the difference of the section with its laws held and its ends moved (R8 section 3.20); a sampling point keeps its fraction of its wall's own span. They match rebuilt sections to `1e-5` (the interlaminar stresses to the round-off of the rebuilt ones). The Benscoter and second-order terms and the taper coupling still refuse such a section (#412).
- Decaying modes and mode bases on shear-deformable walls (phase 3 of the parity plan, T1.4; contract 3.22, `SECTION_API_VERSION = (3, 22)`). `SectionSpectrum` and `solid_mode_basis` (`"beam"`, `"spectral"`, with thermal load vectors) take a `WallMesh`, straight, curved and twisted: the six slowest decay rates of two boxes, a channel and a tube are within 3 % of the 2D meshes of the same walls, and waves along the beam within 4 %. `SectionAnalysis.from_thin_walled(mode_basis=, mode_basis_modes=)` gives a thin-walled section with a mode basis, solved as a whole on these walls; without it nothing changes. On a sandwich box the slowest mode decays 17 to 19 % faster than on the 2D mesh, whose corners give (R2 section 6). Loads along the beam, end zones, spectra at a frequency or under spin or prestress, and a basis' geometric stiffness stay refused on these walls (#410).
- Shear-deformable walls on curved and twisted beams, with thermal and moisture loads (phase 3 of the parity plan, T1.3 part 1; no contract change). `SolidSectionAnalysis(WallMesh, initial_curvature=)` gives the 6 x 6, mass, restrained warping, ply stresses and the section contract of a curved and twisted section on shear-deformable walls: what curvature and twist do to the stiffness is within 7 % of that change on the 2D mesh of the same walls (two boxes and a channel). `hygrothermal` gives the free strains and residual stresses: on straight sections they are the thin-walled engine's to 1e-4, and a twisted box that shrinks as one body keeps its twist exactly, because the walls' free thickening now enters as a known displacement (`WallMesh.free_stretch`, R2 (R2.21)). One limit is documented (R2 section 6): a solid corner springs in when the walls' thickness expands, which untwists a pretwisted closed section (about half the pretwist times the free thickness strain on a 2 to 1 box), and thin walls of either kind have no such corner. Tapered sections stay refused on these walls (#405).
- The same walls on neighbouring blade cuts: `thin_walled.matched_walls.matched_sections(cuts, n_around=)` reads each cut on the middle one's walls, pairing web feet, corners and cap edges, and optionally on fewer walls, as `SectionAnalysis.from_thin_walled(gbt_neighbours=)` needs. `CrossSectionModes` normalises its modes together, which makes a section 3 to 10 times faster with the same modes to round-off (#400) (#406).
- Shear-deformable thin walls, opt-in (phase 3 of the parity plan, T1.2; decision 0011; no contract change). `solid.WallMesh.from_thin_walled(geometry, laminates)` turns a thin-walled section's walls into a mesh for the solid engine's solver: Reissner–Mindlin walls with each ply integrated through its own thickness and the laminate's transverse shear stiffness from laminate-constitutive-model (R2 section 3.12). `SolidSectionAnalysis` then gives the 6 x 6, the centres, the mass, the restrained warping, 3D ply stresses and the section contract (`SectionAnalysis.from_solid`) on straight sections. All nine sections of `benchmarks/opensg_same_walls` are within 0.3 % of OpenSG's shell walls, the sandwich box included (Kirchhoff walls: 4.6 % in GJ). Open sections lose 2 to 4 % of their torsional stiffness at wall corners, as OpenSG's shell walls do (R2 section 6). Curved, twisted and tapered sections, thermal loads, the spectrum, mode bases, GBT, damping and layup derivatives raise `NotImplementedError` on these walls until they are checked (`SectionMesh.require`). `SectionMesh` gains `element_nodes`, `element_shape` and `element_quadrature`. The stored tables of `benchmarks/opensg_same_walls` are regenerated, which also brings their solid columns up to date with #387 (#393).
- Layup derivatives of sections whose walls end at each other's faces (#228): `section_derivative` takes a section built with `junctions="faces"` and returns the derivatives of its stiffness, flexibility and mass to a ply's thickness or angle. A ply there changes the wall laws and moves the faces the walls end at; the first part is exact as before, the second a central difference of the assembled matrices with the laws held (R8 section 3.20, `layup_sensitivity._moved_ends`). They match fully rebuilt sections to `1e-5` for cap and web plies, upright and leaning webs. The Benscoter and second-order terms, the taper coupling, the hygrothermal loads and the strength influence matrices still refuse such a section, each with the reason. `junctions="points"`, the default, is unchanged (#403).
- GBT stiffness of thin-walled sections that change shape along the beam: `SectionAnalysis.from_thin_walled(gbt_modes=, gbt_neighbours=, gbt_step=)` (contract 3.21, `thin_walled.gbt_taper.TaperedCrossSectionModes`, R5 section 3.12). It takes the analyses of the same walls at two stations on each side, and bending, shear and torsion then load the distortional modes, which a prismatic GBT section and `with_taper` both miss. The strain vector is unchanged, so beam elements that carry the modes take it as it is. On clamped tubes that turn from a circle into an ellipse (`benchmarks/gbt_changing_tube`), the tip deflections and twist are within 2.5 % of shell-fem's shells on the two gentler tubes, where rigid sections are up to 12 % short in deflection and 64 % in twist; on the steepest one they are within 7 %, against up to 30 %. An option: no stored result moves. The mass and the geometric and Brazier terms stay the prismatic station's (#396) (#398).
- Mode bases continued from station to station (P2c part 2 of the response-mode plan; contract 3.20, `SECTION_API_VERSION = (3, 20)`, renumbered to the next free minor on merge): `mode_basis_alignment.align_mode_basis(reference, section)` turns a section's mode basis (or a `SectionAnalysis` carrying one) so that its non-rigid fields continue a neighbouring station's, as `align_gbt_pair` does for GBT modes: orthogonal Procrustes on the fields' signatures, the first six fields kept, the worst match reported (`MIN_MATCH`). The signatures are the new `ModeBasis.moments` (n, 63), the moments of each field's displacement against the monomials up to degree 5 in the scaled section coordinates (`solid.mode_basis.mode_moments`), so the two stations need no common mesh. `ModeBasis.rotated(R)` turns every matrix of a basis with its fields. A scrambled basis comes back to 1e-6; on two boxes 3 % apart every aligned field continues the other's node by node (cosine above 0.99). R5 section 3.11, D10 v3.20 (#374) (#380).
- Thin-walled sections whose walls end at each other's faces: `ThinWalledSectionAnalysis(junctions="faces")` (`thin_walled.junctions`, R2 section 3.11). The mid-lines stay at the section points; each wall counts only its own material, and the part of a web inside the cap it stands on carries the web's shear flow with the cap's own transverse shear, from plate theory with nothing fitted. On boxes with 20 to 120 mm caps the flapwise shear stiffness, 5 to 36 % too low with walls that run to the section points, is within 3.4 % of the 2D solid section (1.2 % up to 70 mm), the torsional stiffness within 2.7 %, and the mass is the solid's. A web on a sandwich panel is within 0.6 %, where a rigid foot is 11 % off; a web leaning 37° is within 6 %. The default stays `"points"`, so no stored result moves. Not built yet with it: `initial_curvature`, layup derivatives, GBT; each refuses. `ThinWalledSectionAnalysis.wall_span` gives the part of a wall its elements, strains and stresses are on. `tests/golden/api.json` gains the new names (additions only) (#228) (#388).
- External-code campaign (#376). OpenSG now checks stresses under each section force, thermal loads and three failure criteria on ANBA4's ten meshes (`external.opensg.write_opensg_section(loads=, delta_temperature=, strengths=)`), and the thin-walled section against its shell walls (`write_opensg_walls`, `benchmarks/opensg_same_walls`). `external.solid_beam` writes a whole uniform, tapered or twisted beam in 20-node bricks as one deck for CalculiX and Abaqus and compares the strain energy of an interior slab for all 21 pairs of section forces (`benchmarks/solid_beam_3d`). `external.vabs` writes, runs and reads VABS, and agrees with a published VABS 4.1 run; the same-mesh cases wait for a licence. BECAS's driver also returns its mass matrix, which agrees to round-off on the 20 same-mesh cases with straight elements; on curved 8-node elements BECAS places points slightly off, and that accounts for its mass and stress differences there (`benchmarks/becas_same_mesh/becas_interpolation.py`). V11 to V13 are new, V13 being every check against every code. `benchmarks/two_cell_web_shear` explains why the thin-walled section puts 10 % more shear on the inner web of a two-cell box than the solid section: it gives textbook shear flow, and the difference is the assumption that the section is rigid in its own plane. It goes with Poisson's ratio zero, or when the thin walls may move in the section plane (#377) (#378).
- General prestress and Brazier terms of a mode basis (P2c part 1 of the response-mode plan; contract 3.19, `SECTION_API_VERSION = (3, 19)`, renumbered to the next free minor on merge): `solid_mode_basis(geometric_tensor=True, brazier=True)` and `SectionAnalysis.from_solid(mode_basis_geometric_tensor=, mode_basis_brazier=)` fill `ModeBasis.geometric_tensor` (2n, 2n, 2n), the geometric stiffness of every unit state of `[q'; q]` for a prebuckling state that holds warping, distortion or decaying fields (`prestress_stiffness(state=)`; a `ResourceWarning` above 100 MB), and `ModeBasis.brazier` `(T, Q)`, R11's Brazier terms on the basis' non-rigid fields (`brazier_energy`). New: `solid.section_dynamics.mode_stresses`, `geometric_tensor`, `brazier_terms`. Contracted with the amplitudes of the Saint-Venant states the tensor gives `geometric` to 1e-7 on straight, curved and twisted sections; a long tube meshed in 2D flattens as Brazier's tube, ovalisation within 1.1 % and stiffness drop within 1.2 % at zeta up to 1 %, on the solid-GBT and the spectral bases (example 43 part 6, now 82 checks). Tapered sections carry the station's values. R17 section 3.9, D10 v3.19, coverage-grid row. Layup derivatives of these two fields are not yet there (#372) (#373).
- The V manual lists the external section codes (OpenSG, VABS, BECAS, ANBA4, PreComp) with their licences, where their documentation is, how to cite them and the V page that checks against each; the BECAS manual and the OpenSG report join the bibliography (#262) (#263).
- Ply-thickness derivatives on kernel-meshed sections (#363). `SectionMesh.from_kernel` now fills `velocities` from the geometry kernel's own thickness velocities per sub-layer (`solid.from_kernel.kernel_thickness_velocities`, kernel 0.9.16), so `solid_section_derivative` takes a ply's thickness on a kernel mesh. The convention is the kernel's: a skin or a cap keeps its outer mould line and grows inward, a web grows about its mid-line. `section_mesh_from_cut` keeps the skin's mid-line, so its thickness derivatives are those of a different family of sections and differ. With kernel 0.9.15 a mesh whose walls have several plies carries no velocities, as before. (#367)
- Section dynamics, part 3 (B1 of the parity plan, gap G15; no contract change): `SectionSpectrum(analysis, omega=, spin=(Omega, axis), prestress=)` solves the spectrum of a section spinning about any axis in the turning frame, with its steady stresses (a `LoadResponse`'s stresses or any per-point array), the spin softening and, at `omega > 0`, the Coriolis term (R17 section 3.8). The pencil is complex and the `+-lambda` pairing is lost (the spectrum at `-Omega` is that at `Omega` with `lambda -> -lambda`); left vectors come from the transposed pencil, so a tapered station's `lam_rate` works with spin. `cut_on_frequencies` with spin or prestress solves the gyroscopic problem `(K + i omega G_c - omega^2 M) phi = 0`: each pair of equal cut-ons splits into a backward and a forward whirl, and a rigid translation normal to the axis whirls at `omega = Omega`. New: `solid.section_dynamics.prestress_operators`, `spin_operators`. A thin ring spinning about its own axis follows the inextensional ring's rotating-frame whirl to 2e-4 and Bryan's split to 1.3e-3 (example 55, Campbell diagram); a rectangle under tension carries `EI k^4 + N k^2 = m omega^2` to 1e-3. The coverage grid gains the spinning spectrum on every geometry. The shell-fem check of a spinning, prestressed box waits for shell-fem's prestressed modal solve (shell-fem #140) (#354) (#355).
- Turning points of a tapered section's spectrum (B2c part 2 of the parity plan, gap G12): where two branches of the decaying spectrum meet or nearly meet along the beam, a single mode's `lam_rate` and `transport` grow as the gap closes, so `SectionSpectrum` now finds the modes that turn into one another (one picks up more than `turning`, default 0.1, of another within its own decay length) and carries them together. `SectionSpectrum.coupled` lists the groups (`CoupledModes`: a basis of their span orthonormal in `int g . g dA`, its rate along the beam, the station's `lam_matrix`, the first-order `generator` with the shift and transport, and `generator_rate`), and `SpectralMode.coupled` points a member to its group. `CoupledModes.branches(x)` follows the roots through the turning point: on a carbon block whose two real roots merge into a complex pair near 199 mm depth they match the frozen stations within 0.03 /m from 195 to 205 mm, where each mode's `lam + x lam_rate` is ten times further off. `amplitudes` integrates the group along the beam: within 5e-3 of the tapered body solved along its span at the station, five times closer than the branches alone. One mode carried as a group has the single mode's first order. R13 section 6f, example 63; `tests/golden/api.json` gains the new names (additions only). No contract change (#369) (#370).
- D6 bug log: SM-017 now names #323, which reported the same central-space defect and was closed with it, so every bug issue is linked from the log. Docs only (#368).
- Sections whose material changes along the beam (B2c part 1 of the parity plan, gap G12): `SolidSectionAnalysis(mesh, angle_rates=, stiffness_rates=, loss_stiffness_rates=)` takes the rate along the beam of each element's ply angle and tilt (deg/m, steered fibres or a gradual layup change) and of its stiffness and loss stiffness (a graded material). The first-order tapered operator carries each point's stiffness rate `dC/dx` beside the node velocities (R18.10), with or without `taper_rates`, so every tapered output follows: stiffness and stresses, the spectrum's first-order terms, mode bases' and GBT matrices' rates, lateral and thermal loads (a turning ply's free strain turns too), damping. A carbon block whose plies turn at 10 deg/m matches the 3D body solved along the span to 1.6e-3 of the peak stress where the prismatic station is 1.2e-2 off; a sandwich face that stiffens along the span matches plane-stress elasticity to 8e-7. A tapered station's prismatic twin now keeps a moved station's graded stiffness (`SectionSpectrum`, cut-on frequencies). Layup derivatives of such sections are refused for now; each point keeps its stiffness rates as their own field for them. R18 section 3.8, example 62, coverage-grid rows; `tests/golden/api.json` gains the new names (additions only). No contract change (#365) (#366).
- Solid sections on the geometry kernel's own mesh (#363). The kernel now meshes a section's material itself (`implicit_geometry_kernel.mesh.section_solid_mesh`, kernel 0.9.15), and `SectionMesh.from_kernel(mesh, laminates)` and `SolidSection.from_kernel_mesh` bind that mesh to laminates: each element takes the material and angle of the ply its sub-layer is, and the wall angle from the kernel's wall direction. `solid.from_kernel.kernel_layer_split(cut, laminates)` gives the kernel's `split` argument so each ply is a sub-layer, and checks each laminate's thickness against its wall. Cores take a `fill=` material. The kernel is read by duck typing. On three layouts of a NACA 0024 section the mesh's area is the kernel's regions' to 1e-5; `section_mesh_from_cut`, which builds its own geometry, is 0.1 to 0.2 % off in area and within 1.4 % in stiffness. The mesh carries wall stations (the columns of elements across each wall, read from the kernel's node names), so the 2D GBT modes release their hoop force on it. `section_mesh_from_cut` stays: it is still the one with ply-thickness velocities. `tests/golden/api.json` gains the new names (additions only). No contract change (#364).
- Ply ends, delamination energy and web ends at jumps (B2b part 2 of the parity plan, P7 with gap G12): `solid.jump.delamination_release` gives the steady energy release rate of a delamination that frees a dropped ply, `G b = 1/2 F^T (S_detached - S_intact) F` with the front `b` from `interface_length`; a 3D body of a strip whose outer 0 plies drop and delaminate reaches it within 2.5e-5 at 32 mm (0.91 of it at 0.5 mm). `ply_end_field` gives the ply end's corner in the plane through the span and the wall normal (B2a's eigenproblem, with the pocket's or a free wedge beyond the drop) and fits its intensities to the jump's field: one isotropic material gives Williams' 270-degree roots to 2e-5; a 0 ply dropped over a -45 ply has exponent 0.518 and its intensity converges to 0.9 % on graded meshes while the peak stress keeps growing. A box whose web stops has stresses next to the web end 100 times the closed box's in torsion. `SectionJump` stays the exact dense solver; a local 3D body closed by the slowest modes was slower at every size tried, so blade-size jumps are a documented limit (mesh a strip of the wall). R18 sections 3.6 and 3.7, example 58; `tests/golden/api.json` gains the new names (additions only). No contract change (#350) (#351).
- Layup derivatives of the thin-walled engine (B3.5 of the parity plan, R8 sections 3.17 to 3.19). `section_derivative` takes a section solved with `initial_curvature`: the ring model's tangent solve (the Sylvester system's own, with the warping and ring constraints moving with the wall thickness) gives the 6 x 6, flexibility and mass on curved and twisted sections. `thin_walled.hygrothermal_derivative.hygrothermal_derivative` gives the free beam's strains and forces (LCM's `free_resultant_derivatives` through the condensed wall law), `section_derivative(hygrothermal=)` fills `SectionDerivative.hygrothermal` for the contract, and `SectionStrength.load_influence_derivative` takes a thin-walled check's thermal loads (`wall_point_stress_derivative(state_field=)`). `gbt_section_derivative` takes Mindlin walls: their interpolation moves with `phi = 6 D / S`, with `S'` from LCM's new `transverse_shear_derivatives`. A taper coupling given only as numbers now raises `ValueError` (it has no layup derivative) in place of `NotImplementedError`. The straight thin section's derivative now moves its warping constraint with a thickness too, so the warping and beam-strain fields it hands out are in the rebuilt section's gauge (the 6 x 6, mass and stresses are unchanged). Example 59 measures its stations' round-off over three node nudges, not one. Needs laminate-constitutive-model 0.12.0 (#352, #353).
- Section dynamics, part 2 (B1 of the parity plan, gap G15; contract 3.18, `SECTION_API_VERSION = (3, 18)`, renumbered to the next free minor on merge): `SectionSpectrum(analysis, omega=)` solves the section's spectrum at an angular frequency (R13's pencil with the inertia `-omega^2 M_rho`), on straight, curved, twisted and tapered sections. The central solutions become the beam's waves, listed first and flagged `SpectralMode.propagating`, then the decaying modes; each eigenpair is refined by Newton's method, since the near-defective cluster near zero costs the Arnoldi run digits. `SectionSpectrum.cut_on_frequencies(count)` gives the cut-ons (`lambda = 0`), and `ModeBasis.cut_on`, `frequency_limit` and `basis_cut_on()` the first cut-on a basis misses (its own cut-ons bound the section's in order; `CUT_ON_TOL` = 2 %), carried by the section contract. A rectangle's antiplane cut-ons match `c_s pi sqrt((m/a)^2 + (n/b)^2)` to 1e-4, a thick tube's the Bessel roots to 1.5e-5, a thin ring's ring theory to 0.2 %; bending waves match Timoshenko's dispersion to 0.03 % at 2 % of the first cut-on. R17 sections 3.6 and 3.7, worked example 54 and coverage-grid rows; `tests/golden/api.json` gains the new names (additions only) (#337) (#338).
- Layup derivatives in the section contract (B3.4 of the parity plan; contract 3.17, `SECTION_API_VERSION = (3, 17)`, renumbered to the next free minor on merge): `solid_section_derivative(mode_basis=, mode_basis_modes=, hygrothermal=, mode_basis_geometric=, prestress_loads=)` takes `SectionAnalysis.from_solid`'s arguments, and `SectionDerivative` and `SectionAnalysisDerivative` gain optional `mode_basis` (a `ModeBasisDerivative`, now with `frame` and `mapped`) and `hygrothermal` (per named load, the derivatives of the free beam strains and forces), in frame B. `section_analysis_derivative` passes them on, refusing a basis or loads that differ from the section's, so a beam code gets every derivative of a curved, twisted or tapered station (no split taper needed) from one call. A new coverage-grid row checks every field in B against five-point differences of rebuilt stations on all eight geometries. Worked example 59 checks it on a tapered blade cut from the geometry kernel, prebent and pretwisted, against rebuilt stations: the mode basis to 4e-5, the 6 × 6 and the thermal free beam within 1e-4 of the stations' own round-off. It found SM-020 (#348, open): a cut prebent, pretwisted and tapered at once carries round-off of 3e-5 in its 6 × 6. R8 section 3.16 (#347) (#349).
- Layup derivatives of the solid-GBT mode basis, a prestress load's geometric stiffness and a tapered spectrum's first-order terms (B3.3 of the parity plan, second part). `mode_basis_derivative(analysis, param, "solid_gbt", n_modes)` differentiates each of the basis' five groups through its span (the distortional eigenvectors on the complement of the rigid in-plane motions by a bordered solve, the tangents of the axial warping, its corrections and the Poisson companions) and orthonormalises each in the parallel transport of its span (R8.20a). `mode_basis_derivative(prestress_loads=)` gives `ModeBasisDerivative.load_geometric`, the derivative of `ModeBasis.load_geometric` through the load response's derivative. On a tapered section `spectrum_derivative` gives `SpectrumDerivative.lam_rate`, `lam_shift` and `transport`, the derivatives of each mode's first-order terms. The derivative grid of `tests/test_coverage_grid.py` now refuses no cell; every output matches five-point differences of the rebuilt section on every geometry. R8 sections 3.12 and 3.13 (#344) (#346).
- Layup derivatives of the section's decaying and load solutions (B3.3 of the parity plan, first part): `solid.mode_basis_derivative.mode_basis_derivative(analysis, param, kind)` gives the derivative of a `"beam"` or `"spectral"` mode basis' stiffness, mass, mass blocks, damping, geometric stiffness, fields and load vectors, with a tapered basis' rates along the beam (the Cholesky-QR factorisation's derivative, R8.19, and the decaying block in the parallel-transport gauge, R8.20). `solid.spectrum_derivative.spectrum_derivative` gives each simple eigenvalue's and mode's derivative by a bordered solve with the phase held (R8.21). `solid.section_loads_derivative.section_load_derivative` differentiates `SectionLoads` on every geometry, tapered included, with the exact derivative of the minimum-norm end-force fits (R8.22), and `solid.end_zone_derivative.end_zone_derivative` a free or clamped `HygrothermalEndZone`. The thermal free beam of a tapered section and a strength check's distributed loads no longer refuse a derivative. Every output matches five-point differences of the rebuilt section to 3e-5 on every geometry in the coverage grid's derivative rows; the solid-GBT basis, prestress-load geometric stiffness and a tapered spectrum's taper terms refuse, naming #344. R8 sections 3.12 to 3.15 (#340) (#341).
- Layup derivatives of curved, twisted and tapered 2D sections (B3 of the parity plan, first part). `solid_section_derivative`, `point_stress_derivative` and `SectionStrength.influence_derivative` no longer refuse a section solved with `initial_curvature` or `taper_rates` (first or second order): the new `solid.operator_derivative` differentiates the quadrature points once for every geometry (the curved metric and frame turning, the taper's drift, fibre tilt and operator rates), assembles the matrices' derivatives and runs the tangents of the curved and tapered solves on the factorisations the value holds. The warping constraint moves with the nodes, along the beam too; on a curved beam its load enters the torsional warping's derivative. The 6 x 6, mass, Benscoter and second-order derivatives and the ply stresses match five-point differences of the rebuilt section to 3e-5 for a ply's angle, thickness and tilt on every geometry (a derivative grid in `tests/test_coverage_grid.py`); straight sections are unchanged. Node taper rates are held under a thickness change. With loss factors, `SectionDerivative.damping` and `SectionAnalysisDerivative.damping` are the damping matrix's derivative, the same derivative taken on the complex-moduli twin (R8.17), on every geometry. The free beam under a thermal, moisture or residual load has its derivative too (`solid.hygrothermal_derivative.hygrothermal_derivative`: strains, forces, warping and ply stresses), and a strength check's superposed thermal loads with it (`SectionStrength.load_influence_derivative`, and `loads=` on `derivative`, `derivatives` and `stress_derivative`), on straight, curved and twisted sections; tapered sections and distributed loads refuse until the load solver's derivative (B3.3). R8 sections 3.9 to 3.11 (#330) (#331).
- Section dynamics, part 1 (B1 of the parity plan, gap G15; contract 3.16, `SECTION_API_VERSION = (3, 16)`, renumbered to the next free minor on merge): the geometric stiffness of a mode basis under any prestress, `solid.prestress_stiffness(analysis, fields, stresses)` on `[q'; q]`, with the analysis' own operators (curved, twisted and tapered included). `solid_mode_basis(geometric=True, prestress_loads={name: SectionLoad})` and `SectionAnalysis.from_solid(mode_basis_geometric=, prestress_loads=)` fill `ModeBasis.geometric` (per unit section force) and `load_geometric` (per named load, a centrifugal one per `Omega^2`); `ModeBasis.mass_blocks` (always filled) and `mass_blocks_rate` split the mass by displacement direction, from which `spin_softening(omega, axis)` and `gyroscopic(omega, axis)` form the rotating frame's terms for any rotor axis; `SectionAnalysis.mass_blocks()` gives them for the rigid section. A shaft spinning about its own axis keeps its rotation free of energy to 1e-8, the propeller moment is exact, and a 12 m strip built from the mode basis has the flap Southwell coefficient of a rotating Euler-Bernoulli beam to 2e-4. New R17 page, worked example 53 and coverage-grid rows; `tests/golden/api.json` gains the new names (additions only) (#334) (#335).
- Ply drops, web ends and core ramps as jumps between two section meshes (B2b part 1 of the parity plan, P7 with gap G12): `solid.jump`. `drop_mesh` builds the section after a drop from the section before (the dropped elements removed, or given a resin pocket's material) with the node map between them; `SectionJump` matches every decaying mode of the two sides at the jump with the Saint-Venant states of the same forces (R18 section 3.5), exact on the discretised sections; `JumpResponse` gives the stresses either side at any distance, the decay lengths and the ply criteria on the near field. A `[0/45/-45/0]` strip whose top ply stops agrees with a 3D body of the two prisms to 2e-3 of the peak next to the drop, where the Saint-Venant state alone is off by up to 82 % (example 57). Dense spectra: coupons and meshes of a few hundred nodes; blade-size meshes, the ply-end intensity and the delamination energy release rate are part 2. (#339) (#342)
- Stress intensities at free edges and corners (B2a of the parity plan, P7 with gap G12): `solid.corner`. `corner_spectrum` solves the eigenproblem of a point where any anisotropic sectors meet, free-faced or closed (generalised plane deformation, 1D elements in the angle), for the exponents and angular shapes; `corner_sectors` reads the sectors around a node of a mesh; `corner_field` fits each singular mode's intensity `K` to the section's warping near the node, for forces or a thermal or moisture response, and `CornerField.averaged_stress(d, angle)` gives the stress averaged over a distance, the singular terms integrated exactly, in section and material axes, through the ply criteria. `solid.structured.graded` grades a patch's cells toward an edge. The 270-degree re-entrant corner matches Williams to 1e-7, the free edge of Pipes and Pagano's `[theta/-theta]s` graphite-epoxy Wang and Choi's exponents at 15 to 75 degrees to 3e-4. On the `[45/-45]s` coupon in tension and cooled by 100 K, `K` and the interlaminar shear averaged over 0.1 ply converge to 0.3 % while the peak at the edge keeps growing. The API snapshot also picks up `gbt_decay_rates(initial_curvature=)` from #322. No contract change. R18 (new), example 56 (#333) (#336).
- End zones of thermal, moisture and residual loads on tapered sections (A2 of the parity plan): `HygrothermalEndZone` takes a section solved with `taper_rates`, straight or curved, free or clamped, at either end. The end condition is met with the tapered station's own tractions (fibre tilt and drift), so the modes are those of the tapered station's own pencil (R14.14), refined by Newton from `SectionSpectrum`'s frozen-station modes. Against the tapered body solved along its span, a free end is within the body's own error (the taper's share is second order: 3.1e-3 and 3.3e-3 straight and curved at a 20 % growth rate), where the frozen station's modes miss by 3.6e-2. Along the zone the modes stay frozen, an error of order taper times distance (0.4 % of a clamped end zone at 5 cm and 20 %). The coverage grid drops this exclusion; only curved solid GBT is left, by decision. R14 section 3h (#328) (#329).
- Thermal, moisture and residual loads varying along curved, twisted and tapered beams (A2 of the parity plan): `solid.hygrothermal_rate.hygrothermal_gradient` takes any section. On a curved or twisted one the same solve runs on the curved operators. On a tapered one the load and its rate follow the material, and the distributed load gains the section's motion to first order in the taper (R14.13), solved as the tapered free beam is. The beam strains are now the state's rigid fit, as `solve` defines them (the same as before on straight sections), so a uniform load gives the free beam on every section. Against a 2 m body solved along its span with the temperature rising 50 K/m, the curved solution matches to the body's discretisation (1.1e-3), and the tapered one to 4.5e-3 (straight) and 5.6e-3 (curved) at taper scale 0.25. `F'(0)` is zero on curved beams and second order in the taper. The coverage grid drops this exclusion. R14 section 3g (#326) (#327).
- Coverage grid of the solid engine (G0, A2 of the parity plan): `tests/test_coverage_grid.py` builds every output (6 x 6 and mass, Benscoter stiffness and stresses, stress recovery, damping, spectrum, lateral loads, thermal free beam, end zone and gradient, every mode basis, GBT matrices, the section contract with each option) on straight, curved, twisted and tapered sections and their combinations. It fails on any refusal it does not list, and a listed cell that starts to work fails too. Three exclusions remain: the tapered end zone, thermal loads varying along a curved or tapered beam, and solid GBT matrices of curved sections. `gbt_decay_rates(initial_curvature=)` gives a GBT beam's decay rates with beam strains that turn with the frame. It shows that GBT over-stiffens a curved box's distortion (78 % on the slowest root at R = 10 m, against 5 % in the exact spectrum), so `SolidCrossSectionModes`' matrices and `from_solid(gbt_modes=)` keep refusing curved sections, now with the reason. Mode bases are the curved route. R5 section 3.10 (#321) (#322).
- Stresses from Benscoter strains on tapered sections (A2 of the parity plan): `SolidSectionAnalysis.point_stresses(benscoter=)` and `stress_at(benscoter=)` take a section solved with `taper_rates`, straight or curved. They follow its `benscoter_stiffness`, which is the station's restrained warping with the tapered 6 x 6. The beam strains give the tapered Saint-Venant state of `K psi` (equal to the force route to 1e-10), and `d` and `psi'` give the station's warping strains at the same material point, through the point's own tilted stiffness. A nearly prismatic taper gives the prismatic stresses, straight and curved. With an isotropic material the warping stresses do the work of the station's warping block to round-off. Leading order in the taper for the restrained warping. R4 section 5 (#319) (#320).
- GBT modes of tapered sections (A2 of the parity plan, contract 3.15): `SolidCrossSectionModes` and `SectionAnalysis.from_solid(gbt_modes=)` take a section solved with `taper_rates`. The GBT fields are the prismatic station's and follow the material points; the stiffness, mass, geometric and Brazier terms are the tapered station's (fibre tilt and drift in). The new `SolidCrossSectionModes.stiffness_rate` and `mass_rate`, and the optional contract fields `SectionAnalysis.gbt_stiffness_rate` and `gbt_mass_rate`, are their rates along the beam at fixed material point (complex step, exact), so a GBT beam on `K + (x - x_s) K_x` meets the first-order tapered equation. They match the central difference over moved meshes to 2.7e-4 at a 10 % growth rate and 5.5e-5 at 2 %. Curved sections still refuse GBT matrices. `SECTION_API_VERSION = (3, 15)`. R5 section 3.9 (#317) (#318).
- Mode bases of tapered sections (A2 of the parity plan, contract 3.13): `solid_mode_basis` and `SectionAnalysis.from_solid(mode_basis=)` take a section solved with `taper_rates`, straight or curved, for every kind. The basis keeps the station's fields, which follow the material points; its stiffness and mass are the tapered station's, and the new optional `ModeBasis.stiffness_rate`, `mass_rate` and `load_rates` are their rates along the beam at fixed material point, so a beam on `K(x) = K + (x - x_s) K_x` meets the first-order tapered equation. `ModeBasis.reach` = |K|/|K_x| says how far from the station that holds. On the spectral basis the projected pencil gives each kept mode's `lam_rate` and `lam_shift`. `SECTION_API_VERSION = (3, 13)`. R5 section 3.8 (#315) (#316).
- OpenSG check (C3 of the parity plan). `external.opensg` writes a `SectionMesh` as OpenSG yaml, either a 2D section or a 3D segment extruded through sections of the same topology, runs OpenSG in its own Python (`OPENSG_PYTHON`) through the driver `run_opensg.py`, and reads the laws back in the engine order. OpenSG is not a dependency. `benchmarks/opensg_same_mesh` stores OpenSG 2.4.0's numbers with their provenance and input hashes. On the same `Q4` mesh the 6 x 6 and the mass agree to 1e-14. OpenSG's tapered and pretwisted 3D segments give the law of the whole segment, so ASM's stations are folded into the same segment law: a pretwisted strip's extension-twist coupling agrees to 3e-4, and tapered homogeneous strips' classical terms to 0.3 %. On thin tapered boxes ASM's solved taper and OpenSG's segment differ in GJ by 12 to 24 %; an independent 3D model agrees with ASM's solved taper to 0.5 %, so the gap is a limit of OpenSG's segment law (#283). V10 (#280) (#286).
- Thermal, moisture and residual loads that vary along the beam, on 2D sections (the last part of P5). `solid.hygrothermal_rate.hygrothermal_gradient(analysis, load, rate)` solves the free beam under `load + x rate`: the eigenstress' axial derivative acts as a body force (R14.11, `f = r_s - r_x'`), solved with `SectionLoads`' series, with the thermal state's section forces zero at `x = 0`. It gives the interlayer shear that a change of temperature along the beam puts between plies or metals, the beam strains by work, the stresses and their rate, and `F'(0) = 0` as a check. A compatible gradient on a homogeneous strip is stress free. On a bimetal strip the stresses' rate is the free beam of the rate (1e-9), and the axial equilibrium through one metal holds to round-off. Straight sections only. R14 section 3e (#291) (#292).
- Thermal, moisture and residual loads on tapered sections (A2 of the parity plan): `SolidSectionAnalysis.hygrothermal` takes a section solved with `taper_rates` (straight or curved), and so does `SectionAnalysis.from_solid(hygrothermal=)`. The temperature and moisture follow the material, whose free strain tilts with its fibres; the eigenstress then changes along the beam, so the free beam is solved to first order in the taper as a distributed load, with `SectionLoads`' tapered solve, and the response carries `warping_rate`. A uniformly heated homogeneous section is stress free to second order in the taper; against a 2 m tapered carbon block solved along its span, the first-order stresses are within 7.4e-3 at taper scale 0.25 where the prismatic station misses by 3.8e-2. The end zone of a tapered section is still refused. R14 section 3f (#293) (#294).
- Thermal, moisture and residual loads on curved and twisted sections (A2 of the parity plan): `SolidSectionAnalysis.hygrothermal`, `HygrothermalEndZone` and `solid_mode_basis(loads=)` take a section solved with `initial_curvature`, and so does `SectionAnalysis.from_solid(hygrothermal=)`. The free beam is constant in the turning frame, so it solves the same system on the curved operators; the end zone takes the curved spectrum. A homogeneous section heated uniformly, or by a temperature linear in space, has no stress on any curved and twisted beam; a heated annulus matches Timoshenko and Goodier's plane-stress disk to 1e-4; the whole spectrum meets either end of a curved bimetal strip to 1e-8. Tapered sections still refuse thermal loads. R14 section 3d (#274) (#275).
- Ply failure over superposed stresses (A3 of the parity plan, gap G13; contract 3.10, `SECTION_API_VERSION = (3, 10)`, renumbered to the next free minor on merge). `SectionStrength.from_thin_walled(..., loads={name: load})` and `from_solid(..., loads={name: load}, mode_basis=basis)` add one influence block per load, `load_influence[name]`: its ply stresses at unit amplitude and zero section force, for a thermal, moisture or residual load (both engines, R14) or a distributed `SectionLoad` (2D sections, R15). `evaluate`, `stresses` and `gradients` take `loads={name: amplitude}`, so one stress state (Saint-Venant plus each load) goes through the criteria and a load case is still a matrix product. A mode-basis beam's state `[q'; q]` goes through `mode_influence` (new `ModeBasis.fields`, the basis' nodal fields) with each thermal load's eigenstress (`evaluate(None, modes=z, loads=...)`). A cured cross-ply laminate under tension matches classical laminate theory with its residual stress (thin-walled box 1e-6, strip meshed through the plies 2e-3), Lamé's tube under pressure, an axial force and heat matches the closed form, and the beam mode basis reproduces the Saint-Venant stresses to 1e-7. Layup derivatives stay Saint-Venant only. R7 section 3.10, D10 v3.10 (#273) (#276).
- Sections solved to second order in the taper (A5 of the parity plan): `SolidSectionAnalysis(mesh, taper_rates=, taper_order=2, taper_accelerations=)` and `SolidSection(mesh, node_rates=, node_accelerations=, taper_order=2)` (accelerations in B). The operators' first and second rates along the beam come from the section assembled exactly on its moved meshes, drift and fibre tilt included, and the warping is expanded to second order in the rates (R9 section 3.6). On a sandwich strip whose core is a thousandth as stiff as its faces the first order misses 8.5 % of the taper's effect on an interior slab's plane-stress energy and the second order 3e-4; halving the taper divides the second order's error by 8. The nodes' accelerations (the change of the taper itself, the geometry kernel's `RunRates.shape_second`) take the error of a quadratically varying depth down 3 to 12 times. Curved and twisted sections too. The default stays first order, so no number changes; the Benscoter data, spectrum rates and load corrections of a tapered section stay first order. No contract change (#288) (#289).
- BECAS on the same mesh now checks stresses and Tsai-Wu (parity check C1): `run_becas.m` takes section loads and returns BECAS's element-centre stresses in section and material axes and its failure index; `external.becas` adds `write_failmat`, `write_loads`, `read_becas_stresses`, `run_becas(loads=)` and `MATERIAL_STRESS_FROM_ASM`. `benchmarks/becas_same_mesh/stresses.py` compares ASM on the built composite cases and a kernel blade cut: round-off on straight walls, up to 5e-4 on curved orthotropic `Q8` elements, a discretisation difference that shrinks with the mesh (V2). `runtime_version` now reads Octave builds that print their platform first. (#287) (#290)
- ANBA4 on the same mesh (parity check C4): `anisotropic_section_model.external.anba4` writes any 2D mesh as ANBA4 input (`straight_t6` cuts it into the straight-sided quadratic triangles ANBA4 solves), runs ANBA4 through our driver `run_anba4.py` in the interpreter named by `ANBA4_PYTHON`, and maps loads and stresses between the two codes' axes. `benchmarks/anba4_same_mesh` runs ten sections (BECAS user guide squares and half tube, the aluminium tube and composite pipe, the layered cylinder, CUS and CAS boxes and the MH-104-style blade section): the 6 x 6, mass matrix, centres and cell-mean stresses in section and material axes agree with ANBA4 to 1e-14 to 1e-9, and refined meshes converge on ASM's converged 6 x 6. ANBA4's numbers are stored in `anba4_reference.json` with their provenance; V9 (#281) (#282).
- Published VABS results for a CUS box and a pretwisted strip (parity check C2, until a VABS licence): `benchmarks/vabs_becas` adds Yu et al.'s CUS box beam (six -15 deg plies, input as the PreVABS example `ex_box`), within 0.4 % on every term with its corners mitred as VABS meshes them, and Yu et al. 2005's pretwisted composite strip, compared with VABS's classical model to first order in the twist: the extension-twist coupling the twist creates within 0.13 %, the published S13 reported as not reproduced. V3 (#284) (#285).
- General anisotropic materials and a third orientation angle on the 2D section (A1 of the parity plan, gap G10). `solid.GeneralSolidMaterial(C, rho, hygrothermal)` takes any symmetric positive-definite 6 x 6 stiffness in its own axes (21 constants, checked and held by laminate-constitutive-model's `AnisotropicProperties3D`) with the full expansion tensor; `from_orthotropic` gives a `SolidMaterial`'s stiffness, and so every result, bit for bit. `solid.material_from_card` returns either material for an LCM `MaterialCard`, and the mesh builders use it, so a card with a general elastic law meshes (`SolidMaterial.from_material_card` stays orthotropic and names the alternative). `SectionMesh.tilt` (degrees per element, `None` by default) turns a ply's plane out of the wall plane about the wall direction, through `material_axes(theta, alpha, tilt)`, the stiffness, the material- and wall-axis stresses, the free strains and the layup derivatives; zero tilt is bit for bit. `solid.layup_sensitivity.TiltParameter` gives the derivatives with respect to a ply's tilt, and the angle derivative of a tilted ply turns in its tilted plane (both match central differences to 1e-5). `SectionMesh.with_helical_fibres(initial_curvature)` lays the fibres on the helical skin of a twisted section, `atan(k1 r_s)` per element, until the geometry kernel supplies fibre angles: a fibre strip follows the helical-fibre model of example 41 within 0.1 % up to `k b = 0.5`, where fibres left in the section frame lose 36 % to 89 % of the axial stiffness. A homogeneous bar of a general material at three angles stretches by its turned compliance to 1e-10. BECAS's input and `section_mesh_2d.txt` refuse a general material or a tilt, which their formats cannot hold. `SectionMesh`'s `materials` annotation widens to either material (`tests/golden/api.json` updated; it also picks up names earlier pull requests added). R3 section 2, R8 section 3.5, R12 section 6 (#272) (#277).
- Lateral loads and body forces on a tapered section (P6f of the generalised section model): `SectionLoads` takes a `SolidSectionAnalysis` solved with `taper_rates`, curved and twisted or not. The station's load solution is corrected to first order in the taper on the same equation as the tapered spectrum (the operators' rates along the beam, the fibre tilt, the drift), with the tapered station's forces zero; the strain offsets are by work against the tapered section's own unit-force states. `SectionLoad.pressure`, `body_force`, `gravity` and `centrifugal` take `taper_rates`: a pressure gains the axial part of the leaning surface (`p dA/dx` over a closed outline) and the load's rate the change of its nodal forces as the outline moves. Against the tapered body solved along the span (a beam on a foundation carrying its weight), the stresses' error falls from 8.9e-3 to 1.4e-3 and 3.5e-3 to 2.7e-4 as the taper halves, the strain offsets' from 1.5e-2 to 8e-4 and 4.1e-3 to 1.0e-4; `F'(0) = -r` holds to second order. R15 section 6b (#260) (#261).
- Section damping matrix from ply loss factors (parity plan A4; contract 3.9, `SECTION_API_VERSION = (3, 9)`). A `SolidMaterial` carries laminate-constitutive-model's `DampingProperties` (`damping`, from `MaterialCard.damping` through `from_material_card`, so blade cuts and `from_thin_walled` meshes get it from their cards), and `SolidSectionAnalysis.damping_matrix` is the section loss stiffness `Im K(C + i C'')`: the section solved with complex moduli by the correspondence principle, straight, curved and twisted, or tapered. One loss factor gives `eta * stiffness` exactly; a two-material sandwich matches `sum eta_i E_i A_i` and `sum eta_i E_i I_i`; anisotropic loss factors match the stiffness derivative along `C''`. An energy weighting with the elastic warping alone would miss the shear terms by up to half. `SectionAnalysis.from_solid` fills the new optional `SectionAnalysis.damping` (B) and `ModeBasis.damping` (on `[q', q]`); `with_pretwist` and `with_taper` refuse a damped section. `beamdyn.stiffness_proportional_damping` and `BeamDynBlade(loss_stiffness=).stiffness_proportional_damping(f)` give BeamDyn's `mu1..mu6` at a frequency. Solid engine only (the thin-walled engine follows in phase 3). Needs laminate-constitutive-model 0.11.0. R16, D10 v3.9 (#278) (#279).

- Thermal, moisture and residual loads in the section contract (step 6.3; contract 3.7, `SECTION_API_VERSION = (3, 7)`). `SectionAnalysis.from_thin_walled(analysis, hygrothermal={name: load})` and `from_solid(..., hygrothermal=...)` fill the new optional `SectionAnalysis.hygrothermal`: per name a `SectionHygrothermal` with the free beam strains `psi_T` and forces `F_T = stiffness @ psi_T` in B, so the beam law is `F = stiffness @ (psi - psi_T)`. With a mode basis, `mode_basis.loads` holds the same names' vectors. All are linear in the load, so a beam code may scale a load along the span. Curved, twisted and tapered sections refuse loads for now, and `with_pretwist` and `with_taper` refuse a section that carries them. D10 v3.7 (#258) (#259).
- The tapered spectrum at first order in the taper: each `SpectralMode` of a tapered section carries `lam_shift` (the fibre tilt's and the warping drift's shift of `lambda`) and `transport` (the amplitude's rate `a'/a` from the first-order solvability condition, for `phi` normalised by `int g . g dA = 1`), and `local_rate = lambda + lam_shift + transport`. Against the tapered body solved along the span (a Kantorovich model on moved station meshes, no WKB), the first order removes 100 to 400 times the leading order's error in the local decay rate (0.305 to 0.003 and 0.150 to 0.00035 per metre as the taper halves). Worked example 52 follows an end zone along the span: the first order keeps its amplitude within 0.3 % over 0.22 m where the station's `lambda` alone is 3 to 13 % off. R13 section 6d (#251) (#252).
- The decaying part of thermal, hygral and residual loads (P5b of the generalised section model). `solid.hygrothermal.HygrothermalEndZone(analysis, load, n_modes, end="free"|"clamped", side="start"|"end")` restores a free or clamped end of the free beam with the section's decaying solutions (`SectionSpectrum`): exact with the whole spectrum of a discretised section (a bimetal strip's 153 modes meet both end conditions to 1e-10), Galerkin (free) or least squares (clamped) with the slowest modes, with the stresses at a distance from the end, the decaying displacement and the residual left. On a CAS box meshed in 2D the clamp and the free tip excite the slowest distortion mode (decay 1.5 m, wavelength 9.7 m), and the caps-minus-webs rotation rate at mid-span of 3 to 20 m boxes matches shell-fem within 0.8 % to 5 %. `solid_mode_basis(..., loads={name: load})` gives each load's vector on `[q'; q]` in the new `ModeBasis.loads` (mapped with the basis; not in the section contract until step 6.3); `solid.hygrothermal.eigenstress_load`. Straight sections only. R14 section 3c, example 47 part 6 (#250) (#253).
- General free strains in both engines (P5a of the generalised section model): laminate-constitutive-model's expansion tensor, per-ply profiles and eigenstrains reach the section's thermal results. A thin-walled wall's state may be LCM's `ThroughThicknessProfile` (per ply: temperature, moisture and an eigenstrain in the material's axes as polynomials across the ply), for an exotherm cure profile, a chemical shrinkage or any residual strain; the free resultants are LCM's exact integrals and the ply and interlaminar stresses take the free strain to any degree through the thickness. On a 2D mesh `SolidMaterial.free_strain_in_section` uses the full expansion vectors, shear terms included, and takes an `eigenstrain`; a point's state may be LCM's `PlyProfile`, and a `ThroughThicknessProfile` per laminate is read at each point's ply coordinate on a mesh from `SectionMesh.from_thin_walled` (`solid.hygrothermal.PlyCoordinates`). A free strip under an exotherm cure with shrinkage has CLT's ply stresses to round-off, its box meshed through the plies has the thin walls' stretch to 2e-5, and a homogeneous section with shear expansion is stress free. Needs laminate-constitutive-model 0.10.0 (pinned in `requirements/suite.txt`; the docs' link check moves from 0.7.0 too). R14 section 3b, example 47 part 5 (#248) (#249).
- `ThinWalledSection.from_section_jet(jet, laminates)`: the section of a geometry-kernel section jet, the kernel's blade field probed at an arc length (kernel decision 0041, plan CR7s). The jet reads as a cut does (`mid_surface()`, `wall(label)`), so walls bind to laminates as in `from_geometry`; `section.provenance` keeps the jet's source and its gap bound to the kernel's builder, and a jet of an unknown protocol version is refused. Read by duck typing; the kernel is still not imported. At a station the stiffness equals `from_geometry`'s exactly (#243).
- The spectrum of a tapered section (P6e of the generalised section model): `SectionSpectrum` takes a `SolidSectionAnalysis` solved with `taper_rates`, with or without `initial_curvature`. A tapered beam has no `e^{lambda x}` solutions; to leading order (WKB) a restrained mode follows its frozen station's `lambda(x)`, so the spectrum is the station's (`spectrum.analysis`, the prismatic section of the same mesh; `spectrum.tapered` the tapered analysis) and each `SpectralMode` carries `lam_rate = d lambda / dx`, from the operators' rates at fixed material point by first-order perturbation with the eigenvector at `-lambda` as the left one. It matches a central difference of the moved stations to 1e-7, straight and curved and twisted, and similar sections' exact `lambda' = -lambda s'` to 1e-8. The fibre tilt's shift of `lambda` and the amplitude's transport (first order in the taper) are left out. R13 section 6c (#246) (#247).
- Mode bases of a curved or twisted section (P6d of the generalised section model): `solid_mode_basis(analysis, kind, n)` takes a `SolidSectionAnalysis` solved with `initial_curvature`. The energy on `[q', q]` keeps its form with the curved operators, so the amplitudes live in the turning frame and the frame's turning is in the matrices. The plane-section fields strain as the curved beam does (`ModeBasis.beam_strain_map` adds `k x u` and `k x theta`; new `ModeBasis.rates`, engine frame), the `"beam"` basis holds the central solutions exactly (their energy is the section's flexibility to 1e-14) and the `"spectral"` basis keeps the curved section's decaying roots exactly. Section contract 3.6 (agreed with 1d-fem): `SectionAnalysis.from_solid(mode_basis=)` carries the basis of a curved or twisted section, with `ModeBasis.rates` in B (turned by `mapped` with the rotation amplitudes); a beam on it runs on a straight parametric axis and must not turn its fields again. `SECTION_API_VERSION` is (3, 6). Tapered sections are still refused. R5 section 3.7 (#244) (#245).
- Lateral loads and body forces on a curved or twisted section (P6c of the generalised section model): `SectionLoads` takes a `SolidSectionAnalysis` solved with `initial_curvature`, and `SectionLoad.pressure`, `body_force`, `gravity` and `centrifugal` take `initial_curvature=` so the loads are per unit length of the reference axis (the metric on volume and surface, and the twist's inclination of the lateral surface, which gives a pressure an axial part). A thick ring under internal pressure matches Lamé to 3e-4 at R/h = 2; a pressurised tube with a pretwist has its untwisted strain offsets to 2e-11. Tapered sections are still refused. R15 section 6a (#233) (#234).
- Curvature as a station modifier (contract 3.11): `SectionAnalysis.with_curvature(k_X, k_Y)` (frame B, 1/m) adds the Winkler–Bach correction `∫E a aᵀ(1/g − 1) dA` (`a = (1, Y, −X)`, `g = 1 + Y k_X − X k_Y`) to the axial and bending block of the 6 × 6, classical, Benscoter, third-order and GBT stiffnesses and to the mode basis, as `with_pretwist` adds the helical-fibre coupling. It is 1d-fem's own correction moved here, bit for bit, so a beam code passes the element's rates and integrates nothing over the section; its first-order extension–bending coupling is that of the section solved on the curved beam to 1e-4. Shear, torsion and mass are not corrected (`SolidSectionAnalysis(initial_curvature=)` solves them). The corrected section's `tension_centre` follows its 6 × 6, and the new optional `SectionAnalysis.curvature` records the curvature applied. A section already solved with its curvature or already corrected, a section carrying thermal loads or damping, another frame and a centre of curvature inside the section are refused. `SECTION_API_VERSION` is (3, 11); 3.8 is not used. R9 section 3.7 (#240) (#241).

### Changed

- What still used ASM's own section mesher moves off it ahead of its removal in 0.23.0 (#437): the BECAS same-mesh `blade_cut` case reads the mesh BECAS solved from a stored file (same mesh, no result changes), and the blade-cut taper test reads the geometry kernel's mesh. (#439)
- ASM's own section mesher is deprecated (#363): `solid.from_geometry.section_mesh_from_cut`, `SolidSection.from_cut` and `solid.compare.compare_cut` without `mesh=` now give a `DeprecationWarning` and go in 0.23.0, one minor release later. The geometry kernel meshes the section (`implicit_geometry_kernel.mesh.section_solid_mesh` with `split=solid.from_kernel.kernel_layer_split(cut, laminates)`), and `SectionMesh.from_kernel`, `SolidSection.from_kernel_mesh`, `compare_cut(mesh=)` and `compare_thick_stations(meshes=)` bind it; with wall stations and per-ply thickness velocities on the kernel mesh (#364, #367) nothing is left that only the old mesher gives. The two differ in geometry (0.1 to 0.2 % in area, up to 1.4 % in stiffness) and in what a thickening ply keeps fixed (the kernel's outer mould line; the old mesher's skin mid-line), so numbers move when a model changes over. Results of the old mesher are unchanged. U3, U6 (#375).
- Results computed from private blade data leave the repository (guidelines decision G-0026): example 03's IEA 15 MW figures, saved results and table. The script writes them to git-ignored files, and finds the data again where a checkout keeps it under `wind/`. `SCOPE.md` states the one exception to the one-station rule: the distortion of a GBT section that changes shape (#428).
- CI: moves the shared test workflow to guidelines 2df95cc (decision G-0030, samhughes-fea/repository-guidelines#78), which carries the geometry kernel's CI speed-ups: one maths thread per pytest worker, better balanced workers, Python 3.11 before a merge and the other versions nightly, coverage on full runs only. `tests/slow_tests.txt` lists the tests of over about 5 s, measured on GitHub's runners with the new settings; a pull request leaves them out, and `main`, the nightly run and the label `full-ci` run them. A new test checks that every listed test exists. The pull request fast lane also leaves out the examples of a minute or more (`RUN_TIMES` in `run_all.py`, refreshed). (#402)
- `ThinWalledSectionAnalysis(junctions="faces")`: a web that leans is tied to the wall under it at the foot of the normal through its end, where its shear flow enters, instead of at its section point, and that wall has a node there. A 20 mm web leaning 37° under 70 mm caps was 5.7 % too soft in flapwise shear against the solid section and is now within 0.4 %; upright webs and the default (`"points"`) are unchanged. `WallEnd` gains `host` and `lean`. R2 section 3.11. (#228) (#395)
- The solid engine reads a section's unknowns, size and density through its mesh (`solid.node_map.NodeMap`, `SectionMesh.node_map`), no longer assuming three unknowns per node, so thin walls can use the same operators next (T1.1 of the parity plan's phase 3). No result changes (#390).
- The standard thin-walled section now moves in its own plane (#381, decision 0010, R2 section 3.10): `ThinWalledSectionAnalysis(hoop="deformable")` and `ThinWalledSection(wall_bending="deformable")` are the defaults (were `"free"` and `"restrained"`), and the section rigid in its plane stays as those two options. **Stored thin-walled results move on purpose**: the rigid section's shear stiffness was up to 136 % too high and its web shear up to 79 % off on composite two-cell boxes, against 2.3 % and 1.8 % now, and against OpenSG's shell walls every stiffness is within 0.08 % on eight of nine sections. A single-celled section of symmetric walls barely changes. The movement is carried through stresses, free strains, restrained torsion, initial curvature and the layup derivatives. Code that passes `hoop="free"` keeps the rigid section, and GBT sections do too (#382).
- Tests and examples ask for the pinched trailing edge by name: implicit-geometry-kernel 0.9.15 makes `trailing_edge="medial"` the default of `BladeGeometry`, and the section models do not take the medial bond yet (#356), so every `BladeGeometry(...)` in the tests and examples passes `trailing_edge="pinch"`, the same section on 0.9.14 and 0.9.15. No result changes.
- CI's examples job runs as four parallel shards (`EXAMPLES_SHARD` of `EXAMPLES_SHARDS`, set by the shared tests workflow): `examples/run_all.py` runs only its share, balanced by a rough run time per example (`RUN_TIMES`), and takes `--shard I/N`. Every example still runs once; in one job they took 17 to 26 minutes against the 30-minute limit. Without the variables it runs every example as before (#295) (#296).
- The shared workflows are re-pinned to guidelines 5c48c62, which runs the examples job as four parallel shards (`examples-shards: 4`) and brings Dependabot's action bumps (#295) (#313).
- Temperature-dependent stiffness is now out of scope, with nonlinear material, damage, fatigue and oblique sections (decision 0009, `SCOPE.md`, R14) (#270).
- Kernel names are imported from the kernel's package doors, not from module paths below them, which kernel 0.9.15 marks internal: `assign_sub_partitions` and `reference_frames` from `implicit_geometry_kernel.mesh`. No behaviour changes (#362).
- Geometry kernel pin moved to v0.9.16, which carries the per-sub-layer thickness velocities that kernel-meshed sections read for ply-thickness derivatives, and layer drops along the span in its layered solid mesh. Its removals of deprecated names moved to 0.9.17 (#367).
- Geometry kernel pin moved to v0.9.15, which makes `trailing_edge="medial"` the default of `BladeGeometry` and deprecates the renamed and internal names of its API freeze (gone in 0.9.16) (#357).
- Geometry kernel pin moved to v0.9.14, which removes `section_normal_at` and `cut_layer_assignment` (nothing here calls them) (#269).
- The geometry kernel is pinned at its v0.9.13 release (`requirements/geometry.txt`; was v0.9.12). 0.9.13 adds the section jet's regions and wall-gauge rates and deprecates `section_normal_at` and `cut_layer_assignment` (removed in 0.9.14), which this package does not call. The floor is unchanged (#267).
- The layered-cut tests and the `from_layered_cut` and `segment_laminates` docs take a cut's layers from the geometry kernel's section jet (`blade.probe(field, s).layer_assignment(extents)` on `jet.cut`) instead of `cut_layer_assignment`, which the kernel deprecated in 0.9.13 and removes in 0.9.14. The tests no longer skip when that function is missing. No change to the API or to any number (#265).

### Removed

- The names deprecated for this release (#421): `thin_walled.PlyMaterial` and `thin_walled.Ply` (laminate-constitutive-model's `MaterialCard` and `Ply`, whose order is material, thickness, angle; `thin_walled.laminate.card_from_constants` takes `PlyMaterial`'s arguments), `ply_failure.PlyStrength` (`material_strength`, same arguments), `solid.bond_matrix` (laminate-constitutive-model's `bond_matrix_3d`), the fallback from a wall's label to its region and kind when laminates are bound to a cut (key them by full label or pass a callable `laminates(wall)`), and `SolidSection(taper_rates=)` (`node_rates=`, in frame B; `solid.SolidSectionAnalysis(taper_rates=)` stays). U6 has the table. Names due to go in 1.0 are unchanged (#422).

### Fixed

- A temperature or moisture gradient through the walls of a section of shear-deformable walls (`solid.WallMesh`) is read at each ply's own height. The plies' faces were taken from the mesh rows, which on a `WallMesh` are reference points and unit normals, so an aluminium tube heated on one face and cooled on the other extended as if it were cooled throughout. Uniform states and 2D meshes are unchanged. D6 SM-025. (#417) (#418)
- Curved walls drawn as many straight ones converge on shear-deformable walls (`solid.WallMesh`). Walls that turn by less than 30 degrees where they meet now share one normal, on the line that halves the turn, so they pass their twisting moment on; before, each vertex lost it, and the twist flexibility of a pretwisted elliptical tube grew with the number of walls (37 % over the 2D mesh with 128 [45/-45]s walls, now within 1 %). A curve drawn by a face of its wall (a laminate with an `offset`) was wrong on straight beams too: a tube of 0.2 m radius with 30 mm walls had a third of its shear stiffness and 0.7 of its axial stiffness, now both within 0.2 % of the 2D mesh. Results of `WallMesh` sections with curved walls change; boxes and other sections of flat walls do not, and the default thin-walled engine is not touched. D6 SM-026. (#419) (#442)
- Tapered GBT sections with `junctions="faces"` no longer fail where a wall is long enough to cut back at the middle station and a sliver at a neighbour: such a joint is left as it is at all five stations (D6 GB-009, #425). `SectionAnalysis.from_thin_walled` keeps `junctions="faces"` of a deformable section in its GBT matrices, which fell back to `"points"` (#426).
- The GBT section of a thin-walled section keeps the section's shear stiffness where walls sit off their reference lines: the slope of the walls' own bending moments was missing from the shear force, so a box or aerofoil with thick caps inside the skin line was up to 1.5 times too stiff in shear in `SectionAnalysis.from_thin_walled(gbt_modes=)`. The stiffness, wall strains, geometric and Brazier terms, sections that change shape and layup derivatives follow (R5 section 3.14, bug log GB-008) (#413).
- D6 bug log: SM-024, a tapered mode basis's stiffness is not usable along a span (12 % off with its rates over a member, 2 to 4 % with a tapered basis per element, against 0.2 % for prismatic sections), found by 1d-fem's span check. Docs only; open (#397) (#399).
- `SectionMesh.from_thin_walled` was too stiff in shear where a thin wall listed first carries on into a thicker one: the thicker wall's end face beyond the thin one was tied to the thin wall's corner. A box of 18 mm panels and 72 mm caps was 30 % too stiff in flapwise shear and 12 % in torsion with 6 elements along a wall, and worse with more. The thicker of the two walls is now the master whichever is listed first. Solid results of sections with such a step, the thin wall listed first, become softer in shear and torsion; no stored result in this repository has one. `junctions="tie"` is unchanged. D6 SM-023. (#391) (#394)
- `SectionMesh.from_thin_walled` ends a web on the face of the wall it meets, sharing its nodes, instead of tying it into the wall's middle, where it overlapped half the wall and made multi-cell sections with ±45° walls about 6 % too stiff in shear at any thickness (11 % with the web listed first); the order of the walls no longer matters. Meshes have more columns of elements under a web, and results of sections with webs or butted corners move, by little on most sections. New `junctions="butt"` butts corners instead of turning the plies round them: how a ±45° box's plies turn its corners adds a real 20 % or so to its shear stiffness, which the thin-walled section leaves out (bug log SM-022) (#387).
- A deformable thin-walled section no longer keeps its matrices dense, so its memory grows with the number of walls and not with its square. Results are the same to round-off (bug log TW-006) (#386).
- The through-thickness stress `sigma_nn` and `tau_sn` of a deformable thin-walled section were round-off in walls far shorter than they are thick. Wall strains are evaluated without the wall's rigid movement, and their rates along the wall come from the element's own polynomial instead of a narrow stencil (bug log TW-005) (#384).
- The thickness derivative of a linear thermal load's free shear strain (`hygrothermal_derivative`, `section_derivative(hygrothermal=)`) no longer depends on the signs LAPACK gives the warping constraint's basis; on some computers it was wrong by up to 27 % of the largest component (TW-004) (#382).
- `SectionSpectrum(omega=)` no longer raises `Factor is exactly singular` when its Newton refinement lands exactly on an eigenvalue: the refinement stops there (SM-021, worked example 54 on main) (#371) (#355).
- `SolidCrossSectionModes`' distortional modes (and so the `solid_gbt` mode basis) on a curved section were the Ritz pairs of the unconstrained eigenvectors' span, off the constrained eigenpairs by up to 3e-5 of the field; they are now refined by Newton on the bordered problem. The eigensolver is also seeded, so a mode's sign no longer changes from run to run on a symmetric section. Straight sections change by round-off. D6 GB-007 (#345) (#346).
- `SectionStrength` turned the superposed stresses of distributed loads, eigenstresses and mode states into a tilted ply's material axes without the tilt, so their ply failure was evaluated in the wrong axes; `_to_material` now takes the element's tilt. D6 SM-019 (#343) (#341).
- `SolidSectionAnalysis.damping_matrix` of a section with `taper_order=2` was the first-order taper's (off by 5e-4 of the stiffness on a curved, twisted box): the complex-moduli twin now takes the taper order, accelerations and jet step, its moved stations are complex, and `_RateSolver` keeps a complex operator complex. D6 SM-018 (#332) (#331).
- `SectionSpectrum` reads a straight section's central space off the section's own Saint-Venant solution (`[R, W] y`, `[R, W] A y`, the generator at zero rates), as it already did for curved and twisted sections. Grown chain by chain with a rank tolerance, it came out with 17 to 42 dimensions instead of 12 on thin composite walls and high-stiffness-contrast meshes, and then no decaying mode. The spectrum now raises when the space is not 12-dimensional, when it does not carry the section's flexibility to 1e-6, or when no decaying eigenvalue is found. D6 SM-017, R13 section 4 (#324) (#325).
- `SectionAnalysis.with_pretwist` and `with_taper` refuse a section they were already applied to: a second call added the coupling again (twice the taper's 6 x 6, and a spurious term in the pretwisted twist stiffness). New optional field `SectionAnalysis.pretwist` records the rate applied (contract 3.14, `SECTION_API_VERSION = (3, 14)`); D6 SA-002 (#311) (#312).
- The thin-walled engine warns when a `ThroughThicknessProfile` eigenstrain has through-thickness parts (`33`, `23`, `13`), which a plane-stress wall leaves out; a section meshed through its plies keeps them (TW-003) (#305) (#306).
- `ThinWalledSection.from_section_jet` refuses a jet probed on the plane normal to the reference axis, whose points are in that plane's own basis rather than frame B (TW-002) (#303) (#304).
- The tapered spectrum's first-order terms at a repeated eigenvalue, as on symmetric sections: the modes that share `lambda` are treated together by degenerate perturbation (R13 section 6e), so `lam_rate` gives each branch's rate and `lam_shift` and `transport` are those of the turned modes; where a mode's own first order does not exist (the taper splits the eigenvalue, for the transport; a defective eigenvalue; a bilinear norm near zero) the terms are NaN with a `RuntimeWarning` instead of arbitrary numbers (up to 1e13 before). Simple eigenvalues are unchanged (SM-012) (#298) (#300).
- `HygrothermalEndZone` and `solid_mode_basis(kind="spectral")` keep every mode that shares an eigenvalue with another, as on symmetric sections: a mode is skipped only if its vector is already in the span used, and the partners at `-lambda` are the whole eigenspace (block inverse iteration). An isotropic square's whole spectrum now meets both end conditions to round-off where it missed them by 52 to 64 % (SM-011) (#297) (#299).
- `SolidSectionAnalysis.stress_at` on curved, twisted and tapered sections used the straight strain operators, so it disagreed with `point_stresses` at the same point; it now builds the point with the curvature rates and the taper's tilt and drift (SM-010) (#274) (#275).
- The worked examples and their test run on Windows without `PYTHONIOENCODING`: the examples write stdout as UTF-8, and `tests/test_examples.py` and `scripts/validation.py` read it as UTF-8 (example 50's check labels hold a Unicode minus, which cp1252 cannot encode; D6 EX-003) (#254) (#257).
- `SectionMesh.from_thin_walled` fills a mitred turn whose stack is thicker than the turn's radius, as at a blunt trailing edge, instead of folding the strips over each other (inverted elements). The stack's rows follow their offsets with the backward edges collapsed, and the turn's section points are spread along each row by arc length; walls elsewhere keep their nodes. A fold that would reach the butt-jointed end of an open run of walls is refused with the walls named (SM-004, #187) (#223).

## [0.21.0] - 2026-12-12

### Changed

- The tests, examples and docs read blades from the geometry kernel's v0.9.12 release (was v0.9.9), which has the blade field, its section probe and the section jet, so the `from_section_jet` tests run instead of skipping.
- The removal of `PlyMaterial`, `Ply`, `PlyStrength`, `solid.bond_matrix`, the region and kind laminate fallback and `SolidSection(taper_rates=)` moves from 0.21.0 to 0.22.0: 0.21.0 ships the Benscoter fix and new features, and 1d-fem still uses some of these names (#213) (#214).

### Added

- Thin-walled sections solved on a curved and twisted beam: `ThinWalledSectionAnalysis(section, laminates, initial_curvature=(k_X, k_Y, k_Z))`, frame B rates as the solid section's. The wall strains gain their first-order pretwist and curvature terms, and the walls' mid-lines move in the section plane as a ring with each wall's full ABD, so the section carries its walls' Poisson contraction and distorts under its own turning stresses (`thin_walled.initial_curvature`, R12 section 8). Against the solid section the first-order terms are within 4 % on boxes, channels and I-sections of homogeneous walls; a twisted closed box loses torsional stiffness as the solid does (−1.9 % against −1.6 % at 0.02 rad/m, growing as (k b²/t)²), and a curved tube has von Kármán's flexibility factor within 0.1 %. `with_pretwist`, rigid in the section plane, overstates a closed cell's extension–twist coupling 2.3 times and has none of the softening. Stiffness, flexibility, centres and mass (per unit length of the reference axis) follow the rates; zero rates give the straight section bit for bit. `SectionAnalysis.from_thin_walled` records the rates (contract v3.3 field). Only `hoop="free"`; wall strains, Benscoter and third-order data, GBT matrices and layup derivatives of a curved thin-walled section are refused for now. Walls of `±45°` plies keep ply-level terms their ABD does not see (up to 27 % of the largest first-order term), and the ring walls are Kirchhoff, so a sandwich box softens about half as much as the solid section (U7) (#205) (#206).
- `solid.SectionSpectrum`: the exact decaying spectrum of a prismatic section on its 2D mesh, the reference every restrained mode of a beam theory approximates (P1 of the generalised section model). It solves `(E + λG − λ²M) φ = 0` for the slowest decaying modes `g = φ e^{λx}` by shift-and-invert Arnoldi on the linearised pencil, after building the 12-dimensional central space at λ = 0 (the rigid motions and their Jordan chains) exactly and projecting it out. Each `SpectralMode` has λ, its nodal field, decay length, wavelength, residual and a label from where its energy sits (out-of-plane warping, in-plane deformation, through-thickness). `central_flexibility` gives the 6 × 6 from the central space alone (to 3e-11 of `SolidSectionAnalysis`). Checked against the Papkovich–Fadle roots of a strip (5e-6), the axisymmetric boundary layer of a tube (0.14 %), Vlasov's restrained torsion of an I-section (1e-4) and the thin-walled GBT's distortion of a box. Prismatic sections only: `initial_curvature` and `taper_rates` are refused for now. New R13 and worked example 48; D9 gets the generalised section model's diagram (#197) (#204).
- `solid.gbt_decay_rates`, `solid.benscoter_decay_rates` and `SectionSpectrum.compare`: the decay rates of a GBT beam (thin-walled or 2D) and of Benscoter's beam from their section stiffness alone, matched with the exact spectrum, so the error of each restrained mode and the number of GBT modes a section needs are measured (P3 of the generalised section model). New R13 section 6a and worked example 49: Benscoter has an I-section's slowest mode to 4e-5 and none of a box's; the 2D GBT with two modes has a box's distortion to 0.2 %, the thin-walled GBT to 2.7 % (#212) (#217).
- `solid.SectionLoads` and `solid.SectionLoad`: Giavotto's load-dependent solutions for loads along the beam (P4 of the generalised section model). `SectionLoad` builds consistent nodal loads on the section mesh: `pressure` on the outline or a selected part of it, `body_force`, `gravity` from each material's density and `centrifugal` about a rotor axis (its axial part grows along the beam). `SectionLoads(analysis).response(load)` solves `E g + G g' − M g'' = f(x)` for loads uniform or linear in `x`, on the central space of `SectionSpectrum` and its complement. At the section with no force it gives the 3D stresses, the displacement and the beam strain offset `psi_f` (`psi = S F + psi_f`, strains defined by work so the 6 × 6 holds), with `F′ = −r` as a check. Checked against Lamé's tube, Timoshenko and Goodier's uniformly loaded beam and a spinning thick cylinder. Straight prismatic sections only. New R15 and worked example 50 (#218) (#220).
- Thermal and moisture loads on thin-walled sections: `ThinWalledSection.hygrothermal(load, reference)` (frame B) and `ThinWalledSectionAnalysis.hygrothermal(load)`. The load is a change from the stress-free state (a cure residual is `T_service - T_stress_free`) as laminate-constitutive-model's `HygrothermalState`, uniform or linear through each wall: one for every wall, one per wall by index or name, a `thin_walled.hygrothermal.LinearSectionField` over the section, or a function of the wall and point. Each wall's free resultants come from LCM's `HygrothermalEngine`; the section returns the free beam strains `psi_T`, the thermal section forces `F_T = K psi_T` (so `F = K (psi - psi_T)`) and the warping of the free beam, and `SaintVenantRecovery.at(..., hygrothermal=)` the residual wall and ply stresses, net of each ply's free strain, with the interlaminar stresses (R14). Uniform and linear fields on a homogeneous section are stress free; Timoshenko's bimetal strip, a helical box's free twist and the cure stresses of a cross-ply box match their closed forms; a 6 m shell box (shell-fem) matches the free strains within 0.03 % and the residual axial wall force within 0.02 % of its peak. A CAS box's antisymmetric webs distort the section near a clamp over metres (example 47, U7). `card_from_constants(hygrothermal=)` and `WallLaminate.isotropic(alpha=, beta=)` give plies their expansion. Not yet: the solid section, the contract and layup derivatives (#211) (#216).
- Thermal and moisture loads on sections meshed in 2D: `SolidSection.hygrothermal(load, reference)` (frame B) and `SolidSectionAnalysis.hygrothermal(load)` give the free beam strains and thermal section forces (`F = K (psi - psi_T)`); `point_stresses`, `stress_at` and `interface_stress(es)` take `hygrothermal=` for the residual 3D stresses `C (eps - eps_T)`, including cure and free-edge interlaminar stresses. The load is one LCM `HygrothermalState`, a state per material id, a `LinearSectionField` or a function of the point. `SolidMaterial` gains `hygrothermal` (LCM `HygrothermalProperties`, from the card) and `free_strain_in_section`; `SolidMaterial.isotropic(alpha=, beta=)`. R14 section 3a, example 47 part 4 (#219).
- The exact spectrum of a curved or twisted section (P6b of the generalised section model): `SectionSpectrum` takes a `SolidSectionAnalysis` solved with `initial_curvature`. The central space is built exactly from the beam's kinematics in the turning frame (`SectionSpectrum.central_generator`, eigenvalues 0 and the frame's rates ±i|k|), so the deflation needs no numerical Jordan chains; it gives the section's 6 × 6 to 1e-14. A pretwisted tube's decaying modes are the untwisted ones with their wavenumber shifted by whole multiples of the twist, to the mesh's axisymmetry (4e-5 on 64 elements round). Tapered sections are still refused. R13 section 6b (#231) (#232).
- A section solved on a beam that is curved or twisted and tapered at once (P6a of the generalised section model): `SolidSectionAnalysis(mesh, initial_curvature=, taper_rates=)` and `SolidSection(mesh, initial_curvature=, node_rates=)` no longer refuse the pair, so a pretwisted, prebent and tapered blade station is solved as one section. The taper's operator rates carry the curved beam's metric and the twist's gradient term, the drift and the fibre tilt divide by the metric, and the forces turn with the frame in the taper's solves. A tapered arch matches a plane-stress model of the whole arch to 3e-6, where adding the curvature's and the taper's changes separately misses 25 times more; a pretwisted cone has its untwisted stiffness to 3e-7. R12 section 6a (#229) (#230).
- A spectral mode basis (P2b of the generalised section model): `solid_mode_basis(analysis, "spectral", n)` and `SectionAnalysis.from_solid(mode_basis="spectral", mode_basis_modes=n)` cut the fields of the contract 3.5 mode basis from the section's exact decaying spectrum: the plane-section motions, the Saint-Venant warping, and the real and imaginary parts of the `n` slowest decaying modes of `SectionSpectrum` and of their partners at `−λ`. Every kept λ, −λ and their conjugates is a root of the beam's projected equation to round-off, so a mode-basis beam has those end effects exactly; with 6 modes kept it has the six slowest exact modes of an I-section and two boxes to 1e-5, where the solid GBT basis with 4 modes is 0.2 to 50 % off. The labels carry `lam`, `decay_length`, `wavelength` and each field's real or imaginary `partner`. Stiffness and mass only (second-order and Brazier terms come with P2c). R5 section 3.6, worked example 51 (#225) (#227).
- Section contract 3.5: `SectionAnalysis.mode_basis`, a basis of section fields for a beam whose nodes carry the fields' amplitudes `q` (1d-fem's planned general element). `SectionAnalysis.from_solid(analysis, mode_basis="beam" | "solid_gbt", mode_basis_modes=m)` builds it: stiffness on `[q', q]` (`[[A, B], [B^T, C]]`, only first derivatives, nothing slaved), mass on `q`, a label per field and support rows (`clamp`, `warping_free`, `diaphragm`, `fork`). The first six fields are the plane-section motions in B. The `"beam"` basis holds the Saint-Venant warping `W0`, `W1`; the `"solid_gbt"` basis the 2D GBT fields each with its own amplitude, plus a Poisson companion per axial field. Both give the classical stiffness from condensed uniform states to round-off. `with_pretwist` and `with_taper` carry their couplings into it; curved and taper-solved sections refuse it for now. `SECTION_API_VERSION` is (3, 5) (#202) (#203).

### Fixed

- `section_mesh_from_cut` no longer inverts the skin element beside a short blunt trailing edge (as on the IEA 15 MW tip section): the trailing-edge column runs along the bisector of the two skin elements that meet there, instead of a tangent-stencil normal that a blunt face shorter than the stencil tilts past one of them. Other columns are unchanged (SM-005, #188) (#224).
- The docs build passes again: the thermal and moisture docstrings name `HygrothermalState`, `LinearSectionField` and `HygrothermalSectionResponse` by their full paths, and the API page documents `HygrothermalSectionResponse` (#221).
- The solid section's Benscoter stiffness no longer couples the twist rate with the warping deviation on wall meshes: since GB-003 an isotropic I-beam had `benscoter_stiffness[5, 6]` at 0.4 GJ where thin-wall theory has none. `K[6, 6]` keeps the primary warping's shear and the couplings `K[:6, 6]` take the whole warping strain, to which the Saint-Venant fields are energy-orthogonal; the layup derivatives follow. The 6 × 6, S, EΓ, the stresses and every example number are unchanged (GB-006, #207) (#208).

## [0.20.0] - 2026-12-11

### Changed

- The removal of `PlyMaterial`, `Ply`, `PlyStrength`, `solid.bond_matrix`, the region and kind laminate fallback and `SolidSection(taper_rates=)` moves from 0.20.0 to 0.21.0: 1d-fem still uses some of them, and 0.20.0 ships the layered-cut builders it needs first. No public name is removed (#199).
- Example 15 builds its plies with LCM's card and ply (`card_from_constants`, `make_ply`) instead of the deprecated `PlyMaterial` and `Ply`, so it runs past their removal in 0.21.0; its numbers agree to round-off (#179).
- Puck's default `S23 = R_TT` in `material_strength` and `PlyStrength.R_TT` come from laminate-constitutive-model's `PuckParameters.R_TT` instead of ASM's own copy of the formula; numbers unchanged (#177).

### Added

- Opt-in Mindlin walls for the thin-walled cross-section modes: `CrossSectionModes(analysis, wall_theory="mindlin", shear_model=None)` and `SectionAnalysis.from_thin_walled(..., gbt_wall_theory="mindlin", gbt_shear_model=None)`. Each wall's ring bending shears through its thickness (exact Timoshenko frame elements; R5 §3.5) with the transverse shear stiffness `ring_shear_stiffness` from laminate-constitutive-model's energy-consistent `FSDTModel("equilibrium")`, which gives a sandwich wall its core's `G_c d^2 / t_c`. On a foam- or balsa-cored ring the distortion modes come within 4 % of the solid section, where Kirchhoff walls are 5 % to 3.4 times stiff. A box whose corners join two sandwich walls stays up to 80 % stiff in its lowest mode, because the core in the corner is not modelled (U7, R5 §6). The default stays Kirchhoff and every number is unchanged; the 6 × 6 does not change either way; layup derivatives of Mindlin modes raise `NotImplementedError` for now. Example 40 adds the Mindlin rows for the sandwich box and a sandwich ring. Pins laminate-constitutive-model v0.9.0 (#186) (#191).
- New `ThinWalledSection.from_layered_cut(cut, layers, laminate_for)` and `thin_walled.from_geometry.segment_laminates`: one laminate per wall segment from the segment's own layer keys and thicknesses, innermost first, as the geometry kernel's `cut_layer_assignment(cut, geo, extents)` gives them for layer extents. `laminate_for(keys, thicknesses, z)` returns the segment's whole stack (a laminate-constitutive-model `Laminate` or a `WallLaminate`), called once per distinct set of arguments; a ply book binds there and this package imports none. Skins and caps keep their outer face on the outer mould line, webs stay centred; a segment no extent reaches keeps its wall labels and thicknesses, which gives the same section as `from_geometry` (to 1e-9). Pins move to laminate-constitutive-model v0.8.0 (floor too), the geometry kernel v0.9.9 and shell-fem main e10a76f (#180).
- Documentation: worked example 46, PreComp against the thin-walled and solid sections (`external.precomp`). Isotropic tubes from t/D = 1/200 to 1/10: PreComp's EA, EI and GJ are the closed forms times its outer-perimeter factor R_outer / R_mid (11 % at t/D = 1/10), and its GJ leaves out the walls' own Saint-Venant torsion. A two-web blade section: EA, EI and the tension centre within 1 % of the solid section, but PreComp's GJ is 51 % of it, because its torsion leaves out the webs and condenses the hoop stress ply by ply (Bredt's formula predicts the ratio within 0.6 % at every skin angle from 0° to 60°); its reported shear centre is its tension centre, 7 cm aft of the solid section's. V8 links to it (#167).

### Documentation

- D10 specifies the planned `mode_basis` contract fields (generalised stiffness on `[q', q]`, mass, field labels with decay lengths, support rows, geometric and Brazier terms, recovery, `align_mode_basis`) for 1d-fem's planned general mode-basis element, and D9 lists the generalised section model's steps. Docs only (#195) (#196).
- The bug log records four defects found by the IEA 15 MW section benchmark: `SectionMesh.from_thin_walled` folds elements at a thick blunt trailing edge (SM-004, #187), `section_mesh_from_cut` returns an inverted curved Q8 on the tip section (SM-005, #188), `write_becas` writes a tied mesh without its ties (SM-006, #189), and `SolidSectionAnalysis` with `initial_curvature` runs out of memory factoring its coupled system (SM-007, #192) (#190).

### Fixed

- `external.becas.write_becas` refuses a mesh with ties (`SectionMesh.ties`, as `SectionMesh.from_thin_walled` makes at butt joints and web feet) and names the tied nodes, instead of writing it without its ties so that BECAS solved the tied walls apart. Write a conforming mesh, such as one from `section_mesh_from_cut` (SM-006, #189) (#193).
- `SolidSectionAnalysis` with `initial_curvature` (and a tapered section) no longer factors its six coupled load cases as one Kronecker system six times the size of the saddle matrix, which ran out of memory on blade sections. It solves them one column at a time in the Schur basis of the rate map, factoring only matrices the size of the saddle matrix; the results agree to round-off and a 3,200-element strip needs a quarter of the memory (SM-007, #192) (#194).
- `solid_section_derivative` for a ply thickness on a section meshed by `SectionMesh.from_thin_walled` matches the rebuilt section at butt-jointed corners and T-junctions (it was off by up to 0.3 % in the stiffness and 0.1 kg/m² in the mass rate). The mesh merges two coincident nodes of different walls only if they move together for every ply thickness and ties the other into the master strip, as the rebuilt mesh does; a tie on a ply interface takes the mean of its two one-sided rates. Section values are unchanged; such meshes have one node more per junction. Example 44 now checks these derivatives to 1e-5 (SM-003, #155) (#182).
- The solid section's Benscoter shear stiffness `benscoter_stiffness[6, 6]` (S) on a mesh of walls (`SectionMesh.from_thin_walled`, `section_mesh_from_cut`) is the primary warping's, as in thin-wall theory: in a wall the warping deviation no longer strains the secondary warping in through-thickness shear, which added G t ∮ r_t² ds (5.5 times S on a thin box, so restrained warping died out 2.3 times too fast). Golden change: S, the Benscoter stresses and their layup derivatives move on such meshes; the 6 × 6, EΓ and the warping do not; meshes without wall stations are unchanged. Example 08 checks S and the decay length on a thin box (GB-003, #143) (#183).
- A section solved on its tapered beam (`SolidSectionAnalysis(taper_rates=)`, `SolidSectionAnalysis.between`) now runs the tapered solve of R9 section 3.5. It was solved as a prismatic section with only the warping's drift and the fibre tilt, which missed 4 to 6 % of the taper's effect on a layered strip; the tapered solve's rate of `M_x` also had the wrong sign. Layered strips now match plane stress to 2e-7 to 5e-6 (0.6 % of the taper's effect on a core 100 times softer than its faces, second order). Golden change: tapered solid stiffnesses move; the solved coupling on thin boxes is now 0.4 to 19 % above Resal's instead of 0 to 11 % below. Example 42 checks the layered strips (SM-002, #150) (#184).
- `external.precomp.PrecompResult` says that `x_sc, y_sc` are WISDEM's first-pass tension centre, not a shear centre (DC-002, #167). Example 44's check on the known butt-joint error (SM-003) allows 2 %, not 1 %, so CI's round-off no longer fails it (EX-002, #167). The bug log records EX-001, the Windows encoding failure fixed in #142.

## [0.19.0] - 2026-12-09

### Added

- `axes.ply_angle_from_laminate_frame(angle, normal_alignment)`: the named map from a ply angle in the geometry kernel's laminate frame E (plybook's angles) to this package's `theta` and stacking order. `tests/test_kernel_frames_drift.py` checks it against the kernel's `reference_frames` on every partition of a blade (E is the wall axes `(x, s, n)`, so the map is the identity on walls `thin_walled_from_cut` builds) and checks `axes.SWAPPED_TO_B` and the point swap against `implicit_geometry_kernel.frames` (the kernel is a test-only dependency) (#165).
- `SolidSection(node_rates=)`: a tapered section's node rates `(dX/dZ, dY/dZ)` in B, as the suite boundary asks rates to enter (#165).
- `external.precomp`: an optional adapter that runs PreComp through WISDEM (`pip install wisdem`) and returns its stiffnesses, centres and mass with the WISDEM version. Benchmark `precomp_same_section` and V8: ASM's thin-walled section against PreComp on four public tubes, within 0.012 % once PreComp's outer-perimeter integration and its ply-by-ply hoop condensation (which keeps a third of a balanced ±45° wall's shear stiffness) are taken out (#140).
- Documentation: worked example 08 checks the solid section's warping. The I-beam and channel meshed through their wall thickness: `warping_constant` (EΓ) within 0.05 % of Vlasov's thin-wall value and the channel's shear centre within 0.02 % of the flange width; and the shear-rigid `classical_stiffness` of the thin tube and the solid annulus against diag(EA, EI, EI, GJ). The solid section's Benscoter shear stiffness is left out pending GB-003 (#143), now in the bug log (#145).
- Documentation: worked example 12 separates the torsion constant J_t (G J_t, the torsional stiffness) from the polar second moment I_p (ρ I_p, the rotary inertia), with units and reference points: J_t = I_p on a thick and a thin tube, 0.843 I_p on a square, 0.593 on a box, 0.198 on a 4:1 rectangle and 1.3e-4 on a slit tube, each against its closed forms, and `from_isotropic` keeping the two apart; and the mass and bending principal axes of a box with no symmetry (`principal_axes_from_mass`, `principal_axes_from_moments`), 4.5° apart, against weighted-wall closed forms (#147).
- Documentation: worked example 43, second-order section terms against closed forms (R11 listed this as missing). The trapeze (Wagner) term W = N I_p / A on six thin-walled and solid sections, and the torsional stiffening G J_t + σ I_p it gives: 0.4 to 1.9 % on closed sections at 100 MPa, more than 20 times on the I-beam. The Wagner coefficient −∫ X r² dA / I_YY of a T-section. `axial_points` exact to every fourth moment. The GBT geometric matrix under uniform strain equal to E/ρ times the in-plane mass. Brazier's ovalisation ζ and 1.5 ζ stiffness drop of a long tube from `gbt_brazier_terms` at small ζ. A new chapter of the examples index, second-order and stability terms (#149).
- Documentation: worked example 42, taper. The Resal coupling of a thin box of varying depth (`with_taper`) against the closed form (R9.5) and the tapered-beam shear strain `(F_X + (h'/h) M_Y) / GA`; the section solved on its tapered beam (`SolidSectionAnalysis.between`, `taper_rates=`) against plane-stress models of tapered strips, to 5e-7 on a homogeneous strip, where Resal is twice the true coupling; and the two compared on boxes with different webs, 0 to 11 % apart. R9 section 3.5 no longer says that the solved coupling tends to (R9.5) on every thin box, and R9 section 6 and the bug log (SM-002) record that the solved taper misses 4 to 6 % of the taper's effect on a layered section (#150) (#152).
- Documentation: worked example 41, pretwist and initial curvature. A pretwisted strip's extension-twist coupling and twist stiffening against Rosen's first-order terms and, beyond them, the helical-fibre model (the solved section within 0.2 % up to k b = 0.5 at nu = 0; `with_pretwist` exact to first order); a curved bar in pure bending against Golovin's elasticity solution in both planes from R / h = 1 to 100 (1e-6; the straight section 4 % off at R / h = 1); a thin curved tube against von Kármán's flexibility factor (0.3 %); the mass per unit length of the axis of an offset curved bar, and the contract field and refusals (#154).
- Documentation: worked example 44, layup derivatives of the stiffness and mass. The exact derivatives of the 6 × 6, classical, mass, Benscoter and second-order matrices (`section_derivative`, `solid_section_derivative`, `section_analysis_derivative`) for ply angles and thicknesses on a thin-walled and a 2D-meshed composite box, against sections rebuilt with the ply changed (1e-6 on the thin-walled section); mass rates against ρ times the wall lengths; the two engines' rates side by side. Bug log SM-003 records that the 2D mesh's butt-jointed corners put up to 0.3 % into the thickness derivatives of outer plies (#155) (#157).
- Documentation: worked example 45, the section contract. One aluminium channel built by `from_isotropic`, `from_thin_walled`, `from_solid` and `from_matrices`: EA, EI, G J_t, the centres and the mass agree, and `from_isotropic`'s κGA overstates a thin-walled channel's shear stiffness (GA_Y 4.7 times); `from_matrices` recovers the classical stiffness and the centres; the twist term about the centroid is G J_t + GA_X Y_sc²; an off-axis and a twisted channel (`axes.to_beamdyn_frame`); frame B, the engine round trip and the station modifiers' refusal of a re-signed copy (#159).
- Documentation: worked example 14 checks the 2D section's interlaminar stresses at ply interfaces (`SolidSectionAnalysis.interface_stresses`, until now without a test or example): a layered strip under a shear force against a layered beam's V Q / (D b), to round-off with nu = 0 and as the width mean with nu = 0.3, where the free edges carry 16 to 31 % more; and the blade's spar cap and skin against the thin-walled interlaminar stresses, within 9 % where the shear is over a fifth of its peak (#161).
- Documentation: worked example 13, where the couplings of a 6 × 6 come from. A section's 6 × 6 about an arbitrary point, moved to the tension centre and turned to principal axes: on an asymmetric aluminium box the N–M terms vanish at the tension centre (and equal EA times the offset away from it), EI_XY vanishes in principal axes, and the F–M_Z terms left are set by the shear-centre offset; the same box with a bend-twist carbon layup keeps its bending-twist (0.70) and extension-shear (0.68) couplings, which flip sign with the ply angle; a blade section from the geometry kernel has no material coupling with balanced skins and an extension-twist coupling with skins at 20° (#121).
- Documentation: worked example 19, in-plane distortion. The lowest GBT distortional eigenvalue of rectangular boxes against the closed form 2304 D₂₂/(Et b²h²(b + h)²) (within 2e-4 for aluminium, [0/90]s and [±45]s walls, scaling with t²), and how far distortion reaches along the beam: 1.5 to 2.6 m on a 0.4 × 0.2 m box, 6 to 25 times the Benscoter warping decay, and 1.1 chords for the first mode of the three-cell blade section from the geometry kernel, which flattens the trailing-edge cell (#123).

### Deprecated

- The removal of `PlyMaterial`, `Ply`, `PlyStrength` and `solid.bond_matrix` moves from 0.19.0 to 0.20.0, with the region and kind laminate fallback and `SolidSection(taper_rates=)`, so 1d-fem can move off every deprecated name against one release (#169).
- `SolidSection(taper_rates=)` in the mesh's own axes, for `node_rates` in B; removal in 0.20.0. `solid.SolidSectionAnalysis(taper_rates=)` (the engine) is unchanged (#165).
- The fallback from a wall's label to its region and then its kind when the geometry builders (`ThinWalledSection.from_geometry`, `thin_walled_from_cut`, the solid `section_mesh_from_cut`, `section_taper_from_geometry`, `BeamDynBlade.from_geometry`) look up its laminate: it warns, removal in 0.20.0. Key the laminates by full wall label, or pass a callable `laminates(wall)`, now accepted everywhere a laminates map is (`thin_walled.from_geometry.wall_entry`); binding layers to laminates is plybook's job (tidalshell boundaries). Tests and examples 06, 07, 12 and 18 bind by kind with a small callable map (#163).

### Documentation

- `SCOPE.md` matches the suite boundary (tidalshell `docs/boundaries.md`): builders take a given section and given laminates, rates enter in B, benchmarks are this package's own checks and its BECAS adapter; Out of scope gains plybook (layups and binding), the kernel's ply placement and exact rates, and tidalshell's studies (#165).
- The manual calls the solvers' engine frame A, not E: E is the geometry kernel's laminate frame (R0 and the R manual; decision 0003 notes the rename) (#163).

### Changed

- Documentation: the worked examples are grouped into eight chapters by what they ask of a section (foundations, couplings, warping and GBT, station modifiers, second-order and stability terms, strength and layup derivatives, geometry to a beam model, verification and range of use); the index's API table is in number order and no longer lists `SectionModes` for example 02, and the README counts all twenty-three examples (#142).

### Fixed

- Thin-walled warping modes: on a thin circular tube of 64 or more segments, round-off was kept as a Saint-Venant warping mode, so one of the n = 2 shear-lag pair fell into the Saint-Venant basis. A Saint-Venant field is now kept by its shear energy against its force's compliance, not against the largest field (GB-004, #117).

## [0.18.0] - 2026-12-09

### Added

- `ply_failure.material_strength(...)`: laminate-constitutive-model's `MaterialStrength` (one ply material's strengths with its own Tsai-Wu interaction and Puck inclinations) with this package's defaults (`S13 = S12`, `S23` from Puck's `R_TT`), for callers that do not import LCM. Every strength argument (`exposures`, `SectionStrength`, the derivatives) takes a `MaterialStrength`, which keeps its own settings (#137).

### Changed

- Needs laminate-constitutive-model 0.7.0. `card_from_constants` is LCM's `ElasticProperties3D.from_ply_constants`; the solid engine's wall rotation (`SolidMaterial.stiffness_in_section`, ply stress recovery, layup sensitivities) is LCM's `ply_axes_3d` / `bond_matrix_3d` / `rotate_stiffness_to_axes`; the thin-walled ply rotations are LCM's `strain_transformation` / `shear_transformation`. Every golden number is unchanged, as the suite boundary asks (#137).
- The removal of the deprecated `PlyMaterial` and `Ply` moves to 0.19.0, so 1d-fem can move off them after this release (#137).
- Examples 14, 15 and 40 use LCM's classes (`material_strength`, `card_from_constants`, `make_ply`); example 40's numbers are unchanged (#137).

### Deprecated

- `ply_failure.PlyStrength`, for LCM's `MaterialStrength` (`material_strength` builds one; `PlyStrength.material_strength()` converts). Removal in 0.19.0 (#137).
- `solid.bond_matrix`, for LCM's `bond_matrix_3d`. Removal in 0.19.0 (#137).

## [0.17.1] - 2026-12-08

### Added

- `thin_walled.laminate.make_ply(material, thickness, angle)`: a laminate-constitutive-model `Ply`, for callers that reach the section code through a section provider and do not import LCM themselves (#134).

### Changed

- `ply_failure.PlyStrength` is no longer deprecated: it is one ply material's strengths with its own Tsai-Wu interaction and Puck inclinations, which LCM has no per-material class for (1d-fem's `ply_strength.txt` sets them per material). It no longer warns, hands LCM a `StrengthProperties3D`, and stays alongside LCM strengths with the `tsai_wu_interaction` and `puck` keywords (#134).

## [0.17.0] - 2026-12-08

- `SCOPE.md`: beam solves and their load cases are 1d-fem's; design load cases are the orchestrator's (#92).
### Added

- Documentation: worked example 16, shear coefficients. The solid section's κ of rectangles (5/6 only at ν = 0 or for deep sections; 0.58 for a section four times as wide as deep at ν = 0.3), of a solid circle (the energy of Love's exact flexure solution to 1e-6) and of a thin tube (1/2 for every ν), against Cowper's definition; thin-wall against solid on example 03's box (within 0.4 % in GA, GJ and EΓ). Example 03's README attributes its shell GA gap to the shell's averaged-motion definition of shear strain and its EΓ gap to the twist fit, and no longer says the thin-wall analysis has no couplings, and cites the beam property extraction its shell model uses (Malcolm and Laird 2003; Resor et al. 2010) (#100).
- Documentation: worked example 17, solution verification. The grid convergence index (Celik et al. 2008, from the suite's `gci` package, now pinned in `requirements/suite.txt` for the examples) of every 6 × 6 term under uniform refinement: Q8 at h⁴ and Q4 at h² on an isotropic square, with the extrapolated values on the closed forms; about h^(4/3) on the CAS and CUS boxes, set by the re-entrant inner corners, with every term and coupling within 0.06 % on the finest mesh; and the thin-walled engine, exact on straight walls (a box is independent of its segment count) and converging at h² on curved ones (tube and two-cell ellipse), with the extrapolated tube on the thin-ring formulas (#113).
- Documentation: worked example 18, out-of-plane warping. The torsional warping and the shear-lag modes beyond Saint-Venant (`CrossSectionModes`) of example 02's three-cell blade section, now built by the geometry kernel, with each mode's decay length: 0.15 to 0.30 chords against 0.22 for Benscoter torsion, so every mode dies out within about a third of a chord of a clamp, load or ply drop. Closed-form checks: Bredt and Benscoter's corner warping of three single-cell boxes (to round-off, including the warping-free box) and the lowest shear-lag eigenvalue of a thin tube, (Ā₆₆/Ā₁₁)(2/R)², converging at second order (#115).
- Documentation: worked example 12, centres and axes of a section. The geometric centroid, tension centre, shear centre and mass centre, and the elastic axis, defined and computed: on a box with three top flanges the tension and mass centres match their weighted-wall closed forms, the shear centre matches the solid section within 0.3 % of the depth, and a unidirectional carbon flange moves the tension centre towards it (with E t) and the shear centre away from it (with G t), 60 % of the depth apart; on the three-cell blade section from the geometry kernel, the four centres in chord fraction as the rear web moves aft with glass and carbon caps (#119).
- Documentation: worked example 40, where the thin-walled engine is good enough. The thin-walled engine against the solid one on the same walls (`SectionMesh.from_thin_walled`), with the solid checked against a thick box's exact EA and EI and by refinement: EA and EI within 1 % up to t/D = 1/10 and GA and GJ up to about 1/30, always on the soft side; a tube within 1 % from 5 walls per radian (h²); an unsymmetric [0/45/−45/0] wall 4 % soft in GA and GJ where the symmetric wall is within 0.7 %; Kirchhoff walls overstate a sandwich box's lowest distortion frequency by 12 % (5 mm balsa) to more than four times (40 mm foam); and the first-order shear–bending (pretwist) and extension–bending (curvature) couplings and the in-plane softening of thin flat walls that the solid section has and the thin-walled one does not. U7 gives the resulting range of use. This package's example numbers now go on from 40, after shell-fem's 20 to 39 (#127).

### Changed

- **Laminate theory and ply stiffness come from laminate-constitutive-model (LCM).** `WallLaminate`'s `A`, `B`, `D` and `H` are LCM's `integrate_abd` and `FSDTModel` on the wall's LCM plies (`WallLaminate.lcm_plies`, `WallLaminate.laminate`), and the solid engine's 3D ply stiffness and its rotation are LCM's `ElasticProperties3D` and `rotate_stiffness_3d` (`SolidMaterial.elastic`). Every golden number is unchanged (LCM and the old code agree to round-off). `WallLaminate` takes LCM `Ply(material, thickness, angle)` objects; `WallLaminate.from_laminate` now keeps the LCM plies as they are, so its `plies` have `angle` (degrees) instead of `angle_deg` (#129).
- Shared workflows re-pinned to guidelines 795bd94: the bug-log check also takes a bug log split into a folder of area pages (#111).

### Deprecated

- `thin_walled.PlyMaterial` and `thin_walled.Ply`, for LCM's `MaterialCard` and `Ply`; both warn and go in 0.18.0. A wall built from them keeps them in `plies` and computes from their LCM equivalents (`PlyMaterial.to_material_card`, `Ply.to_lcm`; `card_from_constants` builds a card from the same constants, with `E3 = E2`, `nu13 = nu12`, `nu23 = E2 / (2 G23) - 1`). Lookups keyed by a `PlyMaterial` (`materials=`, `strengths=`) still find its plies (#129).
- `ply_failure.PlyStrength`, for LCM's `StrengthProperties3D`; it warns and goes in 0.18.0. Every criterion function and `SectionStrength` take an LCM strength, with the Tsai-Wu interaction and Puck's `PuckParameters` as the new `tsai_wu_interaction` and `puck` keywords (LCM's defaults if not given); a `PlyStrength` keeps its own parameters and gives the same exposures as before. A material card's strength is now used as it is, so a card that sets `S13` apart from `S12` has it used for `tau_13`, and `SectionStrength.ply_strengths` returns the cards' `StrengthProperties3D` (#131).

## [0.16.0] - 2026-12-05

### Added

- **Solid sections solved on a tapered beam** (section contract v3.4). `SolidSectionAnalysis(mesh, taper_rates=)` (and `SolidSection`) takes `dr/dx` of every mesh node, and `SolidSectionAnalysis.between(start, end, distance)` builds it from two meshes. The section is solved to first order in the taper: the fibres tilt with their walls, the warping drifts with the material points, and the change of the section's operators and of its own warping along the beam enter Giavotto's warping equations, so the free inclined surfaces and the Resal effect come out of the solve (R9 section 3.5). On a linearly tapered strip the stations' energy matches a plane-stress finite-element model to 3e-6, where prismatic stations and `with_taper`'s Resal coupling both miss by about 1e-3 (the coupling is about twice the true first-order change on a solid section); on a thin composite box it tends to the Resal closed form (R9.5), which now has its check. `SectionAnalysis.taper_solved` records it and `with_taper` refuses such a section; GBT matrices and layup derivatives of a tapered section are refused for now. `SECTION_API_VERSION` is `(3, 4)` (#105).

## [0.15.0] - 2026-12-05

### Added

- A public-API snapshot: `tests/golden/api.json` holds every public name and signature, `tests/test_api_snapshot.py` fails when one is removed or changed without a deprecation, and `python scripts/snapshots.py --update` rewrites it after a deliberate change (#104).
- A typing table in D3 (which part is at which mypy level, and what is next). The package root, `closed_form`, `geometry_to_properties` and `stage_log` already passed level 3 and are now checked at it, so they cannot slip back (#104).
- `test_import_boundary.py` also forbids `onedfem` and `rotor_dynamics`, which sit in higher layers of the suite (#104).

- **Solid sections solved on a curved and twisted beam** (section contract v3.3). `SolidSectionAnalysis(mesh, initial_curvature=(k_X, k_Y, k_Z))` (and `SolidSection`, `SolidSection.from_cut`) take the prebend and sweep curvatures and the pretwist rate at the station, in frame B. The strain operators and the metric are those of the curved, twisted frame, and the warping of all six forces is solved together because the forces turn with the frame, so the helical stretch of the warping is included and nothing is truncated in the rate times the section size (R12). A curved bar in pure bending matches the exact elasticity solution to 2e-8 at R/h = 2, a thin curved tube has von Kármán's pipe-bend flexibility to 1 % (the section is free to ovalise, so thin flat walls on a curved or twisted beam soften: R12 §6), and a thin pretwisted strip matches the strip's extension–twist coupling and twist stiffening, which is also the first check of `with_pretwist`'s R9.2. `SectionAnalysis.initial_curvature` records the rates; `with_pretwist` refuses a section solved with its pretwist; GBT matrices and layup derivatives of a curved section are refused for now. `SECTION_API_VERSION` is `(3, 3)`. Zero rates give the straight section bit for bit (#99).

- Documentation: R11 lists the section terms a beam code uses for geometric nonlinearity and stability (second-order and Wagner terms, the quartic axial points, the GBT geometric terms and the Brazier terms) and which 1d-fem solve reads each; U7 no longer reads as if ASM were linear only, and names the thin-walled engine's Kirchhoff walls. Decisions 0008 (one general engine, with VAM-style asymptotic corrections for twist, curvature and taper; no separate VAM engine) and 0009 (nonlinear material, damage and fatigue out of scope; no oblique sections; the GBT signature curve is 1d-fem's) are recorded, and `SCOPE.md` and the D9 roadmap follow them (#97).

### Changed

- Documentation: `ARCHITECTURE.md` at the root holds the architecture, as the guidelines' architecture standard asks; D1 includes it, so the engines, layers and frames have one source (#103).
- Shared standard re-pinned: AGENTS rule 14 (log a bug when you find it) and the `conventional / bug-log` check; this repository's own rules now number from 15 (#98).

## [0.14.0] - 2026-12-05

### Added

- **Layup derivatives of blade cuts' tapers in their 2D meshes' ply numbering** (section contract v3.2). A blade cut's thin-walled taper is split by wall stack (a cap on a skin is one stack), but its 2D mesh tags plies by layer. `section_taper_from_geometry(..., ply_laminates=)` takes the mesh's `laminates` and fills the new `SectionTaper.ply_rates`, the coupling's derivative per ply angle or thickness of each layer ply (`sum_s dA_s / dp parts[s]` over the stacks holding it). `taper_derivative`, and so `solid_section_derivative(taper=)`, uses it. `SECTION_API_VERSION` is `(3, 2)`. `tests/test_blade_cut_taper_ply_rates.py` checks the rates against central differences of the taper (#95).

## [0.13.0] - 2026-12-05

- Documentation: `SCOPE.md` opens with the repository's type (tool) and its layer in the suite, as the guidelines' repository-types standard asks (#91).
- **BECAS adapter in the package, recorded numbers with provenance.** Following the shared V&V standard, ASM's BECAS adapter moves from `benchmarks/becas_same_mesh/becas_io.py` and `run_becas.m` to the optional module `anisotropic_section_model.external.becas` (with the driver as package data), so an orchestrator can import it rather than copy it. Nothing in the solvers imports it. `run_becas` runs MATLAB or Octave in its own process group, kills the group on timeout, and returns the runtime's version and BECAS's (from `BECAS_VERSION`, since BECAS does not report it). `becas_reference.json` gains `_provenance` (BECAS 3.3, GNU Octave 11.3, 2026-12-04, the command, the SHA-256 of each built case's input), and tests check it and fail if the writer would now give BECAS a different input. The BECAS tests carry the `external` marker; `slow`, `private_data` and `external` are registered with `--strict-markers`; `.gitignore` blocks BECAS folders and output files. `SCOPE.md` states the repository type (#90).
- CI: tests run on the shared test workflow (`tests.yml` calls the guidelines' `reusable-tests.yml`): lint and type check, the suite on 3.11 and 3.12, the wheel alone and every worked example (`examples/run_all.py`, in one job), with one required check, `tests / result`. A pull request runs the tests not marked slow; `main`, the nightly run and the `full-ci` label run everything. `requirements/lint.txt` pins NumPy for mypy (#89).
- Labels follow the shared standard's single source: the `area:` labels come from this repository's scopes in the guidelines' `repos.yml`, so `.github/labels.yml` is removed; `label-sync` also runs weekly and deletes labels made by hand; the PR check asks for exactly one type label; the gap form sets `consumer-gap` (#88).
### Added

- **Layup derivatives of a 2D section with a thin-walled taper split by laminate** (section contract v3.1). `solid_section_derivative` takes `laminates` (`{laminate_id: WallLaminate}`, the laminates the mesh's ply tags name) and fills `SectionDerivative.wall_axial`, the derivative of the parameter's laminate's axial wall stiffness, as `section_derivative` does for a thin-walled section. `section_analysis_derivative` then adds that laminate's share of a split taper (`SectionTaper.parts`, as `section_taper_from_geometry` writes for 2D blade sections), so a 2D section tapered this way has exact layup derivatives. Without `laminates` nothing changes. `SECTION_API_VERSION` is `(3, 1)`. `tests/test_taper.py` checks it against central differences (#93).

### Fixed

- **`RestrainedTorsionBeam.solve` in Vlasov's theory (`S=None`) imposes φ = θ′ exactly**, with a Lagrange multiplier that is the warping torque, instead of a penalty S = 10⁶ GJ. The penalty's ill-conditioning added round-off of about 10⁻⁵ to the twist on the default 80-element mesh (it grew with refinement and moved between CPUs), which made `test_restrained_torsion_closed_form_and_fe` fail intermittently. The tip twist now converges at fourth order (3·10⁻⁸ on 80 elements) and the torque balances to round-off; the test tolerances are tightened accordingly ([GB-002](docs/d/D6_bug_log.md#gb-002)) (#84).

### Changed

- The geometry extra pins implicit-geometry-kernel v0.9.8 (was v0.9.7).
- Example 06's tapered segment follows kernel 0.9.8, which takes every shell field of an element (its thickness and the cap's offset) from its bay's root station: the shell model gets that station's cap laminate, and the mesh section is checked against the cut with that station's cap. The largest difference along the segment falls from 0.11% to 0.08%.
- **README badges.** The README carries the standard badge set: tests, CodeQL, docs, docs audit, release, Python, licence and Ruff. The Python and licence badges read `pyproject.toml` and `LICENSE`, so they cannot drift.
- **Docstring examples run in CI.** `rectangle_properties`, `channel_properties` and `principal_axes_from_moments` have doctested examples, and `docs.yml` runs `pytest --doctest-modules` on the package, as the documentation standard asks. The documented range of the principal angle (`principal_axes_from_moments`, `SectionAnalysis.principal_axes`) is corrected to `[-π/2, π/2)`, the range the code has always returned (`principal_axes_from_moments(1, 2, 0)` gives `-π/2`) (#82).
- Private blade data has generic public names, as the guidelines' data-and-security standard requires: examples find the checkout through `PRIVATE_DATA_DIR` or a git-ignored `private_data/` folder (the old variable and folder names are no longer read), and the loader is `examples/_shared/private_data.py`. No public file names or links the private data repository. A maintainer with a checkout sets `PRIVATE_DATA_DIR` or moves it to `private_data/`.
- The suite packages CI installs (laminate-constitutive-model, the geometry kernel and
  shell-fem) are pinned once, in `requirements/geometry.txt` (the kernel) and `requirements/suite.txt`
  (the rest); `tests.yml` and `docs.yml` install both, and the geometry kernel's consumer
  check installs `suite.txt` over its own checkout (#79).

## [0.12.0] - 2026-12-04

### Changed (breaking)

- **Section contract v3: `SectionAnalysis` is in frame B** (`SECTION_API_VERSION = (3, 0)`,
  `docs/d/D10_package_boundary.md`). Every field a beam code reads is converted once, exactly,
  from the solvers' engine frame: `stiffness` on `axes.STRAINS`, `classical_stiffness` on
  `[eps, kappa_X, kappa_Y, kappa_Z]` (`CLASSICAL_INDEX = (2, 3, 4, 5)`), centres and
  `axial_points` in `(X, Y)`, `mass_matrix()` in BeamDyn's form on `axes.DISPLACEMENTS`,
  the Benscoter, third-order, second-order and GBT data likewise. `frame` is `"B"`; the
  station modifiers refuse any other. `mass` keys are `m`, `X_m`, `Y_m`, `I_XX` (∫ρY²),
  `I_YY` (∫ρX²), `I_XY`, `I_p` (`MASS_KEYS`) and `section_constants` keys `A`, `I_XX`,
  `I_YY`, `I_p`, `J_t`, `Gamma`. `with_pretwist(rate)` takes the rate about `+Z` (the
  engine's rate with its sign changed). `SectionTaper.matrix()`,
  `section_derivative`, `solid_section_derivative`, `gbt_section_derivative` and
  `section_analysis_derivative` hand out B too (`SectionDerivative.frame`, mass-derivative
  keys `m`, `mX`, `mY`, `XX`, `YY`, `XY`); the taper rows (`section_taper.txt`,
  `SectionTaper.coupling`, `shear`, `parts`) keep their order. `SectionStrength.influence`
  and `influence_derivative` act on B forces about the origin, and result `forces` are B.
  1d-fem needs its matching release. (#75)

### Deprecated

- `SectionAnalysis.from_isotropic(I_y=, I_z=, y_sc=, z_sc=)` are the contract-v2 names: use
  `I_YY`, `I_XX`, `Y_sc`, `X_sc`. `from_matrices(frame="engine")` (the default is now
  `"public"`, B) and `SectionStrength` `order="analysis"` are deprecated too. All go in 1.0.
  (#75)

### Documentation

- The D manual, D1 to D9: architecture, workflow, testing and CI, releases and consumers
  (replacing `docs/RELEASING.md`, now a signpost), a bug log, a feature log and the
  roadmap, and the first decision records (0001 to 0007): the package boundary, the
  frozen reference beams, frame B, the contract versions, strength derivatives with the
  forces fixed, no PyPI or 1.0 for now, and this site. (#77)

## [0.11.0] - 2026-12-04

### Documentation

- A documentation site on GitHub Pages, <https://samhughes-fea.github.io/anisotropic-section-model/>,
  built with Sphinx from `docs/` and the docstrings and organised as the shared
  standard's four manuals, as laminate-constitutive-model's is. This adds the U manual
  (installation, tutorial, how-to guides, axes, conventions, defaults and errors, API
  reference, stability and migration to frame B, limitations), the index pages of R, V
  and D, the D8 tracker written from GitHub Issues (`scripts/tracker.py`), `docs.yml`
  (build with warnings as errors and every cross-reference resolved, docstring
  coverage, link check, deploy from `main`), a `docs` extra, `CITATION.cff` and
  `src/anisotropic_section_model/README.md`. `docs/package_boundary.md` moved to the D
  manual as D10 and stays as a signpost; the README's axes section moved to U4. A few
  property docstrings were reworded so that autodoc reads them. (#70)
- The R manual, R0 to R10: notation and frames, classical thin-wall theory, the coupled
  thin-walled and 2D-meshed section analyses, restrained torsion, generalised beam theory,
  the exact Timoshenko beam, stress recovery and failure exposures, layup derivatives,
  pretwist and taper, and the BeamDyn and windIO tables. Each derives the formulas the
  code evaluates, equation by equation, and names the functions and tests behind them;
  the bibliography is in R0. `SectionAnalysisDerivative` now says its angle derivatives
  are per degree, as they are; the U manual covers the Hashin and Puck derivatives. (#73)
- The V manual, V1 to V7: closed forms, BECAS on the same mesh, the published BECAS and
  VABS results, shell models, the reference beams and BeamDyn, strength and layup
  derivatives, and the worked examples. `scripts/validation.py` measures every check on
  the code being documented, and re-checks the examples from their saved results, and
  writes the tables in `docs/v/measured/`; `docs.yml` runs it before each build and fails
  if an error exceeds its tolerance. Examples write their checks to
  `ASM_EXAMPLES_CHECKS` when it is set. (#76)

### Added

- BECAS run on the same-mesh benchmark (`benchmarks/becas_same_mesh`): BECAS 3.3 under GNU
  Octave on all 23 cases. ASM matches its full 6 x 6 to 1.3e-10 of the diagonal and both
  centres to 4e-12 of the section size on the MH-104-style airfoil, the CAS and CUS box
  beams, the layered composite cylinder and BECAS's own example meshes. BECAS's numbers are
  stored in `becas_reference.json`, so the tests gate the built sections without BECAS;
  BECAS's example inputs are now run from a copy, never in place. (#56)
- Hashin and Puck layup derivatives: `ply_failure.GRADIENT_CRITERIA` now holds all four
  criteria, so `SectionStrength.gradients`, `derivative` and `derivatives` take
  `criteria=("hashin",)` or `("puck",)`, on thin-walled and 2D-meshed checks alike. Their
  mode gaps (a Hashin mode or stress sign, a Puck mode or fracture plane) set
  `CriticalDerivative.gap_mode` and `near_tie`, as the max-stress component gap does.
  `ply_failure.DEFAULT_GRADIENT_CRITERIA` (maximum stress and Tsai-Wu) stays the default,
  so calls that name no criterion give the same results. `exposure_gradients` passes the
  Puck parameters on. Needs laminate-constitutive-model 0.5.0. Section contract 2.4. (#66)
- Example 15, layup derivatives of the strength results: the exact derivative of every
  criterion's critical exposure for a ply angle or thickness on a thin-walled and a
  2D-meshed box, checked against rebuilt sections (34 checks). (#67)

### Changed (breaking)

- **The public frame is the geometry kernel's blade frame B** (implicit-geometry-kernel
  R1, decision 0025): X flapwise towards the suction side, Y edgewise towards the trailing
  edge, Z root to tip, right-handed. Every tool of the suite now reports vectors in B.
  Before, the public frame was the kernel's Cartesian order (x towards the trailing edge,
  y towards the suction side), a reflection of B. For the same physical section:
  - points, centres, forces, displacements and section points swap their first two
    components (`axes.point_from_swapped`);
  - moments, rotations, curvatures, twist rates, `omega`, the bimoment and the warping
    (seventh) entry also change sign; 6 x 6 and 7 x 7 matrices map with
    `axes.from_swapped` (`axes.SWAPPED_TO_B`). Extension-twist and bending-twist terms
    keep their size and flip sign, as pseudo-vectors do;
  - the strain and force names are `axes.STRAINS = (gamma_X, gamma_Y, eps, kappa_X,
    kappa_Y, kappa_Z)` and `axes.FORCES = (F_X, F_Y, N, M_X, M_Y, M_Z)`
    (`axes.SWAPPED_STRAINS` and `SWAPPED_FORCES` keep the old ones);
  - section coordinates passed in (`ThinWalledSection(points, ...)`, `from_segments`,
    `timoshenko_stiffness(reference)`, `mass_matrix(reference)`, `GeneralizedBeam` loads
    and points, `SectionStrength` positions) are read as (X, Y). Meshes (`from_blade_mesh`,
    `SectionMesh`, the kernel's cuts) stay in the kernel's Cartesian order and are
    converted on the way in.
  - `summary()` keys are `EI_XX`, `EI_YY`, `shear_centre_X`, `shear_centre_Y`;
    `shear_flow_basis` returns `open_X` and `open_Y`; `classical` has B keys.
  - `GeneralizedBeam` and `GBTSolution` take and return B quantities (torques and twists
    about +Z); the GBT mode bases stay in the swapped order and say so in their labels.
  - BeamDyn and windIO output is unchanged: B is BeamDyn's frame, so
    `axes.to_beamdyn_frame` only takes the twist off.
  - `beam.DOF_NAMES` and `beam.FORCE_NAMES` use B names. (#61)
- Examples convert where they meet a shell model (`examples/_shared/frames.py`) and draw
  sections with Y across and X up; their checks pass unchanged. (#61)

### Deprecated

- `ThinWalledSection.EI_xx`, `EI_yy` and `EI_xy` keep their old (swapped-order) meaning
  and warn: use `EI_YY` (flapwise, ∫E X²), `EI_XX` (edgewise, ∫E Y²) and `EI_XY`. (#61)
- `axes.MIRROR` and `beamdyn.MIRROR` are `axes.SWAPPED_TO_B` and warn. (#61)

### Changed

- **2D GBT warping releases its hoop membrane force** (`solid.cross_section_modes`): the axial
  strains of the warping (`b'`) and distortion (`a''`) amplitudes now come with a hoop strain,
  uniform across the wall at each wall station, that makes the hoop force zero, with
  `sigma_nn = 0` kept: the thin-walled modes' `N_ss = 0`, with the wall's hoop bending still
  restrained. Golden numbers move on purpose: with Poisson's ratio the warping and
  distortion stiffnesses of membrane-dominated modes drop by up to `1 - nu^2`. The
  torsion-distortion frequency of an aluminium box cantilever, against C3D20R bricks of the
  same mesh, goes from +3.65 % to +1.92 % (12 elements per wall) and from +2.35 % to +0.48 %
  (48 per wall, 4 rows); with `nu = 0` nothing changes. A mesh without stations keeps the
  old behaviour. (#68)

### Added

- `SectionMesh.stations`: the wall station of each element (the elements of one column
  across the wall laminate share it). `SectionMesh.from_thin_walled` and the blade-cut
  meshes (`section_mesh_from_cut`) fill it, and `section_mesh_2d.txt` carries it in an
  optional `[Section_Element_Station]` block. Section contract 2.4. (#68)

### Documentation

- `docs/package_boundary.md` specifies section contract v3.0: every `SectionAnalysis`
  field, derivative, taper and strength face 1d-fem reads, in frame B with a `"B"` frame
  tag, and the signed permutation from its v2 engine form. Not implemented yet. (#69)

## [0.10.0] - 2026-12-04

### Added

- `SectionStrength.influence_derivative(param)` and `stress_derivative(param, forces)`:
  exact derivatives of the recovered ply stresses of a thin-walled check for one ply angle
  or thickness, the section forces held fixed. Every recovery step is differentiated
  (`thin_walled.stress_derivative`), the interlaminar stresses included, and a thickness
  keeps each sampling point at its fraction through its ply. First step of layup
  derivatives of the strength results.
- The same for 2D-meshed checks (`SectionStrength.from_solid`):
  `solid.layup_sensitivity.point_stress_derivative` gives the material-axis stress
  derivative at every quadrature point, which moves with its element for a thickness
  (the mesh's node velocities) and turns with its material axes for an angle.
- `SectionStrength.derivative(param, forces)` and `derivatives(params, forces)`
  (`SectionStrengthDerivative`): the exposures of the smooth criteria
  (`ply_failure.GRADIENT_CRITERIA`: maximum stress and Tsai-Wu) and their exact derivative
  per sampling point, forces held fixed; `critical()` gives the derivative at the most
  exposed point (`CriticalDerivative`) with a `near_tie` flag when another point, criterion
  or max-stress component is within a tolerance. `ply_failure.exposure_gradients` maps a
  `PlyStrength` onto laminate-constitutive-model's `ply_exposure_gradients`, so this needs
  laminate-constitutive-model 0.4.0. `SectionStrength.gradients(forces)` gives the
  exposures and their stress gradients alone, for a beam solver's adjoint
  (`d f_i / d F = influence[i].T @ gradient[i]`). Section contract 2.3.
- `SectionDerivative.beam_strains`: the derivative `(dP0, dP1)` of the Saint-Venant beam
  strains per unit section force, next to `warping_fields`.

## [0.9.0] - 2026-12-03

### Removed

- `SectionAnalysis.from_isotropic(I_x=)`, deprecated since 0.6.0: pass the polar second
  moment as `I_p=` (`TypeError` otherwise). Section contract 2.2 (#58).

### Deprecated

- `thin_walled.ThinWalledSection` and `thin_walled.Wall` are renamed
  `thin_walled.MidlineGeometry` and `thin_walled.MidlineWall`, so the package has one
  `ThinWalledSection` (the top-level one, laminate walls in the public frame). The old
  names still resolve from `thin_walled` and `thin_walled.thin_walled_geometry` with a
  `DeprecationWarning` until 1.0. Section contract 2.2 (no field changes) (#58).
- `thin_wall.BEAMDYN_FROM_ONEDFEM` warns; use `axes.FROM_ENGINE` or `axes.from_engine` (#58).

### Added

- Every `closed_form` result has `I_p = I_y + I_z`, the polar second moment about the
  centroid; `I_x` (`section.txt`'s name for it) is the same number instead of 0 (#59).
- `ThinWalledSection.geometry`: the section's walls as the engine's `MidlineGeometry`,
  next to `ThinWalledSection.analysis` (#58).

### Documentation

- `ThinWalledSection` says what `GJ` and `Ip` are: `Ip` is Benscoter's polar stiffness
  `sum G t b r_n^2` [N m^2] about the shear centre, not the polar second moment `I_p`
  [m^4] of `from_isotropic` (#58).
- Examples 09 and 10 take the solid section's stiffness from `SolidSection` (public
  frame) instead of reordering the engine's with `BEAMDYN_FROM_ONEDFEM`. Results unchanged (#58).

### Fixed

- `closed_form` (golden numbers move on purpose). `i_section_properties` had `I_y` and
  `I_z` swapped: `I_y = int z^2` is now the strong axis, as for `rectangle_properties`.
  `channel_properties` mixed the axes in `I_y` and `I_z` (and left out the flanges'
  parallel-axis term in `I_y`) and put the shear centre between the centroid and the web;
  it now uses the thin-walled mid-line idealisation throughout, with the shear centre
  outside the web at `y_sc = -(e + y_c)`, and matches `ThinWalledSectionAnalysis`.
  `rectangle_properties`' `J_t` used `min * max^3` instead of `max * min^3`, so a
  non-square rectangle's torsion constant was far too large (now within 0.5 % of the
  solid section) (#59).

## [0.8.1] - 2026-12-03

### Changed

- Follows the shared development standard 0.2.1, which lives only in the
  development guidelines: the copy in `docs/conventions/standard/`,
  `.github/repo.yml` and `.github/labels.base.yml` are gone, and `pr-title`,
  `label-sync`, `codeql` and `release` call the shared workflows. Typing levels and
  next steps move from `docs/conventions/TYPING.md` to `[tool.mypy]` in
  `pyproject.toml`. (#54)

- **implicit-geometry-kernel v0.9.7.** Pin the kernel at `v0.9.7` and pass `pitch_axis=` to `BladeGeometry` instead of `pivot_fraction=`, which 0.9.7 deprecates and 0.9.8 removes. (#53)
- Example 03's IEA 15 MW shell models are built on the geometry kernel's curved shell
  mesh (`examples/_shared/iea15mw.py`, shared with shell-fem's examples 24 and 25):
  PreComp sectors are kernel sub-partitions and every skin laminate is laid from the
  mould line with `build_pcomp`, in place of shell-fem's station mesher, which goes in
  shell-fem 0.3.0. The kernel has no flatback trailing-edge web. Results and figures
  regenerated. (#52)
- CI and the README pin implicit-geometry-kernel at the `v0.9.6` release tag instead of
  commit `9c0cccf` (which 0.9.6 contains). (#51)

- Examples 06 and 14 build their shell models from the geometry kernel's curved shell
  mesh (`quadratic_shell_mesh`, `BladeBuilder.from_shell_mesh`) instead of `BladeBuilder`'s
  deprecated station and `from_geometry` meshers. The spar caps are now stacked on the
  skin, as the kernel builds them. Example 06 compares the sections read off the curved
  and flat meshes with the one from the cut (curved: within 0.1 %); example 14 gets the
  same checks and figures, with the solid section within 5 % of the thin-walled one away
  from the junctions (was 3 %: the web strips overlap the thicker cap-and-skin stack).
  Examples 02 and 05 move too, now that `GeneralizedBeam` carries the cap offsets: the
  shell is 0.7 % softer in torsion than the thin-wall models in 02, and 05's shell 6 x 6
  matches within 2 %. Only example 03 (through `_shared/iea15mw.py`) still uses the
  station mesher; it needs the kernel's stepped sub-partitions to move. (#50)
  <!-- blade-numbers: public-inputs, the made-up blades of examples 02, 05, 06 and 14 -->

- The section-from-geometry tests check sections against shell-fem on the kernel's
  curved second-order mesh (`quadratic_shell_mesh`, `BladeBuilder.from_shell_mesh`)
  instead of `BladeBuilder`'s deprecated station mesher. At h = 0.05 m the curved mesh
  matches the direct section to 0.1 %. CI pins the kernel and shell-fem to the commits
  that add the curved mesh. Test-only: no package code changes. (#49)

- CI typechecks the package with a pinned mypy (2.4.1, in the `lint` job) at level 2:
  function bodies are checked even where unannotated (now set in `[tool.mypy]` in `pyproject.toml`).
  Annotations only widen: `TimoshenkoBeam(z_nodes=)` takes any array-like,
  `section_mesh_from_cut` and `compare_cut` take any laminate mapping. No behaviour
  changes, except that a section derivative without warping fields now raises
  `ValueError` where it raised `TypeError`. (#48)

- CI lints with a pinned ruff (`requirements/lint.txt`, syntax errors and pyflakes):
  unused imports and four unused locals removed, and the VABS/BECAS benchmark cases
  import the `SectionMesh` they annotate. Results are unchanged. (#45)
- Follows the shared development standard 0.1.1: the bug form asks for the system
  libraries the package loads (GEOS) and where they came from. (#45)

### Documentation

- `docs/package_boundary.md` lists the section and taper derivatives in the contract
  (`section_derivative`, `solid_section_derivative(taper=)`, `section_taper`,
  `solid_section_taper`), which 1d-fem now uses for tapered 2D sections
  (`[Section_Taper_2D]`). They have been in ASM since 0.5.0, so the contract stays at 2.1.
  (#46)

### Fixed

- `ThinWalledSection.from_blade_mesh` skips elements lying in the section plane (ribs, a
  tip closure) instead of refusing them, so a kernel blade can be cut at its tip. On a
  model of the geometry kernel's shell mesh its walls take the kernel's region names
  (`spar_cap_suction_surface`, `skin_pressure_surface:leading_edge`, ...), not the
  longest element set name, which was a layer label such as `skin_suction_surface:bay_0`. (#50)
- `SectionMesh.from_thin_walled` meshes a wall laminate with an `offset` where its plies
  are, from `offset - h/2` to `offset + h/2` along the wall normal. It centred every
  stack on the mid-line, so a spar cap stacked on a skin sat too far out. (#50)

- `SectionModes` and `GeneralizedBeam` (GBT) build each wall's stiffness about the wall's
  reference line, keeping a laminate's `offset` (B = e A, D = D0 + e^2 A). They took it
  about the laminate's own mid-plane, so a spar cap stacked on a skin was too soft in
  bending and distortion. (#50)

## [0.8.0] - 2026-11-24

### Added

- Ply-thickness sensitivities of 2D blade cuts: `section_mesh_from_cut` now tags each
  element with its laminate ply (`SectionMesh.plies`) and fills `SectionMesh.velocities`
  and `tie_points` (empty: the mesh conforms), as `SectionMesh.from_thin_walled` does, and
  sets `SectionMesh.laminates` (`{laminate_id: WallLaminate}`; library laminates keep
  their ids). Skins stay centred on the skin mid-line, caps stack inward from the skin,
  webs stay centred on their mid-line and their feet slide along the inner face, carrying
  a cap edge that ends under a web with them. `solid_section_derivative` matches meshes
  moved by `h V` to 1e-5 and meshes rebuilt with the thicker ply to 0.5 % on the
  diagonal stiffnesses (`tests/test_solid_section_from_geometry_thickness.py`). No
  contract change: the v2.1 file blocks carry it. `velocities=False` leaves them out
  (they make `section_mesh_2d.txt` several times larger). (#43)

### Changed

- Follows the shared development standard 0.1.0: synced issue forms, PR template,
  labels, `pr-title`, `label-sync`, `codeql` and `release` workflows, and the standard
  in `docs/conventions/standard/`. `release.yml` is now the shared one (it reads
  `.github/repo.yml`; the backfill mode is gone), and new changelog sections use
  `## [X.Y.Z] - YYYY-MM-DD`. Added `AGENTS.md`, `SCOPE.md`, `CONTRIBUTING.md` and
  `.github/labels.yml`. (#41)

## 0.7.0 - 2026-11-24

### Added

- Section-provider contract 2.1 (`SECTION_API_VERSION = (2, 1)`): `section_mesh_2d.txt`
  takes optional `[Section_Node_Velocity]` and `[Section_Tie_Point]` blocks, which
  `write_section_mesh_2d` writes and `parse_section_mesh_2d` reads into
  `SectionMesh.velocities` and `tie_points`. A meshed section written to file keeps its
  ply-thickness derivatives (`solid_section_derivative`) to 1e-12
  (`tests/test_section_mesh_2d_velocities.py`).

## 0.6.1 - 2026-11-24

### Fixed

- `SectionAnalysis.from_isotropic(y_sc=, z_sc=)` now couples shear and twist about the
  given shear centre, where it only recorded it. With the shear strains at the shear
  centre `gamma_xy - z_sc phi`, `gamma_xz + y_sc phi`, the centroid stiffness gets
  `D[3,5] = -z_sc kGA`, `D[4,5] = y_sc kGA` and `D[5,5] = GJ_t + kGA (y_sc^2 + z_sc^2)`.
  A shear force through the shear centre then twists nothing (`from_matrices` recovers
  the centre) and the torsional stiffness about it is still `G J_t`. On a thin-walled
  channel the block matches the thin-walled model's to 1e-9. `classical_stiffness`, the
  mass and the second-order terms do not change; a zero offset gives the old section.
  It reached `main` just after the 0.6.0 tag, so 0.6.0 does not have it (its
  changelog listed it by mistake).

## 0.6.0 - 2026-11-24

### Breaking: section-provider contract 2.0

- `SECTION_API_VERSION` is `(2, 0)`. 1d-fem 1.x with contract 1.0 refuses this release;
  use a 1d-fem that needs 2.0 (`docs/package_boundary.md`).
- `SectionAnalysis` is in the engine frame: every matrix (6 x 6, classical, Benscoter,
  third-order and its rate, second-order terms, GBT stiffness, geometric and Brazier
  tensors) is right-handed, as `ThinWalledSectionAnalysis` and `SolidSectionAnalysis`
  compute it. The kappa_y row and column are no longer negated; a beam code applies its
  own element signs. New field `frame` (always `"engine"`); `with_pretwist` and
  `with_taper` refuse a section with another frame.
- `with_pretwist` uses the right-handed fibre strain `eps + z kappa_y - y kappa_z`, so its
  kappa_y coupling is `+k int E z r^2 dA` (the same physics as before, re-signed).
- Removed: `section_analysis.ELEMENT_SIGN`, `section_analysis.to_element_voigt`,
  `axes.ELEMENT_SIGN`, `axes.to_element`,
  `thin_walled.layup_sensitivity.element_section_derivative` and
  `gbt_alignment.align_gbt_sections`.

### Added

- `thin_walled.layup_sensitivity.section_analysis_derivative(sa, d)` and
  `SectionAnalysisDerivative`: the derivative of a station's section as plain engine-frame
  arrays, with its taper and, new, the classical stiffness (`dC = -C dF_c C`).
- `SectionAnalysis.section_constants` (`SECTION_CONSTANTS`): `A`, `I_y`, `I_z`, `I_p`,
  `J_t`, `Gamma` of an isotropic section, with units; `None` for composite sections.
- `from_isotropic(I_p=...)` names the polar moment; `I_x=` still works with a
  `DeprecationWarning`. `I_p <= 0` now also means `I_y + I_z`.
- `gbt_alignment.align_gbt_pair` is in `__all__`.
- `tests/test_section_contract_v2.py`.

## 0.5.1 - not released (folded into 0.6.0)

### Added

- `tests/test_isotropic_sections.py`: isotropic sections built from geometry agree with
  `SectionAnalysis.from_isotropic` and the closed forms. A solid rectangle (2D builder) and
  a thin-walled tube give the same diagonal stiffness and mass as the given constants; an
  equal-leg angle keeps its bending coupling, its shear centre at the corner and its
  principal moments `a^3 t / 3`, `a^3 t / 12`. 1D-FEM now takes every isotropic
  `section.txt` section from `from_isotropic`. No API or contract change (still 1.0) (#32).

### Changed

- The `from_isotropic` docstring defines `J_t` (Saint-Venant torsion constant, giving the
  torsional stiffness `G J_t`) and `I_x` (polar second moment `I_p` about the centroid,
  giving the rotary inertia `rho I_p`) as separate geometric constants, with units and
  reference axis. It no longer says elements keep their own shear-centre handling (#32).
- CI and the README install implicit-geometry-kernel `v0.9.5` (was `v0.9.3`;
  `v0.9.4` carries 0.9.3 code) (#34).
- CI and the README install implicit-geometry-kernel `v0.9.3` instead of the
  non-release tag `K9` (#31).
- **Releases are made by the `release` workflow.** Merging a release PR titled
  `chore(release): prepare X.Y.Z` creates the annotated `vX.Y.Z` tag and the
  GitHub release; nobody pushes a tag by hand. A hand run can backfill a tag on an
  older commit, which is how `v0.4.0` is made. Rules: `docs/RELEASING.md`.
  `__version__` on `main` is now the next release (0.5.1).

## 0.5.0 - 2026-11-19

### Breaking

- `BeamDynBlade.from_sections(twist=...)` now takes the public twist: right-handed about
  z, the same number as BeamDyn's `initial_twist` and windIO's `outer_shape.twist`. In
  0.4.0 it took the kernel's `SectionCut.twist`, which is its negative, so negate any
  twist you passed (`axes.twist_from_kernel`). `from_geometry` converts the kernel's twist
  itself, so the files it writes are unchanged. `to_beamdyn_frame(matrix, twist)` also
  takes the public twist now.

### Added

- **One axis convention.** A new `axes` module defines the public frame (beam axis z, x to
  the trailing edge, y to the suction side, BeamDyn's strain order, right-handed twist).
  It holds every conversion out of it: the engine (1d-fem) order, the 1d-fem element sign,
  BeamDyn's mirror and the geometry kernel's twist sign. `MIRROR`, `rotation6` and
  `to_beamdyn_frame` now live there and can still be imported from `beamdyn`. New
  `SolidSection`, the 2D finite-element section in the public frame
  (`timoshenko_stiffness(reference)`, `mass_matrix`, centres, `GJ_free`,
  `strain_response`). New `FormulationWriter.from_section`, which takes forces in the
  public order. Section coordinates are the same numbers in both frames.
- **Resal coupling for 2D-meshed sections.** `solid.taper.solid_section_taper` is the taper
  coupling of `thin_walled.taper.section_taper` for a `SectionMesh` (two meshes of the same
  topology a step apart), with the axial modulus of each element. New
  `thin_walled.taper.taper_derivative`, and `section_derivative(..., taper=)` /
  `solid_section_derivative(..., taper=)` return the coupling's layup derivative
  (`SectionDerivative.taper`), which `element_section_derivative` adds.
- **Ply-thickness sensitivities of 2D-meshed sections.** `solid_section_derivative` takes
  `LayupParameter(..., "thickness")`. `SectionMesh.from_thin_walled` records how its nodes
  move with each ply's thickness (`SectionMesh.velocities`, exact: the nodes are affine in
  the thicknesses) and how each tied node was tied (`SectionMesh.tie_points`). The
  derivative carries the motion through the element Jacobians, the tie weights, the
  Saint-Venant and restrained-warping solves (with the moving warping constraint that fixes
  the torsional warping's in-plane rotation), the second-order terms, the axial quadrature
  (`SectionDerivative.axial_positions`) and the mass. Checked against finite differences of
  rebuilt and of moved meshes, and against the thin-walled derivatives.
- **Fix:** `SectionMesh.from_thin_walled` merged coincident nodes by rounding them to a grid,
  so a pair either side of a grid line stayed apart (a loose node at a junction). Nodes now
  merge by distance.
- **Section strength checks.** `SectionStrength` (`section_strength`) recovers the ply
  stresses of a section under its six section forces, thin-walled (the coupled Saint-Venant
  wall strains, ply stresses through each laminate, interlaminar stresses from equilibrium)
  or meshed in 2D (`SolidSectionAnalysis`), and evaluates maximum stress, Tsai-Wu, Hashin and
  Puck at every point, with the critical wall, ply, position, criterion and mode. It solves
  six unit force cases once, so each load case is a matrix product. Example 14 checks it on a
  three-cell blade against a shell model, at cuts whose forces follow from statics: ply
  stresses within 3 % RMS, exposures within 2.2 % away from the clamp and the tip rib, the
  same critical part and criterion at every row, and the solid section within 1 % of the
  thin-walled one away from the web junctions. Running the check along a beam (forces from
  a beam solve, load-case envelopes) is 1d-fem's.
- **Section-provider contract v1.** `SECTION_API_VERSION = (1, 0)` versions what a beam code
  (1d-fem) takes from `SectionAnalysis`; `docs/package_boundary.md` spells it out, and
  `tests/test_package_boundary.py` keeps span-wise solvers out of the package.
- **Sections from 6 x 6 tables.** `SectionAnalysis.from_matrices(stiffness, mass, frame=)`
  takes a section given only as its stiffness and rigid-section mass, in the engine, public
  or BeamDyn frame, and finds the shear and tension centres the stiffness implies. On a
  coupled, off-centre composite box it reproduces the thin-walled `SectionAnalysis`.
- **`gbt_alignment.align_gbt_pair`** turns one section's GBT bases to a reference section's;
  `align_gbt_sections`, the walk over a beam's elements, is kept for contract v1 and goes in
  v2 (the walk is the beam code's).
- **Reference beams frozen.** `TimoshenkoBeam`, `RestrainedTorsionBeam` and
  `GeneralizedBeam` stay as exact checks of a section and get no new features.
- **Scope:** ASM covers one cross-section at a time. Beam solves along the span (tapered
  beams, beam-level sensitivities, modal analysis, spanwise strength) belong to 1d-fem, which
  uses these sections; see `docs/package_boundary.md`.

## 0.4.0 - 2026-11-19

- **Worked example suite.** Four new examples: isotropic sections against the closed forms,
  thin-wall and solid (08); CAS and CUS composite box beams, thin-wall against the solid
  section and a shell cantilever (09); coupled torsion, GJ against GJ_free with a shell
  cantilever with a free and a held tip (10); the solid section against every BECAS and VABS
  validation case (11). Every example now ends with self-checks against its references
  (`examples/_shared/checks.py`) and fails if one drifts: `tests/test_examples.py` re-checks
  the committed results and CI's new `examples` job solves each example from scratch.
  `run_all.py` takes example numbers and `--reuse`. The index is reorganised as a reading
  path. Examples 02 and 05 have their numbers refreshed for the coupled-torsion change.
- **BeamDyn and windIO export.** `BeamDynBlade.from_geometry` sweeps a `BladeGeometry`
  (one `ThinWalledSection.from_geometry` cut per station; laminates can be a function of
  z) and `from_sections` takes sections you have. `write` gives a complete BeamDyn deck,
  the primary file (one member through the stations' pitch-axis points, initial twist,
  solver options) and the blade file (6 × 6 stiffness and mass per station, damping),
  for OpenFAST 5 or, with `version=4`, OpenFAST 3 and 4. `to_windio` / `write_windio`
  give the windIO 2.0 `reference_axis`, `twist` and `elastic_properties`. `read`,
  `read_blade` and `from_windio` read them back. Matrices are about the pitch axis in
  the chord-aligned frame, in BeamDyn's axes (mirrored from the geometry kernel's), and
  the twist takes BeamDyn's sign. New `ThinWalledSection.mass_matrix(reference)`.
  Checked against files the package did not write and in BeamDyn itself
  (OpenFAST 4.1.2 and 5.0.0) against `TimoshenkoBeam`; example 07. New `windio` extra
  (PyYAML).
- **Same-mesh BECAS benchmark** (`benchmarks/becas_same_mesh`, gated by
  `tests/test_benchmark_becas_same_mesh.py`). A reader and writer of BECAS's 2D input
  (`becas_io`) puts ASM and BECAS on identical meshes. On BECAS's own validation meshes ASM
  matches the full 6 x 6 and both centres of the BECAS and VABS outputs shipped with them to
  1e-9 or better (S2, S3, C1, C2, C3 at E1/E2 up to 1e5, C4 layered cylinder), and the user
  guide's three-cell T1 to T3 tables to their printed digits. Adds an MH-104-style two-web
  section, CAS and CUS box beams and a layered composite cylinder, written to BECAS input; the
  BECAS runs on them are pending a MATLAB or Octave runtime. Records stale result files and
  mislabelled tables found in BECAS's examples and guide.
- **VABS and BECAS benchmark** for the solid section (`benchmarks/vabs_becas`, gated by
  `tests/test_benchmark_vabs_becas.py`). On the BECAS user guide's own 10 x 10 mesh of its
  squares (isotropic, two-material, orthotropic at 0, 22.5 and 90 degrees) ASM reproduces
  every published term to the printed digits, couplings included; converged, it matches the
  closed forms and sits about 0.85 % below BECAS's coarse-mesh shear and torsion values. The
  BECAS tube and half tube agree to 0.15 % (centres included), the Chen et al. aluminium tube
  to 0.02 % (VABS's GJ is 2 % above the exact value, which ASM matches), and the Yu et al.
  multi-layer composite pipe to 0.2 % on all nine VABS terms, extension-twist and
  shear-bending couplings included. `RESULTS.md` has the tables.
- Solid section: a bilinear `Q4` element, to run the BECAS user guide's meshes, and
  `solid.structured` (`structured_mesh`, `rectangle_patch`, `arc_patch`): conforming mapped
  meshes of rectangles and annular sectors in `Q4`, `Q8` or `T6`, with plies that follow
  curved walls.
- **Torsion from the coupled section analysis.** `ThinWalledSection.omega`, `S_warping`
  and `Ip` now come from `section.analysis` (its torsional warping and Benscoter
  stiffness), like `GJ` and `EGamma` already did; the classical values move to
  `section.classical`. `vlasov_stiffness` gains the couplings of the warping gradient
  with the six beam strains. The new `GJ_free` is the torsional stiffness with every
  other section force zero (1 / F[5, 5] about the shear centre).
  `RestrainedTorsionBeam.from_section` takes `other_strains="free"` (the default,
  `GJ_free`) or `"held"` (`GJ`, the old behaviour). Balanced walls are unchanged to
  about 1e-4. On a box with one off-axis layup ([30]4, extension-twist coupled),
  `GJ_free` is 0.44 GJ, and a shell model of the box twists within 3 % of it
  (`tests/test_coupled_torsion.py`); the old `from_section` was about 2.2 times too stiff.
  GBT's classical torsional warping mode follows the coupled `omega`.
- `FormulationWriter` returns warping, shear flow and wall strains at section, wall,
  Gauss and ply levels of a `ThinWalledSectionAnalysis`, and writes one CSV per level
  (`to_csv`). Warping is force-independent; strains, shear flow and ply stresses are
  for the given section forces.
- Solid 2D section at root and cap stations. `solid.compare_cut` and
  `compare_thick_stations` run the 2D finite-element 6 x 6 beside the
  thin-walled 6 x 6 of the same cut and report the difference. A published
  matrix is compared only when the caller supplies held named terms (or a
  `K6` already in `STRAINS` order); missing fields stay `absent`. No VABS
  or BECAS gate is added.
- Principal axes of the full section. `SectionAnalysis`, `ThinWalledSectionAnalysis`
  and `SolidSectionAnalysis` export `principal_angle` and `principal_moments` from
  the mass second moments about the mass centre, the same pair `reduced_section_from_integrals`
  already gave on the reduced section. `principal_axes_from_moments` and
  `principal_axes_from_mass` are the shared helpers. No VABS or BECAS gate is added.
- CI and the install notes pin implicit-geometry-kernel to tag K9
  (`d3f6c4fb74bff47131fd3dcbabb1228c3eea6b0b`). The package still does not
  import the kernel.
- `reduced_section_from_integrals` accepts geometric integrals (area, centroid,
  second moments, including a cap offset already in those moments) and returns
  the elastic centre, shear centre, principal axes, mass centre and warping
  constant. It does not import the geometry kernel or read a wall graph. For a
  homogeneous section the three centres are the centroid and the warping
  constant is zero.

## 0.3.0 - 2026-11-11

- Tests, README and example 06 use implicit-geometry-kernel 0.9.1: full layout codes
  (`"2D-F-LC-0R"`) and `pivot_fraction`. CI installs the v0.9.1 tag and `libgeos-dev`.
- **Eccentric walls.** `WallLaminate` takes an `offset` (mid-plane above the wall's
  reference line) and its `A`, `B`, `D` are about that line. `WallLaminate.from_laminate`
  keeps a laminate's offset instead of refusing it.
- `ThinWalledSection.from_geometry` and `thin_walled_from_cut` keep a spar cap bonded to a
  skin on the skin mid-surface, where the kernel now puts it, with the stacked laminate
  offset by half the cap thickness inward. On the example 20 section EA, EI and GJ are
  within 0.5 % of before; the shear centre moves from 5.9 mm to 4.5 mm (the solid section
  gives 5.2 mm on a 2 mm mesh).
- `ThinWalledSection.from_blade_mesh` leaves walls on the mesh nodes and keeps laminate
  offsets as eccentricity (it moved the nodes by the offset before). The classical
  closed-form values place each wall's membrane stiffness at its mid-plane.
- CI and the install notes pin laminate-constitutive-model v0.3.0 (was a commit on its main).
- Example 03 reads the IEA 15 MW sections from the private blade data
  (`examples/_shared/private_data.py`) and runs its box spar part alone without it.
  `examples/_shared/data/` (the section data and its WISDEM script) is removed, and the
  published 6 × 6 is no longer stored in `data/results.json`.

## 0.2.0 - 2026-11-05

- **One section engine.** `ThinWalledSection` keeps its API but takes `EA`, `EI_*`,
  `GJ`, the centroid and shear centre, `EGamma`, `timoshenko_stiffness` and
  `vlasov_stiffness` from the coupled `thin_walled.ThinWalledSectionAnalysis` of its
  walls (`section.analysis`), with every coupling of unbalanced walls. Results for
  balanced, symmetric walls are unchanged to about 1e-4 (the coupled analysis also
  counts the walls' own bending); unbalanced walls change by up to about 15%. The
  classical values stay available as `section.classical`,
  `classical_timoshenko_stiffness()` and `classical_summary()`, and the shear flows,
  warping function and Benscoter quantities used by `RestrainedTorsionBeam` and
  `GeneralizedBeam` are still the classical ones. `wall_bending` maps onto the
  analysis' `hoop` option.
- README section on the two axis conventions and the BeamDyn conversion
  (`BEAMDYN_FROM_ONEDFEM`).
- **laminate-constitutive-model plugs into the moved section code.** `ply_failure` now
  evaluates its criteria with LCM's array exposures (`ply_exposures`, new in LCM after
  0.2.0); results match 1d-fem's own implementation to 1e-12 (`tests/test_lcm_adapters.py`).
  `PlyStrength` keeps its defaults (`S13 = S12`, `S23 = R_TT`, `F_star = -1/2`) and gains
  `from_strength_properties`; `F_star` must now lie strictly inside (-1, 1).
  `WallLaminate.from_laminate`, `PlyMaterial.from_elastic` / `from_material_card` and
  `SolidMaterial.from_elastic` / `from_material_card` take LCM laminates and materials
  (the transverse shear order is swapped from LCM's `[gamma_yz, gamma_xz]`).
- CI and the install notes pin laminate-constitutive-model to the commit that adds the
  exposures, until it is tagged.
- **1d-fem's section code moves here** (step 6 of the split), with its git history:
  `thin_walled/` (wall laminates and condensed wall laws, Saint-Venant and Benscoter
  analysis, GBT modes, ply stress recovery, layup derivatives, taper), `solid/` (2D
  finite-element sections), `section_analysis`, `ply_failure`, `gbt_alignment`,
  `closed_form` and `geometry_to_properties`, and their tests. 1d-fem's job-file
  reader and beam-element recovery stay in 1d-fem. The moved code keeps 1d-fem's beam
  axis x and strain order; it is folded into the existing API in a later step.
- SciPy is now a required dependency (the GBT and 2D section solves use it).
- CI and the install notes pin laminate-constitutive-model v0.2.0 and shell-fem v0.1.0.
- Depends on [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model)
  (`Laminate`, `integrate_abd`) instead of composite-laminate-model, which was split
  into that package and [shell-fem](https://github.com/samhughes-fea/shell-fem).
  The tests and examples build their shell meshes with `shell_fem`.
- `tests/test_import_boundary.py` checks that the package imports only NumPy and (#104).
  laminate-constitutive-model.

## 0.1.0 (unreleased)

- Split out of a private predecessor repository
  with its history. Its examples 27 to 32 are examples 01 to 06 here.
- `ThinWalledSection`: Saint-Venant shear flows and GJ in any number of cells, the
  warping function, shear centre and EΓ, and the Timoshenko 6 × 6 and Timoshenko-Vlasov
  7 × 7 from thin-wall theory; built from wall segments, a shell blade mesh
  (`from_blade_mesh`) or a cut of the implicit geometry (`from_geometry`).
- `RestrainedTorsionBeam`: Benscoter and Vlasov torsion with the bimoment.
- `GeneralizedBeam` and `SectionModes`: generalised beam theory with warping, shear lag,
  distortion, ribs and extensible walls.
- `TimoshenkoBeam`: exact Timoshenko and Euler-Bernoulli beam elements from a 6 × 6 or
  4 × 4 section stiffness.
- Imports from the laminate model are limited to `Laminate` and `integrate_abd`.
