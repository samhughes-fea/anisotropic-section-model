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
   strengths are LCM's, and `PlyMaterial` and `Ply` gave way to LCM's classes
   (removed in 0.22.0). The per-material criterion settings, the 3D constants from ply
   constants and the wall rotation are LCM's too (`MaterialStrength`,
   `ElasticProperties3D.from_ply_constants`, `ply_axes_3d` / `bond_matrix_3d`), so
   `PlyStrength` and `solid.bond_matrix` went too (0.22.0). 1d-fem uses the LCM classes.
2. The suite boundary's small items. Done: explicit wall laminates (the region and kind
   fallback was removed in 0.22.0), the engine frame called A in the manual, the
   ply-angle map from the kernel's laminate frame named and tested against the kernel's
   frames, a tapered `SolidSection`'s node rates taken in B, `SCOPE.md` matching the
   suite boundary. Left: `section_taper_from_geometry` cuts two stations until the kernel
   gives exact span rates of a cut (its gap G33).
3. Thin-walled: shear-deformable (Reissner–Mindlin) walls, opt-in first. Example 40 shows
   why: Kirchhoff walls overstate a cored box's distortion modes by 12 % to over four times.
   Done for the cross-section modes (`gbt_wall_theory="mindlin"`, R5 §3.5, with the
   sandwich shear stiffness from laminate-constitutive-model): a sandwich ring within 4 %.
   Done for the 6 × 6: the standard section moves in its own plane
   ([0010](../decisions/0010-deformable-thin-walled-section.md), R2 section 3.10), its walls still
   Kirchhoff plates, so a sandwich section's shear stiffness is still too high.
   Left: that core shear, and the corner of two sandwich walls (a joint flexibility; the box's lowest mode stays
   up to 80 % stiff). The layup derivatives of Mindlin modes are in (B3.5, R8 §3.19).
4. Thin-walled: pretwist and curvature solved in the section. Done:
   `ThinWalledSectionAnalysis(initial_curvature=)` (R12 section 8), with a ring that lets the
   walls move in the section plane, within 4 % of the solid section on homogeneous walls and
   with its torsional softening of twisted closed cells and von Kármán's factor. Left: a
   Mindlin ring for sandwich walls, ply-level terms of `±45°` stacks, and the wall strains
   and GBT matrices of a curved thin-walled section. Its layup derivatives are in (B3.5,
   R8 §3.17).
5. Thermal and hygral section loads and residual ply stresses, last. Done for thin-walled
   sections: `ThinWalledSection.hygrothermal` (R14), free beam strains, thermal section forces
   and residual wall and ply stresses, within 0.03 % of a shell box. Done for 2D-meshed
   sections too: `SolidSection.hygrothermal`, with the 3D cure and free-edge stresses a
   beam never sees. Both take any free strain laminate-constitutive-model gives: the
   expansion tensor with shear terms, per-ply profiles through the thickness and
   eigenstrains (R14 section 3b). The decaying part is in too: end zones from the spectrum
   and load vectors on a mode basis (R14 section 3c). The section contract carries them from
   3.7 (`SectionAnalysis.hygrothermal`, D10). Curved and twisted sections are in (R14
   section 3d), and so are loads varying along the beam on 2D sections (R14 section 3e).
   Tapered 2D sections and the layup derivatives of the thermal results on both engines
   followed (B3, R8 §3.11 and §3.18). Next: 1d-fem's loads along the span.

The generalised section model: a basis of section fields that a 1d-fem element carries with
strains `[q', q]`, so no mode is slaved or split to fit the beam. The contract fields are
specified in [D10](D10_package_boundary.md) (planned mode basis). In order: the basis-to-matrices
step on today's bases (beam, thin and solid GBT) so 1d-fem can build its element; the exact
decaying spectrum of the solid section and the spectral basis cut from it; second-order terms,
Brazier terms and the alignment between stations; then lateral, body and thermal loads on the
basis. Each step ships as a contract minor with its 1d-fem pair. The checks along the span run
in 1d-fem; the reference beams stay frozen ([0002](../decisions/0002-reference-beams-frozen.md)).
The exact spectrum (P1) is in: `solid.SectionSpectrum` ([R13](../r/R13_section_spectrum.md),
example 48, #197), for prismatic sections; curved and twisted sections come with P6.
P3 is in: `gbt_decay_rates` and `benscoter_decay_rates` match each beam basis's
restrained modes with the exact spectrum (R13 section 6a, example 49, #212).
P4 is in: `solid.SectionLoads` gives the load-dependent solutions for skin pressure,
self-weight and centrifugal loads (R15, example 50, #218).
P2a (contract 3.5, the beam and solid GBT bases, #202) and P2b are in: the `"spectral"`
basis cut from the exact spectrum, whose kept modes the beam reproduces exactly
(R5 section 3.6, example 51, #225). Second-order and Brazier terms (P2c) come after the
general rate-dependent operator (P6). P6 starts in the solid engine on the rates ASM takes
today (the kernel's station hand-off follows): P6a solves curvature, twist and taper
together (R12 section 6a); P6b gives the exact spectrum of curved and twisted sections
(R13 section 6b); P6c the loads on them (R15 section 6a); P6d the mode bases of curved and
twisted sections (R5 section 3.7, contract 3.6); P6e the spectrum of tapered sections, the
frozen station with each eigenvalue's rate along the beam (R13 section 6c), then its first
order in the taper (fibre tilt, drift and the amplitude's transport, R13 section 6d); P6f
the loads on tapered sections, to first order (R15 section 6b). The parity plan's A2
finishes P6 without refusals: thermal loads on curved and twisted sections (R14 section
3d) first, then the free beam on tapered sections (R14 section 3f; their end zone waits
for a cleaner reference), mode bases with their rates along the beam (R5 section 3.8, contract
3.13), GBT modes of tapered sections (R5 section 3.9, contract 3.15), Benscoter stresses on tapered
sections (R4 section 5), and a
coverage test over the grid (`tests/test_coverage_grid.py`: every output of the solid
engine on straight, curved, twisted and tapered sections and their combinations, failing on
any refusal it does not list). Thermal loads varying along curved and tapered beams (R14
section 3g) and the tapered end zone (R14 section 3h, the tapered station's own modes)
followed. Its list holds one exclusion: solid GBT matrices of curved sections, which Sam chose to keep refused
because GBT's kinematics over-stiffen a curved beam (R5 section 3.10). Layup derivatives on
curved and tapered sections are B3; the thin-walled engine on the same operator is phase 3.

Phase 2 (B1 dynamics, B2 drops and free edges, B3 derivatives) started 2026-12-16. B3's
first part takes the solid engine's layup derivatives from one derivative of its operator
(`solid.operator_derivative`, R8 section 3.9): the 6 x 6, mass, Benscoter, second-order
terms and ply stresses now have exact derivatives on curved, twisted and tapered sections
(first and second order), checked by a derivative grid in `tests/test_coverage_grid.py`.
The damping matrix (every geometry), the thermal free beam and superposed thermal exposures
(untapered sections) followed (R8 sections 3.10 and 3.11). B3.3's first part added the
beam and spectral mode bases, the spectrum, lateral loads on every geometry, tapered thermal
loads and end zones (R8 sections 3.12 to 3.15), and its second part the solid-GBT basis,
prestress-load geometric stiffness and a tapered spectrum's first-order terms, so the
derivative grid refuses no cell. B3.4 puts them in the contract (3.17):
`section_analysis_derivative` carries the mode basis' and named thermal loads' derivatives
on every geometry, for 1d-fem's F6; worked example 59 checks it on a tapered blade cut
and found SM-020. B3.5 gives the thin-walled engine's outputs their derivatives from its
own operators: curved and twisted sections through the ring model's tangent solve, the free
beam and a check's superposed thermal ply stresses, and GBT modes with Mindlin walls (with
laminate-constitutive-model's `transverse_shear_derivatives`), R8 sections 3.17 to 3.19.
The rest of the thin engine's catch-up (its own curved wall strains, GBT and thermal terms,
and their derivatives) is phase 3's T4.

Phase 3 (the thin-walled engine to parity with the solid one, T1 to T4) started 2026-12-25:
shear-deformable walls, opt-in, on the solid engine's own operators. Its first step (T1.1)
puts what the solver knows of a section's unknowns behind one interface
(`solid.node_map.NodeMap`), with every solid result unchanged. T1.2 adds the walls as a mesh for
the solid engine's solver (`solid.WallMesh`, [0011](../decisions/0011-shear-deformable-walls.md),
R2 section 3.12): straight sections' 6 x 6, mass, restrained warping, ply stresses and the
section contract, with every other output refused by name until its step. T1.3 part 1 adds
curved and twisted sections and the free strains and residual stresses of thermal and moisture
loads. T1.4 adds the static spectrum and the mode bases, and a mode basis in the thin-walled
contract (`SectionAnalysis.from_thin_walled(mode_basis=)`, v3.22). T2 adds loads distributed along
the beam, thermal end zones and the strength checks that superpose them. A corner term
(`WallMesh.from_thin_walled(corners="straining")`, R2 section 3.13) lets the angle between two walls
change as their plies strain, by laminate theory in a gradual turn and from a small 2D problem
of the corner in a sharp one. T3.1 adds curved elements (`curves=`, R2 section 3.14). T1.3 part 2 adds the 6 x 6 and stresses of tapered
sections, whose walls and corners may turn along the beam (R2 section 3.15). `junctions="faces"` ends the walls at each other's faces
(R2 section 3.16), as the Kirchhoff walls' option does. The default stays rigid
until the exit test ([V15](../v/V15_shear_deformable_walls.md)), which the walls did not pass on 2026-12-29. A joint of three walls takes its law from a small 2D
section as a sharp corner does (R2 section 3.17). The walls take the 2D mesh's general materials: loss factors, steered
and tilted fibres, any 6 x 6 stiffness, and a second-order taper (R2 section 3.19). Tapered walls take
thermal and moisture loads, loads along the beam and decaying modes (R2 section 3.20). Spin, prestress and the geometric terms of a mode basis
are those of the 2D mesh (R2 section 3.21). Layup derivatives are differences of walls drawn anew (R8 section 3.21).
Corners and joints of sandwich walls follow the 2D section with `corners="straining"` (R2 section 3.13). Open: webs with a face on one side of
the core with rigid corners (D6 SM-040; named in a warning), tapered sandwich walls with straining corners (D6 SM-045), and tapered sections with `junctions="faces"`.

```{mermaid}
flowchart TB
    IN["Section mesh and ply laws, one station"]
    SP["Spectrum (P1)<br/>λ = 0: Saint-Venant 6 × 6<br/>λ ≠ 0: decaying modes"]
    GB["Generalised basis (P2)<br/>central + slow decaying modes<br/>GBT matrices, mass, second order"]
    PS["Particular solutions (P4, P5)<br/>lateral loads, body forces<br/>thermal, hygral, residual"]
    GBT["Thin and solid GBT (P3)<br/>fixed bases, checked"]
    SC["Section contract<br/>optional fields, minor version"]
    FEM["1d-fem (span side)<br/>mode-basis and GBT elements; static, eigen, buckling"]
    IN --> SP
    IN --> GB
    IN --> PS
    SP --> GB
    PS --> GB
    SP -. checks .-> GBT
    GB --> SC
    SC --> FEM
```

*Figure D9.1. The generalised section model: three section-level layers, one contract. One 2D
section problem feeds every mode ASM delivers. The spectrum is the reference for everything
below it: the generalised basis is cut from it, and today's two GBTs are checked against it.
P6 (curved, twisted and tapered sections) and P7 (wall-level end effects, a check only)
extend the same layers.*

Curved thin walls are planned on the shear-deformable wall elements (phase 3, T3.1;
[0011](../decisions/0011-shear-deformable-walls.md)). Until then sections are drawn with at
least 5 straight walls per radian of turn: example 40 has the polygon within 1 % there.

The GBT signature curve and the corotational GBT element's local modes are 1d-fem's.

The parity plan's A1 is done in the solid engine: general anisotropic materials (21
constants, laminate-constitutive-model's `AnisotropicProperties3D`), a third orientation
angle (the ply's tilt out of the wall plane, R3.1) and fibres on the helical skin of a
twisted section (R12 section 6). Exact fibre angles of a blade cut wait on the geometry
kernel (its fibre-angle item, KG6), until then `section_mesh_from_cut` leaves the tilt at
zero; the VABS same-mesh check is C2, and the thin engine's version is phase 3 (T4).

The parity plan's A5 is done in the solid engine: the taper solved to second order
(`taper_order=2`, R9 section 3.6), with the nodes' accelerations from the geometry kernel's
second span rates (`RunRates.shape_second`, kernel plan CR10c). It is opt-in: it pays on
layered and sandwich walls (8.5 % of the taper's effect down to 3e-4 on a soft core), while
on a thin box in torsion the first order is already within 0.5 % of a 3D body. Reading the
kernel's rates into a blade cut's mesh nodes waits on a mesher that keeps each node's run
and arc parameter; until then the caller maps them.

Phase 2 of the parity plan has started. B1 (section dynamics, gap G15, roadmap P8) part 1
is in the solid engine: the geometric stiffness of a mode basis under any prestress, per
unit section force and per named load such as the centrifugal one, and the mass split by
displacement direction, from which a beam code forms the spin softening and Coriolis
matrices for any rotor axis (R17, contract 3.16). Part 2 adds the section's spectrum at a
frequency, its cut-on frequencies and the frequency limit of a basis (R17 sections 3.6 and
3.7, contract 3.18). Part 3 adds the spectrum of a spinning, prestressed section with the
Coriolis coupling and its forward and backward whirl, checked on a spinning ring against
ring theory and Bryan's split (R17 section 3.8, no contract change). The check against a
prestressed, spinning shell box waits for shell-fem's prestressed modal solve (shell-fem
roadmap R8, its #140).
The parity plan's phase 4 brings the documentation site up to date. Its first half, the solid
engine, is done: the recipes of [U8](../u/U8_solid_how_to.md), the derivations of R3 section 3.5 and
R9 section 3.8, and the limits of U7 and the R manual. Of the second half the thin-walled recipes and the
choice between the engines ([U9](../u/U9_thin_walled_how_to.md)), the way through the thin-walled
derivations ([R](../r/index.md#thin-walled-sections-in-reading-order)) and every public name in the
[API reference](../api/index.md) are done. The thin-walled limits wait for the choice of the default walls.
1d-fem's rotating-frame element moves to these fields in its own package (F8). P2c's full
geometric tensor builds on the same operator (`prestress_stiffness`).

The parity plan's B2 (P7 with gap G12) is under way in the solid engine. B2a is done:
singular fields at free edges and ply corners (`solid.corner`, R18), with intensities and
the stress averaged over a distance for strength. B2b part 1 solves ply drops, web ends and
core ramps as jumps between two section meshes by matching the two sides' full decaying
spectra, with the dropped side built from the other's mesh (`solid.jump`, R18 section 3.5).
B2b part 2 adds the steady energy release rate of a delaminating dropped ply, the ply-end
corner's intensities and a web end (R18 sections 3.6 and 3.7). The jump stays exact and
dense, so its cost grows as the cube of the nodes: a local body closed by the slowest modes
was tried for blade-size meshes and was slower (R18 section 3.5). B2c part 1 carries layup
changes along the span (steered plies, graded materials) as a rate of each point's stiffness
beside the node velocities, through every tapered output (R18 section 3.8). B2c part 2
carries the modes of a turning point, where two branches of a tapered spectrum meet, as a
group with matrix rates and transport (R13 section 6f), which completes B2. A blade cut needs in-plane grading toward ply ends and free edges, which the kernel's section
mesher does not have yet.

The external checks C1 to C4 are run as one campaign ([V13](../v/V13_code_coverage.md), #376): C1
(BECAS), C3 (OpenSG, now with stresses, thermal loads, failure and shell walls) and C4 (ANBA4) are
done, and whole beams in CalculiX are added ([V11](../v/V11_solid_beams_3d.md)), with Abaqus
still to run. C2
(VABS) has its adapter and a published run ([V12](../v/V12_vabs.md)) and waits for a licence.
Whole shell models are added too: shell-fem's reference cases R1 to R7
([V14](../v/V14_shell_reference_cases.md)).

## Later

- **Typing.** Raise `thin_walled`, then `solid`, then the top-level modules to typing level
  3 (`pyproject.toml`).

## Not planned

- PyPI and version 1.0, for now ([0006](../decisions/0006-no-pypi-no-1-0-yet.md)).
- Anything along the span: beam elements, solves, load cases, aggregation of exposures over
  stations ([0001](../decisions/0001-package-boundary.md)).
- New features in the reference beams ([0002](../decisions/0002-reference-beams-frozen.md)).
