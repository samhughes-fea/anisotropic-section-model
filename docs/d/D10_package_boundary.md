# D10 · Package boundary and the section contract

ASM (anisotropic-section-model) answers *what is this cross-section?* 1d-fem answers
*what does the beam do?* A function belongs in ASM only if it can be written for one
section, with no span coordinate, element connectivity or mesh of the beam.

| ASM: one section at a station | 1d-fem: along the span |
|---|---|
| 6 × 6 Timoshenko stiffness, 4 × 4 classical, rigid-section mass | elements, shape functions, kinematics |
| shear, tension and mass centres; second-order terms (polar, Wagner) | Ke, Kg, Fe integration at its Gauss points |
| warping (Benscoter), third-order and GBT section matrices | assembly, supports, loads |
| station modifiers: pretwist rate, curvature (Winkler), taper (Resal) coupling | static, nonlinear, eigen, buckling, harmonic, transient solves |
| stress recovery, ply stresses, failure exposures (`SectionStrength`) | ply checks along the beam and load-case envelopes (`ply_strength.txt`) |
| layup derivatives of the section (`dD`, `dM`) and of its ply stresses and exposures at fixed section forces (`SectionStrength.derivative`) | adjoint sensitivities of beam responses; how section forces change with the layup; aggregating exposure derivatives over points, stations and load cases |
| builders: walls + laminates, 2D meshes, geometry-kernel cuts, isotropic constants, 6 × 6 tables (`from_matrices`) | job input: `section.txt`, `element_section.txt`, `section_matrix.txt`, `section_taper.txt` ... |
| BeamDyn / windIO export of section tables at stations | blade models from a loft |

ASM is the single source of section properties for every blade section, isotropic ones,
sections with asymmetric (geometric) couplings and sections with anisotropic material
couplings alike. ASM never imports 1d-fem.

## The contract

1d-fem reads sections through `onedfem.sections` (the *section provider*). What it takes
from each `section_analysis.SectionAnalysis` is the contract, versioned as
`SECTION_API_VERSION = (major, minor)`. A new optional field is a minor bump; renaming,
re-signing or reshaping one is a major bump. 1d-fem refuses a provider whose major version
differs. Worked example 45 builds one section by each builder and checks what the contract
promises: the same section from every route, the centres a 6 × 6 implies, the reference
axis and twist, and the refusals of a re-signed copy.

### v3.27 (unreleased): a pretwist coupling with the warping solved

Theory in [R9](../r/R9_pretwist_taper.md) section 3.10. New optional fields on `SectionAnalysis`:

- `pretwist_rate`: `dK/dk_Z` (6 x 6, symmetric) at zero pretwist, in B on `axes.STRAINS` about the origin, `k_Z` about `+Z`,
  in the units of `stiffness` times m/rad. Built by `from_solid(pretwist_rate=True)` (two more solves), `None` otherwise, and
  always `None` on a thin-walled section.
- `taper_in_fixed_axes`: the argument `with_pretwist` was given when it applied the rate.
- `pretwist_softening`: `b` [m²] in $GJ/(1 + b k^2)$, the fall of the torsional stiffness of the section solved with a small
  twist, which `with_pretwist` leaves out. It warns where `b k^2` is above 0.05.

`with_pretwist(rate, taper_in_fixed_axes=None)` uses the rate where the section has one. A section without one gives the same
numbers as before. What a beam code has to know:

- The term in the square of the rate, on the twist diagonal, is an estimate (R9.17) and not `k^2 int E r^4 dA`: 1/7 of it on a square
  bar, 1/3.4 on a 2:1 rectangle, all of it on thin open walls. It is not the coupling's ratio, nor its square. Do not rebuild it from
  `pretwist_rate`; take it from `with_pretwist`.

- The rate has shear rows, which a taper from cuts in fixed axes partly holds already. Pass `taper_in_fixed_axes=True` with such
  a taper, `False` with one from cuts that turn with the section or with none. Left out, a section with both warns.
- With Benscoter data, GBT matrices, a mode basis, thermal loads or damping it raises: the rate of their rows is not derived. A
  2D section always has Benscoter data unless it is built with `from_solid(pretwist_rate=True, benscoter=False)`.
- Do not convert `pretwist_rate` to other axes and back in part: a code that maps a section field by field leaves it in B, where
  `with_pretwist` reads it.
- **Layup derivatives** ([R8](../r/R8_layup_derivatives.md) section 3.22). `solid_section_derivative(pretwist_rate=True)` fills
  `pretwist_rate` on the `SectionDerivative` and on the `section_analysis_derivative`, whose
  `with_pretwist(sa, rate, taper_in_fixed_axes)` is the derivative of `sa.with_pretwist(rate, taper_in_fixed_axes)`. The
  pretwisted section is no longer linear in the section, so a code that fills a copy of it with derivative matrices and
  pretwists that copy must use this method for a section that carries a `pretwist_rate`; the copy would add the section's own rate.

### v3.25 (0.25.0): the surface a thicker ply keeps in place

Theory in [R8](../r/R8_layup_derivatives.md) section 2 (A1). `LayupParameter` takes one more optional
field:

- `fixed_surface`: `"mid-plane"` (the default: the laminate's offset is held, as before), `"top"`
  or `"bottom"`. A blade's skins and caps keep `"top"`, their outer face on the outer mould line.

`ThinWalledSection.fixed_surfaces` and `GeometrySection.fixed_surfaces` give each laminate's, and
`SectionMesh.from_thin_walled(fixed_surfaces=)` the node velocities that go with it. Derivatives
of parameters that do not name a surface are unchanged, and no field of the derivative changes
shape. A solver that keeps a laminate's offset as a number should hold it with the default, and
move it by minus half the thickness change with `"top"`.

### v3.24 (0.25.0): GBT fields at an element's ends

Theory in [R5](../r/R5_gbt.md) section 3.17. New optional field on `SectionAnalysis`:

- `gbt_ends`: the GBT fields of a thin-walled section at the two ends of its beam element
  (`gbt_alignment.GBTFields`), for `align_gbt_pair` only and opaque to a beam code, like
  `gbt_moments`. `None` on a section meshed in 2D.

A beam code calls `align_gbt_pair` as before and needs no change. Two things it may have relied on:

- The turns `Rw` and `Rm` re-scale the fields as well, so they are not orthogonal: a load of the old
  basis is turned by `mass_transform(...).T`, and an old amplitude is `Rm.T` times the new one, but
  `Rm.T` is not the inverse of `Rm`.
- `signatures=` is not used where both sections carry `gbt_ends`. `gbt_moments` has 120 columns
  (was 30).

A beam code that gives a section more warping fields (rows of zeros after its Saint-Venant ones)
leaves `gbt_ends` as it is.

### v3.23 (0.23.0): a tapered section's mode basis for one basis per element

Theory in [R5](../r/R5_gbt.md) section 3.16. `SectionAnalysis.from_solid` takes one more keyword
argument for a section solved with `taper_rates`:

- `mode_basis_description`: `"carried"` (the default, the basis of 3.13, a local description
  about its station) or `"rebuilt"`, for a beam code that takes one section per element and
  continues them with `align_mode_basis`. It needs a `mode_basis`.

New optional fields on `ModeBasis`:

- `description`: which of the two it is.
- `fields_rate`: the rate along the beam of the station's own fields, for stress recovery
  (`None` on a carried or a prismatic basis).

On a rebuilt basis `stiffness`, `damping`, `loads`, `geometric`, `load_geometric`,
`geometric_tensor` and `brazier` keep their shapes and rows `[q'; q]`, so an element reads
them as a prismatic section's; `stiffness_rate`, `mass_rate`, `mass_blocks_rate` and `reach`
are `None` and `load_rates` is empty. Layup derivatives of a rebuilt basis are not built:
`section_analysis_derivative` differentiates the carried one.

### v3.22 (0.22.0): a mode basis on thin-walled sections

Theory in [R2](../r/R2_coupled_thin_walled.md) section 3.12. `SectionAnalysis.from_thin_walled`
takes two more keyword arguments, as `from_solid` has them:

- `mode_basis`: `"beam"` or `"spectral"`. Fills `mode_basis`, and `mode_basis.loads` with the
  `hygrothermal` loads.
- `mode_basis_modes`: the number of decaying modes of the `"spectral"` basis.

No field is added, renamed or reshaped, and without `mode_basis` nothing changes. With it the
whole section is solved on shear-deformable walls, so its 6 x 6, mass and free strains are
those the basis holds. There is no third-order data then, and GBT matrices cannot be asked
for with it. 1d-fem's mode-basis element reads the section as it reads a 2D one.

### v3.21 (0.22.0): GBT sections that change shape along the beam

Theory in [R5](../r/R5_gbt.md) section 3.12. `SectionAnalysis.from_thin_walled` takes two more
optional arguments, given together, for a section with distortional modes, or with `gbt=True` alone (from #600):

- `gbt_neighbours`: the thin-walled analyses of the same walls at `-2, -1, +1, +2` steps along
  the beam, in the same fixed axes, for the section in the middle.
- `gbt_step`: the distance between them, half the length of the beam element that takes the
  section.

No field is added, renamed or reshaped: `gbt_stiffness`, `stiffness`, `benscoter_stiffness`
and `third_order_stiffness` hold the change of shape, in the same strain order, and `tapered`
is true, so `with_taper` refuses the section. 1d-fem picks each element's stations and aligns
the sections along the beam as before (`align_gbt_pair`).

### v3.20 (0.22.0): continuing a mode basis from station to station

P2c of the response-mode plan, part 2; theory in [R5](../r/R5_gbt.md) section 3.11. Every
`mode_basis` carries one more optional field, and the contract gains a pair function:

- `moments` (n, 63): each field's signature, the moments of its displacement (engine
  components `x, y, z`) against the monomials of degree up to 5 in the section coordinates
  scaled to its bounding box. Rows follow the amplitudes; the columns stay in the engine
  components in either frame.
- `mode_basis_alignment.align_mode_basis(reference, section)`: takes two `SectionAnalysis`
  objects carrying a `mode_basis` (or two `ModeBasis` objects) in the same frame with the
  same number of fields, and returns `section` with its non-rigid fields turned to continue
  `reference`'s, and `{"R", "transform", "match"}` (`q_new = transform q`). The first six
  fields stay. 1d-fem walks its elements and calls it per pair, as for `align_gbt_pair`.
  A `match` below `MIN_MATCH` is logged.

### v3.19 (0.22.0): general prestress and Brazier terms of the mode basis

P2c of the response-mode plan, part 1; theory in [R17](../r/R17_section_dynamics.md)
section 3.9. Two more optional fields of `mode_basis`, both `None` unless asked for
(`SectionAnalysis.from_solid(mode_basis_geometric_tensor=True, mode_basis_brazier=True)`),
in frame B:

- `geometric_tensor` (2n, 2n, 2n): `T[i]` is the geometric stiffness of the unit state `i`
  of `[q'; q]`. A prebuckling state `E = [q0'; q0]` in this basis adds
  `1/2 [q'; q]^T (sum_i E_i T[i]) [q'; q]` to the energy per unit length
  (`mode_basis.prestress_stiffness(state=E)`). Give a state's stresses once: as section
  forces through `geometric`, or as amplitudes through this tensor. Its first index maps
  with the amplitudes.
- `brazier` `(T, Q)`: `T` (n - 6, 2, 2n) and `Q` (n - 6, n - 6, 2, 2) over the non-rigid
  fields, the curvature index `(kappa_X, kappa_Y)`; under curvatures `kappa` and non-rigid
  amplitudes `a` the energy per unit length gains
  `a_k kappa_c T[k, c] E + 1/2 Q[k, l, c, d] a_k a_l kappa_c kappa_d`
  (`mode_basis.brazier_energy`), as `gbt_brazier` does for the GBT modes.

On a tapered section both are the station's values. A beam code gates on the fields, not
on the minor number.

### v3.18 (0.22.0): frequency limits of the mode basis

B1 of the parity plan, part 2; theory in [R17](../r/R17_section_dynamics.md) section 3.7.
Every `mode_basis` of a section with mass carries two more optional fields, frame free:

- `cut_on` (k,): the section's lowest cut-on frequencies [rad/s], ascending, at least one
  more than the basis can hold; the plane rigid motions' zeros left out.
- `frequency_limit` [rad/s]: the first of `cut_on` the basis misses. A beam code warns when
  a modal or transient run goes past it: a section deformation then travels along the beam
  that the basis cannot carry. `ModeBasis.basis_cut_on()` gives the basis' own.

Both are `None` for a section without mass. The decay of the kept modes at a frequency,
for the span mesh check, comes from `SectionSpectrum(omega=)` on the section.

### v3.17 (0.22.0): derivatives of the mode basis and thermal loads

B3.4 of the parity plan; theory in [R8](../r/R8_layup_derivatives.md) section 3.16.
`solid.layup_sensitivity.solid_section_derivative(an, param, ..., mode_basis=, mode_basis_modes=,
hygrothermal=, mode_basis_geometric=, prestress_loads=)` takes the same arguments as
`SectionAnalysis.from_solid` and fills two new optional fields of `SectionDerivative`, which
`section_analysis_derivative` passes on as new optional fields of `SectionAnalysisDerivative`,
in frame B:

- `mode_basis`: a `solid.mode_basis_derivative.ModeBasisDerivative` of the station's
  `mode_basis`, field for field (`stiffness`, `mass`, `mass_blocks`, `damping`, `loads`,
  `geometric`, `load_geometric`, and on a tapered section `stiffness_rate`, `mass_rate`,
  `load_rates`, `mass_blocks_rate`), on the same rows. The spectral and solid-GBT bases'
  derivatives are in the transport gauge of their spans (R8 section 3.12): a beam on the
  basis has the same response for any basis of the span, so its responses' derivatives are
  exact, but the derivative of one field is not that of a rebuilt basis' same-numbered field.
- `hygrothermal[name]`: a `SectionHygrothermal` of the derivatives of the load's
  `free_strains` and `forces`.

Both are `None` unless asked for; a derivative whose basis or load names differ from the
section's is refused. A section solved with `initial_curvature` or `taper_rates` needs no
split taper: its 6 × 6 already holds the taper, and every field's derivative is exact on
straight, curved, twisted and tapered sections (first and second order), checked against
differences of rebuilt sections in the coverage grid. `SECTION_API_VERSION = (3, 17)`
(renumbered to the next free minor on merge).

### v3.16 (0.22.0): section dynamics of the mode basis

B1 of the parity plan, part 1; theory in [R17](../r/R17_section_dynamics.md).
`SectionAnalysis.from_solid(mode_basis=..., mode_basis_geometric=True, prestress_loads={name: SectionLoad})`
fills new optional fields of `mode_basis`, all in frame B on the rows of
`mode_basis.stiffness` (`[q'; q]`) or `mode_basis.mass` (`q`):

- `geometric` (6, 2n, 2n): the geometric stiffness per unit section force, the force index
  in the order of the 6 × 6 forces. A beam code adds
  `1/2 [q'; q]^T (sum_i F_i geometric[i]) [q'; q]` per unit length with the section forces
  of its prestress state (each slice symmetric).
- `load_geometric[name]` (2n, 2n): the same for a load's own stresses at zero section force
  (R15), per unit amplitude of the load as built; a centrifugal load built at `omega = 1`
  gives the term per `Omega^2`, linear in the station's radius.
- `mass_blocks` (3, 3, n, n), always filled: the mass split by displacement direction, the
  direction indices B's `X, Y, Z`. `ModeBasis.spin_softening(omega, axis)` and
  `gyroscopic(omega, axis)` give the rotating frame's terms for a rotor axis given as a
  rotation vector in B (in the turning frame on a curved section); `sum_k J_kk = mass`.
- `mass_blocks_rate`: on a tapered section, the rate of `mass_blocks` along the beam.
  `geometric` and `load_geometric` are the tapered station's values (no rates).

`SectionAnalysis.mass_blocks()` gives the same (3, 3, 6, 6) blocks for the six rigid motions
of any section. On the continuum these terms replace a rigid-section beam's lumped point
masses and its rotation-load stiffness. `SECTION_API_VERSION = (3, 16)`.

### v3.15 (0.22.0): GBT matrices of tapered sections

A2 of the parity plan; theory in [R5](../r/R5_gbt.md) section 3.9.
`SectionAnalysis.from_solid(gbt_modes=...)` takes a section solved with `taper_rates`
(straight; curved GBT sections are still refused). The GBT matrices are the tapered
station's on the station's fields, and two new optional fields give their rates along the
beam at fixed material point, in the same rows and frame: `gbt_stiffness_rate` and
`gbt_mass_rate` (B, per metre; `None` on a section not solved with `taper_rates`). A GBT
beam on `K + (x - x_s) K_x` meets the first-order tapered equation; the station's matrices
alone do not, so a provider that uses them should use the rates too.
`SECTION_API_VERSION = (3, 15)`.

### v3.14 (0.22.0): station modifiers applied once

New optional field `SectionAnalysis.pretwist`: the rate (rad/m about `+Z`, B) that
`with_pretwist` added, `None` if it was not applied. `with_pretwist` refuses a section that
carries it, and `with_taper` refuses a section that is already `tapered`: a second call added
the coupling again (twice the taper's 6 x 6; for the pretwist the coupling of the summed rate
plus a spurious $2 k_1 k_2 \int E r^4\,dA$ in the twist stiffness), the same defect
`with_curvature` refuses since v3.11 (D6 SA-002). Apply each modifier once, with the total
rate or taper, to the uncorrected section. A provider that applies a modifier to a fresh
copy per element, as 1d-fem does, is unaffected.

`SECTION_API_VERSION = (3, 14)`. The minor 3.12 was held for this change while it was open
and is not used: 3.13 merged first.

### v3.13 (0.22.0): mode bases of tapered sections

For 1d-fem's E3 (A2 of the parity plan; theory in [R5](../r/R5_gbt.md) section 3.8).
`SectionAnalysis.from_solid(mode_basis=)` takes a section solved with `taper_rates`,
straight or curved. The basis keeps the station's fields, nodal values that follow the
material points along the beam, so the six plane-section motions about the B origin and the
supports mean what they did, at the station; its `stiffness` and `mass` are the tapered
station's (fibre tilt and drift in). New optional fields on `ModeBasis`, `None` (or empty)
on a prismatic section:

- `stiffness_rate` (2n × 2n) and `mass_rate` (n × n): the rates along the beam at fixed
  material point, about the solved station, per unit length of the reference axis, in the
  basis' frame. A beam on `K(x) = K + (x - x_s) K_x` meets the first-order tapered
  equation (R13 section 6d); with the rates left out it is the frozen station.
- `load_rates`: the rate of each of `loads` (the free strain follows the material).
- `reach`: `|K| / |K_x|` (2-norms) [m], the length over which the first-order change
  stays small; an element further from the station than a fraction of it should use
  another station.

Away from the station a rigid rotation held by constant `q` strains through the drift
(the material description); the rates carry that. `SECTION_API_VERSION = (3, 13)`.

### v3.11 (0.22.0): curvature as a station modifier

`SectionAnalysis.with_curvature(k_X, k_Y)` (frame B, 1/m about `X` and `Y`) adds the
Winkler–Bach correction of the axial and bending block ([R9](../r/R9_pretwist_taper.md)
section 3.7) to every stiffness carrying those strains, the mode basis included, as
`with_pretwist` adds the helical-fibre coupling. It moves this section integral from 1d-fem
(`section_curvature.with_curvature`, its `precurvature.txt` `[winkler] 1`) into ASM, bit for
bit, so 1d-fem passes the element's rates and integrates nothing over the section (#235,
step 1). It refuses a section solved with `initial_curvature` `k_X` or `k_Y`, a section in
another frame, and a centre of curvature inside the section. Sections that ASM can solve on
the curved beam (`initial_curvature`) stay the better route; the entry point that picks the
method per section kind is the rest of #235.

New optional field `SectionAnalysis.curvature`: the `(k_X, k_Y)` that `with_curvature`
added, `None` if it was not applied; `with_curvature` refuses a section that carries it (a
second call would add the correction again), and a section that carries thermal loads or a
damping matrix (as `with_pretwist` and `with_taper` do). The corrected section's
`tension_centre` is that of its corrected 6 × 6; the shear centre does not move.

`SECTION_API_VERSION = (3, 11)`. The minor 3.8 was held for this change while it was open
and is not used: 3.9 and 3.10 merged first.

### v3.10 (0.22.0): ply failure over superposed stresses

For 1d-fem's F5 (superposed strength) (gap G13, #273; theory in
[R7](../r/R7_stress_recovery_failure.md) section 3.10). All optional, on `SectionStrength`;
no `SectionAnalysis` field changes:

- `SectionStrength.from_thin_walled(..., loads={name: load})` and
  `from_solid(..., loads={name: load}, mode_basis=basis)`. A load is a thermal, moisture or
  residual load (anything `hygrothermal` takes, or its response; the same names and
  linearity as `SectionAnalysis.hygrothermal`), or on a 2D section a distributed
  `solid.SectionLoad` (pressure, body force, gravity, centrifugal). The thin-walled engine
  refuses distributed loads.
- `load_influence[name]` (m, 6): ply stresses at unit amplitude and zero section force, so
  `stress = influence @ F + sum_k a_k load_influence[k]` with `F` the section force the beam
  carries in B about the origin (`F = stiffness @ (psi - a psi_T)` for a thermal load).
  `load_names`, `load_kinds` (`"hygrothermal"` or `"distributed"`).
- `evaluate`, `stresses` and `gradients` take `loads={name: amplitude}`;
  `d f_i / d a_k = load_influence[k][i] @ gradient[i]`. `SectionStrengthResult` gains
  `loads` and `modes`.
- Mode-basis beams: `mode_influence` (m, 6, 2n) on `[q'; q]` in the basis' frame (B for
  `SectionAnalysis.mode_basis`), from the new `ModeBasis.fields` (nodal fields, not a
  contract field). `evaluate(None, modes=z, loads={name: a})` adds each thermal load's
  `eigenstress[name]` (`-C eps_T`); a distributed load is refused there (the amplitudes
  hold it), and `forces` and `modes` are exclusive (`result.forces` is NaN).
- Layup derivatives (`influence_derivative`, `derivative`) stay Saint-Venant only.
- `SECTION_API_VERSION = (3, 10)`.

### v3.9 (0.22.0): the section damping matrix

Parity package A4 (issue #278; theory in [R16](../r/R16_section_damping.md)).

- New optional field `SectionAnalysis.damping`: the section loss stiffness (6 × 6) on
  `axes.STRAINS` / `axes.FORCES` in B, about the origin like `stiffness`. Under a harmonic
  beam strain the section forces are `(stiffness + i damping) @ psi`; for viscous
  stiffness-proportional damping at circular frequency `omega` a beam code uses
  `damping / omega`. With a mode basis, `mode_basis.damping` is the loss stiffness on
  `[q', q]`, mapped with the basis like its stiffness.
- Filled by `from_solid` when a material of the mesh carries loss factors (LCM's
  `MaterialCard.damping`, through `SolidMaterial.damping`); `None` otherwise and from every
  other builder (the thin-walled engine has none yet).
- Exact on straight, curved and twisted, and tapered sections (the section is solved with
  complex moduli). `with_pretwist` and `with_taper` refuse a section that carries it.
- `SECTION_API_VERSION = (3, 9)`.

### v3.7 (0.22.0): thermal, moisture and residual loads

Agreed with 1d-fem on 2026-12-13 for its E4 (thermal loads) and F5 (superposed strength)
(step 6.3, #258; theory in [R14](../r/R14_hygrothermal_sections.md)):

- New optional field `SectionAnalysis.hygrothermal`, a dict from a load's name to a
  `section_analysis.SectionHygrothermal` with `free_strains` (`psi_T`, on `axes.STRAINS`) and
  `forces` (`F_T = stiffness @ psi_T`, on `axes.FORCES`), both 6-vectors in B about the
  origin. The beam law under the load is `F = stiffness @ (psi - psi_T)`, so an element's
  load is the initial-strain vector of `F_T`. Built on request by
  `from_thin_walled(analysis, hygrothermal={name: load})` and `from_solid(..., hygrothermal=...)`,
  where a load is anything the engine's `hygrothermal` takes (a `HygrothermalState`, per-wall
  or per-material states, an LCM `ThroughThicknessProfile`, a `LinearSectionField` or a
  callable). `None` when no load is asked for.
- With `from_solid(mode_basis=..., hygrothermal=...)`, `mode_basis.loads[name]` is the same
  load's vector on `[q', q]` (R14.10), mapped with the basis like its stiffness. It is the
  eigenstress on the basis' fields, so on the plane-section rows it is larger than `forces`
  where the basis lacks the section's in-plane (Poisson) relaxation.
- All of these are linear in the load state (constant expansion coefficients), so a beam
  code may scale a named load by a spanwise amplitude exactly. Load variation along the
  span is the beam code's.
- Stress recovery under a load stays a per-station call into ASM
  (`SaintVenantRecovery.at(hygrothermal=)`, the solid `point_stresses(hygrothermal=)`).
- A section solved with `taper_rates` carries its free beam's `psi_T` and `F_T`, first
  order in the taper (R14 section 3f), and from 3.13 its mode basis carries the load
  vectors with their rates along the beam (`load_rates`). A section solved with
  `initial_curvature` carries them (R14 section 3d, #274): its `psi_T`, `F_T` and
  mode-basis load vectors are the curved section's own. `with_pretwist` and `with_taper`
  refuse a section that carries loads, because those first-order modifiers would change
  `psi_T`; solve the section with `initial_curvature` instead.
- `SECTION_API_VERSION = (3, 7)`.

### v3.6 (0.22.0): mode bases of curved and twisted sections

Agreed with 1d-fem on 2026-12-12 for its general element on curved and twisted blades (P6d,
#244; theory in [R5](../r/R5_gbt.md) section 3.7). `SectionAnalysis.from_solid(analysis,
mode_basis=...)` no longer refuses a section solved with `initial_curvature`:

- The amplitudes `q` are components in the section's turning frame and `q'` their
  derivative along the reference axis in that frame. The frame's turning is inside the
  basis' `stiffness` (its `B` and `C` blocks), so a beam on these matrices runs on a straight
  parametric axis (arc length) and must not turn its fields again, nor add a precurvature or
  element frames of its own on the same element.
- New optional field `ModeBasis.rates`: the rates in the basis' frame, in B the
  `initial_curvature` `(k_X, k_Y, k_Z)`, zero when straight. `mapped` turns them with the
  rotation amplitudes (`L[3:, 3:]`), so B and engine stay consistent; `beam_strain_map`
  (engine frame) adds `k x u` and `k x theta`.
- Loads, supports and results on such a beam are in turning-frame components; turning them
  to a global frame integrates the frame from `rates` (1d-fem's post-processing).
- `SECTION_API_VERSION = (3, 6)`.

### v3.5 (0.21.0): the mode basis

Serves 1d-fem's planned general mode-basis element ([R23 there](https://github.com/samhughes-fea/1d-fem/blob/main/docs/r/R23_generalised_mode_beam.md)),
whose nodes carry the amplitudes `q` of any basis of section fields with strains `[q', q]`,
so the generalised section model reaches the beam without slaving or splitting a mode
(#195). Today's `gbt_*` fields stay as they are, for today's GBT element. Theory in
[R5](../r/R5_gbt.md) section 3.6.

On ASM's 2D mesh the section displacement is `U(z) = Phi q(z)`. The strain is
`B_s U + B_z U'`, so the energy per unit length is a quadratic form in `[q', q]` with
`A = Phi^T K_zz Phi`, `B = Phi^T K_zs Phi`, `C = Phi^T K_ss Phi`, and the projected equation
`(lambda^2 A + lambda (B - B^T) - C) c = 0` has exactly the `lambda` of the section
eigenvectors the basis spans.

Shipped in 3.5:

- `SectionAnalysis.mode_basis` (optional, `None` by default), a `solid.mode_basis.ModeBasis`,
  built on request by `SectionAnalysis.from_solid(analysis, mode_basis="beam" | "solid_gbt",
  mode_basis_modes=m)`:

| Field | Shape | Meaning |
|---|---|---|
| `kind` | str | `"beam"` (plane-section motions and the Saint-Venant warping `W0`, `W1`), `"solid_gbt"` (`SolidCrossSectionModes`' fields with nothing slaved, plus a Poisson companion per axial field) |
| `n` | int | number of fields; the first six are the plane-section motions |
| `stiffness` | `(2n, 2n)` | `[[A, B], [B^T, C]]` on `[q', q]`, symmetric |
| `mass` | `(n, n)` | `Phi^T M Phi` on `q` |
| `labels` | `n` `ModeLabel`s | per field: kind, taxonomy, axial fraction of its mass norm, source basis; `lambda`, decay length, wavelength and partner (`None` until the spectral basis) |
| `support_rows(kind)` | `(k, n)` | rows `R` with `R q = 0` for `"clamp"` (all of `q`), `"warping_free"` (the six plane-section motions), `"diaphragm"` (the in-plane shape held, rigid in-plane motion free) and `"fork"` (all in-plane motion held) |

- Frame B: the first six amplitudes are on `axes.DISPLACEMENTS` (`D6` of the engine's
  `[u, v, w, theta_x, theta_y, theta_z]`, on both `q'` and `q`); the other amplitudes are
  scalars and unchanged.
- `with_pretwist` and `with_taper` add their couplings to `stiffness` through the
  plane-section motions, as they do to the 6 x 6.
- A section solved with `taper_rates` refuses a mode basis for now; a curved or twisted
  one has it from 3.6 (below).
- `SECTION_API_VERSION = (3, 5)`.

The basis has three properties that are part of the contract:

1. **The first six fields are the plane-section motions** about the reference axis, and every
   other field is mass-orthogonal to them (area-orthogonal on a section without mass); the
   others are mass-orthonormal among themselves.
2. **It is closed under reversing `z`**: it holds both partners of each `+/- lambda` pair, or
   their span, so an end effect from either end is represented. (The 3.5 bases hold no
   decaying eigenvectors; the property binds the spectral basis.)
3. **Complex pairs enter as real and imaginary parts**, mass-orthonormal among the fields
   after the first six.

Still planned, each as an optional field in a later minor: the spectral basis (`kind`
`"spectral"`, with `lambda` and decay lengths in the labels), `geometric` (`(2n, 2n, 2n)`,
`S(E) = geometric @ E` on `[q', q]`), `brazier` (`(T, Q)` on every field after the first
six), `recovery(q_prime, q)` (stresses, ply stresses and exposures),
`gbt_alignment.align_mode_basis(a, b)` returning `T_ab` (`(n_b, n_a)`, the mass-weighted
projection of `a`'s fields on `b`'s, for nodes shared by elements on two stations), then
load vectors for lateral loads and body forces (P4) and thermal resultants (P5), and a
thin-walled basis.

### v3.4 (ASM 0.16.0)

Sections solved on a tapered beam ([R9](../r/R9_pretwist_taper.md) section 3.5):

- `solid.SolidSectionAnalysis(mesh, taper_rates=)` (and `SolidSection`) solves the section to
  first order in the taper, from `dr/dx` of every mesh node; `SolidSectionAnalysis.between`
  takes two meshes of the same topology a distance apart. The rates are numbers at one
  station; 1d-fem keeps the change of the section along the span.
- `SectionAnalysis.taper_solved` (optional, default `False`): the 6 x 6 already carries the
  taper, so `with_taper` refuses it. GBT matrices, layup derivatives and stresses from
  Benscoter strains of a tapered section are refused for now; its Benscoter stiffness is the
  prismatic one with the tapered 6 x 6.
- `SECTION_API_VERSION = (3, 4)`.

### v3.3 (ASM 0.15.0)

Sections solved on a curved and twisted beam ([R12](../r/R12_initial_curvature.md)):

- `solid.SolidSectionAnalysis(mesh, initial_curvature=(k_X, k_Y, k_Z))` (and `SolidSection`)
  solves the section with the rates at which the frame turns along the beam, in B: prebend
  and sweep curvatures about `X` and `Y`, and the pretwist rate `k_Z` about `+Z`. The rates
  are numbers at one station; 1d-fem works them out and keeps the frame's turning in its
  element geometry.
- `SectionAnalysis.initial_curvature` (optional): those rates, or `None` for a straight
  section. `with_pretwist` refuses a section with `k_Z` set, so the pretwist is not counted
  twice; GBT matrices and layup derivatives of a curved section are refused for now.
- `SECTION_API_VERSION = (3, 3)`.

### v3.2 (ASM 0.14.0)

Blade cuts meshed in 2D, with their thin-walled taper:

- `SectionTaper.ply_rates` (optional): `{(laminate_id, ply, kind): row}`, the derivative
  of the coupling (as `as_row`) per unit ply angle (degree) or thickness (metre), in the ply
  numbering of a 2D mesh. A blade cut's thin-walled taper is split by wall stack (`parts`:
  a cap on a skin is one stack), while its 2D mesh (`section_mesh_from_cut`) tags plies by
  layer, so the two numberings differ.
- `thin_walled.taper.section_taper_from_geometry(..., ply_laminates=)` takes the mesh's
  `laminates` (the same laminate objects the cut's layers use) and fills `ply_rates`: each
  layer ply's rate is `sum_s dA_s / dp parts[s]` over the stacks that hold it.
- `taper_derivative`, so `solid_section_derivative(taper=)`, takes the parameter's rate when
  `ply_rates` is set.
- `SECTION_API_VERSION = (3, 2)`. 1d-fem writes the rates to `section_taper.txt` and reads
  them back.

### v3.1 (ASM 0.13.0)

One optional argument, for 2D sections whose taper is split by laminate:

- `solid.layup_sensitivity.solid_section_derivative(..., laminates=)` takes
  `{laminate_id: WallLaminate}` (the laminates the mesh's ply tags name) and fills
  `SectionDerivative.wall_axial`, the derivative of the parameter's laminate's axial wall
  stiffness. With it, `section_analysis_derivative` differentiates a 2D section carrying a
  thin-walled taper split by laminate (`SectionTaper.parts`, as
  `thin_walled.taper.section_taper_from_geometry` gives) exactly as it does a thin-walled
  one: the taper's derivative is `wall_axial` times the laminate's share. Without
  `laminates`, `wall_axial` is 0 as before.
- `SECTION_API_VERSION = (3, 1)`. A 1d-fem that needs the argument sets `SECTION_API = (3, 1)`.

### v3.0 (0.12.0, with a 1d-fem pair)

1d-fem needs the matching release (`SECTION_API = (3, 0)`); it refuses a 2.x provider and
a 2.x 1d-fem refuses this one.

Since #61 every public result of ASM is in the geometry kernel's blade frame B
(`axes`): `X` flapwise to the suction side, `Y` edgewise to the trailing edge, `Z` root
to tip, BeamDyn's order. The section contract is the last face still in the engine
frame. v3.0 moves it to B, so a beam code reads the same frame as every other tool of the
suite, and ASM's engine frame becomes internal to its solvers.

- `SectionAnalysis.frame` is `"B"`. Every matrix, point and dictionary below is in B.
  ASM's station modifiers and contract functions take and give B sections and refuse any
  other tag.
- `SECTION_API_VERSION = (3, 0)`. 1d-fem sets `SECTION_API = (3, 0)` and refuses 2.x.
- 1d-fem converts **once**, where it reads a section: its element frame is ASM's v2 engine
  frame with `kappa_y` re-signed, so `onedfem.sections.to_element_section` becomes the one
  signed permutation from B to the element frame (and `to_engine_section` its inverse,
  back to B). The maps are signed permutations, so they are exact: 1d-fem's goldens
  should not move; any that do may change only by sign or order.
- The `thin_walled` and `solid` solver objects (`ThinWalledSectionAnalysis`,
  `SolidSectionAnalysis`, `SaintVenantRecovery`, `CrossSectionModes`, `MidlineGeometry`,
  `SectionMesh`, `T_RATE`) stay in the engine frame and are not part of v3: they are the
  solvers' own inputs and outputs, read for stress recovery along the beam.

**Maps.** Engine section axes `(y, z)` are B's `(Y, X)` and the engine beam axis `x` is B's
`Z`. Because that relabelling is a reflection, pseudo-vectors (moments, rotations,
curvatures, twist) also change sign. Writing an engine quantity with a lower-case suffix:

| Name | B from engine |
| --- | --- |
| `T6`: strains, forces (`axes.from_engine`) | `[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z] = [gamma_xz, gamma_xy, eps, -kappa_z, -kappa_y, -phi]`; forces `[F_X, F_Y, N, M_X, M_Y, M_Z] = [V_z, V_y, N, -M_z, -M_y, -T]` |
| `T4`: classical strains | `[eps, kappa_X, kappa_Y, kappa_Z] = [eps, -kappa_z, -kappa_y, -phi]` (B's `CLASSICAL_INDEX = (2, 3, 4, 5)`) |
| `D6`: displacements and rotations | `[u_X, u_Y, u_Z, theta_X, theta_Y, theta_Z] = [u_z, u_y, u_x, -theta_z, -theta_y, -theta_x]` |
| `P`: section points | `(X, Y) = (z, y)` |
| `W`: warping amplitudes | Benscoter `[d, psi']` both change sign (`psi` multiplies the warping function, which changes sign with the twist; `d = psi - kappa_Z`) |
| `C2`: third-order strains | `[chi_X, chi_Y] = [chi_z, chi_y]` (shear-strain rates: no sign) |
| `G7`: second-order terms | `[N, S_X, S_Y, W, V_X, V_Y, Q_r] = [N, S_z, S_y, W, V_z, V_y, Q_r]` with `S_X = int sigma X`, `S_Y = int sigma Y`, `V_X = int q t_X`, `V_Y = int q t_Y` (no signs: `W` and `Q_r` are scalars) |
| GBT amplitudes | unchanged: warping and distortional modes are fields on the section, kept in the solvers' order and labelled so |

A matrix on strains maps as `T K T^T`; a vector as `T v`.

**Fields of `SectionAnalysis`.**

| Field | v2 (engine) | v3 (B) | Map |
| --- | --- | --- | --- |
| `frame` | `"engine"` | `"B"` | |
| `stiffness` | 6 x 6 on engine strains | 6 x 6 on `axes.STRAINS` | `T6` |
| `classical_stiffness` | 4 x 4 on `[eps, kappa_y, kappa_z, phi]` | 4 x 4 on `[eps, kappa_X, kappa_Y, kappa_Z]` | `T4` |
| `euler_bernoulli_D()` | classical on rows `(0, 1, 2, 5)` | classical on rows `(2, 3, 4, 5)` | `T6` |
| `shear_centre`, `tension_centre` | `(y, z)` | `(X, Y)` | `P` |
| `mass` | `m`, `y_m`, `z_m`, `I_yy` = int rho z^2, `I_zz` = int rho y^2, `I_yz`, `I_p` | `m`, `X_m`, `Y_m`, `I_XX` = int rho Y^2, `I_YY` = int rho X^2, `I_XY` = int rho X Y, `I_p` (kg m, about the origin) | `X_m = z_m`, `Y_m = y_m`, `I_XX = I_zz`, `I_YY = I_yy`, `I_XY = I_yz` |
| `mass_matrix()` | engine form, on engine displacements | `axes.mass_matrix` form (BeamDyn), on `axes.DISPLACEMENTS` | `D6` |
| `section_constants` | `A`, `I_y` = int z^2, `I_z` = int y^2, `I_p`, `J_t`, `Gamma` | `A`, `I_XX` = int Y^2, `I_YY` = int X^2, `I_p`, `J_t`, `Gamma` | `I_XX = I_z`, `I_YY = I_y` |
| `warping_stiffness`, `warping_inertia` | `E Gamma`; kg m^3 | unchanged | scalars, even in the warping |
| `benscoter_stiffness` | 8 x 8 on `[6 engine, d, psi']` | 8 x 8 on `[axes.STRAINS, d, psi']` | `T6` plus `W` |
| `third_order_stiffness` | 8 x 8 on `[6 engine, chi_y, chi_z]` | 8 x 8 on `[axes.STRAINS, chi_X, chi_Y]` | `T6` plus `C2` |
| `third_order_rate` | 2 x 6: `[gamma_xy', gamma_xz'] = R psi6` | 2 x 6: `[gamma_X', gamma_Y'] = R psi6` | rows `C2`, columns `T6` |
| `geometric_terms` | 7 x 6 | 7 x 6 | rows `G7`, columns `T6` |
| `benscoter_geometric_terms` | 7 x 2 on `[d, psi']` | 7 x 2 | rows `G7`, columns `W` |
| `third_order_geometric_terms` | 7 x 2 on `[chi_y, chi_z]` | 7 x 2 on `[chi_X, chi_Y]` | rows `G7`, columns `C2` |
| `axial_points` | m x 3 `[y, z, E dA]` | m x 3 `[X, Y, E dA]` | `P` |
| `gbt_stiffness` | `[psi6, b', b, a'', a', a]` | same, `psi6` in B | `T6` on the first six |
| `gbt_mass` | `[u, v, w, theta_x, theta_y, theta_z, b, a, a']` | same, the first six on `axes.DISPLACEMENTS` | `D6` on the first six |
| `gbt_geometric` `(X, Y)` | `(3 + M, 3 + M, n_gbt)` on `q = [v, w, theta_x, a]` | on `q = [u_X, u_Y, theta_Z, a] = [w, v, -theta_x, a]` | `q` as `D6`, last axis `T6` on the first six |
| `gbt_brazier` `(T, Q)` | on `(kappa_y, kappa_z)` | on `(kappa_X, kappa_Y) = (-kappa_z, -kappa_y)` | as `T6`; last axis of `T` `T6` on the first six |
| `gbt_moments` | alignment signature | unchanged, kept in the solvers' order | read only by `gbt_alignment`; opaque to a beam code |
| `tapered` | flag | unchanged | |
| `taper_parts` | `{laminate: row}` | unchanged | rows of `section_taper.txt` (`SectionTaper.parts`): a file format |

`stress_resultants(strain)` takes and returns B strains and forces.

**Builders and station modifiers.**

- `from_thin_walled`, `from_solid`: build in B from the engine analyses (one conversion,
  in ASM).
- `from_isotropic(E, G, A, J_t, I_XX, I_YY, ..., X_sc, Y_sc)`. `I_y`, `I_z`, `y_sc` and
  `z_sc` stay one release as deprecated aliases of `I_YY`, `I_XX`, `Y_sc` and `X_sc`
  (`AGENTS.md`, rule 6).
- `from_matrices(K, M, frame="public")`: `"public"` (B) becomes the default; `"beamdyn"`
  stays; `"engine"` input warns and goes in 1.0.
- `with_pretwist(rate)`: `rate` in rad/m about `+Z`, right-handed in B. An engine-frame
  rate about `x` is `-rate` in B.
- `with_curvature(k_X, k_Y)` (3.6): curvatures in 1/m about `X` and `Y`, frame B. 1d-fem's
  element curvatures `(k_y, k_z)` are `(k_X, k_Y) = (-k_z, k_y)`.
- `with_taper(taper)`: adds `taper.matrix()`, in B (below).
- `gbt_alignment.align_gbt_pair`, `mass_transform`: take two B sections. The turn acts on
  the GBT amplitudes only, which v3 does not re-sign.
- `mode_basis_alignment.align_mode_basis` (3.20): takes two sections in the same frame.
  The turn acts on the non-rigid amplitudes only, which no frame change re-signs.

**Derivatives.**

- `section_analysis_derivative(sa, d) -> SectionAnalysisDerivative`: `sa` in B; every
  field in B, mapped as the `SectionAnalysis` field of the same name (`mass_matrix` by
  `D6`, `axial_points` by `P`).
- `SectionDerivative` (`section_derivative`, `solid_section_derivative`): `stiffness`,
  `flexibility` (`T6`), `mass_matrix` (`D6`), `mass` (the derivatives of `mass`, keyed `m`, `mX`, `mY`, `XX`, `YY`, `XY`
  from `m`, `mz`, `my`, `zz`, `yy`, `yz`, mapped as `mass`),
  `benscoter_stiffness`, `geometric_terms`, `gbt_*` as above; `axial_positions` (`P`);
  `beam_strains` `(dP0, dP1)` 6 x 6 strains per unit force (`T6` on both sides);
  `warping_fields` `(dW0, dW1)`: columns per unit B force (`T6`), rows the solver's
  warping degrees of freedom (engine, opaque); `taper` (a `SectionTaper` derivative, B
  `matrix()`); `axial_weights`, `wall_axial` unchanged.

**Taper.** `SectionTaper.matrix()` returns the 6 x 6 in B (`T6`). Its stored `coupling`
(3 x 2) and `shear` (2 x 2), and the nine numbers of a `section_taper.txt` row
(`as_row`, `from_row`), keep their engine order: they are a file format, not a contract
face, and moving them would change every taper file.

**Strength.** `SectionStrength` already takes B forces (`order="beam"`, the default)
since #61. In v3 the forces axis of everything it returns is B too: `influence` and
`influence_derivative` (m, 6, 6) have B force columns, so `d stress = influence @ F` and
`d f / d F = influence.T @ gradient` hold with `F` in B about the origin.
`order="analysis"` warns and goes in 1.0. 1d-fem passes its forces in B
(`section_forces.txt` rows in `public` or `beamdyn` need no conversion to engine any
more).

### v2.0 (ASM 0.6.0)

Every quantity is per unit length, in ASM's **engine frame** and about the section origin
(the beam reference axis) unless stated: beam axis x, section `(y, z)`, right-handed strains
`[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]` and forces `[N, M_y, M_z, V_y, V_z, T]`
with `M_y = int sigma z dA`, `M_z = -int sigma y dA`. ASM applies no beam code's element
signs. 1d-fem, whose `B` matrices have `kappa_y = -theta_y'`, re-signs each section once,
after the station modifiers and GBT alignment.

| Field | Shape, units | Required |
| --- | --- | --- |
| `frame` | `"engine"`; station modifiers refuse any other | yes |
| `stiffness` | 6 x 6 Timoshenko, N, N m, N m^2 | yes |
| `classical_stiffness` | 4 x 4 on `[eps, kappa_y, kappa_z, phi]` | yes |
| `shear_centre`, `tension_centre` | `(y, z)`, m | yes |
| `mass`, `mass_matrix()` | `m` kg/m; `y_m`, `z_m` m; `I_yy`, `I_zz`, `I_yz`, `I_p` kg m about the origin | for dynamics |
| `section_constants` | `A` m^2; `I_y`, `I_z`, `I_p`, `J_t` m^4; `Gamma` m^6 (isotropic only) | optional |
| `warping_stiffness` | `E Gamma`, N m^4, about the shear centre | optional |
| `benscoter_stiffness`, `warping_inertia` | 8 x 8; kg m^3 | optional |
| `third_order_stiffness`, `third_order_rate` | 8 x 8; 2 x 6 | optional |
| `geometric_terms`, `benscoter_geometric_terms`, `third_order_geometric_terms` | 7 x 6, 7 x 2, 7 x 2 | optional |
| `axial_points` | m x 3, `[y, z, E dA]` | optional |
| `gbt_*` | GBT stiffness, mass, geometric, Brazier, moments | optional |
| `tapered`, `taper_parts` | flag; per-laminate taper | optional |

Functions in the contract: `SectionAnalysis.from_isotropic`, `from_matrices`,
`from_thin_walled`, `from_solid`, `with_pretwist`, `with_curvature`, `with_taper`;
`thin_walled.layup_sensitivity.section_analysis_derivative` (the station's derivative as a
`SectionAnalysisDerivative` of plain engine-frame arrays: `stiffness` with its taper,
`classical_stiffness`, `mass_matrix`, Benscoter, second-order, axial points, GBT);
`gbt_alignment.align_gbt_pair` and `mass_transform`, and
`mode_basis_alignment.align_mode_basis` (1d-fem walks its elements);
`thin_walled.layup_sensitivity.section_derivative` and
`solid.layup_sensitivity.solid_section_derivative` (with `taper=`), and the taper builders
`thin_walled.taper.section_taper` and `solid.taper.solid_section_taper`.

**Torsion and polar constants.** `J_t` (Saint-Venant torsion constant, m^4) enters only the
stiffness: `stiffness[5, 5] = G J_t` [N m^2] for an uncoupled section. For a coupled one
the torsional stiffness is `1 / F[5, 5]` (twist under a pure torque, shear forces free),
which does not depend on the reference axis. `I_p = int (y^2 + z^2) dA` (polar second
moment, m^4, about the origin) enters only the mass, as the twist rotary inertia
`mass["I_p"] = rho I_p = mass_matrix()[3, 3]` [kg m], and the Wagner term `I_p / A`. The
two are equal only for a circular section. `from_isotropic` takes them as `J_t=` and
`I_p=` (`I_x=`, the v1 name, was removed in v2.2).

### v1.0 (ASM 0.5.x)

1d-fem's element sign on `kappa_y` already applied (`ELEMENT_SIGN`, `to_element_voigt`),
`element_section_derivative` (a derivative dressed as an element-signed section) and
`align_gbt_sections` (the walk over elements). All four are gone in v2.

### v2.1 (ASM 0.7.0)

Optional 2D ply-thickness data in `section_mesh_2d.txt`: `[Section_Node_Velocity]`
(`[section_id] [node_id] [laminate_id] [ply] [dy] [dz]`, `SectionMesh.velocities`) and
`[Section_Tie_Point]` (`[section_id] [node_id] [element_id] [xi] [eta]`,
`SectionMesh.tie_points`). `write_section_mesh_2d` writes them and `parse_section_mesh_2d`
reads them, so a mesh from `SectionMesh.from_thin_walled` keeps its ply-thickness
sensitivities through the file. Since ASM 0.8.0 meshes of blade cuts
(`section_mesh_from_cut`) carry them too, with no change to the contract: ply tags,
velocities and an empty `tie_points` (the cut mesh conforms, so it has no ties).

Tapered 2D sections (1d-fem, `[Section_Taper_2D]` in `section_taper.txt`) use
`solid.taper.solid_section_taper` (the coupling of two meshes of the same topology a
distance apart) and `solid.layup_sensitivity.solid_section_derivative(taper=)`, which
differentiates it through both meshes. Both have been in ASM since 0.5.0, so the contract
stays at 2.1; they join the contract functions here.

### v2.2 (ASM 0.9.0)

API clean-up toward 1.0, with no change to any field:

- The mid-line geometry the thin-walled engine reads is `thin_walled.MidlineGeometry`, its
  walls `thin_walled.MidlineWall` (same constructor and attributes). Their old names,
  `thin_walled.ThinWalledSection` and `thin_walled.Wall`, clashed with the top-level
  `ThinWalledSection` and `Wall` (laminate walls, public frame). They still resolve, from
  `thin_walled` and `thin_walled.thin_walled_geometry`, with a `DeprecationWarning`, and go
  in 1.0 (contract 3.0). The top-level `ThinWalledSection` keeps its engine geometry as
  `section.geometry`.
- `SectionAnalysis.from_isotropic(I_x=)`, deprecated in v2.0, is removed: pass `I_p=`.
  Removing a deprecated alias of a field that 1d-fem already reads under its new name
  is a minor bump here, not a major one.

### v2.3 (ASM 0.10.0)

Layup derivatives of the strength results, all optional:

- `SectionStrength.influence_derivative(param)` (m, 6, 6) and `stress_derivative(param,
  forces)`: the ply stresses' exact derivative for one `LayupParameter`, section forces
  held fixed; thin-walled and 2D-meshed checks.
- `SectionStrength.derivative(param, forces)` / `derivatives(params, forces)` ->
  `SectionStrengthDerivative`: the exposures of `ply_failure.GRADIENT_CRITERIA` (maximum
  stress, Tsai-Wu) and their derivative per sampling point, the criteria's stress
  gradients, and `critical(criterion)` -> `CriticalDerivative` with a `near_tie` flag.
- `SectionStrength.gradients(forces)`: stresses, exposures, stress gradients and mode gaps,
  for 1d-fem's adjoint of the force part (`d f / d F = influence.T @ gradient`).
- `SectionDerivative.beam_strains` `(dP0, dP1)` next to `warping_fields`.

### v2.4 (ASM 0.11.0)

Hashin and Puck join the strength derivatives, all optional:

- `ply_failure.GRADIENT_CRITERIA` is every criterion: maximum stress, Tsai-Wu, Hashin and
  Puck (laminate-constitutive-model 0.5.0 gives their stress gradients).
  `ply_failure.DEFAULT_GRADIENT_CRITERIA` (maximum stress, Tsai-Wu) stays the default of
  `SectionStrength.gradients`, `derivative` and `derivatives`, so results that do not name
  a criterion are unchanged; `criteria=("hashin",)` or `("puck",)` asks for the others.
- Their `mode_gaps` (Hashin: mode or stress sign; Puck: mode or fracture plane) feed
  `CriticalDerivative.gap_mode` and `near_tie`, as maximum stress's component gap does.

The split of `d f / d p = (d f / d stress) (d S / d p F + S d F / d p)`:
laminate-constitutive-model gives `d f / d stress`, ASM `d S / d p` at fixed `F`, and
1d-fem `d F / d p` (zero for section forces given from outside the job) and any
aggregation (a KS function over points, stations and load cases). ASM takes forces, never a
beam, span or load-case table.

Also in v2.4, optional wall stations in `section_mesh_2d.txt`: `[Section_Element_Station]`
(`[section_id] [element_id] [station]`, `SectionMesh.stations`), the elements of one column
across a wall laminate sharing a station. `SectionMesh.from_thin_walled` and the blade-cut
meshes fill them, `write_section_mesh_2d` writes them and `parse_section_mesh_2d` reads them.
The 2D GBT modes (`solid.cross_section_modes`) release the hoop membrane force of their
warping over each station (`N_ss = 0`, as the thin-walled modes do); a mesh without
stations keeps it restrained. 1d-fem needs no change beyond passing meshes through the file.

## Reference beams

`beam.TimoshenkoBeam`, `torsion.RestrainedTorsionBeam` and `gbt.GeneralizedBeam` stay as
frozen reference checks: prismatic, linear, used by the examples to check a section
against a shell. They get no new features. `tests/test_package_boundary.py` fails if any
other public callable takes a span, element connectivity or a node count.
