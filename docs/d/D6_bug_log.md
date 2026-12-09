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
| [TW-001](#tw-001) | thin-walled | `from_blade_mesh` refused in-plane elements and named walls by layer labels | Fixed | #50 | 0.8.1 |
| [SM-001](#sm-001) | solid mesh | `SectionMesh.from_thin_walled` centred every stack on the mid-line, ignoring the laminate offset | Fixed | #50 | 0.8.1 |
| [GB-001](#gb-001) | GBT | GBT wall stiffness taken about the laminate's mid-plane, not the wall's reference line | Fixed | #50 | 0.8.1 |
| [GB-002](#gb-002) | restrained torsion | Vlasov `RestrainedTorsionBeam.solve` used a penalty whose round-off (~1e-5) made a test fail intermittently | Fixed | #84 | next |
| [GB-003](#gb-003) | GBT | Thin-walled warping modes kept round-off as a Saint-Venant mode on a circular tube, absorbing one of the n = 2 shear-lag pair | Fixed | #117 | next |
| [GB-004](#gb-004) | GBT | Thin-walled distortion modes are wrong, unordered or fail on a section with very short walls | Open | – | – |
| [CF-001](#cf-001) | closed forms | `i_section_properties` and `channel_properties` mixed the axes; `rectangle_properties` J_t used max·min³ the wrong way round | Fixed | #59 | 0.9.0 |
| [DC-001](#dc-001) | docs | `SectionAnalysisDerivative` said its angle derivatives were per radian; they are per degree | Fixed | this site | next |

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

## Thin-walled engine (TW)

### TW-001

**Status:** Fixed in 0.8.1 (#50).

**Symptom.** A blade cut at its tip failed, and walls took names such as
`skin_suction_surface:bay_0`.

**Root cause.** `ThinWalledSection.from_blade_mesh` refused elements lying in the section
plane (ribs, a tip closure) and named each wall after its longest element set, which was a
layer label.

**Fix.** In-plane elements are skipped; walls take the kernel's region names.

## Solid engine and meshes (SM)

### SM-001

**Status:** Fixed in 0.8.1 (#50).

**Symptom.** A spar cap stacked on a skin sat too far out in the 2D mesh.

**Root cause.** `SectionMesh.from_thin_walled` centred every stack on the mid-line,
ignoring the laminate's `offset`.

**Fix.** The plies are meshed from `offset - h/2` to `offset + h/2` along the wall normal.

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

### GB-004

**Status:** Open, found 2026-12-08 (#125).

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

**Intended fix.** Scale the constraint rows to unit length, and refuse or warn on a wall
shorter than a set fraction of the section, naming it. Workaround: cut kernel sections at
41 aerofoil points, or use a kernel with SG-042 fixed. Shorter walls (0.343 mm and 0.180 mm, at 81 and 161 points)
remain where the cap-skin bond spills past the aft web foot; that is kernel SG-043
(issue #242 there).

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
