# R16 · Section damping from ply loss factors

## 1. Problem

A blade's structural damping comes mostly from its plies. A beam model needs it as a
property of each station: a 6 × 6 matrix that gives the dissipative part of the section
forces, as the stiffness gives the elastic part. VABS forms such a matrix from the damping
of each lamina. This document derives ASM's, for the section meshed in 2D
(`SolidSectionAnalysis`, [R3](R3_solid_section.md)), and for a basis of section fields
([R5](R5_gbt.md) section 3.6).

The split follows the suite boundary ([D10](../d/D10_package_boundary.md)):

- laminate-constitutive-model gives each ply's loss factors and its loss stiffness
  $\mathbf{C}''$ (LCM R1 section 3.10);
- this package gives the section's loss stiffness at a station;
- 1d-fem, or a code such as BeamDyn, builds element damping matrices along the span.

## 2. Definitions and assumptions

1. **Complex moduli.** Under steady harmonic strain a ply's stress amplitude is
   $\boldsymbol\sigma = \mathbf{C}^*\boldsymbol\varepsilon$ with
   $\mathbf{C}^* = \mathbf{C} + i\,\mathbf{C}''$. $\mathbf{C}$ is the elastic stiffness and
   $\mathbf{C}''$, symmetric and positive semi-definite, the loss stiffness. LCM's
   `DampingProperties` builds $\mathbf{C}''$ from one loss factor per Voigt component in the
   material axes; one loss factor $\eta$ on every modulus gives $\mathbf{C}'' = \eta\mathbf{C}$.
2. **Rotation.** $\mathbf{C}''$ is a fourth-order tensor in Voigt form, so it turns into
   section axes as $\mathbf{C}$ does (the Bond rotation of R3, and the fibre tilt of a
   tapered section, R9 section 3.5).
3. **Assumption A1 (linear viscoelasticity, hysteretic).** The loss factors do not depend
   on the frequency, the strain amplitude or the temperature; a frequency-dependent loss
   factor is a card per frequency.
4. **Assumption A2 (correspondence principle).** The harmonic response of a linear
   viscoelastic body is the elastic response with $\mathbf{C}$ replaced by $\mathbf{C}^*$
   {cite:p}`christensen1982`. The Saint-Venant problem of R3 is linear in $\mathbf{C}$, so
   the section with complex moduli is solved exactly as the elastic one.

## 3. Derivation

### 3.1 The complex section

The Saint-Venant solution of R3 gives, from the operators assembled with $\mathbf{C}$, the
warping and the strains per unit section force, and from them the flexibility
$\mathbf{F}(\mathbf{C})$ and the stiffness $\mathbf{K} = \mathbf{F}^{-1}$. Every step is
a rational function of the entries of $\mathbf{C}$, so it continues analytically to
complex moduli. With every point's $\mathbf{C}$ replaced by $\mathbf{C}^*$:

\begin{equation*}
\mathbf{K}^* = \mathbf{K}(\mathbf{C} + i\,\mathbf{C}'') = \mathbf{K}' + i\,\mathbf{D}.
\tag{R16.1}
\end{equation*}

The section forces under a harmonic beam strain $\boldsymbol\psi$ are
$(\mathbf{K}' + i\mathbf{D})\boldsymbol\psi$. $\mathbf{D}$ is the **section loss stiffness**,
`damping_matrix`. The energy dissipated per unit length and cycle is
$\pi\boldsymbol\psi^\mathsf{T}\mathbf{D}\boldsymbol\psi$.

The same holds on a curved and twisted beam (R12) and on a tapered one (R9 section 3.5):
their warping equations are linear in $\mathbf{C}$ too, with the rates entering through the
operators. The rate system of R12, which couples the six columns through the rate map,
is solved column by column in the complex Schur form of that map, so it takes complex
operators unchanged.

### 3.2 One loss factor

With $\mathbf{C}'' = \eta\mathbf{C}$ at every point, $\mathbf{C}^* = (1 + i\eta)\mathbf{C}$.
The warping per unit force does not change when every modulus is scaled by the same
factor, and the flexibility scales by its inverse, so

\begin{equation*}
\mathbf{K}^* = (1 + i\eta)\,\mathbf{K}, \qquad \mathbf{D} = \eta\,\mathbf{K}
\tag{R16.2}
\end{equation*}

exactly, on every kind of section.

### 3.3 Small loss factors

Expanded in $\mathbf{C}''$, (R16.1) is

\begin{equation*}
\mathbf{D} = \left.\frac{d}{dt}\mathbf{K}(\mathbf{C} + t\,\mathbf{C}'')\right|_{t=0}
+ O\!\left(\|\mathbf{C}''\|^3\right),
\qquad
\mathbf{K}' = \mathbf{K} + O\!\left(\|\mathbf{C}''\|^2\right),
\tag{R16.3}
\end{equation*}

since the imaginary part of a real-analytic function at $i t$ holds only its odd powers of
$t$. The first term is the stiffness derivative of [R8](R8_layup_derivatives.md) along the
direction $\mathbf{C}''$: it includes the change of the warping, $d\boldsymbol\Phi$.

An energy weighting with the elastic warping alone,
$\mathbf{K}\left(\int\boldsymbol\Phi^\mathsf{T}\mathbf{C}''\boldsymbol\Phi\,dA\right)\mathbf{K}$,
leaves out $d\boldsymbol\Phi$. It agrees with (R16.3) for the extension, bending and torsion
of the classical (first-level) problem, where the warping minimises the energy, but not for
the shear terms, whose second-level warping is not an energy minimum. On a 30° carbon strip
with loss factors 0.2 %, 1 % and 1.5 % it misses the through-thickness shear term by half.
ASM therefore solves (R16.1).

### 3.4 The mode basis

A basis of section fields $\boldsymbol\Phi$ (R5 section 3.6) has the beam energy
$\tfrac12[\mathbf{q}';\mathbf{q}]^\mathsf{T}\mathbf{K}_b[\mathbf{q}';\mathbf{q}]$ with the
blocks $\boldsymbol\Phi^\mathsf{T}\mathbf{K}_{xx}\boldsymbol\Phi$,
$\boldsymbol\Phi^\mathsf{T}\mathbf{K}_{xs}\boldsymbol\Phi$ and
$\boldsymbol\Phi^\mathsf{T}\mathbf{K}_{ss}\boldsymbol\Phi$. The fields are fixed, so with
complex moduli the energy is the same quadratic form with $\mathbf{C}^*$, and

\begin{equation*}
\mathbf{D}_b = \mathbf{K}_b(\mathbf{C}'')
\tag{R16.4}
\end{equation*}

is the loss stiffness of the basis on $[\mathbf{q}'; \mathbf{q}]$, exact for the basis.

### 3.5 BeamDyn's stiffness-proportional damping

BeamDyn takes one coefficient $\mu_i$ [s] per strain component for the whole blade: its
damping forces are $\mu_i$ times row $i$ of the stiffness forces' rate. A mode of circular
frequency $\omega$ then dissipates as a loss factor $\mu_i\omega$ in component $i$. The
section's loss factor in that component is $D_{ii}/K_{ii}$. Averaged along the span with
the stiffness as weight, on the stations' trapezoid weights $w_s$,

\begin{equation*}
\mu_i = \frac{\sum_s w_s D_{ii,s}}{\sum_s w_s K_{ii,s}}\,\frac{1}{2\pi f},
\tag{R16.5}
\end{equation*}

matches the hysteretic damping at the frequency $f$ only; for one loss factor
$\mu_i = \eta/(2\pi f)$, BeamDyn's $\mu = \zeta/(\pi f)$ with the damping ratio
$\zeta = \eta/2$.

## 4. Algorithm

1. Each element's $\mathbf{C}''$ in section axes:
   `SolidMaterial.loss_stiffness_in_section`, LCM's loss stiffness turned as $\mathbf{C}$.
2. A twin of the analysis, with each point's stiffness $\mathbf{C} + i\mathbf{C}''$ (after
   the taper's fibre tilt, applied to both), runs the same assembly and solves in complex
   arithmetic (`SolidSectionAnalysis._loss_twin`).
3. $\mathbf{D} = \operatorname{Im}\mathbf{K}^*$, symmetrised. The elastic stiffness is not
   touched.
4. The mode basis assembles $\mathbf{K}_{xx}$, $\mathbf{K}_{xs}$ and $\mathbf{K}_{ss}$ once
   more with $\mathbf{C}''$ and projects them on the same fields.

The cost is one more factorisation of the section's system, in complex arithmetic.

## 5. Implementation

| Result | Implemented in |
|---|---|
| Section 2, items 1 and 2 | `solid.SolidMaterial.damping`, `loss_stiffness`, `loss_stiffness_in_section`; `SectionMesh.element_loss_stiffness`, `has_damping` |
| (R16.1), (R16.2) | `solid.SolidSectionAnalysis.damping_matrix` |
| (R16.4) | `solid.mode_basis.ModeBasis.damping` |
| Contract | `SectionAnalysis.damping`, `mode_basis.damping` (contract 3.9) |
| (R16.5) | `beamdyn.stiffness_proportional_damping`, `BeamDynBlade.stiffness_proportional_damping` |

## 6. Limits

1. **Solid engine only.** The thin-walled engine has no damping yet: its loss stiffness
   comes with phase 3 of the parity plan (T4), from LCM's $\mathbf{Q}''$ and
   $\mathbf{Q}_s''$.
2. **Station modifiers refuse it.** `with_pretwist` and `with_taper` add an elastic
   coupling whose loss part is not derived; a section solved with `initial_curvature` or
   `taper_rates` carries it exactly.
3. **No damping in the restrained-warping, GBT or third-order data.** The layup derivatives
   of $\mathbf{D}$ are in [R8](R8_layup_derivatives.md) section 3.10.
4. **Hysteretic damping (A1).** Material loss only: no joint, aerodynamic or friction
   damping.

## 7. Verification

`tests/test_section_damping.py`:

| Result | Check | Test |
|---|---|---|
| (R16.2) | one loss factor gives $\eta\mathbf{K}$ to $10^{-12}$, straight, curved and twisted, and tapered | `test_one_loss_factor_gives_eta_times_stiffness` |
| (R16.1) | a sandwich of two isotropic materials of one Poisson ratio: $D_{\varepsilon\varepsilon} = \sum\eta_i E_i A_i$ and $D_{\kappa\kappa} = \sum\eta_i E_i I_i$ to $10^{-10}$ | `test_sandwich_axial_and_bending_loss_match_the_closed_form` |
| (R16.3) | anisotropic loss factors: $\mathbf{D}$ against a difference of $\mathbf{K}$ along $\mathbf{C}''$ to $10^{-4}$, on all three kinds of section | `test_anisotropic_loss_is_the_stiffness_derivative_along_the_loss_stiffness` |
| (R16.4) | the basis' loss stiffness is $\eta\mathbf{K}_b$ for one loss factor, symmetric and positive semi-definite otherwise | `test_contract_field_in_b_and_mode_basis`, `test_mode_basis_loss_is_the_basis_energy_with_the_loss_stiffness` |
| Section 4 | refining a box cut from a thin-walled section along its walls converges $\mathbf{D}$ | `test_box_loss_stiffness_converges_with_the_mesh` |
| (R16.5) | one loss factor gives $\mu = \eta/(2\pi f)$ | `test_beamdyn_mu_from_the_loss_stiffness` |

[V18](../v/V18_anba4_damping.md) checks $\mathbf{D}$ of straight sections against a separate code: the
energy each ply loses in ANBA4's own solution, and ANBA4's stiffness continued to complex moduli, to
$10^{-7}$. It also measures what section 3.3 says of the energies: under shear forces they miss 0.7 to 13 % of the
loss. VABS's damping matrix, for curved and twisted sections too, waits for a licence.

## 8. References

{cite:t}`christensen1982` for the correspondence principle and complex moduli. Full
entries are in the [bibliography](R0_notation.md#bibliography).
