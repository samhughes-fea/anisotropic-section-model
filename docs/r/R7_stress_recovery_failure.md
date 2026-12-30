# R7 · Stress recovery and failure exposures

## 1. Problem

The section analyses of [R2](R2_coupled_thin_walled.md) and [R3](R3_solid_section.md)
give, besides the $6 \times 6$, the strain field of the section under each section
force. A strength check needs the 3D stress in every ply at points over the section,
each ply failure criterion evaluated there, and the most exposed point. This document
derives the ply stresses of a thin-walled section through the thickness, including
the interlaminar stresses from 3D equilibrium, the stresses of a meshed section, the
influence matrices that make every load case a matrix product, and the exposure that
the failure criteria are reported as. The criteria themselves are
laminate-constitutive-model's, derived in its
[R9](https://samhughes-fea.github.io/laminate-constitutive-model/r/R9_failure.html).

## 2. Definitions and assumptions

1. **Section forces.** $\mathbf{F} = [N, M_y, M_z, V_y, V_z, T]^\top$ in the engine frame
   E about the section origin ([R0](R0_notation.md)). The public classes take
   $[F_X, F_Y, N, M_X, M_Y, M_Z]$ in frame B about a reference point $(X_r, Y_r)$ and map
   them by (R7.10).
2. **Wall coordinates.** $x$ along the beam, $s$ along the wall mid-line, $n$ through the
   thickness from the mid-surface, $-h/2 \le n \le h/2$. The six mid-surface strains of a
   wall are $\mathbf{e} = [\varepsilon_{xx}, \varepsilon_{ss}, \gamma_{xs}, \kappa_{xx}, \kappa_{ss}, \kappa_{xs}]^\top$,
   and its resultants $[N_{xx}, N_{ss}, N_{xs}, M_{xx}, M_{ss}, M_{xs}]^\top = \mathbf{A}\mathbf{e}$
   with $\mathbf{A}$ the laminate's $6 \times 6$ ABD matrix {cite:p}`jones1999`.
3. **Ply stresses.** In ply axes (1 fibre, 2 transverse in the ply plane, 3 normal),
   Voigt order $\boldsymbol\sigma = [\sigma_{11}, \sigma_{22}, \sigma_{33}, \tau_{23}, \tau_{13}, \tau_{12}]^\top$.
4. **Assumption A1 (Saint-Venant state).** The forces vary along the beam as with no
   distributed load: $M_y' = V_z$, $M_z' = -V_y$, the others constant.
5. **Assumption A2 (thin walls).** Kirchhoff plate kinematics through each wall: the
   in-plane strains are linear in $n$ and the interlaminar stresses follow from
   equilibrium, not from the constitutive law.

## 3. Derivation

### 3.1 The kept wall strains

Under A1 the force rates are

\begin{equation*}
\mathbf{F}' = \mathbf{T}_F\,\mathbf{F},
\qquad
(\mathbf{T}_F)_{24} = 1,\quad (\mathbf{T}_F)_{33} = -1,
\tag{R7.1}
\end{equation*}

with 1-based indices into $\mathbf{F}$ and all other entries zero. The thin-walled
analysis gives the wall strains it carries, $\mathbf{e}_k = [\varepsilon_{xx}, \gamma_{xs}, \kappa_{xx}, \kappa_{xs}]^\top$,
as $\mathbf{e}_k = \boldsymbol\Phi(s)\,\mathbf{F}$ (§3.6 of R2), and their rates along the beam
as $\mathbf{e}_k' = \boldsymbol\Phi(s)\,\mathbf{F}'$.

### 3.2 The released strains

The analysis condensed the wall law with the released resultants zero (R2.2):
$N_{ss} = 0$, and $M_{ss} = 0$ (`hoop="free"`) or $\kappa_{ss} = 0$ (`"restrained"`). A section that
deforms in its own plane (`"deformable"`, the default, [R2](R2_coupled_thin_walled.md) §3.10) gives
all six strains itself.
Partition $\mathbf{e}$ into the known strains $\mathbf{e}_k$ and the unknown $\mathbf{e}_u$
($\varepsilon_{ss}$, and $\kappa_{ss}$ when free). The released rows of $\mathbf{A}\mathbf{e}$
vanish, so

\begin{equation*}
\mathbf{e}_u = -\mathbf{A}_{uu}^{-1}\,\mathbf{A}_{uk}\,\mathbf{e}_k .
\tag{R7.2}
\end{equation*}

GBT ([R5](R5_gbt.md)) carries $\kappa_{ss}$ itself, and then only $\varepsilon_{ss}$ is unknown.
The same map applied to $\mathbf{e}_k'$ and to the $s$ rates gives the rates of all six.

### 3.3 Wall resultants and transverse shear

The resultants are $\mathbf{A}\mathbf{e}$. Moment equilibrium of a wall element gives the
Kirchhoff transverse shear forces

\begin{equation*}
Q_x = \partial_x M_{xx} + \partial_s M_{xs},
\qquad
Q_s = \partial_x M_{xs} + \partial_s M_{ss}.
\tag{R7.3}
\end{equation*}

### 3.4 In-plane ply stresses

By A2 the in-plane strains at height $n$ are $\boldsymbol\varepsilon(n) = \mathbf{e}_{1:3} + n\,\mathbf{e}_{4:6}$
in wall axes. In ply $k$, at angle $\theta_k$ from $x$ towards $s$,

\begin{equation*}
[\sigma_{xx}, \sigma_{ss}, \tau_{xs}]^\top = \bar{\mathbf{Q}}_k\,\boldsymbol\varepsilon(n),
\qquad
\boldsymbol\varepsilon_{12} = \mathbf{T}_\varepsilon(\theta_k)\,\boldsymbol\varepsilon(n),
\qquad
[\sigma_{11}, \sigma_{22}, \tau_{12}]^\top = \mathbf{Q}_k\,\boldsymbol\varepsilon_{12},
\tag{R7.4}
\end{equation*}

where $\mathbf{Q}_k$ is the ply's reduced stiffness, $\bar{\mathbf{Q}}_k$ the same turned to
wall axes and $\mathbf{T}_\varepsilon$ the engineering-strain rotation {cite:p}`jones1999`.
The stresses are linear in $n$ within each ply.

### 3.5 Interlaminar stresses

The 3D equilibrium equations in $x$ and $s$, integrated from the bottom face
$n = -h/2$, which is free of traction, give

\begin{equation*}
\begin{aligned}
\tau_{xn}(n) &= -\int_{-h/2}^{n}\left(\partial_x\sigma_{xx} + \partial_s\tau_{xs}\right)d\eta, \\
\tau_{sn}(n) &= -\int_{-h/2}^{n}\left(\partial_x\tau_{xs} + \partial_s\sigma_{ss}\right)d\eta, \\
\sigma_{nn}(n) &= -\int_{-h/2}^{n}\left(\partial_x\tau_{xn} + \partial_s\tau_{sn}\right)d\eta .
\end{aligned}
\tag{R7.5}
\end{equation*}

The $x$ rates of the in-plane stresses come from $\mathbf{e}'$ through (R7.4), the $s$
rates from the strain field along the wall. In the third line the mixed rate
$\partial_x\partial_s\tau_{xs}$ appears twice and $\partial_s^2\sigma_{ss}$ once;
$\partial_x^2$ terms vanish under A1. Each integrand is a polynomial in $n$ per ply, so
the integrals are exact and continuous across ply interfaces. With no surface load the
values at the top face are the equilibrium residuals $-(\partial_x N_{xx} + \partial_s N_{xs})$,
$-(\partial_x N_{xs} + \partial_s N_{ss})$ and $-(\partial_x Q_x + \partial_s Q_s)$. The
transverse shears turn to ply axes as a vector,

\begin{equation*}
\tau_{13} = \cos\theta_k\,\tau_{xn} + \sin\theta_k\,\tau_{sn},
\qquad
\tau_{23} = -\sin\theta_k\,\tau_{xn} + \cos\theta_k\,\tau_{sn},
\tag{R7.6}
\end{equation*}

and $\sigma_{33} = \sigma_{nn}$.

In a wall element shorter than $10^{-3}$ of the wall's thickness the strains are taken as linear in $s$, and
in one shorter than $2\times10^{-5}$ as uniform. Their rates there would be the round-off of the
strains divided by the element's length once and twice more (D6 TW-008).

### 3.6 The meshed section

The solid analysis has the 3D strain (R3.5) at each quadrature point, from the
warping solution for the unit force columns. The stress is the material law (R3.2)
applied to it and turned to material axes,

\begin{equation*}
\boldsymbol\sigma_{123} = \mathbf{T}^{-1}\,\mathbf{C}\left(\mathbf{Z}\boldsymbol\psi + \mathbf{B}\hat{\mathbf g} + \mathbf{N}_x\hat{\mathbf g}'\right),
\tag{R7.7}
\end{equation*}

with the same Saint-Venant rates as A1; no thin-wall assumption enters.

### 3.7 Influence matrices

Every step from (R7.1) to (R7.7) is linear in $\mathbf{F}$. Solving once for the six unit
forces gives, at each sampling point $i$, an influence matrix $\mathbf{S}_i$ with

\begin{equation*}
\boldsymbol\sigma_i = \mathbf{S}_i\,\mathbf{F},
\qquad
\mathbf{S}_i \in \mathbb{R}^{6\times6},
\tag{R7.8}
\end{equation*}

so any number of load cases costs one matrix product; only the criteria are evaluated
per case.

### 3.8 Exposure

Each criterion is written as an exposure $f$: the factor by which a stress state is past
($f > 1$) or short of ($f < 1$) the failure surface along a proportional load path, with
reserve factor $RF = 1/f$ and margin $MS = RF - 1$. For a criterion homogeneous of degree
one in the stresses (maximum stress, Hashin fibre compression, Puck) $f$ is the criterion
value. For a quadratic one, $a(\boldsymbol\sigma)\,RF^2 + b(\boldsymbol\sigma)\,RF = 1$ with $a$
the quadratic and $b$ the linear part (Tsai–Wu {cite:p}`tsai1971`, the other Hashin modes
{cite:p}`hashin1980`), and

\begin{equation*}
f = \frac{1}{RF} = \frac{2a}{-b + \sqrt{b^2 + 4a}} ,
\tag{R7.9}
\end{equation*}

so $f$ always scales linearly with the load. The envelope at a point is the largest $f$
over the criteria, and the critical point is the sampling point with the largest envelope.
Puck's inter-fibre exposure {cite:p}`puck2002` is the largest over the action-plane angle.
The package's strength defaults are $S_{13} = S_{12}$,
$S_{23} = R_{\perp\perp}^A = Y_c/[2(1 + p_{\perp\perp})]$, $Z_t = Y_t$ and $Z_c = Y_c$.

### 3.9 Forces in frame B about a reference point

Forces given in B about $(X_r, Y_r)$ are first moved to the origin, $\mathbf{M} \leftarrow \mathbf{M} + \mathbf{r}\times\mathbf{F}$
with $\mathbf{r} = (X_r, Y_r, 0)$:

\begin{equation*}
M_X \leftarrow M_X + Y_r N,
\qquad
M_Y \leftarrow M_Y - X_r N,
\qquad
M_Z \leftarrow M_Z + X_r F_Y - Y_r F_X,
\tag{R7.10}
\end{equation*}

and then mapped to $\mathbf{F}$ in A by the permutation and signs of (R0.6).

### 3.10 Superposed stresses

A beam station carries more than its section forces: a temperature, moisture or residual
(cure) state, and loads along the span (pressure, weight, centrifugal force). Each is
linear in its amplitude, so the state at a point is one superposition (gap G13):

\begin{equation*}
\boldsymbol\sigma_i = \mathbf{S}_i\,\mathbf{F} + \sum_k a_k\,\mathbf{T}_{ik},
\tag{R7.11}
\end{equation*}

where $\mathbf{F}$ is the section force the beam carries and $\mathbf{T}_{ik}$ the ply
stress of load $k$ at unit amplitude and zero section force, one more column block of the
influence matrix:

- **Thermal, moisture and residual loads** (R14), both engines: the free beam's residual
  state, $\mathbf{T}_{ik} = \mathbf{C}(\boldsymbol\varepsilon - \boldsymbol\varepsilon_T)$ with
  $\boldsymbol\varepsilon$ the free beam's strain ($\boldsymbol\psi_T$ and its warping), in
  ply axes; on thin walls the ply and interlaminar stresses of (R7.4)–(R7.6) net of each
  ply's free strain. The beam law is $\mathbf{F} = \mathbf{K}(\boldsymbol\psi - a\boldsymbol\psi_T)$
  (contract 3.7), so $\mathbf{F}$ in (R7.11) is that force, not $\mathbf{K}\boldsymbol\psi$.
- **Distributed loads** (R15), 2D sections: the load-dependent solution at zero section
  force, which carries what the Saint-Venant state of (R7.1) leaves out, the stress a
  pressure puts through a wall and the $V'$ part of the interlaminar stresses (A1).

A beam whose nodes carry the amplitudes $\mathbf{q}$ of a mode basis $\boldsymbol\Phi$
(contract 3.5) gives its state as $\mathbf{z} = [\mathbf{q}'; \mathbf{q}]$, not as forces:

\begin{equation*}
\boldsymbol\sigma_i = \mathbf{C}\,\big[\mathbf{N}_x\boldsymbol\Phi \;\; \mathbf{B}\boldsymbol\Phi\big]_i\,\mathbf{z}
 - \sum_k a_k\,\mathbf{C}\,\boldsymbol\varepsilon_{T,ik},
\tag{R7.12}
\end{equation*}

with the section's own operators (the curved ones on a curved or twisted section, whose
amplitudes are in the turning frame). The amplitudes already hold the free beam's
deformation, so only the eigenstress $-\mathbf{C}\boldsymbol\varepsilon_T$ is added, and they
hold a distributed load's response to the basis' extent, so none is added for it.

The exposures are the criteria of (R7.11) or (R7.12), and their gradient with respect to an
amplitude is $\partial f_i/\partial a_k = \mathbf{T}_{ik}\cdot\partial f_i/\partial\boldsymbol\sigma$
(and $\partial f_i/\partial\mathbf{z}$ likewise), for a beam solver's adjoint.

## 4. Algorithm

1. For each wall and each of `points_per_wall` points $s$ along it, and for each unit
   force: evaluate $\mathbf{e}_k$ and $\mathbf{e}_k'$ at $s$ and at two neighbours inside the
   same wall element (a step of $10^{-3}$ of the element), fit a quadratic through the
   three to get the $s$ rates, complete the strains with (R7.2), and evaluate (R7.4)–(R7.6)
   at `points_per_ply` heights per ply.
2. For a meshed section, evaluate (R7.7) at every quadrature point for each unit force.
3. Stack the results into the influence matrices (R7.8); drop plies with no strength.
4. For each superposed load, recover its state at zero section force at the same points
   (step 1 with the free beam's strains and each ply's free strain, or the 2D residual or
   load-dependent stresses) as one more block (R7.11); for a mode basis, evaluate
   $\mathbf{C}[\mathbf{N}_x\boldsymbol\Phi\;\mathbf{B}\boldsymbol\Phi]$ at every quadrature point (R7.12).
5. Per load case: map the forces (R7.10), form $\boldsymbol\sigma_i$ (R7.8), (R7.11) or
   (R7.12), call the criteria of laminate-constitutive-model, take the envelope and the
   critical point.

## 5. Implementation

`thin_walled.stress_recovery`: `mid_surface_strains` (R7.2), `wall_resultants`,
`through_thickness` (R7.4)–(R7.6), `wall_point_stress` (the stencil and (R7.3)),
`SaintVenantRecovery` (R7.1). `solid.SolidSectionAnalysis.point_stresses` (R7.7),
and with `mode_basis=` and `modes=` the state $[q'; q]$ of a mode-basis beam in place of the forces
(also `stress_at`, `interface_stresses`; `hygrothermal=` then takes off the free strain only,
which needs a basis that can take the free beam's warping. For any other, superpose the state
less the free beam's amplitudes ($\psi_T$ as the rates of the first six, its warping projected on
$\Phi$) and the free beam's own state).
`SectionStrength.from_thin_walled`, `from_solid` (R7.8), `evaluate`, `stresses`;
`section_strength.to_analysis_forces` (R7.10); `SectionStrengthResult.critical`.
Superposed loads: `from_thin_walled(loads=)`, `from_solid(loads=, mode_basis=)`,
`load_influence` and `eigenstress` (R7.11, R7.12), `mode_influence` (R7.12, from
`ModeBasis.fields`), `evaluate`, `stresses` and `gradients` with `loads=` and `modes=`.
`ply_failure`: `material_strength` and its defaults (LCM's `MaterialStrength`), `exposures`, `max_stress`, `tsai_wu`,
`hashin`, `puck`, which call laminate-constitutive-model's `laminate_ply_exposure` (R7.9).

## 6. Limits

- A1: a distributed load adds a $V'$ part to the interlaminar stresses. It is left out of
  (R7.8) and comes in through a distributed-load block (R7.11) on 2D sections, and through
  a pressure on thin walls ([R2](R2_coupled_thin_walled.md) section 3.22). Thin walls take no other distributed load, so their checks
  leave its part out.
- Layup derivatives (R8) cover the Saint-Venant block and the superposed loads
  (`load_influence_derivative`, `derivative(loads=)`; R8 sections 3.11, 3.14 and 3.18), the
  loads and their amplitudes held. The mode-basis block (`mode_influence`) has none.
- A2: free-edge and wall-junction stress concentrations are not resolved; the meshed
  section gives the 3D state at the junctions within its mesh resolution.
- The $s$ rates are numerical (a three-point fit inside one wall element); at an element
  end the stencil is one-sided.
- The criteria are evaluated at the sampling points only; a peak between them is missed.
  Raise `points_per_wall` and `points_per_ply` to refine.
- Puck's action plane is searched in 1° steps and refined by a parabola.
- A section-level check: forces along the span, envelopes over load cases and
  aggregation are 1d-fem's.

## 7. Verification

`tests/test_strength_checks.py`: bending stress against $M/I$ on an aluminium box
(`test_bending_stress_is_my_over_i`); forces about a reference point (R7.10); exposures
linear in the load and equal to `ply_failure`'s; the meshed section against the
thin-walled recovery (`test_solid_recovery_agrees_with_thin_walled`); and ply stresses
against a shell finite-element box under a tip force and torque
(`test_ply_stresses_against_a_shell_box`). `tests/test_ply_failure.py`: every criterion
equal to one at each uniaxial strength, pure shear, linearity in the load, hand values for
Tsai–Wu and Hashin, Puck's modes A, B and C in plane stress and its fracture angle under
transverse compression. `tests/test_formulation_fields.py`: the ply fields against
`SaintVenantRecovery` and box torsion against Bredt's shear flow.
[Example 14](../../examples/14_blade_section_strength/) finds the critical ply of a blade
section by every criterion. It also checks the 2D section's interface stresses
(`SolidSectionAnalysis.interface_stresses`): against a layered beam's $VQ/(Db)$ to round-off on
a strip with $\nu = 0$, as the width mean with $\nu = 0.3$, and against the thin-walled
interlaminar stresses through a blade's spar cap and skin (within 9 % where the shear is over a
fifth of its peak).

`tests/test_strength_superposed.py` (R7.11, R7.12): the thermal block plus the forces
equal each engine's own recovery of both together to round-off, thin-walled and 2D, and
scale with the load; a cured cross-ply laminate under tension against classical
laminate theory with the residual stress, on a thin-walled box (1e-6) and on a strip
meshed through its plies (2e-3, the free edges' share); Lamé's tube under internal pressure
with an axial force and heat; the beam mode basis fitted to each Saint-Venant state
reproduces its stresses (1e-7), and the free beam's state with its eigenstress is stress
free; the exposure gradient with respect to a load's amplitude against a central
difference.

`tests/test_mode_basis_stresses.py`: the stresses of a mode-basis state in section, material and
wall axes and on the ply interfaces, against the recovery of the six unit forces on the beam basis
(to $10^{-7}$), the ply check's `mode_influence`, the basis in frame B and turned, and a heated free
beam, which is stress free.

The measured errors are tabulated in [V6](../v/V6_strength_derivatives.md).

## 8. References

{cite:t}`jones1999`; {cite:t}`tsai1971`; {cite:t}`hashin1980`; {cite:t}`puck2002`;
laminate-constitutive-model's
[R8](https://samhughes-fea.github.io/laminate-constitutive-model/r/R8_ply_recovery.html) and
[R9](https://samhughes-fea.github.io/laminate-constitutive-model/r/R9_failure.html).
