# R8 · Layup derivatives of the section, its ply stresses and its exposures

## 1. Problem

Layup optimisation of a blade needs the derivative of every section quantity with
respect to each ply angle and ply thickness: the $6 \times 6$ stiffness, the mass matrix,
the warping and second-order terms, and, for strength constraints, the ply stresses and
failure exposures at the sampling points of [R7](R7_stress_recovery_failure.md). This
document derives them exactly, by differentiating each step of [R2](R2_coupled_thin_walled.md),
[R3](R3_solid_section.md) and R7, with no finite differences. The section forces are held
fixed: how they change along a statically indeterminate beam is 1d-fem's part
([D10](../d/D10_package_boundary.md)).

## 2. Definitions and assumptions

1. **Parameter.** $p$ is one ply $k$ of one laminate: its angle $\theta_k$ (derivatives
   per degree) or its thickness $t_k$ (per metre).
2. **Assumption A1 (centred stack).** A change of thickness keeps the laminate centred on
   the wall's mid-surface. With interfaces $n_0 < \dots < n_N$, interface $j$ moves by

   \begin{equation*}
   \frac{\partial n_j}{\partial t_k} = [\,j > k\,] - \tfrac12 .
   \tag{R8.1}
   \end{equation*}

3. **Assumption A2 (fixed mid-lines).** The wall mid-lines, the sampling positions along
   them and the $s$ stencil of R7 do not move. A sampling height keeps its fraction
   $\xi$ through its ply, so it follows the material.
4. **Assumption A3 (fixed forces).** $d\mathbf{F}/dp = \mathbf{0}$.

A prime on a matrix below is $\partial/\partial p$, except on $\boldsymbol\psi$ and
$\hat{\mathbf w}$, where it keeps its R2 meaning of a rate along the beam; $\delta$ is used
for $\partial/\partial p$ there.

## 3. Derivation

### 3.1 The laminate

With $\bar{\mathbf{Q}}_i = \mathbf{T}_i^\top\mathbf{Q}_i\mathbf{T}_i$ and
$\mathbf{A}^{(q)} = \sum_i\bar{\mathbf{Q}}_i\,(n_{i+1}^q - n_i^q)/q$ for $q = 1, 2, 3$ (the
$\mathbf{A}$, $\mathbf{B}$ and $\mathbf{D}$ blocks of the ABD matrix), an angle changes only
ply $k$,

\begin{equation*}
\frac{\partial\mathbf{A}^{(q)}}{\partial\theta_k}
= \left(\mathbf{T}_k'^\top\mathbf{Q}_k\mathbf{T}_k + \mathbf{T}_k^\top\mathbf{Q}_k\mathbf{T}_k'\right)\frac{n_{k+1}^q - n_k^q}{q},
\tag{R8.2}
\end{equation*}

and a thickness moves every interface by (R8.1),

\begin{equation*}
\frac{\partial\mathbf{A}^{(q)}}{\partial t_k}
= \sum_i\bar{\mathbf{Q}}_i\left(n_{i+1}^{q-1}\,\partial n_{i+1} - n_i^{q-1}\,\partial n_i\right).
\tag{R8.3}
\end{equation*}

The mass moments $m_q = \int\rho\,n^q\,dn$, $q = 0, 1, 2$, change in the same way with
$\rho_i$ in place of $\bar{\mathbf{Q}}_i$; they do not change with an angle.

### 3.2 The condensed wall law

The condensed law (R2.2) is $\mathbf{k}_c = \mathbf{P}^\top\mathbf{K}_L\mathbf{P}$ with
$\mathbf{P} = [\mathbf{I};\ -\mathbf{K}_{rr}^{-1}\mathbf{K}_{rk}]$. Because the released
resultants $\mathbf{K}_{rr}\mathbf{e}_r + \mathbf{K}_{rk}\mathbf{e}_k$ are zero, the
terms in $\mathbf{P}'$ cancel and

\begin{equation*}
\mathbf{k}_c' = \mathbf{P}^\top\,\mathbf{K}_L'\,\mathbf{P}.
\tag{R8.4}
\end{equation*}

### 3.3 The section

The Saint-Venant solution (R2.10)–(R2.11) is two linear solves whose matrices
$\mathcal{K}$ and right-hand sides are linear in the wall laws. Differentiating each,

\begin{equation*}
\delta\mathbf{X}_j = \mathcal{K}^{-1}\left(\delta\mathbf{b}_j - \delta\mathcal{K}\,\mathbf{X}_j\right),
\qquad j = 0, 1,
\tag{R8.5}
\end{equation*}

gives the derivative of the warping fields and of $\boldsymbol\Phi$. Then from (R2.12)

\begin{equation*}
\mathbf{C}_s' = \int\left(\boldsymbol\Phi'^\top\mathbf{k}_c\boldsymbol\Phi + \boldsymbol\Phi^\top\mathbf{k}_c\boldsymbol\Phi' + \boldsymbol\Phi^\top\mathbf{k}_c'\boldsymbol\Phi\right)ds,
\qquad
\mathbf{K}' = -\mathbf{K}\,\mathbf{C}_s'\,\mathbf{K}.
\tag{R8.6}
\end{equation*}

The shortcut $\mathbf{C}_s' = -\int\boldsymbol\Phi^\top\mathbf{k}_c'\boldsymbol\Phi\,ds$ is not
exact here, because the rate-of-warping problem is not a minimum of the section energy.
The derivatives are computed in the engine frame A; the map of (R0.6) is constant, so in
frame B, where the section contract hands them out, they turn as the stiffness does.

The mass matrix (R2.15)–(R2.16) is linear in the wall mass moments, so its derivative
follows from §3.1 directly. The Benscoter warping (R4.2) is one more linear solve with the
same matrices and a $3 \times 3$ solve that removes its rigid part; both are
differentiated as (R8.5), and $\mathbf{K}_8$ and $\int m\,\omega^2$ follow by the product
rule. The second-order terms are linear in the wall law and in the strain fields.

### 3.4 Generalised beam theory

The distortional modes of [R5](R5_gbt.md) are eigenvectors of
$\mathbf{B}\mathbf{x} = \lambda\,\mathbf{C}\mathbf{x}$ and the shear-lag modes of
$\mathbf{E}\mathbf{x} = \mu\,\mathbf{A}\mathbf{x}$. For a simple eigenpair normalised by
$\mathbf{x}_i^\top\mathbf{C}\mathbf{x}_j = \delta_{ij}$ over the complete set,

\begin{equation*}
\mathbf{x}_i' = \sum_{j\ne i}\frac{\mathbf{x}_j^\top(\mathbf{B}' - \lambda_i\mathbf{C}')\mathbf{x}_i}{\lambda_i - \lambda_j}\,\mathbf{x}_j
- \tfrac12\left(\mathbf{x}_i^\top\mathbf{C}'\mathbf{x}_i\right)\mathbf{x}_i .
\tag{R8.7}
\end{equation*}

Only the components of $\mathbf{x}_i'$ outside the span of the modes kept are formed: a GBT
beam with one section does not see a change of basis within a block, its amplitudes being free.

### 3.5 The meshed section

For a ply angle the elements tagged with that ply turn: $\mathbf{C} = \mathbf{T}\mathbf{C}_m\mathbf{T}^\top$
with the Bond matrix $\mathbf{T}$ bilinear in the material axes $\mathbf{R}$, so
$\mathbf{C}' = \mathbf{T}'\mathbf{C}_m\mathbf{T}^\top + \mathbf{T}\mathbf{C}_m\mathbf{T}'^\top$.
A ply's tilt $\varphi$ (R3.1, `solid.layup_sensitivity.TiltParameter`, a parameter of the
meshed section only, since a thin wall has none) turns its elements the same way, with
$\mathbf{R}'$ the rate of the tilted axes: $\mathbf{d}_1' = -\sin\varphi\,\mathbf{x} + \cos\varphi\,\mathbf{n}$,
$\mathbf{e}_1' = \cos\theta\,\mathbf{d}_1'$, $\mathbf{e}_2' = -\sin\theta\,\mathbf{d}_1'$ and
$\mathbf{e}_3' = \mathbf{d}_1' \times \mathbf{s}$; the angle derivative of a tilted ply uses
$\mathbf{d}_1$ in place of $\mathbf{x}$. Tilt and angle derivatives match central
differences to 1e-5 (`tests/test_solid_general_material.py`).
For a thickness the nodes move with the velocity $\mathbf{V}$ of the mesh
(`SectionMesh.velocities`, consistent with (R8.1)), and at each quadrature point

\begin{equation*}
\mathbf{J}' = \nabla_\xi\mathbf{N}\,\mathbf{V},
\qquad
(w\det\mathbf{J})' = w\det\mathbf{J}\;\mathrm{tr}(\mathbf{J}^{-1}\mathbf{J}'),
\qquad
\mathbf{G}' = -\mathbf{J}^{-1}\mathbf{J}'\,\mathbf{G},
\tag{R8.8}
\end{equation*}

with $\mathbf{G} = \mathbf{J}^{-1}\nabla_\xi\mathbf{N}$ the shape-function gradients. The
matrices (R3.6) are sums of products of $w$, $\mathbf{B}$, $\mathbf{Z}$, $\mathbf{N}_x$ and
$\mathbf{C}$, so the product rule gives their derivatives, and (R8.5)–(R8.6) apply with
area integrals. Nodes tied to a master element keep their natural coordinates only if the
master moves with them; otherwise $\boldsymbol\xi' = \mathbf{J}^{-\top}(\mathbf{v}_{\text{node}} - \mathbf{N}\mathbf{V}_{\text{master}})$.

At a butt joint the master strip's end edge reaches the other wall's outer face, where one
of its nodes can land on the other wall's corner node. `SectionMesh.from_thin_walled` keeps
the two apart and ties the other wall's node into the master strip, as it does for any
thickness that moves them apart. Where the tied node sits on a node or edge two master
elements share (a ply interface), it passes into one element or the other as the thickness
grows or shrinks, and the tie weights have a kink there: the rate is the mean of the two
one-sided rates, which is what a central difference of rebuilt sections gives.

### 3.6 Ply stresses

Each step of R7 is differentiated with the forces fixed. The kept strains
$\mathbf{e}_k = \boldsymbol\Phi(s)\mathbf{F}$ change through $\boldsymbol\Phi'$ of §3.3. The
released strains (R7.2) change as

\begin{equation*}
\mathbf{e}_u' = -\mathbf{A}_{uu}^{-1}\left(\mathbf{A}_{uu}'\mathbf{e}_u + \mathbf{A}_{uk}'\mathbf{e}_k + \mathbf{A}_{uk}\mathbf{e}_k'\right),
\tag{R8.9}
\end{equation*}

on the walls of the parameter's laminate ($\mathbf{A}' = \mathbf{0}$ elsewhere). In (R7.4)
an angle changes $\bar{\mathbf{Q}}_k$ and $\mathbf{T}_\varepsilon$ of its own ply. A thickness
moves the sampling height,

\begin{equation*}
n' = \partial n_k + \xi\left(\partial n_{k+1} - \partial n_k\right),
\tag{R8.10}
\end{equation*}

so $\boldsymbol\varepsilon(n)' = \mathbf{e}_{1:3}' + n\,\mathbf{e}_{4:6}' + n'\,\mathbf{e}_{4:6}$.
The interlaminar integrals of (R7.5), written per ply as
$I_k(n) = a_k + \int_{n_k}^{n} c_k\,d\eta$ with $a_{k+1} = I_k(n_{k+1})$, change with the
integrand, with the lower limit and with the carried value,

\begin{equation*}
I_k'(n) = a_k' + \int_{n_k}^{n} c_k'\,d\eta - c_k(n_k)\,\partial n_k + c_k(n)\,n' .
\tag{R8.11}
\end{equation*}

All of these are linear in $\mathbf{F}$, so they assemble into the derivative of the
influence matrices, $\delta\boldsymbol\sigma_i = \mathbf{S}_i'\,\mathbf{F}$.

### 3.7 Exposures

For a criterion that is smooth at the stress state, the chain rule gives

\begin{equation*}
f_i' = \frac{\partial f}{\partial\boldsymbol\sigma}\bigg|_{\boldsymbol\sigma_i}\cdot\mathbf{S}_i'\,\mathbf{F},
\tag{R8.12}
\end{equation*}

with the stress gradient from laminate-constitutive-model. For Tsai–Wu, differentiating
$a\,RF^2 + b\,RF = 1$ gives $\partial f/\partial\boldsymbol\sigma = f^2\,(RF^2\,\nabla a + RF\,\nabla b)/(2a\,RF + b)$.
For maximum stress $f$ is the governing ratio, smooth while the governing component does
not change; Hashin's and Puck's gradients are smooth within one mode (and, for Puck, one
fracture plane), and laminate-constitutive-model gives them with the mode gap. The same gradient gives the sensitivity to the forces,
$\partial f_i/\partial\mathbf{F} = \mathbf{S}_i^\top\,\partial f/\partial\boldsymbol\sigma$, which
a beam solver chains with its own $\mathbf{F}'$.

### 3.8 The critical point and ties

The critical exposure $\max_i\max_c f_{c,i}$ is not differentiable where two points, two
criteria or two modes of one criterion are equal; there (R8.12) is one of the one-sided
derivatives. With the relative lead of the maximum over the runner-up,

\begin{equation*}
g = \frac{f_{\max} - f_{\text{second}}}{f_{\max}},
\tag{R8.13}
\end{equation*}

over points, over criteria and over modes, the derivative is flagged `near_tie` when any
$g$ falls below the tolerance (default $10^{-3}$). The margin derivative is
$MS' = -f'/f^2$.

### 3.9 Curved, twisted and tapered meshed sections

A meshed section on a curved, twisted or tapered beam (R12, R9 sections 3.5 and 3.6) is
solved from the same quadrature points as a straight one, built differently, so its
derivative starts from the derivative of the points, taken once for every geometry
(`solid.operator_derivative`, gap G0 of the parity plan), and goes through each solve by its
tangent.

**Points.** With (R8.8) for the plain point, the curved and twisted point
(R12.3) has the metric $\sqrt g = 1 - y k_3 + z k_2$ and the frame's turning
$\mathbf{R}_k$, linear in $y$, $z$ and $\mathbf{G}$. Its operators follow by the quotient rule:

\begin{equation*}
(\sqrt g)' = -y' k_3 + z' k_2,
\qquad
\Big(\frac{\mathbf{Z}}{\sqrt g}\Big)' = \frac{\mathbf{Z}'}{\sqrt g} - \frac{\mathbf{Z}(\sqrt g)'}{g},
\qquad
\Big(\mathbf{B} + \frac{\mathbf{R}_k}{\sqrt g}\Big)' = \mathbf{B}' + \frac{\mathbf{R}_k'}{\sqrt g} - \frac{\mathbf{R}_k(\sqrt g)'}{g},
\tag{R8.14}
\end{equation*}

and likewise $\mathbf{N}_x/\sqrt g$ and the weight $w\sqrt g$. On a tapered beam the point's
rate $\mathbf{r}' = \mathbf{N}\mathbf{R}'$ is held (a ply thickness changes by the same
amount at every station), the drift $\mathbf{r}'\cdot\nabla$ follows $\mathbf{G}'$, and the
fibre tilt is the smallest rotation taking $\mathbf{e}_x$ to $\mathbf{t} = (1, \mathbf{a})/|(1, \mathbf{a})|$,
$\mathbf{a} = \mathbf{r}'/\sqrt g$. Written as

\begin{equation*}
\mathbf{R} = \mathbf{I} + \mathbf{K} + \frac{\mathbf{K}^2}{1 + c},
\qquad
\mathbf{R}' = \mathbf{K}' + \frac{\mathbf{K}'\mathbf{K} + \mathbf{K}\mathbf{K}'}{1 + c} - \frac{\mathbf{K}^2 c'}{(1 + c)^2},
\tag{R8.15}
\end{equation*}

with $\mathbf{K}$ the cross-product matrix of $\mathbf{e}_x \times \mathbf{t}$ and $c = t_x$, it
is rational in $\mathbf{t}$, and $\mathbf{C} = \mathbf{T}_b\mathbf{C}_0\mathbf{T}_b^\top$ gains
$\mathbf{T}_b'\mathbf{C}_0\mathbf{T}_b^\top + \mathbf{T}_b\mathbf{C}_0\mathbf{T}_b'^\top$ through
the Bond matrix's bilinearity. The operators' rates along the beam (R9.7) are differentiated
the same way. Every point derivative matches five-point differences of the moved mesh to 1e-10.

**Solves.** Each solve is $\mathcal{S}_k[\mathbf{X}] = \mathcal{S}\mathbf{X} - \mathcal{N}_1\mathbf{X}\mathbf{T}_k - \mathcal{N}_2\mathbf{X}\mathbf{T}_k^2 = \mathbf{b}$
(R12.5) with $\mathbf{T}_k$ the forces' rate map, which a layup parameter does not change, so

\begin{equation*}
\mathcal{S}_k[\mathbf{X}'] = \mathbf{b}' - \mathcal{S}'\mathbf{X} + \mathcal{N}_1'\mathbf{X}\mathbf{T}_k + \mathcal{N}_2'\mathbf{X}\mathbf{T}_k^2,
\tag{R8.16}
\end{equation*}

on the factorisations the value already holds. The first-order taper (R9.7) is three such
solves in sequence and the second-order taper (R9 section 3.6) seven; each is written once
on value–derivative pairs, so the tangent follows the value step for step. The warping
constraint $\mathbf{D}^\top\mathbf{g} = 0$, $\mathbf{D} = \mathbf{T}^\top\mathbf{M}\,\mathbf{modes}$,
is the same span at every station, so on a moving mesh it moves with the nodes, and so does
its rate along a tapered beam: holding it would fix a different gauge along the beam, which
the tapered warping sees (1e-3 in the fields). On a curved beam the frame's turning strains
the rigid warping, so the constraint carries a load ($\boldsymbol\lambda \ne 0$) and its rate
enters the torsional warping's derivative as $-\mathbf{D}'\boldsymbol\lambda$.

The second-order taper's operator rates are five-point differences of the station moved
along the beam (R9 section 3.6). Their derivative is the same stencil of the moved
stations' exact derivatives, at the same step. The step scales with the section's size,
which a thickness changes, so differences of rebuilt sections see the stencil's
step-dependence too (1e-5 of the derivative); at a held step they agree to round-off.

A tapered section's restrained warping is its prismatic station's (R9 section 3.5), so its
Benscoter derivative is the station's, with the tapered 6 × 6's derivative in its leading block.

### 3.10 The damping matrix

The section's loss stiffness is $\mathbf{K}'' = \operatorname{Im}\mathbf{K}(\mathbf{C} + i\mathbf{C}'')$
(R16.3), the elastic section solved with complex moduli. Every step above is algebraic
in the moduli, so it holds in complex arithmetic and

\begin{equation*}
\frac{\partial\mathbf{K}''}{\partial p} = \operatorname{Im}\,\delta\mathbf{K}\big|_{\mathbf{C} + i\mathbf{C}'',\; \delta\mathbf{C} + i\,\delta\mathbf{C}''},
\tag{R8.17}
\end{equation*}

the derivative of section 3.5 (or 3.9) taken on the complex twin with the material rate
$\delta\mathbf{C} + i\,\delta\mathbf{C}''$. The loss stiffness turns with the ply as
$\mathbf{C}$ does, so an angle or a tilt gives $\delta\mathbf{C}''$ by (R8.8) with
$\mathbf{C}''$ for $\mathbf{C}$; a thickness moves the points of both alike. One complex
derivative solve per parameter, on a section whose materials carry loss factors.

### 3.11 Thermal, moisture and residual loads

The free beam under an eigenstress $\boldsymbol\tau = \mathbf{C}\boldsymbol\varepsilon_T$ is
one saddle solve (R14, section 3), $\mathcal{S}\mathbf{X} = \mathbf{b}$ with
$\mathbf{b} = (\mathbf{T}^\top\!\int\mathbf{B}^\top\boldsymbol\tau\,dA,\ \int\mathbf{Z}^\top\boldsymbol\tau\,dA,\ \mathbf{0})$.
Its derivative is the tangent of that solve,

\begin{equation*}
\mathcal{S}\mathbf{X}' = \mathbf{b}' - \mathcal{S}'\mathbf{X},
\qquad
\boldsymbol\tau' = \mathbf{C}'\boldsymbol\varepsilon_T + \mathbf{C}\boldsymbol\varepsilon_T',
\tag{R8.18}
\end{equation*}

with $\mathcal{S}'$ the operator's derivative of section 3.5 (3.9 on a curved or twisted
section, the constraint moving with the nodes) and $\mathbf{b}'$ from the point rates.
The free strain $\boldsymbol\varepsilon_T$ is the load's own data, a closed form of the
point (the expansion vectors turned to the ply, a field over the section, a profile across
the ply); it turns with an angle or a tilt and, under a thickness, is read where the point
has moved. Its derivative is the five-point difference of that closed form at the turned or
moved point (no solve inside, round-off $10^{-9}$). The stresses
$\mathbf{C}(\mathbf{Z}\boldsymbol\psi_T + \mathbf{B}\mathbf{g}_T - \boldsymbol\varepsilon_T)$
follow by the product rule, and a superposed thermal load's exposures by (R8.12) with
$\mathbf{S}'\mathbf{F} + \sum_k a_k\,\boldsymbol\sigma_k'$ for the amplitudes $a_k$.
A tapered section's free beam is solved along its span by the load solver (R14 section 3f),
whose derivative comes with the spectrum's.

## 4. Algorithm

1. Differentiate the laminate (R8.2)–(R8.3) and the condensed law (R8.4) of the
   parameter's laminate only.
2. Assemble $\delta\mathcal{K}$ and $\delta\mathbf{b}$, solve (R8.5) with the factorisation
   of $\mathcal{K}$ already held, form (R8.6), the mass, Benscoter and second-order derivatives.
   On a curved, twisted or tapered meshed section, differentiate the points (R8.14)–(R8.15),
   assemble the matrices' derivatives and solve the tangents (R8.16). With loss factors,
   repeat step 2 on the complex twin for the damping matrix (R8.17). A thermal load's free
   beam takes one more tangent solve (R8.18).
3. For the stresses, rerun the recovery of R7 for the unit forces with (R8.9)–(R8.11)
   alongside, giving $\mathbf{S}_i'$.
4. For exposures, evaluate the criteria and their stress gradients once per force set and
   reuse them for every parameter (R8.12); find the critical point and its gaps (R8.13).

## 5. Implementation

`thin_walled.layup_sensitivity`: `LayupParameter`, `laminate_derivative` (R8.1)–(R8.3),
`wall_law_derivative` (R8.4), `section_derivative` (R8.5)–(R8.6), `gbt_section_derivative`
(R8.7), `section_analysis_derivative` (the station's `SectionAnalysis`, frame B). `solid.layup_sensitivity`:
`material_derivative`, `solid_section_derivative` (R8.8). `solid.operator_derivative`:
`point_rates` (R8.14)–(R8.15), `matrices_rate`, `constraint_rate` and the solve tangents (R8.16);
`SectionDerivative.damping` (R8.17). `solid.hygrothermal_derivative.hygrothermal_derivative`
and `SectionStrength.load_influence_derivative`, `derivative(loads=)` (R8.18). `thin_walled.stress_derivative.wall_point_stress_derivative`
(R8.9)–(R8.11) and `solid.layup_sensitivity.point_stress_derivative`.
`SectionStrength.influence_derivative`, `stress_derivative`, `gradients`, `derivative`,
`derivatives` (R8.12); `SectionStrengthDerivative.critical` and `CriticalDerivative` (R8.13).

## 6. Limits

- A1: a thickness change grows the stack about the mid-surface; a stack grown from one
  face (a mould line) differs by a rigid offset of the wall that is not modelled.
- A2: wall mid-lines do not move with thickness. The meshed section moves its nodes, so
  the two models' derivatives agree only as the walls get thin.
- A3: forces fixed; the beam solver adds $\partial f/\partial\mathbf{F}\cdot\mathbf{F}'$.
- Every criterion has a derivative (`ply_failure.GRADIENT_CRITERIA`); maximum stress and
  Tsai–Wu are the default (`DEFAULT_GRADIENT_CRITERIA`), and Hashin and Puck are asked for
  by name. Their mode switches (a Hashin mode or stress sign, a Puck mode or fracture
  plane) are kinks, flagged through the mode gap of (R8.13).
- (R8.7) needs simple eigenvalues; repeated eigenvalues inside a kept block do not matter,
  across the block boundary they do.
- At a tie the derivative is one-sided; aggregate over points (a KS function, say) in the
  optimiser.
- A tapered section's node rates $\mathbf{R}'$ are held, so a thickness derivative assumes
  the ply changes by the same amount along the beam; a ply that thins along the span also
  changes $\mathbf{R}'$, which `operator_derivative.point_rates(velocity_rates=)` takes but
  no mesh supplies yet.
- The second-order taper's derivative is that of its differenced operator rates at a held
  step (section 3.9).
- Lateral (distributed) loads, and thermal loads on a tapered section, are solved by the
  load solver on the spectrum's central basis; their derivatives come with the spectrum's
  (B3.3 of the parity plan) and refuse until then, as do a thin-walled check's superposed loads (B3.5).

## 7. Verification

`tests/test_section_contract_v2.py`: `test_section_analysis_derivative_matches_central_differences`
for angles and thicknesses. `tests/test_solid_layup_sensitivity.py`: angle derivatives
against finite differences, thickness derivatives against rebuilt sections, through tied
junctions, the isotropic box's axial-stiffness rate equal to its perimeter times $E$, and the
meshed and thin-walled thickness derivatives in agreement. `tests/test_strength_layup_derivative.py`:
influence and exposure derivatives against rebuilt sections, thin-walled and meshed; zero
for a laminate the section does not use; a thicker $0^\circ$ ply lowering the peak fibre
stress; the critical derivative; a tie flagged between equal points; force gradients
against finite differences. `tests/test_taper.py`: derivatives of tapered sections.
`tests/test_coverage_grid.py`: `test_every_derivative_on_every_geometry` checks the 6 × 6,
mass, Benscoter and second-order derivatives and the ply stresses for a ply's angle,
thickness and tilt on straight, curved, twisted, tapered (first and second order) sections
and their combinations, against five-point differences of the rebuilt section, to 3e-5.
The damping matrix's derivative is checked the same way, to 3e-5 plus the complex solves'
round-off ($3\times10^{-8}$ of the loss stiffness over the step, which the curved tilt reaches).
The thermal free beam (strains, forces, ply stresses) and the superposed thermal ply
stresses under a temperature field linear over the section are checked the same way on the
untapered geometries, and refuse on the tapered ones. `tests/test_hygrothermal_derivative.py`:
Tsai–Wu exposure derivatives with a superposed thermal load against differences of the
rebuilt check, to 1e-5.

The measured errors are tabulated in [V6](../v/V6_strength_derivatives.md).

Worked example 44 checks the stiffness, mass, Benscoter and second-order derivatives of a
composite box with butt-jointed corners on both engines against rebuilt sections, to 1e-5
(1e-4 for the second-order terms) for every ply angle and thickness. Until SM-003
([#155](https://github.com/samhughes-fea/anisotropic-section-model/issues/155)) was fixed,
the 2D mesh's butt joints put up to 0.3 % into the thickness derivatives of outer plies.

## 8. References

{cite:t}`jones1999` for the laminate; laminate-constitutive-model's
[R9](https://samhughes-fea.github.io/laminate-constitutive-model/r/R9_failure.html) for the
exposure gradients.
