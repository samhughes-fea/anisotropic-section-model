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
2. **Assumption A1 (what stays in place).** A change of thickness keeps the laminate's
   mid-plane where it is, at its `offset` from the wall's mid-line. With interfaces $n_0 < \dots < n_N$,
   interface $j$ moves by

   \begin{equation*}
   \frac{\partial n_j}{\partial t_k} = [\,j > k\,] + s, \qquad s = -\tfrac12 .
   \tag{R8.1}
   \end{equation*}

   A skin or cap of a blade keeps its outer face on the outer mould line instead: built
   again with a thicker ply, its mid-plane moves inward by half the change. Its parameter
   has `fixed_surface="top"` (plies are listed from the inside out) and $s = -1$;
   `"bottom"` has $s = 0$. That is (R8.1) plus $\partial o/\partial t_k = s + \tfrac12$ on the
   laminate's offset $o$, so everything below that takes an interface's rate takes either.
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
(`SectionMesh.velocities`, consistent with (R8.1) and with the surface each laminate keeps,
`SectionMesh.fixed_surfaces`), and at each quadrature point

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

`SectionMesh.from_thin_walled` shares the nodes of a web's foot with the face it stands on, and
the lines of nodes under it move with both walls' plies, so most of its meshes have no ties.
Where walls are still tied, a node of the master strip can land on a node of the other wall's end. The mesher keeps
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
A tapered section's free beam is solved along its span by the load solver (R14 section 3f);
its derivative is that solver's, section 3.14, with $\mathbf{C}'\boldsymbol\varepsilon_T$,
$\mathbf{C}\boldsymbol\varepsilon_T'$ and the bond rate of a tilted ply in the load.

### 3.12 Mode bases

The beam basis is $\boldsymbol\Phi = \mathbf{E}\mathbf{R}^{-1}$ with $\mathbf{F}$ the
section's fields taken off the plane fields $\mathbf{P}$ in the metric $\mathbf{G}$ and
$\mathbf{F} = \mathbf{E}\mathbf{R}$ its Cholesky-QR factorisation,
$\mathbf{S} = \mathbf{F}^\top\mathbf{G}\mathbf{F} = \mathbf{R}^\top\mathbf{R}$. With
$\mathbf{F}'$ from the solve tangents of sections 3.5 and 3.9 and the projection's own rate,

\begin{equation*}
\mathbf{R}' = \Big\lfloor \mathbf{R}^{-\top}\mathbf{S}'\mathbf{R}^{-1} \Big\rfloor\,\mathbf{R},
\qquad
\mathbf{E}' = (\mathbf{F}' - \mathbf{E}\mathbf{R}')\,\mathbf{R}^{-1},
\tag{R8.19}
\end{equation*}

where $\lfloor\cdot\rfloor$ keeps the upper triangle and halves its diagonal. Every reduced
matrix $\boldsymbol\Phi^\top\mathbf{X}\boldsymbol\Phi$ (stiffness, mass, mass blocks,
damping, geometric stiffness, the tapered $x$-rates) and every load vector
$\boldsymbol\Phi^\top\mathbf{f}$ follows by the product rule with $\mathbf{X}'$ assembled
from the point rates. A tapered load's span rate is a central difference over stations moved
along the beam; its derivative is the same difference of the moved stations' derivatives at a
held step.

The spectral basis adds the decaying fields $\mathbf{E}_d$, eigenvectors of a symmetric
pencil fixed only up to a turn inside each kept cluster. The derivative takes the
parallel-transport gauge, the one with no turn,

\begin{equation*}
\mathbf{E}_d^\top\mathbf{G}\,\mathbf{E}_d' = -\tfrac12\,\mathbf{E}_d^\top\mathbf{G}'\mathbf{E}_d,
\tag{R8.20}
\end{equation*}

so the derivative of a basis rebuilt at a moved parameter matches it after an orthogonal
Procrustes turn of the decaying block. Reduced matrices of the spectral basis are invariant
to that turn.

The solid-GBT basis orthonormalises five groups in order (axial warping, Poisson warping,
distortion, distortional warping, Poisson companions; R5 section 3.6), each through its
span. With $\mathbf{F}_k$ a set that spans group $k$ and changes smoothly, $\mathbf{R}_k$ its
part G-orthogonal to the plane fields $\mathbf{P}$ and the groups before it ($\mathbf{B}$),
and $\mathbf{R}_k = \mathbf{E}_k\mathbf{C}_k$, the block moves by

\begin{equation*}
\mathbf{E}_k' = \mathbf{P}\mathbf{a} + \mathbf{B}\mathbf{b} - \tfrac12\mathbf{E}_k\mathbf{E}_k^\top\mathbf{G}'\mathbf{E}_k
+ (\mathbf{I} - \boldsymbol\Pi_k)\,(\mathbf{F}_k' - \mathbf{P}'\mathbf{c}_P - \mathbf{B}'\mathbf{c}_B)\,\mathbf{C}_k^{+},
\tag{R8.20a}
\end{equation*}

with $\mathbf{a}$ and $\mathbf{b}$ from the G-orthogonality to $\mathbf{P}$ and $\mathbf{B}$,
$\mathbf{c}_P$, $\mathbf{c}_B$ the coefficients of that projection and $\boldsymbol\Pi_k$ the
projector on $[\mathbf{P}, \mathbf{B}, \mathbf{E}_k]$. The spanning sets are the axial
warping before its Löwdin turn; the distortional eigenvectors of the in-plane problem on the
complement of the rigid motions, $\mathbf{K}\mathbf{x} - \mathbf{M}\mathbf{R}\boldsymbol\mu = \lambda\mathbf{M}\mathbf{x}$,
$\mathbf{R}^\top\mathbf{M}\mathbf{x} = 0$, by one bordered solve each; and the tangents of the
solves for their axial warping, its rigid and torsion corrections and the companions. Each
group of a rebuilt basis compares after its own Procrustes turn.

### 3.13 The spectrum

An eigenpair of the pencil $\mathbf{Q}(\lambda) = \mathbf{E} + \lambda\hat{\mathbf{G}} - \lambda^2\hat{\mathbf{M}}$
(R13.4) moves by the bordered solve

\begin{equation*}
\begin{bmatrix} \mathbf{Q} & \partial_\lambda\mathbf{Q}\,\boldsymbol\varphi \\ \boldsymbol\varphi^{\mathsf H}\mathbf{A} & 0 \end{bmatrix}
\begin{bmatrix} \boldsymbol\varphi' \\ \lambda' \end{bmatrix}
= \begin{bmatrix} -\mathbf{Q}'\boldsymbol\varphi \\ \tfrac12\boldsymbol\varphi^{\mathsf H}\mathbf{A}'\boldsymbol\varphi \end{bmatrix},
\tag{R8.21}
\end{equation*}

with $\mathbf{Q}'$ assembled from the point rates and $\mathbf{A}$ the area metric that
normalises the mode ($\boldsymbol\varphi^{\mathsf H}\mathbf{A}\boldsymbol\varphi = 1$). The
phase is held, $\operatorname{Im}\boldsymbol\varphi^{\mathsf H}\mathbf{A}\boldsymbol\varphi' = 0$.
Eigenvalues must be simple; a mode in a cluster refuses.

On a tapered section a mode's first-order terms (R13 sections 6c, 6d) are ratios
$-\boldsymbol\psi^\top(\cdot)\boldsymbol\varphi / \boldsymbol\psi^\top\partial_\lambda\mathbf{Q}\boldsymbol\varphi$
against the left vector $\boldsymbol\psi$ at $-\lambda$, whose scale cancels, and the
transport also holds $\boldsymbol\varphi_x$, a bordered solve along the beam. Their
derivatives follow by the product rule with the eigenpair's rate at
$\boldsymbol\varphi^\top\mathbf{A}\boldsymbol\varphi = 1$, $\boldsymbol\psi$'s rate from the
transposed pencil, the taper rates' derivatives and the tangent of the bordered solve.

### 3.14 Lateral loads

The load solver (R15) fits the load's particular solution in the central space
$\mathbf{V} = \operatorname{orth}[\boldsymbol\Phi;\ L\boldsymbol\Phi\mathbf{A}]$ with bordered
solves. Their derivatives are tangents of the same solves,
$\mathbf{x}' = \mathbf{K}^{-1}(\mathbf{b}' - \mathbf{K}'\mathbf{x})$, with $\mathbf{V}'$ the
rate of an orthonormal basis,
$\mathbf{V}' \leftarrow \mathbf{V}' - \tfrac12\mathbf{V}(\mathbf{V}^\top\mathbf{V}' + \mathbf{V}'^\top\mathbf{V})$.
The fits that zero the end forces are minimum-norm in $\mathbf{V}$, and on a tapered section
that choice reaches the stresses at $O(\text{taper}^2)$, so their derivative is the exact
one of the minimum-norm solution $\mathbf{a} = \mathbf{A}^\top\mathbf{y}$,

\begin{equation*}
\mathbf{a}' = \mathbf{H}^{-1}\mathbf{A}^\top\mathbf{y}' + \big(\mathbf{H}^{-1}\big)'\mathbf{A}^\top\mathbf{y}
+ \mathbf{H}^{-1}\mathbf{A}'^\top\mathbf{y},
\qquad \mathbf{H}' = \frac{2L'}{L}\,\mathbf{V}_d^\top\mathbf{V}_d,
\tag{R8.22}
\end{equation*}

the norm's weight moving with the length $L$ of the section, which a thickness changes. A
tapered section sums the two Taylor series of R15 section 6b (16 terms), each term the
tangent of its solve.

### 3.15 End zones

An end zone's stresses are a sum over decaying modes and are invariant to each mode's phase.
The zone's pencil is formed from the full operators, $\mathbf{E} = \mathbf{T}^\top\mathbf{K}_{ss}\mathbf{T}$,
$\mathbf{C} = \mathbf{T}^\top\mathbf{K}_{xs}\mathbf{T}$, $\mathbf{M} = \mathbf{T}^\top\mathbf{K}_{xx}\mathbf{T}$,
$\mathbf{G} = \mathbf{C}^\top - \mathbf{C}$, and its eigenpairs move by (R8.21). The
amplitudes that cancel the free or clamped end's residual are a small linear solve whose
tangent gives their rates, and the stresses at a distance $x$ from the end follow by the
product rule with $\lambda'x$ in each exponential.

### 3.16 The station's contract

A beam code reads a station's section through `SectionAnalysis` (frame B) and its
derivative through `section_analysis_derivative`. Every field of the derivative is the
engine field's derivative mapped by the same constant signed permutation as the field
itself, so it needs no new derivation: the 6 × 6 (its taper and turning frame in, on a
section solved with `initial_curvature` or `taper_rates`), the classical stiffness
($\delta\mathbf{C} = -\mathbf{C}\,\delta\mathbf{F}_c\,\mathbf{C}$), mass, Benscoter,
second-order and damping terms (R8.6), (R8.16), (R8.17); the mode basis' stiffness, mass,
mass blocks, geometric stiffness, load vectors and tapered rates (R8.19)–(R8.20a), mapped as
`ModeBasis.mapped` maps the basis; and each named thermal load's free beam strains and
forces (R8.18), mapped as `SectionAnalysis.hygrothermal`. `solid_section_derivative` takes
`SectionAnalysis.from_solid`'s `mode_basis` and `hygrothermal` arguments so that the two
describe the same basis and loads; `section_analysis_derivative` refuses a mismatch.

### 3.17 Curved and twisted thin-walled sections

A thin-walled section solved with `initial_curvature` has the stiffness
$\mathbf{K} = \mathbf{K}_s + \mathbf{F}_k^{-1} - \mathbf{F}_0^{-1}$: the straight section's
plus the change of the ring model ([R12](R12_initial_curvature.md) section 8) from zero rates
to $k$. The ring model's flexibility solves the same Sylvester system as the meshed
section, $\mathbf{S}\mathbf{X} - \mathbf{N}_1\mathbf{X}\mathbf{T}_k - \mathbf{N}_2\mathbf{X}\mathbf{T}_k^2 = \mathbf{J}$,
with every operator linear in the walls' full $\mathbf{ABD}$ and the constraints (the rigid
warping against $\int t\,\mathbf{N}_x^\top\mathbf{N}_x$ and the ring's mean motion over the
wall area) linear in the wall thickness. So

\begin{equation*}
\mathbf{S}\mathbf{X}' - \mathbf{N}_1\mathbf{X}'\mathbf{T}_k - \mathbf{N}_2\mathbf{X}'\mathbf{T}_k^2
= -(\mathbf{S}'\mathbf{X} - \mathbf{N}_1'\mathbf{X}\mathbf{T}_k - \mathbf{N}_2'\mathbf{X}\mathbf{T}_k^2),
\qquad
\mathbf{F}' = \int(\boldsymbol\Phi'^\top\mathbf{K}\boldsymbol\Phi + \boldsymbol\Phi^\top\mathbf{K}\boldsymbol\Phi'
+ \boldsymbol\Phi^\top\mathbf{ABD}'\boldsymbol\Phi),
\tag{R8.23}
\end{equation*}

on the same Schur solver, with $\mathbf{S}'$ carrying the constraints' rates against the
solution's multipliers: on a curved or twisted beam the rigid warping is not free of energy,
so the constraints' gauge reaches the stiffness (holding it gives errors of 1e-4 under a
thickness). The constraint is assembled unorthonormalised, $\mathbf{D} = \mathbf{M}_2\mathbf{R}\mathbf{V}/s$ with
the base section's singular vectors held: the same span, so the same solution, and linear
in the thickness. Then $\mathbf{K}' = \mathbf{K}_s' - \mathbf{F}_k^{-1}\mathbf{F}_k'\mathbf{F}_k^{-1}
+ \mathbf{F}_0^{-1}\mathbf{F}_0'\mathbf{F}_0^{-1}$, the flexibility's derivative is
$-\mathbf{F}\mathbf{K}'\mathbf{F}$, and the mass with the metric $1 - yk_3 + zk_2$ is a sum of
the walls' mass moments $\int\rho\,n^j$, $j \le 3$, whose rates follow the interfaces.
The straight section's own constraint moves with the thickness the same way, which its free
beam's shear strains see (section 3.18).

### 3.18 Thin-walled thermal loads

The thin-walled free beam (R14) is one saddle solve with the walls' condensed free resultants
$\mathbf{h}_c = \mathbf{h}_k - \mathbf{ABD}_{kr}\mathbf{ABD}_{rr}^{-1}\mathbf{h}_r$ on the right.
Its tangent is

\begin{equation*}
\mathcal{K}\mathbf{X}' = \mathbf{b}' - \mathcal{K}'\mathbf{X},\qquad
\mathbf{h}_c' = \mathbf{h}_k' - \mathbf{ABD}_{kr}'\mathbf{a} - \mathbf{ABD}_{kr}\mathbf{ABD}_{rr}^{-1}(\mathbf{h}_r' - \mathbf{ABD}_{rr}'\mathbf{a}),
\quad \mathbf{a} = \mathbf{ABD}_{rr}^{-1}\mathbf{h}_r,
\tag{R8.24}
\end{equation*}

with $\mathbf{h}'$ laminate-constitutive-model's `free_resultant_derivatives` (the load held
at the wall's mid-line point) and $\mathcal{K}'$ (R8.5) plus the warping constraint's rate
against the multipliers $\boldsymbol\lambda = \mathbf{D}^\top(\mathbf{b}_w - \mathbf{E}\mathbf{w} - \mathbf{R}\boldsymbol\psi)$.
The forces follow as $\mathbf{F}_T' = \mathbf{K}'\boldsymbol\psi_T + \mathbf{K}\boldsymbol\psi_T'$.
A check's superposed thermal ply stresses take $\boldsymbol\psi_T'$ and the warping's rate in
(R8.9), the free resultants' rates in the mid-surface strains ((R8.10) with
$\mathbf{ABD}\,\mathbf{e} - \mathbf{h}$), and the free strain's polynomials through the plies,
a closed form of the plies' angles and interfaces with no solve inside, by their five-point
difference on the changed stack (exact to round-off, as (R8.18)); the stresses net of the
free strain and the interlaminar integrals then follow as (R8.11).

### 3.19 Mindlin walls in GBT

With `wall_theory="mindlin"` each frame element interpolates $w$ and $\theta$ exactly for
$\phi = 6D/S$, with $D$ the ring-bending entry of the GBT law and $S$ the ring's transverse
shear stiffness (laminate-constitutive-model's `transverse_shear_matrix`). So the mode
fields move with the layup at fixed frame DOFs as well:
$\mathbf{A} = \mathbf{M}(\phi)^{-1}$ gives

\begin{equation*}
\mathbf{A}' = -\mathbf{A}\,\mathbf{M}'\mathbf{A},\qquad
\gamma' = -(\phi'\mathbf{A}_3 + \phi\mathbf{A}_3'),\qquad
\phi' = 6\left(\frac{D'}{S} - \frac{D S'}{S^2}\right),
\tag{R8.25}
\end{equation*}

with $S'$ from laminate-constitutive-model's `transverse_shear_derivatives` (its R12.15–R12.16).
These field rates enter $\mathbf{C}'$ and $\mathbf{B}'$ of (R8.7), with the shear energy
$S\gamma^2$ and its rate, and the GBT stiffness, mass and geometric tensors by the product
rule. The admissible space (inextensible, no membrane shear) and the rigid modes do not
depend on $\phi$.

### 3.20 Walls that end at each other's faces

With `junctions="faces"` (R2 §3.11) a ply changes the section twice: through the wall laws, as
above, and through the faces the walls end at. A cap ply moves the end of every web that stands
on the cap; a web ply widens its own foot and, where the web leans, moves the station of the
cap it stands on; any ply of either changes the slip of the foot (R2.13). Write the section's
matrices as $\mathbf{M}(\mathbf{L}, \mathbf{e})$, with $\mathbf{L}$ the wall laws and
$\mathbf{e}$ the walls' ends, link arms and slip stiffnesses, all functions of the layups:

$$
\mathbf{M}' = \left.\frac{\partial\mathbf{M}}{\partial\mathbf{L}}\right|_{\mathbf{e}}\mathbf{L}'
 + \left.\frac{\partial\mathbf{M}}{\partial\mathbf{e}}\right|_{\mathbf{L}}\mathbf{e}'.
\tag{R8.26}
$$

The first term is (R8.7), exact, integrated over each wall's own material. The second is a
central difference of the assembled matrices between two copies of the section whose ends come
from the layup stepped either way ($10^{-4}$ of the ply's thickness, or $10^{-3}$ degrees)
with the laws held: the ends are closed forms of the layups with no solve inside, and the
matrices are smooth in them, so the difference is good to about eight digits. The same split
gives the rates of the mass integrals and of the warping energy. A step that would change the
mesh (a leaning foot crossing an element end) refuses.

The response to a thermal load (§3.18) and the ply stresses (§3.6) split the same way: the
first term is their derivative with the ends held, the second the difference of the two
copies' own responses and stresses, their laws and free resultants held. A sampling point of
a strength check keeps its fraction of its wall's own span, as it keeps its fraction through
its ply, so a point at the end of a web moves with the face the web ends at.

### 3.21 Shear-deformable walls

On the walls of [R2](R2_coupled_thin_walled.md) section 3.12 (`solid.WallMesh`) a ply's thickness moves more than its own
faces: the heights of the plies above it, the laws of the corners and joints its wall meets (each the solution of a small 2D
section), the ends of the walls that stand on it, a ramp's far laminate and a curved wall's thickening. An angle changes all
of these but the geometry. Every output $X$ is therefore differenced on walls drawn anew with the ply changed by $h$:

$$
\partial X = \frac{X(-2h) - 8X(-h) + 8X(h) - X(2h)}{12h} + O(h^4)
\tag{R8.27}
$$

with $h = 0.05°$ for an angle or a tilt and $3\times10^{-4}$ of the ply for a thickness. The steps are set by the mode bases,
whose nearly dependent fields can turn by much of themselves in a degree (section 6). The surface that the
parameter's `fixed_surface` names is held (A1), the laminate's offset by default, and so are the taper's rates and a load's nodal forces. A section on walls has some hundred unknowns, so the
four sections cost less than one solve of a 2D mesh; they are kept with the analysis, and the outputs of one ply share them.

Modes and fields are brought to the station's own gauge before they are differenced: each mode is paired with the nearest
eigenvalue and turned to the phase with $\boldsymbol\phi_0^H\mathbf{A}\boldsymbol\phi$ real, and a spectral basis' decaying
fields by the orthogonal matrix that brings them nearest to the station's in the area metric. These are the gauges of
sections 3.12 and 3.13.

On a 0.4 m × 0.2 m box of [20/−20/−20/20] T300/5208, 4 mm thick, the derivatives against the exact ones of a 2D mesh are
within 2 % (angle) and 0.6 % (thickness) of the largest entry of the 6 × 6, scaled by its diagonal, 0.3 % in the twist of cooling, 1 % in the slowest
decaying pair, 1 % in the strains of weight and 1 % in a ply's mean stresses. Decaying modes that the walls get wrong by an
error that grows with the thickness squared have a thickness derivative wrong by twice that error over the thickness: a
mode 1 % off at 4 mm is some 20 per metre off.

With `fixed_surface="top"` or `"bottom"` a thicker wall also moves, and the walls it meets get longer or shorter. Walls that run to
their section points (`junctions="points"`, the default) do not follow that: the bending and torsion derivatives move with the surface and `EA`'s
does not. With `junctions="faces"` the walls end where the others' faces are, and `EA`'s moves too. On a 0.3 m × 0.2 m box the
derivative of `EA` with a ply of its 4 mm sides goes from 9.3 (mid-plane held) to 5.9 (top) and 12.3 per metre (bottom) of `EA`, and on
the 2D mesh from 7.7 to 4.5 and 10.9.

### 3.22 The pretwist coupling of a 2D section

The solved pretwist rate $\mathbf K_1$ ([R9](R9_pretwist_taper.md) section 3.10) is a difference of two sections solved on beams twisted at
$\pm h$. Its derivative is the same difference of their exact derivatives (section 3.17):

\begin{equation*}
\frac{\partial\mathbf K_1}{\partial p} = \frac{1}{2h}\left(\frac{\partial\mathbf K(h)}{\partial p}
 - \frac{\partial\mathbf K(-h)}{\partial p}\right).
\tag{R8.28}
\end{equation*}

The pretwisted section is not linear in the section's matrices, unlike one that takes (R9.2): the classical stiffness takes the rate through
the strains $\mathbf P$ of a shear-rigid beam, and the twist stiffness (R9.17) through the coupling, the centroid and the shear
centre. That of (R9.17) is taken by a complex step, exact to round-off. For the first, with $\mathbf F = \mathbf K^{-1}$ and $c$ the classical rows, $\mathbf P = \mathbf F_{:c}\mathbf F_{cc}^{-1}$, so

\begin{equation*}
\partial\mathbf P = \left(\partial\mathbf F_{:c} - \mathbf P\,\partial\mathbf F_{cc}\right)\mathbf F_{cc}^{-1},\qquad
\partial\mathbf F = -\mathbf F\,\partial\mathbf K\,\mathbf F .
\tag{R8.29}
\end{equation*}

`SectionAnalysisDerivative.with_pretwist` does this. Filling a copy of the section with its derivative and pretwisting that would be wrong.

## 4. Algorithm

1. Differentiate the laminate (R8.2)–(R8.3) and the condensed law (R8.4) of the
   parameter's laminate only.
2. Assemble $\delta\mathcal{K}$ and $\delta\mathbf{b}$, solve (R8.5) with the factorisation
   of $\mathcal{K}$ already held, form (R8.6), the mass, Benscoter and second-order derivatives.
   On a curved, twisted or tapered meshed section, differentiate the points (R8.14)–(R8.15),
   assemble the matrices' derivatives and solve the tangents (R8.16). With loss factors,
   repeat step 2 on the complex twin for the damping matrix (R8.17). A thermal load's free
   beam takes one more tangent solve (R8.18). Mode bases, the spectrum, lateral loads and
   end zones differentiate their own solves the same way (R8.19)–(R8.22). The thin-walled
   engine's curved and twisted sections take the ring model's tangent (R8.23), its free beam
   (R8.24) and Mindlin GBT walls their field rates (R8.25).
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
and `SectionStrength.load_influence_derivative`, `derivative(loads=)` (R8.18).
`solid.mode_basis_derivative.mode_basis_derivative` (R8.19)–(R8.20a),
`solid.spectrum_derivative.spectrum_derivative` (R8.21, and a tapered mode's first-order terms),
`solid.section_loads_derivative.section_load_derivative` (R8.22) and
`solid.end_zone_derivative.end_zone_derivative` (section 3.15); `solid_section_derivative(mode_basis=,
hygrothermal=)` and `SectionDerivative.mode_basis`, `hygrothermal`, passed on by
`section_analysis_derivative` (section 3.16). `thin_walled.stress_derivative.wall_point_stress_derivative`
(R8.9)–(R8.11) and `solid.layup_sensitivity.point_stress_derivative`.
`thin_walled.initial_curvature.curved_stiffness_derivative` (R8.23),
`thin_walled.hygrothermal_derivative.hygrothermal_derivative`, `section_derivative(hygrothermal=)`
and `wall_point_stress_derivative(state_field=)` (R8.24), `CrossSectionModes._field_rates`
with `gbt_section_derivative` (R8.25).
`SectionStrength.influence_derivative`, `stress_derivative`, `gradients`, `derivative`,
`derivatives` (R8.12); `SectionStrengthDerivative.critical` and `CriticalDerivative` (R8.13).
`solid.wall_layup_derivative` (R8.27) stands behind the functions of `solid` for a `WallMesh`, and
`WallMesh.with_ply_change` draws the walls anew.

## 6. Limits

- A1: a thickness parameter holds the laminate's mid-plane unless its `fixed_surface` says
  otherwise. On skins and caps with a fixed outer shape the default is therefore the wrong
  derivative, until `fixed_surface` is set. `ThinWalledSection.fixed_surfaces` gives the surface each laminate of a section
  cut from a blade keeps. On a section with 8 mm caps the two differ by 8 % in the flapwise
  bending stiffness's derivative and by 29 % in the torsional one's for a cap ply. A 2D mesh
  carries the choice in its node velocities (`SectionMesh.from_thin_walled(fixed_surfaces=)`),
  so a parameter that asks for another surface there is refused.
- A trailing edge pressed into its depth (`thin_walled.trailing_edge_bond`) scales its plies
  to a fixed total, which no single ply's thickness parameter follows. On a NACA 0012 with 9 mm
  skins the derivatives of the other walls add up to 6 % less than the section built again in the
  chordwise bending stiffness and 10 % less in $GJ$ ([V16](../v/V16_trailing_edge.md)). On a geometry kernel
  mesh the node rates do not follow the pressed skins either (D6 SM-036).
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
- A thin-walled section solved with `initial_curvature` has no wall strains, Benscoter,
  second-order or thermal terms (the section's own refusals), so neither have their
  derivatives. A taper coupling given only as numbers (a `[Section_Taper]` row without its
  `[Section_Taper_Laminate]` split) does not say which walls carry it, so it has no layup
  derivative: `section_analysis_derivative` raises `ValueError`.
- The ring shear stiffness's derivative covers laminate-constitutive-model's `FSDTModel`
  (fixed or equilibrium factor) and `CLPTModel`; a Mindlin GBT with another `shear_model`
  raises its `NotImplementedError`.
- The solid-GBT basis keeps an axial warping field nearly dependent on the others (1e-5 of
  its size on the grid's box). Its span turns fast with the ply, so the basis is exact to
  first order but far from linear: differences of rebuilt bases need steps of 0.05° of angle
  and 0.0015° of tilt.
- On shear-deformable walls the derivatives are differences (R8.27) and need walls made by
  `WallMesh.from_thin_walled`.
- A tapered spectrum's first-order terms need simple eigenvalues.
- The derivatives are exact, but a blade cut solved on a tapered and curved or twisted beam
  carries round-off in its 6 × 6 and mode basis (up to 2e-7) and its thermal free beam (up to
  5e-6), so differences of rebuilt cuts check them only to that level over the step. Elements
  a few micrometres wide raise it by two orders (SM-020).
- The spectral basis and the spectrum need the kept decaying eigenvalues to be apart from
  the dropped ones; a cluster that straddles the cut has no derivative.

## 7. Verification

[V17](../v/V17_anba4_derivatives.md) checks the derivatives of a straight 2D-meshed section (6 × 6, mass,
ply stresses; angle, tilt and thickness) against finite differences of ANBA4, a separate code, to $10^{-7}$.
The other checks are against ASM's own rebuilt sections.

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
stresses under a temperature field linear over the section are checked the same way on
every geometry. So are the beam basis (with its geometric stiffness, and the tapered rates,
load vectors and load rates), the spectral basis (after a Procrustes turn of the decaying
block; the curved angle at a 0.25° step), the spectrum's eigenvalues and modes (matched by
phase; tilt is round-off limited at $3\times10^{-10}$ of $\lambda$ over the step), a body
force's lateral-load response (forces, strain offsets, displacements, stresses) and free and
clamped thermal end zones at two distances, a tapered mode's first-order terms (round-off
$3\times10^{-9}$ of their size over the step), a prestress load's geometric stiffness on the
spectral basis and the solid-GBT basis (each group turned by its own Procrustes fit; steps
0.05° of angle and 0.0015° of tilt). The row "section contract (frame B)" checks
`section_analysis_derivative` of a damped, heated station built by `SectionAnalysis.from_solid`
with its beam basis (geometric stiffness, load vector, tapered rates) and free beam, every
field in B, the same way (the warping inertia's solve round-off is $3\times10^{-10}$ of it
over the step); `tests/test_section_analysis_derivative_solid.py` checks the frame map and
the refusals. Worked example 59 checks the same fields on a tapered blade cut, pretwisted
and with prebend too, against rebuilt stations: the mode basis to 2e-5, the 6 × 6 and the thermal
free beam to 1e-4 plus the stations' measured round-off. `tests/test_thin_walled_derivatives.py` checks the thin-walled engine against five-point
differences of rebuilt sections on a box with two laminates: the 6 × 6, flexibility and mass
on straight, curved, twisted and curved-and-twisted sections (1e-6; the curved angle needs a
0.02° step, the flexibility being far from linear), the free beam of a uniform and a linear
temperature field with either wall law (1e-8) and the contract field that carries it, the
superposed thermal ply stresses of a check (in-plane 1e-7, interlaminar 1e-5) and its
exposure derivatives, and the GBT stiffness, mass and geometric tensors with Kirchhoff and
Mindlin walls on a foam-cored flange (1e-6, after aligning the rebuilt modes to the base
basis), with the mid-plane, the top or the bottom face held. `tests/test_fixed_surface.py`
checks the Benscoter and second-order terms, a taper, walls that end at faces, shear-deformable walls and a 2D mesh of
the walls with a face held, and a blade cut's stiffness against `from_layered_cut` with the
thicker ply (1e-6). `tests/test_hygrothermal_derivative.py`:
Tsai–Wu exposure derivatives with a superposed thermal load against differences of the
rebuilt check, to 1e-5.

`tests/test_wall_layup_derivative.py`: a box on shear-deformable walls against the exact derivatives of the 2D mesh, and
every output of straight, curved, twisted, tapered, ramped, round and two-cell sections against sections drawn anew (1e-3).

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
