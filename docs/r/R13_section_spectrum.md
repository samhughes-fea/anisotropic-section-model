# R13 · The decaying spectrum of a section

## 1. Problem

The Saint-Venant solutions of [R3](R3_solid_section.md) are the part of a prismatic
section's linear response that loads at the ends reach everywhere along the beam. The
rest is the decaying solutions: self-equilibrated end effects that die out away from a
clamp, a load or a change of section. Every restrained mode of a beam theory (restrained
torsional warping [R4](R4_restrained_torsion.md), shear lag and distortion
[R5](R5_gbt.md), restrained Poisson contraction, wall-level end effects) is a kinematic
approximation of part of them. This document computes them exactly on the 2D mesh of R3,
so that the approximations can be measured against them. It is the eigenvalue form of
Giavotto's method {cite:p}`giavotto1983`, as in {cite:p}`dong2001`, at one station
([D10](../d/D10_package_boundary.md)).

## 2. Definitions and assumptions

1. **Frame and fields.** The engine frame of R3: `x` along the beam, `(y, z)` in the
   section. `g(y, z, x)` is the section's whole displacement, rigid motions included, with
   nodal values `g` on the mesh.
2. **Operators.** As in R3, the 3D strains are `eps = B g + N_x g'`. With `C` the material
   stiffness,

   \begin{equation*}
   \mathbf E = \int \mathbf B^{\mathsf T} \mathbf C \mathbf B \, dA, \quad
   \mathbf C_x = \int \mathbf B^{\mathsf T} \mathbf C \mathbf N_x \, dA, \quad
   \mathbf M = \int \mathbf N_x^{\mathsf T} \mathbf C \mathbf N_x \, dA, \quad
   \mathbf G = \mathbf C_x - \mathbf C_x^{\mathsf T} .
   \tag{R13.1}
   \end{equation*}

3. **Assumption A1.** The section is prismatic: the mesh, materials and axes do not change
   along `x`, and the beam is straight.
4. **Assumption A2.** Linear elasticity; `C` positive definite, so `E` is positive
   semi-definite with the four rigid null vectors (translations in `x`, `y`, `z` and the
   rotation about `x`) and `M` is positive definite.

## 3. Derivation

Stationary energy `(1/2) int int eps^T C eps dA dx` with `eps = B g + N_x g'` gives, after
integrating the `g'` terms by parts along `x`,

\begin{equation*}
\mathbf E \mathbf g + \mathbf G \mathbf g' - \mathbf M \mathbf g'' = \mathbf 0 ,
\tag{R13.2}
\end{equation*}

the warping equation of R3 with the beam strains folded into `g`. Solutions
`g = phi e^{lambda x}` solve the quadratic eigenproblem

\begin{equation*}
\mathbf Q(\lambda)\,\boldsymbol\varphi = \left(\mathbf E + \lambda \mathbf G - \lambda^2 \mathbf M\right)\boldsymbol\varphi = \mathbf 0 .
\tag{R13.3}
\end{equation*}

Since `G` is skew and `E`, `M` symmetric, `Q(lambda)^T = Q(-lambda)`: `det Q(lambda) =
det Q(-lambda)`, so the eigenvalues come in pairs `+-lambda`, one decaying from each end,
and the left eigenvector at `lambda` is the right one at `-lambda`. The matrices are real,
so the eigenvalues also come in conjugate pairs.

**The central space.** Polynomial solutions `g = sum_k a_k x^k / k!` satisfy
`E a_k + G a_{k+1} - M a_{k+2} = 0` for every `k`. Their top coefficient is a rigid motion
(a null vector of `E`); each lower one exists when the right-hand side is orthogonal to
the rigid motions. They are the Jordan chains of `lambda = 0`: extension and torsion of
length 2, the two bendings of length 4, so the algebraic multiplicity is 12. Every one of
them carries section forces `F = int Z^T C eps dA` that are constant, or linear for the
shears, and the energy per unit length of each, at a section where the bending moments of
the shear states vanish, is

\begin{equation*}
\tfrac12 \int \boldsymbol\varepsilon^{\mathsf T}\mathbf C\boldsymbol\varepsilon \, dA
= \tfrac12 \mathbf F^{\mathsf T} \mathbf S \mathbf F ,
\tag{R13.4}
\end{equation*}

with `S` the flexibility of R3. So the central space alone fixes the 6 x 6.

**The decaying solutions.** `lambda != 0`. With `Re lambda < 0` the solution decays into
`x > 0` from an end at `x = 0` and falls by `e` over `1 / |Re lambda|`. A complex `lambda`
oscillates with wavelength `2 pi / |Im lambda|` as it decays.

## 4. Algorithm

1. Scale by a section length `L` (the larger extent of the mesh): `mu = lambda L` (L the section size),
   `G -> G / L`, `M -> M / L^2`.
2. Linearise (R13.3) to the pencil `A z = mu B_ z`, `z = (phi, mu phi)`, with
   `A = [[0, I], [E, G]]` and `B_ = [[I, 0], [0, M]]`.
3. Build the central space `V` (12 columns) from the section's own Saint-Venant solution:
   with `R` the six rigid motions, `W` the warping per unit section force (R3) and
   `y = [u, theta, F]`, the central solutions are `g = [R, W] y` with `y' = A y`, so `V`
   spans the states `([R, W], L [R, W] A)` (R13 section 6b). For a straight section `A` is
   the generator at zero rates: nilpotent, `A^4 = 0`, its chains those of (R13.4). `V` is
   checked to have 12 independent columns and to reproduce the flexibility (R13.4) to
   1e-6; otherwise the spectrum raises (SM-017). (Until SM-017 the straight space was grown
   chain by chain from the rigid motions, solving `E phi = M w_2 - G w_1` with a rank
   tolerance; on thin composite walls and stiffness contrasts that over-counted the space,
   17 to 42 columns, and no decaying mode came out.)
4. The left central space is `Y = S_ V`, with `S_ = [[G, -M], [I, 0]]`, which maps a
   right eigenvector at `-mu` to a left one at `mu` (section 3).
5. Shift and invert: the eigenvalues `nu` of `P (A - sigma B_)^{-1} B_ P`, with the
   projector `P = I - V (Y^T B_ V)^{-1} Y^T B_` removing the central space, give
   `mu = sigma + 1 / nu`, nearest `sigma` first (ARPACK). One solve with `A - sigma B_`
   is one sparse solve with `Q(sigma)`, of the size of the section problem. `sigma` is
   just off zero for the slowest modes, or a chosen target (complex if needed).
6. Keep `Re lambda < 0`, sort by `|Re lambda|`, report each mode's residual
   `|Q(lambda) phi| / (|E| |phi|)`.
7. Label each mode by where its strain energy (averaged over the oscillation) sits in
   each element's wall axes `(x, s, n)`: the through-thickness share
   (`eps_nn`, `gamma_sn`, `gamma_xn`) above one half is `through-thickness`; else a hoop
   share (`eps_ss`) above 0.25 is `in-plane deformation`; else `out-of-plane warping`.

## 5. Implementation

`solid.SectionSpectrum(analysis, n_modes=12, shift=None)` (`solid/spectrum.py`):
`central_basis` (step 3), `central_flexibility` ((R13.4), by least squares over the
central states), `modes` (`SpectralMode`: `lam`, `phi`, `decay_length`, `wavelength`,
`in_plane_fraction`, `wall_fraction`, `label`, `residual`), `eigenvalues`,
`all_eigenvalues` (both signs) and `biorthogonality()` (`Y^T B_ Z` between every found
eigenvalue and its `-lambda` partner).

## 6. Limits

- Straight, curved and twisted sections are exact (§6b). A tapered section has its frozen
  station's spectrum and each eigenvalue's rate along the beam (§6c), and the first order
  in the taper (§6d); what is left is of second order. Where two branches meet or nearly
  meet along the beam (a turning point) the modes are carried together (§6f); a layup that
  changes along the beam enters the same rates (R18 §3.8), a ply that stops is a jump
  (R18 §3.5).
- A mesh of disconnected parts (more rigid motions than four) is refused.
- The classification is a label on the energy, not a decomposition: a mode that mixes
  distortion and warping gets the label of its larger share.
- Wall-level end effects decay within a wall thickness; resolving them needs several
  elements through each ply. The singular fields at free edges and ply corners are
  [R18](R18_corners_and_jumps.md)'s.

## 6a. Beam bases against the spectrum

A beam theory with section stiffness `K` on strains `e = L0 X + L1 X' + L2 X''` of its
unknowns `X(x)` has exponential solutions `X e^{lambda x}` where

$$\sum_{i,j=0}^{2} (-1)^i\, \mathbf L_i^{\mathsf T} \mathbf K \mathbf L_j\, \lambda^{i+j}\, \mathbf X = \mathbf 0 \tag{R13.6}$$

(the Euler-Lagrange equations of `int e^T K e dx / 2`). Twelve of its roots are 0, the rigid
motions and their chains; the others are the theory's restrained modes.

The zero roots are taken out before the solve. The section forces obey
$\mathbf S' = \mathbf T_k \mathbf S$ whatever the section, and the eigenvalues of $\mathbf T_k$ are 0
and $\pm i|\mathbf k|$ only (§6b), so $\mathbf S = \mathbf 0$ in every solution that decays. The six beam strains then
follow from the other strains $\mathbf e_r$ (`b', b, a'', a', a`), and the energy is that of

$$\bar{\mathbf K} = \mathbf K_{rr} - \mathbf K_{r6} \mathbf K_{66}^{-1} \mathbf K_{6r} \tag{R13.6a}$$

With $\mathbf q = (\mathbf b, \mathbf a, \mathbf a')$ and their forces this is a first-order system with constant
coefficients, whose eigenvalues are the `p + 2 m` decaying roots and their mirror images. None is zero and none has to
be filtered out. Round-off scatters the twelve zero roots of (R13.6) by a fractional power of its size, which
put false slow rates into the result up to 0.25.0 (D6 SM-046). The rates also follow from $\mathbf K$ alone on a
curved or twisted beam: the curvature acts through the section's stiffness.

- GBT ([R5](R5_gbt.md)): unknowns the six beam motions, the `p` warping amplitudes `b` and
  the `m` deformation amplitudes `a`, strains `[psi6, b', b, a'', a', a]`
  (`gbt_decay_rates(stiffness, n_modes)`, for `CrossSectionModes` and
  `SolidCrossSectionModes`).
- Benscoter ([R4](R4_restrained_torsion.md)): unknowns the six motions and the warping
  amplitude `psi`, strains `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, theta_x', psi - theta_x', psi']`
  (`benscoter_decay_rates`).

`SectionSpectrum.compare(rates)` pairs each exact mode with the nearest model rate. A mode
the model does not have shows as a large error; a model rate with no exact mode near it is
a mode the section does not have (Benscoter's torsion in a box without diaphragms).
Worked example 49 applies it to an I-section and two boxes.

A Galerkin projection of `E`, `G` and `M` on the GBT fields is not the same check: GBT
drops terms of the wall strain energy (the shear of the deformation modes, the transverse
normal stress) that a projection keeps, and the projection then locks. The rates come from
GBT's own matrices, so they test the theory as 1d-fem uses it.

## 6b. Curved and twisted sections

A section solved with `initial_curvature` (R12) is invariant along its axis in its turning
frame, so its equations keep constant coefficients and `g = phi e^{lambda x}` is exact; the
pencil is built from the curved operators. What changes is the central space. The forces
turn with the frame, $\mathbf F' = \mathbf T_k \mathbf F$, and so do the rigid motions,
so the central solutions are no longer polynomials in $x$:
a central solution is a rigid motion plus the Saint-Venant warping of its forces,
$\mathbf g = [\mathbf R, \mathbf W]\,\mathbf y$ with $\mathbf y = (\mathbf u, \boldsymbol\theta, \mathbf F)$,
and $\mathbf y' = \mathbf A \mathbf y$ with

\begin{equation*}
\mathbf A = \begin{bmatrix} -\mathbf k\times & -\mathbf e_1\times & \mathbf P_\gamma \\
0 & -\mathbf k\times & \mathbf P_\kappa \\ 0 & 0 & \mathbf T_k \end{bmatrix},
\tag{R13.6}
\end{equation*}

the beam's kinematics in the turning frame ($\mathbf u' + \mathbf k\times\mathbf u +
\mathbf e_1\times\boldsymbol\theta = \boldsymbol\gamma$, $\boldsymbol\theta' +
\mathbf k\times\boldsymbol\theta = \boldsymbol\kappa$) with the strains
$\boldsymbol\psi = \mathbf P \mathbf F$ of the solved section (`central_generator`). Its
eigenvalues are 0 and the frame's rates $\pm i|\mathbf k|$: the central eigenvalues of a
curved or twisted section. The central space is spanned by the states
$([\mathbf R, \mathbf W], L[\mathbf R, \mathbf W]\mathbf A)$, exact, with no Jordan
chain to resolve numerically; the left space and the deflation are as for the straight
section, since $\mathbf Q(\lambda)^{\mathsf T} = \mathbf Q(-\lambda)$ still holds.

Checks (`tests/test_section_spectrum_curved.py`): the central space gives the section's
6 × 6 to $10^{-14}$ twisted, curved and both; a pretwisted tube is the same body as an
untwisted one, and each of its decaying modes is an untwisted one with its wavenumber
shifted by a whole multiple of the twist, $\lambda = \lambda_0 + i m k$ (to $6\times10^{-4}$
on 32 elements round, $4\times10^{-5}$ on 64); rates tending to zero give the straight
spectrum. The real parts, how far each end effect reaches, do not change with the twist of
a tube; on a flat or open section they do.

## 6c. Tapered sections

A tapered section (`taper_rates`, R9 section 3.5) changes along its axis, so no solution is
$\mathbf g = \boldsymbol\phi e^{\lambda x}$. When the section changes slowly against a
mode's decay length, the restrained mode is, to leading order (WKB),

\begin{equation*}
\mathbf g(x) \simeq a(x)\,\boldsymbol\phi(x)\,\exp\!\int_0^x \lambda(s)\,ds ,
\end{equation*}

with $\lambda(x)$, $\boldsymbol\phi(x)$ the eigenpair of the frozen station at $x$: the
prismatic section of the mesh moved to $x$ (with the same `initial_curvature`).
`SectionSpectrum` of a tapered analysis therefore solves the station's own pencil
(`spectrum.analysis` is the station, `spectrum.tapered` the tapered analysis) and gives
each mode the rate $\lambda' = d\lambda/dx$ (`SpectralMode.lam_rate`). The station's pencil
$\mathbf Q(\lambda; x) = \mathbf E + \lambda\mathbf G - \lambda^2\mathbf M$ changes along the
beam at fixed material point by $\mathbf E_x$, $\mathbf G_x$, $\mathbf M_x$ (the operators'
rates of R9 section 3.5 and R12 section 6a, with the station's own material stiffness), and
first-order perturbation with the left eigenvector $\boldsymbol\psi$ gives

\begin{equation*}
\lambda' = -\frac{\boldsymbol\psi^{\mathsf T}(\mathbf E_x + \lambda\mathbf G_x - \lambda^2\mathbf M_x)\boldsymbol\phi}
{\boldsymbol\psi^{\mathsf T}(\mathbf G - 2\lambda\mathbf M)\boldsymbol\phi} ,
\end{equation*}

where $\mathbf Q(\lambda)^{\mathsf T} = \mathbf Q(-\lambda)$ makes $\boldsymbol\psi$ the
eigenvector at $-\lambda$. So the reach of an end effect along a tapered beam is
$\exp\int\lambda\,dx \approx \exp(\lambda x + \lambda' x^2/2)$ near the station.

The fibre tilt and the amplitude's transport are of first order in the taper (§6d).

Checks (`tests/test_section_spectrum_tapered.py`): the rate matches a central difference
of the moved stations' spectra to $10^{-7}$ (the difference's own truncation), straight and
curved and twisted at once; similar sections scaled by $s(x)$ about the origin have
$\lambda \propto 1/s$, so $\lambda' = -\lambda s'$ exactly, matched to $10^{-8}$.

## 6d. Tapered sections at first order

In material coordinates (a point moves as $\mathbf r = \boldsymbol\xi + x\,\mathbf r'$) the
tapered body's energy $\tfrac12\int\!\int (\tilde{\mathbf B}\mathbf g + \mathbf N_x\mathbf g')^{\mathsf T}
\tilde{\mathbf C}(\tilde{\mathbf B}\mathbf g + \mathbf N_x\mathbf g')\,dA\,dx$ has the
Euler-Lagrange equation

\begin{equation*}
\tilde{\mathbf E}\mathbf g + \tilde{\mathbf G}\mathbf g' - \tilde{\mathbf M}\mathbf g''
- \mathbf C_{x,x}^{\mathsf T}\mathbf g - \mathbf M_{x,x}\mathbf g' = 0 ,
\end{equation*}

where the tilde operators are the station's with the warping's drift
($\tilde{\mathbf B} = \mathbf B - \mathbf R_t$) and the fibre tilt, both of first order in the
taper ($\Delta\mathbf Q = \tilde{\mathbf Q} - \mathbf Q$), and the last two terms are the
coefficients' gradients left by the integration by parts. With
$\mathbf g = a(x)\,\hat{\boldsymbol\phi}(x)\exp\int\lambda\,dx$ the leading order is
§6c; the first order is solvable only if it is orthogonal to $\boldsymbol\psi$, which gives

\begin{equation*}
\frac{a'}{a} = \underbrace{-\frac{\boldsymbol\psi^{\mathsf T}\Delta\mathbf Q(\lambda)\hat{\boldsymbol\phi}}{D}}_{\texttt{lam\_shift}}
\;\underbrace{-\frac{\boldsymbol\psi^{\mathsf T}\mathbf Q_\lambda\hat{\boldsymbol\phi}'
- \lambda'\boldsymbol\psi^{\mathsf T}\mathbf M\hat{\boldsymbol\phi}
- \boldsymbol\psi^{\mathsf T}(\mathbf C_{x,x}^{\mathsf T} + \lambda\mathbf M_{x,x})\hat{\boldsymbol\phi}}{D}}_{\texttt{transport}} ,
\qquad D = \boldsymbol\psi^{\mathsf T}\mathbf Q_\lambda\hat{\boldsymbol\phi},\quad
\mathbf Q_\lambda = \mathbf G - 2\lambda\mathbf M .
\end{equation*}

$\hat{\boldsymbol\phi}$ is normalised by $\int \mathbf g\cdot\mathbf g\,dA = 1$ (bilinear, so
it is analytic along the beam), and $\hat{\boldsymbol\phi}'$ solves the station's pencil
differentiated along $x$, bordered by that normalisation. So
$\mathbf g \simeq \hat{\boldsymbol\phi}(x)\exp\int(\lambda + \texttt{lam\_shift} + \texttt{transport})\,dx$
(`SpectralMode.local_rate`), with an error of second order in the taper.
A material that changes along the beam (plies turning, a graded stiffness) enters the
same operators' rates as the taper does (R18 §3.8).

Check (`test_first_order_matches_the_tapered_body`, slow): a carbon block
($0.3 \times 0.1$ m, plies at 30°) tapering at $r' = s\,(0.15\,y, -0.3\,z)$, solved along
the span as a 3D body (Kantorovich: the station meshes moved to each of 240 nodes over
0.8 m, linear in $x$, $\mathbf g(0)$ the slowest mode, $\mathbf g(0.8) = 0$), with no WKB in
it. Its local decay rate $d\ln a/dx$ at $x = 0.08$ m, read by the station's
biorthogonality:

| $s$ | leading-order error $\lvert\lambda - \text{body}\rvert$ | first-order error | `lam_shift` | `transport` |
|---|---|---|---|---|
| 0.5 | 0.305 | 0.0030 | −0.004 | 0.306 |
| 0.25 | 0.150 | 0.00035 | −0.001 | 0.151 |

For this block the transport, the amplitude growing as the section narrows, is almost all
of the first order; the tilt and drift shift little. A complex (oscillating) mode gains
0.035 + 0.003i at $s = 0.5$ against the body's 0.038 + 0.002i. Worked example 52 follows
the mode along the span at three taper scales: over 0.22 m the first order keeps the
amplitude within 0.3 % where the station's $\lambda$ alone is 3 to 13 % off.

## 6e. Repeated eigenvalues on a tapered section

§6c and §6d assume a simple $\lambda$. On a symmetric section decaying modes come in
pairs (or more) with one $\lambda$, and then $\boldsymbol\psi$ is any vector of the
eigenspace at $-\lambda$ and the bordered solve for $\hat{\boldsymbol\phi}'$ is singular
(the pencil keeps another null vector): the simple formulas give arbitrary numbers
(D6 SM-012). With the eigenspaces $\boldsymbol\Phi$ ($n \times k$) at $\lambda$ and
$\boldsymbol\Psi$ at $-\lambda$, and $\mathbf D = \boldsymbol\Psi^{\mathsf T}\mathbf Q_\lambda\boldsymbol\Phi$
($k \times k$, invertible unless $\lambda$ is defective), degenerate perturbation gives:

- `lam_rate`: the eigenvalues of $-\mathbf D^{-1}\boldsymbol\Psi^{\mathsf T}\mathbf Q_x\boldsymbol\Phi$,
  the rates of the $k$ branches; the modes are turned to its eigenvectors;
- `lam_shift`: the diagonal of $-\mathbf D^{-1}\boldsymbol\Psi^{\mathsf T}\Delta\mathbf Q\boldsymbol\Phi$
  in that basis (its eigenvectors if the rates are all equal);
- `transport`: when the taper keeps the eigenvalue repeated (equal rates and shifts, as
  when it keeps the section's symmetry), the amplitudes obey a $k \times k$ first-order
  system: with the dual vectors $\tilde{\boldsymbol\Psi}^{\mathsf T}\mathbf Q_\lambda\boldsymbol\Phi = \mathbf I$,
  each $\hat{\boldsymbol\phi}_j'$ solves the pencil bordered by all $k$ modes, with
  no part along the others ($\tilde{\boldsymbol\psi}_i^{\mathsf T}\mathbf Q_\lambda\hat{\boldsymbol\phi}_j' = 0$)
  and $\hat{\boldsymbol\phi}_j$'s own normalisation; the system's matrix is turned diagonal
  and its diagonal is each mode's transport.

Where a mode's own first order does not exist, its terms are NaN with a `RuntimeWarning`,
never a silent number: a defective $\lambda$; shifts that couple the branches; a taper that
splits the eigenvalue (the branches cross at the station, so their amplitudes exchange at
second order and the transport is NaN, while `lam_rate` and `lam_shift` hold); a transport
system that does not turn diagonal; or a mode with $\hat{\boldsymbol\phi}^{\mathsf T}\mathbf A\hat{\boldsymbol\phi}$
near zero, where the bilinear normalisation fails.

Checks (`tests/test_section_spectrum_tapered.py`): a carbon square (4 x 4 Q8, fibres
along the beam) has double real roots at $-13.75$ and $-17.73$ m$^{-1}$. Scaled uniformly,
every mode, the double ones too, has $\lambda' = -\lambda s'$ to 1e-8 and one transport
(0.025 m$^{-1}$ at $s' = 0.05$) to 1e-6; before, the two modes of a double root had 0.015
and 0.030. Narrowed along $y$ and deepened along $z$, each double root splits: the
branches' rates ($0.358$ and $-0.770$; $0.886$ and $-1.418$) match the moved station's
eigenvalues by a one-sided difference to 1e-3, where the simple formula gave $0.04$ and
$-0.91$, and their transport, $10^{13}$ before, is NaN with the warning.

## 6f. Turning points: modes carried together

Two branches of a tapered section's spectrum can meet along the beam: two real roots merge
into a complex pair (or the reverse) where the section passes a value at which the pencil
is defective, or pass close by. A single mode's first order then fails before the meeting
point: $\hat{\boldsymbol\phi}'$ holds the partner with a weight
$\boldsymbol\psi_j^{\mathsf T}\mathbf Q_x\boldsymbol\phi_i / (D_j(\lambda_i - \lambda_j))$,
so `lam_rate` and `transport` grow as the gap closes (at the square root of a defective
point, `lam_rate` is infinite). The span of the meeting modes stays smooth through it, so
the group is carried in a basis of that span, $\mathbf g \simeq \boldsymbol\Phi(x)\mathbf a(x)$,
with $k \times k$ matrices in place of the scalars of §6d (B2c part 2 of the parity plan).

**Grouping.** Mode $i$ (kept) is linked to mode $j$ (found, decaying, within
`_TURNING_WINDOW` $= 0.25|\lambda_i|$) when it picks up more than `turning` (default
`TURNING` $= 0.1$) of it within its own decay length,
$|c_{ij}| / |\operatorname{Re}\lambda_i| > $ `turning`, with $c_{ij}$ the weight above for
unit vectors. Linked modes form a group (`SectionSpectrum.coupled`, a `CoupledModes`;
`SpectralMode.coupled` its index); a mode's own terms still stand at the station.

**The station.** $\boldsymbol\Phi$ ($n \times k$) is a basis of the group's span with
$\boldsymbol\Phi^{\mathsf T}\mathbf A\boldsymbol\Phi = \mathbf I$ (bilinear, as a single mode
is normalised), and $\mathbf S$ (`lam_matrix`) the station's $\lambda$s in it:
$\mathbf E\boldsymbol\Phi + \mathbf G\boldsymbol\Phi\mathbf S - \mathbf M\boldsymbol\Phi\mathbf S^2 = 0$,
$\mathbf a' = \mathbf S\mathbf a$ on the prism. $\boldsymbol\Psi$ spans the modes at $-\lambda$.

**Rates along the beam.** The pencil's rate at fixed material point gives
$\boldsymbol\Phi'$ and $\mathbf S'$ (`basis_rate`, `generator_rate`):

\begin{equation*}
\mathbf E_x\boldsymbol\Phi + \mathbf G_x\boldsymbol\Phi\mathbf S - \mathbf M_x\boldsymbol\Phi\mathbf S^2
+ \mathbf E\boldsymbol\Phi' + \mathbf G(\boldsymbol\Phi'\mathbf S + \boldsymbol\Phi\mathbf S')
- \mathbf M(\boldsymbol\Phi'\mathbf S^2 + \boldsymbol\Phi(\mathbf S'\mathbf S + \mathbf S\mathbf S')) = 0,
\qquad \boldsymbol\Phi^{\mathsf T}\mathbf A\boldsymbol\Phi' = -\tfrac12\boldsymbol\Phi^{\mathsf T}\mathbf A_x\boldsymbol\Phi ,
\end{equation*}

one sparse system in $(\boldsymbol\Phi', \mathbf S')$. The gauge holds
$\boldsymbol\Phi^{\mathsf T}\mathbf A\boldsymbol\Phi = \mathbf I$ and does not turn the basis
within the span. The eigenvalues of $\mathbf S + x\mathbf S'$ (`CoupledModes.branches(x)`)
are the frozen stations' roots to first order, through the meeting point, where
$\lambda + x\lambda'$ of each mode is not.

**First order.** The shift $\Delta\mathbf S$ is one Newton step from $\mathbf S$ toward the
solvent of the tilted and drifted pencil projected on the spans (§6d's `lam_shift`). The
transport $\mathbf T$ follows from the solvability of the first-order equation, projected
by $\boldsymbol\Psi$:

\begin{equation*}
\boldsymbol\Psi^{\mathsf T}\bigl(\mathbf G\boldsymbol\Phi\mathbf T - \mathbf M\boldsymbol\Phi(\mathbf S\mathbf T + \mathbf T\mathbf S)\bigr)
= -\boldsymbol\Psi^{\mathsf T}\bigl(\mathbf G\boldsymbol\Phi' - 2\mathbf M\boldsymbol\Phi'\mathbf S - \mathbf M\boldsymbol\Phi\mathbf S'
- \mathbf C_{x,x}^{\mathsf T}\boldsymbol\Phi - \mathbf M_{x,x}\boldsymbol\Phi\mathbf S\bigr) .
\end{equation*}

So $\mathbf a' = (\mathbf S + \Delta\mathbf S + \mathbf T + (x - x_s)\mathbf S')\,\mathbf a$
(`generator`, `generator_rate`, `CoupledModes.amplitudes`) with
$\mathbf g \simeq (\boldsymbol\Phi + (x - x_s)\boldsymbol\Phi')\,\mathbf a$. For one mode
($k = 1$) these are §6d's `lam_rate`, `lam_shift` and `transport` (to 1e-5: the shift is
taken on the projected pencil). The generator's eigenvalues depend on the gauge; the field
does not.

Checks (`tests/test_turning_points.py`, worked example 63): a carbon block
($0.3$ m wide, plies at 30°, $12 \times 6$ Q8) has two real roots that merge near a depth of
199 mm into a complex pair ($-14.658 \pm 0.749i$ m$^{-1}$ at 200 mm). From a station at
200 mm on a beam deepening at 0.1 m/m, the group's branches follow the frozen stations'
roots from 195 to 205 mm within 0.03 m$^{-1}$ on both sides of the meeting point, where
each mode's $\lambda + x\lambda'$ is off by up to 0.5; the frozen stations' two modes lie in
the carried span within $5\times10^{-3}$ (0.03 in the station's span). On a body deepening
at 25 mm/m from 195 mm, solved along its span (station meshes moved to each node, linear in
$x$) and started with one of the two real modes, the first-order amplitudes at the station
are within $5\times10^{-3}$ of the body's, five times closer than the branches alone.
Near a meeting point the expansion's second-order terms are large (the parameter is the
taper over the gap squared rather than over $|\lambda|$): on the steeper beam (0.1 m/m)
the branches alone track the body better, and far from the station (0.1 m at 25 mm/m) the
first-order amplitudes drift as fast as the branches'.

## 7. Verification

`tests/test_section_spectrum.py` and worked example 48:

- The central space is 12-dimensional and gives the 6 x 6 of R3 to 1e-10 on a strip, a
  tube, an I-section, a box at four meshes and an off-axis composite bar with coupled
  terms.
- A thin strip (40 x 1 Q8, `t / b = 0.01`) has the first symmetric and antisymmetric
  Papkovich–Fadle roots of plane stress {cite:p}`fadle1941` to 5e-6.
- A thin tube (`R / t = 100`) has the axisymmetric bending boundary layer of shell theory,
  `lambda = beta (-1 +- i)`, `beta = (3 (1 - nu^2))^{1/4} / sqrt(R t)`
  {cite:p}`timoshenko1959`, to 0.14 %, an `O(t / R)` difference.
- An open I-section's slowest mode is real, out-of-plane warping, and decays at Vlasov's
  `k = sqrt(GJ / E Gamma)` {cite:p}`vlasov1961` to 1e-4.
- A 0.4 x 0.2 m aluminium box's slowest mode is a complex distortion pair that converges,
  at order 1.2 on refining along the walls, to the thin-walled GBT's distortional root
  ([R5](R5_gbt.md), example 19): 6e-4 after Richardson extrapolation, GCI 0.6 % on the
  finest mesh.
- Benscoter's limit: with the box's walls made 10^4 times stiffer in their own plane, the
  mode whose axial field is the torsional warping function is `-7.54 +- 2.65 i` against
  Benscoter's real `k = 7.05` 1/m {cite:p}`benscoter1954` ([R4](R4_restrained_torsion.md)): the
  one-term warping field misses the warping's shear lag. With isotropic walls the same
  warping rides on the distortion mode, 13 times slower.
- Every eigenpair's residual is below 1e-11, the `+-lambda` pairs are found together and
  their vectors are biorthogonal to 1e-6.

Beam bases (`tests/test_beam_decay_rates.py`, example 49): `benscoter_decay_rates` gives
`lambda^2 = GJ S / (EI_w (GJ + S))` on a decoupled 8 x 8 and `gbt_decay_rates` the roots
of `C lambda^4 - D lambda^2 + B = 0` on one decoupled mode, both to 1e-10; on an
I-section Benscoter from the 2D section has the slowest exact mode to 1e-3. The rates do not depend on `scale`,
there are `p + 2 m` of them, and each makes (R13.6) singular with its rigid motions in, on a straight and on a
curved beam.

## 8. References

{cite:p}`giavotto1983`, {cite:p}`dong2001`, {cite:p}`fadle1941`, {cite:p}`timoshenko1959`,
{cite:p}`vlasov1961`, {cite:p}`benscoter1954`.
