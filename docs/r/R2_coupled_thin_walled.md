# R2 · The coupled thin-walled section analysis

## 1. Problem

The walls of a blade section are often unbalanced or unsymmetric laminates. Their
extension–shear, bending–twist and membrane–bending couplings make the section's
stiffness a full $6 \times 6$ matrix that classical thin-wall theory ([R1](R1_thin_wall.md))
cannot give. This document derives the analysis behind every headline value of
`ThinWalledSection`: the Saint-Venant problem of {cite:t}`giavotto1983`, in the form
BECAS uses for 2D meshes {cite:p}`blasques2012`, restricted to the kinematics of thin
Kirchhoff walls. Open, closed and multi-cell sections are handled by the same
equations, because the warping is solved for and never assumed. The document also
derives the condensed wall law, the centres, the warping stiffness and the mass
properties.

## 2. Definitions and assumptions

1. **Frame and order.** Engine frame A, strains $\boldsymbol\psi$ and forces $\mathbf{F}$
   of (R0.1), about the section origin, and the force-rate map $\mathbf{T}_r$ of (R0.2).
2. **Walls.** Straight walls on the midline, as in R1. On a wall with unit tangent
   $\mathbf{t} = (t_y, t_z)$ the laminate normal is $\mathbf{n} = (-t_z, t_y)$, and

   \begin{equation*}
   h = y\,t_z - z\,t_y,
   \qquad
   r_n = y\,n_z - z\,n_y .
   \tag{R2.1}
   \end{equation*}

   $h$ is the moment arm of a tangential force about the origin; $r_n$ is the
   position's component along the normal's perpendicular, with $\partial_s r_n = 1$.
3. **Laminate law.** Each wall's laminate has the ABD law {cite:p}`jones1999`
   $[\mathbf{N}; \mathbf{M}] = \mathbf{K}_L [\boldsymbol\varepsilon; \boldsymbol\kappa]$
   in the order $[N_{xx}, N_{ss}, N_{xs}, M_{xx}, M_{ss}, M_{xs}]$, with ply angles
   measured from the beam axis $x$ towards $s$ (`thin_walled.WallLaminate`).
4. **In-plane movement.** Each wall warps axially by $w(x, s)$ on its mid-surface. The
   standard section (`hoop="deformable"`) also moves in its own plane, its walls bending as
   a frame joined rigidly at the section points. **Assumption A1**, an option
   (`hoop="free"` or `"restrained"`), keeps the section rigid in its own plane instead, as
   textbook shear flow does. Sections 3.1 to 3.9 are written for the rigid section;
   section 3.10 adds the movement.
5. **Assumption A2 (Kirchhoff walls).** Through its thickness a wall follows Kirchhoff
   plate kinematics, $\gamma_{xn} = 0$. The wall's own transverse shear stiffness is
   not used.
6. **Assumption A3 (hoop resultants, rigid section only).** The hoop force is free,
   $N_{ss} = 0$. The hoop moment is either free too, $M_{ss} = 0$ (`hoop="free"`), or
   the hoop curvature is held, $\kappa_{ss} = 0$ (`hoop="restrained"`). A deformable section
   needs neither: its hoop strains follow from its movement. `ThinWalledSection` takes the
   same three options as `wall_bending`.
7. **Assumption A4.** The section forces vary along the beam as they do with no
   distributed load, (R0.2). The Saint-Venant solution is then linear in $x$.

## 3. Derivation

### 3.1 Condensed wall law

The beam theory carries four wall strains,
$\mathbf{e}_w = [\varepsilon_{xx}, \gamma_{xs}, \kappa_{xx}, \kappa_{xs}]$. Split the laminate
law into kept ($k$) and released ($r$) components. With the released resultants zero,
the second block row gives $\mathbf{e}_r = -\mathbf{K}_{rr}^{-1}\mathbf{K}_{rk}\mathbf{e}_k$,
and substituting into the first gives the condensed law

\begin{equation*}
\mathbf{f}_k = \mathbf{k}_c\,\mathbf{e}_k,
\qquad
\mathbf{k}_c = \mathbf{K}_{kk} - \mathbf{K}_{kr}\mathbf{K}_{rr}^{-1}\mathbf{K}_{rk}
= \left[(\mathbf{K}_L^{-1})_{kk}\right]^{-1},
\tag{R2.2}
\end{equation*}

the last form by the block-inverse formula. $\mathbf{k}_c$ is symmetric positive definite,
and $\mathbf{K}_{kk} - \mathbf{k}_c = \mathbf{K}_{kr}\mathbf{K}_{rr}^{-1}\mathbf{K}_{rk}$ is
positive semi-definite, so releasing a resultant never stiffens the law. With
`hoop="free"` the released set is $\{N_{ss}, M_{ss}\}$; with `"restrained"` it is
$\{N_{ss}\}$ and the row and column of $\kappa_{ss}$ are then dropped, which holds
$\kappa_{ss} = 0$. For an isotropic wall of thickness $t$ either choice gives

\begin{equation*}
\mathbf{k}_c = \mathrm{diag}\left(E t,\ G t,\ \frac{E t^3}{12} \text{ or } \frac{E t^3}{12(1 - \nu^2)},\ \frac{G t^3}{12}\right),
\tag{R2.3}
\end{equation*}

the plate value of the third entry for `"restrained"`. For an unsymmetric wall the two
choices also differ in the membrane terms, because $\kappa_{ss}$ couples to them
through $\mathbf{B}$.

### 3.2 Displacements and wall strains

By A1 a midline point at $(y, z)$ moves by

\begin{equation*}
u_x = u - y\,\theta_z + z\,\theta_y + w(x, s),
\qquad
u_y = v - z\,\theta_x,
\qquad
u_z = w_z + y\,\theta_x .
\tag{R2.4}
\end{equation*}

A point a distance $n$ off the midline moves with the same rigid part at its own
position plus $n\beta$, the wall's slope through its thickness. A2 fixes
$\beta = -\partial_x u_n$; removing the rigid rotation leaves
$\beta_K = -(n_y\gamma_{xy} + n_z\gamma_{xz} + r_n\phi)$. Differentiating, with the
definitions of (R0.1), gives the four wall strains:

\begin{equation*}
\begin{aligned}
\varepsilon_{xx} &= \varepsilon + z\,\kappa_y - y\,\kappa_z + \partial_x w, \\
\gamma_{xs} &= t_y\gamma_{xy} + t_z\gamma_{xz} + h\,\phi + \partial_s w, \\
\kappa_{xx} &= n_z\kappa_y - n_y\kappa_z - \left(n_y\gamma_{xy}' + n_z\gamma_{xz}' + r_n\phi'\right), \\
\kappa_{xs} &= -2\phi .
\end{aligned}
\tag{R2.5}
\end{equation*}

The bracket in $\kappa_{xx}$ is the wall bending caused by a shear strain that varies along
the beam; its reaction is the wall's Kirchhoff transverse shear $Q_x = \partial_x M_{xx}$.
The twisting curvature uses $\partial_s r_n = 1$: $\kappa_{xs} = -\phi + \partial_s\beta_K = -2\phi$.
Interpolating $w$ by nodal values $\hat{\mathbf w}$, (R2.5) is

\begin{equation*}
\mathbf{e}_w = \mathbf{Z}\boldsymbol\psi + \mathbf{Y}\boldsymbol\psi' + \mathbf{B}\hat{\mathbf w} + \mathbf{N}\hat{\mathbf w}',
\tag{R2.6}
\end{equation*}

where $\mathbf{Z}$ holds the coefficients of $\boldsymbol\psi$, $\mathbf{Y}$ the
$-(n_y, n_z, r_n)$ entries of $\kappa_{xx}$, $\mathbf{B}$ puts $\partial_s w$ into $\gamma_{xs}$
and $\mathbf{N}$ puts $w$ into $\varepsilon_{xx}$.

### 3.3 Rigid modes

The warping fields $w = 1$, $w = y$ and $w = z$ duplicate rigid motions. For example,
$\hat{\mathbf w} = y\,a(x)$ with $\Delta\gamma_{xy} = -a$ and $\Delta\kappa_z = a'$ changes
none of (R2.5): $\gamma_{xs}$ gains $t_y a - t_y a$, $\varepsilon_{xx}$ gains $y a' - y a'$, and
$\kappa_{xx}$ gains $-n_y a' + n_y a'$. These three modes are removed by requiring

\begin{equation*}
\mathbf{D}^\top\hat{\mathbf w} = \mathbf{0},
\qquad
D_{im} = \int t\,N_i\,m\,ds,\quad m \in \{1, y, z\},
\tag{R2.7}
\end{equation*}

with Lagrange multipliers $\boldsymbol\lambda$. This defines the section's rotation as the
thickness-weighted mean rotation.

### 3.4 Equilibrium

The strain energy per unit length is $\tfrac12\int\mathbf{e}_w^\top\mathbf{k}_c\mathbf{e}_w\,ds$.
Varying $\hat{\mathbf w}(x)$ and integrating by parts along $x$ gives the warping
equation, and varying $\boldsymbol\psi(x)$ gives the section forces:

\begin{equation*}
\int\mathbf{B}^\top\mathbf{k}_c\mathbf{e}_w\,ds - \frac{d}{dx}\int\mathbf{N}^\top\mathbf{k}_c\mathbf{e}_w\,ds + \mathbf{D}\boldsymbol\lambda = \mathbf{0},
\qquad
\mathbf{F} = \int\mathbf{Z}^\top\mathbf{k}_c\mathbf{e}_w\,ds - \frac{d}{dx}\int\mathbf{Y}^\top\mathbf{k}_c\mathbf{e}_w\,ds .
\tag{R2.8}
\end{equation*}

The second term of $\mathbf{F}$ is the moment of the walls' Kirchhoff transverse shear.

### 3.5 The linear-in-x solution

By A4 seek $\hat{\mathbf w} = \hat{\mathbf w}_0 + x\,\hat{\mathbf w}_1$ and
$\boldsymbol\psi = \boldsymbol\psi_0 + x\,\boldsymbol\psi_1$ with $\mathbf{F}_1 = \mathbf{T}_r\mathbf{F}_0$.
Define the section matrices

\begin{equation*}
\mathbf{E} = \int\mathbf{B}^\top\mathbf{k}_c\mathbf{B},\ 
\mathbf{C} = \int\mathbf{B}^\top\mathbf{k}_c\mathbf{N},\ 
\mathbf{R} = \int\mathbf{B}^\top\mathbf{k}_c\mathbf{Z},\ 
\mathbf{L} = \int\mathbf{N}^\top\mathbf{k}_c\mathbf{Z},\ 
\mathbf{L}_y = \int\mathbf{B}^\top\mathbf{k}_c\mathbf{Y},\ 
\mathbf{A} = \int\mathbf{Z}^\top\mathbf{k}_c\mathbf{Z},\ 
\mathbf{Q} = \int\mathbf{Z}^\top\mathbf{k}_c\mathbf{Y},
\tag{R2.9}
\end{equation*}

each integral over the whole midline. Collecting the terms in $x$ in (R2.8) gives the
first system, and the constant terms the second:

\begin{equation*}
\mathcal{K}
\begin{bmatrix} \hat{\mathbf w}_1 \\ \boldsymbol\psi_1 \\ \boldsymbol\lambda_1 \end{bmatrix}
=
\begin{bmatrix} \mathbf{0} \\ \mathbf{T}_r\mathbf{F}_0 \\ \mathbf{0} \end{bmatrix},
\qquad
\mathcal{K} =
\begin{bmatrix} \mathbf{E} & \mathbf{R} & \mathbf{D} \\ \mathbf{R}^\top & \mathbf{A} & \mathbf{0} \\ \mathbf{D}^\top & \mathbf{0} & \mathbf{0} \end{bmatrix},
\tag{R2.10}
\end{equation*}

\begin{equation*}
\mathcal{K}
\begin{bmatrix} \hat{\mathbf w}_0 \\ \boldsymbol\psi_0 \\ \boldsymbol\lambda_0 \end{bmatrix}
=
\begin{bmatrix}
-(\mathbf{C} - \mathbf{C}^\top)\hat{\mathbf w}_1 + (\mathbf{L} - \mathbf{L}_y)\boldsymbol\psi_1 \\
\mathbf{F}_0 - (\mathbf{L} - \mathbf{L}_y)^\top\hat{\mathbf w}_1 - (\mathbf{Q} - \mathbf{Q}^\top)\boldsymbol\psi_1 \\
\mathbf{0}
\end{bmatrix}.
\tag{R2.11}
\end{equation*}

$\mathcal{K}$ is symmetric and, once (R2.7) removes the rigid modes and the constant
warping, non-singular.

### 3.6 Flexibility and stiffness

Solving (R2.10) and (R2.11) for each unit column of $\mathbf{F}_0$ gives the wall strains
at $x = 0$ as $\mathbf{e}_w = \boldsymbol\Phi(s)\,\mathbf{F}_0$. The strain energy per unit
length there is $\tfrac12\mathbf{F}_0^\top\left(\int\boldsymbol\Phi^\top\mathbf{k}_c\boldsymbol\Phi\,ds\right)\mathbf{F}_0$,
which is also $\tfrac12\mathbf{F}_0^\top\mathbf{C}_s\mathbf{F}_0$, so

\begin{equation*}
\mathbf{C}_s = \int\boldsymbol\Phi^\top\mathbf{k}_c\boldsymbol\Phi\,ds,
\qquad
\mathbf{K} = \mathbf{C}_s^{-1},
\tag{R2.12}
\end{equation*}

symmetric and positive definite by construction. For forces with no shear,
$\mathbf{T}_r\mathbf{F}_0 = \mathbf{0}$, the first level vanishes and the second is the
classical energy minimum, so the inverse of the $[N, M_y, M_z, T]$ block of $\mathbf{C}_s$ is
the shear-rigid stiffness (`classical_stiffness`, $4 \times 4$).

### 3.7 Centres

A transverse force $(V_y, V_z)$ acting at $(y_s, z_s)$ adds the torque
$T = y_s V_z - z_s V_y$. Requiring no twist, $\phi = \sum_j C_{s,5j}F_j = 0$, for each
force gives the shear centre; an axial force at $(y_t, z_t)$ adds $M_y = z_t N$ and
$M_z = -y_t N$, and requiring no curvature gives the tension centre:

\begin{equation*}
y_s = -\frac{C_{s,54}}{C_{s,55}},\quad z_s = \frac{C_{s,53}}{C_{s,55}},
\qquad
\begin{bmatrix} -C_{s,12} & C_{s,11} \\ -C_{s,22} & C_{s,21} \end{bmatrix}
\begin{bmatrix} y_t \\ z_t \end{bmatrix}
= -\begin{bmatrix} C_{s,10} \\ C_{s,20} \end{bmatrix}.
\tag{R2.13}
\end{equation*}

### 3.8 Warping stiffness

The torsional warping $\omega$ solves the warping equation with $\boldsymbol\psi = \mathbf{e}_\phi$.
A varying twist rate gives the axial wall strains
$\mathbf{a} = [\varepsilon_{xx}, \kappa_{xx}] = [\omega, -r_n]\,\phi'$; the second is the
secondary warping from $\mathbf{Y}$. The parts of $\mathbf{a}$ equal to extension and
bending, $[1, 0]$, $[z, n_z]$ and $[-y, -n_y]$, are removed by least squares in the axial
wall energy, which places the pole at the shear centre for uncoupled walls. Then

\begin{equation*}
E\Gamma = \int\mathbf{a}^\top\,\mathbf{k}_{c,ax}\,\mathbf{a}\,ds,
\tag{R2.14}
\end{equation*}

with $\mathbf{k}_{c,ax}$ the $[\varepsilon_{xx}, \kappa_{xx}]$ block of the wall law. For uncoupled
walls (R2.14) is (R1.11). A wall's end that hangs from its joint by a rigid arm $\mathbf v$ (§3.11) warps by
$-(\mathbf r\times\mathbf v)$ per unit twist rate more than the joint, and $\omega$ has that part.

### 3.9 Mass properties

A wall of density $\rho(n)$ through its thickness has the moments
$m_j = \int\rho\,n^j\,dn$, $j = 0, 1, 2$, summed ply by ply. A point at distance $n$ off
the midline is at $(y, z) + n\,\mathbf{n}$, so integrating along a straight wall from $\mathbf{x}_a$
to $\mathbf{x}_b$ exactly,

\begin{equation*}
\begin{aligned}
m &= \sum_k m_0 b, \\
m\,y_m &= \sum_k \left(m_0\!\int\! y\,ds + m_1 n_y b\right),\qquad
m\,z_m = \sum_k \left(m_0\!\int\! z\,ds + m_1 n_z b\right), \\
I_{zz} &= \sum_k \left(m_0\!\int\! y^2 ds + 2m_1 n_y\!\int\! y\,ds + m_2 n_y^2 b\right),
\end{aligned}
\tag{R2.15}
\end{equation*}

and likewise $I_{yy} = \int\rho z^2$ and $I_{yz} = \int\rho yz$, all about the origin, with the
line integrals from (R1.1). $I_p = I_{yy} + I_{zz}$ is the twist rotary inertia. In B the
$6 \times 6$ mass matrix about a reference point $(X_r, Y_r)$ takes BeamDyn's form
{cite:p}`wang2015`,

\begin{equation*}
\mathbf{M} =
\begin{bmatrix}
m & 0 & 0 & 0 & 0 & -m Y_c \\
0 & m & 0 & 0 & 0 & m X_c \\
0 & 0 & m & m Y_c & -m X_c & 0 \\
0 & 0 & m Y_c & i_{XX} & -i_{XY} & 0 \\
0 & 0 & -m X_c & -i_{XY} & i_{YY} & 0 \\
-m Y_c & m X_c & 0 & 0 & 0 & i_{XX} + i_{YY}
\end{bmatrix},
\tag{R2.16}
\end{equation*}

with $(X_c, Y_c)$ the mass centre from the reference point, $i_{XX} = \int\rho(Y - Y_r)^2$,
$i_{YY} = \int\rho(X - X_r)^2$ and $i_{XY} = \int\rho(X - X_r)(Y - Y_r)$, each obtained from
(R2.15) by the parallel-axis theorem.

### 3.10 The section's movement in its own plane

A rigid section lets each wall contract across and bend round freely under its axial strain,
whether or not the walls then still meet. Let the mid-lines move instead by
$u_s\mathbf{t} + u_n\mathbf{n}$, with $\beta = \partial_s u_n$, continuous displacements at the section
points and one rotation there for all walls. The walls keep all six strains and their full law
$\mathbf{K}_L$; to (R2.5) the movement adds

\begin{equation*}
\varepsilon_{ss} = \partial_s u_s,\qquad
\kappa_{ss} = -\partial_s^2 u_n,\qquad
\gamma_{xs} \mathrel{+}= \partial_x u_s,\qquad
\kappa_{xs} \mathrel{+}= -2\,\partial_x\beta .
\tag{R2.17}
\end{equation*}

The first two are the movement itself and join $\mathbf{B}$ in (R2.6); the last two are its rate
along the beam and join $\mathbf{N}$. With $\hat{\mathbf w}$ holding the warping and the movement,
(R2.8) to (R2.13) stand as they are. The rows of the movement in (R2.10) say that the hoop
resultants are in equilibrium round the frame, and those in (R2.11) that they also balance
$\partial_x N_{xs}$ and $2\,\partial_x M_{xs}$. Three more rigid modes, the section's translations and
its rotation, repeat $\gamma_{xy}$, $\gamma_{xz}$ and $\phi$ in the rates, and (R2.7) removes them too.

What this changes: under a shear force the bending moment grows along the beam, and the
section's anticlastic bending with it. Its rate is a shear strain in the walls, which moves shear
force between the webs and softens the section in shear. A section whose walls contract alike
under axial strain alone, such as one with Poisson's ratio zero, moves without that and gives
the rigid section's answer.

**Restrained warping.** The torsional warping of 3.8 is solved with the movement, so
$\omega$ comes with the in-plane displacement of a unit twist rate. The Benscoter deviation $d$
([R4](R4_restrained_torsion.md)) scales both. Under $\psi'$, and in the axial energy that
removes extension and bending from $\omega$, the section relaxes in its plane:
$\int\mathbf{B}_u^\top\mathbf{K}_L\mathbf{e}\,ds = \mathbf{0}$ for every movement. These are the 2D section's
definitions ([R3](R3_solid_section.md)).

**Short walls.** A wall of length $\ell$ holds its ends' relative deflection with a stiffness of
order $D/\ell^3$. Written on unknowns the ends share with longer walls, it swamps their stiffness once
$(\ell/L)^3$ nears round-off, with $L$ the section's size. So the far end $j$ of an element shorter
than $10^{-3}L$ takes as unknowns its movement relative to the near end $i$ carried rigidly, along and
across the element:

\begin{equation*}
\mathbf{u}_j = \mathbf{u}_i + \theta_i\,\mathbf{e}_x\times(\mathbf{x}_j-\mathbf{x}_i)
  + \delta_s\mathbf{t} + \delta_n\mathbf{n},\qquad \theta_j = \theta_i + \delta_\theta .
\tag{R2.17a}
\end{equation*}

The element's strains then have no terms in $\mathbf{u}_i$ and $\theta_i$, which are left out and not
computed as a difference, and its stiffness stands on $\delta$ alone. The solution is the same; only the
round-off goes (`thin_walled.in_plane.FrameNodes`). The curved beam's ring
([R12](R12_initial_curvature.md) §8) does the same.

### 3.11 Where a wall's own material ends

The mid-lines meet at the section points and stay there, wherever the geometry puts them: a cap
on a skin is a laminate offset from the skin's mid-surface, never a moved wall. With
`junctions="faces"` each wall then counts only the material that is its own
(`thin_walled.junctions`). The default, `"points"`, runs every wall to its section points.

**Which wall owns a joint.** Two walls that carry on through a joint, within 30° of a straight
line, own it; any other wall there is a web that stands on their face, a distance
$d = n_f/\sin\theta$ from the section point, with $n_f$ the height of that face above the reference
line and $\theta$ the angle between the walls. Where the two that carry on are of different thickness, the web stands at the edge of the thicker one, a cap,
and runs on beside it: $n_f$ is then the nearer of their two faces (bug log TW-010). Two walls that carry on end at the bisector of their
turn, which shortens a stack laid inside a curved skin by its offset times the turn. Two walls at
a corner end where their mid-planes meet, and that point is the joint of both, also of a wall whose mid-plane is on its reference
line (bug log TW-012). With every reference
line on its mid-plane and no webs, nothing moves.

**The buried part.** Between its section point and its face a wall has no stiffness and no
mass of its own: the material there is the other wall's, already counted. It moves with that
wall. A Kirchhoff wall's cross lines stay straight, so the part cannot shear. Along a vector
$\mathbf{v}$ from the joint to the wall's first node, $\gamma = 0$ gives the node's warping and movement from
the joint's:

$$
w_{node} = w - \mathbf{v}\cdot(\gamma_{xy},\gamma_{xz}) - (\mathbf{r}\times\mathbf{v})\,\phi - \mathbf{v}\cdot\partial_x\mathbf{u},
\qquad \mathbf{u}_{node} = \mathbf{u} + \theta\,\mathbf{e}_x\times\mathbf{v}
\tag{R2.12}
$$

These go into $\mathbf{Z}$, $\mathbf{Y}$ and the frame element of 3.10 for the wall's end elements; the wall's
elements then run over its own material only. At a corner $\mathbf{v}$ is the wall's normal, the line
a Kirchhoff wall keeps straight anyway, so a box drawn by its outer faces with offset laminates
is the box drawn by its mid-lines, to round-off.

**The slip of a foot.** A thick or soft wall does shear under a web's foot. The web's shear
flow $q$ enters at the face, at a height $a$ above the plane where the wall's in-plane shear
stiffness is centred, and so loads the wall with a line moment $q\,a$ about the beam axis's
normal. A plate with twisting stiffness $D$ about that plane and transverse shear stiffness
$S$ turns under a line moment $m$ by $m/(2\sqrt{SD})$, half to each side, over the decay length
$\ell = \sqrt{D/S}$. The foot slips by $a$ times the turn:

$$
\text{slip} = \frac{q}{k},\qquad k = \frac{2\sqrt{S D}}{a^2\,f(b/\ell)},\qquad
f(\beta) = \frac{2}{\beta^2}\left(\beta - 1 + e^{-\beta}\right)
\tag{R2.13}
$$

with $f$ the mean of the turn over a foot of width $b$, the web's thickness over $\sin\theta$.
$S$ is the stack's stiffness against the shear stress that balances its own in-plane shear
stresses, $S = D^2 / \int \tau^2/G_{xn}\,dn$ with $\tau(n) = \int^n Q_{66}(n' - e)\,dn'$, so a foam core
counts as what it is. The slip is one more unknown per foot, added to the node's warping in
(R2.12), with the energy $\tfrac12 k\,\text{slip}^2$: as a wall law, the buried part has the membrane
shear stiffness $k\,d$ and no other. Nothing is fitted, and both $d$ and the slip vanish with the
wall thickness.

**A web on foam.** A skin may have its foam on the inside, and all or most of its glass beyond it. The web's shear flow then crosses the foam
under the foot and slips there. Neither `points` nor (R2.13), which has the turn of the whole stack but not the shear of the foam under the foot, has that slip, so the
section is too stiff in shear and torsion (bug log TW-016). Let $f$ be the share of the flow that goes on past a height $n$ in the
wall, by the plies' in-plane shear stiffnesses $K$, and $G_{xn}$ the plies' shear stiffness through the thickness. Per unit flow the slip is about

$$
\frac{1}{k_f} = \frac{\int f^2\,dn/G_{xn}}{b + \frac{4\ln 2}{\pi}\,c + 2\sqrt{K_1 K_2 c/(K G_c)}}
\tag{R2.38}
$$

with $c$ and $G_c$ the thickness and shear stiffness of the foam. The second term below is how far the field of a strip on a layer reaches past its edges. The third is
the length over which plies of stiffness $K_1$ between web and foam hand the flow on to $K_2$ beyond it. This is within a quarter of the slip that the
2D joint (R2.24e) has where the foam is most of it. It moves no result: where two feet take more than 30 % of a web's shear stiffness,
$s/(s + h/K_{web})$ with $s$ the sum of their slips and $h$ the web's height, a `UserWarning` names the web and the share. On boxes with one web
in the middle the shear stiffness along it was 23 to 71 % too high where the feet took more than half, and 11 % at most below that. On a box whose web stands off the middle it was 11 % where they took 38 %, and 4 % where they took 24 %. `corners="straining"` (3.17) has the slip and gives no warning.

**A web that leans** stands to one side of its section point: its line leaves the wall under it
at the face, a distance $a\cot\theta$ along that wall for a face at height $a$. Its shear flow
enters the wall there, so that is where its end is tied: the wall under it has a node at the foot
of the normal through the web's end, the web's end shares that node's unknowns (the warping and
the frame's), and $\mathbf v$ in (R2.12) runs from that node to the end, along the normal. Tied at
the section point instead, the flow would cross the length $a\cot\theta$ of the wall on the wrong
side of the web: $GA$ moves by 0.2 % for each millimetre under a 70 mm cap, 5 % at 37°. The node is
an element end of the wall under it, since a flow that enters inside a cubic element is poorly
carried (2.8 % with one element, 0.8 % with four).

**A wall drawn in pieces** is one wall. Pieces of one laminate that run on the same way, each within 30° of the one before, are taken together:
it is the whole wall that has to keep a fifth of its length between its ends, and a cut may be deeper than the first
piece. The points between the pieces then slide along the wall: where the first piece would keep nothing, or less than a fifth of
its length and of the next one's, the pieces up to twice the depth of the cut share the wall's own
material in the proportions they are drawn in. Section points where other walls meet, changes of laminate and all ids stay
(`trimmed_walls`; `analysis.section` is the section with the points moved). A leaning web's foot is found
the same way along the pieces of the wall under it, round turns of less than 30°. The stiffness and mass of a straight wall are then those of the wall drawn whole, to
round-off. A wall that turns by more than 30° over the pieces that share has no one direction there: its joint is left at the section point, with a warning. Before that, a web in short pieces was not trimmed at all (bug log TW-009).

**A corner of two walls that curve**, such as the skins at a sharp trailing edge, is where the mid-planes of the pieces that
are there meet, which can lie several pieces from the section point. With $\mathbf p_i$ a point of the piece of wall $i$ that has the
meeting point beside it, $\mathbf n_i$ its normal and $m_i$ the height of its mid-plane, the meeting point $\mathbf q$ has
$\mathbf n_i\cdot(\mathbf q-\mathbf p_i)=m_i$ for both. The search starts at the section point and goes on by a piece on each wall
whose piece ends before $\mathbf q$. The first piece of each wall is then laid along the piece found, and the corner's section point moves
to where the two lines cross. A piece drawn from the old corner instead would have the direction of a chord, and a kink where it joins the
rest. Its cut, taken in that direction, could be longer than the piece itself (bug log TW-015). Two walls that come to lie less than 17° apart
do not meet in a corner, drawn whole or in pieces; here the section point is left, with a warning. Ply-thickness derivatives move
the points along with the ends. A wall that is still left without material raises an error that names it.

**What it changes** (2D solid sections with the webs standing on the caps' faces as
reference; a 1.4 m by 0.66 m box, carbon caps laid inside their reference line, $\pm45°$ glass webs;
solid over thin-walled, flapwise shear and torsion):

| Section | $GA_z$ `points` | $GA_z$ `faces` | $GJ$ `points` | $GJ$ `faces` |
|---|---|---|---|---|
| 20 mm caps, 4 mm webs | 1.049 | 1.001 | 1.037 | 1.001 |
| 70 mm caps, 4 mm webs | 1.233 | 0.993 | 1.187 | 0.992 |
| 70 mm caps, 20 mm webs | 1.154 | 0.988 | 1.101 | 0.991 |
| 120 mm caps, 20 mm webs | 1.355 | 0.966 | 1.225 | 0.973 |
| 70 mm caps, 20 mm webs leaning 37° | 1.229 | 1.004 | 1.132 | 1.001 |
| 120 mm caps, 20 mm webs leaning 37° | 1.465 | 0.990 | 1.269 | 0.987 |
| 34 mm sandwich panels, 4 mm webs | 0.914 | 0.994 | 0.944 | 0.996 |

Axial and bending stiffness are within 0.1 % of the solid's in every row with `faces` (up to
2.1 % off with `points` on the sandwich panels), and the mass, 0.6 to 3.7 % too high with
`points`, is the solid's. With rigid feet (no slip) the 70 and 120 mm rows are 2 to 10 % too
stiff and the sandwich row 11 %.

**Not built** for `junctions="faces"`: sections with `hoop="free"`, which are textbook shear
flow and stay as they are. `hoop="restrained"` takes the rule, as the section under the GBT
modes, which follow it too, on sections that change along the beam as well (R5 §3.13); so does a section solved with `initial_curvature`
(R12 §8). The layup derivatives of those two are not built yet. Of the layup derivatives (R8 §3.20) the stiffness, flexibility, mass, hygrothermal loads
and ply stresses are built; the Benscoter and second-order terms and the taper coupling are
not. Each refuses with the reason.

### 3.12 Shear-deformable walls on the 2D section's operators

Kirchhoff walls bend with a second derivative, $\kappa_{xx} = -\partial_x^2 u_n$. The section's
solutions that decay along the beam ([R13](R13_section_spectrum.md)) then need second
derivatives along $x$, which the operators of the 2D section ([R3](R3_solid_section.md)) do not
have. Give each wall normal its own turn instead (Reissner–Mindlin walls, dropping A2
{cite:p}`reissner1945,mindlin1951`): a point at height $\zeta$ on the normal of a wall moves by

\begin{equation*}
\mathbf{g}(s, \zeta) = \mathbf{u}(s) + \zeta\,\mathbf{b}(s),
\qquad
\mathbf{b} = \beta_x\,\mathbf{e}_x + \beta_s\,\mathbf{t},
\tag{R2.18}
\end{equation*}

with $\mathbf{u}$ the three displacements of the reference line and $\mathbf{b}$ the turn of the
normal, which has no part along $\mathbf{n}$. With $N_j(s)$ the shape functions along the wall,

\begin{equation*}
\mathbf{g} = \sum_j N_j\,\mathbf{u}_j + (\zeta N_j)\,\mathbf{b}_j,
\qquad
\mathbf{r} = \sum_j N_j\,\mathbf{r}_j + (\zeta N_j)\,\mathbf{n}_j .
\tag{R2.19}
\end{equation*}

So a wall node is two nodes of a 2D element, its position and its normal, with the shape
functions $N_j$ and $\zeta N_j$, and the 3D strains at any point of the wall are those of
(R3.5): $\boldsymbol\varepsilon = \mathbf{Z}\boldsymbol\psi + \mathbf{B}\mathbf{g} + \mathbf{N}_x\mathbf{g}'$,
first derivatives only. Nothing else of R3 changes: the warping equation, the two solves, the
flexibility, the centres, the restrained warping of [R4](R4_restrained_torsion.md) and the mass.
Each ply is integrated through its own thickness, so the laminate's coupling between stretching
and bending, its offset and its rotary inertia need no ABD matrix.

**Unknowns.** At a wall node: $\mathbf{u}$, the rotation $\omega_x$ about the beam axis
($\beta_s = \mp\omega_x$) and $\beta_x$. At a section point where walls meet at an angle the
walls share $\mathbf{u}$ and one rotation vector, $\mathbf{b} = \boldsymbol\omega \times \mathbf{n}$, so
the corner stays rigid. A rotation about a wall's own normal strains nothing in that wall: where
all the walls at a point run in one line, the point has $\beta_x$ and no third rotation.

**Curves drawn as straight walls.** Let two walls that turn by $\delta$ meet with their own normals.
A rotation $\omega_n$ about the mean normal gives them the turns $\beta_x = \pm\omega_n\sin(\delta/2)$, and
nothing but the walls' twisting moments resists it, so those moments vanish at the point however
small $\delta$ is. Each vertex of a polygon that stands for a curve would then cost the walls about a
thickness of their twisting stiffness, and more vertices cost more. So where a wall runs on into
another with a turn below 30° (`solid.wall_mesh.SMOOTH`), both take one normal vector, on the line
that halves the turn:

\begin{equation*}
\mathbf{d} = \mathbf{n} + \tau\,\mathbf{t},
\qquad
\tau = \mp\tan(\delta/2) \text{ at the ends, linear in } s \text{ between them,}
\tag{R2.18a}
\end{equation*}

with $\mathbf{d}$ in place of $\mathbf{n}$ in (R2.19) and $\mathbf{b} = \beta_x\mathbf{e}_x + \omega_x\,\mathbf{e}_x\times\mathbf{d}$.
$\mathbf{d}\cdot\mathbf{n} = 1$, so $\zeta$ is still the height above the wall, each ply stays a straight
strip of its own thickness, and the strips meet on the halving line with no gap or overlap. The two
walls share $\beta_x$ and pass their twisting moment on. A web that meets the curve there keeps its
own normal. Sharper turns are corners. A wall keeps its own normal at both ends where the tilted ones would
leave one of its faces shorter than a fifth of its length: a wall thicker than the curve's radius
allows, or a very short one beside a turn.

**Ply law.** A ply's 3D stiffness in wall axes, with $\sigma_{nn} = 0$:

\begin{equation*}
\bar{\mathbf{C}} = \mathbf{C} - \frac{\mathbf{C}_{\cdot n}\,\mathbf{C}_{n\cdot}}{C_{nn}},
\qquad
\boldsymbol\gamma_k \to \mathbf{G}\,\boldsymbol\gamma_k ,
\quad
\mathbf{G} = \mathbf{P}^{-1/2}\left(\mathbf{P}^{1/2}\,\mathbf{H}\,\mathbf{P}^{1/2}\right)^{1/2}\mathbf{P}^{-1/2},
\quad
\mathbf{P} = \sum_k t_k\,\bar{\mathbf{C}}^{\gamma}_k .
\tag{R2.20}
\end{equation*}

$\boldsymbol\gamma = (\gamma_{sn}, \gamma_{xn})$ are the transverse shear strains, uniform through a wall
by (R2.18), and $\bar{\mathbf{C}}^{\gamma}_k$ their block of ply $k$. The factor $\mathbf{G}$ makes the
laminate's transverse shear stiffness $\sum_k t_k\,\mathbf{G}^\top\bar{\mathbf{C}}^{\gamma}_k\mathbf{G}$ equal to
$\mathbf{H}$, that of laminate-constitutive-model's first-order theory with shear stresses in
equilibrium through the stack. In one ply $\mathbf{G} = \sqrt{5/6}$; in a sandwich $\mathbf{H}$ is
close to the core's.

**Curved and twisted beams.** The strains of a beam whose frame turns at the rates
$\mathbf{k}$ are exact for any displacement field ([R12](R12_initial_curvature.md), (R12.3)), so
(R2.19) goes through the same operators: the wall's reference line and its normal turn with the section, and no term is
dropped in $\mathbf{k}$ times the section size.

**Free strains.** A ply's free strain $\boldsymbol\varepsilon_T$ loads the walls as it loads a 2D
mesh ([R14](R14_hygrothermal_sections.md), (R14.7)), through
$\bar{\mathbf{C}}\boldsymbol\varepsilon_T$, which takes no part of its component along the normal.
The wall's free thickening is a displacement the unknowns of (R2.18) cannot make, so it is
added as known:

\begin{equation*}
\mathbf{g}_T = w(\zeta)\,\mathbf{d},
\qquad
w(\zeta) = \int_0^{\zeta} \varepsilon_{T,nn}\,\mathrm{d}\zeta',
\qquad
\boldsymbol\varepsilon_T \to \boldsymbol\varepsilon_T - \boldsymbol\varepsilon(\mathbf{g}_T).
\tag{R2.21}
\end{equation*}

On a straight beam with flat walls ($\mathbf{d} = \mathbf{n}$) $\boldsymbol\varepsilon(\mathbf{g}_T)$ is the
normal strain alone and changes nothing. Where $\mathbf{d}$ turns along the wall the thickening also
stretches it round the contour, by $w/R$ on a curve of radius $R$. On a twisted or curved beam the normal turns along the beam, and the thickening shears
and stretches the wall at first order in $\mathbf{k}$.

**Decaying modes and mode bases.** The strains hold first derivatives along the beam only, so
fields $\boldsymbol\phi\,e^{\lambda x}$ meet the pencil of the 2D section
([R13](R13_section_spectrum.md)) on the walls' unknowns, with the 12 central solutions of the
same kind, and the mode bases built from them ([R5](R5_gbt.md)) carry over unchanged. A field
here moves a wall's reference line and turns its normal: the wall-level end effects of a 2D
mesh, which decay over a thickness, are not among them.

**Loads along the beam.** Forces per unit length ([R15](R15_section_loads.md)) enter the same
pencil through (R2.19): a body force by the points inside each ply, and a pressure by the walls'
outline. The outline is both faces of every wall and the end faces of walls that end free, each
turned so that the material lies to its left, and a node's share of a traction on it goes to
$\mathbf{u}_j$ with $N_j$ and to $\mathbf{b}_j$ with $\zeta N_j$. Where walls run
smoothly on into each other their faces meet, so the inner face of a curve is the shorter one, as it
is. At a corner a face is as long as the reference line: two inner faces overlap and two outer ones
leave a gap, each half a thickness.
Thermal end zones ([R14](R14_hygrothermal_sections.md), section 3c) use the walls' own decaying modes.

**Elements.** Lagrange elements of order 4 along each wall, with their nodes closer together
towards the ends, $2$ Gauss points through each ply and $5$ along. One element per wall changes a
closed box's stiffnesses by less than 1e-4 against four. The six slowest decay rates on two are
within 2 % of a fully refined mesh's: what is left is the layer of one thickness at the walls'
ends (section 6).

### 3.13 Corners that change their angle

In (R2.18) the walls at a corner share one rotation, so the angle between them is fixed. In the
material it is not. A wall that turns by an angle $a$ is $\zeta a$ shorter on the inside of the
turn than on the outside, and when its plies strain by $\varepsilon_{ss}$ along the wall and
$\varepsilon_{nn}$ through it, the turn changes by $a(\varepsilon_{ss} - \varepsilon_{nn})$. This does
not fall with the wall thickness. In a closed section the turns add up to $2\pi$ whatever happens,
so the walls between the corners must bend, and in a laminate with $D_{16}$ or $D_{26}$ that bending
twists the section. The corner therefore has a law of its own: the change $\varphi$ of the angle
between the walls, and the change $\beta$ of the angle between their normals along the beam, from
the mid-line strains $\mathbf{e} = (\varepsilon_{xx}, \varepsilon_{ss}, \gamma_{xs})$ of the two walls $A$ and $B$,

\begin{equation*}
\begin{Bmatrix}\varphi\\ \beta\end{Bmatrix}
= \tfrac12\left(\mathbf{G}_A\,\mathbf{e}_A + \mathbf{G}_B\,\mathbf{e}_B\right)
+ \begin{Bmatrix}\varphi_T\\ \beta_T\end{Bmatrix}.
\tag{R2.22}
\end{equation*}

**A gradual turn** follows from laminate theory. With $k$ the turn per unit length, a point at height
$\zeta$ strains along the wall by $k(\zeta\varepsilon_{ss} - w)$ more than on a flat wall, where $w$ is the
wall's thickening up to there and $\mathbf{d}$ gives a ply's thickness strain for
$\sigma_{nn} = 0$:

\begin{equation*}
w(\zeta) = \int_0^\zeta \mathbf{d}\cdot(\mathbf{e} - \boldsymbol\varepsilon_T) + \varepsilon_{T,nn}\;\mathrm{d}\zeta',
\qquad
\mathbf{K}\begin{Bmatrix}\mathbf{e}'\\ \boldsymbol\kappa'\end{Bmatrix}
= \int \begin{Bmatrix}\bar{\mathbf{Q}}_{\cdot s}\\ \zeta\,\bar{\mathbf{Q}}_{\cdot s}\end{Bmatrix} k(\zeta\varepsilon_{ss} - w)
- \begin{Bmatrix}\mathbf{w}_e\\ \mathbf{w}_\kappa\end{Bmatrix} k\,\sigma_{ss}\;\mathrm{d}\zeta .
\tag{R2.23}
\end{equation*}

$\mathbf{K}$ is the laminate's ABD matrix, and $\varepsilon_{xx}'$ and $\kappa_{xx}'$, which the beam holds,
are zero; $\kappa_{ss}'$ and $-\kappa_{xs}'$ per unit $k$ are the rows of $\mathbf{G}/a$. The last term is the
work of the hoop stress $\sigma_{ss}$, which in a turning wall presses the plies on one another,
through the thickening $\mathbf{w}_e, \mathbf{w}_\kappa$ that a unit strain and a unit curvature give. Without
it a box of angle plies is up to 17 % off. For one ply strained uniformly (R2.23) is
$\varphi = a(\varepsilon_{ss} - \varepsilon_{nn})$. A curved wall drawn as many short straight ones is one smooth wall
(R2.18a) and has the same effect along its whole length, without a corner law (3.14). Only where such a joint
cannot share its normal (3.12) is (R2.23) its law, and then the normals of the two walls stay continuous along
the beam: with $\theta = \pm\partial_s u_x$ the warping slopes of the walls,

\begin{equation*}
\beta_{x,B} - \beta_{x,A} + \tan\tfrac{a}{2}\left(\partial_s u_{x,A} + \partial_s u_{x,B}\right) = \beta .
\tag{R2.24}
\end{equation*}

The factor is $\tan(a/2)$ and not $\sin(a)/2$, because a twist without strain must pass.

**A sharp corner** (30° or more) has its own stress field, one or two thicknesses wide, that laminate
theory does not see. The walls carry a shear flow $q$ through it, a moment $M$ and hoop forces $\mathbf{N}$. What
the corner adds to two walls that are drawn to the point where they meet is

\begin{equation*}
\varphi = \varphi_x\,\varepsilon_{xx} + \varphi_\tau\,\tau + d\,q + c\,M + \varphi_T,
\qquad
\Delta u_x = g_x\,\varepsilon_{xx} + g_\tau\,\tau + e\,q + d\,M + \mathbf{s}\cdot\mathbf{N} + \Delta u_{x,T},
\tag{R2.24a}
\end{equation*}

a turn of one wall against the other and a slip between them along the beam, with their parts $\varphi_T$ and $\Delta u_{x,T}$ from the plies' free strains. $\tau$ is the rate at which the walls
turn about the beam axis, read from the walls' own strains as $\tfrac12(\partial_s\gamma_{xn} - \kappa_{xs})$, in which the turning of their normals cancels. The two share $d$, by
reciprocity: a moment that turns the corner also slips it, and that slip, round a closed cell, is what
twists a pressurised box.

**Where the numbers come from.** The corner is solved alone, with legs of 8 thicknesses, twice under the same forces: as a 2D
section, and as the shear-deformable walls of 3.12 with a rigid corner. Under each load the forces on the ends of the
legs are those of a long wall whose normals do not turn along the beam, $\kappa_{xs} = 0$ ($-2\tau$ under a twist). With
$\mathbf{L}$ the end loads and $\mathbf{g}$ the displacements they make, $\mathbf{F} = \mathbf{L}^\top\mathbf{g}$ is a compliance, and

\begin{equation*}
\mathbf{F}_{law} = \left(\mathbf{F}_{2D} - \mathbf{F}_{walls}\right)_{fine}
 + \mathbf{F}_{walls,\,fine} - \mathbf{F}_{walls,\,own}
\tag{R2.24e}
\end{equation*}

holds every number of (R2.24a), on the pairs of loads ($\varepsilon_{xx}, \tau, q, M, \mathbf{N}$, and the free strain of each ply for
$\varphi_T$ and $\Delta u_{x,T}$). The first difference is what the corner's own stress field does and walls do not. Both legs carry the same loads
beyond it, so it does not depend on their length. The second is what the section's elements miss of the walls' solution near the corner:
the same walls on a fine mesh less those on the section's own elements.

On long walls the compliances are up to a thousand times their difference, and a taper's rates and a ply's derivatives are differences of
laws again. So each solution is corrected by what is left of its equations, taken from the strains at the points and not from the
stiffness matrix, whose entries are up to $10^{13}$ times what bends a long wall. The laws are then good to about $10^{-11}$.

The comparison has to be with walls that shear, and not with laminate theory. The normals of a wall turn along the beam next to its
ends over the length

\begin{equation*}
\ell = \sqrt{D_{66}/S_x},
\tag{R2.24f}
\end{equation*}

with $S_x$ the wall's transverse shear stiffness. That is about 0.3 thicknesses in a solid laminate and 3 to 4 in a sandwich with a
foam core. The walls of the section do this turning themselves. A law that holds it too counts it twice, and in a sandwich that was the
larger part of the law: the edgewise shear stiffness of a two-cell box with [45/foam/45] walls came out 37 to 55 % too high (D6, SM-035).

A corner sharper than about 18° has no such 2D section without the two walls overlapping. It keeps its angle and does not slip, its normals are bonded as below,
and a `UserWarning` names it. A wedge of 12 to 17° between two skins is then within 2 % of the 2D mesh in every stiffness, 3 % in the edgewise shear of a sandwich.

**What the normals are bonded to.** The end of a wall lies on the wall beside it, so its normal, a line along that wall, must turn along the beam as
the wall's own warping does. With $\mathbf{t}_k$ and $\mathbf{n}_k$ the direction and the normal of the wall $k$ that ends and $h$ the wall it ends on,

\begin{equation*}
\gamma_{xn,k} = \frac{\gamma_{xs,h} - (\mathbf{t}_h\cdot\mathbf{t}_k)\,\gamma_{xs,k}}{\mathbf{t}_h\cdot\mathbf{n}_k} .
\tag{R2.24g}
\end{equation*}

Any displacement $u_x$ that is linear over the corner meets it, whatever the angle. A stiffness holds it, here and in $\mathbf{F}_{walls}$. Without
it the normals are free, the torsional moment $M_{xs}$ of a wall drops to zero at its end, and a web with a face on one side of its core only comes out 20 to
30 % too soft in shear.

The compliance $c$ may have either sign. Where a 4 mm wall runs into one of 10 mm, its last 5 mm are inside
the other and do not bend, so the corner is stiffer than the walls as drawn: $c \approx -5\,\text{mm}/D$, with $D$
the thin wall's bending stiffness. Left out, that makes the twist of such a box under pressure up to 1.8 times
too large. The turn under $\mathbf{N}$ is smaller by a thickness over a wall's width and is left out.

In the solve the forces are read from the strains of the walls' end elements. An element cannot jump, though:
it spreads the slip $a = \Delta u_x$ over its length and reads a force from it that is not there. With
$\mathbf{v} = \mathbf{G}\mathbf{u}$ the forces read and $\mathbf{K}_e$ the end element's stiffness,

\begin{equation*}
\mathbf{r} = \mathbf{v} - \mathbf{P}\,\mathbf{a},
\qquad
\mathbf{P} = \sum_{walls}\mathbf{G}\,\mathbf{K}_e^{+}\,\mathbf{G}^\top .
\tag{R2.24b}
\end{equation*}

The corner's complementary energy, with (R2.24b) for the forces, is eliminated down to a stiffness on
$(\varphi, q, \mathbf{s}\cdot\mathbf{N})$, one point of the strain energy. Without $\mathbf{P}$ the answer drifts with the
length of the elements.

The shear strains of (R2.24g) must not hold the slip either. In an element whose $\gamma_{xs}$ is a polynomial of degree $m - 1$, a jump at an end spreads as
the polynomial $\delta$ with $\int \delta\,p\,\mathrm{d}s = p(\text{end})$ for every $p$ of that degree. So $\gamma_{xs}$ is read as

\begin{equation*}
\gamma_{xs}(\text{end}) \approx \int w\,\gamma_{xs}\,\mathrm{d}s,
\qquad
w = 0 \text{ at both ends},
\quad \int w\,\mathrm{d}s = 1,
\quad \int w\,s\,\mathrm{d}s = s_{end},
\tag{R2.24h}
\end{equation*}

which is right for a strain that is uniform or linear and does not see a jump at either end. Elements of lower order meet as many of
the conditions as they can.

Next to a corner a wall is cut once more, 2.5 of the corner's largest thickness from it, where the element there is twice as long or longer. A long
element spreads the turning (R2.24f) over all its length, and the second part of (R2.24e) puts that right only for forces that do not change along
the wall. On a box with 10 mm and 4 mm walls the twist under pressure was 36 % low without the cut.

**In the solve** each corner is one more point of the strain energy. For a step of a gradual turn its strains are
$\varphi$ and $\beta$ of the walls less those of (R2.22), held near zero by a stiffness of the order of
the walls' own bending stiffness over a thickness. Nothing else changes, so loads, decaying modes,
mode bases, curved and twisted beams and free strains all take it.

### 3.14 Walls that thicken where they turn

Where a wall turns, a layer that moves out along the normal gets longer round the contour. The layer at
height $\zeta$ moves by the thickening of the plies between it and the reference line,

\begin{equation*}
w(\zeta) = \int_0^\zeta \varepsilon_{nn}\,\mathrm{d}\zeta',
\qquad
\varepsilon_{nn} = \varepsilon_{T,nn} - \frac{1}{C_{nn}}\sum_{j \ne nn} C_{nj}\,(\varepsilon_j - \varepsilon_{T,j}),
\tag{R2.24c}
\end{equation*}

with $\sigma_{nn} = 0$ in every ply. The field $w\,\mathbf{d}$ is added to (R2.19). With $\mathbf{r}(s)$ the reference
line its gradients are

\begin{equation*}
\nabla (w\,\mathbf{d}) = w\,\nabla s \otimes \mathbf{d}_{,s} + \varepsilon_{nn}\,\nabla\zeta \otimes \mathbf{d},
\qquad
\begin{bmatrix}\nabla s & \nabla\zeta\end{bmatrix}
= \begin{bmatrix}\mathbf{r}_{,s} + \zeta\,\mathbf{d}_{,s} & \mathbf{d}\end{bmatrix}^{-\top} .
\tag{R2.24d}
\end{equation*}

The first term is the strain round the contour, $w$ over the radius; the second matters where $\mathbf{d}$ is not
along the normal. The strains in (R2.24c) contain both, so $\varepsilon_{nn}$ at the two Gauss points through each
ply solves a small linear system at every station along the wall. The result is one more linear part of the
strains in the unknowns, so the work of the hoop stress that presses the plies on one another, the last term of
(R2.23), comes with it. The change of $w$ along the wall is left out, as laminate theory does.

`corners="straining"` adds this on every element along which $\mathbf{d}$ turns. With `corners="rigid"` only the plies' own
$\varepsilon_{T,nn}$ counts (`WallMesh.free_stretch`). A body that shrinks alike in all directions then
stays free of stress on any smooth section.

**Curved elements.** `WallMesh.from_thin_walled(curves={wall: points})` draws a wall as a curve: the cubic spline
through its section points and the points given between them, measured by its own length. The nodes stand on it
and their directors are its normals, so (R2.19) needs nothing new. The direction of the wall, by which the plies
and the shear factors turn, is that of the reference line at each point. Walls over exact, aluminium ring of
$R/t = 12.5$, three points given on each wall:

| Walls round the ring | $EA$ | $EI$ |
|---|---|---|
| 3 | $1 + 9\times10^{-4}$ | $1 + 2.5\times10^{-3}$ |
| 4 | $1 + 3\times10^{-4}$ | $1 + 8\times10^{-4}$ |
| 8 | $1 + 2\times10^{-5}$ | $1 + 5\times10^{-5}$ |

A curved wall that meets its neighbour with a turn below 30° shares its director (R2.18a); a sharper one is a corner.

### 3.15 Walls of a tapered beam

Along a tapered beam the section's operators change with $x$ at fixed material point, and the solver
takes that to first order ([R9](R9_pretwist_taper.md)). Two things are particular to walls. The normals'
turns are $\mathbf{b} = \boldsymbol\omega\times\mathbf{n}$ (3.12), and a wall that turns along the beam
turns its $\mathbf{n}$ with it. With $\mathbf{T}$ the map from the unknowns $\mathbf{q}$ to the nodal field and
$\mathbf{L}$ its left inverse,

\begin{equation*}
\mathbf{g} = \mathbf{T}(x)\,\mathbf{q}
\quad\Rightarrow\quad
\mathbf{g}' = \mathbf{T}\mathbf{q}' + \mathbf{S}\,\mathbf{g},
\qquad
\mathbf{S} = \mathbf{T}'\mathbf{L},
\tag{R2.25}
\end{equation*}

so every strain gains $\mathbf{N}_x\mathbf{S}\,\mathbf{g}$, and the rates of $\mathbf{B}$ and $\mathbf{N}_x$ along
the beam gain $\mathbf{B}\mathbf{S}$ and $\mathbf{N}_x\mathbf{S}$. A thickness that changes lengthens
$\mathbf{n}$. `WallMesh.taper_rates` makes the rates of the mesh's rows from those of the section
points and the laminates.

The corners' law (3.13) moves with the section too: its angle changes, and its map with the angle. A
corner's strain $\varepsilon$ is held near zero by a large stiffness $C$, so terms of second order in the
taper, which the first-order solution leaves out, are not small once multiplied by $C$. What stays
finite is the reaction $\mathbf{r} = C\varepsilon$. The corner's part of the equation along the beam,

\begin{equation*}
\left(\mathbf{N}_x^\top\mathbf{r}\right)' = \mathbf{N}_x'^\top\,\mathbf{r} + \mathbf{N}_x^\top\,\mathbf{r}' ,
\tag{R2.26}
\end{equation*}

is therefore taken with $\mathbf{r}'$ from the station's own prismatic solution and its change along the
beam, where the large parts cancel exactly. The result then does not depend on $C$.

A joint moves across the section as the beam tapers, by $\mathbf{V}$ per unit length. The law (R2.24a) is that of a straight beam, so it holds
in the axes of the joint's own line, $\mathbf{x}' = \mathbf{x} + V_s\,\mathbf{t} + V_n\,\mathbf{n}$ with $V_s = \mathbf{V}\cdot\mathbf{t}$ and
$V_n = \mathbf{V}\cdot\mathbf{n}$. The strains it reads at a wall's end are turned to them by the smallest turn that takes the beam's
axis to the line, the one a tapered section's plies have (R9 section 3.5). To first order that is

\begin{equation*}
\varepsilon_{x'x'} = \varepsilon_{xx} + V_s\gamma_{xs} + V_n\gamma_{xn}, \quad
\varepsilon_{s's'} = \varepsilon_{ss} - V_s\gamma_{xs}, \quad
\gamma_{x's'} = \gamma_{xs} + 2V_s(\varepsilon_{ss} - \varepsilon_{xx}) + V_n\gamma_{sn} ,
\tag{R2.25a}
\end{equation*}

the turn of the walls is that about the joint's line, and what a short element spreads of the slip (R2.24b) is that of the
straight beam.

A joint takes the stiffness of the walls' end elements against the slip out again (R2.24b), and in a sandwich what is left is a small part of either. So the
joint has to read the strains just as the elements have them: the whole turn, the wall's own transverse shear strains, and tilted plies also in the
station's operators without the drift, whose rates along the beam enter the tapered solution (R9 section 3.5). A difference of second order in the taper is enough
to turn that small stiffness singular at a slope of about 0.01 (D6, SM-045).

### 3.16 Shear-deformable walls that end at each other's faces

`WallMesh.from_thin_walled(junctions="faces")` gives the walls of 3.12 the ends of 3.11: the same
faces, the same mid-plane joints at corners, the same foot under a web that leans. What a buried part
does needs less said here than on Kirchhoff walls, because these walls have normals of their own.
A web's end at the height $h$ above the reference line of the wall it stands on is a point of
that wall's normal, and moves with it:

\begin{equation*}
\mathbf{u}_{end} = \mathbf{u} + h\,\mathbf{b},
\tag{R2.27}
\end{equation*}

with $\mathbf{b}$ the turn of the normal (3.12) where the foot stands. The web's shear flow $q$ at the
height $h$ then loads the wall with the line moment of 3.11, and the wall's own transverse shear lets the
normal turn under it. The slip of (R2.13) for a line is part of the solution, with no unknown
added for it.

A foot has a width $b$, though, and under it the turn is less, by the factor $f(b/\ell)$ of
(R2.13). The foot therefore holds the wall it stands on against transverse shear, as one more
point of the strain energy:

\begin{equation*}
U_{foot} = \tfrac12\,K\,\gamma_{xn}^2,
\qquad
K = 2\sqrt{S D}\left(\frac{1}{f(b/\ell)} - 1\right),
\tag{R2.28}
\end{equation*}

so that a line moment $m$ turns it by $m f/(2\sqrt{SD})$. $K$ vanishes with the width of the foot. At a corner
each wall hangs from the joint by its own normal, and a corner that changes its angle (3.13) takes the
law of the corner drawn by the mid-planes.

Two walls that carry on with a turn below 30° are one smooth wall (R2.18a) and meet at the section point
with one normal.

The sections of the table in 3.11, solid over thin-walled, with four elements along each wall:

| Section | $GA_z$ Kirchhoff | $GA_z$ shear-deformable | $GJ$ Kirchhoff | $GJ$ shear-deformable |
|---|---|---|---|---|
| 20 mm caps, 4 mm webs | 1.005 | 1.003 | 1.004 | 1.003 |
| 70 mm caps, 4 mm webs | 0.999 | 0.999 | 0.997 | 0.999 |
| 70 mm caps, 20 mm webs | 1.000 | 1.001 | 1.000 | 1.001 |
| 120 mm caps, 20 mm webs | 0.985 | 0.986 | 0.986 | 0.991 |
| 70 mm caps, 20 mm webs leaning 37° | 1.018 | 1.018 | 1.010 | 1.011 |
| 120 mm caps, 20 mm webs leaning 37° | 1.010 | 1.011 | 1.001 | 1.007 |
| 34 mm sandwich panels, 4 mm webs | 0.995 | 1.016 | 0.997 | 1.012 |

(The Kirchhoff columns differ from 3.11's by up to 2 %: the solid mesh here is the one of the tests, six elements along
each wall and one row per ply.) Run to the section points, the same walls are up to 56 % too soft in shear.

### 3.17 Joints of three walls

A web's foot does to the wall it stands on, and that wall to the web, what the two walls of a corner do to
each other (3.13). The angles between the walls change as they strain, and a moment at the web's foot
works on that change: a web that bends drives a shear flow round the cells beside it. A joint of three
walls has the law (R2.24a) of a sharp corner, with two turns against the first wall, two shear flows and two
moments, out of the first wall and into each of the others, and three hoop forces:

\begin{equation*}
\boldsymbol\varphi = \boldsymbol\varphi_x\,\varepsilon_{xx} + \boldsymbol\varphi_\tau\,\tau + \mathbf{d}\,\mathbf{q} + \mathbf{c}\,\mathbf{M} + \boldsymbol\varphi_T,
\qquad
\Delta\mathbf{u}_x = \mathbf{g}_x\,\varepsilon_{xx} + \mathbf{g}_\tau\,\tau + \mathbf{e}\,\mathbf{q} + \mathbf{d}^\top\mathbf{M} + \mathbf{s}\,\mathbf{N} + \Delta\mathbf{u}_{x,T} .
\tag{R2.29}
\end{equation*}

The numbers come from (R2.24e), as for a sharp corner. Forces in the
section plane reach it in four independent ways and have three hoop forces, so $\mathbf{s}$ is a least-squares fit. The plies' free strains give $\varphi_T$. The normals of the two walls in line stay
continuous along the beam; the web's follows the mean of the two (R2.24g). A wall that a leaning web's foot stands on part of the way
along (3.16) is cut there and bends at the cut as two walls would. A foot closer to the section point
than that wall's thickness stands at the section point: the piece in between would be too short to have strains
of its own. The moments and hoop forces act about and along the mid-planes, wherever the reference lines are.

The 2D joint is drawn as the 2D mesh of the whole section draws it: the web stands on the face of the wall
it meets. Joints of three walls that this mesh can only tie (no two within 30° of a line, two in line with different plies, a thick
wall that leans) keep their angles, and a `UserWarning` names their section points. They still have the bonds (R2.24g) and the part of (R2.24e) that
needs no 2D joint, the walls on a fine mesh less those on the section's own elements, so a web keeps its shear stiffness between unlike
skins. Corners too sharp to draw have the same. Joints of four or more walls stay rigid, with a warning.

### 3.18 Walls whose laminate changes along them

`WallMesh.from_thin_walled(ramps={wall: laminate at its end})` lets the thickness of every ply change along a
wall, from that of the wall's own laminate at its start to that of the ramp's at its end. Both laminates have the
same plies in the same order; an offset may change too, so a wall may thicken to one side of its line. With
$\zeta^-(s)$ and $\zeta^+(s)$ a ply's faces, straight along the wall, a point of it is at

\begin{equation*}
\zeta(s, \eta) = \tfrac12\left(\zeta^- + \zeta^+\right) + \tfrac12\,\eta\left(\zeta^+ - \zeta^-\right),
\tag{R2.30}
\end{equation*}

and (R2.19) is differentiated at that point through the element's map, slope included. A ramp is thus no staircase of uniform
walls: its plies' slope and the hoop stress that turns with it are in the strains. The transverse
shear factors of each element are those of the laminate at its middle, and a corner or a joint takes the laminate
that stands there. The plies keep their angles to the wall's reference line. A ply cannot thin
to nothing: end it at a section point, where the next wall's laminate lacks it.

### 3.19 Walls of general materials

The walls take the materials of the 2D mesh: any positive definite 6 x 6 stiffness, fibres tilted out of the wall
(`with_tilt`, `with_helical_fibres`), fibres that turn along the beam (`angle_rates`) and loss factors.

**Plies that couple.** A ply whose fibres lie in the wall has no coupling between its transverse shear
$\boldsymbol\gamma_t = (\gamma_{sn}, \gamma_{xn})$ and its strains $\mathbf e = (\varepsilon_{xx}, \varepsilon_{ss}, \gamma_{xs})$ in
the wall's plane. A tilted fibre has. With $\sigma_{nn} = 0$ taken out, such a ply's transverse stress is

\begin{equation*}
\boldsymbol\tau = \mathbf G\,(\boldsymbol\gamma_t + \mathbf F\,\mathbf e), \qquad \mathbf F = \mathbf G^{-1}\mathbf C_{tp} ,
\tag{R2.31}
\end{equation*}

and because $\boldsymbol\tau$ passes from ply to ply, each shears by a different amount. One $\boldsymbol\gamma_t$ for all
plies, as (R2.19) has, holds alternating tilts back. Ply $k$ takes instead

\begin{equation*}
\boldsymbol\gamma_{t,k}(\zeta) = \mathbf g_k\Bigl(\boldsymbol\gamma_t + \sum_j \mathbf w_j\,\mathbf F_j\,\bar{\mathbf e}_j\Bigr) - \mathbf F_k\,\mathbf e(\zeta), \qquad
\mathbf w_j = \Bigl(\sum_i t_i\,\mathbf g_i^\top\mathbf G_i\,\mathbf g_i\Bigr)^{-1} t_j\,\mathbf g_j^\top\mathbf G_j\,\mathbf g_j ,
\tag{R2.32}
\end{equation*}

with $\mathbf g_k$ the wall's shear factors and $\bar{\mathbf e}_j$ the mean over ply $j$. Under $\mathbf e$ alone the wall then shears freely,
and the resultants keep their coupling. Free strains go the same way, with $\mathbf F\mathbf e_T + \boldsymbol\gamma_{t,T}$ for $\mathbf F\mathbf e$. The
part beyond $\boldsymbol\gamma_t$ is a slide of the layers over each other. On a twisted beam it is carried across fixed
points like every other field, which adds strains in the plane. The laws of corners and joints (3.13, 3.14's
thickening) take each ply's stiffness with $\sigma_{nn}$ and $\boldsymbol\tau$ zero.

**Losses.** The loss matrix is a first-order change of the 6 x 6: that of the sections with the moduli
$\mathbf C \pm h\,\mathbf C''$, by a central difference. The walls' shear factors, condensation and corner laws are
taken anew for each, so their losses are in.

**Steered fibres.** The rate of each ply's stiffness along the beam enters the first-order taper solution
([R9](R9_pretwist_taper.md) section 3.5), again by differences of the whole wall law.

**Second-order taper.** `taper_order=2` ([R9](R9_pretwist_taper.md) section 3.6) needs only the section moved along the beam, which 3.15 already
gives. The corners' laws are held as they are at the station.

### 3.20 Loads, heat and decaying modes on tapered walls

A load along a tapered beam, a temperature and the decaying modes all use the rates of 3.15. Three things are added.

**Forces on unknowns that turn.** The nodal forces $\mathbf f$ do work on the nodal field, whose unknowns change along the beam
as (R2.25) says. A force that stands still in space therefore has the rate

\begin{equation*}
\frac{d\mathbf f}{dx} = \mathbf f_{,x} + \mathbf S^\top\mathbf f .
\tag{R2.33}
\end{equation*}

It is of first order in the taper, so it enters the first-order equation with the operators' rates
([R14](R14_hygrothermal_sections.md) section 3f). In the zeroth-order equation its large torques would cancel only up to higher orders of the taper.

**What holds a corner does no work.** The corner's stiffness $C$ (3.13) is a constraint. Its parts of the mass matrix of a decaying mode's rate, and of
a load's rate, are taken off as in (R2.26), with the reaction from the station's own solution.

**Modes close to each other.** A thermal end zone needs the decaying modes of the tapered station's own operators, found by
Newton's method from the prismatic ones. Thin walls have modes of nearly the same rate, which mix at once with the taper.
Where the iteration fails or finds a mode twice, it starts again from the tapered operators on the span of the station's modes.

**Plies that turn with their walls.** Where a wall turns along the beam at the rate $\alpha'$, its material turns too. Its stiffness, loss
stiffness and free strains then have the rates of a turn about the beam axis,

\begin{equation*}
\mathbf C_{,x} = \alpha'\left(\mathbf J\mathbf C + \mathbf C\mathbf J^\top\right),
\tag{R2.34}
\end{equation*}

with $\mathbf J$ the generator of that turn for stresses in Voigt order. `mesh.wall_rates(taper_rates)` reads $\alpha'$ of each element from the nodes, and
`SolidSectionAnalysis(wall_rates=)` applies it, on walls and on 2D meshes. Without it the plies keep their directions in space, which is
right for walls that do not turn.

On a coupled $\pm 20^\circ$ box whose four points all move, the taper's part of the response is within these bounds of the 2D mesh: free
curvatures of cooling $0.02\times10^{-6}$ per metre beside a shortening of $170\times10^{-6}$, strains under pressure 7 % of the largest, the slowest
decay rate 3 % and its change along the beam 5 %. A box whose stations turn at 0.002 rad/m has the twisted beam's change of twist
under pressure to $10^{-3}$. The thermal end zone's rates are within 1 % of the largest. The terms are of first order: at 0.02 rad/m that change is 3 % low.

### 3.21 Spin and prestress

The geometric stiffness of a prestress $\boldsymbol\sigma_0$ ([R17](R17_section_dynamics.md) section 3.2) sums
$\boldsymbol\sigma_0$ times the quadratic part $\tfrac12 u_{c,i}u_{c,j}$ of the strains over the quadrature points. On walls the
strain energy also holds strains that are not those of a point: a corner's law reads the walls' strains at their ends (3.13, 3.17), a curved
wall's thickening follows the strains through it (3.14), and a normal keeps its length. Each is linear in the strains, so
what works on it works on their quadratic part. With $\mathbf H$ the matrix that takes a law's strain from the strains
$\boldsymbol\varepsilon_r$ at the points it reads, $\mathbf f$ its force, and $\rho$ the force along a normal $\mathbf d$ that keeps its length,

\begin{equation*}
\mathbf K_\sigma = \sum_p w_p\,\mathbf L_p^\top\boldsymbol\sigma_0\mathbf L_p
+ \sum_r \mathbf L_r^\top\big(\mathbf H_r^\top\mathbf f\big)\mathbf L_r
- \sum_{\mathbf d}\frac{\rho}{|\mathbf d|^2}\,\mathbf I_{\mathbf d},
\tag{R2.35}
\end{equation*}

where the bracket is read as a stress tensor and $\mathbf I_{\mathbf d}$ is the identity on the motion of the normal's end. The last term is the draw of the end,
$\tfrac12\beta^2$ of its length as it turns by $\beta$. $\rho$ stands for the stress through the thickness, and takes in the force of a web's end
that hangs from the normal (3.16). The wall's end moves with it.

Only the walls' stresses are given. The forces a corner's law reads follow from those of the end elements, and its moments from
equilibrium of the normals there. This is exact where no load acts on the normals at the corner. The unit states of
$[\mathbf q'; \mathbf q]$ behind the geometric tensor are not in equilibrium one by one, so there $\mathbf f$ comes from their strains.

A load of fixed direction acts on the normals too, with a force $f$ along $\mathbf d$, and adds

\begin{equation*}
\mathbf K_f = \sum_{\mathbf d}\frac{f}{|\mathbf d|^2}\,\mathbf I_{\mathbf d}.
\tag{R2.36}
\end{equation*}

It is part of `ModeBasis.load_geometric`, and for the centrifugal load part of the spectrum's spin softening. It matters for thick walls: 4 % of the
softening of a rotation on a box with 70 mm caps, $5\times10^{-5}$ on 4 mm walls.

With (R2.35) a rigid rotation is free under any section force, to round-off. Without the corners' part, a torque of 30 kN m on a $\pm20^\circ$ box held
it on a spring that gave a false resonance at 59 rad/s, beside the first true one at 242 rad/s.

- A tube of 64 straight walls whirls as the inextensional ring within 0.2 %, and as the solid tube within 0.2 %.
- A $\pm20^\circ$ box spinning at 150 rad/s has the solid section's cut-on frequencies within 0.2 %.
- Stress round the contour peaks at corners, and a wall's end element spreads it over its length. The change of the cut-ons under a torque
  needs four elements along a wall (0.04 % of the frequency); with two it is up to 0.7 % off.

### 3.22 Pressure on the walls

A pressure $p$ along a wall's normal does the work $\int p\,\delta u_n\,ds$ on the movement of 3.10, so a section that
deforms in its plane carries it as a frame of its walls. Its resultant per unit length about the origin is
$\mathbf q = \int p\,[0, 0, 0, n_y, n_z, y n_z - z n_y]^T ds$ (order N, M_y, M_z, V_y, V_z, T). Even pressure all round a closed section
has none. Any other is carried by section forces that change along the beam, $\mathbf F' = \mathbf T\mathbf F - \mathbf q$ with the
$\mathbf T$ of 3.5. With no section force at $x = 0$,

$$
\mathbf F_0 = \mathbf 0,\qquad \mathbf F_1 = -\mathbf q,\qquad \mathbf F_2 = -\mathbf T\mathbf q,\qquad \mathbf F_3 = -\mathbf T^2\mathbf q = \mathbf 0,
\tag{R2.38}
$$

$\mathbf F_k$ the $k$th derivative at $x = 0$. The strains and unknowns are then polynomials of degree two. Their
derivatives $\boldsymbol\psi_k$, $\mathbf w_k$ follow from the last down, each on the matrix of 3.5 with the higher ones on the right:

$$
\begin{gathered}
\mathbf e_k = \mathbf Z\boldsymbol\psi_k + \mathbf Y\boldsymbol\psi_{k+1} + \mathbf B\mathbf w_k + \mathbf N_x\mathbf w_{k+1} + \mathbf H\mathbf w_{k+2},\\
\int\big(\mathbf B^T\mathbf K\mathbf e_k - \mathbf N_x^T\mathbf K\mathbf e_{k+1} + \mathbf H^T\mathbf K\mathbf e_{k+2}\big)ds = \mathbf f_k,\qquad
\int\big(\mathbf Z^T\mathbf K\mathbf e_k - \mathbf Y^T\mathbf K\mathbf e_{k+1}\big)ds = \mathbf F_k,
\end{gathered}
\tag{R2.39}
$$

with $\mathbf f_0 = \int p\,\mathbf U_n^T ds$ and no other. $\mathbf H$ is new: the wall bends along the beam where its movement curves,
$\kappa_{xx} = -\partial^2 u_n/\partial x^2$. Section forces that vary linearly never call on it. The beam strains with no section force are work-conjugate to the
section forces, as in (R2.15): $\boldsymbol\psi_f = \int \boldsymbol\Phi^T\mathbf K\mathbf e_0\,ds$, so
$\boldsymbol\psi = \mathbf S\mathbf F + \boldsymbol\psi_f$. They are what `solid.LoadResponse` gives for a 2D section ([R15](R15_section_loads.md)).

**Closed ends.** Pressure on a closed end pushes the beam along its axis by $-pA$, with moments of the enclosed area $A$ about the
section's axes. It is part of the beam's $N$, $M_y$ and $M_z$, so the response leaves it out and `end_thrust` gives it.

**Foam in the cells.** A fill holds the walls apart, so the pressure goes through it and hardly bends them. A filled cell is an
isotropic body in the section plane, bonded to the walls' inner faces, with the movement $\mathbf u$ and the forces
$\mathbf t$ on its edge joined by Kelvin's solution in plane strain, $\mathbf G\mathbf t = \mathbf H\mathbf u$. The values are constant on each short piece of the
edge and the integrals are exact. The edge moves with the walls, less the foam's free contraction $\mathbf C\boldsymbol\psi$ under the
beam strains, which adds to the matrix of 3.5

$$
\begin{bmatrix}\mathbf T & -\mathbf C\end{bmatrix}^T \mathbf L\,\mathbf G^{-1}\mathbf H\,\begin{bmatrix}\mathbf T & -\mathbf C\end{bmatrix},
\tag{R2.40}
$$

made symmetric and free of rigid movements, with $\mathbf L$ the pieces' lengths and $\mathbf T$ the walls' movement and turn at each piece. A wall
bends on foam over about $(2D/E_f)^{1/3}$, so the walls round it are split to follow that. The foam's own axial stiffness is
left out, as it is from the section's stiffness.

*Joints beside foam.* The foam ends at the faces of a web, and the skin over the web's thickness stands on the web. It bends most where it leaves the web, so a skin
held at the web's middle only has lost most of that where its bending length is shorter than the web is thick (D6 TW-018). Where two walls round a filled cell turn by
45 to 135 degrees, the parts of them between that point and the foam's edge therefore do not bend round the section. At the foot of a web the skin still turns a little in the material
under it. A linear bending stress of moment $M$ on the edge of an isotropic half plane turns its own strip of thickness $t$ by

$$
\theta = \frac{18}{\pi}\frac{(1-\nu^2) M}{E t^2} = \frac{M}{D}\,\frac{3t}{2\pi},
\tag{R2.41}
$$

the mean that does the work of $M$, from $\iint_{-1/2}^{1/2} x\xi\ln|x-\xi|\,dx\,d\xi = -1/16$ in Flamant's solution. So the last $3t/2\pi$ before the foam bends as well. At a corner of two walls there is no such body, and nothing of
the joint bends. Inside a joint the wall reads the strains at its face. Without `fill` nothing of this applies: a hollow section's moments are those of a frame on its mid-lines, which are larger.

*Stresses in the foam.* The forces $\mathbf t = \mathbf G^{-1}\mathbf H\mathbf u$ on the edge are its normal and shear stress, $\sigma_n$ and $\tau$. The stress along the edge, and along the beam, follow from the
stretch $\varepsilon_s = \partial u_s/\partial s$ of the edge less the free contraction, and from the beam's axial strain:

$$
\sigma_s = \frac{E_f}{1-\nu^2}\,\varepsilon_s + \frac{\nu}{1-\nu}\,\sigma_n,\qquad \sigma_x = \nu(\sigma_n + \sigma_s) + E_f\,(\psi_1 + z\psi_2 - y\psi_3).
\tag{R2.42}
$$

**Stresses through a wall beside foam.** The plies' interlaminar stresses follow from the balance through the wall, from a face where the stress is known. Without foam that is the
bottom face, under the pressure on it or none. A wall with foam on one side starts at its other face, and the balance then gives the foam's stress on it. A wall with foam on both sides
starts at the foam's own normal and shear stress on each face (R2.42), no nearer to a corner of the foam than the wall is thick, and takes the mean of the two.

**Limiting cases.** A ring has the hoop force $pR$. A rectangular box of one wall thickness has the corner moment $p(a^3+b^3)/12(a+b)$.
Both come out to round-off.

## 4. Algorithm

1. Take each laminate's full law, or for a rigid section condense it by (R2.2) with the chosen
   hoop option.
2. Discretise $w$ on each wall by one cubic Lagrange element (or `n_sub`), the nodes at
   the section points shared between walls; integrate (R2.9) with 5-point Gauss.
3. Assemble $\mathcal{K}$ and solve (R2.10), then (R2.11), for the six unit forces.
4. Form $\boldsymbol\Phi$ at the Gauss points and the flexibility and stiffness (R2.12).
5. Compute the centres (R2.13), the torsional warping and $E\Gamma$ (R2.14), and the mass
   properties (R2.15).

**Exactness of one element per wall.** On a straight wall the $\boldsymbol\psi$ parts of the
strain are linear in $s$. At the first level $\partial_x N_{xx} = 0$, so $N_{xs}$ is constant,
$\gamma_{xs}$ is linear and $w_1$ is quadratic. At the second, $\partial_x N_{xx}$ is linear in $s$,
so $N_{xs}$ is quadratic and $w_0$ is cubic. Cubic elements contain both, and the
integrands are polynomials of degree at most 6, which 5-point Gauss integrates exactly.

The same holds in the plane. At the first level $N_{ss}$ is constant and $M_{ss}$ linear; at the
second $N_{ss}$ is linear and $M_{ss}$ quadratic, so the wall strains are at most quadratic, $u_s$ is
cubic and $u_n$ quartic. The frame element (`thin_walled.in_plane`) has just those: the end
displacements and rotations, two bubbles in $u_s$ and one in $u_n$. One per wall is exact, and
splitting the walls changes the stiffness by round-off only.

## 5. Implementation

`thin_walled.ThinWalledSectionAnalysis` (`stiffness`, `flexibility`,
`classical_stiffness`, `shear_centre`, `tension_centre`, `warping_constant`,
`point_warping`, `mass_properties`, `wall_strains`); `thin_walled.wall_stiffness`
(`condense`, `beam_wall_stiffness`, `gbt_wall_stiffness`, (R2.2));
`thin_walled.section_analysis.wall_law` (the hoop options); `thin_walled.in_plane` (the
frame element, (R2.17)); `axes.mass_matrix` (R2.16).
`law_strains_at` gives the wall strains as the wall law takes them, all six for a deformable
section; `wall_strains_at` the four of (R2.5) for either.
`ThinWalledSection` builds the analysis from its walls (`section.analysis`) and
reports its results in B by (R0.6).

`ThinWalledSectionAnalysis.pressure` and `ThinWalledSection.pressure` (frame B) solve 3.22; `thin_walled.pressure` has
`PressureResponse`, `outside_walls` and `end_thrust`, and `thin_walled.foam_fill` the foam. `SaintVenantRecovery.at(pressure=)` and
`SectionStrength.from_thin_walled(loads=)` add its strains to those of the section forces before the ply check.

Shear-deformable walls (3.12) are opt-in: `solid.WallMesh.from_thin_walled(geometry, laminates)`
is a mesh for `solid.SolidSectionAnalysis`, which gives the 6 x 6, the centres, the mass, the
restrained warping, the 3D stresses at any point of a ply and the section contract
(`SectionAnalysis.from_solid`), on straight, curved and twisted sections
(`initial_curvature`), with the free strains and residual stresses of a temperature or
moisture change (`hygrothermal`; `WallMesh.free_stretch` is (R2.21)). `solid.node_map.NodeMap`
holds how the walls' unknowns make the nodal field.
`WallMesh.from_thin_walled(corners="straining")` gives each corner of two walls the law of 3.13
(`solid.wall_corner`: `turn_map`, `turn_free` for a turn in small steps; `solid.wall_joint_cell.matched_law` for a sharp corner or a joint of
three walls); the default, `"rigid"`, is 3.12. `solid.SectionSpectrum` and
`solid.mode_basis.solid_mode_basis` (`"beam"` and `"spectral"`, with thermal load vectors) run on
it, as do `solid.SectionLoads` (`WallMesh.outline` gives the edges a pressure acts on), the
thermal end zones (`solid.hygrothermal.HygrothermalEndZone`) and the strength checks that
superpose either (`SectionStrength.from_solid(loads=)`).
`SectionAnalysis.from_thin_walled(mode_basis=)` builds the walls from a
`ThinWalledSectionAnalysis` and returns the section with its basis. `SolidSectionAnalysis(WallMesh, taper_rates=)`
gives the 6 x 6 and stresses of a tapered section (3.15), its free strains, loads, decaying modes and thermal end zones
(3.20), and a second-order taper (3.19). Spectra at a frequency or under a spin or
prestress and a basis' geometric terms follow 3.21, layup derivatives [R8](R8_layup_derivatives.md) section 3.21. Solid GBT raises
`NotImplementedError` for these walls.

## 6. Limits

- **Thin walls.** A2 leaves out the walls' own transverse shear; it would add boundary
  layers about $t/3$ wide at free edges and junctions. Use the solid section ([R3](R3_solid_section.md))
  for thick walls and through-thickness effects.
- **Rigid section (A1).** The option leaves the section's in-plane bending out, as textbook shear
  flow does {cite:p}`megson2017`: it gives the textbook answer to 0.012 % on a two-cell box. What it
  leaves out does not fall with the wall thickness. On that box in aluminium the inner web's shear
  stress is 10 % higher than the solid section's; with $\pm45°$ carbon walls $GA_z$ is 136 % too high
  and with walls of 20° carbon all round $GA_y$ over 20 times. The deformable section is within 0.5 %,
  0.7 % and 2.3 % ([V1](../v/V1_closed_forms.md)). No correction factor is applied to either.
- **Sandwich walls.** Kirchhoff walls leave out the core's shear, in the plane as along the
  beam, so a sandwich section is too stiff in shear with either model (35 to 70 % on a two-cell
  box with 20 mm foam cores). Use the solid section ([R3](R3_solid_section.md)).
- **Shear-deformable walls (3.12)** take the core's shear: on a box with 20 mm foam cores every
  stiffness is within 0.3 % of OpenSG's shell walls, where Kirchhoff walls are 4.6 % stiff in
  torsion. Three things to know. On an *open* section they lose torsional stiffness: a wall's
  twisting moment falls to zero at each of its ends, over about a thickness. At a free edge that
  is right (a solid strip has $1 - 0.63\,t/b$, and these walls give it to 2e-4). At a corner it
  is not: the normal of one wall is free to turn along the beam against the wall it meets,
  which a solid corner does not allow. Each wall end costs about $0.32\,t$ of contour: an
  aluminium channel is 1.8 % soft in torsion about its shear centre and a 30/−30/−30/30 one
  4 %, where the solid sections are within 0.1 and 1.1 % of Kirchhoff walls. OpenSG's shell walls
  lose the same (within 0.7 %). Closed cells carry torque in their walls' planes and lose
  nothing. With `corners="straining"` the normals are bonded to the wall they meet (R2.24g) and the 30/−30/−30/30 channel is within
  0.5 %. Second, the ply stresses in the wall's plane are laminate theory's, but the
  transverse shear stresses are uniform through each ply: right in resultant, not in shape.
  Third, the thickness does not change (`strain` has no $\varepsilon_{nn}$).
- **Shear-deformable walls whose shear flow acts beside their line (3.12).** That of a sandwich web with its face on one side does, and that
  of any wall drawn at one of its faces. It makes a twisting moment about the line the wall is joined at. At a joint the moment drops to zero, as at the corners of an open section above, and the wall bends out of its plane
  instead. With $a$, $b$ and $d$ the terms of the inverse of the wall's 6 x 6 $ABD$ for $\gamma_{xs}$ and $\kappa_{xs}$ about that line, $S$ its transverse shear
  stiffness along the beam and $h$ its height, the wall's shear compliance grows by the part

  $$ r = \frac{b^2}{a\,d - b^2}\,\frac{\tanh x}{x}, \qquad x = \frac{h}{2}\sqrt{S\,d}, \tag{R2.37} $$

  so the wall loses $r/(1+r)$ of its shear stiffness; half of $r$ if one end only meets other walls. A 0.5 m web with 4 mm of ±45° glass on 20 mm
  of foam loses 55 %, with 3 mm and 1 mm on its two sides 7 %, with 2 mm on each nothing. A web twice as high loses 38 % and 4 %. The section loses
  the web's share of that: a 1 m x 0.5 m glass box whose web carries half of the shear 33 %. Between skins of ±45° plies only the section comes out too stiff all the same, by 17 % on a
  1.2 m x 0.4 m box (D6 SM-040). `corners="straining"` has neither error (3.17). With rigid corners, walls that turn into one another are joined at
  their mid-planes with `junctions="faces"` and at their section points with `"points"`: there a box of 10 mm aluminium, 0.2 m high and drawn at its faces, is 9 % too
  soft and an 8 mm [30/−20/10] carbon one up to 28 %. A web is joined at its section points with either. `WallMesh.from_thin_walled` names the walls that lose
  more than about 5 % with rigid corners, with the number of (R2.37), in a `UserWarning` (D6 SM-040). Kirchhoff walls and the 2D mesh do not have the fault.
- **Decay rates of shear-deformable walls.** On 4 mm solid laminates and sections of 0.2 to 0.4 m
  the six slowest decaying modes, straight or curved and twisted, are within 3 % of the 2D
  mesh's, and waves along the beam down to 0.8 m long on a 0.4 m box within 4 %. A *rigid sandwich*
  corner is stiffer than a solid one, whose core gives as the facings pull round it, so the slowest mode of a box with 20 mm foam cores decays 17 to 19 %
  faster than on the 2D mesh (12 % with 5 mm cores). With `corners="straining"` the slowest is within 3 % on boxes of one cell and 6 % on
  boxes of two, with 1 mm to 3 mm faces on 10 mm to 20 mm cores. A basis of a few modes misses the same
  part of a wave in both engines; modes of nearly equal rate may enter it in another order.
- **Pressure on a box with off-axis plies, rigid corners.** A pressure bends a flat wall, and in a laminate
  whose bending and twisting are coupled ($D_{16}, D_{26}$) that bending makes a twisting moment
  $M_{xs}$. A solid corner passes it on to the next wall; on these walls it stops there, for the
  same reason as the torsional stiffness above. The section's own strains then miss a part that
  does *not* fall with the wall thickness. On a 0.4 m x 0.2 m box at 1 bar inside, the twist is
  −3e-6 rad/m against the 2D mesh's −134e-6 with [20/−20]s walls of 4 mm, −5e-6 against −66e-6
  with [45/−45]s, and −540e-6 against −773e-6 with one 20° ply; the axial strain is 30 to 40 % larger
  on the two angle-ply boxes, whose corners also change angle as the walls strain along and through
  their thickness differently. (The 2D mesh needs elements of about a quarter of the thickness at
  the corners here: with elements three times the thickness its own twist is 20 to 80 % off.) Use
  `corners="straining"` (3.13) or the 2D mesh for pressure on such sections. Aluminium boxes are within 5 %, round tubes meet Lamé's membrane limit, and weight
  and centrifugal loads, which hardly bend the walls, agree on coupled boxes too.
- **Pressure on thin walls (3.22).** It acts on the mid-lines, not on the outer faces, which are longer by about the walls' thickness:
  hoop stresses are within 5 % of the 2D section's on a two-cell box with 4 and 6 mm walls and on a hollow blade-like section with 8 mm skins, away from the joints.
  The corners are rigid as above, so on boxes with off-axis plies the **beam strains** under pressure are not usable where the angles are not balanced through the
  thickness: with [45/−45]s walls the twist is zero against 2.6e-4 rad/m at 1 bar, with [0/45] it is 65 % too large. The hoop stresses on those boxes are
  within 4 %. The cells are hollow unless `fill=` is given. With it, on a glass box of 0.6 m x 0.2 m with two webs, solid caps and 8 mm skins, the largest
  ply exposure under pressure alone away from the joints is 0.056 where the 2D section has 0.050 (foam of 60 MPa; hollow: 0.49), 0.146 for 0.133 at 20 MPa and
  0.016 for 0.013 at 150 MPa. At the face of a web the skin's bending stress is within
  6 % of the 2D section's on boxes of one isotropic material, with skins of 2 to 8 mm and webs of 8 and 24 mm, and at the corners of the box up to 20 % high. Laminated skins turn more in the joint than (R2.41)
  allows, so there the largest exposure is on the safe side: 0.23 for 0.16 with 4 mm glass skins on 50 MPa. On an aerofoil with two webs and solid caps
  the largest at the webs' feet is 0.19 for 0.18 (4 mm skins) and 0.18 for 0.16 (2 mm skins on 16 mm webs), and in the webs 0.055 for 0.060 and 0.047 for 0.035. The very end of a
  web is up to 13 % low, where the 2D section has the notch between web and skin; so are single points of a cap within half a millimetre of that notch. The stresses in the foam (`fill_stresses`), away from its corners by half a skin
  thickness, are within 1 % of the 2D section's in crushing and up to 11 % low in the largest shear and von Mises stress on those boxes. Stresses inside a
  corner or a web's foot need the 2D section. The response is linear: a flat wall that moves by more than about half its thickness also stretches, and is then stiffer than this. The walls stay where they are drawn: pressure that grows as they flatten under bending, and buckling, are left out. Not with
  `junctions="faces"`, a rigid section, or a curved or twisted beam; no layup derivatives.
- **Rigid corners do not spring in.** Where two walls of a 2D mesh meet, the material of one wall
  expands across the thickness of the other, and the corner's angle changes with temperature
  by about the difference between the walls' in-plane and through-thickness free strains,
  whatever the thickness. The walls bow, and a pretwisted closed section untwists: an
  aluminium-stiff 0.4 m x 0.2 m box whose walls only thicken, pretwisted at $k$, changes its
  twist rate by $0.49\,k\,\varepsilon_{T,nn}$ on the 2D mesh ($0.32$ for a square box, $1.0$ at
  4 to 1). Shear-deformable walls and Kirchhoff walls give none of it: their corners are
  points. For carbon/epoxy cooled by 100 K at a pretwist of 0.05 rad/m that is 5e-5 rad/m.
  Corners with `corners="straining"` spring in, as mitred ones do: a corner filled with resin or
  with plies that run through differently needs the 2D mesh.
- **Straining corners (3.13).** Under pressure in five layups the twist of the 0.4 m x 0.2 m box is
  within 3 % of the 2D mesh's with sharp corners and within 1.5 % with corners of 30 mm radius, 4 % with [30/−10]
  ([example 64](../../examples/64_corner_boxes/)), the strain along the beam within 5e-6 and 5e-7; cooled at a pretwist, the change of
  twist is within 3 % and 2 %. With 4 mm walls on one pair of sides and 10 mm on the other it is within 6 %. The numbers are
  for two elements along each wall, and one or four give the same where a wall is longer than about ten times the corner's thickest
  wall. On 50 mm caps 0.25 m long one element is not enough: 39 % against 14 % off with two. Section points of the caller's own that leave an element of
  only one thickness beside a sharp corner give a twist under pressure 8 to 20 % off, for a reason not known yet. The most demanding layup is an unsymmetric one, [30/−10].
  Walls that carry on in one line keep their angle. A free strain that varies through a ply counts at the corner by its mean.
- **Joints of three walls (3.17).** On a 0.4 m x 0.2 m box with a web at 1 bar in one of its two cells, 4 mm walls,
  the twist is within 1.2 % of the 2D mesh's in four layups and 3 % with [30/−10], and with a 10 mm web between
  4 mm caps it is within 4 %. The change of twist of the cooled box at a pretwist is 1 to 8 % too small. Thick caps are further off, because the terms (R2.24a) leaves out grow with the thickness over the
  wall's width: with a 10 mm web and 4 mm sides, 3 % at 20 mm caps and 14 % at 50 mm; with 20 mm caps, a 20 mm web and 10 mm
  sides, 9 %. Use the 2D mesh where such a section's twist under pressure matters. With rigid web joints it is 35 % too small with
  [20/−20]s walls and half with [45/−45]s. The law also carries shear stiffness: with rigid corners and
  joints that box is 15 % soft in $GA_z$ with [45/−45]s walls, and within 1.5 % with `corners="straining"`. Joints of
  four or more walls stay rigid, and others the small 2D section cannot mesh without ties keep their angles, each with a `UserWarning`.
- **Sandwich joints (3.13, 3.17).** On 21 made-up boxes of one to three cells with 1 to 4 mm faces on cores of 10 to 25 mm, solid walls among them, and
  `junctions="faces"`: $EA$, $EI$ and $GJ$ are within 1 % of the 2D mesh's (2 % on a 25 mm core) and $GA$ within 4.3 %, 5.1 % on a core of 20 MPa. With `"points"` $GA$ is within 6 %, 8 % on a 25 mm
  core. The slowest decay rate is within 5.1 %, 7.3 % with `"points"`. The rest is of the first order in the thickness over a wall's
  width: at 2 and 4 times the size $GA$ is within 0.6 and 0.2 %. Skins with one face only are 2 to 5 % low in $EA$ and $EI$ with rigid corners too. **With rigid corners, the default, a web with a face on one side of its core only makes the section 18 to 27 % too soft in shear
  along the web** (D6, SM-040), and more where that web carries most of the shear; with `corners="straining"` it is within 2 %, and within 1 % between
  unlike skins. Where the web leans by 30 or 45°, $GA$ is within 3.3 %; with `junctions="faces"` the decaying modes of such sections are refused with an error.
  Four sandwich walls in a cross have no law: $GA$ is 20 % high one way and 10 % low the other.
- **Other outputs with sandwich joints.** The warping stiffness $E\Gamma$ is within 1.5 %, and 2 to 5 % high on boxes that lean by 30 or 45° (rigid corners: up to 48 % low). Its shear part $S$ is that of
  the same walls with rigid corners: between straining ones it would be a small difference of the walls' and the joints' energies, which hangs on the element length and can come out negative. It is 0 to 7 %
  low, 10 % on a ±45° box that leans by 45° with `"points"` and 17 % on one of 0.16 m x 0.12 m, where it is 3 % of $GJ$. The twist under pressure is within 10 % and the axial strain within 21 % (rigid corners: 12 and 50 %); the loss stiffness within 1 % of
  the diagonal (17 %). **Face stresses** in the elements beside a joint, and with two elements to a wall anywhere on it, are off by up to a third of the
  peak under torque, because an element spreads the joint's slip over its length. With eight they are within 3 % from four wall thicknesses on. Rigid corners do not have this: within 1 %.
- **Waves that never decay.** With `corners="straining"` the energy of the section's warping rate is not positive in a few directions, a wave a wall thickness or two long at the
  corners. Such waves, 10 to 28 mm long on 12 mm walls, are not physical, and `SectionSpectrum` leaves them out.
- **Tapered beams (3.15).** Compared by the part of the 6 x 6 that is odd in the taper, plies turning with
  their walls, on 4 mm walls of a 0.4 m x 0.2 m box whose corners move by up to 10 mm per metre: within
  2 % of the largest such term of the 2D mesh for section points that move at will, 6 % for walls that turn
  against each other (rigid corners: 20 %) and 1 % on a two-cell box. What a taper changes in the flexibility of sandwich boxes of one and two cells that slide or grow, with 45° or [20/−70] faces on a 10 mm core, is within 0.6 %
  of its diagonal of the 2D mesh's at a slope of 10 mm per metre and 1.3 % at 25 mm (rigid corners: 0.8 and 3.5 %), on any element length. At four times the rates the two differ
  by 10 to 30 % in single terms, in aluminium up to 12 %: there the terms of second order in the taper, which both leave
  out, are as large.
- **Curved walls (3.14).** One curved wall for each corner of the 0.4 m x 0.2 m box gives the twist under pressure within
  1.5 %, and 3 % with [30/−10], where the error falls with the thickness over the radius. The points of a curve come from
  the caller: a cut of the kernel's quadratic mesh gives the chords of its elements only. How a curved wall changes along
  a tapered beam cannot be told from its section points, so `WallMesh.taper_rates` refuses it.
- **Walls that thicken (3.18).** A strip of one angle that grows from 4 to 12 mm over 0.2 m matches the 2D mesh within
  0.15 % in all six flexibilities, and angle-ply strips within 2 %, which is what their free edges do. On a 0.4 m x 0.2 m box
  whose caps grow from 4 to 12 mm over 0.15 m, $EA$ and $EI$ are within 2 % and $GA$ and $GJ$ within 4 %, as for a uniform 12 mm box.
  On a tapered beam `WallMesh.taper_rates` takes one relative rate of thickness for the whole of a wall.
- **General materials (3.19).** On a 0.4 m x 0.2 m T300 box with 4 mm walls against the 2D mesh, differences over the
  diagonal: the loss matrix 1.5 % straight and 4 % at 0.4 rad/m; fibres tilted by ±12° 1 % and 3.5 %; fibres that follow
  a beam twisted at 0.4 rad/m 3.5 %; a material without any symmetry 1 % and 4 %; what a second-order taper adds 0.3 %. The
  free strain of a cooled twisted box with tilted plies is off by 3 % of the untilted one's. Its change of twist is less
  certain: 2 % off at 0.1 rad/m, 15 % at 0.3 rad/m.
- **Shear-deformable walls that end at faces (3.16)** are for sections that do not change along the
  beam; a tapered one is refused by name. A wall's elements must be short enough to follow the turn
  of its normal beside a foot: one element along each wall of the thick-cap boxes gives $GA$ and $GJ$ within 1 % of
  four.
- **Walls in separate pieces** have nothing to hold them in place in the section plane, so a
  deformable section refuses them. A rigid one takes them.
- **Junctions.** Three or more walls with no two that carry on stay at their section point, and
  so does a joint that would leave a wall less than a fifth of its length, with a warning that names it. With
  `junctions="faces"` the shear and torsion entries of the GBT stiffness grow with the number of elements along the walls (bug log GB-014, open).
- **One quadratic element per wall locks.** A shear-deformable wall (3.12) that is one element of order 2 between
  two corners cannot bend with a curvature that changes sign except by shearing through its thickness, so a section
  of such walls is far too stiff when it changes shape: a 1.2 m by 0.6 m box with 8 mm walls has a slowest decay
  length of 0.93 m where 4.66 m is right, and the error grows as the walls thin. `WallMesh.from_thin_walled` warns
  and names the walls (bug log SM-031). Order 3 or more, the default's 4 included, or two or more elements per wall
  do not lock; the 6 × 6 of the locked mesh is within 3 %.
- **Straight walls.** Curved walls are represented by several straight ones. Shear-deformable walls
  (3.12) take a turn below 30° as part of a curve; draw a curve with enough walls to stay below it.
  A tube of 0.4 m x 0.2 m needs 24: with 16 its sharpest turns count as corners.
- **The rigid section's hoop options.** `"free"` lets every wall bend round on its own and
  `"restrained"` not at all. The section decides between them itself when it is deformable: in a
  closed cell of unsymmetric walls the walls cannot curl under a torque, and `"free"` is a third too
  soft in torsion on a [30/−30] box. GBT ([R5]) uses `"restrained"` because its modes carry the hoop
  bending and the distortion.
- **Free warping.** This is the Saint-Venant level. Restrained warping is [R4] and
  section distortion [R5].

## 7. Verification

`tests/test_thin_walled_section_analysis.py` and `tests/test_thin_walled_laminate.py`:
EA, EI and GJ of a polygonal tube and a two-thickness box against exact line integrals
and Bredt (1e-10); the tube's shear stiffness $G\pi R t$; an I-beam's GJ and EΓ; a
channel's shear centre; a CUS tube's extension–twist coupling $2A_e A_{16}^*$; invariance
under translation and rotation of the geometry; no couplings for a mirror-symmetric
section and layup; the wall resultants integrating back to the section forces; one
cubic element per wall being exact; and the condensed law equal to the inverse of the
kept compliance and never stiffer. `tests/test_benchmark_two_cell_web_shear.py`: the webs of a
two-cell box against textbook shear flow, solved separately (1.2e-4 at 4 mm walls), and what A1
leaves out. `tests/test_deformable_section.py`: one element per wall being exact, stresses that leave
the wall faces free, composite boxes, a strip and an unsymmetric box against solid sections, and
the layup derivatives.
`tests/test_wall_corner.py`: (R2.23) for one ply against $a(\varepsilon_{ss} - \varepsilon_{nn})$, both boxes of
example 64 against 2D meshes under pressure and cooled, the aluminium box that shrinks as one body, the free
end of a cooled box, and stiffness, decaying modes and mode bases with straining corners.
`tests/test_wall_mesh_tapered.py`: boxes of one and two cells that taper, against tapered 2D meshes.

`tests/test_wall_mesh.py` and `tests/test_benchmark_opensg.py` (shear-deformable walls, 3.12): a
strip in torsion against the exact rectangle, closed boxes against Kirchhoff walls (stiffness,
centres, mass, restrained warping), a sandwich box against the solid section, OpenSG's nine
shell-wall sections ([V10](../v/V10_opensg.md)), ply stresses against laminate theory, stress
resultants against the section forces, a turned section, a wall cut in two, the loss of
torsional stiffness at an open section's corners, and the refusals.
`tests/test_wall_mesh_faces.py`: walls that end at faces (3.16) against the 2D solid section with thin,
thick, sandwich and leaning joints, mass, a twisted beam, weight, free growth, and a box drawn
by its outer faces against the same box drawn by its mid-lines, to round-off.
`tests/test_wall_mesh_curves.py`: curved elements (3.14) against the exact ring, 2D meshes of laminated tubes and of a box
with rounded corners under pressure, a cooled oval with a web, a gradient read through a curved wall, a strength
check and the decay rates of a laminated tube (within 0.6 %).
`tests/test_wall_mesh_ramps.py`: walls that thicken (3.18), strips and a box, against 2D meshes, cooled too, with the box's slowest
modes, and a ramp drawn either way or cut in two.
`tests/test_wall_mesh_dynamics.py`: spin and prestress, against ring theory, the beam and 2D meshes.
`tests/test_wall_mesh_materials.py`: loss factors, steered and tilted fibres, a material without symmetry and a second-order
taper (3.19) against 2D meshes.
`tests/test_wall_joint.py`: joints of three walls (3.17) against a fine 2D mesh of a box with a web:
pressure in one cell, shear stiffness, cooling at a pretwist, and a web drawn either way.
`tests/test_wall_mesh_curved.py`: what curvature and twist do to the 6 x 6 of two boxes and a
channel against the 2D mesh of the same walls (within 7 % of the change), mass, restrained
warping and stress resultants on a curved and twisted box, the free strains of straight
sections against Kirchhoff walls (1e-4), a twisted box that shrinks as one body (exact: no
twist, no stress), and a curved box's free strains against the 2D mesh (3 %). Pretwisted
elliptical tubes drawn with 32, 64 and 128 walls converge at second order, to within 1 % of the 2D
mesh in every flexibility; a heated tube with a web, straight and twisted, keeps its shape exactly.
`tests/test_wall_mesh_modes.py`: decay rates, waves and cut-on frequencies of two boxes, a
channel and a tube against 2D meshes, straight and curved; the mode bases' uniform states,
thermal load vector and projected roots; the contract's `mode_basis`; and the sandwich corner.
`tests/test_wall_mesh_loads.py`: tubes under pressure against $pR_i/t$ (0.22 % with 64 walls), the
outline's resultants, weight, spin and pressure on boxes against 2D meshes, straight and curved,
the off-axis corner limit, the axial force in a wall of a cooled box from its free or clamped end
(within 4 % of the far value from one wall depth on), and a strength check that adds pressure to an
axial force.

`tests/test_thin_walled_pressure.py`: equations, a ring and a closed frame against their closed forms (1e-9), the balance of an uneven
pressure's resultant and its independence of the origin; numerics, the hoop stresses of a two-cell box and a hollow
blade-like section against the 2D section (5 %); and the ply stresses, the frame B section and the strength check that take it.

The measured errors are tabulated in [V1](../v/V1_closed_forms.md) and [V4](../v/V4_shell_models.md), and the comparison with PreComp on the same tubes in [V8](../v/V8_precomp_same_section.md).

## 8. References

{cite:t}`giavotto1983`; {cite:t}`blasques2012`; {cite:t}`jones1999`; {cite:t}`wang2015`;
{cite:t}`reissner1945`; {cite:t}`mindlin1951`.
