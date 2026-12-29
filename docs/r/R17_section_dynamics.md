# R17 · Section dynamics: prestress, spin softening, waves and frequency limits

## 1. Problem

A wind turbine blade spins. In the frame that turns with the rotor, every material point
carries the centrifugal force and, when it moves, the Coriolis force. Linearised about the
steady spinning state, these give three terms beside the stiffness and the mass: the
geometric stiffness of the steady (centrifugal) stresses, the spin softening, and the
Coriolis (gyroscopic) matrix. Each is an integral over one section of the fields a beam
code carries, so ASM computes it; the axial force along the span, the rotor speed and axis,
and the modal or transient solve are 1d-fem's ([D10](../d/D10_package_boundary.md)).

A beam code with rigid sections lumps the section's mass at a few points and adds a
rotation-load stiffness for the second-order turning of those points. On a basis of section
fields (R5 section 3.6, R13) the same terms come exactly from the continuum, for the
warping and distortion fields too. This document derives them (parity plan B1, gap G15).

A beam code also needs to know where its section model stops. At a frequency the section's
own deformations travel along the beam as waves once the frequency passes their cut-on;
a basis without them is then wrong however fine the mesh along the span. Sections 3.6 and
3.7 give the section's spectrum at a frequency and the frequency limit of a basis (part 2);
section 3.8 the spectrum of a spinning, prestressed section, whose cut-ons split into
forward and backward whirl (part 3).

## 2. Definitions and assumptions

1. **Rotating frame.** The rotor spins at the constant rate $\boldsymbol\Omega = \Omega\mathbf a$
   ($\mathbf a$ a unit vector) about an axis through a point $\mathbf x_0$. In the turning
   frame a point at $\mathbf x$ with displacement $\mathbf u$ carries the inertia force per
   volume $-\rho(\boldsymbol\Omega\times(\boldsymbol\Omega\times(\mathbf x - \mathbf x_0 + \mathbf u))
   + 2\boldsymbol\Omega\times\dot{\mathbf u} + \ddot{\mathbf u})$. With
   $\mathbf W = [\boldsymbol\Omega\times]$, $\boldsymbol\Omega\times(\boldsymbol\Omega\times\mathbf v) = \mathbf W^2\mathbf v$
   and $\mathbf W^2 = \Omega^2(\mathbf a\mathbf a^\mathsf T - \mathbf I)$.
2. **Steady state.** Under the centrifugal load of the undeformed body the beam has the
   steady stresses $\boldsymbol\sigma_0$. At a station they are the stresses of the section
   forces $\mathbf F$ there (the Saint-Venant states, R3) plus the stresses the load itself
   puts on the section at zero section force (R15). Both are linear: in $\mathbf F$ and in
   $\Omega^2$.
3. **Section fields.** The displacement is $\mathbf U(x) = \boldsymbol\Phi\mathbf q(x)$ on the
   2D mesh (R5 section 3.6), $\mathbf q$ the amplitudes, and the beam energy per unit length
   is $\tfrac12[\mathbf q';\mathbf q]^\mathsf T\mathbf K_b[\mathbf q';\mathbf q]$.
4. **Assumption A1.** Small perturbations about the steady state; the steady deformation
   itself is small, so the operators are the undeformed section's.
5. **Assumption A2.** Constant rotor speed; no aerodynamic or gravitational terms.

## 3. Derivation

### 3.1 The linearised equations

Perturbing the steady state by $\mathbf u$, the virtual work of the inertia forces and the
second-order (Green) strain $\tfrac12 u_{c,i}u_{c,j}$ under $\boldsymbol\sigma_0$ give

\begin{equation*}
\mathbf M\ddot{\mathbf u} + \mathbf G\dot{\mathbf u} + \left(\mathbf K + \mathbf K_\sigma(\boldsymbol\sigma_0) + \mathbf K_\mathrm{soft}\right)\mathbf u = \mathbf 0,
\qquad
\mathbf K_\mathrm{soft} = \int\rho\,\mathbf N^\mathsf T\mathbf W^2\mathbf N\,dV,
\qquad
\mathbf G = \int 2\rho\,\mathbf N^\mathsf T\mathbf W\mathbf N\,dV .
\tag{R17.1}
\end{equation*}

$\mathbf K_\mathrm{soft}$ is negative semi-definite (the spin softening) and $\mathbf G$ is
skew. On the continuum these are all the terms: a beam with rigid sections needs a
rotation-load stiffness as well, the work of its point masses' centrifugal forces through
the second-order rotation of the section, and that work is part of
$\mathbf K_\sigma(\boldsymbol\sigma_0) + \mathbf K_\mathrm{soft}$ here.

### 3.2 The geometric stiffness of the section fields

The displacement gradient of a field is $u_{c,x} = \mathbf N_{x,c}\mathbf g' + \mathbf R_c\mathbf g$
along the beam and $u_{c,y} = N_{,y}g_c$, $u_{c,z} = N_{,z}g_c$ in the plane. $\mathbf N_{x,c}$
is the row of $\mathbf N_x$ that carries $u_c'$, and $\mathbf R_c$ the same row of the curved
beam's turning ($\mathbf k\times\mathbf u + k_1(z u_{,y} - y u_{,z})$, R12) and the tapered
section's drift (R9 section 3.5), both over $\sqrt g$. Stacking
$\mathbf L_c = [\mathbf L_c^{(q')}, \mathbf L_c^{(q)}]$ (3 × 2n) with rows $i = x, y, z$ on the
fields $\boldsymbol\Phi$, the second-order energy per unit length of the reference axis is

\begin{equation*}
\tfrac12[\mathbf q';\mathbf q]^\mathsf T\mathbf K_\sigma[\mathbf q';\mathbf q],
\qquad
\mathbf K_\sigma = \int\sum_{c}\mathbf L_c^\mathsf T\,\boldsymbol\sigma_0\,\mathbf L_c\,\sqrt g\,dA,
\tag{R17.2}
\end{equation*}

$\boldsymbol\sigma_0$ the 3 × 3 stress tensor. $\mathbf K_\sigma$ is symmetric and linear in
$\boldsymbol\sigma_0$, so ASM stores it per stress state:

- per unit section force, $\mathbf K_\sigma = \sum_i F_i\,\mathbf K_{\sigma,i}$ with
  $\mathbf K_{\sigma,i}$ of the Saint-Venant stresses of $\mathbf F = \mathbf e_i$;
- per named load, from the load's stresses at zero section force (R15), per unit amplitude.
  A centrifugal load built at $\Omega = 1$ gives the term per $\Omega^2$.

A translation held in $\mathbf q$ has the gradient of $\mathbf u' = \mathbf k\times\mathbf u$ and no other, so
its rows and columns of $\mathbf K_\sigma$ follow from those of $\mathbf u'$ and are zero on a straight
section (R5 section 3.7).

On the rigid in-plane motion and the axial stress, (R17.2) is R11's second-order terms:
$\int\sigma_{xx}$ on $v'^2$ and $w'^2$, the Wagner term $\int\sigma_{xx}r^2$ on
$\theta_x'^2$, $\int\sigma_{xx}y$ and $\int\sigma_{xx}z$ on the couplings, and the shear
resultants on $\theta_x$. The other entries are those of the warping and distortion fields.

### 3.3 Spin softening and Coriolis from the mass blocks

Both terms of (R17.1) are sums over the displacement directions $k, l$ of

\begin{equation*}
\mathbf J_{kl} = \int\rho\,\boldsymbol\Phi_k^\mathsf T\boldsymbol\Phi_l\,\sqrt g\,dA,
\qquad
\mathbf K_\mathrm{soft} = \Omega^2\Big(\sum_{kl}a_k a_l\mathbf J_{kl} - \sum_k\mathbf J_{kk}\Big),
\qquad
\mathbf G = 2\Omega\sum_{kl}A_{kl}\mathbf J_{kl},
\tag{R17.3}
\end{equation*}

$\boldsymbol\Phi_k$ the $k$ component of the fields and $\mathbf A = [\mathbf a\times]$.
$\sum_k\mathbf J_{kk}$ is the mass. The blocks hold no rotor data, so one basis serves every
element of a blade, whatever the direction of the rotor axis in its frame. The axis is a
rotation vector: from the engine frame to frame B it maps as the rotation amplitudes do,
while the blocks' indices map as the translations.

### 3.4 Two exact identities

1. **A shaft spinning about its own axis.** With $\mathbf a = \mathbf e_x$ and the load
   uniform along the beam, a rigid rotation $\boldsymbol\psi$ about the spin axis is a
   symmetry of the spinning body. By equilibrium of $\boldsymbol\sigma_0$ with the in-plane
   centrifugal load, $\mathbf K_\sigma\boldsymbol\psi = \mathbf W^2$ times the mass applied to
   $\boldsymbol\psi$, so $(\mathbf K_\sigma + \mathbf K_\mathrm{soft})\boldsymbol\psi = \mathbf 0$
   on the $\mathbf q$ rows, for any material.
2. **The propeller moment.** With $\mathbf a = \mathbf e_z$ (span $x$, rotor axis $z$), the
   twist $\theta_x$ has $\mathbf K_\sigma = \int(\sigma_{yy} + \sigma_{zz})\,dA$ and
   $\mathbf K_\mathrm{soft} = -\Omega^2\int\rho z^2\,dA$. Where the stresses do not vary along
   the beam, equilibrium gives $\int\sigma_{yy}\,dA = \Omega^2\int\rho y^2\,dA$ and
   $\int\sigma_{zz} = 0$, so the twist stiffness is
   $\Omega^2(\int\rho y^2 - \int\rho z^2)\,dA$: the propeller moment that turns a blade
   section into the plane of rotation.

### 3.5 Rigid sections

For the six rigid motions alone (any section, from its mass properties),
$\mathbf J_{kl}$ (3 × 3 × 6 × 6) follows from $m$, the mass centre and the second moments of
mass: `SectionAnalysis.mass_blocks()`. A beam code with rigid sections forms its spin
softening and Coriolis matrices from it with (R17.3).

### 3.6 The section at a frequency

For a harmonic motion $\mathbf g(y, z, x)e^{i\omega t}$ the stationary energy of R13
gains the kinetic term $-\tfrac12\omega^2\int\rho\,\mathbf g\cdot\mathbf g\,dA$, and the
exponential solutions $\mathbf g = \boldsymbol\phi e^{\lambda x}$ solve

\begin{equation*}
\mathbf Q_\omega(\lambda)\boldsymbol\phi = \left(\mathbf E - \omega^2\mathbf M_\rho + \lambda\mathbf G - \lambda^2\mathbf M\right)\boldsymbol\phi = \mathbf 0,
\qquad
\mathbf M_\rho = \int\rho\,\mathbf N^\mathsf T\mathbf N\,dA,
\tag{R17.4}
\end{equation*}

R13's pencil with $\mathbf E$ shifted by the section's inertia. $\mathbf M_\rho$ is symmetric,
so $\mathbf Q_\omega(\lambda)^\mathsf T = \mathbf Q_\omega(-\lambda)$ still pairs $\pm\lambda$.
For $\omega > 0$, $\lambda = 0$ is no longer an eigenvalue (except at a cut-on, section
3.7): the twelve central solutions of R13 split into the beam's waves. Below the first
cut-on, extension and torsion travel ($\lambda = \pm ik$, $k \approx \omega\sqrt{m/EA}$ and
$\omega\sqrt{\rho I_p/GJ}$) and each bending plane has a travelling and an evanescent pair
($\lambda = \pm ik, \pm k$, $k^4 \approx \omega^2 m/EI$ at low frequency, Timoshenko's
dispersion above). The decaying modes slow down as $\omega$ grows. With nothing at zero,
the spectrum needs no projection; the central cluster near zero is near-defective, so each
eigenpair the Arnoldi run returns is refined by Newton's method on (R17.4).

On a tapered section the station's spectrum at $\omega$ carries $\lambda'$ (R13 section 6c)
with the rate of $\mathbf E - \omega^2\mathbf M_\rho$ at fixed material point; the mass has no
fibre tilt or drift, so R13's first-order terms (section 6d) are otherwise unchanged.

### 3.7 Cut-on frequencies and the frequency limit of a basis

A cut-on is an $\omega$ at which $\lambda = 0$ solves (R17.4): a motion uniform along the
beam that resonates,

\begin{equation*}
\mathbf E\boldsymbol\phi = \omega_c^2\mathbf M_\rho\boldsymbol\phi .
\tag{R17.5}
\end{equation*}

Its zeros are $\mathbf E$'s null space (the plane rigid motions of a straight section, which
are no cut-ons). Past each $\omega_c$ one more wave travels. For an isotropic section the
axial motion decouples at $\lambda = 0$, so the antiplane cut-ons solve the membrane problem
$G\nabla^2 u_x + \rho\omega^2 u_x = 0$ with free edges: on a rectangle
$\omega_c = c_s\pi\sqrt{(m/a)^2 + (n/b)^2}$, on an annulus the roots of
$J_n'(ka)Y_n'(kb) - J_n'(kb)Y_n'(ka)$, the Pochhammer-Chree cut-offs of this family.

A basis $\mathbf U = \boldsymbol\Phi\mathbf q$ has cut-ons of its own, from the $\mathbf q\mathbf q$
block $\mathbf C$ of its stiffness: $\mathbf C\mathbf q = \tilde\omega_c^2\mathbf M\mathbf q$. This
is (R17.5) restricted to the fields, so by the minimax principle
$\tilde\omega_{c,j} \ge \omega_{c,j}$ in order. The **frequency limit** of the basis is the
first $\omega_{c,j}$ it misses: the first $j$ with $\tilde\omega_{c,j} > (1 + \epsilon)\,\omega_{c,j}$,
$\epsilon$ = `CUT_ON_TOL` = 2 %, or beyond the basis' own count. Below it every section
deformation that travels is one the basis carries; above it one travels that the basis
cannot represent, whatever the span mesh. A beam basis on a thin tube is limited by the
first ovalisation cut-on; GBT or spectral fields of the right shapes raise the limit.

The decay of the kept modes at $\omega$, which sets how fine the span mesh must be near
an end, is $\lambda(\omega)$ from section 3.6: the beam code reads it from
`SectionSpectrum(omega=)` at the frequencies it runs.

### 3.8 The spinning, prestressed section

In the turning frame, at the frequency $\omega$, the stationary energy of section 3.6
gains the three terms of section 3.1 on the full nodal field: the prestress
$\tfrac12\int\boldsymbol\sigma_0 : (\nabla\mathbf g)^\mathsf T\nabla\mathbf g\,dA$, the spin
softening $\tfrac12\mathbf g^\mathsf T\mathbf K_\mathrm{soft}\mathbf g$ and the Coriolis
term $i\omega\,\mathbf g^\mathsf T\mathbf G_c\mathbf g$, with
$\mathbf K_\mathrm{soft} = \Omega^2\mathbf M_s\otimes(\mathbf a\mathbf a^\mathsf T - \mathbf I)$
and $\mathbf G_c = 2\Omega\,\mathbf M_s\otimes[\mathbf a\times]$ ($\mathbf M_s$ the nodal
mass of one component, (R17.3) before the fields). The prestress energy is quadratic in
$[\mathbf g';\mathbf g]$; split as $\tfrac12\mathbf g'^\mathsf T\mathbf X_{xx}\mathbf g'
+ \mathbf g'^\mathsf T\mathbf X_{xs}\mathbf g + \tfrac12\mathbf g^\mathsf T\mathbf X_{ss}\mathbf g$
it shifts R13's three matrices, and $\mathbf g = \boldsymbol\phi e^{\lambda x}$ gives

\begin{equation*}
\Big(\mathbf E + \mathbf X_{ss} + \mathbf K_\mathrm{soft} + i\omega\mathbf G_c - \omega^2\mathbf M_\rho
+ \lambda(\mathbf G + \mathbf X_{xs}^\mathsf T - \mathbf X_{xs}) - \lambda^2(\mathbf M + \mathbf X_{xx})\Big)\boldsymbol\phi = \mathbf 0 .
\tag{R17.6}
\end{equation*}

$\mathbf G_c$ is skew and $i\mathbf G_c$ Hermitian, so the pencil is complex. Its
transpose reverses the spin: $\mathbf Q_\Omega(\lambda)^\mathsf T = \mathbf Q_{-\Omega}(-\lambda)$.
The $\pm\lambda$ pairing of the static spectrum is lost; the left eigenvectors are those
of the transposed pencil, found by inverse iteration, and the first-order terms of a
tapered station (R13 section 6c) use them. With prestress or spin some rigid motions are
no longer free, so the eigenvalues left at zero are the motions they leave free (a shaft's
rotation about its own spin axis, section 3.4).

The cut-ons are the $\omega$ at which $\lambda = 0$ solves (R17.6),

\begin{equation*}
\left(\mathbf K + i\omega\mathbf G_c - \omega^2\mathbf M_\rho\right)\boldsymbol\phi = \mathbf 0,
\qquad \mathbf K = \mathbf E + \mathbf X_{ss} + \mathbf K_\mathrm{soft},
\tag{R17.7}
\end{equation*}

a gyroscopic eigenproblem with real $\omega$ for a stable spin. Each pair of equal
cut-ons of the still section (ovalisation $\cos n\theta$, $\sin n\theta$) splits into a
backward and a forward whirl. For a thin ring of radius $R$ spinning about its own axis
with its hoop tension $\rho A\Omega^2R^2$, a Ritz solution on the inextensional mode gives,
with $b_n = 2n\Omega/(n^2+1)$ and $\omega_{0n}$ the still ring's cut-on,

\begin{equation*}
\omega_{n\mp} = \sqrt{b_n^2 + \omega_{0n}^2 + \Omega^2\frac{(n^2-1)^2 - (n^2+1)}{n^2+1}} \mp b_n ,
\end{equation*}

whose half gap $b_n$ is Bryan's split {cite:p}`bryan1890`. A rigid translation normal to the
axis whirls at $\omega = \Omega$ (a Jordan pair). On a beam that carries an axial force
$N$ alone, the bending wave solves $EI k^4 + N k^2 = m\omega^2$.

### 3.9 A general prestress and Brazier flattening on a basis

**The geometric tensor.** In a beam built on a basis the prebuckling state is itself a
state of the basis, $\mathbf E_0 = [\mathbf q_0';\mathbf q_0]$, and it holds warping,
distortion and decaying fields wherever the beam is restrained or loaded along its span.
Its stresses are linear in the amplitudes, $\boldsymbol\sigma_0 = \sum_i E_{0,i}\,\boldsymbol\sigma_i$
with $\boldsymbol\sigma_i = \mathbf C(\mathbf N_x\boldsymbol\Phi\mathbf e_i^{(q')} + \mathbf B\boldsymbol\Phi\mathbf e_i^{(q)})$
the stresses of the unit state $i$ of $[\mathbf q';\mathbf q]$. With (R17.2),

\begin{equation*}
\mathbf K_\sigma(\mathbf E_0) = \sum_{i=1}^{2n} E_{0,i}\,\mathbf T_i,
\qquad
\mathbf T_i = \int\sum_c\mathbf L_c^\mathsf T\,\boldsymbol\sigma_i\,\mathbf L_c\,\sqrt g\,dA,
\tag{R17.8}
\end{equation*}

a third-order tensor $\mathbf T$ (2n × 2n × 2n), each slice symmetric. When the basis spans
the Saint-Venant states (the beam and spectral kinds on a prismatic, curved or twisted
section), the amplitudes $\mathbf E_F$ of the state of unit force $\mathbf F$ give
$\sum_i E_{F,i}\mathbf T_i = \mathbf K_{\sigma,F}$ of section 3.2, so the tensor holds
`geometric`. On a tapered section the basis keeps the station's fields, which miss the
taper's first-order share of those states (it lives in `stiffness_rate`), and `geometric`
stays the better route for the section forces. (A basis rebuilt at every station, R5 section
3.16, counts its fields' own rate in every state and in the displacement gradient.) Its size is $8(2n)^3$ bytes: 4 MB at
$n = 40$, 64 MB at $n = 100$; `solid_mode_basis` warns above `TENSOR_WARN_BYTES` (100 MB).

**Brazier flattening.** Under a finite bending curvature $\boldsymbol\kappa$ a field that
moves the section in its plane by $(d_y, d_z)$ changes the lever arm of the bending strain
by $\mathbf g = (d_z, -d_y)$ (engine curvatures $(\kappa_y, \kappa_z)$): the large rotation
of the section turns the in-plane motion into axial strain, which $\mathbf K_\sigma$, built
on the beam's small rotations, does not hold. With the non-rigid amplitudes $\mathbf a$
(fields 7 to $n$) and the state $\mathbf E = [\mathbf q';\mathbf q]$ whose axial stress
works through that lever arm, the energy per unit length gains

\begin{equation*}
a_k\,\kappa_c\,T^B_{kce}\,E_e + \tfrac12 Q_{klcd}\,a_k a_l\,\kappa_c\kappa_d,
\qquad
T^B_{kce} = \int g_{k,c}\,\sigma_{xx,e}\sqrt g\,dA,
\quad
Q_{klcd} = \int E_x\,g_{k,c}\,g_{l,d}\sqrt g\,dA,
\tag{R17.9}
\end{equation*}

$E_x$ the axial modulus with the in-plane stresses free. These are R11's Brazier terms
(section 3.4) on any basis in place of the GBT modes. In frame B the curvature index is
$(\kappa_X, \kappa_Y)$, mapped as the bending rotations are. For a long tube bent to a
uniform $\kappa$ with every non-rigid field free, (R17.9) with the basis' stiffness is
quadratic in $\mathbf a$; its minimum gives Brazier's ovalisation
$\zeta = (1-\nu^2)\kappa^2R^4/t^2$ and stiffness drop $1.5\zeta$ at small $\zeta$
{cite:p}`brazier1927`.

## 4. Algorithm

1. At each quadrature point, the gradient operators $\mathbf L_c$ of section 3.2 from the
   analysis' own $\mathbf N_x$ and $\mathbf B$ (the turning and drift are $\mathbf B$ less its
   plain in-plane part), applied to the element's rows of $\boldsymbol\Phi$.
2. For each stress state, $\mathbf K_\sigma = \sum_p w_p\sum_c\mathbf L_c^\mathsf T\boldsymbol\sigma_{0,p}\mathbf L_c$,
   one dense product per state (`prestress_stiffness`).
3. The Saint-Venant stresses of the six unit forces give `ModeBasis.geometric`
   (6 × 2n × 2n); each named `SectionLoad` is solved (R15) and its stresses give
   `load_geometric[name]`.
4. The nodal mass $\mathbf M_s$ (per node, one component) gives
   $\mathbf J_{kl} = \boldsymbol\Phi_k^\mathsf T\mathbf M_s\boldsymbol\Phi_l$ (`mass_blocks`); on
   a tapered section its rate from the mass rate along the beam (`mass_blocks_rate`).
5. At a frequency, R13's shift-and-invert Arnoldi on (R17.4) without the central
   projection, then two to four Newton steps per eigenpair that does not grow into
   $x > 0$; waves are the pairs with $|\mathrm{Re}\,\lambda| \le 10^{-7}|\lambda|$.
6. Cut-ons: (R17.5) by shift-and-invert Lanczos just below zero (dense for small meshes);
   zeros are those at round-off ($10^{-12}$) of the mesh's largest $\omega^2$. The basis'
   own from a dense symmetric eigenproblem, and the limit by comparing the two in order.
7. Spinning or prestressed: $\mathbf X_{xx}, \mathbf X_{xs}, \mathbf X_{ss}$ from the points'
   stresses with the gradient operators of step 1 on the identity (`prestress_operators`),
   $\mathbf K_\mathrm{soft}$ and $\mathbf G_c$ from the nodal mass (`spin_operators`); then
   step 5 on the complex pencil (R17.6), and left vectors by inverse iteration on its
   transpose. Cut-ons (R17.7) by shift-and-invert Arnoldi on the linearisation
   $\begin{bmatrix}\mathbf 0 & \mathbf I\\ \mathbf K & i\mathbf G_c\end{bmatrix}\mathbf z = \omega\begin{bmatrix}\mathbf I & \\ & \mathbf M_\rho\end{bmatrix}\mathbf z$,
   keeping real $\omega > 0$ ($|\mathrm{Im}\,\omega| \le 10^{-3}|\omega|$, which keeps the
   rigid whirl's Jordan pair). On a tapered station the spin terms carry the mass rate;
   the prestress is the station's (frozen).
8. General prestress: the stresses of the $2n$ unit states at every point
   (`mode_stresses`, (m, 6, 2n)), then step 2 with each as a state (`geometric_tensor`).
   Brazier: the lever arms $\mathbf g_k$ from the non-rigid fields' in-plane components at
   each point, then (R17.9) by quadrature (`brazier_terms`).

## 5. Implementation

| Result | Implemented in |
|---|---|
| (R17.2) | `solid.section_dynamics.prestress_stiffness`; `ModeBasis.geometric`, `load_geometric`, `prestress_stiffness` |
| (R17.3) | `solid.section_dynamics.mass_blocks`, `spin_softening`, `gyroscopic`; `ModeBasis.mass_blocks`, `mass_blocks_rate`, `spin_softening`, `gyroscopic` |
| Section 3.5 | `SectionAnalysis.mass_blocks` |
| Inputs | `solid_mode_basis(geometric=, prestress_loads=)`, `SectionAnalysis.from_solid(mode_basis_geometric=, prestress_loads=)` |
| (R17.4) | `SectionSpectrum(omega=)`, `SpectralMode.propagating` |
| (R17.5) | `SectionSpectrum.cut_on_frequencies`; `ModeBasis.cut_on`, `frequency_limit`, `basis_cut_on`, `CUT_ON_TOL` |
| (R17.6), (R17.7) | `SectionSpectrum(spin=, prestress=)`, `cut_on_frequencies`; `solid.section_dynamics.prestress_operators`, `spin_operators` |
| (R17.8), (R17.9) | `solid.section_dynamics.mode_stresses`, `geometric_tensor`, `brazier_terms`; `ModeBasis.geometric_tensor`, `brazier`, `prestress_stiffness(state=)`, `brazier_energy`; `solid_mode_basis(geometric_tensor=, brazier=)`, `SectionAnalysis.from_solid(mode_basis_geometric_tensor=, mode_basis_brazier=)` |
| [R2](R2_coupled_thin_walled.md) section 3.21, thin walls | `solid.section_dynamics.load_operator`; `WallMesh.with_thickening`, `normal_rows`, `hung` |
| Contract | `mode_basis.geometric`, `load_geometric`, `mass_blocks`, `mass_blocks_rate` (contract 3.16, B); `mode_basis.cut_on`, `frequency_limit` (3.18); `mode_basis.geometric_tensor`, `brazier` (3.19) |

## 6. Limits

1. **The solid engine's solver.** Its shear-deformable thin walls (`WallMesh`) are included, with the terms of
   [R2](R2_coupled_thin_walled.md) section 3.21. The thin-walled engine itself is not.
2. **Tapered sections: station values.** `geometric` and `load_geometric` are the tapered
   station's own; their rates along the beam are not computed. The mass blocks carry their
   rate. Within a tapered element the prestress varies mostly through the section forces,
   which the beam code supplies at each point.
3. **The exact identities of section 3.4 hold on a straight section.** On a curved or
   twisted one the same operator is used, checked by its continuity at the straight limit
   and by the residuals of a curved section's spinning spectrum.
4. **No steady deformation (A1).** Centrifugal untwisting and the change of the operators
   under the steady load are left out.
5. **Frequency limits are those of the section.** `frequency_limit` says when the section
   model breaks down; how many elements along the span a run needs at a frequency is the
   beam code's check (from $\lambda(\omega)$). On a tapered section both are the station's.
6. **The spinning spectrum is the section's.** `SectionSpectrum(spin=, prestress=)` takes
   the steady stresses as given (a `LoadResponse`'s stresses, or any per-point array); the
   axial force along a blade and its stresses at each station are the beam code's. The
   spin and prestress are not part of the section contract: 1d-fem builds its own from
   `mass_blocks` and `geometric`. On a tapered section the prestress is frozen at the
   station. The shell check against a spinning, prestressed box waits for shell-fem's
   prestressed and rotating modal solve (its roadmap, reference case R8).
7. **Not yet here:** layup derivatives of the geometric tensor and the Brazier terms
   (B3 covers `geometric` and `load_geometric`).
8. **The geometric tensor and Brazier terms of a tapered section are the station's.** Their
   rates along the beam are not computed, and on a tapered section the tensor misses the
   taper's first-order share of the Saint-Venant states (section 3.9).
9. **Brazier at small flattening.** (R17.9) keeps the lever arm to first order in the
   in-plane motion and the section's own stiffness; Brazier's limit moment, at
   $\zeta = 2/9$, is outside it, as for the GBT terms (R11 section 3.4).

## 7. Verification

`tests/test_section_dynamics.py`, `tests/test_section_dynamics_spectrum.py`,
`tests/test_section_dynamics_rotating.py`, `tests/test_mode_basis_second_order.py`, worked
examples 53 to 55 and part 6 of example 43:

| Result | Check | Test |
|---|---|---|
| (R17.2) | the beam basis per unit force holds R11's `geometric_terms` to $10^{-9}$, isotropic and coupled boxes | `test_beam_basis_geometric_holds_the_rigid_second_order_terms` |
| (R17.2) | `geometric` is `prestress_stiffness` of the unit-force states, symmetric, linear in $\mathbf F$, on all three bases | `test_geometric_is_the_prestress_stiffness_of_the_unit_force_states` |
| Section 3.4, item 1 | a shaft's rotation about its spin axis is free of energy to $10^{-8}$, isotropic and coupled; a translation is softened by $m\Omega^2$ | `test_a_shaft_spinning_about_its_axis_leaves_its_rotation_free` |
| Section 3.4, item 2 | the propeller moment to $10^{-7}$ | `test_propeller_moment_of_a_section_spinning_about_a_normal_axis` |
| (R17.3), section 3.5 | the blocks sum to the mass, hold `SectionAnalysis.mass_blocks()` on the rigid fields; $\mathbf K_\mathrm{soft} \le 0$, $\mathbf G$ skew | `test_mass_blocks_sum_to_the_mass_and_hold_the_rigid_section` |
| Contract | frame B keeps every energy (the spin axis mapped as a rotation) | `test_section_contract_carries_the_dynamics_in_b` |
| Section 6 | curved, twisted and tapered sections continuous at the straight limit; every output on every geometry | `test_curved_twisted_and_tapered_sections_are_continuous_at_the_straight_limit`, `test_coverage_grid.py` |
| (R17.5) | a rectangle's antiplane cut-ons to $10^{-4}$; a thin ring's ovalisation, breathing and antiplane cut-ons to 0.5 % (ring theory) | `test_rectangle_antiplane_cut_on_frequencies_are_exact`, `test_thin_ring_cut_on_frequencies_match_ring_theory` |
| (R17.4) | low-frequency waves are the beam's (extension, torsion, bending travelling and evanescent) to $3\times10^{-3}$; one more wave past the first cut-on; $\pm\lambda$ pairs and biorthogonality; small $\omega$ keeps the static decaying modes | `test_low_frequency_waves_are_the_beams`, `test_a_wave_cuts_on_past_the_first_cut_on_frequency`, `test_eigenvalues_pair_at_a_frequency`, `test_small_frequency_keeps_the_static_decaying_modes` |
| Section 3.6, tapered | $\lambda'$ at $\omega$ matches the moved stations, straight and curved-twisted | `test_tapered_rate_at_a_frequency_matches_the_moved_stations` |
| Section 3.7 | each basis' cut-ons bound the section's in order; the limit is the first missed; a richer basis reaches higher; the contract and curved/tapered sections carry them | `test_basis_cut_ons_bound_the_sections`, `test_a_richer_basis_reaches_higher`, `test_limits_survive_the_contract`, `test_limits_on_curved_and_tapered_sections` |
| Example 54 | thick tube antiplane cut-ons against the Bessel roots to $1.5\times10^{-5}$; bending waves against Timoshenko's dispersion (0.03 % at 2 % of the cut-on, 1.3 % just below it); frequency limits of beam, GBT and spectral bases on a thin tube | `examples/54_section_waves` |
| Section 3.8 | a thin ring spinning about its own axis with its hoop stress: whirl cut-ons $n = 2, 3$ against the inextensional ring (0.2 %) and Bryan's split (0.5 %) at $\Omega$ = 20 and 100 rad/s; the rigid whirl at $\Omega$ | `test_spinning_ring_whirls_as_the_inextensional_ring`, `test_rigid_translation_whirls_at_the_spin_rate` |
| (R17.6) | tension-stiffened bending waves to $10^{-3}$; `prestress_operators` on the fields equals `prestress_stiffness`; the spectrum at $-\Omega$ is that at $\Omega$ with $\lambda \to -\lambda$; without spin or prestress nothing changes | `test_axial_tension_stiffens_the_bending_wave`, `test_prestress_operator_is_the_basis_geometric_stiffness`, `test_coriolis_breaks_the_pairing`, `test_without_spin_or_prestress_nothing_changes` |
| Section 3.8, curved and tapered | a tapered station's $\lambda'$ with spin matches the moved stations, straight and curved; a curved spinning spectrum's residuals at round-off | `test_tapered_rate_with_spin_matches_the_moved_stations`, `test_curved_and_twisted_spinning_spectrum` |
| Example 55 | Campbell diagram of the spinning thin ring up to 150 rad/s against the inextensional ring (worst 2e-4), Bryan's split (1.3e-3), rigid whirl, tension-stiffened waves | `examples/55_spinning_sections` |
| (R17.8) | the tensor on the Saint-Venant amplitudes holds `geometric` to $10^{-7}$ (beam and spectral bases, isotropic and coupled boxes, curved and twisted block); it is `prestress_stiffness` of the mode stresses on any basis (solid GBT, tapered) | `test_the_tensor_holds_the_geometric_stiffness_of_the_unit_forces`, `test_the_tensor_is_the_prestress_stiffness_of_the_mode_stresses`, `test_curved_twisted_and_tapered_tensors_hold_the_geometric_stiffness` |
| (R17.9) | a long 2D tube's ovalisation within 2 % of Brazier's $\zeta$ and stiffness drop within 3 % of $1.5\zeta$ at $\zeta \le 1$ %, solid-GBT and spectral bases | `test_brazier_flattening_of_a_long_tube`, example 43 |
| Contract 3.19 | the tensor and Brazier terms keep every energy in frame B and map back | `test_section_contract_carries_the_tensor_and_brazier_in_b` |
| [R2](R2_coupled_thin_walled.md) section 3.21 | shear-deformable walls: a rigid rotation is free on seven sections; spinning tube and laminated box, tension and torque against ring theory, the beam and the solid section | `test_wall_mesh_dynamics.py` |
| (R17.2) to (R17.5), section 3.8 | code to code: waves and cut-ons of laminated sections, at rest, under axial force, bending and torque, and spinning, against CalculiX to $10^{-6}$ ($2\times10^{-5}$ under spin), [V19](../v/V19_calculix_section_waves.md) | `test_benchmark_calculix_section_waves.py` |
| Example 53 | a 12 m strip built from the mode basis: flap Southwell coefficient 1.1936 against a rotating Euler-Bernoulli beam's 1.1933 {cite:p}`hodges1981`; lag the flap less 1 | `examples/53_rotating_section` |

## 8. References

{cite:t}`hodges1981` for the rotating cantilever and its Southwell coefficients;
{cite:t}`bryan1890` for the whirl of a spinning ring. Full
entries are in the [bibliography](R0_notation.md#bibliography).
