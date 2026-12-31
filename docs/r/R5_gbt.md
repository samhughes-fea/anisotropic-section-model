# R5 · Generalised beam theory: warping, shear lag and distortion

## 1. Problem

Saint-Venant, Benscoter and Vlasov torsion ([R1](R1_thin_wall.md) to
[R4](R4_restrained_torsion.md)) keep the cross-section rigid in its own plane and give
its warping one shape. A thin-walled section is not rigid: a torque introduced as
forces on the skins or webs rather than as the Saint-Venant shear flows distorts it (a
box becomes a rhombus, an aerofoil's cells shear against each other), and near a
clamp or a load the axial stress departs from plane sections (shear lag).
Generalised beam theory (GBT) {cite:p}`schardt1994,silvestre2002` adds cross-section
deformation modes as further beam degrees of freedom, each with its own amplitude
along the span. This document derives the modes of `SectionModes`, the beam energy of
`GeneralizedBeam`, and the hierarchy of torsion theories they contain.

## 2. Definitions and assumptions

1. **Section degrees of freedom.** Each of the $N$ section points carries an axial
   warping displacement $w_i$, an in-plane displacement $(u_{x,i}, u_{y,i})$ and an
   in-plane rotation $r_i$: $4N$ in all. The modes are built in the swapped order S
   of [R0](R0_notation.md), which is a relabelling of E's section plane; loads and
   results of `GeneralizedBeam` are in B.
2. **Wall displacements.** Along a straight wall of length $b$, tangent $\mathbf{t}$ and
   normal $\mathbf{n}$: $w$ varies linearly; the tangential displacement
   $v = \mathbf{u}\cdot\mathbf{t}$ is constant (inextensible walls) or linear
   (`extensible=True`); the normal displacement $u_n$ is the cubic Hermite curve fixed
   by the end displacements $\mathbf{u}\cdot\mathbf{n}$ and rotations $r$.
3. **Wall strains.** Kirchhoff plate-strip strains, with $z$ along the beam:

   \begin{equation*}
   \varepsilon_{zz} = \partial_z w,\quad
   \gamma_{zs} = \partial_s w + \partial_z v,\quad
   \kappa_{zz} = -\partial_z^2 u_n,\quad
   \kappa_{ss} = -\partial_s^2 u_n,\quad
   \kappa_{zs} = -2\,\partial_s\partial_z u_n ,
   \tag{R5.1}
   \end{equation*}

   plus $\varepsilon_{ss} = \partial_s v$ when the walls are extensible.
4. **Wall law.** The $5 \times 5$ law with no hoop stress, (R2.2) with only $N_{ss}$
   released, or the full $6 \times 6$ ABD with extensible walls; both about the wall's
   reference surface, so a laminate offset couples membrane and bending through
   $\mathbf{B}$.
5. **Assumption A1.** The section is prismatic and the analysis linear static.
6. **Assumption A2 (Vlasov's first hypothesis).** With inextensible walls, no wall
   stretches round the contour: $(\mathbf{u}_j - \mathbf{u}_i)\cdot\mathbf{t}_k = 0$ on every wall $k$.

## 3. Derivation

### 3.1 In-plane modes

The in-plane fields $\mathbf{U}$ ($3N$ entries) that satisfy A2 are the null space
$\boldsymbol\Phi$ of the constraint matrix $\mathbf{G}$ with rows
$\mathbf{t}_k$ at point $j$ and $-\mathbf{t}_k$ at point $i$ of wall $k$. Three of them are rigid:
two translations and the rotation about the shear centre $(x_s, y_s)$,

\begin{equation*}
\mathbf{R}_3 = \left[\ \mathbf{e}_x,\ \ \mathbf{e}_y,\ \ \left(-(y - y_s),\ x - x_s,\ 1\right)\right],
\tag{R5.2}
\end{equation*}

whose third amplitude is the twist. The distortional modes are the rest of $\boldsymbol\Phi$,
constrained to do no work with the two translations and with the Saint-Venant shear
flows $q$ of (R1.7):

\begin{equation*}
\mathbf{f}_{\text{rot}}^\top\,\mathbf{D} = \mathbf{0},
\qquad
\mathbf{f}_{\text{rot}} = \sum_k \int_k q_k\,\mathbf{v}_k\,ds,
\tag{R5.3}
\end{equation*}

where $\mathbf{v}_k$ maps $\mathbf{U}$ to the tangential displacement of wall $k$. A torque applied as
those shear flows then twists the section without distorting it. (For an open section,
which carries no closed shear flow, the rotation mode's metric replaces
$\mathbf{f}_{\text{rot}}$.) Within that space, the modes are the eigenvectors of the walls'
transverse bending energy $\mathbf{B}_d = \int k_{ss}\,\kappa_{ss}^\top\kappa_{ss}\,ds$ against the
displacement metric $\mathbf{M}_d = \int (v^2 + u_n^2)\,ds$,

\begin{equation*}
\mathbf{B}_d\,\mathbf{y} = \lambda\,\mathbf{M}_d\,\mathbf{y},
\tag{R5.4}
\end{equation*}

ordered from the softest (global distortion of the cells) to local plate modes, and each
scaled so that its largest point translation is 1. $\lambda$ is `distortional_stiffness`.

### 3.2 Warping modes

Three choices of axial modes $\mathbf{W}$ ($N$ entries each):

- `"classical"`: axial, the two bending modes $x - x_c$ and $y - y_c$, and the torsional
  warping $\omega$ of (R1.9);
- an integer $n$: the classical modes plus the $n$ softest warping modes in shear,
  the eigenvectors of the membrane shear energy $\int Gt\,(\partial_s w)^2$ against the axial
  metric $\int Et\,w^2$ in the complement of the classical modes;
- `"full"`: every section point free, which captures shear lag fully.

### 3.3 Beam energy

With the mode matrix $\boldsymbol\Psi = \mathrm{diag}(\mathbf{W}, [\mathbf{R}_3, \mathbf{D}])$ and the modal
amplitudes $\mathbf{a}(z)$, the wall strains (R5.1) are
$\mathbf{e} = \mathbf{E}_0\boldsymbol\Psi\mathbf{a} + \mathbf{E}_1\boldsymbol\Psi\mathbf{a}' + \mathbf{E}_2\boldsymbol\Psi\mathbf{a}''$:
$\mathbf{E}_0$ holds the contour derivatives, $\mathbf{E}_1$ the first and $\mathbf{E}_2$ the second span
derivatives. The energy per unit length is

\begin{equation*}
U = \frac12\sum_{\alpha,\beta = 0}^{2} \mathbf{a}^{(\alpha)\top}\,\mathbf{S}_{\alpha\beta}\,\mathbf{a}^{(\beta)},
\qquad
\mathbf{S}_{\alpha\beta} = \int (\mathbf{E}_\alpha\boldsymbol\Psi)^\top\,\mathbf{k}\,(\mathbf{E}_\beta\boldsymbol\Psi)\,ds,
\tag{R5.5}
\end{equation*}

with $\mathbf{k}$ the full wall law, so unbalanced and unsymmetric walls keep their couplings
in every term. Membrane shear is kept (GBT with shear modes), which closed sections
need: their torsion lives in the shear terms.

### 3.4 The hierarchy

Choosing the modes recovers each theory:

| Choice | Theory |
|---|---|
| `warping="classical"`, `distortional_modes=0` | Benscoter (R4), with Timoshenko bending and every coupling |
| `warping="full"` | + shear lag and secondary warping |
| `distortional_modes=n` | + $n$ distortional modes |
| `extensible=True` | + hoop strain: the Poisson restraint at a clamp and the sideways diffusion of a point load |

### 3.5 Mindlin walls (opt-in)

The cross-section modes that 1d-fem's GBT elements read (`CrossSectionModes`, the
`gbt_*` fields of `SectionAnalysis.from_thin_walled`) take
`wall_theory="mindlin"` (`gbt_wall_theory="mindlin"`): the ring bending of each wall
shears through its thickness. The rotation $r$ of a section point becomes the rotation
$\theta$ of the wall normal, and $\gamma_{sn} = \partial_s u_n - \theta$. With the
wall's ring-bending stiffness $D$ ($\kappa_{ss}$ of the $5 \times 5$ law) and its
transverse shear stiffness $S$, a load-free wall has moment $D\,\partial_s\theta$, shear
$S\gamma_{sn}$ and $\partial_s(D\,\partial_s\theta) + S\gamma_{sn} = 0$, so $u_n$ is a
cubic and $\gamma_{sn} = -\phi a_3$ is constant, $\phi = 6D/S$:

\begin{equation*}
u_n = \sum_{k=0}^{3} a_k s^k,\qquad \theta = \partial_s u_n + \phi a_3,\qquad
\kappa_{ss} = -\partial_s\theta,\qquad \kappa_{zs} = -(\partial_s u_n + \theta)\,\partial_z ,
\tag{R5.9}
\end{equation*}

with the four $a_k$ fixed by the end values of $u_n$ and $\theta$ (the exact Timoshenko
frame element), and the ring energy gains $\tfrac12 S\gamma_{sn}^2$. Kirchhoff walls are
the limit $S \to \infty$ ($\theta = \partial_s u_n$, (R5.1)). The plate shear
$\gamma_{zn}$ along the beam stays zero, and the beam's own $6 \times 6$ does not change.

$S$ is laminate-constitutive-model's energy-consistent shear of cylindrical bending
(`FSDTModel("equilibrium")`, its R4.13; `ring_shear_stiffness`): $\tfrac56 Gh$ for a
homogeneous wall and close to $G_c d^2/t_c$ for a sandwich with faces at distance $d$ on
a core of thickness $t_c$. A fixed factor of 5/6 adds the plies in parallel and lets the
faces hide the core: it barely moves the modes.

### 3.6 Mode bases for a general beam (contract 3.5)

The GBT of §3.1 to §3.3 slaves fields to each other: the warping $u_k$ of a distortional
mode follows $a_k'$, and the in-plane Poisson warping follows the beam strains, so its
beam needs $C^1$ amplitudes. A basis of section fields can instead give every field its own
amplitude. On a 2D section mesh (R3) the displacement is $\mathbf U(z) = \boldsymbol\Phi\,
\mathbf q(z)$, the 3D strain is $\mathbf B\mathbf U + \mathbf N_x \mathbf U'$, and the
energy per unit length is

\begin{equation*}
\tfrac12 \begin{bmatrix}\mathbf q' \\ \mathbf q\end{bmatrix}^{\mathsf T}
\begin{bmatrix}\mathbf A & \mathbf B \\ \mathbf B^{\mathsf T} & \mathbf C\end{bmatrix}
\begin{bmatrix}\mathbf q' \\ \mathbf q\end{bmatrix},\qquad
\mathbf A = \boldsymbol\Phi^{\mathsf T}\!\!\int \mathbf N_x^{\mathsf T}\mathbf D\,\mathbf N_x\,\boldsymbol\Phi,\quad
\mathbf B = \boldsymbol\Phi^{\mathsf T}\!\!\int \mathbf N_x^{\mathsf T}\mathbf D\,\mathbf B\,\boldsymbol\Phi,\quad
\mathbf C = \boldsymbol\Phi^{\mathsf T}\!\!\int \mathbf B^{\mathsf T}\mathbf D\,\mathbf B\,\boldsymbol\Phi ,
\tag{R5.10}
\end{equation*}

with mass $\boldsymbol\Phi^{\mathsf T}\mathbf M\boldsymbol\Phi$ on $\mathbf q$. Only $\mathbf q'$
appears, so a beam with $C^0$ amplitudes is conforming (1d-fem's planned general element).
With $\mathbf q = \mathbf c\,e^{\lambda z}$ the beam equation
$\mathbf A\mathbf q'' + (\mathbf B - \mathbf B^{\mathsf T})\mathbf q' - \mathbf C\mathbf q = 0$
gives $(\lambda^2\mathbf A + \lambda(\mathbf B - \mathbf B^{\mathsf T}) - \mathbf C)\mathbf c = 0$,
whose roots are exactly those of the section eigenvectors that $\boldsymbol\Phi$ spans.

The first six fields are the plane-section motions; the others are mass-orthogonal to them
and mass-orthonormal among themselves. `solid.mode_basis.solid_mode_basis` builds three bases:

- `"beam"`: the Saint-Venant warping of the six beam strains and of their rates ($W_0$,
  $W_1$ of R3), axial and in-plane parts together. Its projected equation has the twelve
  roots at zero of the Saint-Venant solutions.
- `"solid_gbt"`: the axial warping $\Omega_j$, the Poisson warping, the distortional fields
  $d_k$ and their warping $u_k$, each free, and for each axial field $\omega$ its Poisson
  companion $s$ ($\mathbf K_{ss}\mathbf s = -\mathbf K_{sx}\boldsymbol\omega$, rigid
  in-plane motion removed). The companions let a wall thin and stretch round, which the
  slaved GBT imposes instead ($\sigma_{nn} = 0$, $N_{ss} = 0$).
  The $\Omega_j$ are the directions of the Saint-Venant warping, each force's column scaled to
  unit size, whose share is above $10^{-5}$ of the largest. A direction can vanish at one station of a
  beam: a box of unbalanced plies has six, one of which is $10^{-6}$ where all its walls are equally thick.
  Close to that station it is hardly determined and turns fast. `n_warping` keeps the given
  number of directions, those of largest share, so that every station carries the same fields.
- `"spectral"` (P2b): the `"beam"` fields plus the real and imaginary parts of the
  $n$ slowest decaying eigenvectors $\boldsymbol\phi_k$ of the section (R13) and of their
  partners at $-\lambda_k$, the same mode decaying from the other end of the beam; a
  conjugate pair gives its two real fields once. The span is then closed under
  $\lambda \to -\lambda$ and under conjugation, so each kept $\lambda_k$, $-\lambda_k$
  and their conjugates is an exact root of (R5.10)'s projected equation: the beam
  reproduces those end effects exactly, where a GBT basis only approximates them (R13 §6a).
  A field whose partner Arnoldi did not return is found by inverse iteration at $-\lambda_k$.
  The labels carry $\lambda$, the decay length $1/|\mathrm{Re}\,\lambda|$, the wavelength
  $2\pi/|\mathrm{Im}\,\lambda|$ and the index of the field's real or imaginary partner.

All three hold the Saint-Venant warping of uniform extension, bending and twist, so condensing
every other generalised strain gives the section's classical stiffness to round-off.

### 3.7 Mode bases of curved and twisted sections (P6d)

On a section solved with `initial_curvature` (R12) the curved operators carry the frame's
turning in $\mathbf B$ ($\tilde{\mathbf B} = \mathbf B + \mathbf R_k/\sqrt g$) and the
metric in the weight ($\sqrt g\,dA$), so (R5.10) holds unchanged with them: $\mathbf q$ are
amplitudes in the turning frame and $\mathbf q'$ their derivative along the reference axis in
that frame. The frame's turning is then already in $\mathbf B$ and $\mathbf C$, and a beam on
these matrices must not turn its fields again. Three properties follow, checked on a
twisted, a curved and a curved and twisted anisotropic block (`test_mode_basis_curved.py`):

- The plane-section fields strain as the curved beam does,
  $\boldsymbol\gamma = \mathbf u' + \mathbf k\times\mathbf u + \mathbf e_1\times\boldsymbol\theta$,
  $\boldsymbol\kappa = \boldsymbol\theta' + \mathbf k\times\boldsymbol\theta$
  (`ModeBasis.beam_strain_map` with `ModeBasis.rates`), to $10^{-13}$ at every point.
- The `"beam"` basis holds the central solutions of R13 §6b exactly: the states
  $[\mathbf R, \mathbf W]\,\mathbf y$ with $\mathbf y' = \mathbf A\mathbf y$ lie in its span
  ($10^{-15}$), their amplitudes $\mathbf c\,\mathbf y$ solve the projected equation, and their
  energy is $\mathbf F^{\mathsf T}\mathbf S\mathbf F/2$ ($10^{-14}$). The projected central
  roots are therefore 0 and $\pm i|\mathbf k|$; they are defective (Jordan chains), so a
  numerical eigensolver returns them only to the square or cube root of round-off.
- The `"spectral"` basis keeps each curved section's decaying roots and their $-\lambda$
  partners as exact roots of the projected equation ($10^{-17}$).

**Translations.** The plane-section fields give one more property, on every section. A translation
$\mathbf t$ of the whole section, held in $\mathbf q$, has a single displacement gradient,
$\mathbf k\times\mathbf t$ along the beam: the gradient of $\mathbf u' = \mathbf k\times\mathbf t$.
Its columns of any form in the displacement gradients are therefore those of $\mathbf u'$,

$$
\mathbf K_{\cdot,\mathbf u} = \mathbf K_{\cdot,\mathbf u'}\,[\mathbf k\times],
$$

and the rows likewise: zero on a straight section, tapered or not, and real on a curved or twisted
one. The stiffness, the loss stiffness, their rates along the beam, the thermal load vectors, the
geometric stiffness (R17) and the layup derivatives of all these are built so
(`solid.mode_basis._exact_translations`). The projected products alone leave round-off there, which
under a long straight beam is an elastic foundation (D6 SM-032). The mass is no such form and keeps
its translations.

The `"solid_gbt"` basis is built from the GBT fields of the curved section as before; its
projected matrices are exact for its span. The section contract carries a curved basis
from 3.6 (D10), with `ModeBasis.rates` in B; a beam on it runs on a straight parametric
axis and must not turn its fields again.

### 3.8 Mode bases of tapered sections (A2)

On a section solved with `taper_rates` ([R9](R9_pretwist_taper.md) section 3.5) the material
points move along the beam, `r(x) = r_s + (x - x_s) r'`. The basis keeps the station's
fields $\boldsymbol\Phi$ (built on the prismatic station, `_straight`): nodal values that
follow the material points, so $\mathbf U(x) = \boldsymbol\Phi\,\mathbf q(x)$ is the
material description and $\mathbf q'$ is the derivative at fixed material point. Its
`stiffness` and `mass` are the tapered station's operators projected on them: the fibre
tilt in $\mathbf C$ and the drift in $\tilde{\mathbf B} = \mathbf B - \mathbf R_t$, as
`SolidSectionAnalysis` solves the section. The rates of the operators along the beam at
fixed material point (`_taper_rates`: the area, $\mathbf Z$, the in-plane gradient and a
curved beam's metric move with the points; the station's untilted $\mathbf C$) give

$$
\mathbf K_x = \begin{bmatrix}\boldsymbol\Phi^{\mathsf T}\mathbf K_{xx,x}\boldsymbol\Phi &
\boldsymbol\Phi^{\mathsf T}\mathbf K_{xs,x}\boldsymbol\Phi \\ \cdot &
\boldsymbol\Phi^{\mathsf T}\mathbf K_{ss,x}\boldsymbol\Phi\end{bmatrix},\qquad
\mathbf M_x = \boldsymbol\Phi^{\mathsf T}\mathbf M_{,x}\boldsymbol\Phi
\tag{R5.11}
$$

(`stiffness_rate`, `mass_rate`). The energy of a beam on
$\mathbf K(x) = \mathbf K + (x - x_s)\mathbf K_x$ has the Euler equation of the
first-order tapered section (R13 section 6d) on the basis' span: the local rates
$\mathbf E_x, \mathbf G_x, \mathbf M_x$, and, from the derivative of $x$ in
$\partial/\partial\mathbf q'$, the coefficient gradients $-\mathbf C_{x,x}^{\mathsf T}\mathbf g
- \mathbf M_{x,x}\mathbf g'$. `reach` $= |\mathbf K|_2 / |\mathbf K_x|_2$ is the length over
which the change stays small. Load vectors carry their rates (`load_rates`, R14 section
3f).

The first six fields are the plane-section motions at the station. Away from it a rigid
rotation held by constant $\mathbf q$ is not rigid: the points it rotates about have moved,
and the drift strains it. The rates carry that, so the two must be used together: the
frozen station (the rates left out) is a leading-order model. The tapered station's matrices
on their own are not a beam either: the drift breaks the 12-fold central root at 0, and the
roots of the frozen pencil $\mathbf K$ move from $\lambda$ by 0.2 to 0.3 of `lam_shift`
(the Jordan chains are sensitive); only with $\mathbf K_x$ does a beam meet R13's first order,
and only near the station: over a member the moved rigid rotations gather spurious energy
(D6 SM-024). A beam with a basis per element takes the rebuilt description of §3.16.

Checks (`tests/test_mode_basis_tapered.py`):

- a nearly prismatic taper gives the prismatic basis (straight and curved; the `"beam"`,
  `"spectral"` and `"solid_gbt"` kinds);
- $\mathbf K_x$ and $\mathbf M_x$ are the central differences of the station basis' matrices
  with its fields carried on the moved meshes, to first order (the gap, the rate of the
  tilt and drift, falls with the taper: $4\times10^{-4}$ at a 10 % growth rate) and to
  $10^{-8}$ for the mass;
- on the `"spectral"` basis, which holds both members of each $\pm\lambda$ pair, the
  projected pencil's first-order perturbations are the section's: `lam_rate` from
  $\mathbf K_x$ ($10^{-3}$, $10^{-7}$ at a 1 % rate) and `lam_shift` from the tilt and drift in
  $\mathbf K$ ($10^{-5}$);
- load vectors and their rates; the contract in frame B (3.13).

### 3.9 GBT modes of tapered sections (A2)

`SolidCrossSectionModes` on a section solved with `taper_rates` works as §3.8 does: the
warping $\boldsymbol\Omega$, the Poisson field $\mathbf S$ and the distortional pairs
$(\mathbf d_k, \mathbf u_k)$ are the prismatic station's (built on `_straight`), as nodal
values that follow the material points. `stiffness`, `mass`, `geometric_tensor` and
`brazier_tensor` integrate them over the tapered station's points: the fibre tilt in
$\mathbf C$ and the drift in $\tilde{\mathbf B}$, with the slaved strains ($\sigma_{nn} = 0$
and each wall station's hoop force zero) condensed on the tapered stiffness.
The freed hoop strain is uniform across the wall and linear along it, $c_0 + c_1 s$ over each station: beside a
mitred corner a station's line leans, so a strain that varies along the wall varies across the
station too, and $c_0$ alone would leave a false bending moment on the wall (D6 GB-024). $c_1$ is
the part along $s$ of the least-energy fit in $1$, $s$ and $n$, and $c_0$ then makes the hoop force zero.

`stiffness_rate` and `mass_rate` are their rates along the beam at fixed material point: the
same integrals with each point's $\mathbf Z$, $\mathbf B$ (before the drift), $\mathbf N_x$,
weight and position moved by $ih$ along their rates (`_taper_rates`) and the station's
untilted $\mathbf C$, so $\mathbf K_x = \operatorname{Im}\mathbf K(ih)/h$ is exact (complex
step, no cancellation). The slaved strains move with the section, so their rates are in.
A GBT beam on $\mathbf K + (x - x_s)\mathbf K_x$ then meets the first-order tapered equation
on the GBT span, as the mode basis does (§3.8), and the same caution holds: the station's
matrices and their rates go together.

Checks (`tests/test_gbt_tapered.py`): a nearly prismatic taper gives the prismatic matrices
and no rate; $\mathbf K_x$ is the central difference of the GBT matrices with the station's
fields carried on the moved meshes ($2.7\times10^{-4}$ at a 10 % growth rate,
$5.5\times10^{-5}$ at 2 %: the rate of the tilt and drift, second order) and $\mathbf M_x$
to $10^{-8}$; the contract carries both in frame B (3.15). Curved sections still refuse GBT
matrices.

### 3.10 Curved and twisted sections: GBT is refused, the spectral basis is the route

On a section solved with `initial_curvature` the GBT matrices could be built the same way,
with the curved operators (the frame's turning in $\mathbf B$, the metric in the weights),
and `gbt_decay_rates` gives the decay rates of a GBT beam with these matrices, whose
beam strains turn with the frame ($\mathbf u' + \mathbf k\times\mathbf u + \mathbf e_1\times
\boldsymbol\theta$, $\boldsymbol\theta' + \mathbf k\times\boldsymbol\theta$). Against the
exact curved spectrum (R13) they fail. A 0.4 × 0.2 m aluminium box bent to $R = 10$ m
moves its slowest exact distortion root from $-0.57 \pm 0.56i$ to $-0.60 \pm 0.54i$ per
metre; GBT's (4 modes) moves to $-1.07 \pm 0.69i$, 78 % off where it was within 0.2 % on the
straight box. The error grows about as $50 k^2$ against the exact $3 k^2$ (in m$^2$).

The cause is GBT's kinematics, not the operators. On a curved beam an in-plane
displacement changes the fibres' length: a distortion $\mathbf d_k a_k$ strains the fibres
axially in proportion to $\mathbf k$ and $a_k$. The exact solution relaxes it with an axial
displacement that varies along the beam. GBT's axial fields ride on $a_k'$ (the Vlasov
companion $\mathbf u_k$) and on the warping amplitudes, never on $a_k$ itself, so a
distortion that decays slowly keeps its fibre strain and the beam over-stiffens.

Sam chose on 2026-12-16 to keep the refusal: `SolidCrossSectionModes`' matrices and
`SectionAnalysis.from_solid(gbt_modes=)` raise on a curved or twisted section. The mode
bases are the curved route (§3.7): their fields carry the axial motion as amplitudes of
their own, and the `"spectral"` kind reproduces the curved spectrum's kept roots.
`tests/test_beam_decay_rates.py` records the box above.

### 3.11 Mode bases continued from station to station (P2c)

A beam on a basis shares the amplitudes $\mathbf q$ between neighbouring elements, so on a
beam whose section changes (a tapered blade, one station per element) the $k$-th field of
one station must continue the $k$-th field of the next. Each station builds its own basis,
and between two close stations a field can change sign, two can swap places where their
decay rates cross, and a complex pair can turn within its plane. The first six fields, the
plane-section motions, are continuous already. The others are turned by the orthogonal
$\mathbf R$ that best maps the station's signatures $\mathbf S$ (one row per non-rigid
field) onto the neighbour's $\mathbf S_\mathrm{ref}$,

$$
\mathbf R = \operatorname{polar}\!\left(\mathbf S_\mathrm{ref}\mathbf S^\mathsf T + \epsilon\,\mathbf I\right),
\qquad
\mathbf q_\mathrm{new} = \begin{bmatrix}\mathbf I_6 & \\ & \mathbf R\end{bmatrix}\mathbf q
\tag{R5.12}
$$

(orthogonal Procrustes, regularised towards the identity). `align_gbt_pair` does the like for the
GBT modes, which are not orthonormal and so need another turn (§3.17). A signature row is the field's moments, $\int u_c\,m_j(Y, Z)\,dA$ for the
displacement components $c$ and the monomials $m_j$ of degree up to 5 in the coordinates
scaled to the section's bounding box (`ModeBasis.moments`, (n, 63)). They continue along a
smoothly changing beam and need no common mesh. A rotation changes the basis, not its
span: every matrix of the basis follows (`ModeBasis.rotated`), so each station's own model
is unchanged and only the meaning of the shared amplitudes is made the same at a node. The
worst cosine between a turned row and the neighbour's is reported; below `MIN_MATCH` (0.9)
the two bases do not continue each other (a mode that leaves the kept set between the two
stations, say), and the elements or the number of modes should change.

### 3.12 Thin-walled sections that change shape along the beam

On a prismatic section with balanced walls the beam strains and the distortional modes do not
couple: nothing but a load on the walls distorts it. On a section that changes along the beam they
do. The walls' axial and shear flows run in tilted walls, and the part of them out of the
section's plane pushes the walls sideways. A thin tube resists that only by bending its
walls, so it distorts, and the distortion reaches far along the beam. The Resal coupling
([R9](R9_pretwist_taper.md)) keeps the section rigid and misses it.

A wall point follows $\mathbf r(x)$ in fixed section axes, with the rate $\mathbf r' =
\rho\,\mathbf n + \tau\,\mathbf t$ at fixed material point. With the wall surface's tangent
vectors $(1, \mathbf r')$ and $(0, \mathbf t)$, its membrane strains along and across the projected beam axis
are, to first order in the tilt,

$$
\varepsilon_{xx} = u_{x,x} + \mathbf r'\!\cdot\mathbf d_{,x} - \tau\,\gamma_{xs},\qquad
\gamma_{xs} = u_{x,s} + \mathbf r'\!\cdot\mathbf d_{,s} + \mathbf t\cdot\mathbf d_{,x}
\tag{R5.13}
$$

for walls that do not stretch round the contour. The displacement is that of the beam strains, the
warping modes and the distortional modes, now with fields that change along the beam and one more
warping per mode:

$$
u_x = \dots + u_k a_k' + Y_k a_k,\qquad \mathbf d = \dots + \mathbf d_k a_k .
$$

$Y_k$ is needed because a distorted section in tilted walls shears its walls: with
$g_k = \mathbf r'\!\cdot\mathbf d_{k,s} + \mathbf t\cdot\mathbf d_{k,x}$ the membrane
shear stiffness would hold the mode far harder than the walls' bending does. $Y_k$ minimises
$\int G t\,(g_k + Y_{k,s})^2\,ds$, less its plane part. In each closed cell a constant shear
flow is left, and through it a torque drives distortion. Collecting terms, the wall strains
gain, on the strain vector of `CrossSectionModes.stiffness`,

$$
\begin{aligned}
\Delta\varepsilon_{xx} &= \rho\,\mathbf n\cdot\mathbf w
 + (\mathbf r'\!\cdot\mathbf d_k + u_{k,x} + Y_k)\,a_k'
 + \big(\mathbf r'\!\cdot\mathbf d_{k,x} + Y_{k,x} - \tau\,(g_k + Y_{k,s})\big)\,a_k,\\
\Delta\gamma_{xs} &= (g_k + Y_{k,s})\,a_k,
\end{aligned}
\tag{R5.14}
$$

with $\mathbf w = (\gamma_{xy} - z\varphi,\ \gamma_{xz} + y\varphi)$. The warping modes and the uniform beam's own warping change along the beam
too; (R5.19a) has their terms. $Y_{k,x}$ is first order in the
change of the tilt along the beam and has to stay: without it the twist of a tube with a curved
transition comes out 12 % short.

$g_k$ is taken as its mean over each frame element, because $Y_k$ is linear there; its variation
would lock the element. The walls' bending strains are in §3.18.

**Rates over an element.** The rates are differences over a beam element, not tangents at its
middle. The section at $x$ takes four neighbours at $\pm h/2$ and $\pm h$ for an element of
length $h$: the fields and $\mathbf r$ are differenced between $\pm h/2$, and $Y_k$ is formed
at both of those and differenced too. The end stations of one element are those of the next, so
the fields are continuous along the beam and a kink of the surface between two elements is not
lost. The neighbours' modes are turned to the middle section's by (R5.23) on the walls' in-plane
motion (the stations share their points and walls), and two elements are joined at the station
they share (§3.17).

**Cuts of a blade.** The five stations need the same points and walls, which blade cuts do not
have. `thin_walled.matched_walls.matched_sections` keeps the middle cut's walls, or draws fewer,
and reads the other cuts on them: each point at the same fraction of arc between the web feet,
corners and cap edges that both cuts have. A web that starts between two cuts is drawn on the cut that lacks it
when the middle one has it, and left out when it does not, so a web starts at an element's end.

**The beam strains' share.** The first term of (R5.14) is a Resal coupling by the wall's tilt out
of its own plane only. `section_taper` also counts the fibres of a wall whose points slide along it, such
as the webs of a box that tapers in depth; a wall that slides along itself is the same surface.

### 3.13 Walls that end at each other's faces

With `junctions="faces"` ([R2](R2_coupled_thin_walled.md) §3.11) the GBT section follows the
same rule in both of its parts. The section under the modes, rigid in its plane
(`hoop="restrained"`), ends its walls at the faces, hangs each end from its joint by a rigid
arm and lets a buried end slip against the wall it stands on; the slips are warping unknowns,
so the warping modes $\Omega_j$ carry them and the slip's energy enters the $b$ block. The
frame of the distortional modes has its elements on each wall's own material. The part
between a joint and a wall's end is rigid and free of shear, which is what the Vlasov
hypotheses already ask of every wall, so an end with the arm $\mathbf v$ from its joint moves
as

$$
\mathbf d_{end} = \mathbf d + \beta\,\mathbf e_x\times\mathbf v,\qquad
\beta_{end} = \beta,\qquad u_{end} = u - \mathbf v\cdot\mathbf d .
\tag{R5.15}
$$

On a box with two webs, one closed cell and 70 mm caps the slowest end effect of the 2D section (a distortion that
decays as $e^{(-0.22\pm0.17i)x}$ per metre) is within 5 % with the rule, upright or with webs
leaning 24°, and 15 % too slow with the walls run to the section points. The faster ones are
not helped: the second is 21 to 32 % off either way.

**On a section that changes along the beam** (§3.12) the walls tilt by the rate of their own
ends, $\mathbf r'_{end} = \mathbf r' + \mathbf v_{,x}$, and the relief $Y_k$ starts at the ends
too. The arm between joint and end is a piece of the same tilted surface, rigid and free of shear.
Setting its shear strain (R5.13) to zero along the arm, with the tilt linear over it, gives

$$
Y_{end} = Y - \tfrac12(\mathbf r'_{end}+\mathbf r')\cdot(\mathbf d_{end}-\mathbf d)
 - \mathbf v\cdot\mathbf d_{,x} + \sigma ,
\tag{R5.18}
$$

where $\sigma$ is the slip of a buried end (zero elsewhere). The slips are unknowns of the
minimisation that gives $Y_k$, with their own energy added to the walls', and enter the section
matrix with the slips of the warping modes. The links that hang an end from its joint change along the
beam as well, and so does the warping they carry (§3.15). The stations have to agree on which wall carries on through a joint
and where a foot has a node under it, so all five take the middle station's answer. A joint where one
station has no room to cut its walls back is left as it is at all five, the middle one included: a wall
long enough at one can be a sliver at the next. Each station keeps its own faces and lengths. Between two beam elements that answer may change, as it may on prismatic ones.

### 3.14 The walls' own moments in the shear force (thin-walled modes)

The bending moment of a section is $M = \int N_{zz}\,\mathbf r\,ds + \int M_{zz}\,\mathbf n\,ds$,
the walls' axial force at their reference lines and their own bending moment. Its slope is
the shear force, so

\begin{equation*}
\mathbf V = \int N_{zs}\,\mathbf t\,ds + \int M_{zz}'\,\mathbf n\,ds .
\tag{R5.16}
\end{equation*}

The second part is small for thin walls. It is not where a wall's material sits a distance
$e$ off its line, a spar cap inside the skin: $M_{zz} = N_{zz}e$, and the webs' shear flow is
$V$ over the distance between the caps, not between the lines. The Saint-Venant solution of
R1 has it through the rate of the shear strain, $\kappa_{zz} \ni -\mathbf n\cdot\boldsymbol\gamma'$.
A GBT section whose strains are built from the beam strains and warping fields on the walls' lines has no such rate, and
its shear stiffness is wrong. Releases 0.22.0 to 0.25.0 turned the shear strains by a matrix to put the work right. The rule of §3.15 starts
from the strains of the uniform beam instead, which hold the rate.

### 3.15 The walls' warping, and what lags behind the beam (thin-walled modes)

**A uniform beam.** Under constant section forces $N, V_y, V_z, T$ and the moments that grow with them, $\mathbf F' = \mathbf T\mathbf F$ with $M_y' = V_z$ and $M_z' = -V_y$, the
section's solution (R2) gives the wall strains $\Phi\,\mathbf F$ and the axial displacement of a wall point at the height $n$ over its line. With $\boldsymbol\chi =
(\gamma_{xy}, \gamma_{xz}, \varphi)$ the section's shears and twist rate, the displacement splits as

$$
u_x = \mathbf v\,\mathbf F + (\mathbf Y_0 + n\mathbf Y_2 - \mathbf A)\,\boldsymbol\chi ,\qquad
\mathbf v = \mathbf W_0 + \mathbf A\,\mathbf P_{0\chi} .
\tag{R5.17}
$$

$\mathbf W_0$ is the warping of the lines and $\boldsymbol\chi = \mathbf P_{0\chi}\mathbf F$; $\mathbf Y_0$ and $\mathbf Y_2$ hold what the rigid arms and the walls' normals do as the
section shears and twists. $\mathbf A(s)$ is three functions that are free so far.

**Which part can lag.** Next to a clamp, or where the section changes, the warping does not follow the forces. Let an amplitude $\mathbf b$ take the
place of $\mathbf F$ in the first term of (R5.17) *only*: $\mathbf v\,\mathbf b$. The turning of the normals and of the arms stays with the beam's own strains.
That is the point on which the earlier forms failed: a warping amplitude that also carries the walls' own bending and twist
can do so on a section that hardly warps, where nothing ties it to the twist rate (D6 GB-019, GB-021).

Any continuous $\mathbf A$ gives a true displacement field, constant through each wall and continuous at the joints. It is chosen once, so that $\mathbf v$ slopes along
each wall as nearly as it can as the wall's *layers* do. Those lie $B_{66}/A_{66}$ from the line, where a shear flow does not twist the wall:

$$
\min_{\mathbf A}\int A_{66}\,\big|\mathbf A_{,s} - \mathbf a + \tfrac{B_{66}}{A_{66}}\,(0, 0, 1)\big|^2\,ds ,
\tag{R5.17a}
$$

$\mathbf a$ the arms' shear, with the slip of the buried ends in it. In a laminate that is not symmetric the layers' heights do not meet at a corner; the fit then shares the
misfit out, where a wall-by-wall choice would leave end effects many times too long. A plane part of $\mathbf W_0$ may equally be counted in $\mathbf P_0$. It is
fixed by asking that $\mathbf v$ does not turn the section on average.

**The lag.** With $\mathbf d = \mathbf b - \mathbf F$ and its growth $\mathbf g = \mathbf b' - \mathbf T\mathbf F$, the section's displacement is the average that the uniform beam's stress takes, $\mathbf L_v =
\int\Phi^\mathsf T\mathbf K\,(\mathbf v)$ and $\mathbf L_r$ the same of the rest of (R5.17). At fixed beam strains the average displacement of a lag is answered by the beam strains
$-\mathbf M(\mathbf L_v\mathbf g + \mathbf T^\mathsf T\mathbf L_v\mathbf d)$, $\mathbf M = (\mathbf I + \mathbf T^\mathsf T\mathbf L_r)^{-1}$, and the wall strains of a lag are

$$
\mathbf l = \mathbf B\,\mathbf v - \tilde{\mathbf Z}\,\mathbf M\,\mathbf T^\mathsf T\mathbf L_v ,\qquad
\mathbf e = \mathbf N_x\mathbf v - \tilde{\mathbf Z}\,\mathbf M\,\mathbf L_v ,
\tag{R5.17b}
$$

$\tilde{\mathbf Z}$ the wall strains of the beam strains less $\mathbf A_{,s}$ in the shear. The energy is a sum of squares,

$$
2U = \boldsymbol\psi^\mathsf T\mathbf K_6\boldsymbol\psi + \int\big|\mathbf l\,\mathbf d + \mathbf e\,\mathbf g\big|^2_{\mathbf K}\,ds ,\qquad \mathbf F = \mathbf K_6\boldsymbol\psi .
\tag{R5.19}
$$

The integral takes in the lines across two skins that touch at a trailing edge (R1 section 3.10), which only shear. They have no layer, so they are not in (R5.17a).

There is no cross term. $\mathbf v$ is one of the fields the section's warping equation is solved in, so by equilibrium
$\int\Phi^\mathsf T\mathbf K\,\mathbf B\mathbf v = \mathbf T^\mathsf T\mathbf L_v$, and $\int\Phi^\mathsf T\mathbf K\tilde{\mathbf Z} = \mathbf I + \mathbf T^\mathsf T\mathbf L_r$: the
uniform beam's stress does no work on a lag. A beam whose warping is free therefore has the $6 \times 6$, wherever the lines are drawn, and the stiffness cannot be negative.

**What follows the lag.** The shears and the twist of the section are not free of the lag: they change where it changes, and the walls' normals and arms, the rest of (R5.17), follow them. Their rate stretches and bends the walls.
The section strains have no $\boldsymbol\chi'$, but equilibrium gives it. With $\mathbf C$ the section's flexibility and $\mathbf S$ the shear stiffness of a lag per unit force, a section that carries the forces $\mathbf Q$ has

$$
\mathbf C\mathbf F + \mathbf S\,(\mathbf F - \mathbf b) = \mathbf C\mathbf Q
\quad\Rightarrow\quad
\mathbf F' - \mathbf T\mathbf F = (\mathbf C + \mathbf S)^{-1}\big(\mathbf S\,\mathbf g - \mathbf C\,\mathbf T\,\mathbf C^{-1}\mathbf S\,\mathbf d\big) ,
\tag{R5.18a}
$$

with $\mathbf Q' = \mathbf T\mathbf Q$. The rate of $\boldsymbol\chi$ beyond a uniform beam's follows from it, and adds $(\mathbf Y_0 + n\mathbf Y_2 - \mathbf A)\,\boldsymbol\chi'$ less its average to $\mathbf l$ and $\mathbf e$.
It is again the strain of a displacement, so the sum of squares and the zero work stay. The two ends of the scale come out by themselves. A channel is held by its warping, $\mathbf S \gg \mathbf C$, and its walls bend with
$\mathbf b'$, the secondary warping of a thin-walled beam. The warping of an L hardly shears its walls, $\mathbf S \to 0$, and its amplitude, which nothing ties to the twist, bends nothing.
The bending matters most through Poisson's ratio, since a wall that bends along the beam bends in the section too: without it a clamped channel distorts 24 to 28 % too much.

**Which fields are kept.** A lag matters as far as it shears the walls' layers. In section forces of unit energy, which do not depend on the axes, the singular values of that
shear sort the six fields, and those below $10^{-10}$ of the energy are left out: such a warping comes with its force, without a lag. Two fields are left on a round
tube, three on a slit one and on an isotropic box, two on an L of isotropic walls, more with coupled laminates. The matrix is that of `CrossSectionModes.stiffness`, in the kept amplitudes and scaled to a unit
largest warping. The shear-lag modes are the other warping fields, sorted by the shear over the stretch energy of their lags and orthogonal to the kept fields in stretching.

**On a section that changes along the beam** the same six forces are held at the element's stations. With the tilt $\mathbf r' = \rho\,\mathbf n + \tau\,\mathbf t$ (§3.12) and $D$ the rate at a
fixed material point, the walls gain

$$
\begin{aligned}
\Delta\varepsilon_{xx} &= \rho\,\mathbf n\cdot\mathbf w + (D - \tau\,\partial_s)\big(\mathbf u\,\mathbf F + \mathbf v\,\mathbf d + (\mathbf Y_0 - \mathbf A)\,\boldsymbol\chi_d\big)
 - \tilde{\mathbf Z}\,\big(\mathbf L'\mathbf F + \mathbf M\,(\mathbf L_v'\mathbf d + \mathbf L_r'\boldsymbol\chi_d)\big) ,\\
\Delta\kappa_{xx} &= (D - \tau\,\partial_s)(\mathbf Y_2\mathbf P_0)\,\mathbf F ,
\end{aligned}
\tag{R5.19a}
$$

where $\mathbf u$ and $\mathbf L$ are the displacement (R5.17) of a uniform beam and its average, $\mathbf w$ goes with all of the section's shears and twist, and $\boldsymbol\chi_d$ are those that
answer the lag. The last terms take off what the changing average moves the section by. They come with $\tilde{\mathbf Z}$, the warping that keeps the walls' layers and the arms of their ends free of shear; with $\mathbf Z$ alone the result would hang on the section's lines. Without the one in $\mathbf L_r'$ the result depends on a constant added to $\mathbf A$, which means nothing. Two elements share the kept amplitudes at a joint, turned to each other at the
station they share (§3.17). They must not share the six force amplitudes: the force directions that bring no field turn with the section, and the warping would jump.

**Layup derivatives.** Every step is a product or a solve, so the laws and the solution take an imaginary step of $10^{-30}$ in the ply's angle or thickness, and the derivative is the
imaginary part over the step, without a difference. The force directions are held. The shear-lag modes move by the first-order change of their eigenvectors.

**What is left out.** An L, a T or an X has walls that warp through their thickness only. A clamp holds that warping, which is the twist rate's own and has no amplitude here, so these keep their free twist: a 2 m carbon L with
legs of 0.4 m gives 1.00 of the free twist at any layup, where a plate model gives 0.70 with 0° plies, 1.03 with 20° and 10°, and 1.18 with 20° and −10°.

### 3.16 Mode bases rebuilt at every station of a tapered beam

The basis of §3.8 is carried: its fields are the station's nodal values on the material
points, so they are plane-section motions at the station only. That is right for the local
equation about the station, but a beam that takes a basis at each station and continues the
amplitudes between them (§3.11) uses each station's own fields, $\mathbf U(x) =
\boldsymbol\Phi(x)\,\mathbf q(x)$, and at fixed material point

$$
\mathbf U' = \boldsymbol\Phi\,\mathbf q' + \boldsymbol\Phi_x\,\mathbf q .
\tag{R5.20}
$$

The strain $\tilde{\mathbf B}\mathbf U + \mathbf N_x\mathbf U'$ then gains
$\mathbf N_x\boldsymbol\Phi_x\mathbf q$. The block on $\mathbf q'\mathbf q'$ stays, and the others are

$$
\begin{aligned}
\mathbf B &= \boldsymbol\Phi^{\mathsf T}\mathbf K_{xs}\boldsymbol\Phi
 + \boldsymbol\Phi^{\mathsf T}\mathbf K_{xx}\boldsymbol\Phi_x ,\\
\mathbf C &= \boldsymbol\Phi^{\mathsf T}\mathbf K_{ss}\boldsymbol\Phi
 + \boldsymbol\Phi_x^{\mathsf T}\mathbf K_{xs}\boldsymbol\Phi
 + \boldsymbol\Phi^{\mathsf T}\mathbf K_{xs}^{\mathsf T}\boldsymbol\Phi_x
 + \boldsymbol\Phi_x^{\mathsf T}\mathbf K_{xx}\boldsymbol\Phi_x
\end{aligned}
\tag{R5.21}
$$

(`solid_mode_basis(description="rebuilt")`). For the plane-section motions $\boldsymbol\Phi_x$
is the motion of the nodes' own positions, and it cancels the drift: a rigid motion of the
beam strains nothing, to round-off, which no frozen carried basis meets. The loss stiffness,
the load vectors ($\mathbf f_q = \boldsymbol\Phi^{\mathsf T}\mathbf r_s +
\boldsymbol\Phi_x^{\mathsf T}\mathbf r_x$), the geometric stiffness and tensor, the Brazier
terms and the recovered stresses take the same strain. `ModeBasis.fields_rate` is
$\boldsymbol\Phi_x$; the carried rates (`stiffness_rate` and the like) are not given.

The rate of the other fields is a central difference of the bases a small step (1e-3 of
the section's size) either side, each turned onto the station's by the nearest orthogonal
matrix, since an eigensolver's signs, order and phases are arbitrary. What is left free is a
turn of the fields among themselves along the beam, and it has to be the one the beam code
uses. `align_mode_basis` makes $\mathbf S_\mathrm{ref}\mathbf S^{\mathsf T} + \epsilon\mathbf I$
symmetric (R5.12), so with $\mathbf S_x$ the rate of the signatures the fields turn at the skew
rate $\mathbf W$ of

$$
\mathbf W\mathbf P + \mathbf P\mathbf W = \mathbf S\mathbf S_x^{\mathsf T} - \mathbf S_x\mathbf S^{\mathsf T},
\qquad \mathbf P = \mathbf S\mathbf S^{\mathsf T} + \epsilon\mathbf I .
\tag{R5.22}
$$

If the fields a step away do not span the station's (a mode that leaves the kept set, or a
different number of fields), the basis has no rate and the call is refused.

Which one to use:

| The beam code | Description |
|---|---|
| takes a basis per element and continues it with `align_mode_basis` | `"rebuilt"` |
| solves the equation close to one station (R13 §6d) with $\mathbf K + (x - x_s)\mathbf K_x$ | `"carried"` |

A 4 m cantilever box (0.3 × 0.12 m, 2 mm aluminium walls, depth falling by 4 %/m, 8 elements)
against the whole tapered body, every nodal motion of the section kept along the beam;
errors of the tip flexibility:

| One basis per element (solid GBT, 2 modes) | flap | flap rotation | twist |
|---|---|---|---|
| carried | −10.9 % | −14.0 % | −3.4 % |
| prismatic | 0.0 % | −0.3 % | +2.0 % |
| rebuilt | −0.1 % | −0.3 % | −0.1 % |

The twist is the distortion that a torque drives on a tapered box (§3.12): a prismatic
basis has the modes but not the taper that loads them, and the `"beam"` basis has no modes
to load (−2.7 % either way).

### 3.17 GBT modes shared between sections

A GBT beam shares the amplitudes $\mathbf b$ and $\mathbf a$ between neighbouring elements, so the
fields of one section have to be continued by those of the next. Two choices are made on the way,
and both change the result if they are made carelessly: how one set of fields is turned to another,
and at which section the two are compared.

**The turn.** Let the rows of $\mathbf S$ be a section's fields in some measure, and those of
$\mathbf S_\mathrm{ref}$ the neighbour's. A mode is scaled to a unit largest displacement, so the rows are
not orthonormal. The two modes of a round tube's pair have one eigenvalue: on the next section,
slightly out of round, they come out at another angle and in other sizes, and no orthogonal matrix
takes one pair to the other. With $\mathbf S\mathbf S^\mathsf T = \mathbf L\mathbf L^\mathsf T$ and
$\mathbf S_\mathrm{ref}\mathbf S_\mathrm{ref}^\mathsf T = \mathbf L_r\mathbf L_r^\mathsf T$, the turn is orthogonal in the fields' own metric,

$$
\mathbf A = \mathbf L_r\,\operatorname{polar}\!\left(\mathbf L_r^{-1}\mathbf S_\mathrm{ref}\,
(\mathbf L^{-1}\mathbf S)^\mathsf T\right)\mathbf L^{-1},\qquad
\boldsymbol\Phi_\mathrm{new} = \boldsymbol\Phi\,\mathbf A^\mathsf T .
\tag{R5.23}
$$

Where the two sets span one space, $\mathbf S = \mathbf B\,\mathbf S_\mathrm{ref}$, this is the exact change of basis,
$\mathbf A = \mathbf B^{-1}$. Where a mode has left the kept set between the two sections it keeps every
field's size, so it stays bounded, but it joins fields that are not the same; the worst cosine
between a turned field and the neighbour's says so. A least-squares turn is exact in the first case
too, but shrinks a field that the neighbour does not have towards nothing in the second.

**Where the sections are compared.** Let the beam's fields be $\boldsymbol\Phi(x)\,\mathbf a(x)$. Any smooth
change of basis along the beam is allowed, $\boldsymbol\Phi \to \boldsymbol\Phi\,\mathbf M(x)$, as long as the
rates $\boldsymbol\Phi_{,x}$ in the strains are those of the fields the amplitudes stand for. Suppose the
stiffness (R5.14) takes its rates from one continuation of the modes, and the joints between
elements follow another that turns by $\mathbf W\,dx$ more per length $dx$. The strains then miss

$$
\boldsymbol\Phi\,\mathbf W\,\mathbf a ,
\tag{R5.24}
$$

as in §3.16. An element half as long has half the wrong turn at each of twice as many joints, so
refining the beam does not remove the error. Two turns that are both orthogonal, one on the walls'
displacements and one on moments, nearly agree; a turn that re-scales at the joints only does not.

The stiffness continues the modes from the middle of an element to its two ends, by $\mathbf A_a$ and
$\mathbf A_b$ on the two sides of a node. Both sides hold the *same section's* modes there, so the
fields are one field if and only if the shared amplitudes are related by those two turns. A section
therefore carries its fields at its element's ends (`SectionAnalysis.gbt_ends`), and
`align_gbt_pair` turns one element to the other there. The two sets span one space, (R5.23) is
exact, and nothing is left of (R5.24) at any element length. A section that does not change along
its element has the same fields at both ends and is compared by those.

**The measure.** Fields on the same wall points are compared by the walls' in-plane displacement
at three points of each frame element (the warping modes by their unknowns). Cuts of a blade may be drawn
on different walls in two elements. They are then compared by moments: $\int u_c\,m_j\,ds$ against the
monomials of degree up to 3 and the harmonics 2 to 16 of the angle about the section's centre, per
unit of the walls' length. The harmonics are there for modes with several waves round the section, which have
next to no low moments.

### 3.18 Walls that bend about their laminates' own planes

A distortional mode's wall neither stretches round the section nor shears. For a laminate that sits beside its
wall's reference line this has to hold at the laminate, not at the line. A layer at height $n$ moves by
$v - n\theta$ along the wall and warps by $u - n\,\partial_s w$, so round the section and in shear it strains by

$$
\varepsilon_{ss} = v_{,s} - n\,\theta_{,s},\qquad \gamma_{xs} = u_{,s} + v - n\,(w_{,s} + \theta).
$$

Set to zero at $n = 0$ they force the layers of a wall beside its line to slide, and the wall resists bending
along the beam with $D + A h^2$ in place of $D$: four times as much for a uniform wall with its line on a face.
They belong at the heights where the wall law itself has no hoop force and no shear flow,

$$
e_2 = \frac{B_{22}}{A_{22}},\qquad e_6 = \frac{K_{\gamma\kappa}}{K_{\gamma\gamma}},\qquad
v_{,s} = e_2\,\theta_{,s},\qquad u_{,s} + v = e_6\,(w_{,s} + \theta),
\tag{R5.25}
$$

with $\mathbf K$ the $5 \times 5$ law with the hoop force released and $\kappa$ its $\kappa_{xs}$ (`free_planes`). With $\operatorname{lin}$ for
linear between a frame element's ends they are solved inside it, for the Kirchhoff and the Mindlin wall alike, by

$$
v = \operatorname{lin} v + e_2\,(\theta - \operatorname{lin}\theta),\qquad
u = \operatorname{lin} u + (2e_6 - e_2)(w - \operatorname{lin} w),
\tag{R5.26}
$$

and leave two equations on the ends' unknowns, as before: $v_j - v_i = e_2(\theta_j - \theta_i)$ and the second of
(R5.25) at one end. If the line moves by $h$, both heights move by $h$ and every layer keeps its displacement.
The modes and their energies then do not depend on where the lines are drawn. A symmetric laminate on
its line has $e_2 = e_6 = 0$. Modes are scaled, and matched along a beam, by the displacement at $e_2$.

**Tapered sections.** (R5.13) holds on every layer: the one at height $n$ is a surface at the rate
$\mathbf r' - n\,\omega\,\mathbf t$, with $\omega = \mathbf n\cdot\mathbf r'_{,s}$, that moves by $\mathbf d - n\theta\,\mathbf t$ and warps by
$u - n\psi$ per $a_k$, where $\psi = \mathbf n\cdot\mathbf d_{,x} - \tau\,w_{,s}$ is the slope of the wall's normal. The part linear in $n$ gives
the walls bending strains that §3.12 lacked,

$$
\Delta\kappa_{xs} = -(\psi_{,s} + \theta_{,x} - \tau\,\theta_{,s} - \omega\,v_{,s})\,a_k,\qquad
\Delta\kappa_{xx} = -\big(2\psi - \omega\,(u_{k,s} + v_k)\big)\,a_k' + \dots a_k ,
\tag{R5.27}
$$

and $\gamma_{xs}$ gains $-\tau v_{,s}\,a_k$, $\varepsilon_{xx}$ gains $-\tau(u_{k,s} + v_k)\,a_k'$. $Y_k$ relieves the shear at $e_6$, and its plane part is
taken off with the walls' own bending. These strains are there with laminates on their lines too, where they are small. They are first order in the
wall's lean $\tau$; the parts in $\tau^2$ ($-\tau^2 v_{,s}$ in $\varepsilon_{xx}$) are left out, 0.15 % in flap on a steep tube.

**Webs.** With `junctions="faces"` a web is tied to the wall under it where the reference lines cross, not under its own middle, so the modes
of a section with a web that leans, or is drawn off its middle, still move with the lines by about 1 % (D6 GB-028).

**Layup derivatives.** $e_2$ and $e_6$ move with a ply, so the constraints $\mathbf G\mathbf x = \mathbf 0$ do. A mode's rate gains
a part with $\mathbf G\,\mathbf x' = -\mathbf G'\mathbf x$, and the strains of that part enter $\mathbf C'$ and $\mathbf B'$ ([R8](R8_layup_derivatives.md) section 3.19).

## 4. Algorithm

1. Build the wall integration points (4-point Gauss along each wall) and the strain rows
   of (R5.1) per section degree of freedom.
2. Form the in-plane null space, the rigid modes (R5.2), the constraint (R5.3) and the
   eigenproblem (R5.4); form the warping modes.
3. Form the section matrices $\mathbf{S}_{\alpha\beta}$ (R5.5).
4. Along the span, interpolate the in-plane amplitudes by cubic Hermite and the warping
   amplitudes by quadratic elements, so the beam does not lock in the Vlasov limit;
   integrate, assemble (banded), apply supports and loads, and solve.

Supports: a clamp fixes every amplitude, every warping mode and the walls' slope
$\partial_z u_n$; a diaphragm (rib) fixes the distortional amplitudes only; warping can be
restrained on its own. Loads: torques as Saint-Venant shear flows (no distortion), point
forces at section points, and loads along walls.

## 5. Implementation

`SectionModes` (§3.1, §3.2), `GeneralizedBeam` (§3.3, §4; `clamp`, `diaphragm`,
`restrain_warping`, `fix_rigid`, `add_torque`, `add_distributed_torque`,
`add_section_force`, `add_axial_force`, `add_point_force`, `add_wall_load`,
`add_distributed_wall_load`, `graded_nodes`) and `GBTSolution` (`mean_twist`,
`bimoment`, `distortion`, `wall_resultants`). 1d-fem's GBT elements read the section
modes through the section contract (`gbt_*` fields, `gbt_alignment`).
`CrossSectionModes(wall_theory="mindlin", shear_model=...)` and
`ring_shear_stiffness` (§3.5). `solid.mode_basis` (`ModeBasis`, `solid_mode_basis`,
`SectionAnalysis.from_solid(mode_basis=)`) (§3.6). `SolidCrossSectionModes.stiffness_rate`,
`mass_rate` (§3.9). `mode_basis_alignment.align_mode_basis`, `mode_basis_signature`,
`ModeBasis.rotated`, `moments` and `solid.mode_basis.mode_moments` (§3.11).
`thin_walled.gbt_taper.TaperedCrossSectionModes` and
`SectionAnalysis.from_thin_walled(gbt_neighbours=, gbt_step=)` (§3.12).
`thin_walled.warping_lag.WarpingLag` (§3.15). `gbt_alignment.metric_turn`, `align_gbt_pair`, `TaperedCrossSectionModes.ends` and
`SectionAnalysis.gbt_ends` (§3.17). `cross_section_modes.free_planes` (§3.18).

## 6. Limits

- Linear static. A tapered beam is handled one station at a time, to first order in the
  taper through the matrices' rates (§3.8, §3.9), and the beam itself is 1d-fem's. Solid
  GBT matrices of curved and twisted sections are refused: GBT's kinematics over-stiffen a
  curved beam's distortion (§3.10); use a mode basis there.
- Thin-walled sections that change along the beam (§3.12) are first order in the walls' tilt, and only
  the stiffness carries the change: the mass and the geometric and Brazier terms are the prismatic
  station's, and layup derivatives do not see it. The five stations need the same points and walls.
  Where a web starts or stops the modes of the two sides do not match, and the shared amplitudes
  approximate the joint.
- With `junctions="faces"` a web that passes upright along the beam changes sides at its foot, and the
  modes of the two elements there do not match (cosines down to 0.3): the twist of such a beam is 3 to 5 %
  too small (section 7).
- A distortion's own membrane does not shear. On a beam a few flanges long under a torque the section then distorts too much near the clamp: 12 % on a 0.6 m channel with a 0.12 m web, 0.10 m flanges and 2 mm walls, and
  60 % with 0.14 m flanges and 4 mm walls, where the distortion is a small difference. At 1.2 m both are within 2 % (`benchmarks/gbt_channel_distortion`).
- An L, T or X, whose walls warp through their thickness only, does not feel a clamp (§3.15).
- **An open section that hardly warps, with angled plies and a tip free to warp, twists too little under a torque at that tip.** The free end releases the wall moments of the uniform beam, which twists it further. In this rule the
  stress of a uniform beam does no work on a lag, so a free end cannot add twist. On a 2 m L with legs of 0.4 m, plies at 20° and 10° and a 10 mm lip the twist is 0.76 of a folded-plate model's with a free tip (0.25.0: 0.98) and 0.98 with a
  held one (0.98). A plain L with 20° and −10° gives 0.81 (1.40). It is an end effect: the missing twist is about the same at 1 m and at 8 m, where the ratio is 0.93. A tip without a torque hardly shows it.
- An open section with a very small lip twists too much when it is clamped: 1.24 of the plates' with a 1 mm lip on an L of 0° plies (0.25.0: 1.12), 1.09 with 3 mm, 1.03 with 10 mm.
- Beams that change fast along their length need short elements: with 24, 48 and 96 elements the twist of `benchmarks/gbt_changing_tube`'s transition, on 20 walls and four modes, is 0.953, 0.973 and 0.983 of the shell's.
- A layup with a symmetry, such as balanced walls or all plies at 0° or 90°, has a field fewer than after a small turn that breaks it. The angle derivative there lacks that field's part and warns (D6 GB-027).
- With `junctions="faces"` (§3.13) the layup derivatives of the GBT matrices are refused for now.
- The distortional modes are made free of work with the classical Saint-Venant shear
  flows, not with the coupled ones of R2; for strongly unbalanced walls the split
  between twist and distortion is approximate, while the energy is exact.
- Loads and supports must sit at element ends (or warping mid-points); put them in
  `z_nodes`.
- Mindlin walls (§3.5) shear in ring bending only. A corner where two sandwich walls
  meet stays a rigid joint at the mid-lines, so the core's own flexibility there is left
  out: on example 40's sandwich box the lowest distortion mode stays 7 to 81 % stiff,
  against 4 % on a sandwich ring with no corners. Layup derivatives of Mindlin modes
  come from `gbt_section_derivative` ([R8](R8_layup_derivatives.md) section 3.19).
- Where a web starts or ends the modes of the two elements do not span each other, and no turn
  joins them (§3.17): the warning "GBT bases do not continue" stays there however short the elements
  are. Put a node at the web's end, and short elements beyond a web that ends before the tip.
- Two elements drawn on different walls are joined by the moments of their fields (§3.17), which
  tell fewer fields apart than the walls' points do. With two strips per wall (`n_sub`; the default is one) the
  first three modes of a two-cell box are joined at a match of 0.9997 and six at 0.90; four strips
  give 0.9995 with six. Keep more strips per wall where many modes are kept.
- The beam's twist unknown is not the section's mean turn where the section distorts: the modes
  carry a share of the turn. Compare with a shell model by a rigid fit to the wall points of both.
- With `junctions="points"` the walls run on to the section points, so other lines are also another body: the
  modes of thick walls still differ by that.
- The mass and the geometric terms take the in-plane motion of a wall's line (§3.18), not of its laminate.

## 7. Verification

`tests/test_torsion.py`: the distortional modes are work-free with the shear flows; with
a rigid section GBT reproduces Benscoter; GBT against shell models of clamped boxes
under a tip torque and a web force couple; extensible walls; a wall offset entering the
wall stiffness. `tests/test_coupled_torsion.py`: the classical modes use the coupled
warping. Examples [01](../../examples/01_box_spar_torsion/),
[02](../../examples/02_blade_torsion_hierarchy/),
[04](../../examples/04_box_spar_bending_axial/) and
[05](../../examples/05_blade_bending_axial_hierarchy/) check each layer of §3.4 against
shell models. `tests/test_mindlin_walls.py` checks §3.5: one frame element against the
closed-form Timoshenko beam stiffness, the Kirchhoff limit, a rigid rotation that does
not shear, and a foam-cored ring against the solid section (within 5 % where Kirchhoff
walls are 40 % to 3.4 times stiff); [example 40](../../examples/40_thin_walled_range_of_use/)
measures cored boxes and rings.
`tests/test_solid_mode_basis.py` checks §3.6: the classical stiffness from uniform states
to round-off (isotropic and bend-twist coupled boxes), the beam's rigid motions free of
energy, the twelve central roots of the beam basis, mass orthonormality, support rows, the
map to B and the pretwist coupling, for all three bases. `tests/test_spectral_mode_basis.py`
checks that every kept $\lambda$, $-\lambda$ and their conjugates are roots of the projected
equation, that they are the section's spectrum, and the labels and partners;
[example 51](../../examples/51_spectral_mode_basis/) matches the beam's roots with the exact
spectrum on an I-section and two boxes (1e-5 with six modes kept).
`tests/test_mode_basis_alignment.py` checks §3.11: a turned basis keeps every energy,
displacement, Brazier and support term; alignment undoes any orthogonal scramble of the
non-rigid fields to $10^{-6}$ (from the moments; the rigid couplings pin a beam basis
only); and on two neighbouring boxes 3 % apart, with one basis scrambled, every aligned
field continues the other's node by node (cosine above 0.99), in the engine frame and
through the section contract in B.

`tests/test_mode_basis_translations.py` checks the translations of §3.7 on every matrix and vector over
$[\mathbf q'; \mathbf q]$ and their layup derivatives, for solid sections (straight, tapered, curved and
twisted) and walls, and the tip of a 400 m cantilever against the section's flexibility ($10^{-4}$).

`tests/test_gbt_taper.py` checks §3.12: equal stations give the prismatic stiffness; the beam
strains' share on a box that tapers in depth, in closed form, and none from points that slide along their
walls; a torque loads a tapered box's distortion, with the taper's sign; and a circle that turns into an
ellipse against its shell model. `benchmarks/gbt_changing_tube` has three such tubes. Beam over shell at
the tip in flap, edge and twist: 0.71, 0.84 and 0.70 with rigid sections on the steepest one, 0.99, 0.94 and
0.97 with six modes on changing sections; on the two gentler ones all are within 2.5 %. For walls that end
at each other's faces (§3.13): equal stations give the prismatic stiffness; five stations whose webs pass
through upright take one set of joints; and a clamped box with 70 mm caps, described with the caps' lines on
their outer faces and through their middle, deflects the same within 0.2 % in flap and edge, with the same
effect of the taper on all three tip results within 0.6 % (1.2 % where webs pass upright).

`tests/test_gbt_alignment.py` checks §3.17: the turn is the exact change of basis where two sets of fields span
one space; at every node of a tapered laminated two-cell box the two elements hold one field, walked either way; and
neither the elements nor the stations inside them depend on the bases their sections came with.

`tests/test_warping_lag.py` checks §3.15 on random sections of nine outlines with isotropic, off-axis, unsymmetric and balanced walls. Equations: a uniform beam has the $6 \times 6$ and does no work on a
lag ($10^{-7}$), no negative energy, the axes ($10^{-5}$) and the reference lines ($10^{-6}$ with two walls at a joint, 2 % where a web meets a cap) do not matter, equal stations give the straight section, a taper that is only
points sliding along walls changes nothing, and a leg bent by a thousandth of its length does what a straight leg does. A thin I-beam twists as Benscoter's (4e-5 off without the walls' bending). Code to code: clamped channels of 1.2 m distort as folded plates within 2 %, with Poisson's ratio and without, with a rigid tip and one that warps (`benchmarks/gbt_channel_distortion`); a box of 6 mm and 12 mm unsymmetric walls has the 2D section's slowest rate within 4 %, and
clamped channels of 2 m, straight and with flanges that shrink by 0.3 per metre, follow a 3D body with 16 elements:

| Beam over body | $V_y$ | $V_z$ | Torque |
|---|---:|---:|---:|
| straight channel | 0.974 | 0.983 | 0.971 |
| both sides shrink by 0.25 per metre | 0.966 | 0.990 | 0.971 |
| the flanges shrink by 0.3 per metre | 0.965 | 0.991 | 0.974 |

`tests/test_gbt_shear_reach.py` checks §3.14: on a box with thick caps on, inside and outside their
lines, the GBT section condensed to six strains is the section's $6 \times 6$ within 0.5 % (1.22 and 1.54
times it in shear from fields on the lines alone, for caps half and one thickness inside), and
the layup derivatives against rebuilt sections.

Four clamped 12 m boxes with 70 mm caps
and a rigid plate at the tip were solved in CalculiX (C3D20R). Beam over solid with `junctions="faces"`, three modes and 16 elements,
the caps' lines on their outer faces / through their middle. The beams are those of release 0.23.0, which bent the walls where the twist rate changes in another way; they have not been run again with (R5.19):

| Box | Flap | Edge | Twist | Twist without the walls' bending |
|---|---:|---:|---:|---:|
| constant | 1.000 / 1.000 | 1.000 / 1.000 | 1.004 / 0.987 | 1.043 / 0.991 |
| tapered in depth and width | 0.994 / 0.995 | 1.000 / 1.000 | 0.998 / 0.986 | 1.040 / 0.992 |
| webs that lean less along the beam (coarse solid) | 0.998 / 0.998 | 1.000 / 1.000 | 0.989 / 0.977 | 1.029 / 0.981 |
| tapered in depth, webs that pass upright | 0.992 / 0.992 | 1.000 / 0.999 | 0.968 / 0.951 | 1.004 / 0.956 |

`tests/test_mode_basis_rebuilt.py` checks §3.16: rigid motions of the beam free of energy,
stress and thermal work ($10^{-10}$; straight, and curved and twisted, the three kinds); the
cantilever of its table; the fields' rate against a difference of aligned neighbours; the
stiffness, thermal load vector and geometric tensor against integrals of the recovered
stresses; and the contract in frame B.

The measured errors are tabulated in [V4](../v/V4_shell_models.md).

## 8. References

{cite:t}`schardt1994`; {cite:t}`silvestre2002`.
