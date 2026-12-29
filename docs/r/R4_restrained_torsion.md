# R4 · Restrained torsion: Benscoter and Vlasov

## 1. Problem

Saint-Venant torsion ([R1](R1_thin_wall.md), [R2](R2_coupled_thin_walled.md)) lets
the section warp freely, so the twist rate is $T/GJ$ everywhere. At a clamped root,
a stiff rib or a change of section the warping is stopped; axial warping stresses
build up, described by the bimoment, and the torque is shared between the
Saint-Venant shear flows and a warping torque. This document derives the section
stiffness that carries the warping as a degree of freedom, the $7 \times 7$
Timoshenko–Vlasov and $8 \times 8$ Benscoter matrices, and the prismatic beam
`RestrainedTorsionBeam` that the examples use to check them.

## 2. Definitions and assumptions

1. **Warping function.** $\omega(s)$ is the torsional warping of R2 per unit twist rate,
   about the shear centre and orthogonal to extension and bending (§3.8 of R2).
2. **Warping amplitude.** In Benscoter's theory {cite:p}`benscoter1954` the warping
   is $w(s, x) = -\omega(s)\,\varphi(x)$ with an amplitude $\varphi$ of its own. In
   Vlasov's theory {cite:p}`vlasov1961` $\varphi = \theta'$, the twist rate.
3. **Section quantities.** $GJ$ (or $GJ_{\text{free}} = 1/C_{s,55}$, the other forces
   zero), $E\Gamma$ (R2.14) and the warping shear stiffness $S$ (§3.1).
4. **Assumption A1.** The warping shape $\omega$ does not change along the beam: only
   its amplitude does.
5. **Assumption A2 (the beam check).** `RestrainedTorsionBeam` is prismatic, and its
   only degrees of freedom are the twist $\theta$ and the warping amplitude $\varphi$; the
   extension, bending and shear strains are free (`other_strains="free"`, $GJ_{\text{free}}$)
   or held (`"held"`, $GJ$).

## 3. Derivation

### 3.1 Benscoter section stiffness

Add to the Saint-Venant warping of the six strains the torsional warping times the
deviation $d = \varphi - \phi$ of the amplitude from the twist rate. (The section analysis writes this
warping as $+\omega\varphi$ with its own $\omega$, the negative of Benscoter's; the two
describe the same field, and the beam of §3.3 uses Benscoter's sign.) By (R2.5) the
deviation shears the walls and its gradient stretches them:

\begin{equation*}
\Delta\gamma_{xs} = \partial_s\omega\;d,
\qquad
\Delta\kappa_{xs} = -d,
\qquad
\Delta\varepsilon_{xx} = \omega\;\varphi' ,
\qquad
\Delta\kappa_{xx} = \omega_{,n}\;\varphi' ,
\qquad
\omega_{,n} = -r_n .
\tag{R4.1}
\end{equation*}

The secondary warping $\omega_{,n}$ gives the last: a wall's normals stay normal, so the warping at a distance $n$
from the reference line is $\omega + n\,\omega_{,n}$, with $r_n$ the tangential distance from the shear
centre. It gives the second too. Along a wall $r_n$ grows by one per unit length, so
$\partial_s(\omega - n\,r_n) = \partial_s\omega - n$, and $d$ shears a layer at the distance $n$ from the line by that much. Only
with this term does $S$ not depend on where a wall's reference line is drawn: moving the line by $e$ moves
$\partial_s\omega$ by $e$. In a thin centred wall it adds $\int D_{66}\,ds$ to $S$, a quarter of the walls'
own part of $GJ$.

On a curve the slope changes less. Take the layer whose shear flow does not twist the wall, at $e = k_{\gamma\kappa}/k_{\gamma\gamma}$ from the line, from the entries of the wall law for
$\gamma_{xs}$ and $\kappa_{xs}$. It is the mid-plane of a symmetric laminate, wherever the line is.
Let $R$ be its radius and $h$ the distance of its tangent from the shear centre. $r_n$ grows along it by $1 - h/R$ per unit length, and layers beside it
are longer or shorter by $n/R$, which takes $\partial_s\omega/R$ off. Together

$$
\Delta\kappa_{xs} = -\,(1 - \gamma_1/R)\,d , \qquad \gamma_1 = h + \partial_s\omega ,
\tag{R4.1a}
$$

with $\gamma_1$ the shear of the layer in a unit Saint-Venant twist, which is that of the line less $2e$. The term is a twist about the layer, so with a line elsewhere it
shears the line by $e\,\gamma_1/R$ less than a straight wall's would. A round tube has $\gamma_1 = R$ and does not warp at all;
a slit one has $\gamma_1 = 0$ and twists as a strip. A curve is drawn here as straight walls: where two of them carry on, within 30° of a straight line,
the turn between them is that of two chords $a$ and $b$ of an arc, $(a + b)/2R$, and each end of a wall gives half of its $1/R$. Pieces in
line count as one wall, and walls under a thousandth of the length of one beside them as a point. From 45° the walls meet at a corner and are straight, and in between
the part of the turn that counts falls in proportion, so that $S$ does not jump as a section changes shape. An ellipse of half axes 1 and
0.95 m with a 0.1 m wall has $S$ within 2 % of the 2D section's this way; as straight walls it would be 3.6 times too stiff. In 12 pieces or more $S$ is within
8 % of its value for a fine curve, in 10 it is 1.4 times as large and in 8 more than three times: draw a near-round tube in 16 pieces or more.

The layer has to close as well as the line does. A unit $d$ shears it by $e$ less than the line. Where walls meet they warp together at the point they are drawn to, so of that
$-e$ only what is the slope of some warping field can stay. With walls run to the section points a layer's distance from there is $e$; with `junctions="faces"` the walls end at their
mid-planes, and it is $\hat e = e - o$ with the laminate's offset $o$, which is zero for a symmetric laminate. A warping field $w$ takes off what does not close,

$$
\int k_{\gamma\gamma}\,(\hat e + \partial_s w)\,\partial_s\delta w\,ds = 0 \quad\text{for all } \delta w ,
\tag{R4.1c}
$$

and $\gamma_1$ is replaced by $\gamma_1 + \hat e + \partial_s w$ in the shear that $d$ gives the layer and in (R4.1a). A free wall takes up all of it, $\partial_s w = -\hat e$, and nothing changes. In one cell with
the same laminate all round $\partial_s w = 0$: the layer is sheared as the line is, and closes. In a box with thick caps between webs on their lines it is between the two.

What stays with walls run to the section points is the error in their length and in the area they enclose, as in the $6\times6$: $S$ is off by about the offset over the radius or the depth, as it was before the twist
was counted. For ellipses of half axes 0.5 and 0.25 m with the material 5 or 10 mm to one side of the line it is 2.4 and 4.8 %, against the same section on its mid-line. For near-round tubes of half axes 0.5
and 0.475 m with 20 mm walls it is 2 %, in 8 pieces too. With `"faces"` it is 0.1 % or less on all of them.

With the wall strains per unit strain $\mathbf{G} = [\boldsymbol\Phi\mathbf{K},\ \partial_s\omega\,\mathbf{e}_{\gamma} - (1-\gamma_1/R)\,\mathbf{e}_{\kappa_{xs}},\ \omega\,\mathbf{e}_{\varepsilon} + \omega_{,n}\,\mathbf{e}_{\kappa}]$
for the eight strains $[\boldsymbol\psi, d, \varphi']$ (on a curve $\mathbf e_\gamma$ takes the shears above too), the section stiffness is

\begin{equation*}
\mathbf{K}_8 = \int\mathbf{G}^\top\mathbf{k}_c\,\mathbf{G}\,ds,
\qquad
S = K_{8,66},
\qquad
E\Gamma = K_{8,77} .
\tag{R4.2}
\end{equation*}

In the block of $d$ with the six beam strains the term $\Delta\kappa_{xs}$ is left out. The secondary warping also shears a wall
through its thickness, by $\gamma_{xn} = -r_n\,d$, which the wall's law does not hold (§5). The Saint-Venant stress is in
equilibrium and does no work on the two together, as in the 2D section, so its work on $\Delta\kappa_{xs}$ alone would be a false one.

**Couplings with the beam strains.** The walls' bending moments do work on the warping through their thickness, too. Where walls
end at each other's faces, an end hangs from its joint by a rigid arm free of shear, and $\omega$ and
$\partial_s\omega$ hold the arm's warping (R2 §3.11). The arm takes the wall's shear flow on, so the work of the beam strains' own
stress on $d$ is not the walls' alone. It follows from equilibrium: a stress does work on a warping as fast as its axial part
grows along the beam, which is that of the moments $M_y' = V_z$ and $M_z' = -V_y$. With $\mathbf c$ the couplings
$\mathbf K_{8,7}$ of $\varphi'$ with the six strains and $\mathbf T$ the matrix that takes the forces to those rates,

$$
\mathbf K_{8,6} = \mathbf c\,\mathbf K^{-1}\,\mathbf T\,\mathbf K .
\tag{R4.1b}
$$

It is zero without coupling of stretch and shear, and agrees with the 2D section with it (bug log GB-017).

$E\Gamma$ is (R2.14). With the axial entries $A$, $B$, $D$ of an uncoupled wall it is
$\int (A\,\omega^2 - 2B\,\omega r_n + D\,r_n^2)\,ds$. In a centred thin wall the last two terms are
negligible; where the laminate sits off its line $B$ and $D$ carry the offset, and on a box with 70 mm
caps inside their lines $\int A\,\omega^2 ds$ alone is 0.60 of the solid section's $E\Gamma$ (D6 GB-011).
The warping inertia $\int\rho\,\omega^2 dA$ takes the same linear warping through the wall.

The leading $6 \times 6$ block is $\mathbf{K}$. $S$ is the stiffness of the warping
deviation in shear; for uncoupled thin walls it is $I_p^G - J_m$ of (R1.12), plus $\int (1-\gamma_1/R)^2 D_{66}\,ds$. The
`ThinWalledSection` reports $S$ as `S_warping`, and $I_p = S + J_m$ as `Ip`.

### 3.2 Timoshenko–Vlasov stiffness

In Vlasov's limit $d = 0$, and the seventh strain is $\varphi' = \theta''$, whose force is
the bimoment. Keeping row and column 7 of (R4.2) and dropping 6 gives

\begin{equation*}
\mathbf{K}_7 =
\begin{bmatrix} \mathbf{K} & \mathbf{c} \\ \mathbf{c}^\top & E\Gamma \end{bmatrix},
\tag{R4.3}
\end{equation*}

where $\mathbf{c}$ is the coupling of the warping gradient with the six strains. It is zero
for balanced, symmetric walls, because $\omega$ is orthogonal to extension and bending.
$E\Gamma$ in (R4.3) is (R2.14), which includes the secondary warping. In B the seventh
entry changes sign with the other axial quantities (R0.5).

### 3.3 Energy of the torsion beam

For an uncoupled section the energy per unit length of the torsion fields is

\begin{equation*}
U = \frac12\int_0^L \left[ GJ\,\theta'^2 + S\,(\theta' - \varphi)^2 + E\Gamma\,\varphi'^2 \right] dx .
\tag{R4.4}
\end{equation*}

The stress resultants are the Saint-Venant torque, the warping torque and the bimoment:

\begin{equation*}
T_{sv} = GJ\,\theta',
\qquad
T_w = S\,(\theta' - \varphi) = B',
\qquad
B = -E\Gamma\,\varphi' .
\tag{R4.5}
\end{equation*}

The axial warping stress resultant is $N_{xx}(s) = B\,Et(s)\,\omega(s)/E\Gamma$.

### 3.4 Equilibrium

Varying $\theta$ under a tip torque $T$ gives $GJ\theta' + S(\theta' - \varphi) = T$, so

\begin{equation*}
\theta' = \frac{T + S\varphi}{GJ + S} .
\tag{R4.6}
\end{equation*}

Varying $\varphi$ gives $S(\varphi - \theta') - E\Gamma\varphi'' = 0$. Substituting (R4.6),

\begin{equation*}
E\Gamma\,\varphi'' - \frac{S\,GJ}{GJ + S}\,\varphi = -\frac{S\,T}{GJ + S},
\qquad
k^2 = \frac{S\,GJ}{E\Gamma\,(GJ + S)},
\tag{R4.7}
\end{equation*}

the decay rate of (R1.13). Its particular solution is the Saint-Venant rate $\varphi = T/GJ$.

### 3.5 Cantilever under a tip torque

Clamped at $x = 0$ ($\theta = \varphi = 0$) with the tip either free to warp ($B = 0$, so
$\varphi' = 0$ at $x = L$) or restrained by a rib ($\varphi = 0$ at $x = L$), the solution of
(R4.7) is

\begin{equation*}
\varphi = \frac{T}{GJ}\,f(x),
\qquad
f = 1 - \frac{\cosh k(x - c)}{\cosh kc},
\qquad
c = L \text{ (free tip)},\quad c = \tfrac{L}{2} \text{ (restrained tip)} .
\tag{R4.8}
\end{equation*}

With $\rho = S/(GJ + S)$, (R4.6) and integration give the twist rate and twist

\begin{equation*}
\theta' = \frac{T}{GJ}\left(1 - \rho + \rho f\right),
\qquad
\theta = \frac{T}{GJ}\left[(1 - \rho)\,x + \rho\left(x - \frac{1}{k}\left(\frac{\sinh k(x - c)}{\cosh kc} + \tanh kc\right)\right)\right],
\tag{R4.9}
\end{equation*}

and the bimoment and warping torque follow from (R4.5) as
$B = -E\Gamma\,\frac{T}{GJ}\,f'$ and $T_w = -E\Gamma\,\frac{T}{GJ}\,f''$.
Vlasov's theory is $\rho = 1$.

### 3.6 Limits of the theory

- $S \to \infty$: $\rho \to 1$, $k^2 \to GJ/E\Gamma$ and $\varphi \to \theta'$ (Vlasov).
- $E\Gamma \to 0$ or warping free everywhere: $\theta' = T/GJ$ (Saint-Venant).
- A closed section has a large $GJ$, so $1/k$ is of the order of the section size and the
  restraint changes the tip twist little; an open section has $1/k$ of the order of the
  span, and the restraint stiffens it strongly.

## 4. Algorithm

`cantilever_tip_torque` evaluates (R4.8) and (R4.9) with the hyperbolic functions
written as decaying exponentials, so that large $kL$ does not overflow. `solve` discretises
(R4.4) with cubic Lagrange elements for $\theta$ and quadratic ones for $\varphi$, so $\theta'$ and $\varphi$
are of the same degree and the shear term does not lock; it integrates each element with
4-point Gauss, grades the elements towards both ends where the warping boundary layers
sit, and applies supports as $(\theta, \varphi)$ fixed at the nearest element end.

Vlasov's theory imposes $\varphi = \theta'$ exactly, with a Lagrange multiplier
$\lambda(z)$ in place of the shear term:

$$\Pi = \tfrac12 \int_0^L \left( GJ\,\theta'^2 + E\Gamma\,\varphi'^2 \right) dz
+ \int_0^L \lambda\,(\theta' - \varphi)\,dz - W. \tag{R4.10}$$

$\lambda$ is quadratic in each element and discontinuous between them. In each element
$\theta' - \varphi$ is a quadratic too, so the constraint holds pointwise, not only on
average. Stationarity in $\theta$ gives $GJ\,\theta' + \lambda = T$, so $\lambda$ is the
warping torque $T_w$, and the computed torque balances the load to round-off. The
solver forms the symmetric saddle-point system once and solves it directly. An
earlier version used a penalty, $S = 10^6\,GJ\max(1, E\Gamma/(GJ L^2))$, which added
round-off of about $10^{-5}$ to the twist on the default mesh, worse on finer meshes
([GB-002](../d/D6_bug_log.md#gb-002)).

## 5. Implementation

`thin_walled.ThinWalledSectionAnalysis.benscoter_stiffness` (R4.2) and
`warping_constant` (R2.14); `ThinWalledSection.vlasov_stiffness` (R4.3),
`S_warping`, `Ip`, `benscoter_mu`, `decay_length`; `RestrainedTorsionBeam` (`k`, `rho`,
`cantilever_tip_torque`, `saint_venant`, `solve`) and `TorsionResponse`. The solid
section has the same `benscoter_stiffness`, with all three warping components and an
in-plane relaxation of the stretched warping.

Through a thin wall the solid section's torsional warping also varies linearly, with
$\partial\omega/\partial n = -r_t$ (secondary warping, $r_t$ the tangential distance from
the shear centre). The wall's normals stay normal, so in restrained warping that part follows
the twist rate $\theta'$, not the warping amplitude $\varphi$, and the deviation $d$ does not
strain the wall in through-thickness shear. In an element of a wall (`SectionMesh.stations`)
the strain of $d$ therefore keeps $\gamma_{xs}$ and leaves out $\gamma_{xn}$, so $S$ is the
shear stiffness of the primary warping, as in (R4.2). Keeping $\gamma_{xn} = -r_t\,d$ would
add $G t \oint r_t^2\,ds$ to $S$: 5.5 times the thin-walled $S$ on a thin box (GB-003). A
mesh with no wall stations (Gmsh, `structured_mesh`) keeps the whole strain, which is right
for a thick solid section, whose through-thickness warping has no normal to hold it.

On a section solved with `taper_rates` ([R9](R9_pretwist_taper.md) section 3.5) the
Benscoter section is the prismatic station's restrained warping with the tapered
$6\times6$ in its leading block, as `SectionAnalysis.with_taper` gives it. The stresses
of Benscoter strains (`point_stresses(benscoter=)`, `stress_at`) follow it. The six beam
strains give the tapered Saint-Venant state of the section forces $\mathbf K\boldsymbol\psi$.
$d$ and $\varphi'$ give the station's warping strains at the same material point, before
the fibre tilt and the warping drift. Both go through the point's own (tilted) material
stiffness. With a material the tilt leaves alone, the warping stresses do the work of the
station's block $\mathbf K_{8}[6{:},6{:}]$ to round-off (`tests/test_benscoter_stresses_tapered.py`).
The restrained warping's own taper terms are left out, as in $\mathbf K_8$: it is a
leading-order model in the taper.

## 6. Limits

- A1: a single warping shape. Shear lag and distortion need more shapes (GBT, [R5]).
- The beam check takes the twist as its only displacement. For coupled bending and twist
  along the span use `TimoshenkoBeam` ([R6]) or `GeneralizedBeam` ([R5]); for anything
  more, 1d-fem.
- On a tapered section the restrained warping (its $\mathbf K_8$ blocks and their stresses)
  is the prismatic station's: leading order in the taper (§5).
- The secondary (through-thickness) warping follows the twist rate $\theta'$, but $\mathbf{K}_8$ lets it
  follow the warping amplitude $\varphi$ with the primary one, as the solid section does. The two are the
  same in Vlasov's limit ($d = 0$).
- On a mesh of thin walls without wall stations the solid section's $S$ includes the
  secondary warping's through-thickness shear (§5); mesh the walls with
  `SectionMesh.from_thin_walled` or `section_mesh_from_cut`.

## 7. Verification

`tests/test_torsion.py`: the finite-element solution against the closed form (R4.8)
(`test_restrained_torsion_closed_form_and_fe`), and Benscoter's warping function, EΓ
and $I_p^G$ of an isotropic box and of open sections against closed forms; `tests/test_coupled_torsion.py`: $GJ$ against
$GJ_{\text{free}}$ for coupled walls. [Example 01](../../examples/01_box_spar_torsion/) checks
twist, bimoment and warping stress against shell models, and
[example 10](../../examples/10_coupled_torsion/) restrained warping at a clamp.
[Example 08](../../examples/08_isotropic_sections/) checks the solid section's $S$ and decay
length $\sqrt{E\Gamma/S}$ on a thin box meshed wall by wall against the thin-walled engine
(within 2.5 to 6 % and 1 %, the gap growing with the wall thickness as $E\Gamma$'s does), and
the same mesh without walls against $S + G t \oint r_t^2\,ds$;
`tests/test_solid_benscoter.py` checks the same on a box and an I-section.

`tests/test_thin_walled_junctions.py` checks $K_{8,77}$ and the warping inertia of boxes whose caps sit
inside their reference lines against the solid section
(`test_the_benscoter_warping_of_caps_off_their_lines_is_the_solid_sections`), $S$ the same way
(`test_the_warping_shear_of_caps_off_their_lines_is_the_solid_sections`, `test_the_warping_shear_of_a_curved_wall_in_straight_pieces`), and that a box has one $\mathbf K_8$
wherever its lines are drawn (`test_the_warping_stiffness_does_not_depend_on_where_the_lines_are`).

The measured errors are tabulated in [V4](../v/V4_shell_models.md).

## 8. References

{cite:t}`benscoter1954`; {cite:t}`vlasov1961`.
