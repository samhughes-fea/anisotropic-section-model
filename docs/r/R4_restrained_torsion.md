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
\Delta\gamma_{xs} = \partial_s v\;d,
\qquad
\Delta\varepsilon_{xx} = \omega\;\varphi' ,
\qquad
\Delta\kappa_{xx} = \omega_{,n}\;\varphi' ,
\qquad
\omega_{,n} = -r_n .
\tag{R4.1}
\end{equation*}

The last is the secondary warping: a wall's normals stay normal, so the warping at a distance $n$
from the reference line is $\omega + n\,\omega_{,n}$, with $r_n$ the tangential distance from the shear
centre.

**What can deviate.** The normals of the walls turn because the section twists, so the secondary warping follows the twist
rate and not the warping amplitude; so does the warping of the rigid arms that wall ends hang from (R2 §3.11). The amplitude
carries the rest, $v$, which is constant through each wall. The warping of a unit twist rate is split as

$$
\omega + n\,\omega_{,n} = v + (\omega + n\,\omega_{,n} - v),
\qquad
v = \omega + A,
\tag{R4.1a}
$$

and only $v$ shears the walls when the amplitude deviates, by $\partial_s v$ at every height and with no twist $\Delta\kappa_{xs}$.
$A(s)$ is a field on the section's own warping unknowns, so that $v$ is continuous where walls meet. It takes the slope of $v$ as near as it can to that of the
walls' layers, the ones a shear flow does not twist, at $e = B_{66}/A_{66}$ from the line, whose warping slopes by $e$ less than the line's:

$$
\min_A \int A_{66}\,\Big(\partial_s A - a + \frac{B_{66}}{A_{66}}\Big)^2 ds ,
\tag{R4.1c}
$$

with $a$ the shear that the rigid arms make per unit twist rate and, for a buried web end, its slip in place of the bracket. The
planes that are taken off $\omega$ get the same treatment, so that $v$ does not depend on the axes. $A = 0$ where all laminates are symmetric
about their lines and the walls run to the section points. On a closed cell with one laminate all round it shears nothing, as the $e$ of equal walls cannot close.
In a box with thick caps inside their lines and centred webs it does: with the line's $\partial_s\omega$ in place of
$\partial_s v$, $S$ was 25 % too small with 70 mm caps (D6 GB-015).

Where two skins touch at a trailing edge, the lines across them (R1 section 3.10) take no part in $d$ either. They run through the thickness of the two
walls, and the shear through a wall follows the twist rate like its secondary warping. They act through $\omega$ and the $6\times6$. Counted as a shear of $v$, they
would make $S$ 1.5 to 4 times that of the 2D section, which leaves out the same shear. Without them $S$ is 1 to 19 % below it on four aerofoil sections, and 15 to 37 % below it if the skins do not touch in the model.

With the wall strains per unit strain $\mathbf{G} = [\boldsymbol\Phi\mathbf{K},\ \partial_s v\,\mathbf{e}_{\gamma},\ \omega\,\mathbf{e}_{\varepsilon} + \omega_{,n}\,\mathbf{e}_{\kappa}]$
for the eight strains $[\boldsymbol\psi, d, \varphi']$, the section stiffness is

\begin{equation*}
\mathbf{K}_8 = \int\mathbf{G}^\top\mathbf{k}_c\,\mathbf{G}\,ds,
\qquad
S = K_{8,66},
\qquad
E\Gamma = K_{8,77} .
\tag{R4.2}
\end{equation*}

The couplings of $d$ with the six beam strains are not summed over the walls. $\varphi'$ carries the whole warping, so a uniform beam that is free to warp has
$d = 0$, and with it the $6\times6$, only if the beam strains' own stress does work on $d$ as fast as its axial part grows along the
beam. That growth is that of the moments $M_y' = V_z$ and $M_z' = -V_y$. With $\mathbf c$ the couplings
$\mathbf K_{8,7}$ of $\varphi'$ with the six strains and $\mathbf T$ the matrix that takes the forces to those rates,

$$
\mathbf K_{8,6} = \mathbf c\,\mathbf K^{-1}\,\mathbf T\,\mathbf K .
\tag{R4.1b}
$$

It is zero without coupling of stretch and shear, and agrees with the 2D section with it (D6 GB-017). The sum over the walls
leaves out the work of their bending moments and of the flow over the rigid arms.

On sections that hardly warp, strips from one point for example, these couplings can ask for more than $S$ allows, and $\mathbf K_8$ would be indefinite.
The walls' sum $\mathbf s$ cannot, being a sum of squares with $S$. So the couplings go from $\mathbf s$ towards (R4.1b), $\mathbf s + \lambda\,\boldsymbol\Delta$, all the
way ($\lambda = 1$) unless less than half of the energy would be left that $\mathbf s$ leaves to $d$ with the other strains free, and as far as that half if so.
Half is a choice; any share between nothing and all keeps $\mathbf K_8$ positive. A uniform beam that is free to warp then still has a small false $d$ on such a section.

$E\Gamma$ is (R2.14). With the axial entries $A$, $B$, $D$ of an uncoupled wall it is
$\int (A\,\omega^2 - 2B\,\omega r_n + D\,r_n^2)\,ds$. In a centred thin wall the last two terms are
negligible; where the laminate sits off its line $B$ and $D$ carry the offset, and on a box with 70 mm
caps inside their lines $\int A\,\omega^2 ds$ alone is 0.60 of the solid section's $E\Gamma$ (D6 GB-011).
The warping inertia $\int\rho\,\omega^2 dA$ takes the same linear warping through the wall.

The leading $6 \times 6$ block is $\mathbf{K}$. $S$ is the stiffness of the warping
deviation in shear; for uncoupled walls it is $I_p^G - J_m$ of (R1.12). The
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
- The secondary (through-thickness) warping follows the twist rate $\theta'$, but $\mathbf{K}_8$ lets its
  stretch follow the gradient $\varphi'$ of the warping amplitude with the primary one, as the solid section does. The two are the
  same in Vlasov's limit ($d = 0$).
- The 2D section also counts the twist of the walls that $d$ makes, $\int D_{66}\,ds$ in a thin centred wall. It is not in the thin-walled $S$, which
  is 0.5 to 3 % below a conforming 2D mesh on thin and sandwich boxes, 7 % on one with 30 mm walls and 45 % on one with 30 mm walls of ±45° plies,
  whose $S$ is 5 % of $GJ$. With 30 mm caps on sandwich webs, where $S$ is 8 % of $GJ$, it is about 80 % low.
- With `junctions="faces"` and webs on foam sandwich caps $S$ is about 13 % above the 2D section's, wherever the lines are drawn.
- On an L, T or X, whose walls hardly warp along their lines, that twist of the walls is most of the 2D section's $S$.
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

`tests/test_layer_warping.py` checks $S$ and its couplings of walls off their lines against the 2D section, and one section on two sets of
lines to round-off.
`tests/test_thin_walled_junctions.py` checks $K_{8,77}$ and the warping inertia of boxes whose caps sit
inside their reference lines against the solid section
(`test_the_benscoter_warping_of_caps_off_their_lines_is_the_solid_sections`).

The measured errors are tabulated in [V4](../v/V4_shell_models.md).

## 8. References

{cite:t}`benscoter1954`; {cite:t}`vlasov1961`.
