# R1 · Classical thin-wall theory and closed forms

## 1. Problem

A thin-walled section of laminate walls needs its axial and bending stiffness, its
Saint-Venant torsional stiffness and shear flows, its warping function, shear centre
and warping stiffness. Classical thin-wall theory {cite:p}`vlasov1961,megson2017`
gives each in closed form along the wall midlines. This document derives the form the
package evaluates, which solves the warping of open and multi-cell sections in one
linear system with no cuts or cell loops, and the closed forms of rectangles,
I-sections and channels that the isotropic checks use.

`ThinWalledSection` keeps these values in `section.classical`. Its headline
properties come from the coupled analysis of [R2](R2_coupled_thin_walled.md), which
agrees with this document for balanced, symmetric walls and keeps every coupling of
unbalanced ones. The Saint-Venant shear flow `shear_flow` stays the classical one of
§3.4, because generalised beam theory ([R5]) uses it.

## 2. Definitions and assumptions

1. **Midline.** The section is a set of points $\mathbf{x}_i = (y_i, z_i)$ in the
   engine frame A ([R0](R0_notation.md)) and straight walls between them. Wall $k$
   runs from point $a_k$ to point $b_k$, has length $b_k = |\mathbf{x}_{b} -
   \mathbf{x}_{a}|$ (the context distinguishes it from a point index), unit tangent
   $\mathbf{t}_k$ along its contour coordinate $s$, and laminate normal $\mathbf{n}_k$.
2. **Wall laws.** With $\mathbf{a}$ the inverse of the laminate's $\mathbf{A}$ matrix
   and $\mathbf{f}$ the inverse of its full $6 \times 6$ ABD matrix {cite:p}`jones1999`,
   in the laminate order $[N_{xx}, N_{ss}, N_{xs}, M_{xx}, M_{ss}, M_{xs}]$ with $x$
   along the beam:
   - axial stiffness $E t = 1/a_{11}$ and membrane shear stiffness $G t = 1/a_{33}$ when
     the walls do not bend on their own (`wall_bending="deformable"`, the default, and
     `"restrained"`), or
     $1/f_{11}$ and $1/f_{33}$ when they bend freely (`"free"`);
   - plate bending and twisting stiffness $D_{11} = 1/f_{44}$ and $D_{66} = 1/f_{66}$.
3. **Eccentricity.** A wall lies on its laminate's reference surface. A laminate with
   an offset $e_k$ has its mid-plane at $e_k\mathbf{n}_k$ from the wall; the classical
   axial and bending integrals place the wall's membrane stiffness there.
4. **Assumption A1.** The section is rigid in its own plane; walls carry no hoop
   stress, $N_{ss} = 0$. The coupled analysis drops this assumption too (R2).
5. **Assumption A2.** The shear stress is uniform through a wall's thickness for the
   membrane part, $q = \tau t$, and the walls' own twisting is Kirchhoff plate
   twisting.
6. **Assumption A3.** Walls are balanced and symmetric for the classical values to be
   exact: no extension–shear, bending–twist or membrane–bending coupling. R2 drops
   this assumption.

Integrals along walls of functions linear between the end values $f_a, f_b$ and
$g_a, g_b$ are evaluated exactly:

\begin{equation*}
\int_0^{b} f\,ds = \frac{b}{2}(f_a + f_b),
\qquad
\int_0^{b} f g\,ds = \frac{b}{6}\left(2f_a g_a + f_a g_b + f_b g_a + 2 f_b g_b\right).
\tag{R1.1}
\end{equation*}

## 3. Derivation

### 3.1 Axial stiffness and the tension centre

Under a uniform axial strain $\varepsilon$ each wall carries $N_{xx} = E t\,\varepsilon$,
so the axial stiffness and the tension centre $(y_c, z_c)$ are

\begin{equation*}
EA = \sum_k (Et)_k\,b_k,
\qquad
y_c = \frac{1}{EA}\sum_k (Et)_k \int_k \tilde y\,ds,
\qquad
z_c = \frac{1}{EA}\sum_k (Et)_k \int_k \tilde z\,ds,
\tag{R1.2}
\end{equation*}

where $(\tilde y, \tilde z) = (y, z) + e_k\mathbf{n}_k$ is the wall's mid-plane.

### 3.2 Bending stiffness

With $\bar y = \tilde y - y_c$ and $\bar z = \tilde z - z_c$ measured from the tension
centre, plane sections give $N_{xx} = Et(\varepsilon + \bar z\kappa_y - \bar y\kappa_z)$
by (R0.1), and the bending stiffnesses are the weighted second moments

\begin{equation*}
EI_{yy} = \sum_k (Et)_k \int_k \bar z^2\,ds,
\qquad
EI_{zz} = \sum_k (Et)_k \int_k \bar y^2\,ds,
\qquad
EI_{yz} = \sum_k (Et)_k \int_k \bar y\bar z\,ds,
\tag{R1.3}
\end{equation*}

each evaluated by (R1.1). In B these are `EI_YY` ($\int E X^2$) and `EI_XX` ($\int E Y^2$),
since engine $(y, z)$ are B's $(Y, X)$.

### 3.3 Saint-Venant torsion as an energy minimum

Under a uniform twist rate $\phi$ about the origin, a wall point moves in the plane by
$\phi$ times its position turned through a right angle, so the tangential
displacement rate is $\phi\,r$ with

\begin{equation*}
r = y\,t_z - z\,t_y ,
\tag{R1.4}
\end{equation*}

the perpendicular distance from the origin to the wall line, constant along a straight
wall. The section also warps axially by $-\omega(s)\,\phi$. The membrane shear strain is
then $\gamma_{xs} = \phi\,(r - \mathrm{d}\omega/\mathrm{d}s)$, and the membrane strain
energy per unit length and per unit $\phi^2$ is

\begin{equation*}
U[\omega] = \frac12\sum_k (Gt)_k \int_k \left(r_k - \frac{\mathrm{d}\omega}{\mathrm{d}s}\right)^2 ds .
\tag{R1.5}
\end{equation*}

Saint-Venant's warping is the $\omega$ that minimises (R1.5): it makes the axial
equilibrium $\partial_s N_{xs} = 0$ hold on every wall and the shear flow balance at
every junction. On a straight wall with constant $Gt$ the minimiser is linear along the
wall, so $\omega$ is fully described by its values $\omega_i$ at the section points.
Setting the derivative of (R1.5) with respect to each $\omega_i$ to zero gives the
linear system

\begin{equation*}
\sum_{k \ni i} \frac{(Gt)_k}{b_k}\,(\omega_i - \omega_{j(k)})
= \sum_{k \ni i} \pm (Gt)_k\,r_k ,
\tag{R1.6}
\end{equation*}

where the sums run over the walls $k$ meeting point $i$, $j(k)$ is the wall's other end,
and the sign is $+$ where wall $k$ ends at $i$ and $-$ where it starts there. (R1.6) is a
weighted graph Laplacian. It is singular by one constant, which is fixed by
$\omega_0 = 0$. One solve gives the sectorial coordinate on open branches and the
Bredt–Batho correction in closed cells {cite:p}`megson2017`, for any number of cells.

### 3.4 Shear flow and torsional stiffness

The shear flow per unit twist rate in wall $k$ is

\begin{equation*}
q_k = (Gt)_k\left(r_k - \frac{\omega_{b} - \omega_{a}}{b_k}\right),
\tag{R1.7}
\end{equation*}

constant along the wall and independent of the pole. Its energy gives the membrane
torsional stiffness, and the walls' own Kirchhoff twisting adds the open-wall term.
A twist rate $\phi$ gives a wall twisting curvature $\kappa_{xs} = 2\phi$, whose energy
is $\tfrac12 D_{66}(2\phi)^2$ per unit wall length, so

\begin{equation*}
GJ = \sum_k \frac{q_k^2\,b_k}{(Gt)_k} + \sum_k 4 D_{66,k}\,b_k .
\tag{R1.8}
\end{equation*}

For an isotropic wall $D_{66} = G t^3/12$, and the second sum is the familiar
$\sum G b t^3/3$ of open sections. For a single closed cell (R1.7) reduces to
Bredt–Batho's constant shear flow $q = 2A_e/\oint ds/(Gt)$, with $A_e$ the enclosed area.

### 3.5 Shear centre and the warping function

Moving the pole from the origin to $(y_s, z_s)$ changes $r$ by $-y_s t_z + z_s t_y$, whose
integral along the contour changes the warping by

\begin{equation*}
\omega_{\mathbf{s}} = \omega - y_s\,z + z_s\,y + c .
\tag{R1.9}
\end{equation*}

The shear centre is the pole whose warping does no work with bending: $\int Et\,
\omega_{\mathbf s}\,\bar y\,ds = \int Et\,\omega_{\mathbf s}\,\bar z\,ds = 0$. With
$I_{\omega y} = \int Et\,\omega\,\bar y\,ds$ and $I_{\omega z} = \int Et\,\omega\,\bar z\,ds$,
substituting (R1.9) gives the two linear equations

\begin{equation*}
\begin{bmatrix} -EI_{yz} & EI_{zz} \\ -EI_{yy} & EI_{yz} \end{bmatrix}
\begin{bmatrix} y_s \\ z_s \end{bmatrix}
=
-\begin{bmatrix} I_{\omega y} \\ I_{\omega z} \end{bmatrix},
\tag{R1.10}
\end{equation*}

and the constant $c$ makes $\int Et\,\omega_{\mathbf s}\,ds = 0$, so the warping does no
work with extension either. This normalised $\omega$ is `section.classical["omega"]`.

### 3.6 Warping stiffness

A varying twist rate stretches the walls by $\omega\,\phi'$ (primary warping) and bends
them through their thickness by the tangential distance $r_t$ from the shear centre
(secondary warping). The warping stiffness is

\begin{equation*}
E\Gamma = \sum_k (Et)_k \int_k \omega^2\,ds + \sum_k D_{11,k} \int_k r_t^2\,ds,
\qquad
r_t = (\mathbf{x} - \mathbf{x}_s)\cdot\mathbf{t},
\tag{R1.11}
\end{equation*}

the first sum `EGamma_primary` and the second `EGamma_secondary`. For an isotropic
I-section of flange width $b$, flange thickness $t_f$, web height $h$ and web thickness
$t_w$, (R1.11) gives Vlasov's
$E\left(t_f b^3 h^2/24 + t_f^3 b^3/72 + t_w^3 h^3/144\right)$ {cite:p}`vlasov1961`.

### 3.7 Benscoter's warping shear stiffness

If the warping is fully restrained in shear, the section twists about the shear centre
with no warping, and the membrane shear strain is $\phi\,r_n$ with $r_n$ the distance
from the shear centre to the wall line. Its stiffness is

\begin{equation*}
I_p^{G} = \sum_k (Gt)_k\,b_k\,r_{n,k}^2,
\qquad
S = I_p^{G} - J_m,
\qquad
\mu = \frac{S}{I_p^{G}},
\tag{R1.12}
\end{equation*}

where $J_m$ is the first sum of (R1.8). $S$ is the shear stiffness of the warping in
Benscoter's theory ([R4]), and $\mu$ runs from 0 (an open section, where warping costs no
shear) to 1 (Vlasov's limit). $I_p^{G}$ is a stiffness, in N m², not the polar second
moment of area. The decay length of restrained warping is $1/k$ with

\begin{equation*}
k^2 = \frac{GJ\,S}{E\Gamma\,(GJ + S)} ,
\tag{R1.13}
\end{equation*}

which tends to Vlasov's $GJ/E\Gamma$ as $S \to \infty$ (`decay_length`).

### 3.8 Closed forms of isotropic sections

`closed_form` returns, about the centroid, $A$, $I_y = \int z^2 dA$, $I_z = \int y^2 dA$,
$I_p = I_y + I_z$, the torsion constant $J_t$, the shear coefficient $\kappa$ and the
shear-centre offset. For a $b \times h$ rectangle with $\beta = \min/\max$ of the two
sides, Roark's approximation {cite:p}`young2002` is

\begin{equation*}
J_t = \frac13\,\max(b, h)\,\min(b, h)^3\left(1 - 0.63\,\beta\left(1 - \frac{\beta^4}{12}\right)\right),
\qquad \kappa = \frac56 .
\tag{R1.14}
\end{equation*}

For thin-walled open sections $J_t = \frac13\sum b\,t^3$, the limit of (R1.8). A channel
of flange width $b_f$ (web midline to tip), web height $h_w$ and thicknesses $t_f$, $t_w$
has its centroid at $y_c = b_f^2 t_f/A$ from the web and its shear centre at

\begin{equation*}
e = \frac{3\,b_f^2\,t_f}{h_w t_w + 6\,b_f t_f}
\tag{R1.15}
\end{equation*}

from the web on the side away from the flanges {cite:p}`megson2017`, so
$y_{sc} = -(e + y_c)$ from the centroid. $J_t$ enters only the torsional stiffness
$GJ_t$; $I_p$ enters only the rotary inertia $\rho I_p$ and the Wagner term. They are
equal only for a circular section.

### 3.9 The trailing-edge bond of a blade cut

The geometry kernel's default trailing edge (`trailing_edge="medial"`, kernel decision
0030) ends a cut's mid-surface at the ring's trailing-edge vertex. Behind it the cut's
shell graph carries a **bond**: a wall on the section's mid-line from the vertex to the
trailing-edge point, or to where the section is two plies thin, with the section's
thickness $h$ at each of its points. Ahead of the vertex each trailing-edge skin run
carries its **available depth** $d$, from the outer mould line to the section's mid-line.
`thin_walled.trailing_edge_bond` applies one rule to both, **both skin stacks pressed
into the room there is** (issue 360):

- the bond's laminate is the pressure side's stack and the suction side's stack, every
  ply kept with its material and angle and its thickness scaled by

  \begin{equation*}
  \frac{h}{T_s + T_p},
  \tag{R1.16}
  \end{equation*}

  with $T_s$, $T_p$ the two stacks' thicknesses. The skin whose outward normal is the
  bond's $e_n = x \times e_s$ keeps its order on that face; the other skin's frame is the
  bond's turned half a turn about the beam axis, so its plies are listed in reverse and
  each angle changes sign. The laminate is centred on the bond's mid-line. Each segment
  of the bond is one wall at the mean of its ends' $h$;
- a skin segment with $d < T$ has its stack scaled by $d / T$ with its outer face kept on
  the outer mould line (the laminate's offset grows by $(T - d)/2$), so the two pressed
  stacks meet on the mid-line instead of overlapping.

These are the layers the kernel gives its bond and its solid section mesh. With the
rule the trailing edge's material is counted once: on a 1 m NACA 0024 with 9 mm skins
(a 13 mm bond) the trailing-edge skin and bond walls hold the area of the kernel's
trailing-edge regions to 0.01 %. `trailing_edge_bond="omit"` keeps the walls as they
were before the rule (no bond, full stacks), which is the pinched trailing edge's
section.

**Your own bond.** `bond_laminate=` puts another laminate in the bond's walls, an adhesive
joint for example. Its plies are listed along the bond's $e_n$, from the pressure side's
face to the suction side's, with angles from the beam axis toward the trailing edge. A
laminate of thickness $T_b$ is scaled to each wall, every ply by $h / T_b$; a callable
`bond_laminate(h)` gives each wall a laminate of its own, which must be $h$ thick. The skins
ahead of the bond stay pressed, so the bond is all that changes: its axial stiffness and
mass come in as $\sum E_1 h L$ and $\sum \rho h L$ over its walls.

### 3.10 Where the two skins touch

The skins' inner faces meet ahead of the vertex where their mid-lines do, by about
$T / (2 \tan(\beta / 2))$ of each skin for a wedge of angle $\beta$. From there aft they are one piece, and shear flow
passes from one to the other. The coupled analysis (R2) puts lines across there, from one
reference line to the other (`thin_walled.skin_contact`), medial and pinched trailing edges alike. A line of length $l$ and
direction $\mathbf{t}$ between the points $a$ and $b$ of the two skins shears by

\begin{equation*}
\gamma = \frac{w_b - w_a}{l} + t_y \gamma_{xy} + t_z \gamma_{xz} + h \phi
+ \mathbf{t} \cdot \tfrac{1}{2} \left( \mathbf{u}_a' + \mathbf{u}_b' \right),
\tag{R1.17}
\end{equation*}

a wall's own membrane shear strain ($h$ the line's arm about the origin, $\mathbf{u}$ the movement in
the section plane), and holds the energy $\tfrac{1}{2} k (l \gamma)^2$ per area. It carries no axial
force, no bending and no mass: those are the walls'.

**The stiffness across.** Take a strip of thickness $T$ that carries an axial shear flow along $s$. One of its faces is free for
$s < 0$ and held for $s > 0$, by the other skin's equal and opposite flow. The warping solves $G_{xs} w_{,ss} + G_{xn} w_{,nn} = 0$,
and conformal mapping gives its exact end correction: the strip acts as if it ended at

\begin{equation*}
s_0 = \frac{2 \ln 2}{\pi}\, T \sqrt{G_{xs} / G_{xn}} .
\tag{R1.18}
\end{equation*}

A thin wall held by a stiffness $k_1$ per area for $s > 0$ has $G_{xs} T w'' = k_1 w$ there, so it acts as if it ended at
$\sqrt{G_{xs} T / k_1}$. The two agree for $1 / k_1 = (2 \ln 2 / \pi)^2\, T / G_{xn}$, whatever $G_{xs}$. The two skins
act in series, and $T / G_{xn}$ is summed over the plies:

\begin{equation*}
\frac{1}{k} = \left( \frac{2 \ln 2}{\pi} \right)^2 \sum_{\text{both skins}} \frac{t_i}{G_{xn,i}} .
\tag{R1.19}
\end{equation*}

Nothing is fitted. Farther aft the lines hold the skins together as one plate: they add $2 G T d^2$ to the torsional
stiffness per length where the reference lines are $d$ apart. For two skins that touch, $d = T$, that makes the $G (2T)^3 / 3$ of one plate
of both from their own $2 G T^3 / 3$.

**Where they touch.** Opposite points of the two skins touch while the distance between the reference
lines is less than the sum of what the two stacks reach inward. A skin that was pressed counts with the stack it was laid with.
Between two neighbouring wall ends of either skin that gap is linear, so its two ends say where they touch, and every such piece is looked at
up to the first joint of a skin with a third wall. Skins that part and touch again farther forward, where they grow thicker or
close again, have lines over each stretch. Without webs the skins run on into each other at the front: the last stretch there is the nose and is left out.

A blunt edge has two corners in place of the vertex, with the base's walls between them. Where the base is lower than the two skins are
thick, they touch from the base forward and the same lines join them. Skins of thickness $T$ that close at $2 a$ touch behind a base
whose mid-line is $b$ high over $(T \cos a - b) / (2 \sin a)$ of each. Where the base leans, the
skins face each other from the corner that is farther forward. An edge drawn round, with no turn of more than
45° at a corner, is not found.

`trailing_edge_bond="omit"` leaves the lines out, as it does the bond and the pressing. Only sections cut from a blade
(`from_geometry`, `from_layered_cut`, `from_section_jet`) find their touching skins by themselves. Walls read off a shell mesh (`from_blade_mesh`) or
given one by one have no lines across unless `touching="find"` asks for them or `touching=` gives a `TouchingSkins`. Where their skins
touch over more than 0.5 % of the walls' length a `UserWarning` says so, and `touching="omit"` leaves it out. The length
tells how much it matters: on one-cell sections of skins alone $GJ$ is low by half to three quarters of that
share, and the flapwise shear stiffness by up to one and a half times it.

Shear-deformable walls (`solid.WallMesh`, R2 section 3.12) of a section with touching skins have the same lines, between the same reference
lines and as stiff. On a curved, twisted or tapered beam the strain (R1.17) is the solid's at the line's middle,
exact for a displacement that is linear across the section.

## 4. Algorithm

1. For each wall, compute $Et$, $Gt$, $D_{11}$, $D_{66}$ from the laminate's ABD
   (laminate-constitutive-model's `integrate_abd`).
2. Compute $EA$, the tension centre and the bending stiffnesses by (R1.2), (R1.3) and
   (R1.1).
3. Assemble and solve (R1.6) with $\omega_0 = 0$; compute the shear flows (R1.7) and
   $GJ$ (R1.8).
4. Solve (R1.10) for the shear centre; shift and normalise $\omega$ by (R1.9).
5. Compute $E\Gamma$ (R1.11), $I_p^G$, $S$ and $\mu$ (R1.12) and the decay length (R1.13).

## 5. Implementation

`ThinWalledSection._solve` (steps 2 to 5), whose results are kept in
`section.classical`, `section.classical_summary()` and
`section.classical_timoshenko_stiffness()`; `section.shear_flow` is (R1.7). The
closed forms are `rectangle_properties`, `i_section_properties` and
`channel_properties`; `section_properties_from_geometry` and
`reduced_section_from_integrals` evaluate (R1.2) and (R1.3) from area integrals.

## 6. Limits

- Assumption A3: for unbalanced or unsymmetric walls the classical values miss the
  couplings and are only a check. Use the coupled analysis (R2), which
  `ThinWalledSection` does for every headline value.
- Thin walls: the wall thickness must be small against the wall length and the
  section's dimensions. [Example 08](../../examples/08_isotropic_sections/) shows where
  the theory stops on thick tubes.
- A kernel section jet carries no shell graph, so `from_section_jet` builds its walls
  without the bond and without pressed skins (section 3.9).
- The lines across touching skins (section 3.10) are for the coupled analysis and for `solid.WallMesh`. They carry shear along the
  beam only: in the section's own plane the two skins still move and slide on their own, which on a strongly curved beam leaves
  the walls softer than the solid section, as without the lines. The second-order (prestress) terms leave the lines' stress out, and along a tapered
  beam the contact keeps its place on the walls. Walls far longer than the contact read $GJ$ up to 1 % high.
  The classical values of this page
  and the distortional modes of GBT (R5) do not have the lines: there the shear flow still runs to the
  vertex, which on a 1 m chord with 9 mm skins and no webs makes $GJ$ up to 4 % low and puts the
  shear centre about 30 mm too far forward (D6 TW-011). (R1.19) takes a skin as one material
  through its thickness; a sandwich skin that touches the other is outside what [V16](../v/V16_trailing_edge.md) checks.
- The bond's walls stop where the section is two plies thin. What lies behind is left out,
  about 4 % of the bond's area on the section of V16.
- (R1.14) is an approximation to the series solution: within 0.2 % for a square and
  0.1 % at an aspect ratio of 2. The solid section (R3) gives the exact value.

## 7. Verification

`tests/test_closed_form.py`, `tests/test_beam_stiffness.py` and
`tests/test_isotropic_sections.py`: Bredt's GJ, Benscoter's warping function, EΓ and
$I_p^G$ of an isotropic box; the open GJ and Γ of an I-beam; the channel's shear centre
and centroid (R1.15); the thin tube's shear coefficient of ½; and the classical and
coupled values agreeing on balanced, symmetric walls. `tests/test_thin_walled_trailing_edge_bond.py`:
the bond laminate (R1.16), the pressed skins' outer face, and the trailing edge's area
against the kernel's regions on all three thin-walled routes.
`tests/test_trailing_edge_thin_vs_solid.py`: the trailing edge and an own bond laminate against
the solid section ([V16](../v/V16_trailing_edge.md)). `tests/test_skin_contact_stretches.py`: skins that part and touch again,
against closed-form lengths and a solid section.

The measured errors are tabulated in [V1](../v/V1_closed_forms.md).

## 8. References

{cite:t}`vlasov1961`; {cite:t}`megson2017`; {cite:t}`young2002`; {cite:t}`jones1999`.
