# R9 · Station modifiers: pretwist, curvature and taper

## 1. Problem

The analyses of [R1](R1_thin_wall.md)–[R3](R3_solid_section.md) treat a prismatic beam:
every material fibre runs parallel to the beam axis. A wind-turbine blade is pretwisted
and tapered, so its fibres are helical or inclined, and a fibre inclined to the axis is
stretched by strains a prismatic section leaves uncoupled. This document derives the two
first-order corrections the package applies to a station's section: the extension–twist
coupling of pretwist, and the Resal coupling of taper. Both are added to the stiffness at
one station; the frame's own turning and the change of section along the span are the
beam element's, in 1d-fem ([D10](../d/D10_package_boundary.md)).

## 2. Definitions and assumptions

1. **Engine frame.** $x$ along the beam, section coordinates $(y, z)$, strains
   $\boldsymbol\psi = [\varepsilon_x, \kappa_y, \kappa_z, \gamma_{xy}, \gamma_{xz}, \phi_x]^\top$
   ([R0](R0_notation.md)). The axial strain of a fibre at $(y, z)$ in the prismatic section is
   $\varepsilon_x + z\,\kappa_y - y\,\kappa_z = \mathbf{a}^\top\boldsymbol\psi_{1:3}$ with
   $\mathbf{a} = (1, z, -y)$.
2. **Pretwist rate.** $k$ (rad/m): the section turns by $k$ per unit length about the beam axis.
3. **Taper.** The section changes along the beam so that a material point of a wall moves
   at $\mathbf{r}' = d(y, z)/dx$ in fixed axes.
4. **Assumption A1.** Both effects are first order: the corrections are kept to the lowest
   order in $k r$ and $|\mathbf{r}'|$ in which they couple strains that the prismatic
   section leaves uncoupled.
5. **Assumption A2.** Only the axial stiffness of the material is used for the added
   terms: the axial modulus at each point of the meshed section, or the wall's axial
   membrane stiffness $A$ (hoop free) for a thin wall.

## 3. Derivation

### 3.1 Pretwist: the helical fibre

On a beam twisted at $k$ the fibre through $(y, z)$ is a helix of radius
$r = \sqrt{y^2 + z^2}$. A change $\phi_x$ of the twist rate turns adjacent sections
relative to each other and stretches the helix by $k\,r^2\,\phi_x$ to first order
{cite:p}`hodges2006`. The fibre strain becomes

\begin{equation*}
\varepsilon_f = \mathbf{a}^\top\boldsymbol\psi_{1:3} + k\,r^2\,\phi_x ,
\tag{R9.1}
\end{equation*}

and the axial strain energy $\tfrac12\int E\,\varepsilon_f^2\,dA$ adds to the stiffness

\begin{equation*}
\Delta K_{j6} = \Delta K_{6j} = k\int E\,a_j\,r^2\,dA \quad (j = 1, 2, 3),
\qquad
\Delta K_{66} = k^2\int E\,r^4\,dA .
\tag{R9.2}
\end{equation*}

$E$ is the axial modulus at the point. This is the extension–twist coupling of a
pretwisted strip; its $\Delta K_{66}$ is the stiffening of the twist by the helical fibres.
The same terms enter every stiffness that carries $\phi_x$: the $6\times6$, the classical
$4\times4$, the Benscoter, third-order and GBT matrices.

### 3.2 Taper: the inclined fibre

A material point at $\mathbf{r}(x) = (y(x), z(x))$ runs along a fibre inclined at
$\mathbf{r}'$. Under a rigid translation of the section by the shear strains, the fibre
stretches by their component along it, so to first order in $\mathbf{r}'$

\begin{equation*}
\varepsilon_f = \mathbf{a}^\top\boldsymbol\psi_{1:3} + y'\,\gamma_{xy} + z'\,\gamma_{xz} .
\tag{R9.3}
\end{equation*}

With the wall's axial stiffness $A$ the energy $\tfrac12\int A\,\varepsilon_f^2\,ds$ adds

\begin{equation*}
\Delta K_{a g} = \Delta K_{g a} = \int A\,a_a\,r'_g\,ds,
\qquad
\Delta K_{g h} = \int A\,r'_g\,r'_h\,ds,
\tag{R9.4}
\end{equation*}

for $a$ over $(\varepsilon_x, \kappa_y, \kappa_z)$ and $g, h$ over $(\gamma_{xy}, \gamma_{xz})$.
This is the Resal effect: the inclined caps of a tapered beam carry part of the shear
force, so the webs carry less and the beam deflects less in shear than a prismatic beam
with the same local section. A shear-rigid stiffness does not see it.

### 3.3 Limiting case: a box of varying depth

Take caps at $z = \mp h/2$ with $h(x)$, so $z' = (h'/h)\,z$ and $y' = 0$. Then (R9.4) gives

\begin{equation*}
\Delta K_{\kappa_y\gamma_{xz}} = \frac{h'}{h}\int A\,z^2\,ds = \frac{h'}{h}\,EI_y,
\qquad
\Delta K_{\gamma_{xz}\gamma_{xz}} = \left(\frac{h'}{h}\right)^2 EI_y ,
\tag{R9.5}
\end{equation*}

and the webs' shear strain is the classical tapered-beam result
$\gamma_{xz} = (V_z - M_y\,h'/h)/GA$ {cite:p}`megson2017`.

### 3.4 Taper of a pretwisted section

The rates $\mathbf{r}'$ are those of the material in fixed axes. A section that also turns
at $k$ adds $\mathbf{r}' = k\,(-z, y)$ to each point: the helical fibres' share of the same
coupling. Their stretch under a change of twist rate is (R9.2), so the two corrections do
not count the same term twice.

### 3.5 Taper solved in the section

(R9.4) keeps the section rigid: only the inclined fibres' stretch is added, and the warping
does not respond to the taper. A section meshed in 2D can instead be solved on its tapered
beam (`SolidSectionAnalysis(mesh, taper_rates=)`, `SolidSectionAnalysis.between`). Each
material point moves in the section plane as $\mathbf{r}(x,\boldsymbol\xi) = \boldsymbol\xi + x\,\mathbf{r}'(\boldsymbol\xi)$,
so at fixed material point

\begin{equation*}
\partial_X = \partial_x - \mathbf{r}'\cdot\nabla_\xi,
\qquad
\nabla_{YZ} = (\mathbf{I} + x\,\mathbf{G})^{-\top}\nabla_\xi,
\qquad
dA = \det(\mathbf{I} + x\,\mathbf{G})\,d\xi,
\qquad \mathbf{G} = \nabla_\xi\mathbf{r}' .
\tag{R9.6}
\end{equation*}

The rigid-motion strains $\mathbf{Z}\boldsymbol\psi$ follow the points, and a rigid motion
still strains nothing. At the station the warping operator becomes
$\tilde{\mathbf{B}} = \mathbf{B} - \mathbf{R}_t$, with $\mathbf{R}_t$ the drift
$\mathbf{r}'\cdot\nabla$ of the warping in the rows that carry $\partial_x$, and each
element's material turns so that its $x$ axis follows the fibre $(1, y', z')$, which keeps
a ply in its wall. The warping equation of Giavotto's method, integrated by parts along the
beam, gains the rates of its operators along $x$:

\begin{equation*}
\mathbf{E}\mathbf{g} + \mathbf{R}\boldsymbol\psi + (\mathbf{C}_x - \mathbf{C}_x^\top)\mathbf{g}' - \mathbf{L}\boldsymbol\psi' - \mathbf{M}_x\mathbf{g}''
- \partial_x\mathbf{C}_x^\top\,\mathbf{g} - \partial_x\mathbf{L}\,\boldsymbol\psi - \partial_x\mathbf{M}_x\,\mathbf{g}' = \mathbf{0},
\tag{R9.7}
\end{equation*}

and $\mathbf{g}' = (\mathbf{G}_x + \mathbf{G}\mathbf{T})\mathbf{F}$ gains $\mathbf{G}_x$, the change of
the section's own warping along the beam, from the prismatic system differentiated along
$x$. These terms carry the free inclined surfaces: a wedge's axial stress has a component
normal to its faces, which the shear stresses must balance. Terms of second order in the
taper are left out. The flexibility is the energy per unit length at the station, as for
the prismatic section.

On a homogeneous solid section the two differ: on a linearly tapered strip the Resal
coupling (R9.4) is twice the true first-order change, while the solved section has the
strip's plane-stress energy to $3\times10^{-7}$ with $|h'/h|$ up to 0.13. Where the stiffness
varies across the section it is exact to first order too: on a strip with stiff faces (10 %
of the depth each) it has the energy to $2\times10^{-7}$ on a core of half the faces'
modulus and $5\times10^{-6}$ on a tenth; on a hundredth it misses 0.6 % of the change the
taper makes, a remainder that grows as the square of the taper. On thin-walled boxes the
solved coupling is 0.4 to 7 % above Resal's, at any wall thickness as the taper shrinks, and
19 % above on $[0/45/-45]$ caps, whose extension–shear coupling (R9.4) leaves out
(example 42). The first order of section 3.11 has all of it. Up to 0.19.0
(SM-002, [#150](https://github.com/samhughes-fea/anisotropic-section-model/issues/150)) the
tapered solve (R9.7) was never reached: a tapered section was solved as a prismatic one
with only the drift and the fibre tilt, which missed 4 to 6 % of a layered strip's taper
effect and left the solved coupling 0 to 11 % below Resal's on boxes.

### 3.6 Taper solved to second order

The solve of section 3.5 keeps the station's own operators exactly (the drift and the fibre
tilt are exact at $x = 0$) but the rates of the operators and the warping's change along the
beam only to first order. `taper_order=2` carries the expansion one order further. At $x$ a
material point is at $\mathbf r + x\,\mathbf r' + \tfrac12 x^2\,\mathbf r''$ and moves at
$\mathbf r' + x\,\mathbf r''$, with $\mathbf r''$ the nodes' accelerations
(`taper_accelerations`, the first-order change of the taper itself). The section there is the
mesh moved to those positions and solved with those rates, so its operators $\mathbf E$,
$\mathbf C_x$, $\mathbf M_x$, $\mathbf R$, $\mathbf L$, $\mathbf A$ and the rigid modes are
assembled exactly on the same unknowns, and their first and second rates along the beam are
five-point central differences at $x = 0, \pm h, \pm 2h$ (truncation $(h r'/a)^4 \approx 10^{-8}$
of a rate, $h$ moving the fastest node a hundredth of the section's size). Unlike the closed
forms of section 3.5 these carry the drift's and the tilt's own rates.

With $\mathbf y = (\mathbf g, \boldsymbol\psi, \boldsymbol\lambda) = \mathbf X(x)\,\mathbf F(x)$ and
$\mathbf F' = \mathbf T\mathbf F$, (R9.7) at every $x$ is

\begin{equation*}
\mathbf S\mathbf X - \mathbf N_1(\mathbf X' + \mathbf X\mathbf T) - \mathbf N_2(\mathbf X'' + 2\mathbf X'\mathbf T + \mathbf X\mathbf T^2) = \mathbf J,
\tag{R9.8}
\end{equation*}

with the integration-by-parts rates $-\partial_x\mathbf C_x^\top$, $-\partial_x\mathbf L$ in
$\mathbf S$ and $\partial_x\mathbf M_x$ in $\mathbf N_1$. With
$\mathcal S[\mathbf Y] = \mathbf S\mathbf Y - \mathbf N_1\mathbf Y\mathbf T - \mathbf N_2\mathbf Y\mathbf T^2$
the slow solution is expanded in the number of $x$ derivatives:

\begin{equation*}
\mathbf X_0 = \mathcal S^{-1}\mathbf J,\quad
\mathbf X_1 = \mathcal S^{-1}(\mathbf N_1\mathbf X_0' + 2\mathbf N_2\mathbf X_0'\mathbf T),\quad
\mathbf X_2 = \mathcal S^{-1}(\mathbf N_1\mathbf X_1' + 2\mathbf N_2\mathbf X_1'\mathbf T + \mathbf N_2\mathbf X_0''),
\tag{R9.9}
\end{equation*}

where $\mathbf X_0'$, $\mathbf X_0''$ and $\mathbf X_1'$ come from differentiating the same
equations along $x$ with the operators' rates. The station has $\mathbf X = \mathbf X_0 + \mathbf X_1 + \mathbf X_2$
and $\mathbf X' = \mathbf X_0' + \mathbf X_1'$, which leaves out third order; the strains and the
flexibility follow as in section 3.5. The first-order solve is $\mathbf X_0 + \mathbf X_1$
with the prismatic section's $\mathbf X_0'$. Seven solves share one factorization of
$\mathcal S$ (one per diagonal shift of a curved beam's $\mathbf T$).

Against the plane-stress model of a sandwich strip whose core is a thousandth as stiff as its
faces (a tenth of the depth each), on a strip 24 depths long with a depth slope of 0.021, the
first order misses 8.5 % of the change the taper makes to an interior slab's energy and the
second order $3\times10^{-4}$; on a core a hundredth as stiff, 0.58 % against $5\times10^{-4}$
(the reference's own floor). Halving the taper divides the first order's error by 4 and the
second order's by 8. Where the depth varies quadratically the accelerations take the second
order's error down a further 3 to 12 times. A curved and tapered arch is within $10^{-3}$ of
the taper's effect, and a pretwisted cone still equals the untwisted one ($3\times10^{-7}$).

A thin closed box is where the taper's own effect is large. An aluminium box 0.3 by 0.1 with
10 mm walls whose depth grows at a relative rate of 0.5 per metre (a depth slope of 0.05),
solved as a 3D hex8 body, has 12 % more torsional energy in an interior slab than its
prismatic stations: the box's aspect ratio changes along the beam, so its torsional warping
does, and the axial gradient of that warping carries energy. The first-order solve has it
within 0.5 %; the second order overshoots by 3 %. A diagonal term is even in the taper, and
the station's energy is near stationary in the warping, so the first order's error there is
already of fourth order in the rate; the second order adds part of the fourth-order terms and
not the rest. It pays where the first order's error is of second order: the couplings and
energies of layered and sandwich walls.

### 3.7 Curvature: the Winkler fibre

On a beam whose axis is curved at $(k_X, k_Y)$ (prebend and sweep, frame B) the fibre
through $(X, Y)$ has the length $g = 1 + Y k_X - X k_Y$ per unit length of the axis: the
fibres on the outside of the bend are longer. The fibre strain of a change of the beam
strains is $\mathbf{a}^\top\boldsymbol\psi_{1:3}/g$ with $\mathbf{a} = (1, Y, -X)$ on
$(\varepsilon, \kappa_X, \kappa_Y)$, and its energy per unit length of the axis,
$\tfrac12\int E\,\varepsilon_f^2\,g\,dA$, adds

\begin{equation*}
\Delta K_{ij} = \int E\,a_i\,a_j\left(\frac1g - 1\right)dA \quad (i, j = 1, 2, 3)
\tag{R9.10}
\end{equation*}

to the axial and bending block (Winkler–Bach; Timoshenko and Goodier §29). To first order in
$k$ it is the extension–bending coupling $-k\,EI$ about the centroid; the rest is of order
$(k h)^2$. Like (R9.2) it enters every stiffness carrying those strains, the mode basis
through its plane-section motions. Shear, torsion, warping and mass are not corrected, nor
is the section's in-plane deformation (the radial stress); `SolidSectionAnalysis
(initial_curvature=)` solves the section on the curved beam for all of them
([R12](R12_initial_curvature.md)). Its first-order coupling is (R9.10)'s to $10^{-4}$ on a
rectangle; at $k h = 0.2$ its axial stiffness differs by about 15 % of the correction.

### 3.8 The Resal coupling of a meshed section and its layup derivative

On a section meshed in 2D the wall's axial stiffness $A\,ds$ of (R9.4) becomes
$E_x\,dA$, with $E_x$ the axial modulus of the point whose in-plane stresses are free and whose
shear strains are held, as the thin-walled law holds $\gamma_{xs}$ and frees $N_{ss}$. With
$i = (yy, zz, yz)$ and the stiffness $\mathbf{C}$ of (R3.2),

\begin{equation*}
E_x = C_{xx} - \mathbf{C}_{xi}\,\mathbf{C}_{ii}^{-1}\,\mathbf{C}_{ix} ,
\qquad
\Delta K_{ag} = \int E_x\,f_a\,r'_g\,dA,
\qquad
\Delta K_{gh} = \int E_x\,r'_g\,r'_h\,dA,
\qquad \mathbf{f} = (1, z, -y) ,
\tag{R9.11}
\end{equation*}

with $a$, $g$ and $h$ as in (R9.4). Two meshes of the same topology a distance $\Delta x$ apart (`solid.taper.solid_section_taper`)
give the section at the mean of their nodes and $\mathbf{r}' = (\mathbf{r}_{\text{end}} -
\mathbf{r}_{\text{start}})/\Delta x$, interpolated by the elements' shape functions.

A layup parameter $p$ changes (R9.11) in two ways. A ply's angle or tilt changes only its
elements' modulus. With $\mathbf{a} = \mathbf{C}_{ii}^{-1}\mathbf{C}_{ix}$, and since
$(\mathbf{C}_{ii}^{-1})' = -\mathbf{C}_{ii}^{-1}\mathbf{C}_{ii}'\mathbf{C}_{ii}^{-1}$,

\begin{equation*}
E_x' = C_{xx}' - 2\,\mathbf{C}_{xi}'\,\mathbf{a} + \mathbf{a}^\top\mathbf{C}_{ii}'\,\mathbf{a} .
\tag{R9.12}
\end{equation*}

A ply's thickness moves the nodes of both meshes at their velocities $\mathbf{V}_{\text{start}}$
and $\mathbf{V}_{\text{end}}$ (R8.8). The mean section moves at their mean, which changes $dA$ and
$\mathbf{f}$, and the rates change by their difference:

\begin{equation*}
\Delta K_{ag}' = \int E_x\left(\frac{(dA)'}{dA}\,f_a r'_g + f_a' r'_g + f_a\,(r'_g)'\right)dA ,
\qquad
(\mathbf{r}')' = \frac{\mathbf{V}_{\text{end}} - \mathbf{V}_{\text{start}}}{\Delta x} ,
\tag{R9.13}
\end{equation*}

and $\Delta K_{gh}'$ in the same way. `solid_section_derivative(taper=)` adds these to the
section's derivative, so a station given `with_taper` has the exact derivative of what it
holds. A section solved on its tapered beam (section 3.5) needs none of this: its derivative
comes from its own operators ([R8](R8_layup_derivatives.md) section 3.9).

### 3.9 How fast a section may change

**The solved taper.** Sections 3.5 and 3.6 expand the warping in the taper. The warping includes the
section's change of shape in its own plane, and the expansion takes it as that of a very long beam,
in which each station deforms as if its neighbours did the same. That holds while the section changes
slowly against its end effects: with

\begin{equation*}
\rho = \frac{\max|\mathbf r' - \text{rigid motion}|}{\max|\mathbf r|},
\qquad
\lambda = \min|\lambda_k| ,
\tag{R9.14}
\end{equation*}

the relative rate of the shape and the slowest decay rate of the section ([R13](R13_section_spectrum.md)),
$\rho$ has to be small against $\lambda$. Bending a thin wall is easy, so a thin closed tube has a slow
$\lambda$, and little holds its shape. Where the walls' thickness changes round the section, the taper also loads
that change of shape under every section force. The solved compliances then grow far beyond the body's.

A made-up tube shows it: an ellipse 18 m long, round and 0.8 m wide at the root, widening smoothly from 1.6 m to
3.6 m to a chord of 1.7 m and a depth of 0.6 m, then tapering to 0.6 m by 0.12 m; $E$ = 70 GPa, $\nu = 0$,
6 mm walls, four times that over the middle third of the chord and twice near its ends. At 2.15 m, near the
greatest chord slope (0.68), $\rho$ = 0.55 and $\lambda$ = 0.51 per metre. Scaling the rates there gives these
compliances, over the prismatic section's:

| Part of the rates | $\rho/\lambda$ | $M_z$, first order | $M_z$, second | Twist, first order | Twist, second |
|---:|---:|---:|---:|---:|---:|
| 1 | 1.07 | 9.13 | 2.14 | 238 | 3.8 |
| 1/2 | 0.53 | 1.10 | 1.09 | 8.2 | 3.4 |
| 1/4 | 0.27 | 1.014 | 1.015 | 3.9 | 4.5 |
| 1/8 | 0.13 | 1.003 | 1.003 | 3.5 | 5.6 |
| 1/16 | 0.07 | 1.001 | 1.001 | 2.2 | 2.7 |

As the taper goes to zero the change goes as its square, as it should. At the full taper the compliances do not only
grow, they peak sharply at a few stations: with 48 walls round the tube, $M_z$ at 2.15 m is 39 times that of (R9.4), and
6 times at 2.05 m. So the tube's tip deflection under its own weight depends on where the integration points fall. Over a
shell model's whose sections keep their shape it is 1.4 to 2.0 edgewise with the first order (44 and 48 walls, 4 to 32
points on the ramp, no trend towards one value), 1.2 to 1.5 with the second, and 1.01 with (R9.4). With the walls all 6 mm thick the first order gives 1.01, although $\rho/\lambda$ is the
same: the taper then hardly loads the change of shape in bending.

With `taper_order=2` the change of the taper itself, $\mathbf r''$ (`taper_accelerations`), enters as well, and has to be
small against $\lambda^2$. It is greatest where a taper starts and ends, where the rate is small: at 1.61 m, 10 mm into the
ramp, it is four to five times $\lambda^2$ and the solved axial compliance is 20 times the prismatic one on a 2D mesh and
$10^7$ times on `WallMesh`. Below a twentieth of $\lambda^2$ both change every compliance but the twist by less than 0.3 %. The measure of $\mathbf r''$ by (R9.14) is an
inverse length squared, so its root counts as a $\rho$.

The solve warns where $\rho > 0.1\,\lambda$ and, for some section force, the taper's own warping has more than a tenth of
the prismatic section's energy. The tests of sections 3.5 and 3.6 are below $\rho/\lambda = 0.09$. The sandwich beam compared with OpenSG (`benchmarks/opensg_same_mesh`, depth slope 0.10) warns at 0.10 to 0.11, where its solved bending
is still within 1.2 % of OpenSG's segment, and one box of example 42, with very thin webs, at 0.14. The limit is a judgement: the
bending compliances above are still right at 0.13, the twist is not converged at 0.07. A section
without the warning can still be some tens of per cent off in twist if its walls are very thin.

**The Resal coupling.** (R9.4) keeps the section's shape, so this limit is not its own. Its own is that it leaves out what
the inclined walls do beyond the first order. The largest slope does not tell how much that is. Two tubes whose chord slope
reaches 0.86 show it, solved as beams under their own weight and compared with shells whose sections keep their shape.
The first is the tube above, with its chord rising to 1.95 m. The second is 9 m long, round and 0.8 m wide up to
0.6 m, 1.6 m by 0.4 m at 2 m, and 0.6 m by 0.1 m at the tip, with walls of 30, 60 and 120 mm. At a fifth of the length
(R9.4) gives 0.98 of the shell's flapwise deflection on the first and 0.90 on the second, where the depth falls by
up to 0.43 m per metre close to the root. Walls a fifth as thick give 0.90 too, so it is not their thickness.

What tells is how much the coupling changes the result. Over 20 such tubes (ramps 1 to 4 m long, chords of 0.5 to 1.95 m,
depths of 0.25 to 0.8 m at the ramp's end, equal and unequal walls), edgewise and flapwise, at the ramp's middle and end, a fifth of
the length and the tip:

| The coupling changes the deflection by | Error left, against the shell |
|---|---|
| less than 10 % | up to 7 % |
| 10 to 25 % | up to 15 %, at most two thirds of the change |
| more than 25 % | up to 28 %, a fifth to a half of the change |

The error mostly runs past the shell: where the coupling stiffens the beam, the beam is too stiff. These are findings on tubes of one
family, not a bound. Compare the beam with and without the coupling, and use a shell where the difference is
more than a tenth and the answer has to be better than that.

**A body that does not keep its shape** is another matter. With nothing to hold them, no ribs, webs or
bulkheads, the sections of this tube deform where the taper starts and ends, and the shell deflects more than any of these
sections say: edgewise by 1.5 times at a slope of 0.68 and 1.8 times at 0.86. A beam needs distortion modes there
([R5](R5_gbt.md) section 3.12), or use a shell.

### 3.10 Wall strains of a tapered thin-walled section

The thin-walled engine recovers wall strains from the section forces as if the beam were uniform. A section point that moves
sideways by $\mathbf r'$ per unit length changes them to first order in $\mathbf r'$. `TaperedWalls` solves that change on the walls
themselves, on the unknowns and with the matrix of the prismatic section
([R2](R2_coupled_thin_walled.md) section 3.5), so no 2D mesh is needed.

Write the slope of a wall point as $\mathbf r' = a\,\mathbf t + b\,\mathbf n$, along and across its wall. The station is at $x = 0$. Let
$\mathbf e_0(x)$ be the prismatic strains of the section at $x$ under the section forces that act at the station, with warping $u_x$, movement
in the plane $\mathbf u$ and $\theta = \partial_s u_n$. In the wall's own axes the derivative along the beam is
$\partial_x - a\,\partial_s$, with $\partial_x$ taken at a point that moves with the section, so the known fields add

\begin{equation*}
\begin{aligned}
\Delta\varepsilon_{xx} &= u_x' - a\,\partial_s u_x + b\,[\,\mathbf n\cdot\boldsymbol\gamma + (\mathbf r\times\mathbf n)\,\varphi\,], \\
\Delta\gamma_{xs} &= \mathbf t\cdot\mathbf u' - a\,\varepsilon_{ss} + b\,\theta, \\
\Delta\kappa_{xs} &= -2\theta' - 2a\,\kappa_{ss},
\end{aligned}
\tag{R9.15}
\end{equation*}

and $\mathbf Y\boldsymbol\psi'$, the strains of beam strains that change along the beam. The laminates turn with the lines that the points
follow, by $a$, so a wall's stiffness in its own axes changes by $a(\mathbf J^\top\mathbf K + \mathbf K\mathbf J)$ with
$\mathbf J$ the generator of that turn.

The unknown part $(\mathbf w_t, \boldsymbol\psi_t)$ follows from the virtual work of the walls,

\begin{equation*}
\int (\mathbf B + \mathbf B_t)^\top\mathbf K\mathbf e\,ds - \int \mathbf U^\top \partial_x(\mathbf f\,ds) = \mathbf 0,
\qquad
\int (\mathbf Z + \mathbf Z_t)^\top\mathbf K\mathbf e\,ds - \partial_x\!\int \mathbf Y^\top\mathbf K\mathbf e\,ds = \mathbf F,
\tag{R9.16}
\end{equation*}

with $\mathbf B_t$ and $\mathbf Z_t$ the terms of (R9.15) in $a$ and $b$ and $\mathbf f = (N_x, N_{xs}\mathbf t, M_{xs})$ the forces that a
cut across the beam shows. The first equation balances each strip of wall: where the section shrinks, the axial force that its walls shed
goes into the shear flows beside them. The second balances the section: $\mathbf Z_t$ is the part of the shear forces and of the
torque that the sloping walls carry by their axial force,

\begin{equation*}
\int N_x\,y'\,ds, \qquad \int N_x\,z'\,ds, \qquad \int N_x\,(y\,z' - z\,y')\,ds .
\tag{R9.17}
\end{equation*}

For a box whose depth alone changes that is the classical $V - M\,h'/h$ in the webs. (R9.17) alone gets the total right but not how it
divides between the walls of several cells: on the two-cell box below it is 4 to 14 % off at a rate of 0.1 per metre. The
rates are central differences between the sections a small step to either side, so a station costs three solves.

A shear force makes the moment grow along the beam, $\mathbf F' = \mathbf T\mathbf F$, and every field under that moment grows with it. In the plane of
the section the prismatic movement $\mathbf u_1 = \mathbf W_1\mathbf F$ then stretches a wall that leans across itself, by $b\,\mathbf n\cdot\mathbf u_1$ in
$\Delta\varepsilon_{xx}$, and the wall's axial force pushes back on it. The field $(\mathbf w_t, \boldsymbol\psi_t)$ that the taper adds
grows as $(\mathbf w_t, \boldsymbol\psi_t)\mathbf T$, which strains the walls by the operators of the rates, $\mathbf N\mathbf w_t\mathbf T +
\mathbf Y\boldsymbol\psi_t\mathbf T$, and its forces enter (R9.16) with their growth. That is one more solve with the same matrix. It was left out
at first (D6 TW-017).

The strains are given on the lines that the points follow. The plies' interlaminar stresses need the rate of the strains along those lines,
plus $a'_s\,\mathbf e_0$ where the lines close up or spread: $N_x' + a'_s N_x + \partial_s N_{xs} = 0$.

**Pretwist.** Slopes taken between cuts of a pretwisted beam, both in the same fixed axes, hold $k\,(-z, y)$ as well as the taper. For the wall strains that is
right: the section forces are given, and the helical lines carry their part of them once. On uniform boxes that only turn, the shear
stresses are within 0.4 to 1.4 % of the 2D section solved on its pretwisted beam at 0.1 rad/m for one cell, and within 0.5 % at 0.02 rad/m, and 6 % at 0.1, for
two. A stiffness solved with such `taper_rates` holds the helical lines' coupling of twist too, and would count it twice where the beam
adds (R9.2). Take the pretwist out of those rates, by turning both cuts back to the station's axes. (R9.4) leaves twist out, so section 3.4 holds for it.

| Rate per metre | One cell, metal and angled plies | Two cells: depth, both | Two cells: width | Two cells: one side's depth |
|---|---:|---:|---:|---:|
| 0.02 | 0.4 to 0.6 (2 to 6) | 0.4 (4 to 5) | 0.4 (5) | 0.5 (4) |
| 0.1 | 0.4 to 0.7 (12 to 24) | 0.4 to 0.9 (18 to 20) | 2.3 (28) | 9 (23) |

The table is the walls' shear stress against the 2D section solved with its `taper_rates`: the root mean square of the difference over that of
the stress, in per cent, and in brackets that of the uniform beam. The boxes are 0.4 m wide and 0.12 to 0.24 m deep, and 0.5 % is
the 2D mesh's difference with no taper. The axial stresses hardly change.

### 3.11 The stiffness of a tapered section to first order

(R9.4) keeps the section rigid. The walls' own solution of section 3.10 gives the whole change of the section's stiffness, with no more
unknowns. With $\mathbf e_0$ the prismatic strains per unit section force and $\mathbf e_1$ what the taper adds, the strain energy
$\tfrac12\mathbf F^\top\int\mathbf e^\top\mathbf K\mathbf e\,ds\,\mathbf F$ has the first order

\begin{equation*}
\mathbf F_1 = \int \left(\mathbf e_0^\top\mathbf K\mathbf e_1 + \mathbf e_1^\top\mathbf K\mathbf e_0\right) ds .
\tag{R9.18}
\end{equation*}

`with_taper` adds it to the stiffness $\mathbf K_0$ of the uniform section and not to its flexibility:

\begin{equation*}
\mathbf K_1 = -\mathbf K_0\mathbf F_1\mathbf K_0, \qquad
\mathbf K_2 = \begin{bmatrix}\mathbf 0 & \mathbf 0\\ \mathbf 0 & \mathbf C^\top\mathbf A^{-1}\mathbf C\end{bmatrix}, \qquad
\mathbf K_0 = \begin{bmatrix}\mathbf A & \cdot\\ \cdot & \cdot\end{bmatrix}, \quad
\mathbf K_1 = \begin{bmatrix}\cdot & \mathbf C\\ \cdot & \cdot\end{bmatrix},
\tag{R9.19}
\end{equation*}

with the blocks split between $(\varepsilon, \kappa_y, \kappa_z)$ and $(\gamma_{xy}, \gamma_{xz}, \varphi)$. $\mathbf K_2$ is of second order. It completes the
square, as the $\mathbf Q$ of (R9.4) does for the rigid section, so the axial and bending strains that a beam sees are those of the sloping
walls and the stiffness stays positive on the steep tapers tried (3 per metre on two glass boxes).

On a solid section $\mathbf F_1$ is the odd part of the flexibility solved with $\pm10^{-5}$ of the rates (section 3.5). A 2D section with
`taper_rates` keeps more than the first order and stays the better model where the taper is slow against its end effects.

**What it contains.** The rigid section's coupling with the bending that webs carry counted rightly: on a box (R9.5) is exact only where the webs
carry no bending. The coupling of bending and extension with twist, which (R9.4) lacks altogether (D6 SA-006): the sloping walls' torque, the change
of the torsional warping along the beam, and the shear that a wall takes as the section contracts sideways by a different amount from one station to the
next. The last is Poisson's effect, and what GBT on neighbouring sections lacked (D6 GB-030, [R5](R5_gbt.md) section 3.12).

**What is a matter of definition.** The terms between a bending moment and a shear force, and between two shear forces, depend on the point of the section whose
movement is called the beam's. Another choice changes them by an exact derivative along the beam, which changes no deflection but at the ends.
ASM takes the mean over the walls, weighted by their thickness, as its prismatic sections do. The terms with twist, extension and bending alone do not depend on it.

**Pretwist.** Sections cut from a pretwisted blade in fixed axes turn as well as taper, and $\mathbf F_1$ then holds the pretwist. Give the rate as `pretwist=` and
`with_pretwist` adds only what is not there yet: the two together count it once, to round-off. Where the rate is not given, `with_pretwist` refuses the section. For
isotropic walls that only turn, the twist coupling is that of `initial_curvature` ([R12](R12_initial_curvature.md)). For laminates it is not, because the
plies here follow the helical lines of the wall points and there the beam axis: 0.090 against 0.166 of the geometric mean on one made-up glass box.

| Box 0.4 m wide, caps 10 mm (glass 12), webs 3 mm (glass 4); 2 % per metre | 2D, solved | 2D, first order | thin walls | (R9.4) |
|---|---:|---:|---:|---:|
| aluminium, webs 0.24 and 0.12 m, depth falls | -4.67 | -4.96 | -4.71 | -1.25 |
| the same, width falls | -3.60 | -3.57 | -3.83 | 0 |
| aluminium, webs 0.20 and 0.05 m, depth falls | -9.42 | -9.65 | -9.69 | -0.21 |
| the same, width falls | -2.31 | -2.30 | -2.74 | 0 |
| glass, webs 0.24 and 0.12 m, depth falls | -6.57 | -7.24 | -7.35 | -0.40 |
| the same, width falls | -3.71 | -3.63 | -4.52 | 0 |
| glass, webs 0.20 and 0.05 m, depth falls | -12.82 | -13.41 | -13.87 | +6.08 |
| the same, width falls | 0.51 | 0.53 | -0.69 | 0 |

The table is the twist rate per unit bending moment [$10^{-10}$ rad/m per N m]. The thin walls' difference from the 2D section is at the corners, which overlap.
In the last row two large parts cancel and the thin walls get the sign wrong.

**Against shells.** Eleven made-up thin tubes that flatten from a circle to an ellipse within 1 to 4 m, with rings that hold their shape, bent as
cantilevers: the deflection over a shell model's at the middle and the end of the flattening, at a fifth of the length and at the tip.

| Deflection over the shell's | (R9.4) | (R9.19) |
|---|---:|---:|
| edgewise | 0.99 to 1.07 | 0.97 to 1.01 |
| flapwise, ten tubes | 0.87 to 1.04 | 0.94 to 1.01 |
| flapwise, the tube that flattens fastest to a quarter of its depth | 0.72 to 1.06 | 0.79 to 1.02 |

$\mathbf F_0 + \mathbf F_1$ with its own square, the flexibility solved at the full slope, is 1.2 to 10 times too soft on the same tubes (section 3.9).

**Layup derivatives.** `tapered_walls_derivative` differentiates the solution of section 3.10 for a change of one laminate's stiffness, with the matrix of
each solve kept, and (R9.19) with it. $\mathbf F_1$ is linear in that change. The thickness enters once more, as the weight of the mean that the displacement is
measured from.

## 4. Algorithm

1. **Pretwist.** Sum (R9.2) over the section's axial quadrature points $(y, z, wE)$
   (`axial_points`) and add the terms to every stiffness that carries $\phi_x$.
2. **Taper.** From two sections of the same topology a distance $\Delta x$ apart, take for
   each wall the mid-section positions and $\mathbf{r}' = (\mathbf{r}_{\text{end}} - \mathbf{r}_{\text{start}})/\Delta x$
   at its two ends, interpolate both linearly along the wall, and integrate (R9.4) by
   Gauss–Legendre with three points (the integrand is cubic). Keep each laminate's share
   per unit $A$ for the layup derivatives of [R8](R8_layup_derivatives.md).
3. **Curvature.** Sum (R9.10) over the axial quadrature points; a `from_isotropic` rectangle's
   $3\times3$ points are rebuilt on $5\times5$, which $1/g$ needs. Refuse a centre of
   curvature inside the section ($g \le 0$ at a point).
   `coupling`, `shear` and `parts` are these. The whole coupling (R9.19) comes from the walls' own solution (section 3.11).
4. Add the taper's $6\times6$ to the $6\times6$ and the leading blocks of the Benscoter,
   third-order and GBT stiffnesses. The classical stiffness follows the flexibility of the tapered section; with (R9.4) alone it is unchanged.

## 5. Implementation

`SectionAnalysis.with_pretwist` (R9.2), `SectionAnalysis.with_curvature` (R9.10) and
`SectionAnalysis.with_taper`;
`solid.SolidSectionAnalysis(taper_rates=)` and `SolidSectionAnalysis.between` (section 3.5);
`SolidSectionAnalysis(taper_order=2, taper_accelerations=)` and
`SolidSection(node_rates=, node_accelerations=, taper_order=2)` (section 3.6; a geometry-kernel
section jet gives both as `RunRates.shape` and `RunRates.shape_second`);
`thin_walled.TaperedWalls`, `wall_slopes` and the `slopes=` of `SaintVenantRecovery` and
`SectionStrength.from_thin_walled` (section 3.10);
`thin_walled.taper.SectionTaper`, `section_taper` (R9.4), `section_taper_from_geometry`
(cuts either side of a station from a `BladeGeometry`) and `taper_derivative`;
`solid.taper.solid_section_taper` (R9.11) and `solid_taper_derivative` (R9.12, R9.13) for
meshed sections. Both modifiers take a section in frame B, as the section
contract hands it out, and refuse a section in any other frame; `with_pretwist` takes the
rate about $+Z$, which is the engine rate of (R9.2) with its sign changed. Each modifier is applied
once: the section records what was added (`pretwist`, `curvature`, `tapered`) and a second
call is refused, since it would add the coupling again (D6 SA-002).

## 6. Limits

- A1: first order in $k r$ and $|\mathbf{r}'|$ (the solved taper of section 3.5 too, unless
  `taper_order=2`, section 3.6). The helical stretch of the warping and
  distortional fields is left out (second order in $k r$ for slender blades).
- The solved taper (section 3.5) runs on a curved or twisted section too
  ([R12 §6a](R12_initial_curvature.md)).
- The solved taper (section 3.5) leaves out second-order terms, which grow where the
  stiffness contrast is large: 0.6 % of the taper's effect on a strip whose core is a
  hundredth as stiff as its faces, at a taper of 1/8, and 8.5 % on a core a thousandth as
  stiff. `taper_order=2` (section 3.6) keeps them; it leaves out third order. The
  expansion is in the taper's rate against the decay rates of the section's end zones, so
  it is asymptotic, not convergent: where the taper is fast against the slowest end zone
  the second order adds little and can overshoot (3 % on a thin box's GJ at a depth slope of
  0.05, where the first order is within 0.5 % of a 3D body; section 3.6).
- The solved taper needs the section to change slowly against its end effects, and warns where it does not
  (section 3.9). (R9.4) is up to 28 % off a shell on the steepest tubes that keep their shape, (R9.19) 21 %; how much it
  changes the result says more about its error than the slope does.
- The tapered walls (section 3.10) are first order in the slopes, for straight sections with `hoop="deformable"` and
  `junctions="points"`, and have no layup derivatives. The walls' laminates do not change along the beam. They were compared with the 2D
  section up to 0.1 per metre; beyond that, on a thin section with nothing to hold its shape, section 3.9 applies to them
  too. The strains of a superposed pressure or temperature stay those of the uniform beam. `slopes=` does not change the section's stiffness.
- The first-order stiffness (section 3.11) counts the taper once: no second order but the square, so on fast tapers it misses what
  `taper_rates` has (on a glass box whose depth falls by 10 % per metre the 2D section twists 1.7 times as much under a moment). It is for sections that keep their
  shape between stations. On thin walls it needs what section 3.10 needs. A taper given as nine numbers has (R9.4) only.
- With `taper_order=2` the Benscoter data, the spectrum's rates (R13 section 6d) and the
  load corrections (R15 section 6b) of a tapered section stay first order.
- A2: only the axial stiffness enters the added terms; the shear and transverse stiffness
  of an inclined wall are not re-projected.
- The taper rate is a finite difference between two cuts; cuts too far apart blur a
  rapidly changing section, too close amplify geometric noise.
- The frame's rotation along the span (geometric pretwist in the element) and the
  variation of the section along the span are the beam element's.

## 7. Verification

`tests/test_taper.py`: the meshed section's taper against the thin-walled one
(`test_solid_taper_matches_the_thin_walled_one`) and the taper's layup derivatives against
finite differences. `tests/test_gbt_alignment.py`: taper and pretwist reach the GBT
stiffness. `tests/test_section_contract_v2.py`: the modifiers refuse a re-signed section.
`tests/test_beamdyn_export.py`: a sweep along a tapered blade.
`tests/test_section_with_curvature.py` checks (R9.10) on the axial points, the closed-form
axial stiffness of a curved rectangle, and the first-order coupling and its sign against the
section solved on the curved beam in either plane.
`tests/test_solid_initial_curvature.py` checks the pretwisted-strip coupling (R9.2) against
a section solved on the twisted beam ([R12](R12_initial_curvature.md)) and the strip's
closed form. `tests/test_solid_taper_solved.py` checks the solved taper (section 3.5)
against a plane-stress finite-element model of a tapered strip (the energy of an interior
slab, to $3\times10^{-6}$, where the prismatic stations and (R9.4) miss by about $10^{-3}$),
a layered strip against the same model (to $10^{-3}$ of the taper's effect), and a thin
composite box whose solved coupling is first order in the taper and near (R9.5).

`tests/test_solid_taper_second_order.py` checks the second order (section 3.6): the sandwich
strips against plane stress, the order of its error as the taper halves, a depth varying
quadratically with and without the accelerations, the curved and tapered arch, the
pretwisted cone, and the operators' rates against the closed forms of section 3.5.
`tests/test_solid_taper_box_3d.py` checks both orders on a tapered thin box in torsion against
an independent 3D hex8 model of the whole body.

`tests/test_tapered_walls.py` checks the tapered walls (section 3.10): $V - M\,h'/h$ in the webs of a box, the balance of all six forces
under any slopes and of each strip of wall, that lines sliding along the walls or winding round a tube change no stress, and the shear
stresses against the 2D section.

`tests/test_taper_twist.py` checks section 3.11: every entry of (R9.18) on thin walls and the twist per unit moment against the 2D section, the
2D first order against the solved section, the closed form with webs that carry no bending, points that slide along their walls, a section
that only turns, positive stiffness on steep tapers, pretwist counted once, the GBT section and the layup derivatives.

`tests/test_taper_too_fast.py` checks the warning of section 3.9 at both orders, that a slow taper and a section that
only turns and moves do not raise it, and the slowest decay rate against the section's spectrum.

Worked example 42 checks (R9.4) on a thin box against (R9.5) and the tapered-beam
shear formula, the solved taper and the first order against plane-stress models of homogeneous and layered
strips, and compares the three on boxes with different webs.

The measured errors are tabulated in [V4](../v/V4_shell_models.md).

## 8. References

{cite:t}`hodges2006`, §3.4, for the pretwisted strip; {cite:t}`megson2017` for tapered beams.
