# R18 · Singular fields at corners, free edges and jumps

## 1. Problem

A laminated section has points where the 3D stress is singular: a free edge where plies of
different angles meet the surface (a cut edge, a flat-back trailing edge, a coupon's side),
a re-entrant corner, a point where several materials meet, and the corners of a ply drop.
Near such a point the section's finite-element stress (R3) grows without bound as the mesh
is refined, so its peak cannot be compared with a strength. This document derives what can:
the exponents and angular shapes of the singular field, which depend only on the materials
and angles at the point, the intensity of each singular term for a given load, and the
stress averaged over a distance.

It is package B2 of the parity plan (roadmap P7 with gap G12). Sections 3.1 to 3.4
(corners and free edges) are B2a. Section 3.5 is B2b part 1: a jump between two section meshes at
one station (a ply drop, a web end, a core ramp), solved by matching the two sides' decaying
spectra. Sections 3.6 and 3.7 (B2b part 2) give the energy released by a delaminating dropped ply
and the ply-end corner. Section 3.8 (B2c part 1) is the gradual change: plies whose angle
turns along the span and materials that grade along it, carried by the tapered operator as
a rate of each point's stiffness. Turning points of a tapered spectrum, where two branches
meet along the beam (B2c part 2), are R13 section 6f.

## 2. Definitions and assumptions

1. **The corner.** A point $\mathbf p$ of the section plane and polar coordinates
   $(r, \varphi)$ about it, $\varphi$ from $y$ toward $z$. Around $\mathbf p$ lie sectors
   $\varphi_{k-1} < \varphi < \varphi_k$, each of one material with stiffness
   $\mathbf C_k$ in section axes (R3, Voigt $[xx, yy, zz, yz, xz, xy]$). The sectors form
   one contiguous run; its two end faces are traction free, unless the run closes all round
   ($\varphi_n - \varphi_0 = 2\pi$), when the field is periodic.
2. **Generalised plane deformation.** Near $\mathbf p$ the displacement depends on
   $(y, z)$ only. The beam's own strains (R3) are regular at $\mathbf p$ and enter at order
   $r^1$ or higher, so they do not change the exponents; they are part of the regular field
   of section 3.3. All three displacements are kept, so in-plane and out-of-plane (antiplane)
   fields couple through an anisotropic $\mathbf C_k$.
3. **Strains.** With $\mathbf u = (u_x, u_y, u_z)$,
   $\boldsymbol\varepsilon = \mathbf D_y\,\mathbf u_{,y} + \mathbf D_z\,\mathbf u_{,z}$, where
   $\mathbf D_y$ and $\mathbf D_z$ are $6 \times 3$ selections: $\varepsilon_{yy} = u_{y,y}$,
   $\varepsilon_{zz} = u_{z,z}$, $\gamma_{yz} = u_{y,z} + u_{z,y}$,
   $\gamma_{xz} = u_{x,z}$, $\gamma_{xy} = u_{x,y}$, and $\varepsilon_{xx} = 0$.

## 3. Derivation

### 3.1 The corner eigenproblem

Write $\partial_y = \cos\varphi\,\partial_r - \sin\varphi\,r^{-1}\partial_\varphi$ and
$\partial_z = \sin\varphi\,\partial_r + \cos\varphi\,r^{-1}\partial_\varphi$, and

$$
\mathbf P(\varphi) = \mathbf D_y\cos\varphi + \mathbf D_z\sin\varphi, \qquad
\mathbf Q(\varphi) = -\mathbf D_y\sin\varphi + \mathbf D_z\cos\varphi, \qquad
\mathbf Q' = -\mathbf P. \tag{R18.1}
$$

A field $\mathbf u = r^\lambda\,\mathbf U(\varphi)$ has strain
$r^{\lambda-1}(\lambda\mathbf P\mathbf U + \mathbf Q\mathbf U')$ and stress
$\boldsymbol\sigma = r^{\lambda-1}\mathbf S(\varphi)$ with

$$
\mathbf S = \mathbf C_k\,(\lambda\,\mathbf P\,\mathbf U + \mathbf Q\,\mathbf U'). \tag{R18.2}
$$

Equilibrium with no $x$ dependence is $\mathbf D_y^{\mathsf T}\boldsymbol\sigma_{,y} +
\mathbf D_z^{\mathsf T}\boldsymbol\sigma_{,z} = \mathbf 0$, which in polar form is
$\mathbf P^{\mathsf T}\partial_r\boldsymbol\sigma + r^{-1}\mathbf Q^{\mathsf T}\partial_\varphi\boldsymbol\sigma = \mathbf 0$,
so

$$
(\lambda - 1)\,\mathbf P^{\mathsf T}\mathbf S + \mathbf Q^{\mathsf T}\mathbf S' = \mathbf 0. \tag{R18.3}
$$

The traction on a ray $\varphi = $ const (normal $(-\sin\varphi, \cos\varphi)$) is
$r^{\lambda-1}\mathbf Q^{\mathsf T}\mathbf S$: it is continuous between sectors and zero on a
free face. Multiplying (R18.3) by a test function $\mathbf V(\varphi)$, integrating over the
run and integrating $\mathbf V^{\mathsf T}\mathbf Q^{\mathsf T}\mathbf S'$ by parts (the
boundary terms vanish on free faces, cancel between sectors and close on a periodic run;
$\mathbf Q' = -\mathbf P$):

$$
\int \left[\lambda\,\mathbf V^{\mathsf T}\mathbf P^{\mathsf T}\mathbf S - \mathbf V'^{\mathsf T}\mathbf Q^{\mathsf T}\mathbf S\right] d\varphi = 0 .
$$

With (R18.2) this is a quadratic eigenproblem for $\lambda$ and $\mathbf U$:

$$
\left(\lambda^2\mathbf A + \lambda\,(\mathbf G - \mathbf G^{\mathsf T}) - \mathbf K\right)\mathbf U = \mathbf 0,
\quad
\mathbf A = \int \mathbf N^{\mathsf T}\mathbf P^{\mathsf T}\mathbf C\mathbf P\mathbf N,\;
\mathbf G = \int \mathbf N^{\mathsf T}\mathbf P^{\mathsf T}\mathbf C\mathbf Q\mathbf N',\;
\mathbf K = \int \mathbf N'^{\mathsf T}\mathbf Q^{\mathsf T}\mathbf C\mathbf Q\mathbf N',
\tag{R18.4}
$$

once $\mathbf U = \mathbf N(\varphi)\,\mathbf x$ is discretised with 1D elements in the angle
{cite:p}`leguillon1987`. $\mathbf A$ and $\mathbf K$ are symmetric and
$\mathbf G - \mathbf G^{\mathsf T}$ skew, so the roots come in pairs $\pm\lambda$ (and in
complex-conjugate pairs). $\lambda = 0$ is always a root: the rigid translations, with
Jordan chains (the $\log r$ fields of a force at the point). A root with
$0 < \operatorname{Re}\lambda < 1$ has unbounded stress.

### 3.2 Normalisation

Each mode is scaled so that the largest stress component of $\mathbf S(\varphi)$ over all
angles is $1$ and real: its intensity $K$ is then that component's intensity, in
Pa m$^{1-\lambda}$, and the field is $\operatorname{Re}(K\,r^{\lambda}\mathbf U)$.

### 3.3 Intensities from a section solution

The section's displacement near $\mathbf p$ (its warping for the given forces, R3, or the
free beam's warping under a thermal or moisture load, R14) is

$$
\mathbf u(r, \varphi) = \sum_{\operatorname{Re}\lambda_j \le \lambda_{\max}}
\operatorname{Re}\!\left(K_j\,r^{\lambda_j}\mathbf U_j(\varphi)\right) + \mathbf p_2(y, z) + \dots,
\tag{R18.5}
$$

where $\mathbf p_2$, a quadratic polynomial in $(y, z)$ for each component, takes the
regular part that the beam's own strains drive (section 2.2) and the rigid motion. The
$K_j$ and the polynomial are fitted by least squares to the nodes within a radius $R$ of
$\mathbf p$; the singular modes' $K_j$ are reported, with the fit's relative residual.

### 3.4 Averaged stress

Along a ray $\varphi$ from the corner, the stress averaged over $0 < r < d$ is

$$
\bar{\boldsymbol\sigma}(d) = \frac1d\int_0^d \boldsymbol\sigma\,dr
= \sum_{\text{singular}} \operatorname{Re}\!\left(K_j\,\mathbf S_j(\varphi)\right)\frac{d^{\lambda_j - 1}}{\lambda_j}
+ \left[\boldsymbol\sigma_h(d) - \sum_{\text{singular}}\operatorname{Re}\!\left(K_j\,\mathbf S_j(\varphi)\right) d^{\lambda_j - 1}\right],
\tag{R18.6}
$$

the singular terms integrated exactly and the rest, the finite-element stress
$\boldsymbol\sigma_h$ at $r = d$ less its singular terms, taken as constant over $(0, d)$
(it is regular there). This is the point- and average-stress idea of
{cite:t}`whitney1974`: the characteristic distance $d$ is a property of the material
system, measured, not computed. $\bar{\boldsymbol\sigma}$ turns into the sector's material
axes and goes through the ply criteria (R7).

### 3.5 Jumps between two sections

A ply that stops, a web that ends or a core that ramps down changes the section abruptly at
one station, $x = 0$. Each side is a semi-infinite prism of its own section: the side
$x < 0$ (before) and the side $x > 0$ (after). On a prismatic section the nodal
displacement $\mathbf g(x)$ (all three components, R3) satisfies

$$
\mathbf E\,\mathbf g + (\mathbf C_x - \mathbf C_x^{\mathsf T})\,\mathbf g' - \mathbf M\,\mathbf g'' = \mathbf 0,
\qquad
\mathbf p = \mathbf C_x^{\mathsf T}\mathbf g + \mathbf M\,\mathbf g',
\tag{R18.7}
$$

with $\mathbf E = \int \mathbf B^{\mathsf T}\mathbf C\mathbf B$,
$\mathbf C_x = \int \mathbf B^{\mathsf T}\mathbf C\mathbf N_x$,
$\mathbf M = \int \mathbf N_x^{\mathsf T}\mathbf C\mathbf N_x$ (R3, R13), and $\mathbf p$ the
nodal force of the axial tractions on a face of normal $+x$. Its solutions are the
Saint-Venant states of the section forces (the 12 roots at $\lambda = 0$) and the decaying
modes $\boldsymbol\phi_k e^{\lambda_k x}$ (R13), which pair as $\pm\lambda$. The side before
keeps the $n - 6$ modes with $\operatorname{Re}\lambda > 0$ (they die out toward
$x \to -\infty$), the side after the $n - 6$ with $\operatorname{Re}\lambda < 0$, $n$ being
the side's nodal unknowns.

Both sides carry the same section forces $\mathbf F$ at the jump. On each side the field at
$x = 0$ is the Saint-Venant state of $\mathbf F$ ($\mathbf g^{SV}$, $\mathbf p^{SV}$) plus
the decaying modes with amplitudes $\mathbf a$ (before) and $\mathbf b$ (after), and the side
after may move rigidly by $\mathbf c$ (6 rigid motions $\mathbf R$) relative to the side
before. The side after is built from the side before (plan decision D1, `drop_mesh`): the
elements of whatever stops are removed or given the resin's stiffness, so the two sides share
the nodes of the material that continues. At $x = 0$:

$$
\begin{aligned}
\boldsymbol\Phi^-_s\,\mathbf a - \boldsymbol\Phi^+_s\,\mathbf b - \mathbf R_s\,\mathbf c &= \mathbf g^{SV+}_s - \mathbf g^{SV-}_s
&&\text{(displacement, shared nodes)}\\
\mathbf P^-\mathbf a - \mathbf S\,\mathbf P^+\mathbf b &= \mathbf S\,\mathbf p^{SV+} - \mathbf p^{SV-}
&&\text{(traction, nodes of the side before)}\\
\mathbf P^+_o\,\mathbf b &= -\mathbf p^{SV+}_o
&&\text{(traction free, nodes only the side after has)}
\end{aligned}
\tag{R18.8}
$$

with $\mathbf P = \mathbf C_x^{\mathsf T}\boldsymbol\Phi + \mathbf M\boldsymbol\Phi\boldsymbol\Lambda$
from (R18.7) and $\mathbf S$ the scatter of the shared nodes of the side after into the side
before. The rows of the side before's nodes that the side after lacks say that the end face of
what stops is traction free. There are six more equations than unknowns; they are the six
section forces, which the decaying modes carry none of and the two Saint-Venant states carry
equally, so (R18.8) is consistent and its least-squares residual is round-off. With every
decaying mode of each side kept the solution is exact on the discretised sections: it is the
field of the 3D body made of the two prisms (finite elements in the section, exact along $x$).
Solving for $\mathbf b$ in terms of the interface displacement is the same as using each
side's interface stiffness (the plan's D2).

The stress at $x$ is the Saint-Venant state of the forces at $x$,
$\mathbf F(x) = \mathbf F + x\,\mathbf T\mathbf F$ (the moments change with the shear
forces), plus $\mathbf C(\mathbf B\mathbf g_d + \mathbf N_x\mathbf g_d')$ of the decaying
part $\mathbf g_d = \boldsymbol\Phi\,(\mathbf a \circ e^{\boldsymbol\lambda x})$. The decay
length on a side is the distance beyond which the envelope
$\sum_k |a_k|\,e^{-|\operatorname{Re}\lambda_k|\,|x|}$ of the normalised modes falls below a
fraction of the decaying displacement at the jump.

Every decaying mode of each side comes from a dense eigensolution of size $2n$, and an
exact jump couples the whole interface, so the cost grows as $n^3$: a few seconds for a
coupon, about a minute at 600 nodes, an hour or more for a blade cut of a few thousand
nodes. A local 3D body of the two prisms closed at its ends by each side's slowest modes
(a sparse alternative) was built and checked to about $10^{-3}$ of the peak stress, but it
was slower than the dense solve at every size tried (290 s against 49 s at 633 nodes) and
less exact, so it was left out (Sam, 2026-12-17).

The ply end is itself a corner in the plane through the span and the wall normal: the
decaying field holds it as well as the section mesh resolves it, and section 3.7 gives its
exponents and intensities.

### 3.6 Energy released by a delaminating dropped ply

A dropped ply that delaminates from the plies it covered carries no load where it has come
off. Let the delamination run from the drop back to $x = -a$. Far from both its ends the
section is the intact section before the tip and the section without the dropped ply
between the tip and the drop. Under fixed section forces $\mathbf F$ the complementary
energy per unit length is $\tfrac12\mathbf F^{\mathsf T}\mathbf S\mathbf F$, with
$\mathbf S$ the section flexibility. Once $a$ is longer than the decay lengths of the end
effects at the tip and at the drop, growing the delamination by $\mathrm da$ moves the tip's
end effect unchanged and turns a length $\mathrm da$ of intact section into detached
section, so

$$
G\,b = \tfrac12\,\mathbf F^{\mathsf T}\,(\mathbf S_{\text{detached}} - \mathbf S_{\text{intact}})\,\mathbf F,
\tag{R18.9}
$$

with $b$ the delamination's front: the length of the boundary between the dropped ply's
elements and the rest of the section (`interface_length`). The detached section is the side
after the jump, `drop_mesh(removed=...)`. (R18.9) is the steady state: a short delamination
releases less, since the ply end's corner is weaker than a crack's ($\lambda > 1/2$ in
section 3.7 holds a stress $r^{\lambda - 1}$ milder than $r^{-1/2}$), and $G(a)$ rises to
(R18.9) over about a decay length.

### 3.7 The ply-end corner

At the line where a dropped ply ends, on the face it shared with the ply below, the field in
the plane through the span $x$ and the wall normal $\mathbf n$ is that of a corner
(section 3.1), uniform along the ply end. Take corner axes
$X = \mathbf e_x \times \mathbf n$ along the ply end, $Y = \mathbf e_x$ the span and
$Z = \mathbf n$, angles $\varphi$ from $+x$ toward $+\mathbf n$: the continuing ply fills
$\pi < \varphi < 2\pi$, the dropped ply $\pi/2 < \varphi < \pi$, and the wedge
$0 < \varphi < \pi/2$ beyond the drop is the resin pocket or, for a surface drop, empty
(a 270° corner with free faces at $\varphi = 0$ and $\pi/2$). Each sector's stiffness is the
ply's, turned into corner axes. (R18.4) gives the exponents.

The intensities come from the fit (R18.5) to the jump's own field: the total displacement
(the Saint-Venant state's beam motion, from the strains $\boldsymbol\psi(x) = \mathbf P_0
\mathbf F(x)$ integrated, plus its warping, plus the decaying field, plus the side after's
rigid motion $\mathbf c$) at the section nodes on the line through the ply end along
$\mathbf n$, at stations $x$ either side at the same distances from the ply end as those
nodes. The section mesh's grading toward the ply end thus grades the fit points in both
directions. For one isotropic material the roots are Williams' 270° corner (0.5445, 0.9085
in plane, 2/3 antiplane); for a 0° ply dropped over a $-45°$ ply of graphite-epoxy,
$\lambda_1 = 0.518$, close to a crack's square root.

### 3.8 Material that changes along the span

A ply that stops is a jump (section 3.5). A layup can also change gradually: a ply's angle
turns along the span (steered fibres, or a layup blended over a length), or a material
grades along it. The section at a station then sits on a beam whose stiffness changes with
$x$ even where its shape does not, which is a taper of the material instead of the
geometry. The first-order tapered operator (R13 §6d) follows each material point along the
beam; its stiffness in section axes (before the taper's fibre tilt) is
$\mathbf C(x) = \mathbf C + x\,\mathbf C_{,x} + O(x^2)$, with

\begin{equation}
\mathbf C_{,x} = \theta'\,\frac{\partial\mathbf C}{\partial\theta}
 + \alpha_t'\,\frac{\partial\mathbf C}{\partial\alpha_t} + \mathbf S ,
\tag{R18.10}
\end{equation}

where $\theta'$ and $\alpha_t'$ are the rates of the element's ply angle and tilt along the
beam (`angle_rates`, deg/m), the derivatives are the material derivatives of the layup
sensitivities (R8, `layup_sensitivity.material_derivative`), and $\mathbf S$ is any other
rate of the element's stiffness (`stiffness_rates`, a graded material, and `wall_rates`, plies
that turn about the beam with their walls, R2 section 3.20). A damped material's
loss stiffness has the same rate, turned with the angle, plus `loss_stiffness_rates`. Under
a taper's fibre tilt $\mathbf T_b$ the rate turns with the stiffness,
$\mathbf T_b\mathbf C_{,x}\mathbf T_b^{\mathsf T}$ (the tilt's own rate is of second order).

Every bilinear form of the section, $\int w\,\mathbf X^{\mathsf T}\mathbf C\,\mathbf Y\,dA$
with $\mathbf X, \mathbf Y \in \{\mathbf B, \mathbf N_x, \mathbf Z\}$, then has the rate
$\int w\,\mathbf X^{\mathsf T}\mathbf C_{,x}\mathbf Y\,dA$ beside the rate the node velocities
give (R13 §6d): the rates of the warping operators $\mathbf E_x$, $\mathbf C_{x,x}$,
$\mathbf M_{x,x}$, of the couplings to the beam strains and of the rigid block. Nothing else
in the tapered solve changes, so every output of a tapered section carries the material's
change at first order: stiffness, flexibility and stresses, the spectrum's `lam_rate`,
`lam_shift` and `transport` (R13 §6d, §6e), mode bases' and GBT matrices' rates (R5 §3.8,
§3.9), lateral loads (R15) and thermal loads, whose eigenstress
$\boldsymbol\tau = \mathbf C\boldsymbol\varepsilon_0$ changes along the beam with $\mathbf C$
and, for a turning ply, with the free strain $\boldsymbol\varepsilon_0$ in section axes. A
material change and a taper can act together; a ply whose thickness changes is a taper (its
nodes move), not a material rate.

Each point keeps $\mathbf C_{,x}$ as its own field (untilted and tilted, and the loss
stiffness's), so a later layup derivative can differentiate it.

## 4. Algorithm

1. `corner_sectors(mesh, node)`: for each element at the node, the angles of its two edges
   at the node (the tangent of a quadratic edge, $-3\mathbf x_a + 4\mathbf x_m - \mathbf x_b$),
   chained into one run that starts at a free face; neighbouring sectors of one stiffness
   and one set of axes merge.
2. `corner_spectrum`: quadratic 1D elements in $\varphi$, at least 4 per sector and none
   wider than $\pi/64$, so the roots are good to about $10^{-7}$; (R18.4) as the companion
   matrix of $\mathbf x'' = \mathbf A^{-1}(\mathbf K\mathbf x - \mathbf H\mathbf x')$
   ($\mathbf A$ positive definite, Cholesky), a dense standard eigenproblem. Roots with
   $|\operatorname{Im}\lambda| \le 10^{-9}|\lambda|$ are taken as real; a root is singular
   if $10^{-5} < \operatorname{Re}\lambda < 1 - 10^{-5}$.
3. `corner_field`: the fit (R18.5) over the nodes within $R$ (by default 4 times the
   longest element edge at the node), columns scaled by $(r/R)^\lambda$.
4. `CornerField.averaged_stress(d, phi)`: (R18.6), with $\boldsymbol\sigma_h(d)$ from
   `SolidSectionAnalysis.stress_at` at the point found by an inverse map of the element on
   the ray's side.
5. `drop_mesh(mesh, removed=, pocket=)`: the side after a jump from the side before, and the
   node map between them.
6. `SectionJump(before, after, node_map)`: on each side the dense companion eigenproblem
   of (R18.7) (size $2n$, $\lambda$ scaled by the section's size), the 12 smallest roots set
   aside as the Saint-Venant cluster (refused unless the 12th is under 0.05 times the 13th)
   and the other $n - 6$ of each sign kept, with their eigenvectors normalised. `solve(F)`:
   (R18.8) by least squares, the traction rows scaled to the displacement rows.
7. `delamination_release(analysis, elements, F)`: the two flexibilities, (R18.9), the
   front from `interface_length` (a quadratic edge measured through its mid-side node).
8. `ply_end_field(response, node)`: the continuing and dropped elements at the node (an
   element continues if the side after has it with the same nodes, material and angle; a
   changed one is the pocket), $\mathbf n$ from the continuing elements' centre to the
   dropped ones', the sectors of section 3.7, and the fit within $R$ (default 4 times the
   longest element edge at the node) at the line's distances plus `samples` evenly spaced
   ones a side.
9. `SolidSectionAnalysis(angle_rates=, stiffness_rates=, loss_stiffness_rates=)`: (R18.10)
   per element (`_element_rates`), stored on each point (`C0_x`, `C_x`, `Cd_x`) and added to
   the rates of the tapered operator (`_taper_matrices`), the mode bases' and GBT matrices'
   rates and the load and thermal rates. Without `taper_rates` the nodes stand still.
   Rates taken by differencing stations (thermal loads, central differences in checks) use
   `_moved(x)`, the station a step along the beam with its nodes, angles and stiffness all
   moved, and `_rate_step()`, a step over which the nodes or materials change by $10^{-3}$.

## 5. Implementation

`solid/corner.py`: `CornerSector`, `CornerSpectrum` (`modes`, `singular_modes`,
`all_eigenvalues`), `CornerMode` (`lam`, `exponent`, `displacement`, `stress`,
`reference`), `corner_sectors`, `corner_field`, `CornerField` (`intensities`, `residual`,
`singular_stress`, `averaged_stress`) and `AveragedStress` (`stress`, `stress_material`,
`singular`, `exposures`). On a section solved with `taper_rates` the averaged stress is given in axes that
lean with the fibre, but the corner's modes are those of the straight section. `solid.structured.graded` grades a patch's cells geometrically
toward an edge, so a coupon mesh can be refined at its corners.

`solid/jump.py`: `drop_mesh`, `SectionJump` (`eigenvalues`, `solve`) and `JumpResponse`
(`a_before`, `a_after`, `rigid`, `residual`, `decaying_displacement`, `point_stresses`,
`exposures`, `decay_length`); `delamination_release` and `DelaminationRelease` (`rate`,
`width`, `per_length`, the two flexibilities); `interface_length`; `ply_end_field` and
`PlyEndField` (`spectrum`, `frame`, `intensities`, `modes`, `residual`,
`singular_stress`). The fit is the one `CornerField` uses (`corner._fit_intensities`).

`solid/section_analysis.py`: `SolidSectionAnalysis` keywords `angle_rates` (per element,
deg/m: one column for the ply angle or two for angle and tilt), `wall_rates` (per element, deg/m, about the
beam), `stiffness_rates` and `loss_stiffness_rates` (per element, $6\times6$ symmetric, section axes, per metre), and
`has_material_rates`; per point `C0_x`, `C_x` and `Cd_x`.

## 6. Limits

1. **Solid engine only.** Thin-wall kinematics cannot hold a free-edge field; the
   thin-walled engine has none (parity plan, solid-only list).
2. **Weak singularities.** Free edges of angle-ply laminates have
   $1 - \lambda$ of a few hundredths (Wang and Choi's 0.0256 at $\pm 45°$), so
   $r^{\lambda - 1}$ is nearly a constant and a large regular part offsets it: $K$ is well
   defined and converges, but it is not a measure of the stress by itself. Use the averaged
   stress (R18.6) for strength.
3. **The fit radius** must lie inside the corner's own neighbourhood, with no other corner
   or free face within it, and the mesh must resolve the field there (graded toward the
   corner). The kernel's section mesher has no in-plane grading yet (kernel gap, logged in
   its D manual).
4. **One contiguous run.** Two fans of elements that touch only at the node are refused.
5. **Logarithmic terms.** Repeated roots with Jordan chains other than $\lambda = 0$
   (possible at special angles) give $r^\lambda\log r$ terms that the fit does not hold; the
   residual shows them.
6. **Jumps: sizes.** Every decaying mode comes from a dense eigensolution of size $6\times$
   the side's nodes, so the cost grows as the cube of the nodes: seconds for coupons, about a
   minute at 600 nodes, an hour or more for a blade cut of a few thousand nodes (section
   3.5). For a blade, mesh a strip of the wall around the drop.
7. **Delamination: steady state.** (R18.9) is the release rate of a delamination longer than
   the decay lengths; a shorter one releases less. Mixed-mode partition is not given, and
   the delamination's faces are assumed not to touch (no contact).
8. **Ply ends: one material a side.** The elements of the continuing and of the dropped ply
   at the node must each be one material and angle, the ply end square to the wall, and the
   line through the node along $\mathbf n$ must have section nodes (graded toward the ply
   end for a converged $K$). Logarithmic terms at repeated roots (limit 5) apply here too.
9. **Jumps: kinds of section.** Both sides straight and prismatic, conforming meshes (no
   tied nodes), sharing the nodes of the continuing material. A drop is a step at one
   station; the kernel's layered 3D solid ramps a dropped ply over a shell bay instead (a
   meshing idealisation), and the cover plies' step down after a drop is a taper (B2c). The
   kernel meshes each station on its own, so its two cuts at a drop share no nodes; build
   the side after with `drop_mesh`.
10. **Material rates: first order, solid engine.** (R18.10) is first order: what is left
    grows as the square of the rate (example 62: 1.6e-3 of the peak stress at 10 deg/m on a
    0.3 m block, 6.4e-3 at 20 deg/m). `taper_order=2` with material rates is refused. The
    thin-walled engine has no material rates yet (phase 3).
11. **Material rates: no layup derivatives yet.** Derivatives of a section with material
    rates (B3) are refused; the per-point rates are kept for them.
12. **Turning points** of a tapered spectrum, where two branches meet along the beam, are
    carried as groups of modes (R13 section 6f).

## 7. Verification

`tests/test_corner.py`, `tests/test_jump.py`, `tests/test_material_rates.py` and worked
examples 56, 57, 58 and 62:

| Result | Check | Test |
|---|---|---|
| (R18.4) | isotropic 270° re-entrant corner: 0.5445, 0.9085 in plane and 2/3 antiplane {cite:p}`williams1952`, to $2\times10^{-6}$ | `test_isotropic_re_entrant_corner_matches_williams` |
| (R18.4) | a crack has three roots $1/2$; a closed point and a 90° corner none | `test_crack_has_three_square_root_modes_and_a_closed_point_none` |
| (R18.4) | free edge of $[\theta/-\theta]_s$ graphite-epoxy {cite:p}`pipes1970` at 15° to 75° against {cite:t}`wang1981`, to $3\times10^{-4}$ | `test_free_edge_of_angle_ply_matches_wang_and_choi` |
| (R18.2) | the normalised shape has $\max|S| = 1$; the free faces are traction free | `test_mode_shape_is_normalised_and_stress_matches_traction_free_faces` |
| (R18.5) | a field of one mode plus a rigid motion and a linear field gives its $K$ to $10^{-5}$ | `test_sectors_of_a_mesh_node_and_intensity_of_a_one_mode_field` |
| (R18.5), (R18.6) | the $[45/-45]_s$ coupon under tension: $K$ and the shear averaged over 0.1 ply converge (0.2 % and 0.3 % between the finest meshes) while the edge peak keeps growing | `test_coupon_intensity_and_averaged_stress_converge_while_the_peak_grows`, example 56 |
| (R18.6) | the averaged stress goes through the ply criteria | `test_coupon_averaged_stress_is_checked_with_the_ply_criteria` |
| (R18.7) | each side keeps $n - 6$ decaying modes of its sign | `test_matching_is_exact_and_each_side_keeps_all_its_decaying_modes` |
| (R18.8) | the matching residual is round-off ($<10^{-11}$) for each unit force; a jump to the same section has no end effect | `test_matching_is_exact_and_each_side_keeps_all_its_decaying_modes`, `test_a_jump_to_the_same_section_has_no_end_effect` |
| (R18.8) | next to the jump the axial resultants of the stress are the section forces at $x$ to $10^{-8}$ | `test_the_decaying_field_carries_no_section_force` |
| (R18.8) | a $[0/45/-45/0]$ strip whose top ply stops: the stress at $\pm 0.2$, 1 and 5 mm from the drop against a 3D body of the two prisms (graded linear elements along $x$), within $2\times10^{-3}$ of the peak, where the Saint-Venant state alone is off by up to 90 % | `test_the_jump_matches_a_3d_body_of_the_two_prisms`, example 57 |
| (R18.8) | an internal drop (resin pocket) solves exactly | `test_an_internal_drop_with_a_resin_pocket_solves` |
| (R18.8) | a 40 x 20 mm aluminium box whose web stops, in torsion: stresses next to the web end over 20 times the Saint-Venant ones, the open channel's end effect reaching more than twice as far, the Saint-Venant state recovered three decay lengths on | `test_a_web_end_in_torsion`, example 58 |
| (R18.9) | the front of the freed plies | `test_interface_length_is_the_front_of_the_freed_plies` |
| (R18.9) | both outer 0° plies of a $[0/45/-45/0]$ strip drop and delaminate over $a$ in a 3D body (linear elements along $x$): $G(a)$ by finite difference of the compliance is below 0.95 of (R18.9) at 0.5 mm and within $2\times10^{-3}$ of it at 32 mm | `test_delamination_release_is_where_a_growing_delamination_in_a_3d_body_goes`, example 58 |
| (R18.4), section 3.7 | ply end of one isotropic material: Williams' 270° roots to $2\times10^{-5}$ | `test_ply_end_of_one_isotropic_material_is_williams_re_entrant_corner` |
| (R18.5), section 3.7 | 0° ply dropped over $-45°$: $\lambda_1 = 0.518$; $K_1$ within 2 % between graded meshes | `test_ply_end_intensity_converges_on_graded_meshes`, example 58 |
| (R18.10) | zero rates are the prismatic section bit for bit; bad rates are refused | `test_zero_rates_are_the_prismatic_section`, `test_bad_rates_are_refused` |
| (R18.10) | the spectrum's `lam_rate`, the mode basis' and the GBT matrices' `stiffness_rate` are the central differences of stations moved along the beam (fields held), to $10^{-5}$, for steered plies and a graded material | `test_the_spectrum_rates_are_the_moved_stations`, `test_the_mode_basis_rate_is_the_moved_stations`, `test_the_gbt_rate_is_the_moved_stations` |
| (R18.10) | a sandwich strip whose bottom face stiffens along the span (to 1.25 and 1.5 times over 6 m): energy in the middle half against plane-stress elasticity with the modulus graded at each Gauss point, to $10^{-6}$; the prismatic station misses $1.3$ to $2.7\times10^{-4}$ | `test_a_graded_face_has_the_plane_stress_energy`, example 62 |
| (R18.10) | a uniformly heated graded section is stress free; one loss factor on a steered or graded section gives `damping_matrix` $= \eta\,$`stiffness` to round-off | `test_uniform_heating_of_a_graded_section_is_stress_free`, `test_one_loss_factor_gives_stiffness_proportional_damping`, example 62 |
| (R18.10) | a carbon block whose plies turn at 10 and $-5$ deg/m: mid-span stresses within $2.5\times10^{-3}$ of the 3D body solved along the span (station fields, 400 linear elements), at least 5 times closer than the prismatic station | `test_a_steered_block_matches_the_body` (slow), example 62 |
| (R18.10) | every output of the coverage grid on steered, graded and steered-graded-tapered-curved-twisted sections | `test_coverage_grid.py` |

## 8. References

{cite:t}`williams1952` for the isotropic wedge; {cite:t}`pipes1970` for the free-edge
laminate; {cite:t}`wang1981` for its exponents; {cite:t}`leguillon1987` for the
finite-element corner eigenproblem; {cite:t}`whitney1974` for averaged-stress criteria.
Full entries are in the [bibliography](R0_notation.md#bibliography).
