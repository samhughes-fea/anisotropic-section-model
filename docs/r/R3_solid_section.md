# R3 · The solid section

## 1. Problem

A thick-walled, solid, sandwich or mixed section, or a laminated wall whose
through-thickness behaviour matters, does not satisfy the thin-wall assumptions of
[R2](R2_coupled_thin_walled.md). This document derives the analysis of a section
meshed in 2D with 3D anisotropic materials: the Saint-Venant problem of
{cite:t}`giavotto1983` as BECAS implements it {cite:p}`blasques2012`. It gives the same
quantities as R2, in the same order and signs, so both engines feed the same section
contract.

## 2. Definitions and assumptions

1. **Frame.** Engine frame A, strains $\boldsymbol\psi$, forces $\mathbf{F}$ and force rates
   $\mathbf{T}_r$ of (R0.1) and (R0.2).
2. **Voigt order.** 3D stresses and engineering strains in section axes are ordered
   $[xx, yy, zz, yz, xz, xy]$.
3. **Material axes.** Each element has a 3D material in its own axes 1, 2, 3, its
   stiffness $\mathbf{C}_{123}$: orthotropic with nine engineering constants
   (`SolidMaterial`), or any symmetric positive-definite $6\times6$ with 21 constants
   (`GeneralSolidMaterial`, laminate-constitutive-model's `AnisotropicProperties3D`). In a laminated wall
   the wall direction $\mathbf{s}$ lies in the section plane at angle $\alpha$ from $y$
   towards $z$, the normal is $\mathbf{n} = \mathbf{x} \times \mathbf{s}$, and a ply at angle
   $\theta$ from $x$ towards $s$ has

   \begin{equation*}
   \mathbf{e}_1 = \cos\theta\,\mathbf{x} + \sin\theta\,\mathbf{s},
   \qquad
   \mathbf{e}_2 = -\sin\theta\,\mathbf{x} + \cos\theta\,\mathbf{s},
   \qquad
   \mathbf{e}_3 = \mathbf{n} .
   \tag{R3.1}
   \end{equation*}

   A third angle, the tilt $\varphi$ (`SectionMesh.tilt`), turns the ply's plane out of the
   wall plane about $\mathbf{s}$, as for a fibre laid on a helical skin or a ramp: in (R3.1)
   $\mathbf{x}$ becomes $\mathbf{d}_1 = \cos\varphi\,\mathbf{x} + \sin\varphi\,\mathbf{n}$ and
   $\mathbf{e}_3 = \mathbf{d}_1 \times \mathbf{s}$. $\varphi = 0$ is (R3.1) bit for bit. With
   $\theta$, $\alpha$ and $\varphi$ every orientation of the material axes can be reached, as
   with VABS's three Euler angles.

4. **Section stiffness of a material point.** With $\mathbf{T}$ the stress transformation
   (Bond) matrix of the rotation from material to section axes,

   \begin{equation*}
   \mathbf{C} = \mathbf{T}\,\mathbf{C}_{123}\,\mathbf{T}^\top .
   \tag{R3.2}
   \end{equation*}

5. **Assumption A1.** The section moves rigidly and warps in all three directions,
   $\mathbf{g} = (g_x, g_y, g_z)$, which lets it deform freely in its own plane (Poisson
   contraction, anticlastic bending of walls across their width).
6. **Assumption A2.** Linear elasticity, small strains, perfect bonding.
7. **Assumption A3.** The section forces vary as with no distributed load, (R0.2).

## 3. Derivation

### 3.1 Strains

With the rigid motion of (R2.4) plus the warping $\mathbf{g}$,

\begin{equation*}
u_x = u - y\,\theta_z + z\,\theta_y + g_x,
\qquad
u_y = v - z\,\theta_x + g_y,
\qquad
u_z = w + y\,\theta_x + g_z,
\tag{R3.3}
\end{equation*}

the 3D engineering strains are

\begin{equation*}
\begin{aligned}
\varepsilon_{xx} &= \varepsilon + z\,\kappa_y - y\,\kappa_z + g_x', \\
\varepsilon_{yy} &= \partial_y g_y,\qquad \varepsilon_{zz} = \partial_z g_z,\qquad \gamma_{yz} = \partial_z g_y + \partial_y g_z, \\
\gamma_{xz} &= \gamma_{xz} + y\,\phi + \partial_z g_x + g_z', \\
\gamma_{xy} &= \gamma_{xy} - z\,\phi + \partial_y g_x + g_y',
\end{aligned}
\tag{R3.4}
\end{equation*}

or, with nodal warping $\hat{\mathbf g}$,

\begin{equation*}
\boldsymbol\varepsilon = \mathbf{Z}\boldsymbol\psi + \mathbf{B}\hat{\mathbf g} + \mathbf{N}_x\hat{\mathbf g}' .
\tag{R3.5}
\end{equation*}

Unlike (R2.6) there is no $\mathbf{Y}\boldsymbol\psi'$ term: the section's own transverse shear
through the wall thickness carries what the Kirchhoff walls' $Q_x$ carried.

### 3.2 Rigid modes

Six warping fields equal rigid motions and are removed with multipliers, as in (R2.7):
the three translations $g_x = 1$, $g_y = 1$, $g_z = 1$, the in-plane rotation
$(0, -z, y)$, and the out-of-plane rotations $g_x = z$ and $g_x = -y$.

### 3.3 Solution

The energy and its variations are those of R2 with the wall law replaced by
$\mathbf{C}$ and the midline integrals by area integrals. With

\begin{equation*}
\mathbf{E} = \int_A\mathbf{B}^\top\mathbf{C}\mathbf{B},\ 
\mathbf{C}_x = \int_A\mathbf{B}^\top\mathbf{C}\mathbf{N}_x,\ 
\mathbf{R} = \int_A\mathbf{B}^\top\mathbf{C}\mathbf{Z},\ 
\mathbf{L} = \int_A\mathbf{N}_x^\top\mathbf{C}\mathbf{Z},\ 
\mathbf{A} = \int_A\mathbf{Z}^\top\mathbf{C}\mathbf{Z},
\tag{R3.6}
\end{equation*}

the two systems are (R2.10) and (R2.11) with $\mathbf{L}_y = \mathbf{Q} = \mathbf{0}$:

\begin{equation*}
\mathcal{K}
\begin{bmatrix} \hat{\mathbf g}_1 \\ \boldsymbol\psi_1 \\ \boldsymbol\lambda_1 \end{bmatrix}
=
\begin{bmatrix} \mathbf{0} \\ \mathbf{T}_r\mathbf{F}_0 \\ \mathbf{0} \end{bmatrix},
\qquad
\mathcal{K}
\begin{bmatrix} \hat{\mathbf g}_0 \\ \boldsymbol\psi_0 \\ \boldsymbol\lambda_0 \end{bmatrix}
=
\begin{bmatrix} -(\mathbf{C}_x - \mathbf{C}_x^\top)\hat{\mathbf g}_1 + \mathbf{L}\boldsymbol\psi_1 \\ \mathbf{F}_0 - \mathbf{L}^\top\hat{\mathbf g}_1 \\ \mathbf{0} \end{bmatrix}.
\tag{R3.7}
\end{equation*}

With $\boldsymbol\varepsilon = \boldsymbol\Phi\,\mathbf{F}_0$ at $x = 0$, the flexibility and stiffness
follow as in (R2.12):

\begin{equation*}
\mathbf{C}_s = \int_A\boldsymbol\Phi^\top\mathbf{C}\,\boldsymbol\Phi\,dA,
\qquad
\mathbf{K} = \mathbf{C}_s^{-1} .
\tag{R3.8}
\end{equation*}

The centres follow from $\mathbf{C}_s$ by (R2.13), and the mass properties are the area
integrals $\int\rho\,dA$, $\int\rho\,y\,dA$, $\int\rho\,z\,dA$, $\int\rho\,y^2 dA$,
$\int\rho\,z^2 dA$ and $\int\rho\,yz\,dA$ of (R2.15).

### 3.4 Stresses

Solving (R3.7) for the actual $\mathbf{F}_0$ gives the strain (R3.5) and the stress
$\boldsymbol\sigma = \mathbf{C}\boldsymbol\varepsilon$ at every point. Because A3 includes the force
rates of a bending gradient, the transverse shear and interlaminar stresses of the
section's shear forces are part of the state. They are reported in section axes, in
material axes ($[11, 22, 33, 23, 13, 12]$, by the inverse of (R3.2)) and in wall axes
$[xx, ss, nn, sn, xn, xs]$, whose $\sigma_{nn}$, $\tau_{sn}$ and $\tau_{xn}$ are the
interlaminar stresses ([R7]). In a tilted element the wall axes turn with the ply's plane
($\mathbf{d}_1$, $\mathbf{s}$, $\mathbf{d}_1 \times \mathbf{s}$), so they stay its in-plane
and normal directions.

### 3.5 A section on the geometry kernel's mesh

The geometry kernel meshes a cut's material itself, in layered elements on the regions that
tile the section. It places layers in metres and knows no plies, so binding its mesh to
laminates (`SectionMesh.from_kernel`) takes three maps and builds no geometry.

**Plies.** `kernel_layer_split` gives the kernel each laminate's ply thicknesses
$t_1, \dots, t_n$ as the split of its wall's layer of thickness $h$. The kernel divides the
layer in the proportions $t_j/\sum_k t_k$, so the plies keep their own thicknesses only if
$\sum_k t_k = h$; a laminate more than `thickness_tol` off is refused. Sub-layer $j$ is then
ply $j$: both count from the inside of the section out on skins and caps, and from the
leading-edge face on webs.

**Angles.** Each wall element carries the kernel's wall direction $\mathbf{t}$ in the section
plane. With $\mathbf{s} = \mathbf{t}$,

\begin{equation*}
\alpha = \operatorname{atan2}(t_z, t_y),
\qquad
\mathbf{n} = \mathbf{x}\times\mathbf{s} = (-t_z,\ t_y) ,
\tag{R3.9}
\end{equation*}

and $\mathbf{n}$ is the kernel's stacking direction. The ply angle $\theta$ of (R3.1) is
therefore the laminate's own, with no change of sign. For a layup given in the kernel's
laminate frame, whose normal $\mathbf{e}_3$ may point the other way,
$\mathbf{n} = -\mathbf{e}_3$ makes $\mathbf{s} = -\mathbf{e}_2$: $\theta$ changes sign and the
plies are listed in reverse (`axes.ply_angle_from_laminate_frame`).

**Thickness velocities.** A node of the mesh is a function of the layer thicknesses. On a skin
or a cap it lies a depth below the outer mould line $\mathbf{r}_o$, and on a web at an offset
from the web's mid-line $\mathbf{r}_m$. For a node a fraction $f$ of the way through ply $i$,
counted from the outer face on a skin and along $\mathbf{n}$ on a web,

\begin{equation*}
\mathbf{r} = \mathbf{r}_o - c\Big(\sum_{k\,\text{outside}\,i} t_k + f\,t_i\Big)\mathbf{n}
\quad\text{(skin, cap)},
\qquad
\mathbf{r} = \mathbf{r}_m + \Big(\sum_{k<i} t_k + f\,t_i - \tfrac12\sum_k t_k\Big)\mathbf{n}
\quad\text{(web)},
\tag{R3.10}
\end{equation*}

with $c = 1$ except in the trailing-edge wedge, where the columns are shortened to fit.
$\mathbf{r}_o$, $\mathbf{r}_m$, $f$ and $c$ do not change with a thickness, so the velocity
$\mathbf{V}_j = \partial\mathbf{r}/\partial t_j$ that (R8.8) needs is

\begin{equation*}
\mathbf{V}_j = -c\,\phi_j\,\mathbf{n} \quad\text{(skin, cap)},
\qquad
\mathbf{V}_j = (\phi_j - \tfrac12)\,\mathbf{n} \quad\text{(web)},
\tag{R3.11}
\end{equation*}

where $\phi_j$ is the part of ply $j$ between the node and the face the count starts from: 0
before the ply, $f$ in it and 1 past it. The outer mould line does not move with a skin ply. A
web's foot slides along the skin with the web's face, and the nodes of a core take a smooth
extension of the velocities round it. A laminate bound to several walls has the sum of their
velocities, and the shares add up:
$\sum_j (t_j/h)\,\mathbf{V}_j = \partial\mathbf{r}/\partial h$.

**The other convention.** `SectionMesh.from_thin_walled` and `section_mesh_from_cut` hold a
skin's mid-line instead, $\mathbf{V}_j^{\text{mid}} = \mathbf{V}_j + \tfrac12\mathbf{n}$ on a skin
with $c = 1$. The two derivatives belong to two families of sections, which differ by the
whole wall moving inward by half the change of thickness:

\begin{equation*}
\frac{\partial\mathbf{K}}{\partial t_j}\bigg|_{\text{mould line}} =
\frac{\partial\mathbf{K}}{\partial t_j}\bigg|_{\text{mid-line}}
- \frac12\,\frac{\partial\mathbf{K}}{\partial\delta},
\qquad \delta \text{ an offset of the wall along } \mathbf{n} .
\tag{R3.12}
\end{equation*}

For a thin flat cap of axial stiffness $A$ per unit length and width $b$ at height $z_c$ the
offset term is elementary: $EI$ about the $y$ axis is $A b z_c^2$, so the mould-line
derivative is smaller by $A b z_c$. On a curved wall the offset also shortens the wall. A ply
that is made thicker on a blade whose outer shape is fixed follows the mould line.

### 3.6 The section's energy on its nodal unknowns

(R3.3) splits the displacement into the beam's motion and a warping. A beam whose section may
deform in any way needs no split. Let $\mathbf{U}(x)$ be the displacement of the free nodes,
rigid motions included. (R3.5) is then
$\boldsymbol\varepsilon = \mathbf{N}_x\,\mathbf{U}' + \mathbf{B}\,\mathbf{U}$, and per unit length

\begin{equation*}
W = \tfrac12
\begin{bmatrix}\mathbf{U}'\\ \mathbf{U}\end{bmatrix}^{\mathsf T}
\begin{bmatrix}\mathbf{K}_{xx} & \mathbf{K}_{xs}\\ \mathbf{K}_{xs}^{\mathsf T} & \mathbf{K}_{ss}\end{bmatrix}
\begin{bmatrix}\mathbf{U}'\\ \mathbf{U}\end{bmatrix},
\qquad
\begin{aligned}
\mathbf{K}_{xx} &= \textstyle\int \mathbf{N}_x^{\mathsf T}\mathbf{C}\,\mathbf{N}_x\,dA,\\
\mathbf{K}_{xs} &= \textstyle\int \mathbf{N}_x^{\mathsf T}\mathbf{C}\,\mathbf{B}\,dA,\\
\mathbf{K}_{ss} &= \textstyle\int \mathbf{B}^{\mathsf T}\mathbf{C}\,\mathbf{B}\,dA .
\end{aligned}
\tag{R3.13}
\end{equation*}

It is the integral of $\boldsymbol\varepsilon^{\mathsf T}\mathbf{C}\boldsymbol\varepsilon$ with no term
dropped, so it is never negative, whatever fields a beam keeps. On a tapered member
$\mathbf{U}'$ is the rate at fixed material point, $\mathbf{B}$ loses the drift
$\mathbf{r}'\cdot\nabla$ in the rows that hold $\partial/\partial x$, and $\mathbf{C}$ follows the tilted
fibre ([R9](R9_pretwist_taper.md) section 3.5).

**A rigid motion of a tapered element.** An element of length $\ell$ that interpolates $\mathbf{U}$
linearly between the nodes $\mathbf{r}_1$, $\mathbf{r}_2$ of its two ends takes, at its middle,
the mean of the two and their difference over $\ell$. A rotation about a transverse axis then strains
nothing only if the station's nodes are $(\mathbf{r}_1 + \mathbf{r}_2)/2$ and their rates
$(\mathbf{r}_2 - \mathbf{r}_1)/\ell$, which is `SolidSectionAnalysis.between`. The member's own section
at the middle, with its own rates, leaves an error where the outline is curved along the beam.

## 4. Algorithm

1. Build $\mathbf{C}$ at every quadrature point by (R3.1) and (R3.2).
2. Integrate (R3.6) element by element: quadratic elements, `T6` with a 7-point rule and
   `Q8` with 3 × 3 Gauss points, both exact to degree 5.
3. Eliminate tied nodes (where a meshed wall's end joins another wall's strip) and
   assemble the sparse system $\mathcal{K}$.
4. Factorise $\mathcal{K}$ once (sparse LU) and solve (R3.7) for the six unit forces.
5. Form $\boldsymbol\Phi$ and (R3.8); the centres and mass properties as in R2.

## 5. Implementation

`solid.SolidSectionAnalysis` (`stiffness`, `flexibility`, `classical_stiffness`,
`shear_centre`, `tension_centre`, `warping_constant`, `mass_properties`,
`point_stresses`, `stress_at`); `solid.SolidMaterial`, `solid.GeneralSolidMaterial`,
`solid.material_from_card` and `solid.material_axes` (R3.1, R3.2);
`solid.SectionMesh` (its `tilt`, `with_tilt` and `with_helical_fibres`) with its builders
(`from_thin_walled`, `from_gmsh`, `from_kernel`, `solid.structured`, `solid.from_geometry`);
`solid.from_kernel`: `kernel_layer_split`, `kernel_mesh_fields` (R3.9) and
`kernel_thickness_velocities` (R3.11).
**Comparing the two ends' strains.** One integration point at an element's middle does not see a motion that
alternates from node to node. A beam code that has to resist it compares the strains
$\mathbf{B}_i\mathbf{U}_i$ of the two ends. Each $\mathbf{B}_i$ is then taken on that end's own nodes, without the
drift. On the middle section a curved wall that bends without stretching would seem to stretch wherever its
curvature changes along the beam, against the membrane stiffness. `strain` and `stiffness` give $\mathbf{B}$ and
$\mathbf{C}\,dA$ at the section's points, with
$\mathbf{K}_{ss} = \mathbf{B}^{\mathsf T}(\mathbf{C}\,dA)\,\mathbf{B}$.

`solid.nodal_operators` and its `NodalOperators` (R3.13), with the mass, the rigid motions and
`SectionLoad`s on the same unknowns.
`SolidSection` reports the results in B by (R0.6).

## 6. Limits

- **Mesh convergence.** The result converges with the mesh; quadratic elements with a few
  rows per ply are needed for interlaminar stresses, and [V3](../v/V3_published_becas_vabs.md) gives the rates.
- **Ties.** `from_thin_walled(junctions="tie")` ties each later wall's end into the middle of
  the strip it meets. The strips overlap there, and the part of an end edge outside the
  master strip is pinned, so the joint is too stiff: distortional modes, long 3D extrusions
  and, on sections of several cells with a high in-plane Poisson's ratio, the shear stiffness,
  by an amount that does not fall with the wall thickness (D6 SM-022). The default mitres
  corners and stands webs on the face they meet, with shared nodes. It ties only a wall that
  ends against a thicker one, joints of four or more walls and joints with no room for this.
- **How the plies turn a corner is part of the section.** A wall that strains by
  $\varepsilon_{ss}$ along and $\varepsilon_{nn}$ through its thickness, with plies that turn
  with it round a mitred corner of turn $\theta$, changes the angle between the two walls by
  $(\varepsilon_{nn} - \varepsilon_{ss})\sin\theta$ with no stress, whatever its thickness:
  each side is a uniform strain, and the two agree on the bisector after that rotation. (It is
  the mechanism of spring-in, driven by Poisson strains.) With ±45° plies the two strains are
  far apart, and the rotation bends the walls of a multi-cell section enough to raise the shear
  stiffness of a two-cell box by about 20 %. Where flat walls are butted (`junctions="butt"`),
  the solid section is within a few percent of the thin-walled one, whose walls meet at a fixed
  angle.
- **Saint-Venant level.** Free warping, as R2; restrained warping is [R4].

## 7. Verification

- `tests/test_solid_section_mesh.py`: the shape functions; the quadrature exact to degree
  5; the material rotation conventions (R3.1); and the 3D material condensed to plane
  stress in wall axes recovering the thin-walled ply's $\bar{\mathbf Q}$ for any $\theta$ and
  $\alpha$, so the two engines put the fibres in the same place.
- `tests/test_solid_general_material.py`: an orthotropic material given as a $6\times6$,
  and zero tilt everywhere, give the section bit for bit; a homogeneous bar of a general
  material at any three angles stretches by $S'_{xx}/A$ (its compliance turned by
  (R3.2)) to 1e-10; the tilted axes, free strains and writers' refusals.
- `tests/test_solid_section_from_kernel.py`: on three layouts of an aerofoil section, the
  mesh's area against the kernel's regions (1e-4), each element's ply, material and angle,
  (R3.9)'s $\mathbf{n}$ against the kernel's stacking direction, the stiffness against
  `section_mesh_from_cut` (2 %), the thickness derivatives against sections moved along
  (R3.11) (2e-5), and the outer mould line at rest.
- (R3.12), measured once on the single-cell layout of that file: moving the skin inward by
  half a unit of thickness changes the flapwise stiffness by $-1.079\times10^7$ N m²/m, and the
  two meshers' derivatives differ by $-1.083\times10^7$ for the inner and for the outer ply.
  Edgewise they agree less well (3 % for the inner ply, 19 % for the outer one), because the
  two meshers close the trailing edge differently.
- `tests/test_nodal_operators.py`: (R3.13) strains nothing in a rigid motion of a tapered,
  laminated member (1e-12 of the stretching energy), gives a mode basis' stiffness and mass when
  projected on its fields (1e-9), and is never negative; the points' strains and stiffness give $\mathbf{K}_{ss}$ (1e-12); plain meshes
  and meshes with ties.
- `tests/test_isotropic_sections.py`: a solid rectangle against the isotropic closed
  forms, and its shear coefficient against 5/6.
- `tests/test_benchmark_becas_same_mesh.py`: BECAS on the same meshes, term by term.
- `tests/test_benchmark_vabs_becas.py`: every published BECAS and VABS validation case.
- [Example 08](../../examples/08_isotropic_sections/) (rectangles, mesh convergence,
  thick tubes), [example 11](../../examples/11_solid_sections_vs_becas_vabs/) and
  [example 16](../../examples/16_shear_coefficients/) (the shear coefficient: rectangles,
  a solid circle against the energy of Love's exact flexure solution, a thin tube, for
  Poisson's ratios from 0 to 0.49).

The measured errors are tabulated in [V2](../v/V2_becas_same_mesh.md) and [V3](../v/V3_published_becas_vabs.md).

## 8. References

{cite:t}`giavotto1983`; {cite:t}`blasques2012`.
