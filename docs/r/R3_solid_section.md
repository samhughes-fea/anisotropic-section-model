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
`solid.material_from_card` and `solid.material_axes`, `solid.bond_matrix` (R3.1, R3.2);
`solid.SectionMesh` (its `tilt`, `with_tilt` and `with_helical_fibres`) with its builders
(`from_thin_walled`, `from_gmsh`, `solid.structured`, `solid.from_geometry`).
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
