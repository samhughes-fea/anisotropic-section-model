# R0 · Notation, frames and bibliography

This document fixes the symbols, frames, units and typographic rules used by every R
document, derives the conversions between the package's frames, and holds the
bibliography for all four manuals. A symbol defined here keeps its meaning
everywhere; a document that needs a new symbol adds it to the table in the same
change.

## 1. Problem

The section solvers compute in one frame and order, the public classes report in
another, and the geometry kernel and shell models supply points in a third. Every
derivation in the R manual is written in the solvers' frame; this document defines
it and derives the maps to the others, so that no other document restates them.

## 2. Definitions and assumptions

1. **Units.** SI throughout: m, N, Pa, kg. Ply angles are given in degrees to every
   public function and converted to radians on entry; angles in equations are
   radians.
2. **Vectors and matrices.** Bold lower case for column vectors
   ($\boldsymbol\psi$, $\mathbf{F}$), bold upper case for matrices ($\mathbf{K}$,
   $\mathbf{T}$). A prime is the derivative along the beam axis, $(\cdot)' =
   \partial(\cdot)/\partial x$.
3. **Equation numbers.** Equations are numbered within their document and carry the
   document key: (R2.4) is the fourth numbered equation of R2.
4. **Citations.** Author and year, for example {cite:t}`giavotto1983`. Full entries
   are listed at the end of this document.
5. **The engine frame A** (Figure R0.1). It was called E in earlier releases; the letter
   E is the geometry kernel's laminate frame, so this manual uses A. The beam axis is $x$, the section lies in
   the $(y, z)$ plane, and $(x, y, z)$ is right-handed. Rotations follow the
   right-hand rule. Every derivation from R1 to R9 is written in this frame, which
   is the frame of the `thin_walled` and `solid` solvers and of
   `section_analysis.SectionAnalysis`.
6. **The public frame B**, the geometry kernel's blade frame: $X$ flapwise towards
   the suction side, $Y$ edgewise towards the trailing edge, $Z$ along the beam from
   root to tip, right-handed. It is BeamDyn's blade frame {cite:p}`wang2015`.
7. **The swapped order S**, the kernel's Cartesian order: $(x_S, y_S, z_S) = (Y, X,
   Z)$. Section cuts and shell meshes are built in it.

```{mermaid}
flowchart LR
    S["S: kernel cuts, shell meshes<br/>(x_S, y_S, z_S) = (Y, X, Z)"] -->|"relabel, (R0.3)"| A["A: section solvers, SectionAnalysis<br/>(x, y, z) = (Z, Y, X)"]
    S -->|"reflect, (R0.5)"| B["B: public classes, BeamDyn<br/>(X, Y, Z)"]
    A -->|"from_engine, (R0.6)"| B
```

*Figure R0.1. The three frames and the maps between them (`axes`).*

## 3. Derivation

### 3.1 Generalised strains and forces in A

The section moves as a rigid body, warps out of its plane and may deform in it (R2). Its axial
displacement is $u_x = u - y\,\theta_z + z\,\theta_y$ plus warping, and its in-plane
displacements are $u_y = v - z\,\theta_x$ and $u_z = w + y\,\theta_x$ plus that movement. The generalised
strains and the work-conjugate section forces are

\begin{equation*}
\boldsymbol\psi =
\begin{bmatrix} \varepsilon \\ \kappa_y \\ \kappa_z \\ \gamma_{xy} \\ \gamma_{xz} \\ \phi \end{bmatrix}
=
\begin{bmatrix} u' \\ \theta_y' \\ \theta_z' \\ v' - \theta_z \\ w' + \theta_y \\ \theta_x' \end{bmatrix},
\qquad
\mathbf{F} =
\begin{bmatrix} N \\ M_y \\ M_z \\ V_y \\ V_z \\ T \end{bmatrix}
=
\int_A
\begin{bmatrix} \sigma_{xx} \\ z\,\sigma_{xx} \\ -y\,\sigma_{xx} \\ \tau_{xy} \\ \tau_{xz} \\ y\,\tau_{xz} - z\,\tau_{xy} \end{bmatrix}
dA .
\tag{R0.1}
\end{equation*}

The section stiffness $\mathbf{K}$ relates them, $\mathbf{F} = \mathbf{K}\boldsymbol\psi$,
about the section origin. These are `axes.ENGINE_STRAINS` and `axes.ENGINE_FORCES`.
With no distributed load, beam equilibrium gives $N' = V_y' = V_z' = T' = 0$ and

\begin{equation*}
M_y' = V_z, \qquad M_z' = -V_y,
\qquad\text{so}\qquad \mathbf{F}' = \mathbf{T}_r\,\mathbf{F},
\tag{R0.2}
\end{equation*}

where $\mathbf{T}_r$ is zero except $T_{r,24} = 1$ and $T_{r,33} = -1$ (rows and columns
counted from 0 in the order of (R0.1)). This is `thin_walled.section_analysis.T_RATE`.

### 3.2 From A to the swapped order

The engine's $(x, y, z)$ are the swapped order's $(z_S, x_S, y_S)$: a cyclic
relabelling, which keeps right-handedness and so needs no sign change. The swapped
strains are $[\gamma_x, \gamma_y, \varepsilon, \kappa_x, \kappa_y, \kappa_z]_S$, BeamDyn's
order, and entry $i$ of the swapped vector is entry $p_i$ of the engine vector, with

\begin{equation*}
\mathbf{p} = (3, 4, 0, 1, 2, 5),
\qquad
\boldsymbol\psi_S = \mathbf{P}\,\boldsymbol\psi,\quad P_{i, p_i} = 1 .
\tag{R0.3}
\end{equation*}

This is `axes.FROM_ENGINE`. A matrix maps as $\mathbf{K}_S = \mathbf{P}\mathbf{K}\mathbf{P}^\top$.

### 3.3 From the swapped order to B

The swapped order exchanges $X$ and $Y$, which is a reflection: its determinant is
$-1$. Points and forces, which are polar vectors, swap their first two components.
Moments, rotations, curvatures and twist rates are axial vectors: under a reflection
$\mathbf{R}$ an axial vector maps as $\det(\mathbf{R})\,\mathbf{R}$, so they swap and
change sign. With

\begin{equation*}
\mathbf{R}_{XY} = \begin{bmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 1 \end{bmatrix},
\tag{R0.4}
\end{equation*}

the generalised vectors map by

\begin{equation*}
\boldsymbol\psi_B = \mathbf{S}\,\boldsymbol\psi_S,
\qquad
\mathbf{S} = \begin{bmatrix} \mathbf{R}_{XY} & \mathbf{0} \\ \mathbf{0} & -\mathbf{R}_{XY} \end{bmatrix},
\qquad
\mathbf{K}_B = \mathbf{S}\,\mathbf{K}_S\,\mathbf{S}^\top .
\tag{R0.5}
\end{equation*}

$\mathbf{S}$ is `axes.SWAPPED_TO_B`; it is its own inverse. A warping degree of freedom,
the seventh entry of a Vlasov stiffness, is a twist rate's derivative and so changes
sign too. A section point maps by $\mathbf{R}_{XY}$ alone (`axes.point_from_swapped`).

### 3.4 From A to B

Composing (R0.3) and (R0.5),

\begin{equation*}
\boldsymbol\psi_B = \mathbf{S}\mathbf{P}\,\boldsymbol\psi,
\qquad
\mathbf{F}_B = \mathbf{S}\mathbf{P}\,\mathbf{F},
\qquad
\mathbf{K}_B = (\mathbf{S}\mathbf{P})\,\mathbf{K}\,(\mathbf{S}\mathbf{P})^\top .
\tag{R0.6}
\end{equation*}

$\mathbf{S}\mathbf{P}$ is orthogonal, so the same matrix maps strains and forces and
the strain energy $\tfrac12\boldsymbol\psi^\top\mathbf{K}\boldsymbol\psi$ is unchanged.
Entry by entry, $\boldsymbol\psi_B = [\gamma_{xz}, \gamma_{xy}, \varepsilon, -\kappa_z,
-\kappa_y, -\phi]$: engine section coordinates $(y, z)$ are B's $(Y, X)$, and the B
curvatures $\kappa_X, \kappa_Y$ and twist rate $\kappa_Z$ are the engine ones with
their signs changed. These are `axes.from_engine` and `axes.to_engine`.

### 3.5 Moving the reference point

A stiffness about the origin moves to a reference point $\mathbf{p} = (y_0, z_0)$ by
the rigid change of the strains. The axial strain at $\mathbf p$ adds the curvatures'
contribution over the offset, and the shear strains at $\mathbf p$ add the twist
rate's rotation of the offset:

\begin{equation*}
\boldsymbol\psi_{\mathbf p} = \mathbf{G}\,\boldsymbol\psi,
\qquad
\mathbf{G} = \mathbf{I} + \mathbf{N},
\quad
N_{0,1} = z_0,\ N_{0,2} = -y_0,\ N_{3,5} = -z_0,\ N_{4,5} = y_0 .
\tag{R0.7}
\end{equation*}

The strain energy is the same in either description, so
$\mathbf{K} = \mathbf{G}^\top\mathbf{K}_{\mathbf p}\mathbf{G}$ and, since
$\mathbf{N}^2 = \mathbf{0}$ gives $\mathbf{G}^{-1} = \mathbf{I} - \mathbf{N}$,

\begin{equation*}
\mathbf{K}_{\mathbf p} = (\mathbf{I} - \mathbf{N})^\top\,\mathbf{K}\,(\mathbf{I} - \mathbf{N}) .
\tag{R0.8}
\end{equation*}

`thin_walled.section_analysis.translation_matrix` is $\mathbf{G}$ and `stiffness_about`
evaluates (R0.8) in A; `axes.stiffness_about` applies it and then (R0.6).

### 3.6 Twist

The twist $\theta$ of a station is in degrees, positive when the leading edge moves
towards the pressure side (towards feather), as BeamDyn's `initial_twist` and
windIO's `outer_shape.twist`. Seen from the tip that turns the section clockwise, so
as a rotation about $+Z$ it is $-\theta$, and a section twisted by $\theta$ is the
untwisted one turned by

\begin{equation*}
\mathbf{K}_\theta = \mathbf{Q}_6(-\theta)\,\mathbf{K}_0\,\mathbf{Q}_6(-\theta)^\top,
\qquad
\mathbf{Q}_6(\alpha) = \begin{bmatrix} \mathbf{Q}(\alpha) & \mathbf{0} \\ \mathbf{0} & \mathbf{Q}(\alpha) \end{bmatrix},
\tag{R0.9}
\end{equation*}

with $\mathbf{Q}(\alpha)$ the rotation by $\alpha$ about $Z$ (`axes.rotation6`). The
geometry kernel's own twist input is nose up, $\tau = -\theta$
(`axes.twist_from_kernel`).

## 4. Algorithm

Each public class converts at its edges: a section cut or shell mesh is read in S and
its points mapped by $\mathbf{R}_{XY}$; the solvers compute in A; results leave by
(R0.6), about the reference point the caller asks for (R0.8). Nothing else in the
package spells out a frame change.

## 5. Implementation

`anisotropic_section_model.axes`: `FROM_ENGINE`, `TO_ENGINE`, `SWAPPED_TO_B`,
`from_engine`, `to_engine`, `from_swapped`, `to_swapped`, `point_from_swapped`,
`point_to_swapped`, `stiffness_about`, `mass_matrix`, `rotation6`,
`to_beamdyn_frame`, `twist_from_kernel`, `twist_to_kernel`. The functions accept a
vector of six or more entries or a square matrix; entries beyond the sixth (warping)
are axial and change sign with $\mathbf{S}$.

## 6. Limits

The maps are exact. They assume a straight beam axis at the station; the frame's
turning along a curved or twisted beam is the beam code's, not the section's.

## 7. Verification

`tests/test_axes.py` checks that `from_engine` and `to_engine` are inverse and keep
the strain energy, that $\mathbf{S}$ is its own inverse and matches the kernel's own
reflection, that moments in B are right-handed, and that the rigid-section mass
matrix keeps its form in B. `tests/test_beamdyn_export.py` checks (R0.9): a twisted
cut gives the untwisted local matrices, and the kernel's twist is the negative of
the public one. The V manual collects these checks.

## 8. Symbols

| Symbol | Meaning | Unit | Defined in |
|---|---|---|---|
| $x, y, z$ | Engine frame A: beam axis $x$, section $(y, z)$ | m | §2 |
| $X, Y, Z$ | Public frame B: flapwise, edgewise, root to tip | m | §2 |
| $\boldsymbol\psi$ | Generalised strains $[\varepsilon, \kappa_y, \kappa_z, \gamma_{xy}, \gamma_{xz}, \phi]$ | 1, 1/m | (R0.1) |
| $\mathbf{F}$ | Section forces $[N, M_y, M_z, V_y, V_z, T]$ | N, N m | (R0.1) |
| $\mathbf{K}$, $\mathbf{C}$ | Section stiffness and flexibility, $\mathbf{C} = \mathbf{K}^{-1}$ | N, N m, N m² | (R0.1) |
| $\mathbf{T}_r$ | Force-rate map of beam equilibrium | 1/m | (R0.2) |
| $\mathbf{P}$, $\mathbf{S}$ | A to swapped relabelling; swapped to B reflection | – | (R0.3), (R0.5) |
| $s$, $n$ | Contour coordinate along a wall; distance through the wall | m | [R1](R1_thin_wall.md) |
| $\mathbf{t}$, $\mathbf{n}$ | Unit wall tangent and normal | – | R1 |
| $t$ | Wall thickness | m | R1 |
| $E t$, $G t$ | Axial and membrane shear stiffness of a wall | N/m | R1 |
| $q$ | Shear flow | N/m | R1 |
| $\omega$ | Warping function (sectorial coordinate) | m² | R1 |
| $E\Gamma$ | Warping stiffness | N m⁴ | R1 |
| $\mathbf{A}, \mathbf{B}, \mathbf{D}$ | Laminate extension, coupling and bending stiffness | N/m, N, N m | [R2](R2_coupled_thin_walled.md) |
| $\mathbf{k}_w$ | Condensed wall law | – | R2 |
| $\hat{\mathbf w}$ | Nodal warping | m | R2 |
| $\boldsymbol\Phi$ | Strain per unit section force | – | R2 |
| $\mathbf{g}$ | 3D warping of a solid section | m | [R3](R3_solid_section.md) |

## 9. Bibliography

```{bibliography}
```
