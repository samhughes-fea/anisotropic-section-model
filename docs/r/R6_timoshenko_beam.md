# R6 · Exact Timoshenko and Euler–Bernoulli beams

## 1. Problem

A section analysis ([R1](R1_thin_wall.md)–[R3](R3_solid_section.md)) ends with a
$6 \times 6$ stiffness. To check it against a shell or solid model, or to show what
it means for a blade, the examples need the response of a straight beam with that
section under end and distributed loads. This document derives `TimoshenkoBeam`, a
prismatic beam whose elements are exact for any fully coupled $6 \times 6$, and its
Euler–Bernoulli limit. It is one of the package's three frozen reference beams;
solving along a real blade span belongs to 1d-fem ([D10](../d/D10_package_boundary.md)).

## 2. Definitions and assumptions

1. **Frame and order.** The beam lies along $Z$ of frame B ([R0](R0_notation.md)); the
   code writes $z$ for the span coordinate. Section forces and strains are in BeamDyn
   order {cite:p}`wang2015`,

   \begin{equation*}
   \mathbf{f} = [F_X, F_Y, N, M_X, M_Y, M_Z]^\top,
   \qquad
   \boldsymbol\psi = [\gamma_X, \gamma_Y, \varepsilon, \kappa_X, \kappa_Y, \kappa_Z]^\top,
   \tag{R6.1}
   \end{equation*}

   with $\gamma_X = u_X' - \theta_Y$, $\gamma_Y = u_Y' + \theta_X$, $\varepsilon = u_Z'$
   and $\boldsymbol\kappa = \boldsymbol\theta'$. The nodal unknowns are
   $\mathbf{d} = [u_X, u_Y, u_Z, \theta_X, \theta_Y, \theta_Z]^\top$.
2. **Section law.** $\mathbf{f} = \mathbf{K}\boldsymbol\psi$ with a symmetric $6\times6$
   $\mathbf{K}$ about the beam's reference axis; the beam uses the compliance
   $\mathbf{C} = \mathbf{K}^{-1}$, taken from the symmetric part of the input.
3. **Assumption A1.** Linear statics, small displacements and rotations.
4. **Assumption A2.** Prismatic: $\mathbf{K}$ is the same at every $z$.
5. **Assumption A3.** Loads are point forces and moments at nodes and loads per unit
   length that are uniform over whole elements.

## 3. Derivation

### 3.1 Transport of section forces

Let a section lie a distance $a$ inboard of a point where the forces $\mathbf{f}_b$ act.
Equilibrium of the free body between them moves the forces unchanged and adds the
moment of the force about the section, $(0, 0, a) \times \mathbf{F}$:

\begin{equation*}
\mathbf{f}(a) = \mathbf{T}(a)\,\mathbf{f}_b,
\qquad
\mathbf{T}(a) = \mathbf{I} + a\,(\mathbf{e}_5\mathbf{e}_1^\top - \mathbf{e}_4\mathbf{e}_2^\top),
\tag{R6.2}
\end{equation*}

so $M_X(a) = M_X - aF_Y$ and $M_Y(a) = M_Y + aF_X$; $\mathbf{e}_k$ is the $k$-th unit vector
of $\mathbb{R}^6$. A uniform load $\mathbf{q}$ per unit length over the length $a$
outboard of the section has the resultant

\begin{equation*}
\mathbf{f}_q(a) = a\,\mathbf{q} + \tfrac{a^2}{2}\,(q_X\,\mathbf{e}_5 - q_Y\,\mathbf{e}_4).
\tag{R6.3}
\end{equation*}

### 3.2 Element flexibility

Take an element of length $h$ from node $a$ to node $b$, clamped at $a$, with the
end force $\mathbf{f}_b$ at $b$. The complementary energy is
$\tfrac12\int_0^h \mathbf{f}^\top\mathbf{C}\,\mathbf{f}\,da$ with $\mathbf{f}$ from (R6.2).
Castigliano's theorem gives the end displacement

\begin{equation*}
\mathbf{d}_b = \mathbf{F}\,\mathbf{f}_b,
\qquad
\mathbf{F} = \int_0^h \mathbf{T}(a)^\top\,\mathbf{C}\,\mathbf{T}(a)\,da .
\tag{R6.4}
\end{equation*}

No interpolation of the displacement enters: (R6.4) is exact for any $\mathbf{C}$,
including every shear, extension–twist and bending–twist coupling. The integrand
is quadratic in $a$.

### 3.3 Element stiffness

With node $a$ free as well, the end displacement relative to the rigid motion carried
from $a$ is $\mathbf{d}_b - \mathbf{T}(h)^\top\mathbf{d}_a$; $\mathbf{T}^\top$ carries a
rigid displacement, as $\mathbf{T}$ carries a force, by the principle of virtual work.
Invert (R6.4), $\mathbf{K}_{bb} = \mathbf{F}^{-1}$, and balance the element: the force
at $a$ is $-\mathbf{T}(h)\mathbf{f}_b$. The nodal forces are

\begin{equation*}
\begin{bmatrix}\mathbf{f}_a\\ \mathbf{f}_b\end{bmatrix}
= \mathbf{D}\,\mathbf{K}_{bb}\,\mathbf{D}^\top
\begin{bmatrix}\mathbf{d}_a\\ \mathbf{d}_b\end{bmatrix},
\qquad
\mathbf{D} = \begin{bmatrix}-\mathbf{T}(h)\\ \mathbf{I}\end{bmatrix},
\tag{R6.5}
\end{equation*}

so $\mathbf{K}_e = \mathbf{D}\mathbf{K}_{bb}\mathbf{D}^\top$, symmetric and with the
six rigid-body modes as its null space.

### 3.4 Distributed load

Clamp the element at $a$ and load it with $\mathbf{q}$. The section at distance $a$ from
$b$ carries $\mathbf{f}_q(a)$ of (R6.3), so by the unit-load method the free end moves by

\begin{equation*}
\mathbf{d}_q = \int_0^h \mathbf{T}(a)^\top\,\mathbf{C}\,\mathbf{f}_q(a)\,da ,
\tag{R6.6}
\end{equation*}

a cubic integrand. The end force that holds $b$ in place, and the force at $a$ that then
balances the element, are

\begin{equation*}
\mathbf{f}_b^{0} = -\mathbf{K}_{bb}\,\mathbf{d}_q,
\qquad
\mathbf{f}_a^{0} = -\mathbf{T}(h)\,\mathbf{f}_b^{0} - \mathbf{f}_q(h),
\tag{R6.7}
\end{equation*}

and the consistent nodal loads are $\mathbf{P}_e = -[\mathbf{f}_a^{0};\ \mathbf{f}_b^{0}]$.

### 3.5 Assembly and recovery

Assemble $\mathbf{K}_e$ and $\mathbf{P}_e$ with the nodal loads, apply the supports, and
solve. Inside element $e$ the end force follows from the nodal displacements,

\begin{equation*}
\mathbf{f}_b = \mathbf{K}_{bb}\,(\mathbf{d}_b - \mathbf{T}(h)^\top\mathbf{d}_a - \mathbf{d}_q),
\tag{R6.8}
\end{equation*}

the section forces at a distance $a$ inboard of $b$ are
$\mathbf{T}(a)\mathbf{f}_b + \mathbf{f}_q(a)$, the strains are
$\boldsymbol\psi = \mathbf{C}\,\mathbf{f}$, and the displacement at $s$ from node $a$ is
the rigid motion of $a$ plus the integrated strain,

\begin{equation*}
\mathbf{d}(s) = \mathbf{T}(s)^\top\mathbf{d}_a + \int_0^s \mathbf{T}(s-t)^\top\,\mathbf{C}\,\mathbf{f}(t)\,dt .
\tag{R6.9}
\end{equation*}

All three are exact, not interpolated.

### 3.6 The Euler–Bernoulli limit

Set the shear rows and columns of $\mathbf{C}$ to zero. The shear strains vanish, so
$u_X' = \theta_Y$ and $u_Y' = -\theta_X$, while the shear forces stay as reactions of
equilibrium. Extension, bending and torsion keep their compliance from the
$6 \times 6$, which is the compliance of the four strains with the shear forces zero.
A $4 \times 4$ stiffness $[N, M_X, M_Y, M_Z]$ is inverted directly and padded the same way.

## 4. Algorithm

1. Symmetrise $\mathbf{K}$, invert it to $\mathbf{C}$; zero the shear block for
   `shear=False` or a $4\times4$ input.
2. For each element, evaluate (R6.4) and (R6.6) by composite Simpson's rule with
   16 intervals. The integrands are at most cubic in $a$, so the rule is exact.
3. Form $\mathbf{K}_e$ (R6.5) and $\mathbf{P}_e$ (R6.7); assemble with the nodal loads.
4. Partition into free and fixed degrees of freedom, move prescribed values to the
   right-hand side, solve, and form the reactions $\mathbf{K}\mathbf{U} - \mathbf{F}$.
5. Recover forces, strains and displacements with (R6.8) and (R6.9).

## 5. Implementation

`beam.TimoshenkoBeam` (`_transport` (R6.2), `_load_resultant` (R6.3),
`_element_flexibility` (R6.4), `_element` (R6.5)–(R6.7), `solve`) and
`beam.BeamSolution` (`section_forces`, `strains`, `displacement` (R6.8)–(R6.9),
`reaction`); `beam.euler_bernoulli_beam` (§3.6). A load at $(x, y)$ off the axis adds
its moment $\mathbf{r}\times\mathbf{F}$ in `add_force` and `add_distributed`.

## 6. Limits

- A1: linear statics. No geometric stiffness, buckling or dynamics; those are 1d-fem's.
- A2: prismatic. Pretwist and taper modify the section at a station ([R9]), not this beam.
- A3: distributed loads are uniform per element; refine the mesh for a varying load.
- Warping restraint is not modelled; use `RestrainedTorsionBeam` ([R4](R4_restrained_torsion.md))
  or `GeneralizedBeam` ([R5](R5_gbt.md)).
- Supports and point loads must sit on nodes (`with_nodes_at`); the beam must be
  supported against every rigid-body motion or `solve` raises `ValueError`.

## 7. Verification

`tests/test_timoshenko_beam.py`: the cantilever tip deflection under a tip force
against $PL^3/3EI + PL/kGA$ (`test_cantilever_tip_force`); a uniform load exact with
one element (`test_uniform_load_exact_with_one_element`) and on a simply supported
span; the Euler–Bernoulli limit (`test_euler_bernoulli_drops_the_shear`); a coupled
$6\times6$ whose response does not change with the mesh
(`test_coupled_stiffness_is_mesh_independent`); and the moment of an off-axis force.
[Example 04](../../examples/04_box_spar_bending_axial/),
[example 09](../../examples/09_composite_box_couplings/) and
[example 10](../../examples/10_coupled_torsion/) use the beam to turn section
stiffnesses and couplings into tip deflection, twist and extension.

The measured errors are tabulated in [V5](../v/V5_beams_beamdyn.md).

## 8. References

{cite:t}`wang2015` for the BeamDyn order.
