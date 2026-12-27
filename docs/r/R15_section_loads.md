# R15 · Lateral loads and body forces on the section

## 1. Problem

The central solutions of [R3](R3_solid_section.md) carry section forces that are constant
along the beam, or linear for the shears. A beam loaded along its length (pressure on a
skin, self-weight, centrifugal force) also has stresses and strains these cannot hold: the
transverse stress a pressure puts through a wall, the Poisson strain it leaves along the
beam, a tube's extension under internal pressure. This document gives them as particular
solutions on the section mesh: Giavotto's load-dependent solutions {cite:p}`giavotto1983`,
at one station ([D10](../d/D10_package_boundary.md)). It is P4 of the generalised section
model ([D9](../d/D9_roadmap.md)) and builds on the central space of
[R13](R13_section_spectrum.md).

## 2. Definitions and assumptions

1. **Frame, field and operators.** As in R13: `x` along the beam, `(y, z)` the mesh's axes,
   `g(y, z, x)` the section's whole displacement, `eps = B g + N_x g'`, and `E`, `G`, `M`
   of (R13.1).
2. **Load.** A force per unit length of the beam, as consistent nodal forces `f(x)` on the
   mesh: pressure on boundary edges (`int N^T t ds` with the traction `t = -p n` along the
   outward normal `n`) and body forces (`int N^T b dA`), uniform or linear in `x`:
   `f(x) = f_0 + x f_1`.
3. **Resultant.** `r = (sum f_x, sum z f_x, -sum y f_x, sum f_y, sum f_z, sum (y f_z - z f_y))`
   in the order `FORCES` (`N, M_y, M_z, V_y, V_z, T`), so beam equilibrium reads
   `F' = T_RATE F - r`.
4. **Assumptions.** A1 and A2 of R13: the section is straight and prismatic, and linear
   elastic.

## 3. Derivation

Stationary energy with the load's work `int f^T g dx` gives

\begin{equation*}
\mathbf E \mathbf g + \mathbf G \mathbf g' - \mathbf M \mathbf g'' = \mathbf f(x) .
\tag{R15.1}
\end{equation*}

On the pencil of R13 (`z = (g, L g')`, nondimensional `xi = x / L`, `B_` written
`B_o` in the equations) it reads `B_ z' = A z + c`, `c = (0, -f)`. Split `z = V a + p` along the central space `V` and its
complement. `Y` is the left central space, and the pair is deflating (R13 §3), so
`Y^T A p = Y^T B_ p = 0` and:

\begin{equation*}
\mathbf a' = \mathbf N \mathbf a + \mathbf h(\xi), \quad
\mathbf N = (\mathbf Y^{\mathsf T} \mathbf B_{\circ} \mathbf V)^{-1} \mathbf Y^{\mathsf T} \mathbf A \mathbf V, \quad
\mathbf h = (\mathbf Y^{\mathsf T} \mathbf B_{\circ} \mathbf V)^{-1} \mathbf Y^{\mathsf T} \mathbf c ,
\tag{R15.2}
\end{equation*}

\begin{equation*}
\mathbf B_{\circ} \mathbf p' = \mathbf A \mathbf p + \mathbf P_l \mathbf c, \qquad
\mathbf P_l = \mathbf I - \mathbf B_{\circ} \mathbf V (\mathbf Y^{\mathsf T} \mathbf B_{\circ} \mathbf V)^{-1} \mathbf Y^{\mathsf T} .
\tag{R15.3}
\end{equation*}

`N` is nilpotent (the Jordan chains of `lambda = 0` are at most four long), so for a load
polynomial in `xi` (R15.2) has the finite power series `a = sum xi^k / k! a_k`,
`a_{k+1} = N a_k + h_k`, with `a_0` free. On the complement `A` is invertible, so (R15.3)
has the polynomial solution `p = p_0 + xi p_1`:

\begin{equation*}
\mathbf A \mathbf p_1 = -\mathbf P_l \mathbf c_1, \qquad
\mathbf A \mathbf p_0 = \mathbf B_{\circ} \mathbf p_1 - \mathbf P_l \mathbf c_0 .
\tag{R15.4}
\end{equation*}

The free `a_0` is a central solution: six section forces and six rigid motions. Setting
the section forces at `x = 0` to zero fixes the forces. The rigid motions change no stress
or strain.

**Beam strains.** For a central state with forces `F`, the strain energy per unit length
is `F^T S F / 2` (R13.4). The beam strains are defined by work: `psi_i` of a state is its
mutual strain energy with the central state of unit force `F = e_i`,

\begin{equation*}
\psi_i = \int \boldsymbol\varepsilon_{e_i}^{\mathsf T} \mathbf C \boldsymbol\varepsilon \, dA ,
\tag{R15.5}
\end{equation*}

so `psi = S F` on every central state, and `F^T psi` is the work the section forces do.
For extension, bending and twist this equals the rigid fit of the axial displacement and
twist (checked to 1e-14). For the shears it is the energy-consistent strain of the
Timoshenko 6 x 6. A kinematic fit is not: its shear terms differ from `S` by 0.3 % on a
carbon rectangle with fibres along the beam and by 48 % with them at 30°. With the load solution at zero force,
(R15.5) gives the strain offset:

\begin{equation*}
\boldsymbol\psi = \mathbf S \mathbf F + \boldsymbol\psi_f .
\tag{R15.6}
\end{equation*}

## 4. Algorithm

1. Build `V` and `Y` (R13 §4, steps 1–3) and factorise the bordered matrix
   `[[A, B_ V], [Y^T B_, 0]]` once. It is nonsingular because the central space is the
   whole generalised null space of the pencil. Its solution with a right-hand side `r`
   that has `Y^T r = 0` is the complement solution of `A p = r`. The stiffness rows of `A`
   are larger than its identity rows by `|E|`, so they (and the border rows) are scaled to
   order one before the LU, followed by two steps of iterative refinement on the
   unscaled matrix. Without the scaling the solution loses about six digits.
2. Assemble `f_0` and `f_1` (the free coordinates of R3: `T^T f`), and solve (R15.4).
3. Form `h` and `N`, and pick `a_0` by least squares so that the section forces of
   `V a_0 + p_0` are zero. Run the power series of (R15.2) until it ends.
4. At `x = 0`: the stresses `C eps` at the quadrature points; `psi_f` from (R15.5); the
   displacement less its mass-weighted rigid fit; and `F'(0)`, which must equal `-r`.

## 5. Implementation

`solid/section_loads.py`:
- `SectionLoad` holds `force` and `rate`, each (n_nodes, 3) in the mesh's axes. Its
  builders are `pressure`, `body_force`, `gravity` and `centrifugal`, plus `resultant`,
  `+` and scaling.
- `boundary_edges` finds the outline edges; an edge whose nodes are all tied is inside the
  section and is left out.
- `SectionLoads(analysis).response(load)` returns a `LoadResponse` with `resultant`,
  `force_rate`, `strain_offset`, `displacement` and `stresses`.

The centrifugal load of a rotation `omega` about an axis `a` through the point
`x = -radius` of the beam axis is `rho omega^2 (r - (r . a) a)`, with
`r = (x + radius, y, z)`.

## 6. Limits

- Straight, curved, twisted and tapered sections (§6a, §6b); a tapered one to first order
  in the taper.
- Loads uniform or linear along the beam. Higher polynomials need only more terms of the
  series and of (R15.4), but nothing asks for them yet.
- Thermal, hygral and residual strains are not loads of this kind: they are
  [R14](R14_hygrothermal_sections.md)'s, with the ones that vary along the beam in its
  sections 3e and 3g.
- The strain offsets are small for slender beams (example 50). The load-dependent
  stresses are the part a ply check near a load needs.

## 6a. Curved and twisted sections

On a section solved with `initial_curvature` (R12) the same solve runs on the curved
operators, with the central space of the curved spectrum (R13 §6b). Its central part is no
longer nilpotent (eigenvalues 0 and $\pm i|\mathbf k|$), but the response at $x = 0$ needs
only the first two terms of its series, $\mathbf a_0$ (fixed by $\mathbf F(0) = 0$) and
$\mathbf a_1 = \mathbf N \mathbf a_0 + \mathbf h_0$, so nothing else changes.

The load is per unit length of the reference axis, with components in the turning section
frame. `SectionLoad` takes the beam's `initial_curvature` for that:

- the volume per unit length is $\sqrt g\,dA$, so body forces, gravity and centrifugal
  loads carry the metric $\sqrt g = 1 - y k_3 + z k_2$;
- the lateral surface per unit length is $\mathbf t \times \mathbf X_{,x}\,ds$ with
  $\mathbf X_{,x} = (\sqrt g, -k_1 z, k_1 y)$: a pressure's in-plane part grows by
  $\sqrt g$ and a twist inclines the surface, which gives it the axial part
  $k_1 (y t_y + z t_z)$.

A load fixed in space (gravity on a curved or twisted beam) turns in the section frame,
so it is not uniform there: give its local value and rate.

Checks (`tests/test_section_loads_curved.py`):

- a thick ring under internal pressure, $\nu = 0$: the response plus the central state of
  the ring's hoop force and moment is Lamé's state, to $3\times10^{-4}$ of the peak hoop
  stress at $R/h = 2$ ($6\times10^{-6}$ at $R/h = 10$, $2.8\times10^{-3}$ and
  $7.8\times10^{-4}$ at $R/h = 1$ on 16 and 32 element rows);
- a pressurised tube with a pretwist is the same body: the same strain offsets
  ($2\times10^{-11}$) and stresses (to the mesh's axisymmetry);
- $\mathbf F' = -\mathbf r$ for pressure, gravity and centrifugal loads on a section
  curved and twisted at once.

## 6b. Tapered sections

A tapered beam has no load solution polynomial in $x$: its operators change along it. To
first order in the taper the station's equation is the one of the tapered spectrum
(R13 §6d), with the load on the right,

$$
\tilde{\mathbf E}\mathbf g + \tilde{\mathbf G}\mathbf g' - \tilde{\mathbf M}\mathbf g''
- \mathbf C_{x,x}^T\mathbf g - \mathbf M_{x,x}\mathbf g'
+ x\,(\mathbf E_{,x}\mathbf g + \mathbf G_{,x}\mathbf g' - \mathbf M_{,x}\mathbf g'')
= \mathbf f(x),
\tag{R15.7}
$$

with $\tilde{\cdot}$ the station's operators with the fibre tilt and the warping's drift,
$\cdot_{,x}$ their rates at fixed material point (the station's own material stiffness),
and $\mathbf C_{x,x}^T$, $\mathbf M_{x,x}$ the terms the integration by parts along the
beam leaves. Write $\mathbf g = \mathbf g_0 + \mathbf g_1$ with $\mathbf g_0$ the
station's prismatic solution (§3, forces zero at $x = 0$ on the prismatic force map). The
correction solves the prismatic equation with the first-order terms of (R15.7) on
$\mathbf g_0$ as its load. That load is a polynomial in $x$ (for a straight beam; on a
curved one the series of §6a is carried to 16 terms, an error of order
$(|\mathbf k|/|\lambda|)^{16}$), so the same series and bordered solves give
$\mathbf g_1$. Its central constant is fixed by setting the tapered station's forces to
zero, $\mathbf F_t(\mathbf g_0 + \mathbf g_1)(0) = 0$ to first order.

**Strictly first order.** A product of two first-order terms, such as the fibre tilt's stiffness on $\mathbf g_1$, is
as large as terms that (R15.7) leaves out ($x^2\mathbf E_{,xx}$, $x\mathbf E_{,x}\mathbf g_1$). On a section stiff along
its fibres and soft in torsion each is a large torque ($EI_p/GJ$ is about 1500 for a 0.3 × 0.02 m fibre block), and
only their sum is small. None is therefore kept: $\mathbf g_1$ and the outputs' change are solved for a hundredth of the
taper and scaled up (`SolidSectionAnalysis._slight`, `SectionLoads._first_order`). The products that remain are a
hundredth of their size. For the same reason what the taper gives the load itself (`SectionLoad.from_taper`: the lean of a
pressed surface, the growth of the section) enters the equation of $\mathbf g_1$, not that of $\mathbf g_0$.

At the station the response then gives:

- the stresses $\tilde{\mathbf C}(\tilde{\mathbf B}\mathbf g + \mathbf N_x\mathbf g')$,
  tilted fibres and drift included;
- the strain offsets by work against the tapered section's own unit-force states
  (`SolidSectionAnalysis.point_strains` of the tapered section), so $\boldsymbol\psi =
  \mathbf S\mathbf F + \boldsymbol\psi_f$ holds with its tapered $\mathbf S$;
- `force_rate` as $\mathbf F_t \mathbf z' + \mathbf F_{t,x}\mathbf z$, the force map's
  own rate included. $\mathbf F'(0) = -\mathbf r$ now holds to second order in the taper.

The load on a tapered beam changes as the outline moves. `SectionLoad.pressure`,
`body_force`, `gravity` and `centrifugal` take `taper_rates`:

- a pressure acts on the surface swept by the edges, $\mathbf t \times \mathbf X_{,x}$ with
  $\mathbf X_{,x}$ gaining $(0, y', z')$, so a pressure gains the axial part
  $t_y z' - t_z y'$ per unit length of the edge (a widening section is pushed toward its
  wide end; over a closed outline it is $p\,dA/dx$);
- the load's `rate` gains the change of the nodal forces as the nodes move, the same edges
  and elements on moved meshes, with a pressure or body-force field read where they are.

Checks (`tests/test_section_loads_tapered.py`): the tapered body itself, solved along the
span on station meshes moved to each of 200 nodes of a 2 m prism (an off-axis block
0.3 × 0.1 m, $\theta = 30°$, its height shrinking and width growing), clamped at one end,
carrying its weight on a pressure along its bottom face. Mid-span, eight decay lengths from
each end, its stresses less the tapered section's central stresses for its forces, and
its beam strains less $\mathbf S\mathbf F$:

| taper scale | stresses, leading | stresses, first order | offsets, leading | offsets, first order |
|---|---|---|---|---|
| 0.5 | 8.9e-3 | 3.6e-3 | 1.5e-2 | 1.3e-2 |
| 0.25 | 3.5e-3 | 7.9e-4 | 4.1e-3 | 2.6e-3 |

(relative to the load's stresses and offsets; the body's own error is about 1.4e-4). The
first order's error falls as the square of the taper. Up to 0.22.0 some products of first-order terms were
kept, which made this case more accurate (1.4e-3 and 8.1e-4 at scale 0.5) and the next one wrong.
The twist of a 0.3 × 0.02 m fibre block under 1 bar all round, its stations turning at 0.02 rad/m, against the same
kind of body (1e-6 rad/m):

| growth per metre | body | first order | up to 0.22.0 |
|---|---|---|---|
| 0 | -22.96 | -23.06 | -25.4 |
| 5 % | -22.94 | -23.05 | -15.6 |

Also: $\mathbf F'(0) = -\mathbf r$ to second order, straight and curved, twisted and
tapered at once, and a nearly prismatic taper gives the prismatic response.

## 7. Verification

`tests/test_section_loads.py` and worked example 50:

- On every central state `psi = S F` to 1e-10, shears included, on an off-axis composite
  bar.
- **Lamé's tube** under internal pressure, open ends {cite:p}`timoshenko1970`: the axial
  strain `-2 nu A / E` to 1e-14, and the stresses within 0.42 % of `p` on 64 x 4 Q8 (falling
  with the mesh).
- **Timoshenko and Goodier's beam** under a uniform load on one edge (§22, plane stress, a
  200 x 2 mm strip) {cite:p}`timoshenko1970`: at the section with no moment or shear,
  `sigma_x = q (2 y^3 / 3 - 2 c^2 y / 5) / 2I` to 1e-4 `q` and
  `sigma_y = -q (y^3 / 3 - c^2 y + 2 c^3 / 3) / 2I` to 3e-4 `q`. The axial strain offset
  is `nu q / 2E`, and the curvature offset that of `(sigma_x - nu sigma_y) / E`, both to
  1e-7.
- **A thick cylinder spinning about its own axis**, in plane strain with free ends: the
  axial strain `-nu rho omega^2 (a^2 + b^2) / 2E` to 3e-7, and the stresses within 0.27 %
  of the peak.
- `F'(0) = -r` to 1e-10 for pressure, gravity and centrifugal loads on an off-axis
  composite section. Under a uniform load `psi - S F` is the same at `x = 0`, `0.5 L` and
  `2 L` to 1e-9.

## 8. References

{cite:p}`giavotto1983`, {cite:p}`timoshenko1970`.
