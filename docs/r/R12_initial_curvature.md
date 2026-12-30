# R12 · Initial twist and curvature: the section on a curved beam

## 1. Problem

A blade's sections sit on a reference axis that is twisted (pretwist) and curved
(prebend, sweep). The station modifiers of [R9](R9_pretwist_taper.md) add the leading
pretwist coupling to a straight section, keeping its warping. This document solves the
section on the curved and twisted beam itself, so the warping takes the rates into
account and nothing is truncated in the rate times the section size. It is the
variational asymptotic method's treatment of initial twist and curvature
{cite:p}`yu2002`, written in Giavotto's form {cite:p}`giavotto1983` on the existing 2D
mesh ([R3](R3_solid_section.md), [0008](../decisions/0008-one-general-engine.md)). The rates
are numbers at one station; the turning of the frame along the span is the beam
element's ([D10](../d/D10_package_boundary.md)).

## 2. Definitions and assumptions

1. **Frames.** The solver works in the engine frame of R3: `x` along the beam, section
   coordinates `(y, z)`. The public argument `initial_curvature = (k_X, k_Y, k_Z)` is in
   B; the engine rates are `(k1, k2, k3) = (-k_Z, -k_Y, -k_X)` (a reflection, so
   pseudo-vectors change sign, [D10](../d/D10_package_boundary.md)).
2. **Curved frame.** The section frame `b_i(x)` turns along the reference axis as
   `b_i' = k x b_i`, `k = k1 b_1 + k2 b_2 + k3 b_3`: `k1` is the twist rate, `k2` and `k3`
   the curvatures.
3. **Assumption A1.** The rates are constant along the beam near the station, as the
   Saint-Venant solution needs.
4. **Assumption A2.** Strains are small and linear. Material axes are given in the section
   frame `b_i`, as for the straight section.

## 3. Derivation

A point at `(y, z)` is at `R = r(x) + y b_2 + z b_3`. Its base vector along the beam is

\begin{equation*}
\mathbf g_1 = \sqrt{g}\,\mathbf b_1 + k_1(-z\,\mathbf b_2 + y\,\mathbf b_3),
\qquad \sqrt{g} = 1 - y\,k_3 + z\,k_2 ,
\tag{R12.1}
\end{equation*}

and the dual base gives the derivative along the beam of a field `u` with components in
`b_i`:

\begin{equation*}
\partial_s \mathbf u = \frac{1}{\sqrt g}\left(\mathbf u' + \mathbf k\times\mathbf u
+ k_1 (z\,\mathbf u_{,y} - y\,\mathbf u_{,z})\right).
\tag{R12.2}
\end{equation*}

With the section's rigid motion carried by the beam strains `psi` and the warping `g`, the
3D strains of R3, `eps = Z psi + B g + N_x g'`, become

\begin{equation*}
\boldsymbol\varepsilon = \frac{1}{\sqrt g}\,Z\boldsymbol\psi
+ \left(B + \frac{1}{\sqrt g}\,R_k\right)\mathbf g + \frac{1}{\sqrt g}\,N_x\,\mathbf g',
\tag{R12.3}
\end{equation*}

where `R_k` places the `k` part of (R12.2) acting on the warping into the rows `xx`, `xy`,
`xz` (as `N_x` places `g'`). The volume element is `sqrt(g) dA dx`. Equilibrium of the beam
in the turning frame is

\begin{equation*}
\mathbf F' = -\mathbf k\times\mathbf F,\qquad
\mathbf M' = -\mathbf k\times\mathbf M - \mathbf e_1\times\mathbf F,
\qquad\text{so}\qquad F' = T_k F,\quad T_k = T - [\mathbf k\times] .
\tag{R12.4}
\end{equation*}

The warping equation of R3, `E g + R psi = -(Cx - Cx^T) g' + L psi' + M_x g''`, now has
operators from (R12.3) and `g' = G T_k F`, `g'' = G T_k^2 F`. For a straight beam `T` is
nilpotent (`T^2 = 0`) and the two-level solution of R3 is exact. With rates `T_k` is not, so
the warping `G` and strains `P` per unit force solve

\begin{equation*}
S X - N_1 X T_k - N_2 X T_k^2 = J,
\tag{R12.5}
\end{equation*}

with `S` the saddle matrix of R3, `N_1`, `N_2` the `g'` and `g''` terms, `X = [G; P;
lambda]` and `J` the unit forces. The flexibility is the energy of the solution,
`int Phi^T C Phi sqrt(g) dA` with `Phi = Z P + B G + N_x G T_k` in the operators of (R12.3).

## 4. Algorithm

1. Build every quadrature point's operators from (R12.3) and its weight `sqrt(g) w`.
2. Assemble `E`, `Cx`, `R`, `L`, `A` as in R3, plus `M_x = int N_x^T C N_x`.
3. Solve (R12.5) for the six columns at once: `(I x S - T_k^T x N_1 - (T_k^2)^T x N_2)
   vec(X) = vec(J)`, one sparse system six times the size of R3's.
4. Integrate the flexibility; invert it for the stiffness.

## 5. Implementation

`solid.SolidSectionAnalysis(mesh, initial_curvature=)` (`_curved`, `_rate_map`,
`_curved_solution`); `SolidSection(mesh, initial_curvature=)` and `SolidSection.from_kernel_mesh`.
`SectionAnalysis.from_solid` records the rates in `initial_curvature` (contract v3.3).
Everything read from the quadrature points (stiffness, centres, mass, stresses, second-order
terms, axial points) uses the curved operators and weights; mass is per unit length of the
reference axis.

## 6. Limits

- Each rate times the section size must stay below 1 (`sqrt(g) > 0`): a point past the
  centre of curvature is refused.
- The GBT matrices of a curved section are refused (R5 section 3.10); the Benscoter terms
  use the curved operators but have no check of their own yet. The layup derivatives of a
  curved 2D-meshed section come from its operator (R8 section 3.9), and those of a curved
  thin-walled section's stiffness, flexibility and mass from the ring model (R8 section 3.17).
- Material axes are those of the section frame (A2) unless the mesh tilts them. A ply laid
  along the helical surface of a twisted section is tilted by `atan(k1 r_s)` out of its wall
  plane, `r_s` the point's position along the wall direction: the skin a wall sweeps
  contains `s` and `x + k1 r_s n`. `SectionMesh.with_helical_fibres(initial_curvature)`
  sets that tilt per element (R3.1), opt-in, until the geometry kernel supplies exact
  fibre angles. Fibres stiff along `1`, the strip's width held by `E2` and every other
  modulus a thousandth then follow the helical-fibre model of section 7 as the isotropic
  strip does (within 0.1 % up to `k b = 0.5`, 1.1 % at `k b = 1`), where fibres left in the section
  frame lose 36 % to 89 % of the axial stiffness
  (`tests/test_solid_general_material.py`).
- The section is free to distort in its own plane, as in a long beam of constant rates. Thin
  flat walls then bow under the pressure that the turning of their own stresses puts on
  them: the von Kármán effect of a curved tube, and the curved-flange effect of a curved
  box. For walls of width `b` and thickness `t` it matters when `k b^2 / t` is of order 1:
  a 0.2 × 0.1 m box with 2 mm walls loses about 35 % of its bending stiffness at
  `R = 4` m. Where diaphragms or bulkheads hold the section's shape, the solved section is
  too soft.
- The station modifier `with_pretwist` refuses a section solved with its pretwist, so the
  rate is never counted twice.

## 6a. Curved or twisted and tapered at once

A blade station is pretwisted, prebent and tapered at once. `initial_curvature` and
`taper_rates` together solve it as one section (P6a of the generalised section model).
The tapered solve of [R9 §3.5](R9_pretwist_taper.md) carries over with the curved
operators in place of the straight ones:

- the operators' rates along the beam at fixed material point (`_taper_rates`) carry the
  metric, which moves with the point, $\sqrt g\,' = z' k_2 - y' k_3$, so
  $(\mathbf Z/\sqrt g)' = \mathbf Z'/\sqrt g - \mathbf Z \sqrt g\,'/g$, the same for
  $\mathbf N_x/\sqrt g$, and the weight grows as $\sqrt g\,\mathrm{tr}\,\mathbf G + \sqrt g\,'$;
- the twist's gradient term $k_1 (z\,\partial_y - y\,\partial_z)$ of $\mathbf R_k$ moves with
  the point and with the turning gradient $-\mathbf G^{\mathsf T}\nabla$;
- the drift $\mathbf r'\cdot\nabla$ of the warping sits in the rows of $d/dx$, so it is
  divided by $\sqrt g$ as they are, and the fibre turns from $\mathbf b_1$ to the material
  line's slope $(\sqrt g, y', z')$;
- the forces turn with the frame, $\mathbf F' = \mathbf T_k \mathbf F$, in the taper's three
  solves.

Still first order in the taper and exact in the rates. Checks
(`tests/test_solid_curved_tapered.py`):

- a curved strip of depth tapering by a quarter over 6 m, $R = 3$ m, against a
  plane-stress model of the whole arch: the slab energy to $3\times10^{-6}$, where adding
  the curvature's and the taper's changes to the straight section separately misses
  $7.5\times10^{-5}$ and the curved prismatic stations $8.5\times10^{-4}$;
- a cone (a tapered tube) with a pretwist of 0.3 rad/m is the same body as without it: the
  stiffnesses agree to $3\times10^{-7}$ isotropic and $2\times10^{-8}$ with fibres along the axis
  (their tilt follows the cone), where the taper changes them by 6 to 19 %;
- rates tending to zero give the tapered and the curved sections.

## 7. Verification

`tests/test_solid_initial_curvature.py`:

- a curved bar in pure bending, in both planes, against the exact plane-elasticity
  solution (Golovin) with `nu = 0`, at `R / h` = 2, 5 and 50: within `1e-6` (measured
  `2e-8` at `R / h = 2`, where the straight section is 0.9 % off);
- a thin circular tube curved in its plane against von Kármán's pipe-bend flexibility
  factor `(10 + 12 l^2) / (1 + 12 l^2)`, `l = t R / (r^2 sqrt(1 - nu^2))`: within 1 %
  (measured 0.2 % at `l` = 1 and 0.1 % at 2);
- a thin pretwisted strip against the extension–twist coupling `E k b^3 t / 12` and the
  twist stiffening `E k^2 b^5 t / 80` of the pretwisted strip {cite:p}`hodges2006`, and
  against `with_pretwist` (R9.2): within `1e-3 + (k b)^2`;
- zero rates give the straight section bit for bit; the mass per unit length of an offset
  curved bar; the contract field and the refusals.

Worked example 41 runs the same checks over wider ranges (R / h from 1 to 100, pipe factors
1 to 5), and follows the pretwisted strip past Rosen's first-order terms with the
helical-fibre model, whose terms carry the factor $\cos^4$ of the helix angle: at $\nu = 0$ the
solved section matches it within 0.2 % up to $k b = 0.5$ and 1.1 % at $k b = 1$, where the
strip's EA has fallen by 14 % and `with_pretwist`, first order by construction, stays at
Rosen's values.

## 8. The thin-walled section

`ThinWalledSectionAnalysis(section, laminates, initial_curvature=)` solves a thin-walled
section on the same curved and twisted beam (`thin_walled.initial_curvature`). It takes the
strains of (R12.3) through a Kirchhoff wall, so it is a theory, not a mesh of the solid:

1. **Wall strains.** A wall point at `rho` with tangent `t`, normal `n = e_x x t`,
   `r_t = rho . t` and `r_n = rho . n` sits on a helix. Along the wall surface its strains
   gain, to first order in the rates times the section size,

   $$
   \begin{aligned}
   \delta\varepsilon_{xx} &= k_1\,(r_t^2\varphi + r_t\,\mathbf n\cdot\boldsymbol\gamma + r_n w_{,s}) + k_2 u_z - k_3 u_y,\\
   \delta\gamma_{xs} &= k_1\,(r_n\varepsilon_{ss} + r_t\beta - u_n) + (k_3 t_y - k_2 t_z)\,w,
   \end{aligned}
   \tag{R12.6}
   $$

   and the wall curvatures the matching through-thickness terms (an order `(t/b)^2`
   smaller). `u` is the in-plane displacement of the wall mid-lines, `beta = du_n/ds`, and
   `sqrt(g)` divides the strains that carry `d/dx` and weights the area, as in R12.3.
2. **Ring.** The mid-lines move in the section plane as a ring of frame elements, with each
   wall's full `ABD`, `eps_ss = du_s/ds` and `kappa_ss = -d2u_n/ds2`, as in the straight section
   (R2 section 3.10). The ring carries the walls'
   Poisson contraction into (R12.6), and it lets the section distort under the pressure of
   its own turning stresses: von Kármán's ovalisation of a curved tube and the torsional
   softening of a twisted closed cell, where the shear flow on each twisted wall presses it
   by about `2 k1 q`. Its mean translation and rotation are held at zero.
3. **Solution.** The warping, the ring and the beam strains solve (R12.5) with the
   operators of points 1 and 2 (Bartels–Stewart in the Schur basis of `T_k`).
4. **Zero rates.** At zero rates this model is the standard straight section, whose
   stiffness the curved one approaches as the rates go to zero. A section kept rigid in its
   plane (`hoop="free"`) differs from it: there the stiffness is the straight section's plus
   this model's change from zero rates to `k`, so that zero rates give the straight section.

Measured against the solid section on the same walls (`tests/test_thin_walled_initial_curvature.py`
and the scripts of the pull request). First-order terms are `(K(k) - K(-k)) / 2k`, scaled by
`sqrt(K_ii K_jj)` of the straight section; the error is the largest error over the largest term:

| Section (walls) | Pretwist | Flap curvature | Edge curvature |
|---|---|---|---|
| Box 0.4 × 0.2 m, isotropic 4 mm, `nu = 0.3` | 1.5 % | 3.8 % | 0.3 % |
| I-section, isotropic | 0.1 % | 0.6 % | 3.3 % |
| Channel, UD glass | 2.0 % | 0.9 % | 0.9 % |
| Box, foam sandwich | 6 % | 5.5 % | 6 % |
| Box, quasi-isotropic glass `[0/45/-45]s` | 9 % (`"straining"` corners: 1 %) | 3 % (1 %) | 10 % (3 %) |
| Box, `[45/-45]s` glass | 27 % (3 %) | 2 % (1 %) | 11 % (3 %) |
| Channel, quasi-isotropic glass | 35 % (`V_y` term) | 2 % | 4 % |

Isotropic walls, and walls with their plies along or across the beam, are within 4 % of the largest term on a closed cell.
**Closed cells with off-axis plies are not, because the ring keeps its corners rigid.** Such a laminate contracts far more
along the wall than through its thickness, so a corner of the real section changes its angle under extension and twist,
by an amount that does not fall with the thickness ([R2](R2_coupled_thin_walled.md) section 3.13). The walls between the corners bend with it, and the shear
flow works on that movement to first order in the rate. Open sections have no shear flow round a cell, and agree.
The extension–twist term per unit rate on the 0.4 × 0.2 m box, over the 2D section's:

| Walls | This section, or `WallMesh` with rigid corners | `WallMesh(corners="straining")` |
|---|---:|---:|
| Isotropic; carbon `[0/90]s` | 1.03; 1.05 | –; 1.03 |
| Carbon `[0/45/-45]s` | 0.87 | 1.02 |
| Carbon `[30]4`, a uniform wall | 0.72 | 0.98 |
| Carbon `[45/-45]s` | 0.55 | 1.02 |
| E-glass `[45/-45]s`; `[30]4` | 0.84; 0.88 | 1.02; 1.01 |

The ratios are the same for walls of 1 mm and 4 mm, and a finer 2D mesh, down to half a wall thickness at the corners,
moves them by about 2 % at most. The change of the torsional stiffness in proportion to the rate (it changes sign with the stacking order) needs that finer mesh: with elements longer than
the wall is thick at the corners it came out nearly twice too large. In the brackets of the table above are the errors with `"straining"` corners
against the finer mesh. For a closed cell with off-axis plies solve the 2D section, or `WallMesh` with `corners="straining"`.

A GBT section that changes along the beam (`from_thin_walled(gbt_modes=, gbt_neighbours=, gbt_step=)`, [R5](R5_gbt.md) section 3.12) sees the turning
too, if its neighbours are cut in fixed axes. Its untwist per unit tension, warping and four distortion modes free, over the 2D section's on the
0.4 m × 0.2 m box at 0.01 rad/m is 1.07 with 8 mm aluminium walls, 1.08 with carbon `[0/90]s`, 0.88 with `[0/45/-45]s`, 0.83 with `[30]4` and 0.55
with `[45/-45]s`: right for isotropic and 0/90 walls, and too small with other plies for the same reason, its corners are rigid.

At finite rates the ring gives the solid section's distortion:

| Check | Solid section | Thin-walled |
|---|---|---|
| Twisted isotropic box, `GJ` change at `k_Z` = 0.02 / 0.05 rad/m | −1.6 % / −9.3 % | −1.9 % / −10.9 % |
| Twisted quasi-isotropic glass box, at 0.02 / 0.05 / 0.2 rad/m | −3.7 % / −19 % / −79 % | −4.1 % / −21 % / −80 % |
| Twisted foam sandwich box, at 0.05 / 0.2 rad/m | −0.5 % / −7.7 % | −0.2 % / −3.4 % |
| Curved tube, von Kármán factor at `l` = 1 / 2 | 1.634 / 1.167 (exact) | 1.633 / 1.167 |

The torsional softening of a twisted closed cell grows as `(k b^2 / t)^2`: a box 0.4 m wide
with 2 mm walls loses 6 % of its `GJ` at 0.02 rad/m, with 8 mm walls 0.4 %. `with_pretwist`
(R9.2) has none of it, and on a closed cell its extension–twist coupling is 2.3 times the
solved one (0.43 of it is solved, 0.44 in the solid); on an open I-section the two agree within
1 %. The modifier warns where it is off (D6 SA-005).

**Walls that end at each other's faces.** With `junctions="faces"` (R2 §3.11) the ring ends
each wall at the same face as the straight section, hangs its end from the same joint by the
same rigid arm and lets the same feet slip. The arm's share of an end's warping (the beam's
shear and twist over the arm, the joint's movement along the beam, the slip) is a warping
like the nodes' own, so it takes the warping terms of (R12.6) and no metric. At zero rates
the ring is then the straight section to round-off. On a box with 70 mm caps and webs
leaning 24° the first-order terms of the stiffness in the rates are within 3 % of the 2D
section's for twist and both curvatures (upright under 120 mm caps within 5 %); with the walls run to
the section points they are 4 %, 14 % and 39 % off.

Limits of the thin-walled section, besides those of section 6:

- The ring walls are Kirchhoff: a sandwich ring distorts more than it lets it (the foam box
  above has half the solid section's softening), as with the GBT modes before
  `wall_theory="mindlin"` (R5 §3.5).
- Corners are rigid: on closed cells with off-axis plies the first-order terms of a pretwist are up to 45 % off (above).
- Not `hoop="restrained"`. Wall strains, stresses, the Benscoter and third-order data and the GBT
  matrices of a curved thin-walled section are refused; its stiffness, flexibility and mass
  have their layup derivatives (R8 section 3.17). The second-order terms and axial points stay the straight section's.

## 9. References

{cite:t}`yu2002` for the curved and twisted beam; {cite:t}`giavotto1983` for the section
equations; {cite:t}`hodges2006`, §3.4, for the pretwisted strip.
