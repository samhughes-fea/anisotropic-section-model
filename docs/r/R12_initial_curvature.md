# R12 · Initial twist and curvature: the solid section on a curved beam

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
`_curved_solution`); `SolidSection(mesh, initial_curvature=)` and `SolidSection.from_cut`.
`SectionAnalysis.from_solid` records the rates in `initial_curvature` (contract v3.3).
Everything read from the quadrature points (stiffness, centres, mass, stresses, second-order
terms, axial points) uses the curved operators and weights; mass is per unit length of the
reference axis.

## 6. Limits

- Each rate times the section size must stay below 1 (`sqrt(g) > 0`): a point past the
  centre of curvature is refused.
- The GBT matrices and the layup derivatives of a curved section are refused for now; the
  Benscoter terms use the curved operators but have no check of their own yet.
- Material axes are those of the section frame (A2). A ply laid along the helical surface
  of a strongly twisted section turns by `atan(k1 r)` from them.
- The section is free to distort in its own plane, as in a long beam of constant rates. Thin
  flat walls then bow under the pressure that the turning of their own stresses puts on
  them: the von Kármán effect of a curved tube, and the curved-flange effect of a curved
  box. For walls of width `b` and thickness `t` it matters when `k b^2 / t` is of order 1:
  a 0.2 × 0.1 m box with 2 mm walls loses about 35 % of its bending stiffness at
  `R = 4` m. Where diaphragms or bulkheads hold the section's shape, the solved section is
  too soft.
- The station modifier `with_pretwist` refuses a section solved with its pretwist, so the
  rate is never counted twice.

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

## 8. References

{cite:t}`yu2002` for the curved and twisted beam; {cite:t}`giavotto1983` for the section
equations; {cite:t}`hodges2006`, §3.4, for the pretwisted strip.
