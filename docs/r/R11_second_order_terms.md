# R11 · Second-order, buckling and Brazier terms for beam codes

## 1. Problem

Every stiffness ASM computes is linear: the section responds in proportion to its
strains. A beam code still needs more than that to follow a blade under large
deflection, to buckle it, or to stiffen it under a preload. Those effects come from
the section's stresses doing work through quadratic strains: an axial preload acting on
the twist (the trapeze or Wagner effect), compressed walls acting on their own
in-plane motion (local and distortional buckling), and the beam curvature acting on
the walls once the section has flattened (Brazier ovalisation). Each of these is an
integral over one section, so ASM computes it; the solve along the span that uses it is
1d-fem's ([D10](../d/D10_package_boundary.md)). This document lists those section terms,
what each one is, and which beam solve reads it. It derives nothing new: the derivations
are in the sections they cite.

## 2. Definitions and assumptions

1. **Frame B.** Section strains `axes.STRAINS`, section forces `axes.FORCES`, section
   points `(X, Y)` ([R0](R0_notation.md)).
2. **Prebuckling state.** A section force `F` (or a GBT strain state `E`) gives a stress
   field over the section through the linear analysis of [R2](R2_coupled_thin_walled.md),
   [R3](R3_solid_section.md) or [R5](R5_gbt.md). The terms below are linear in that
   state, so ASM stores them per unit force or strain.
3. **Assumption A1.** Material is linear elastic and strains are small; rotations may be
   moderate (the beam code's corotational frame carries the large ones).
4. **Assumption A2.** The section does not change its stiffness under load: Brazier
   flattening is represented by the GBT distortional modes the section carries, not by a
   new section analysis of the deformed shape.

## 3. Derivation

### 3.1 Second-order terms of the rigid section

The fibre at `(X, Y)` moved by the rigid in-plane motion of the section has the
quadratic axial strain `1/2 |d'|^2`. Its work against the axial stress of a section
force `F` gives, per length, the seven resultants

\begin{equation*}
\mathbf{g} = [N,\; S_X,\; S_Y,\; W,\; V_X,\; V_Y,\; Q_r] = G\,\mathbf{F},
\tag{R11.1}
\end{equation*}

with `S_X = int sigma X dA`, `S_Y = int sigma Y dA`, the Wagner term
`W = int sigma r^2 dA` about the reference axis, and the shear-flow resultants `V_X`,
`V_Y`, `Q_r` of the transverse shear. `G` is `SectionAnalysis.geometric_terms` (7 × 6);
`benscoter_geometric_terms` and `third_order_geometric_terms` are the same terms per
unit warping and third-order strain. `W` is the trapeze effect: an axial tension `N`
stiffens the twist by `W`, which for a homogeneous section is `N I_p / A`, and for a
composite one is the integral of its own stress, couplings included.

### 3.2 The quartic term

At moderate rotation the axial strain `1/2 |d'|^2` also does work against itself. Its
energy `1/2 int E (1/2 |d'|^2)^2 dA` needs the axial stiffness over the section, which
`axial_points` carries as a quadrature `[X, Y, k]` with `sum k f = int E f dA`. The
same points give the pretwist coupling of [R9](R9_pretwist_taper.md).

A `from_isotropic` section is known by $A$, $I_{XX}$ and $I_{YY}$ only, which do not fix the
fourth moments the quartic term needs. Its points are the $3\times3$ Gauss points of the
rectangle with the section's radii of gyration, of sides $b = \sqrt{12 I_{XX}/A}$ along $Y$ and
$h = \sqrt{12 I_{YY}/A}$ along $X$, with weights that sum to $E A$ (D6 SA-004). Then
$\int E\,dA = E A$, $\int E\,Y^2 dA = E I_{XX}$ and $\int E\,X^2 dA = E I_{YY}$ exactly, and

\begin{equation*}
\int Y^4 dA = \frac{9}{5}\frac{I_{XX}^2}{A}, \qquad
\int X^4 dA = \frac{9}{5}\frac{I_{YY}^2}{A}, \qquad
\int X^2 Y^2 dA = \frac{I_{XX} I_{YY}}{A} .
\tag{R11.5}
\end{equation*}

These are exact for a solid rectangle, whatever its sides, and an estimate for any other section.
Against the true $\int r^4 dA$ they give

| Section | Points / true |
|---|---:|
| solid rectangle | 1 |
| solid circle, or a thin-walled square box | 1.05 |
| thin round tube | 1.40 |
| thin cross with equal arms | 0.78 |

No section has less than $I_p^2/A$, which the thin round tube has, so the points are never more than
1.8 times too large. There is no bound the other way: a section with some of its area far out has more.
Where the quartic term matters, build the section from its walls or a 2D mesh.

### 3.3 GBT geometric terms: local and distortional buckling

With the in-plane motion `q = [u_X, u_Y, theta_Z, a(M)]` of the rigid section and its
distortional modes, the quadratic wall strains `eps_xx = 1/2 |d'|^2` and
`gamma_xs = d' . d_s` work against the prebuckling membrane resultants `N_xx`, `N_xs` of
a GBT strain state `E`:

\begin{equation*}
\tfrac12\,\mathbf{q}'^\top X(E)\,\mathbf{q}' + \mathbf{q}'^\top Y(E)\,\mathbf{q},
\qquad X = \int N_{xx}\,\Pi^\top\Pi\,ds,\qquad Y = \int N_{xs}\,\Pi^\top\Pi_{,s}\,ds .
\tag{R11.2}
\end{equation*}

The rigid rows repeat (R11.1) on the GBT stresses, which carry shear lag and restrained
warping; the mode rows are the classical GBT geometric matrices
{cite:p}`schardt1994,silvestre2002`. `gbt_geometric_terms(m, p)` returns `(X, Y)`.

### 3.4 Brazier terms

A distortional mode `k` moves a wall point by `d_k a_k`, so the beam curvature
`kappa = (kappa_X, kappa_Y)` strains the moved fibre by `e_B = sum_k a_k g_k . kappa`.
With the wall's axial resultant of the GBT strains and its axial stiffness `A_11`:

\begin{equation*}
\sum_k a_k\,\boldsymbol\kappa^\top T_k E
+ \tfrac12 \sum_{kl} a_k a_l\,\boldsymbol\kappa^\top Q_{kl}\,\boldsymbol\kappa,
\qquad T = \int \mathbf{g}\,N_{xx}\,ds,\qquad Q = \int A_{11}\,\mathbf{g}\,\mathbf{g}^\top ds .
\tag{R11.3}
\end{equation*}

Compressed walls bow towards the neutral axis and the bending stiffness falls
{cite:p}`brazier1927`. `gbt_brazier_terms(m, p)` returns `(T, Q)`.

## 4. Algorithm

Each term is integrated once, when the section is built, at the quadrature points of the
engine that built it: the walls' Gauss points for a thin-walled section, the 2D
elements' for a solid one. They are stored per unit force or strain, so a beam code
multiplies them by its own state at each of its Gauss points.

## 5. Implementation

| Term | `SectionAnalysis` field or method | Computed by | Read by (1d-fem) |
|---|---|---|---|
| (R11.1) | `geometric_terms`, `benscoter_geometric_terms`, `third_order_geometric_terms` | thin-walled and solid analyses | geometric stiffness of every beam: linear buckling, P-delta, prestressed vibration, the rotating frame's centrifugal stiffening; the corotational elements' cubic terms |
| (R11.2) quartic | `axial_points` | both engines | the corotational elements' quartic (Wagner) term |
| (R11.3) GBT | `gbt_geometric_terms` | `CrossSectionModes.geometric_tensor` (thin-walled and solid) | `LinearGBTBeamElement3D.linear_geometric_stiffness_matrix`: local, distortional and global buckling in one eigenproblem |
| Brazier | `gbt_brazier_terms` | `CrossSectionModes.brazier_tensor` (thin-walled and solid) | `CorotationalGBTBeamElement3D`: Brazier flattening under large bending |
| Brazier on a mode basis | `mode_basis.brazier` (contract 3.19) | `solid.section_dynamics.brazier_terms` ([R17](R17_section_dynamics.md) section 3.9) | the general mode element's corotational core (1d-fem E3) |

## 6. Limits

- The terms are those of the section's linear stress field; the section is not
  re-analysed in its deformed shape (A2). Flattening is as good as the distortional
  modes carried: enough modes to represent the ovalisation are needed.
- Thin-walled walls are Kirchhoff plates, so their own transverse shear is absent from
  the GBT and Brazier terms (U7). Thick walls and sandwich cores are better served by the
  solid engine.
- The corotational GBT element uses the Brazier terms but not the mode rows of (R11.2),
  so post-buckling of local and distortional modes is not followed there (1d-fem).

## 7. Verification

These terms are checked where a beam uses them, in 1d-fem: the thin-walled and solid
engines' second-order and GBT terms against each other (`test_solid_section_analysis.py`,
`test_gbt_buckling.py`), GBT local, distortional and global buckling
(`test_gbt_buckling.py`, `validation/gbt_2d_box`), Brazier's long tube
{cite:p}`brazier1927` (`test_gbt_brazier.py`) and a solid box flattening
(`test_nonlinear_solid_box.py`). In ASM, `tests/test_solid_layup_sensitivity.py` checks the
layup derivative of `geometric_terms` against finite differences.
[Example 43](../../examples/43_second_order_terms/) checks each term against a closed form:
the Wagner term $N I_p/A$ on six sections and the Wagner coefficient of a T-section
(R11.1); every moment of `axial_points` up to the fourth (R11.2); the GBT geometric matrix
under a uniform strain against $E/\rho$ times the in-plane mass (R11.3); and the
ovalisation and $1.5\,\zeta$ stiffness drop of Brazier's long tube at small $\zeta$ (R11.3).

## 8. References

{cite:t}`brazier1927` for the flattening of a bent tube; {cite:t}`schardt1994` and
{cite:t}`silvestre2002` for GBT buckling; {cite:t}`hodges2006` for the second-order beam
terms.
