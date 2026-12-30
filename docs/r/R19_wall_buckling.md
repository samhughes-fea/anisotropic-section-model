# R19 · Local buckling of a section's walls

## 1. Problem

A thin wall under compression or shear buckles long before its plies fail. This document gives
the multiple of one load at which the walls of a section first do so, with the wavelength along
the beam, the wall that causes it and the shape. It is an optional check of one section: no
stiffness, mass or stress uses it, and it holds no limit, safety factor or knock-down.

Buckling of the beam as a whole and the GBT buckling of a member are 1d-fem's; panels and
blades with ribs are shell-fem's.

## 2. Definitions and assumptions

1. **Frame.** The wall frame of [R2](R2_coupled_thin_walled.md): $x$ along the beam, $s$ along the wall and
   $n = x \times s$. A fibre at height $n$ moves by $(u + n\beta_x,\; v + n\beta_s,\; w)$.
2. **A1.** The section is prismatic over a wave, and the load on it constant: no taper, no change of the
   section forces along the wave.
3. **A2.** Walls are flat strips. A curved skin is drawn in flat pieces.
4. **A3.** Linear buckling of a perfect wall: no imperfection, no bending of the walls before buckling, no
   strength after it.
5. **A4.** Walls shear through their thickness as first-order plates (FSDT), with the shear stiffness of
   their own layers.
6. **A5.** The wall forces before buckling are the section's Saint-Venant ones ([R7](R7_stress_recovery_failure.md)).

## 3. Derivation

### 3.1 One wave along the beam

Every motion is one wave with a complex amplitude over the section,

$$
\mathbf d(x, s) = \operatorname{Re}\left[\mathbf q(s)\, e^{ikx}\right], \qquad k = \pi / a, \tag{R19.1}
$$

with $a$ the half-wavelength. A real $\mathbf q$ is a buckle whose nodal lines run straight across the
wall. Shear, and the couplings $D_{16}$ and $D_{26}$, skew the nodal lines: the phase of $\mathbf q$
then changes along $s$. A single sine cannot do that and gives loads that are too high.

The wall strains of (R19.1) are

$$
\begin{aligned}
\varepsilon_{xx} &= ik\,u, & \varepsilon_{ss} &= v_{,s}, & \gamma_{xs} &= u_{,s} + ik\,v, \\
\kappa_{xx} &= ik\,\beta_x, & \kappa_{ss} &= \beta_{s,s}, & \kappa_{xs} &= \beta_{x,s} + ik\,\beta_s, \\
\gamma_{xn} &= ik\,w + \beta_x, & \gamma_{sn} &= w_{,s} + \beta_s, & &
\end{aligned} \tag{R19.2}
$$

so $\boldsymbol\varepsilon = (\mathbf B_0 + ik\mathbf B_1)\,\mathbf q$ and the energy per unit length is
$\tfrac14\mathbf q^{\mathsf H}\mathbf K(k)\,\mathbf q$ with

$$
\mathbf K(k) = \int (\mathbf B_0 + ik\mathbf B_1)^{\mathsf H}
\begin{bmatrix} \mathbf{ABD} & \\ & \mathbf S \end{bmatrix} (\mathbf B_0 + ik\mathbf B_1)\, ds
= \mathbf K_0 + ik\,\mathbf K_1 + k^2\,\mathbf K_2 . \tag{R19.3}
$$

Membrane and bending go together through the whole $\mathbf{ABD}$, coupling included. So a wall whose
laminate is off its reference line, or not symmetric, needs no reduced stiffness, and a body drawn on
other lines has the same load up to the overlap of its corners.

### 3.2 Work of the wall forces

As in [R11](R11_second_order_terms.md) section 3.3, the wall forces $N$ (tension positive) work on the slopes of the
motion in the section plane, $\mathbf d_\perp = (v, w)$:

$$
\mathbf q^{\mathsf H}\mathbf G(k)\,\mathbf q = \int N_{xx} k^2 |\mathbf d_\perp|^2 + N_{ss}\,|\mathbf d_{\perp,s}|^2
+ 2 N_{xs}\operatorname{Re}\left[(ik\,\mathbf d_\perp)^{\mathsf H}\mathbf d_{\perp,s}\right] ds . \tag{R19.4}
$$

The walls buckle at the lowest positive $\lambda$ of

$$
\left(\mathbf K(k) + \lambda\,\mathbf G(k)\right)\mathbf q = \mathbf 0 . \tag{R19.5}
$$

Both matrices are Hermitian and $\mathbf K$ is positive definite for $k > 0$, so $1/\lambda$ is the largest
eigenvalue of $-\mathbf G$ on $\mathbf K$. If it is not positive nothing buckles. Reversing the wave conjugates
both, so $k > 0$ covers every wave.

### 3.3 Core shear in sandwich walls

$\mathbf S$ is what makes a sandwich wall buckle early. For a long wall with simply supported edges that is
equally stiff in all directions, (R19.2) to (R19.5) have the closed form

$$
N(a) = \frac{1}{k^2}\,\frac{D K^2}{1 + D K / S}, \qquad K = k^2 + (\pi / b)^2 . \tag{R19.6}
$$

With $S \to \infty$ it is the thin plate's. As $k \to \infty$ it tends to $S$: the wall's faces slide past each
other over a very short wave (shear crimping), so no compression above $S$ can be carried whatever the panel's
width.

$\mathbf S$ must come from the shear stress that balances the layers' own stresses
(`FSDTModel("equilibrium")` of the laminate model). For thin faces $d$ apart on a core $t_c$ thick that is
$G_c d^2 / t_c$. The usual factor 5/6 on the sum of the layers counts the faces' shear stiffness, is many times
too stiff for a foam core, and gives loads that are too high, on the unsafe side. `core_shear` therefore does not
use the `shear_correction` of the `WallLaminate`.

A face that wrinkles by itself on the core has a wave as short as the core is deep. FSDT keeps cross lines
straight and cannot show that; it is a separate check.

### 3.4 Where walls meet

Walls share $u$, the displacement in the section plane and the turn $\theta$ about $x$, with $\beta_s = -\theta$. The
lean $\beta_x$ of two walls at an angle is about two different axes. It is shared only between walls that run on
into each other within 15 degrees, and is each wall's own at a corner. In a thin wall this changes nothing,
because $\beta_x = -ikw$ follows from the shared displacement. In a sandwich wall it leaves out the corner's hold
on the core, which errs on the safe side.

### 3.5 Springs

What fills the section behind a wall can be given as a stiffness per area $k_f$, which adds
$\int k_f |w|^2\,ds$ to (R19.3). A constant is right for foam that is shallow against the wavelength.
Deep foam is softer for longer waves; for a half space that the wall can slide on,

$$
k_f(a) = \frac{\pi E_f}{2\,(1 - \nu_f^2)\,a}, \tag{R19.7}
$$

which is why a spring can be a function of $a$. The caller chooses it. Foam that is a layer of the wall's
laminate is in $\mathbf{ABD}$ and $\mathbf S$ already and must not be given again as a spring; a wall with both warns.

### 3.6 Which wavelength

The lowest load over all wavelengths is the answer only for a plate with held edges. A section's load goes on
falling as the wave grows: its walls buckle, then the section distorts, then it buckles as a column. So the
search needs a bound, and there is no default:

- **`longest`**, the rib spacing for example. Every half-wave up to it is tried, not only whole fractions of it.
- **`hold_joints`**, which stops the points where walls meet from moving in the section plane. Only the walls
  buckle then. Distortion is left out, so for the same range the load is never the lower of the two.

`at_longest` tells that the lowest load was at the end of the range, and a longer wave may buckle earlier.

A bound on the wavelength is not a support at the ribs. Under compression alone, with no $D_{16}$, $D_{26}$ or
shear, waves of $a = L/m$ are zero at the ribs and the result is that of simple supports there. With them it is an
approximation whose error is not measured yet.

## 4. Algorithm

1. Each wall is cut into strips (four by default). In a strip $u$, $v$, $w$ and $\beta_x$ are cubic and $\beta_s$ is
   quadratic, so $\gamma_{xn}$ and $\gamma_{sn}$ can vanish exactly and thin walls do not lock.
2. The wall forces are read at each strip's four Gauss points.
3. $\mathbf K_0, \mathbf K_1, \mathbf K_2$ and the three parts of $\mathbf G$ are integrated once.
4. (R19.5) is solved on 16 half-waves per decade, and the best is refined between its neighbours.
5. The wall reported is the one whose forces do the most work on the mode.

## 5. Implementation

`thin_walled.wall_buckling`: `Strips` holds sections 3.1 to 3.5 on plain arrays, `Strips.lowest` section 3.6,
`core_shear` section 3.3 and `wall_buckling` reads a `ThinWalledSectionAnalysis` and its section forces.

## 6. Limits

- Straight walls with `junctions="points"`. `"faces"` is refused for now.
- Curved skins are stiffer against buckling than their flat pieces show when the pieces are few.
- Webs that stand on foam have wrong shear forces in the section itself (D6 TW-016); the check warns.
- Free edges of a sandwich wall, and very short waves, are at the limit of FSDT.
- No thermal or residual wall forces yet.

## 7. Verification

| Check | Kind | Reference | Tolerance |
|---|---|---|---|
| Long plates: compression 4.00 and 6.97, shear 5.34 and 8.98 | equations | published coefficients | 0.5 %: their rounding, and shear at $b/t = 150$ |
| Orthotropic plate in compression | equations | $\tfrac{2\pi^2}{b^2}(\sqrt{D_{11}D_{22}} + D_{12} + 2D_{66})$ | 0.2 % |
| Plate on springs | equations | closed form over all waves | 0.5 % |
| Sandwich walls, 10 and 40 mm foam | equations | (R19.6) | 0.2 % |
| $D_{16}$, $D_{26}$ at 0.75 of their bound, under compression, shear both ways and hoop load | equations | converged Ritz solution of the thin plate | 0.2 % |
| Strips per wall | numerics | convergence from above | order of at least 3 |
| One box on three sets of lines | numerics | itself | 3 %: the corners' overlap |
| A section turned, and its walls cut in two | numerics | itself | $10^{-6}$ |
| Lipped channel, waves of 40 mm to 3 m | code to code | thin-plate strips of 1d-fem's example 06 | 1 % |

Not done yet, and needed before another tool relies on the check: a laminated box with foam and a capped wavelength
against a shell model with ribs, and a corner section of laminated walls against an open finite strip code. The checks above
are in `tests/test_wall_buckling.py`. None is a comparison with measurements.
