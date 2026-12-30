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
6. **A5.** The wall forces before buckling are the section's Saint-Venant ones ([R7](R7_stress_recovery_failure.md)), with those of a
   fluid pressure ([R2](R2_coupled_thin_walled.md) section 3.22) if one is given.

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

**Range of use.** A spring holds a wall to the ground. Foam between two walls does not: they can buckle the same way, and
the foam between them then resists little. Springs can therefore be far on the unsafe side. They were compared with foam
modelled as a solid that is glued to the walls and moves in the same wave, on made-up two-cell boxes 30 to 200 mm deep with solid
glass or carbon skins of 3 to 8 mm and foam of 20, 60 and 180 MPa. With (R19.7) behind every wall and on both sides of the
inner web, the load factor was off by:

| Section and half-wave found | Compression, edgewise bending or both | Flapwise bending | Shear force, torque | `wall_buckling` |
|---|---|---|---|---|
| At least 15 skin thicknesses deep, half-wave up to the depth | 12 % low to 2 % high | 9 to 12 % low | 11 to 30 % low | runs |
| The same, half-wave over the depth | 5 % low to 15 % **high** | 10 to 15 % low | 14 to 30 % low | warns |
| The same, `longest` of 20 depths | up to 3.3 times the right load | 9 to 15 % low | up to 1.8 times (chordwise shear) | error |
| 10 skin thicknesses deep (30 mm), `longest` of 8 depths | 1 % low to 45 % **high** | 11 to 20 % low | 36 % low to 9 % **high** | error |
| The same, `longest` of 20 depths | 14 to 246 % **high** | 11 to 20 % low | 36 % low to 80 % **high** | error |

- The depth is the section's least extent, and it counts against the skin's thickness: a section and its buckles scaled together
  keep their load factor. Where foam is thinner than that, near a trailing edge, these numbers do not hold.
- Over long half-waves a filled section bends as a whole, which springs forbid. `hold_joints` leaves that motion out, so it
  has no such limit on `longest`.
- A constant spring (the foam's confined modulus over half the depth) was worse: up to 61 % high in sections at least 15 skin thicknesses deep.
- Leaving the springs out is always safe. The reference is checked against closed forms for a deep foam layer (0.01 %), against
  Allen's wrinkling stress in its limit of soft foam (0.2 %), and against shell-fem with solid elements on a small box (0.3 %).

### 3.6 Which wavelength

The lowest load over all wavelengths is the answer only for a plate with held edges. A section's load goes on
falling as the wave grows: its walls buckle, then the section distorts, then it buckles as a column. So the
search needs a bound, and there is no default:

- **`longest`**, the rib spacing for example. Every half-wave up to it is tried, not only whole fractions of it.
- **`hold_joints`**, which stops the points where walls meet from moving in the section plane. Only the walls
  buckle then. Distortion is left out, so for the same range the load is never the lower of the two.

`at_longest` tells that the lowest load was at the end of the range, and a longer wave may buckle earlier.

A bound on the wavelength is not a support at the ribs. In compression without shear or coupling, waves of
$a = L/m$ are zero at the ribs and the result is that of simple supports there. A skewed wave does not meet the ribs,
which then hold the wall more than the strips know. Against shells on made-up boxes with ribs
(`benchmarks/wall_buckling_ribs`) the strips were on the safe side: 0 to 13 % low in compression, 4 to 21 % low under
torque with a 10 mm foam core, and 16 to 68 % low under torque with thin 2 mm walls, most where the ribs are close
together. The ribs of that model also stop the walls' cross lines from turning along the rib. Where a rib leaves them free, a
sandwich wall buckles up to 2 % earlier in compression, which put the strips 1 to 2 % on the unsafe side in two of three cases.

### 3.7 Pressure

Fluid pressure enters in two ways. Its hoop forces are in $N_{ss}$ of (R19.4). And it stays normal to the wall as the
wall moves, which a load of fixed direction does not. With $P$ the pressure along $+n$, the work of a uniform pressure on a
closed section is $P$ times the change of the volume swept, whose second-order part adds to (R19.4)

$$
-\int P\,\operatorname{Re}\left[ w^{*}\,(ik\,u + v_{,s}) - u^{*}\,ik\,w - v^{*}\,w_{,s} \right] ds . \tag{R19.8}
$$

For a long tube of radius $R$ this is the difference between $4D/R^3$ and Bresse's $3D/R^3$, so leaving it out is unsafe
by a third. It matters where the section distorts, and little for one wall between held edges. Where the pressure
jumps from wall to wall or varies along one, the load is not quite conservative; (R19.8) keeps its symmetric part with the
mean pressure on each strip.

The load factor multiplies the section forces and the pressure together. The thrust on a closed end is the caller's, in the
section forces (`thin_walled.end_thrust`).

## 4. Algorithm

1. Each wall is cut into strips (four by default). In a strip $u$, $v$, $w$ and $\beta_x$ are cubic and $\beta_s$ is
   quadratic, so $\gamma_{xn}$ and $\gamma_{sn}$ can vanish exactly and thin walls do not lock.
2. The wall forces are read at each strip's four Gauss points.
3. $\mathbf K_0, \mathbf K_1, \mathbf K_2$ and the three parts of $\mathbf G$ are integrated once.
4. (R19.5) is solved on 16 half-waves per decade, and the best is refined between its neighbours.
5. The wall reported is the one whose forces do the most work on the mode.

## 5. Implementation

`thin_walled.wall_buckling`: `Strips` holds sections 3.1 to 3.5 and 3.7 on plain arrays, `Strips.lowest` section 3.6,
`core_shear` section 3.3 and `wall_buckling` reads a `ThinWalledSectionAnalysis` and its section forces.

## 6. Limits

- Straight walls with `junctions="points"`. `"faces"` is refused for now.
- Curved skins drawn in flat pieces are checked only as a long tube under pressure. How many pieces a curved skin needs in
  compression, bending or shear is not known.
- Webs that stand on foam have wrong shear forces in the section itself (D6 TW-016); the check warns.
- Free edges of a sandwich wall, and very short waves, are at the limit of FSDT.
- No thermal or residual wall forces yet.
- Pressure with foam in the cells (`fill=`) is refused: the foam carries part of the load across the section, which section 3.7
  does not count.
- Foam springs can be far on the unsafe side outside the range of section 3.5. `wall_buckling` refuses or warns there; `Strips`
  does not know the section and does neither.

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
| Long tube under pressure, $3D/R^3$ turning with the wall and $4D/R^3$ not | equations | Bresse | 0.5 %: 48 flat pieces |
| Plate with a hoop force | equations | closed form | 0.2 % |
| Unsymmetric channel drawn from either end | numerics | itself | $10^{-6}$ |
| Lipped channel, waves of 40 mm to 3 m | code to code | thin-plate strips of 1d-fem's example 06 | 1 % |
| Carbon angle and lipped channel (0° plies), compression and bending, waves of 40 mm to 1.2 m | code to code | pyCUFSM 0.2.0 | 0.1 % |
| [30/0/0/90] channel under compression and shear flow | code to code | another strip code with complex amplitudes | 0.2 % |
| Foam-cored box with ribs, compression | code to code | shell-fem | 1 % |

pyCUFSM takes one orthotropic layer and no shear flow, so the couplings of a laminate are checked against the other code only.
Under shear the foam-cored box is 20 % below shell-fem, for the reason in section 3.6; the test holds that number, not an agreement.

The checks are in `tests/test_wall_buckling.py` and `tests/test_benchmark_wall_buckling_ribs.py`. None is a comparison with
measurements. Not checked: foam springs in cells that are not rectangular, and curved skins drawn in flat pieces under compression, bending or shear.
The comparison of springs with solid foam (section 3.5) is not in the tests yet.
