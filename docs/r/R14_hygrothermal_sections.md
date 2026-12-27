# R14 · Thermal and moisture loads on a section

## 1. Problem

A temperature or moisture change from the stress-free state makes every ply want to expand
by its free strain. A beam built from the section must know two things:

- the strains of the free beam, so it can apply the load along the span;
- the stresses left in the section, so its ply checks include them.

This document derives both for the thin-walled section (`ThinWalledSectionAnalysis`,
[R2](R2_coupled_thin_walled.md)) and for the section meshed in 2D
(`SolidSectionAnalysis`, R1's Giavotto method), in the same form (section 3a).

The split follows the suite boundary ([D10](../d/D10_package_boundary.md)):
- laminate-constitutive-model gives each ply's free strain and each wall's free
  resultants;
- this package gives the section's free strains, its thermal forces and its residual
  stresses;
- 1d-fem gives the field at each station and applies the forces along the span.

## 2. Definitions and assumptions

1. **The load.** The state is a change from the stress-free state. At height `n` through a
   wall, about the laminate mid-plane, it is
   `dT(n) = dT_0 + g_T n` and `dC(n) = dC_0 + g_C n`
   (LCM's `HygrothermalState`). A cure residual is therefore the change
   `T_service - T_stress_free`. A ply's free strain is `alpha dT + beta dC` in its own
   axes, turned into wall axes `(x, s)` by LCM.
2. **Variation over the section.** The state may differ from wall to wall and along a
   wall. It may be given as one state, one per wall, or a function of the wall and the
   point. A `LinearSectionField` defines `dT(y, z) = dT_0 + g_y y + g_z z`. Each wall then
   gets the value at its mid-line and the gradient `g . n` through its thickness, along the
   wall normal.
3. **Assumption A1.** The load is the same at every station near the one considered, as
   the Saint-Venant solution needs. Variation along the span is the beam's (1d-fem).
4. **Assumption A2.** Strains are small and linear. The ply properties do not depend on
   the temperature; shell-fem's `apply_operating_temperature` picks temperature-dependent
   cards when they are needed. Temperature-dependent stiffness is out of scope
   ([0009](../decisions/0009-modelling-scope.md)).
5. **Straight, curved, twisted and tapered sections** (sections 3d and 3f). On a
   tapered section the free beam is first order in the taper, and its end zone uses the
   tapered station's own modes (section 3h).

## 3. Derivation

**Wall law.** Through each ply the free strain is linear in `n`. Integrated through the
wall it gives the free resultants `h = [N_ht; M_ht]` (6), LCM's
`HygrothermalEngine.resultant_vector`, about the wall's reference line. The wall law is

    [N; M] = ABD e - h                                                    (R14.1)

with `e = [eps_xx, eps_ss, gamma_xs, kappa_xx, kappa_ss, kappa_xs]`.

**Condensed law.** The beam theory releases `r = {N_ss, M_ss}` (`hoop="free"`) or
`r = {N_ss}` with `kappa_ss = 0` (`hoop="restrained"`), as in R2. The standard section, which
moves in its own plane (R2 section 3.10), releases nothing: `h_c = h`, and the movement joins `w`. Setting the released
rows of (R14.1) to zero gives
`e_r = ABD_rr^-1 (h_r - ABD_rk e_k)`. The kept forces `f` are then

    f = K e_k - h_c,    h_c = h_k - ABD_kr ABD_rr^-1 h_r                  (R14.2)

where:
- `K` is the condensed wall stiffness (`wall_law`, R2);
- `e_k = [eps_xx, gamma_xs, kappa_xx, kappa_xs]`.

The released strains take up the free expansion in `s`.

**The free beam.** The load does not vary along the beam (A1), so the solution has no
`x` rates: `w_1 = 0` and `psi_1 = 0` in R2's notation. With `e_k = Z psi + B w`, the
stationary conditions of `int (1/2) e^T K e - e^T h_c ds` under section forces `F` are

    [E   R  D] [w  ]   [int B^T h_c ds]
    [R^T A  0] [psi] = [F + int Z^T h_c ds]                               (R14.3)
    [D^T 0  0] [lam]   [0             ]

This is the zeroth-order system of R2 with the free resultants added to the right-hand
side. The rigid warping modes are held by `D`, as in R2.

With `F = 0`, (R14.3) gives:
- the free beam strains `psi_T`;
- the warping `w_T` of the free beam.

By superposition, the strains under forces `F` are `psi = flexibility F + psi_T`. So

    F = K_beam (psi - psi_T),    F_T = K_beam psi_T                       (R14.4)

`F_T` are the thermal section forces. A beam held straight (`psi = 0`) carries `-F_T`.

**Residual stresses.** The wall forces of the free beam,

    f_T = K (Z psi_T + B w_T) - h_c,                                      (R14.5)

add up to zero section forces, by the second row of (R14.3). Under section forces `F`,
the kept wall strains are those of `F` (R7) plus `Z psi_T + B w_T`. Each ply's stress is

    sigma = Q_bar (eps(n) - eps_free(n))                                  (R14.6)

where:
- `eps(n) = e_0 + n kappa`;
- `e` comes from the kept strains through the released rows of (R14.1).

**Interlaminar stresses.** These follow R7's equilibrium integrals. Their `s` rates
include `-Q_bar d eps_free / ds` when the state varies along a wall. They have no `x`
rate (A1).

**Free fields.** A homogeneous isotropic section under a uniform change, or under a field
linear over the section, has `h_c` linear in `(y, z)` on every wall. Then
`psi_T = [alpha dT_0, alpha g_z, -alpha g_y, 0, 0, 0]` (for `alpha` alone) and `w_T = 0`
satisfy (R14.3) with `f_T = 0`. The field is compatible, so the section has no stress.

## 3a. The section meshed in 2D

On a 2D mesh every point has its own free strain, so there are no wall resultants to
release. At a point of element `e`, with the state's change `(dT, dC)` there, the free
strain in the material's axes is `alpha_i dT + beta_i dC` on the three normal strains
(LCM's `material_free_strain`). Turned to section axes with the element's material axes
`e_i` (`material_axes(theta, alpha)`), it is the tensor `eps_T = sum_i m_i e_i e_i^T`,
written in Voigt order with engineering shears. The stress is `C (eps - eps_T)`, so the
load is the eigenstress `tau_T = C eps_T`. With `eps = Z psi + B g` (no `x` rate, A1),
the free beam solves R1's zeroth-order system with it on the right:

```
[E   R  D] [g_T  ]   [int B^T tau_T dA]
[R^T A  0] [psi_T] = [int Z^T tau_T dA]                         (R14.7)
[D^T 0  0] [lam  ]   [0               ]
```

As for the walls, `F_T = K psi_T` and `F = K (psi - psi_T)`. The residual state
`sigma_T = C (Z psi_T + B g_T - eps_T)` carries no section force. It holds the plies'
cure stresses through the thickness, and the interlaminar stresses `sigma_nn`, `tau_sn`
where the plies' free strains cannot be met: at free edges, ply drops and corners. Under
section forces `F` the state is that of `F` (R1) plus `sigma_T`.

Here the state is the value at the point: a field through the thickness is given as a
function of the point (or a `LinearSectionField`), not as a gradient about a mid-plane.
On a homogeneous section a field linear over the section is compatible, so it gives the
elementary free strains and no stress, as in section 3.

## 3b. General free strains

The derivation above needs only the free strain of each ply, not where it comes from.
laminate-constitutive-model gives it in three forms (decision of the suite boundary: LCM owns
a ply's free strain, this package integrates it over the section):

1. **The expansion tensor.** `HygrothermalProperties` holds `alpha` and `beta` as full
   6-vectors in the material's axes, Voigt order `[11, 22, 33, 23, 13, 12]` with engineering
   shear, so an off-axis or general material expands in shear too. A ply in a wall has the
   transverse shear terms zero (LCM's monoclinic rule); a point of a 2D mesh may have all six.
2. **Profiles through the thickness.** `ThroughThicknessProfile` gives each ply `k` its
   temperature and moisture changes and an eigenstrain as polynomials in the ply coordinate
   `zeta in [-1, 1]` (`n = n_k + (t_k / 2) zeta`):

       eps_free(zeta) = alpha dT_k(zeta) + beta dC_k(zeta) + eps*_k(zeta)        (R14.8)

   A cure from the gel state with an exotherm (the middle of a thick wall gelled hotter) is
   a quadratic in each ply; a chemical shrinkage is an eigenstrain. A `HygrothermalState`
   is the special case linear in `n` (`ThroughThicknessProfile.from_state`).
3. **Eigenstrains.** `eps*` is any free strain in the material's axes that is not
   hygrothermal: chemical shrinkage, a residual strain from a process model, a measured
   field. A wall is a plane-stress laminate, so an eigenstrain's `33`, `23` and `13` parts
   strain each ply freely through its thickness and change no in-plane stress: the
   thin-walled engine leaves them out and warns (`RuntimeWarning`). A 2D section meshed
   through the plies keeps all six.

**Walls.** The free resultants `h` are LCM's exact integrals of (R14.8) (`resultant_vector`),
so (R14.2) to (R14.5) are unchanged. The ply stresses (R14.6) and the interlaminar
integrals of R7 take the free strain as a polynomial of degree `p` in `n`: LCM's
coefficients in `zeta`, rewritten with `zeta = (2 n - n_b - n_t) / (n_t - n_b)`. The
integrals through the thickness stay exact.

**The 2D mesh.** At a point, `eps_T` is (R14.8)'s free strain turned to section axes as a
tensor, `R t R^T` with `t` the strain tensor of the 6-vector (half the engineering shears
off the diagonal) and `R` the columns of `material_axes`. A point's state is a
`HygrothermalState` or a `PlyProfile`. A wall's profile is read at the point's own ply
coordinate: `SectionMesh.from_thin_walled` stacks ply 0 to the top along the wall normal
`(-sin alpha, cos alpha)` and tags each element with its ply and wall station, so the
nodes of a ply's elements at a station give the ply's bottom `n_b` and top `n_t` there
(`PlyCoordinates`).

**Free fields, again.** A uniform free strain on a homogeneous section is compatible
whatever its shear part: `u = eps x` with `x` along the beam gives
`psi_T = [eps_xx, 0, 0, gamma_xy, gamma_xz, 0]` and the in-plane parts go into the
warping, with no stress.

## 3c. The decaying part: end zones and mode-basis loads

Sections 3 and 3a solve the free beam far from its ends (A1). Near an end the beam is not
free: a free end must be traction free, while the free beam leaves a self-equilibrated
traction `sigma_T` on every cut (zero section forces, not zero point by point), and a clamp
holds the section's own warping and in-plane expansion `g_T`. The difference is carried
by the section's decaying solutions `phi_j e^{lambda_j x}` ([R13](R13_section_spectrum.md)).
On the 2D mesh, with the end at `x = 0` and the beam on `x > 0` (`Re lambda_j < 0`):

```
g(x) = g_T(x) + P c + sum_j a_j phi_j e^{lambda_j x}                       (R14.9)
free:     p_T + sum_j a_j t_j = 0,     p_T = int N_x^T sigma_T dA,
                                       t_j = int N_x^T C (B + lambda_j N_x) phi_j dA
clamped:  g_T(0) + P c + sum_j a_j phi_j = 0
```

where `P c` is a rigid motion (no stress). The discrete section has exactly `n - 6`
decaying pairs for `n` free unknowns, so with the whole spectrum (R14.9) is the exact
solution of the discretised end. With the `m` slowest modes a free end is met in the
Galerkin sense (`phi_k^H p(0) = 0`, the natural end condition of a beam on those modes)
and a clamp in the least-squares sense of the area metric; what is left decays within the
faster modes' reach. At the far end of a beam (`x < 0`) the partners `-lambda_j` do the
same. The stresses at a distance `x` are `sigma_T + sum_j a_j e^{lambda_j x} C (B + lambda_j N_x) phi_j`.

Which modes an end excites tells where the end effect lives:

- **Wall-level.** The free-end transfer of axial force between the layers of a bimetal
  strip, or between plies, decays within a few thicknesses: it needs the fast modes of the
  wall (P7), and the slowest section modes do not carry it.
- **Section-level.** Walls whose free resultants differ in a way the section cannot follow
  rigidly (section 6, the CAS box) excite the slowest distortion mode. Its decay length is
  the reach of the end zone: 1.5 m, with a 10 m wavelength, on example 47's CAS box.

**Mode-basis loads.** A beam on a mode basis `U = Phi q` ([R5](R5_gbt.md) section 3.6) has
the load's energy `-int (eps(U))^T tau_T dA = -[q'; q]^T f` per unit length, with

```
f = [Phi^T r_x; Phi^T r_s],   r_x = int N_x^T tau_T dA,   r_s = int B^T tau_T dA     (R14.10)
```

so its equations gain `f` and its natural end condition becomes
`A q' + B q - f_x = 0`. The rows of the plane-section fields on `q'` are the eigenstress
resultants `[int tau_xx, int tau_xy, int tau_xz, ...]` (a hot layer's `E alpha dT A /(1 - 2 nu)`).

## 3d. Curved and twisted sections

On a section solved with `initial_curvature` ([R12](R12_initial_curvature.md)) the free
beam under a load that is the same at every station is constant in the turning frame:
its warping and beam strains do not change along the beam, and the frame's turning is
inside the curved operators (`Z / sqrt(g)`, `B + R_k / sqrt(g)`, the weight
`sqrt(g) dA`). So the free beam solves the zeroth-order system of section 3a on the
curved matrices, with no new terms; `F = K (psi - psi_T)` holds with the curved section's
`K`. The end zone (section 3c) takes the curved spectrum's decaying modes
([R13](R13_section_spectrum.md) section 6b): the free beam's end traction is
self-equilibrated, so it needs no central state, and a clamp's rigid motion is the
section's at the end. The mode-basis load vectors (R14.10) carry the curved operators
too.

The split of the free expansion between `psi_T` and the warping follows the section's
rigid fit, weighted by `sqrt(g)`: a homogeneous section heated uniformly has no stress
on any curved beam, and its stretch is `alpha dT` to within `O(k^2 h^2)` (4e-4 at
`k h = 0.12`), the same convention as its stiffness.

Checks (`tests/test_hygrothermal_curved.py`):

- a uniform change on a homogeneous section is stress free on curved, twisted and
  curved-and-twisted beams (to round-off), and so is a temperature linear in space (linear
  along a planar ring's axis, which bends the ring out of its plane);
- a thin ring under a radial temperature gradient (an annular disk, `nu = 0`, `R/h = 2`),
  closed by its own moment so its curvature does not change, has Timoshenko and Goodier's
  plane-stress disk solution {cite:p}`timoshenko1970` to 1e-4 of `alpha E dT/dr h`;
- the end zone of a curved and twisted bimetal strip meets a free and a clamped end with
  the whole spectrum, to 1e-8, at either end of the beam;
- the curved mode basis' load vectors, and `SectionAnalysis.from_solid(hygrothermal=)` on
  a curved section.

## 3e. Loads that vary along the beam

When the temperature, moisture or eigenstrain changes along the beam, so does the
eigenstress, `tau_T(x) = tau_0 + x tau_1`. The layers' thermal forces then change along the
beam, and the shear that carries the change passes between them: between the metals of a
bimetal, the plies of a laminate, a skin and its cap. A uniform load never gives it.

With the section's whole displacement `g` and strains `eps = B g + N_x g'`, the load's
energy per unit length is `-(g'^T r_x + g^T r_s)` (R14.10's vectors). Integrating the
`g'` term by parts along the beam puts it into Giavotto's equilibrium as a nodal force
([R15](R15_section_loads.md)):

```text
E g + G g' - M g'' = r_s(x) - r_x'(x)                                    (R14.11)
```

For a load linear along the beam the right side is `(r_s0 - r_x1) + x r_s1`, which
`SectionLoads` solves as a polynomial in `x`: the complement by bordered solves and the
central part by its finite series. The central constant is fixed by the thermal state's
section forces, `F = int Z^T (C eps - tau_T) dA`, being zero at `x = 0`. The solution's
`x`-derivative is then the free beam of `tau_1`, and `F'(0) = 0`: the free beam carries no
force anywhere along it. That is a check of the solve. At `x = 0` the state holds the free
beam of `tau_0`, plus what the rate adds through `r_x1`: the interlayer shear, and a change
of the beam strains that the law `F = K (psi - psi_T)` reads as part of `psi_T(0)`. Beam
strains are those of the state's rigid fit, as in section 3a (on a straight section the
same as by work, R15).

Checks (`tests/test_hygrothermal_gradient.py`):

- a load uniform along the beam gives the free beam of section 3a (1e-10);
- a homogeneous isotropic strip under `dT/dx = g`: the field `alpha g x` is compatible, so
  there is no stress and no beam strain at `x = 0`, and the axial warping is
  `-alpha g (y^2 + z^2) / 2` (1e-6);
- a bimetal strip under `dT/dx`: `F'(0) = 0`, the stresses' rate equals the free beam of
  the rate (1e-9), and the weak axial equilibrium against a test field ramping through the
  lower metal holds to round-off. In that equilibrium the shear through the metal is the
  change of its force: 540 N/m per 100 K/m on a 20 mm, 1 + 1.5 mm steel and aluminium
  strip. Load and rate superpose.

## 3f. Tapered sections

On a section solved with `taper_rates` ([R9](R9_pretwist_taper.md) section 3.5) the temperature and
moisture follow the material along the beam: each material point keeps its free strain in
its material axes, which tilt with the fibres (`eps_T = Tb^-T eps_T0`,
`tau_T = Tb C0 eps_T0`, `Tb` the tilt's stress rotation, the same that turns `C`). The
section, its points and its fibres move along the beam, so the eigenstress's work vectors
change with `x` even under a uniform temperature, and the free beam is no longer constant:
it solves the beam equation with the eigenstress as a distributed load (R14.11's form)

```text
E g + G g' - M g'' = r_s(0) - r_x'(0) + x r_s'(0) + O(x^2, taper^2)       (R14.12)
F(0) = int Z^T (C eps - tau_T) dA = 0
```

to first order in the taper, as `SectionLoads` solves a load on a tapered beam
([R15](R15_section_loads.md) section 6b): the station's prismatic solution plus the
first-order terms acting on it, with the section force held at zero on the station and
on the tapered section (`int Z^T tau_T` is the eigenstress's share of the force map). The
rates `r_s'`, `r_x'` are central differences over the station's mesh moved at its node
rates. The prismatic solution takes the prismatic station's `r_s` alone. All that the taper changes of
the load (`r_s(0)` less that, `-r_x'(0)`, `x r_s'(0)`) belongs to the first order and enters its
equation together with the operators' rates. `x r_s'` and `x (E_x g + G_x g')` have large torques
that cancel, where a section turns along the beam, so neither may reach the next order alone. The solution is strictly of first order (R15 section 6b): no product of two first-order terms is kept. The section forces are therefore zero to first order. The response carries the whole displacement `g` and its rate `g'`
(`warping_rate`), so the free beam's strain is `B g + N_x g'`. `psi_T` is the strain of
the state's rigid fit (the gauge of section 3a), so it tends to the prismatic `psi_T`,
straight or curved, as the taper goes to zero. The fit is weighted by area, so its rate along the
beam includes that of its weights as the points move.

Checks (`tests/test_hygrothermal_tapered.py`):

- a homogeneous section heated uniformly is stress free to second order in the taper
  (3e-5 of `E alpha dT` at a 10 % growth rate, falling by four when it halves), straight
  and curved;
- a nearly prismatic taper gives the prismatic section's response (straight and curved,
  1e-5), and `stress_at` agrees with `point_stresses`;
- a fibre block whose stations turn by `k` per length, its fibres along the material lines,
  twists by `2 (alpha_1 - alpha_2) dT k` when heated (0.1 % at 0.02 rad/m, a 0.3 m wide strip, also when it
  grows by 5 % per metre);
- mid-span of a 2 m tapered 30 degree carbon block, half heated, solved along its span:
  the first-order free beam's stresses are within 2.4e-2 (taper scale 0.5) and 7.4e-3
  (scale 0.25) of the body's, where the station taken as prismatic misses by 7.5e-2 and
  3.8e-2.

The end zone of a tapered section is section 3h.

## 3g. Loads that vary along curved, twisted and tapered beams

On a curved or twisted section (section 3d) the beam equation keeps R14.11's form on the
curved operators, in the turning frame, and its operators do not change along the beam, so
section 3e's solve runs unchanged: the complement by bordered solves, the central part by
its recursion (no longer nilpotent; only its first two Taylor terms enter at `x = 0`).

On a tapered section the load and its rate follow the material, so at a fixed material
point the eigenstress is `tau_0 + x tau_1`, each tilted with the fibres, and its work
`r(x) = r[tau_0](x) + x r[tau_1](x)` also changes as the section moves. To first order in
the taper, and in full in the rate:

```text
f = (r_s0 - r_x0,x - r_x1) + x (r_s0,x + r_s1 - 2 r_x1,x) + x^2 r_s1,x      (R14.13)
```

with `r_0`, `r_1` the work of `tau_0` and `tau_1` on the tapered station and `,x` their
change with the section's motion (central differences on moved meshes, as in section 3f).
It is solved as section 3f solves a uniform load, the force of `tau_0` held at the
station. `F'(0) = F_x z_0 + F z_0' - (int Z^T tau)'` is then zero to second order in the
taper, and `stress_rate` is the stresses' change at fixed material point, the operators'
own change (`_taper_rates`) included.

Checks (`tests/test_hygrothermal_gradient_general.py`):

- a load uniform along the beam gives section 3d's and 3f's free beam (curved, tapered,
  both; 1e-9), and a nearly prismatic taper the straight gradient (1e-6);
- `F'(0) = 0` to round-off on a curved beam, and to second order in the taper (falling by
  four when it halves);
- on a curved beam the stress rate is the free beam of the rate (1e-8); on a tapered one it
  is the central difference of the stations' solutions along the beam, up to the first
  order's error (1.7e-2 at a 20 % growth rate, 4.6e-3 at 10 %);
- mid-span of a 2 m body solved along its span (quadratic elements on the section's own
  operators, moved meshes for the taper), whose top half heats by 100 K plus 50 K/m: on a
  curved beam the gap is the body's discretisation (1.5e-2, 3.9e-3, 1.1e-3 as its elements
  halve); with a taper scale of 0.25 the first order is within 4.5e-3 (straight) and
  5.6e-3 (curved).

## 3h. The end zone of a tapered section

At the end `x = 0` of a tapered beam the state is the station's free beam (section 3f)
plus decaying solutions, and the end condition is met with the station's own tractions:
`t = int N_x^T C (B~ g + N_x g') dA`, with the fibre tilt in `C` and the drift in `B~`. A
solution near the end is, to first order in the taper, `phi e^{mu x}` with `(mu, phi)` a
root of the tapered station's own pencil

    Q~(mu) phi = (E~ + mu (C~^T - C~) - mu^2 M~) phi = 0,                    (R14.14)

`E~`, `C~`, `M~` the section's `ss`, `xs`, `xx` operators on its tapered points. Its roots
come in `+-mu` pairs (`E~`, `M~` symmetric, `C~^T - C~` skew, so `Q~(-mu)^T = Q~(mu)`),
and to first order they are the frozen station's `lambda + lam_shift`
([R13](R13_section_spectrum.md) section 6d). On the test block the roots barely move
(`lam_shift` is itself of second order there, 8e-5 of `lambda` at a 20 % growth rate):
what the end needs is the modes' fields and tractions on the tapered points. `HygrothermalEndZone` takes the frozen station's modes from
`SectionSpectrum` and refines each by Newton on `Q~(mu) x = 0`, `w^H x = 1` (`w` the
starting vector), started at `lambda + lam_shift` (`-` that at an end), in real arithmetic
for a real root. The rest of section 3c is unchanged.

The modes must be the tapered station's: with the frozen station's, a whole spectrum
leaves a traction residual of first order at a free end (1.3 % at a 10 % growth rate) and
the stresses at the end an error of first order (3.6e-2 at 20 %, 1.8e-2 at 10 %). With the
tapered station's whole spectrum (a dense solve of R14.14, less the 12 roots nearest zero,
the central ones the taper moves off it) a clamped end holds every node to 1e-13; a free
end leaves a residual along those central directions, of second order on a straight
section (1.3e-4, 3.3e-5, 8.5e-6 as the taper halves) and of first order on a curved one
(1.1e-3 at a 20 % growth rate), which does not reach the stresses (below).

Along the zone the modes stay frozen, `e^{mu x}`: the change of `mu`, `phi` and the
amplitude along the beam ([R13](R13_section_spectrum.md) section 6d, `lam_rate`,
`transport`) is left out, an error of order `taper x distance` times the end zone.

Checked (`test_hygrothermal_end_zone_tapered.py`) on a 0.3 x 0.1 m 30 degree carbon block
whose top half heats by 100 K, with growth rates up to 20 % per metre, straight and curved:

- the Newton roots are the dense roots of R14.14 (1e-5, the dense solve's own accuracy);
- a nearly prismatic taper gives the prismatic end zone (1e-5);
- against the tapered body solved along a 1 m span (section 3g's, 400 quadratic elements),
  free at the end: within the body's own error at and near the end (prismatic 1.7e-3
  straight, 1.0e-3 curved, of the free beam's stresses; 3.1e-3 and 3.3e-3 at 20 %, and on
  the curved beam 1.5e-3 and 1.06e-3 at 10 % and 5 %, so the taper's share is second
  order), where the frozen station's modes miss by 3.6e-2;
- clamped at the end, whose end zone is 12 times the free beam's stresses at the end and
  2.3 times at 5 cm: at 5 cm (0.4 of the slowest decay length) 6e-4 prismatic, 4.5e-3 at
  10 % and 9.2e-3 at 20 %, the frozen modes' first-order error along the zone (0.4 % of
  the end zone).

## 4. Algorithm

1. At each Gauss point, find the state at the point. Compute `h` (LCM) and `h_c`
   (R14.2).
2. Assemble `int B^T h_c` and `int Z^T h_c`. Solve (R14.3) with R2's matrix (already
   factored for the section) for `w_T` and `psi_T`.
3. Compute `F_T = K_beam psi_T`. When the 6 × 6 is unbounded (all walls collinear), give
   only the classical `[N, M_y, M_z, T]`.
4. Recover stresses on demand with `SaintVenantRecovery.at(..., hygrothermal=)`: (R14.5),
   (R14.6) and R7's integrals.

On the 2D mesh: compute `eps_T` and `tau_T` at every quadrature point, assemble the right
of (R14.7), solve it with R1's factored matrix, and recover `C (eps - eps_T)` at any
point on demand.

## 5. Implementation

- `thin_walled.hygrothermal`: `state_function`, `LinearSectionField`,
  `wall_free_resultants`, `condensed_free_resultants`, `ply_free_strain_polys`,
  `HygrothermalSectionResponse` (`free_strains`, `forces`, `warping`,
  `wall_strains_at`, `residual_wall_forces_at`) and `solve`.
- `ThinWalledSectionAnalysis.hygrothermal(load)` (engine frame).
- `ThinWalledSection.hygrothermal(load, reference)` in B. It takes walls by index or name,
  and returns a `HygrothermalBeamLoad` (`free_strains`, `forces` about the reference,
  `response`).
- `thin_walled.stress_recovery`: `mid_surface_strains(free_resultants=)`,
  `through_thickness(free=...)`, `wall_point_stress(state_field=)`, and
  `PlyPoint.free_strain_wall`.
- The ply's expansion coefficients are its LCM card's `hygrothermal`
  (`card_from_constants(hygrothermal=)`, `WallLaminate.isotropic(alpha=, beta=)`).
- 2D mesh: `solid.hygrothermal` (`point_state_function`, `eigenstresses`,
  `SolidHygrothermalResponse` with `free_strains`, `forces`, `warping`,
  `free_strain_points`, `eigenstress_points`, and `solve`);
  `SolidSectionAnalysis.hygrothermal(load)`; `hygrothermal=` on `point_stresses`,
  `stress_at`, `interface_stress` and `interface_stresses`; `SolidSection.hygrothermal(load,
  reference)` in B. The load is one state, a state per material id, a `LinearSectionField`
  or `load(element, (y, z))`. The materials' coefficients are `SolidMaterial.hygrothermal`,
  taken from the ply cards by `SolidMaterial.from_material_card` (so by
  `SectionMesh.from_thin_walled` and `from_cut`); `SolidMaterial.isotropic(alpha=, beta=)`.
- Tapered sections (section 3f): `solid.hygrothermal` solves the free beam of a section with
  `taper_rates` through `SectionLoads._tapered_solve(load, targets=)`, the section force's
  eigenstress share as its targets; `SolidHygrothermalResponse.warping_rate` is `g'`, and
  a point's tilt rotation `Tb` turns its free strain. On a section with `taper_order=2`
  the free beam is still first order in the taper.
- General free strains (section 3b): a wall's state may be LCM's `ThroughThicknessProfile`
  (`thin_walled.hygrothermal.WallState`), with `ply_free_strain_polys(laminate, state, degree)`
  giving each ply's free strain as a polynomial in `n` and `through_thickness` taking it to
  any degree. On the 2D mesh `SolidMaterial.free_strain_in_section(..., eigenstrain=)` uses
  the full expansion vectors; a point's state is a `HygrothermalState` or a `PlyProfile`
  (`solid.hygrothermal.PointState`); a `ThroughThicknessProfile` per laminate id (or one
  for all) is read through `solid.hygrothermal.PlyCoordinates`.
- Section 3c: `solid.hygrothermal.HygrothermalEndZone(analysis, load, n_modes, end, side,
  modes)` (`"free"` or `"clamped"`, at the `"start"` or the `"end"` of the beam) with
  `amplitudes`, `rigid`, `traction_residual`, `displacement_residual`, `decay_length`,
  `point_stresses(x)`, `decaying_displacement(x)` and `section_force_of(elements, x)`;
  `solid.hygrothermal.eigenstress_load` (R14.10's `r_x`, `r_s`);
  `solid_mode_basis(analysis, kind, n_modes, loads={name: load})` and `ModeBasis.loads`.
- Section 3e: `solid.hygrothermal_rate.hygrothermal_gradient(analysis, load, rate)` returns
  a `HygrothermalGradientResponse` (`free_strains`, `uniform_free_strains`,
  `free_strain_rate`, `force_rate`, `displacement`, `stresses`, `stress_rate`). It uses
  `SectionLoads`' series, with the eigenstress as the load (R14.11).
- The per-point eigenstress (`eigenstress_points`, in the order of the analysis' points) is
  what the generalised section model's thermal package (P5) projects to add end effects
  and loads that vary along the beam.

## 6. Limits

- **A rigid section in its plane.** Walls whose free resultants differ from wall to wall
  in a way the section cannot follow rigidly make it distort near a clamp or a rib.
  Antisymmetric angle-ply webs are an example: their thermal twisting moments twist the
  webs but not the caps. The distortion can take metres to die away (example 47: a
  0.4 × 0.2 m CAS box, still 2 to 3 % from the beam strains at mid-span of 20 m). Thermal
  loads on GBT modes are part of the generalised section model
  ([D9](../d/D9_roadmap.md)).
- **Kirchhoff walls and corners.** The shell model has corner forces of 0.8 % of the free
  resultant that the walls do not.
- **Free edges are singular.** On the 2D mesh the interlaminar stresses at a free edge of
  dissimilar plies grow as the mesh is refined (example 47: the peak `sigma_nn` of a
  [0/90]s strip goes from 18 to 25 MPa when the mesh doubles). Their integrals converge:
  read them as resultants over a ply thickness or so, not as point values.
- **Each end zone is that of a semi-infinite beam.** `HygrothermalEndZone` restores one
  end; a beam's two end zones are superposed, each as if the beam ran on for ever from its
  end, so each leaves at the other end whatever of it has not decayed. On the 3 m CAS box of
  example 47 about 14 % of the root's end field is still there at the tip. Where the slowest
  decay length is not small against the length, solve the two ends together (or on a mode
  basis along the beam).
- **End zones from a truncated spectrum.** The slowest modes carry a section-level end
  zone; the stresses within a few wall thicknesses of the end need the fast modes too
  (the residuals say how much is left). The free beam's `psi_T`
  and `F_T` and the mode-basis load vectors reach the section contract from 3.7
  (`SectionAnalysis.hygrothermal`, D10).
- **The net thermal twist of a CAS box is a small difference.** Its caps' thermal torques
  are each about 150 times the net, of opposite sign, so the 2D mesh's corners (0.3 % of
  each cap's torque) move the free twist by a third (2.6e-5 against the walls' 3.7e-5 and
  the shell's 3.65e-5 rad/m), converged in the mesh. The caps-minus-webs distortion of the
  end zone, a difference of large terms of the same sign, is not sensitive to it.
- **Unsymmetric walls on a closed section: not `hoop="free"`.** A wall with `B != 0`
  bends in `s` under its own free expansion. The standard section holds the walls together
  and has the right answer by itself. Of the rigid section's options `hoop="free"` releases
  `M_ss`, so that bending is free and its coupling with `kappa_xs` twists the walls; on a
  closed section the walls cannot curl round independently, and the 2D mesh, which knows
  no hoop option, holds them. On the 0.4 × 0.2 m box of [0/45/90/−30] walls under a
  temperature linear through each ply (−100 ± 10 K), the free twist is 1.96e-3 rad/m with
  `hoop="free"` against 3.66e-4 with the standard section and with `"restrained"`, and 3.77e-4 on
  the 2D mesh (converged); the stretch is within 10 % and 0.2 %. With `B = 0` all three agree with
  the 2D mesh
  (`tests/test_general_free_strains.py`).
- **Profiles on a 2D mesh need ply tags.** A `ThroughThicknessProfile`, or a `PlyProfile`
  that varies across its ply, is read on a mesh from `SectionMesh.from_thin_walled`; on
  other meshes give the state at each point. At a mitred corner the two walls' plies
  overlap and each element reads its own wall's coordinate.
- **Loads along the beam:** linear in `x`, on 2D sections, straight (section 3e), curved,
  twisted and tapered (section 3g, first order in the taper); not on the thin-walled engine,
  which has no load-dependent solutions. A beam code scales a uniform load along the span
  (`SectionAnalysis.hygrothermal`); that leaves out section 3e's interlayer shear, which is
  of order `t dT/dx / dT` against the uniform load's stresses.
- **Tapered end zones** (section 3h) are exact at the end to first order in the taper;
  along the zone the modes are frozen, an error of order taper times distance times the
  end zone.
- **Layup derivatives** of the free beam, its forces and the residual stresses are in
  [R8](R8_layup_derivatives.md): sections 3.11 and 3.15 on the 2D mesh, on every geometry, and
  section 3.18 on straight thin-walled sections. A load that varies along the beam
  (section 3e) has none.

## 7. Verification

[Example 47](../../examples/47_thermal_and_moisture/),
`tests/test_thin_walled_hygrothermal.py` and `tests/test_solid_hygrothermal.py`:

| Check | Reference | Agreement |
|---|---|---|
| Homogeneous box, uniform and linear fields | closed form, no stress | round-off |
| One hot wall, `N_T` and `M_T` | elementary beam theory | round-off |
| Bimetal strip curvature | {cite:t}`timoshenko1925` | 1e-12 |
| Helical (CUS) box, free twist | `P gamma / (2 A)` with CLT's free strain | 2e-4 (the walls' own twisting stiffness) |
| Cross-ply box, cure stresses | free CLT plate | round-off |
| 6 m CUS and cross-ply boxes, free strains | shell-fem | 0.03 % |
| Hot cross-ply cap, residual `N_xx` round the section | shell-fem | 0.02 % of the peak |
| CAS box, 20 m | shell-fem | 0.6 % stretch, 3.5 % curvature, 2.4 % twist |
| 2D mesh: homogeneous rectangle, uniform and linear fields | closed form, no stress | round-off |
| 2D mesh: bimetal strip curvature, plate stresses at the centre | {cite:t}`timoshenko1925` | 4e-13 (curvature), 1e-6 (stresses) |
| 2D mesh: cross-ply box meshed ply by ply, cure | thin-walled section | 1e-5 |
| 2D mesh: helical box, cured and wet | thin-walled section | 1.3 % stretch, 0.9 % twist (16 elements a wall; 0.8 % with 32 × 2) |
| 2D mesh: [0/90]s strip, cure, `sigma_yy` at the centre | CLT | 1e-4 |
| 2D mesh: interface shear from the centre to the free edge | the ply's transverse force (equilibrium) | 1.8 % |
| 2D mesh: residual state's section forces | zero | 1e-12 of `F_T` |
| Profile written from a linear state | the state | round-off |
| Free strip, exotherm cure profile and shrinkage eigenstrain, 8 plies | CLT, ply by ply | 5e-16 |
| 2D mesh of a cured [0/90]s box, two rows per ply | thin-walled section | 3e-5 (stretch), 0.7 % (twist of an eigenstrain with shear) |
| 2D mesh: homogeneous anisotropic section, shear expansion and eigenstrain | compatible, no stress | round-off |
| Bimetal strip, whole spectrum (153 modes): free and clamped ends, either side | exact end condition | 1e-9 |
| CAS box, 3 to 20 m, clamped root and free tip (24 modes each): caps minus webs rotation rate at mid-span | shell-fem | 3 %, 5 %, 0.8 %, 4 % |
| Mode-basis load vector, plane-section rows | eigenstress resultants | round-off |
| Load varying along the beam: homogeneous strip, `dT/dx` | compatible, no stress, warping `-alpha g r^2 / 2` | round-off, 1e-6 |
| Load varying along the beam: bimetal, `F'(0)` and the stresses' rate | zero; free beam of the rate | 1e-8, 1e-9 |

## 8. References

{cite:t}`timoshenko1925` for the bimetal strip. {cite:t}`jones1999` for the laminate's
free strains and residual stresses. {cite:t}`giavotto1983` for the section equations.
