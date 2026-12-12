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
   cards when they are needed.
5. **Plain sections only**, first. A section solved with `initial_curvature` refuses the
   load. The coupling between them is the product of two small terms.

## 3. Derivation

**Wall law.** Through each ply the free strain is linear in `n`. Integrated through the
wall it gives the free resultants `h = [N_ht; M_ht]` (6), LCM's
`HygrothermalEngine.resultant_vector`, about the wall's reference line. The wall law is

    [N; M] = ABD e - h                                                    (R14.1)

with `e = [eps_xx, eps_ss, gamma_xs, kappa_xx, kappa_ss, kappa_xs]`.

**Condensed law.** The beam theory releases `r = {N_ss, M_ss}` (`hoop="free"`) or
`r = {N_ss}` with `kappa_ss = 0` (`hoop="restrained"`), as in R2. Setting the released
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
- **Not yet:** the section contract and 1d-fem; layup derivatives of the thermal forces and
  residual stresses (plan extension E3); temperature-dependent stiffness (A2); a section
  with `initial_curvature` or `taper_rates` (D5).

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

## 8. References

{cite:t}`timoshenko1925` for the bimetal strip. {cite:t}`jones1999` for the laminate's
free strains and residual stresses. {cite:t}`giavotto1983` for the section equations.
