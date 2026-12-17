# R18 · Singular fields at corners, free edges and jumps

## 1. Problem

A laminated section has points where the 3D stress is singular: a free edge where plies of
different angles meet the surface (a cut edge, a flat-back trailing edge, a coupon's side),
a re-entrant corner, a point where several materials meet, and the corners of a ply drop.
Near such a point the section's finite-element stress (R3) grows without bound as the mesh
is refined, so its peak cannot be compared with a strength. This document derives what can:
the exponents and angular shapes of the singular field, which depend only on the materials
and angles at the point, the intensity of each singular term for a given load, and the
stress averaged over a distance.

It is package B2 of the parity plan (roadmap P7 with gap G12). Section 3 (corners and free
edges) is B2a. Jumps between two section meshes at one station (ply drops, web ends, core
ramps, B2b) and layup changes along the span (B2c) will follow in sections 3.5 and 3.6.

## 2. Definitions and assumptions

1. **The corner.** A point $\mathbf p$ of the section plane and polar coordinates
   $(r, \varphi)$ about it, $\varphi$ from $y$ toward $z$. Around $\mathbf p$ lie sectors
   $\varphi_{k-1} < \varphi < \varphi_k$, each of one material with stiffness
   $\mathbf C_k$ in section axes (R3, Voigt $[xx, yy, zz, yz, xz, xy]$). The sectors form
   one contiguous run; its two end faces are traction free, unless the run closes all round
   ($\varphi_n - \varphi_0 = 2\pi$), when the field is periodic.
2. **Generalised plane deformation.** Near $\mathbf p$ the displacement depends on
   $(y, z)$ only. The beam's own strains (R3) are regular at $\mathbf p$ and enter at order
   $r^1$ or higher, so they do not change the exponents; they are part of the regular field
   of section 3.3. All three displacements are kept, so in-plane and out-of-plane (antiplane)
   fields couple through an anisotropic $\mathbf C_k$.
3. **Strains.** With $\mathbf u = (u_x, u_y, u_z)$,
   $\boldsymbol\varepsilon = \mathbf D_y\,\mathbf u_{,y} + \mathbf D_z\,\mathbf u_{,z}$, where
   $\mathbf D_y$ and $\mathbf D_z$ are $6 \times 3$ selections: $\varepsilon_{yy} = u_{y,y}$,
   $\varepsilon_{zz} = u_{z,z}$, $\gamma_{yz} = u_{y,z} + u_{z,y}$,
   $\gamma_{xz} = u_{x,z}$, $\gamma_{xy} = u_{x,y}$, and $\varepsilon_{xx} = 0$.

## 3. Derivation

### 3.1 The corner eigenproblem

Write $\partial_y = \cos\varphi\,\partial_r - \sin\varphi\,r^{-1}\partial_\varphi$ and
$\partial_z = \sin\varphi\,\partial_r + \cos\varphi\,r^{-1}\partial_\varphi$, and

$$
\mathbf P(\varphi) = \mathbf D_y\cos\varphi + \mathbf D_z\sin\varphi, \qquad
\mathbf Q(\varphi) = -\mathbf D_y\sin\varphi + \mathbf D_z\cos\varphi, \qquad
\mathbf Q' = -\mathbf P. \tag{R18.1}
$$

A field $\mathbf u = r^\lambda\,\mathbf U(\varphi)$ has strain
$r^{\lambda-1}(\lambda\mathbf P\mathbf U + \mathbf Q\mathbf U')$ and stress
$\boldsymbol\sigma = r^{\lambda-1}\mathbf S(\varphi)$ with

$$
\mathbf S = \mathbf C_k\,(\lambda\,\mathbf P\,\mathbf U + \mathbf Q\,\mathbf U'). \tag{R18.2}
$$

Equilibrium with no $x$ dependence is $\mathbf D_y^{\mathsf T}\boldsymbol\sigma_{,y} +
\mathbf D_z^{\mathsf T}\boldsymbol\sigma_{,z} = \mathbf 0$, which in polar form is
$\mathbf P^{\mathsf T}\partial_r\boldsymbol\sigma + r^{-1}\mathbf Q^{\mathsf T}\partial_\varphi\boldsymbol\sigma = \mathbf 0$,
so

$$
(\lambda - 1)\,\mathbf P^{\mathsf T}\mathbf S + \mathbf Q^{\mathsf T}\mathbf S' = \mathbf 0. \tag{R18.3}
$$

The traction on a ray $\varphi = $ const (normal $(-\sin\varphi, \cos\varphi)$) is
$r^{\lambda-1}\mathbf Q^{\mathsf T}\mathbf S$: it is continuous between sectors and zero on a
free face. Multiplying (R18.3) by a test function $\mathbf V(\varphi)$, integrating over the
run and integrating $\mathbf V^{\mathsf T}\mathbf Q^{\mathsf T}\mathbf S'$ by parts (the
boundary terms vanish on free faces, cancel between sectors and close on a periodic run;
$\mathbf Q' = -\mathbf P$):

$$
\int \left[\lambda\,\mathbf V^{\mathsf T}\mathbf P^{\mathsf T}\mathbf S - \mathbf V'^{\mathsf T}\mathbf Q^{\mathsf T}\mathbf S\right] d\varphi = 0 .
$$

With (R18.2) this is a quadratic eigenproblem for $\lambda$ and $\mathbf U$:

$$
\left(\lambda^2\mathbf A + \lambda\,(\mathbf G - \mathbf G^{\mathsf T}) - \mathbf K\right)\mathbf U = \mathbf 0,
\quad
\mathbf A = \int \mathbf N^{\mathsf T}\mathbf P^{\mathsf T}\mathbf C\mathbf P\mathbf N,\;
\mathbf G = \int \mathbf N^{\mathsf T}\mathbf P^{\mathsf T}\mathbf C\mathbf Q\mathbf N',\;
\mathbf K = \int \mathbf N'^{\mathsf T}\mathbf Q^{\mathsf T}\mathbf C\mathbf Q\mathbf N',
\tag{R18.4}
$$

once $\mathbf U = \mathbf N(\varphi)\,\mathbf x$ is discretised with 1D elements in the angle
{cite:p}`leguillon1987`. $\mathbf A$ and $\mathbf K$ are symmetric and
$\mathbf G - \mathbf G^{\mathsf T}$ skew, so the roots come in pairs $\pm\lambda$ (and in
complex-conjugate pairs). $\lambda = 0$ is always a root: the rigid translations, with
Jordan chains (the $\log r$ fields of a force at the point). A root with
$0 < \operatorname{Re}\lambda < 1$ has unbounded stress.

### 3.2 Normalisation

Each mode is scaled so that the largest stress component of $\mathbf S(\varphi)$ over all
angles is $1$ and real: its intensity $K$ is then that component's intensity, in
Pa m$^{1-\lambda}$, and the field is $\operatorname{Re}(K\,r^{\lambda}\mathbf U)$.

### 3.3 Intensities from a section solution

The section's displacement near $\mathbf p$ (its warping for the given forces, R3, or the
free beam's warping under a thermal or moisture load, R14) is

$$
\mathbf u(r, \varphi) = \sum_{\operatorname{Re}\lambda_j \le \lambda_{\max}}
\operatorname{Re}\!\left(K_j\,r^{\lambda_j}\mathbf U_j(\varphi)\right) + \mathbf p_2(y, z) + \dots,
\tag{R18.5}
$$

where $\mathbf p_2$, a quadratic polynomial in $(y, z)$ for each component, takes the
regular part that the beam's own strains drive (section 2.2) and the rigid motion. The
$K_j$ and the polynomial are fitted by least squares to the nodes within a radius $R$ of
$\mathbf p$; the singular modes' $K_j$ are reported, with the fit's relative residual.

### 3.4 Averaged stress

Along a ray $\varphi$ from the corner, the stress averaged over $0 < r < d$ is

$$
\bar{\boldsymbol\sigma}(d) = \frac1d\int_0^d \boldsymbol\sigma\,dr
= \sum_{\text{singular}} \operatorname{Re}\!\left(K_j\,\mathbf S_j(\varphi)\right)\frac{d^{\lambda_j - 1}}{\lambda_j}
+ \left[\boldsymbol\sigma_h(d) - \sum_{\text{singular}}\operatorname{Re}\!\left(K_j\,\mathbf S_j(\varphi)\right) d^{\lambda_j - 1}\right],
\tag{R18.6}
$$

the singular terms integrated exactly and the rest, the finite-element stress
$\boldsymbol\sigma_h$ at $r = d$ less its singular terms, taken as constant over $(0, d)$
(it is regular there). This is the point- and average-stress idea of
{cite:t}`whitney1974`: the characteristic distance $d$ is a property of the material
system, measured, not computed. $\bar{\boldsymbol\sigma}$ turns into the sector's material
axes and goes through the ply criteria (R7).

## 4. Algorithm

1. `corner_sectors(mesh, node)`: for each element at the node, the angles of its two edges
   at the node (the tangent of a quadratic edge, $-3\mathbf x_a + 4\mathbf x_m - \mathbf x_b$),
   chained into one run that starts at a free face; neighbouring sectors of one stiffness
   and one set of axes merge.
2. `corner_spectrum`: quadratic 1D elements in $\varphi$, at least 4 per sector and none
   wider than $\pi/64$, so the roots are good to about $10^{-7}$; (R18.4) as the companion
   matrix of $\mathbf x'' = \mathbf A^{-1}(\mathbf K\mathbf x - \mathbf H\mathbf x')$
   ($\mathbf A$ positive definite, Cholesky), a dense standard eigenproblem. Roots with
   $|\operatorname{Im}\lambda| \le 10^{-9}|\lambda|$ are taken as real; a root is singular
   if $10^{-5} < \operatorname{Re}\lambda < 1 - 10^{-5}$.
3. `corner_field`: the fit (R18.5) over the nodes within $R$ (by default 4 times the
   longest element edge at the node), columns scaled by $(r/R)^\lambda$.
4. `CornerField.averaged_stress(d, phi)`: (R18.6), with $\boldsymbol\sigma_h(d)$ from
   `SolidSectionAnalysis.stress_at` at the point found by an inverse map of the element on
   the ray's side.

## 5. Implementation

`solid/corner.py`: `CornerSector`, `CornerSpectrum` (`modes`, `singular_modes`,
`all_eigenvalues`), `CornerMode` (`lam`, `exponent`, `displacement`, `stress`,
`reference`), `corner_sectors`, `corner_field`, `CornerField` (`intensities`, `residual`,
`singular_stress`, `averaged_stress`) and `AveragedStress` (`stress`, `stress_material`,
`singular`, `exposures`). `solid.structured.graded` grades a patch's cells geometrically
toward an edge, so a coupon mesh can be refined at its corners.

## 6. Limits

1. **Solid engine only.** Thin-wall kinematics cannot hold a free-edge field; the
   thin-walled engine has none (parity plan, solid-only list).
2. **Weak singularities.** Free edges of angle-ply laminates have
   $1 - \lambda$ of a few hundredths (Wang and Choi's 0.0256 at $\pm 45°$), so
   $r^{\lambda - 1}$ is nearly a constant and a large regular part offsets it: $K$ is well
   defined and converges, but it is not a measure of the stress by itself. Use the averaged
   stress (R18.6) for strength.
3. **The fit radius** must lie inside the corner's own neighbourhood, with no other corner
   or free face within it, and the mesh must resolve the field there (graded toward the
   corner). The kernel's section mesher has no in-plane grading yet (kernel gap, logged in
   its D manual).
4. **One contiguous run.** Two fans of elements that touch only at the node are refused.
5. **Logarithmic terms.** Repeated roots with Jordan chains other than $\lambda = 0$
   (possible at special angles) give $r^\lambda\log r$ terms that the fit does not hold; the
   residual shows them.
6. **Not yet:** jumps between section meshes (B2b) and layup changes along the span (B2c).

## 7. Verification

`tests/test_corner.py` and worked example 56:

| Result | Check | Test |
|---|---|---|
| (R18.4) | isotropic 270° re-entrant corner: 0.5445, 0.9085 in plane and 2/3 antiplane {cite:p}`williams1952`, to $2\times10^{-6}$ | `test_isotropic_re_entrant_corner_matches_williams` |
| (R18.4) | a crack has three roots $1/2$; a closed point and a 90° corner none | `test_crack_has_three_square_root_modes_and_a_closed_point_none` |
| (R18.4) | free edge of $[\theta/-\theta]_s$ graphite-epoxy {cite:p}`pipes1970` at 15° to 75° against {cite:t}`wang1981`, to $3\times10^{-4}$ | `test_free_edge_of_angle_ply_matches_wang_and_choi` |
| (R18.2) | the normalised shape has $\max|S| = 1$; the free faces are traction free | `test_mode_shape_is_normalised_and_stress_matches_traction_free_faces` |
| (R18.5) | a field of one mode plus a rigid motion and a linear field gives its $K$ to $10^{-5}$ | `test_sectors_of_a_mesh_node_and_intensity_of_a_one_mode_field` |
| (R18.5), (R18.6) | the $[45/-45]_s$ coupon under tension: $K$ and the shear averaged over 0.1 ply converge (0.2 % and 0.3 % between the finest meshes) while the edge peak keeps growing | `test_coupon_intensity_and_averaged_stress_converge_while_the_peak_grows`, example 56 |
| (R18.6) | the averaged stress goes through the ply criteria | `test_coupon_averaged_stress_is_checked_with_the_ply_criteria` |

## 8. References

{cite:t}`williams1952` for the isotropic wedge; {cite:t}`pipes1970` for the free-edge
laminate; {cite:t}`wang1981` for its exponents; {cite:t}`leguillon1987` for the
finite-element corner eigenproblem; {cite:t}`whitney1974` for averaged-stress criteria.
Full entries are in the [bibliography](R0_notation.md#bibliography).
