# U4 · Axes, conventions, defaults and errors

## The public frame B

Every top-level class (`ThinWalledSection`, `SolidSection`, `SectionStrength`,
`TimoshenkoBeam`, `RestrainedTorsionBeam`, `GeneralizedBeam`, `BeamDynBlade`,
`FormulationWriter.from_section`) takes and returns quantities in one frame, the
geometry kernel's blade frame **B**
([implicit-geometry-kernel R1](https://samhughes-fea.github.io/implicit-geometry-kernel/)),
which every tool of the suite reports vectors in. The module `axes` defines it and
holds every conversion out of it.

| Item | Convention |
|---|---|
| X | Flapwise, towards the suction side |
| Y | Edgewise, towards the trailing edge |
| Z | The beam axis, root to tip; `(X, Y, Z)` is right-handed. B is BeamDyn's blade frame |
| Section points | `(X, Y)`, in metres |
| Strains | `axes.STRAINS = [gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]`, BeamDyn's order, with `gamma_X = u_X' − theta_Y` and `gamma_Y = u_Y' + theta_X` |
| Forces | `axes.FORCES = [F_X, F_Y, N, M_X, M_Y, M_Z]`, work-conjugate to the strains |
| Displacements | `axes.DISPLACEMENTS = [u_X, u_Y, u_Z, theta_X, theta_Y, theta_Z]` |
| Warping | A Vlasov or Benscoter warping degree of freedom is a seventh strain; its force is the bimoment |
| Second moments | The kernel's names: `EI_XX = ∫E Y² dA` (edgewise), `EI_YY = ∫E X² dA` (flapwise), `EI_XY = ∫E X Y dA` |
| Twist θ | Degrees; positive moves the leading edge towards the pressure side (towards feather). The same number as BeamDyn's `initial_twist` and windIO 2.0's `outer_shape.twist`. As a rotation it is −θ about +Z: a section twisted by θ is the untwisted one turned by `axes.rotation6(-θ)` |
| Reference point | Matrices are about the origin unless a `reference=(X, Y)` is given |

## Frames at the boundaries

Three other frames appear only where the package meets other code, and `axes`
converts each:

| Frame | Where | Conversion |
|---|---|---|
| Swapped order: the kernel's Cartesian `(x, y, z) = (Y, X, Z)`, a reflection of B | the kernel's `SectionCut` walls, shell meshes, `solid.SectionMesh`; the section solvers compute in it | `axes.from_swapped`, `to_swapped` (`SWAPPED_TO_B`): x and y swap, and moments, rotations, curvatures and the warping entry change sign; `point_from_swapped` for points |
| Engine: beam axis x, section `(y, z)`, strains `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]` | `thin_walled`, `solid` (moved from 1d-fem) and `closed_form`; `section_analysis.SectionAnalysis` (the contract, [D10](../d/D10_package_boundary.md)) is in B since contract v3 | `axes.from_engine`, `to_engine`. Engine `(x, y, z)` is swapped `(z, x, y)`, so engine section coordinates `(y, z)` are B's `(Y, X)` |
| Kernel twist input: `Station(twist=...)`, `SectionCut.twist`, nose up, τ = −θ | geometry-kernel inputs | `axes.twist_from_kernel`, `twist_to_kernel` (a sign change); `BeamDynBlade.from_geometry` applies it |

```python
from anisotropic_section_model import axes

K_B = axes.from_engine(analysis.stiffness)               # an engine 6 x 6 into B
K_B = axes.stiffness_about(analysis.stiffness, (X, Y))   # ... about a point
K_B = axes.from_swapped(props.stiffness_6x6)             # a shell model's 6 x 6 (mesh order) into B
```

BeamDyn and windIO tables are in B, so `axes.to_beamdyn_frame` only takes the twist
off. The geometry kernel's own `write_windio` writes its input twist without changing
its sign, so its twist has the opposite sign to windIO's and to
`BeamDynBlade.write_windio`'s.

## Units and laminates

| Item | Convention |
|---|---|
| Units | SI throughout: m, N, Pa, kg. Stiffness N, N m and N m²; EΓ N m⁴; mass per length kg/m |
| Laminates | laminate-constitutive-model `Laminate`s; plies listed bottom to top |
| Wall orientation | A wall's laminate normal is `tangent × Z`. For walls that run anticlockwise seen from the tip, it points out of the section, so the bottom ply is on the inside |
| Laminate ids | In a `ThinWalledSection`, laminates are numbered in the order each first appears in the walls; layup derivatives name a ply by `(laminate_id, ply)` |
| Stresses | Ply stresses are in ply material axes, Voigt order `[s11, s22, s33, s23, s13, s12]` |
| Exposure | Inverse strength ratio: linear in the load, 1 at failure. Margin = 1 / exposure − 1 |
| `GJ` and `GJ_free` | `GJ = K[5, 5]` about the shear centre, the other strains held at zero; `GJ_free = 1 / F[5, 5]`, the other forces zero. They differ when walls couple twist to extension or bending |
| `Ip` | Not the polar second moment of area: Benscoter's polar stiffness Σ G t b r_n² [N m²]. The geometric constants `J_t` and `I_p` [m⁴] of an isotropic section are inputs of `SectionAnalysis.from_isotropic`; the rotary inertia of a laminated section is `mass_matrix()[5, 5]` [kg m] |

## Defaults

| Where | Parameter | Default | Meaning |
|---|---|---|---|
| `ThinWalledSection` | `wall_bending` | `"deformable"` | the section moves in its own plane as a frame of its walls; `"restrained"` and `"free"` keep it rigid in its plane, with no hoop curvature of the walls or with each wall bending round freely (too soft for unsymmetric walls) |
| `ThinWalledSection` | `touching` | `None` | no shear flow crosses between two skins that touch, with a `UserWarning` where they touch over more than 0.5 % of the walls' length; `"find"` lets it cross, `"omit"` leaves the warning out. Sections cut from a blade let it cross unless `trailing_edge_bond="omit"` |
| `ThinWalledSectionAnalysis` | `hoop` | `"deformable"` | the same three options |
| `ThinWalledSection.from_segments`, `from_blade_mesh` | `tol` | 1e-9 | points closer than this are one point |
| `ThinWalledSection.from_geometry` | `thickness_tol` | 0.01 | relative mismatch allowed between a laminate and the cut's wall thickness |
| matrix methods | `reference` | `(0, 0)` | about the origin |
| `SectionStrength.from_thin_walled` | `strengths`, `points_per_wall`, `points_per_ply` | `None`, 5, 3 | strengths from the material cards; points along each wall and through each ply, ends included |
| `SectionStrength.evaluate`, `stresses`, `derivative` | `order` | `"beam"` | forces in B's `axes.FORCES` order; `"analysis"` takes engine forces about the origin |
| `SectionStrength.derivative`, `gradients` | `criteria`, `tol` | `("max_stress", "tsai_wu")`, 1e-3 | the smooth criteria; the relative gap below which `near_tie` is set |
| `material_strength` | `S23`; `Zt`, `Zc` | Puck's Yc / (2 (1 + p_TT)); Yt, Yc | transversely isotropic ply |
| `material_strength` | `F_star` | −0.5 | normalised Tsai–Wu interaction |
| `material_strength` | `p_TL_t`, `p_TL_c`, `p_TT` | 0.30, 0.25, 0.25 | Puck inclination parameters (glass/epoxy; carbon/epoxy is about 0.35, 0.30, 0.25 to 0.30) |
| `TimoshenkoBeam` | `n_elements`, `shear` | 20, `True` | exact elements; `shear=False` or a 4 × 4 gives Euler–Bernoulli |
| `RestrainedTorsionBeam.from_section` | `vlasov`, `other_strains`, `n_elements` | `False`, `"free"`, 80 | Benscoter; GJ_free; finite elements for general supports |
| `RestrainedTorsionBeam.cantilever_tip_torque` | `tip_warping` | `"free"` | |
| `GeneralizedBeam` | `n_elements`, `warping`, `distortional_modes`, `extensible` | 40, `"full"`, all, `False` | shear lag on; every distortional mode; inextensible walls |
| `SectionAnalysis.from_isotropic` | `kappa` | 5/6 | shear correction factor |
| `SectionAnalysis.from_matrices` | `frame`, `rtol` | `"public"`, 1e-8 | the table's frame; symmetry tolerance |
| `SectionMesh.from_thin_walled` | `junctions` | `"auto"` | mitre where two walls meet cleanly, stand a web on the face it meets; `"butt"` for corners that are not wrapped |
| `BeamDynBlade.write` | `version`, `quadrature`, `refine` | 5, 2, 1 | OpenFAST 5; trapezoidal quadrature |

## Errors

Errors are raised when an object is built or a function is called.

| Error | Raised by | When |
|---|---|---|
| `ValueError` | `ThinWalledSection` | no walls, a wall whose ends coincide or whose length is zero, a point on no wall, walls that do not form one connected section, or an unknown `wall_bending` |
| `ValueError` | `ThinWalledSection.from_blade_mesh` | no `z` for a plain mesh, an element whose material axis is not the beam axis, or no element edges on the plane `z` |
| `KeyError`, `ValueError` | `ThinWalledSection.from_geometry` | no laminate for a wall (by exact label or callable); a skin or cap laminate thicker or thinner than the cut by more than `thickness_tol` |
| `TypeError`, `ValueError` | `SectionStrength.from_thin_walled`, `from_solid` | `strengths` of the wrong type; no ply or element with a strength |
| `ValueError` | `SectionStrength.evaluate` and the derivatives | forces without six entries; an unknown `order`; a `reference` with `order="analysis"`; a criterion with no exposure gradient |
| `NotImplementedError` | `SectionStrength.influence_derivative` | a check not built by `from_thin_walled` or `from_solid` |
| `ValueError` | `material_strength` | a strength that is not positive, or `F_star` outside (−1, 1) |
| `ValueError` | `TimoshenkoBeam` | a stiffness that is not 6 × 6 or 4 × 4, no length, decreasing `z_nodes`, a load or support off a node, or supports that leave a rigid-body motion free |
| `ValueError` | `RestrainedTorsionBeam` | GJ, EΓ or length not positive; an unknown `other_strains` or `tip_warping` |
| `ValueError` | `GeneralizedBeam` | an unknown `warping`, decreasing `z_nodes`, a load or support not at an element end, or a bad axial-load `distribution` |
| `ValueError` | `SectionAnalysis` | matrices of the wrong shape or not symmetric, an unknown `frame`, a mass that is not a rigid-section mass, a station modifier on a section not in frame B, or pretwist without `axial_points` |
| `ValueError` | `BeamDynBlade` | non-symmetric matrices, fewer than three stations, stations not rising from root to tip, a twist per station missing, both damping kinds, or a `version` other than 3, 4 or 5 |
| `ValueError` | `axes` | an array that is neither a vector of six or more entries nor a square matrix; points not of shape `(..., 2)` |
| `ValueError` | the closed forms | a dimension that is not positive |
