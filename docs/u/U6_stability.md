# U6 · Stability, deprecation and migration

## What is public

The public API is:

- the names in `anisotropic_section_model.__all__`, which the package's `__init__.py`
  imports, and those of the module `axes`;
- the section contract that a beam code reads, the `__all__` of `section_analysis`, and
  the functions listed in [D10](../d/D10_package_boundary.md), versioned by
  `SECTION_API_VERSION`;
- the engine subpackages `thin_walled` and `solid`, through their own `__all__`, and
  `ply_failure` and `gbt_alignment`;
- the optional adapters to external section codes, the modules in the `__all__` of
  `external`.

A check on every pull request compares these names with `main` ([D3](../d/D3_testing.md)).
The [API reference](../api/index.md) documents them. Import a name from the package that
lists it (`solid.SolidSectionAnalysis`), not from the module it is written in. Any other module path, such as
`anisotropic_section_model.thin_wall`, and any name that starts with an underscore
are internal and may change without notice. Import the top-level names from the
package:

```python
from anisotropic_section_model import ThinWalledSection, SectionStrength, axes
```

## Versions and deprecation

The package is before 1.0, released as 0.x tags. A public name is deprecated for at
least one release, with a `DeprecationWarning` that names its replacement, before it
is removed; a removal is listed under **Removed** in the
[changelog](../../CHANGELOG.md). The shared rules are in
[API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md)
and [versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md).

The section contract has its own version, `SECTION_API_VERSION = (major, minor)`: a
new optional field is a minor bump, and renaming, re-signing or reshaping a field is a
major bump, agreed with 1d-fem. 1d-fem refuses a provider whose major version differs
from its own ([D10](../d/D10_package_boundary.md)).

## Currently deprecated

| Name | Since | Replacement | Removed in |
|---|---|---|---|
| `thin_walled.ThinWalledSection`, `thin_walled.Wall` (also from `thin_walled.thin_walled_geometry`) | 0.9.0 | `thin_walled.MidlineGeometry`, `thin_walled.MidlineWall` | 1.0 |
| `thin_wall.BEAMDYN_FROM_ONEDFEM` | 0.9.0 | `axes.FROM_ENGINE`, or `axes.from_engine` | 1.0 |
| `ThinWalledSection.EI_xx`, `EI_yy`, `EI_xy` (their swapped-order meaning) | 0.11.0 | `EI_YY` (flapwise, ∫E X²), `EI_XX` (edgewise, ∫E Y²), `EI_XY` | 1.0 |
| `axes.MIRROR`, `beamdyn.MIRROR` | 0.11.0 | `axes.SWAPPED_TO_B` | 1.0 |
| `SectionAnalysis.from_isotropic(I_y=, I_z=, y_sc=, z_sc=)` | 0.12.0 | `I_YY=`, `I_XX=`, `Y_sc=`, `X_sc=` (frame B) | 1.0 |
| `SectionAnalysis.from_matrices(frame="engine")` | 0.12.0 | `frame="public"` (the default), matrices in B | 1.0 |
| `SectionStrength` `order="analysis"` | 0.12.0 | B forces (`order="beam"`, the default) | 1.0 |
| `solid.from_geometry.section_mesh_from_cut`, `SolidSection.from_cut`, `solid.compare.compare_cut` without `mesh=` (ASM's own section mesher) | 0.22.0 | the geometry kernel's solid section mesh (`implicit_geometry_kernel.mesh.section_solid_mesh` with `split=solid.from_kernel.kernel_layer_split(cut, laminates)`), bound by `SectionMesh.from_kernel`, `SolidSection.from_kernel_mesh` or `compare_cut(mesh=)` | once the kernel's mesher handles the sections this one does, not before 0.24.0 |

## Removed in 0.22.0

Deprecated since 0.17.0 to 0.19.0 and now gone:

| Name | Use instead |
|---|---|
| `thin_walled.PlyMaterial(E1, E2, G12, nu12, G13, G23, rho)` | laminate-constitutive-model's `MaterialCard`, or `thin_walled.laminate.card_from_constants` with the same arguments |
| `thin_walled.Ply(material, angle_deg, thickness)` | laminate-constitutive-model's `Ply(material, thickness, angle)`, or `thin_walled.laminate.make_ply`; **the order of thickness and angle is swapped** |
| `ply_failure.PlyStrength(...)` | `ply_failure.material_strength(...)`, the same arguments, which gives laminate-constitutive-model's `MaterialStrength` |
| `solid.bond_matrix(R)` | laminate-constitutive-model's `bond_matrix_3d(R)` |
| laminates keyed by a wall's region or kind (`{"skin": ...}`) | the full wall label, or a callable `laminates(wall)` |
| `SolidSection(taper_rates=)`, in the mesh's axes `(y, z)` | `node_rates=`, in B: the two columns swapped. `solid.SolidSectionAnalysis(taper_rates=)` is unchanged |

## Migrating to frame B

Before 0.11.0, the public frame was the geometry kernel's Cartesian
order, with x towards the trailing edge and y towards the suction side, a reflection
of B. For the same physical section:

| Before | After |
|---|---|
| a point or force `(x, y)` | `(X, Y) = (y, x)`: `axes.point_from_swapped` |
| moments, rotations, curvatures, twist rates, `omega`, the bimoment | also change sign |
| a 6 × 6 or 7 × 7 `K` | `axes.from_swapped(K)`; extension–twist and bending–twist terms keep their size and change sign |
| `summary()` keys `EI_xx`, `EI_yy`, `shear_centre_x` | `EI_YY`, `EI_XX`, `shear_centre_X`, ... |
| strain and force names `gamma_x`, `Fx`, ... | `axes.STRAINS`, `axes.FORCES` (`SWAPPED_STRAINS`, `SWAPPED_FORCES` keep the old names) |

BeamDyn and windIO output is unchanged, because B is BeamDyn's frame. Meshes and
geometry-kernel cuts stay in the kernel's order and are converted on the way in, so
`from_blade_mesh`, `from_geometry` and `SolidSection.from_cut` need no change.

### The section contract (v2 to v3)

Section contract v3 moves `section_analysis.SectionAnalysis`, the layup derivatives a
beam code reads and `SectionStrength`'s force axis from the solvers' engine frame to B
([D10](../d/D10_package_boundary.md) lists the map of every field). For the same section:

| Contract v2 (engine) | Contract v3 (B) |
|---|---|
| `stiffness` on `[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]` | on `axes.STRAINS`: `axes.from_engine(K)` |
| `classical_stiffness` on `[eps, kappa_y, kappa_z, phi]` | on `[eps, kappa_X, kappa_Y, kappa_Z] = [eps, -kappa_z, -kappa_y, -phi]` |
| centres and `axial_points` in `(y, z)` | `(X, Y) = (z, y)` |
| `mass` keys `y_m`, `z_m`, `I_yy`, `I_zz`, `I_yz` | `Y_m`, `X_m`, `I_YY`, `I_XX`, `I_XY` |
| `mass_matrix()` on `[u_x, u_y, u_z, theta_x, theta_y, theta_z]` | BeamDyn's form on `axes.DISPLACEMENTS` |
| `with_pretwist(k)` about the engine's x | `with_pretwist(-k)`: the rate about +Z |
| `SectionStrength` `order="analysis"` forces | B forces about the origin (the default) |

Every map is a signed permutation, so converting back to the engine frame gives the
v2 numbers bit for bit.
