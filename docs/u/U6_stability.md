# U6 · Stability, deprecation and migration

## What is public

The public API is:

- the names in `anisotropic_section_model.__all__`, which the package's `__init__.py`
  imports, and the module `axes`;
- the section contract that a beam code reads, `section_analysis.SectionAnalysis` and
  the functions listed in [D10](../d/D10_package_boundary.md), versioned by
  `SECTION_API_VERSION`;
- the engine subpackages `thin_walled` and `solid`, through their own `__all__`, and
  `ply_failure` and `gbt_alignment`.

The [API reference](../api/index.md) documents them. Any other module path, such as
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
| `ThinWalledSection.EI_xx`, `EI_yy`, `EI_xy` (their swapped-order meaning) | next release | `EI_YY` (flapwise, ∫E X²), `EI_XX` (edgewise, ∫E Y²), `EI_XY` | 1.0 |
| `axes.MIRROR`, `beamdyn.MIRROR` | next release | `axes.SWAPPED_TO_B` | 1.0 |

## Migrating to frame B

Before the release after 0.10.0, the public frame was the geometry kernel's Cartesian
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
