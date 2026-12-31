# The thin-walled engine

The classes and functions of `thin_walled`, which work in the engine frame [U4]. Most calls start from
[`ThinWalledSection`](sections.md), which builds them in the public frame B. The recipes are in
[U3](../u/U3_how_to.md) and [U9](../u/U9_thin_walled_how_to.md), the theory in
[R2](../r/R2_coupled_thin_walled.md).

## Section analysis

```{eval-rst}
.. currentmodule:: anisotropic_section_model.thin_walled

.. autoclass:: ThinWalledSectionAnalysis
   :members:

.. autoclass:: MidlineGeometry
   :members:

.. autoclass:: MidlineWall
   :members:

.. autofunction:: thin_walled_from_cut

.. autofunction:: wall_ends

.. autofunction:: trimmed_walls

.. autofunction:: webs_on_foam

.. autoclass:: anisotropic_section_model.thin_walled.junctions.WallEnd

.. autoclass:: anisotropic_section_model.thin_walled.junctions.Trimmed

.. autoclass:: anisotropic_section_model.thin_walled.junctions.Joints

.. autofunction:: stiffness_about

.. autodata:: STRAINS

.. autodata:: FORCES
```

## Wall laminates and wall laws ([R2](../r/R2_coupled_thin_walled.md) section 3.1)

```{eval-rst}
.. currentmodule:: anisotropic_section_model.thin_walled

.. autoclass:: WallLaminate
   :members:

.. autofunction:: card_from_constants

.. autofunction:: make_ply

.. autoclass:: WallStiffness
   :members:

.. autofunction:: condensed_wall_stiffness

.. autofunction:: condense

.. autofunction:: beam_wall_stiffness

.. autofunction:: gbt_wall_stiffness

.. autodata:: WALL_STRAINS

.. autodata:: WALL_RESULTANTS

.. autodata:: DEFAULT_SHEAR_CORRECTION
```

## Local wall buckling ([R19](../r/R19_wall_buckling.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.thin_walled.wall_buckling

.. autofunction:: wall_buckling

.. autoclass:: Strips
   :members:

.. autoclass:: StripBuckling
   :members:

.. autofunction:: core_shear
```

## Ply stresses ([R7](../r/R7_stress_recovery_failure.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.thin_walled

.. autoclass:: SaintVenantRecovery
   :members:

.. autoclass:: WallPointStress
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.stress_recovery.PlyPoint

.. autofunction:: wall_point_stress
```

## Taper ([R9](../r/R9_pretwist_taper.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.thin_walled

.. autoclass:: SectionTaper
   :members:

.. autofunction:: section_taper_from_geometry
```

## Layup derivatives ([R8](../r/R8_layup_derivatives.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.thin_walled

.. autoclass:: LayupParameter
   :members:

.. autofunction:: section_derivative

.. autoclass:: SectionDerivative
   :members:

.. autofunction:: section_analysis_derivative

.. autoclass:: anisotropic_section_model.thin_walled.layup_sensitivity.SectionAnalysisDerivative

.. autofunction:: gbt_section_derivative

.. autofunction:: missing_warping_fields

.. autofunction:: hygrothermal_derivative

.. autoclass:: anisotropic_section_model.thin_walled.hygrothermal_derivative.ThinHygrothermalDerivative

.. autofunction:: taper_derivative

.. autofunction:: wall_point_stress_derivative
```
