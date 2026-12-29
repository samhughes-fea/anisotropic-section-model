# The solid engine

The classes and functions of `solid`, which work in the engine frame [U4]. [`SolidSection`](sections.md)
is the public-frame class over them. The recipes are in [U8](../u/U8_solid_how_to.md) for 2D meshes and in
[U9](../u/U9_thin_walled_how_to.md) for shear-deformable walls ([`WallMesh`](sections.md)); the theory
is in [R3](../r/R3_solid_section.md).

## Section analysis

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autoclass:: SolidSectionAnalysis
   :members:
```

## Meshes and materials

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autoclass:: SectionMesh
   :members:

.. autofunction:: structured_mesh

.. autofunction:: rectangle_patch

.. autofunction:: arc_patch

.. autofunction:: graded

.. autofunction:: read_gmsh

.. autofunction:: kernel_layer_split

.. autofunction:: kernel_stack_split

.. autofunction:: section_mesh_from_cut

.. autofunction:: parse_section_mesh_2d

.. autofunction:: write_section_mesh_2d

.. autoclass:: SolidMaterial
   :members:

.. autoclass:: GeneralSolidMaterial
   :members:

.. autofunction:: material_from_card

.. autofunction:: material_axes
```

## Loads along the beam and end zones ([R15](../r/R15_section_loads.md), [R14](../r/R14_hygrothermal_sections.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autoclass:: SectionLoad
   :members:

.. autoclass:: SectionLoads
   :members:

.. autoclass:: LoadResponse
   :members:

.. autoclass:: HygrothermalEndZone
   :members:
```

## Decaying modes ([R13](../r/R13_section_spectrum.md), [R5](../r/R5_gbt.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autoclass:: SectionSpectrum
   :members:

.. autoclass:: SpectralMode
   :members:

.. autoclass:: CoupledModes
   :members:

.. autoclass:: SolidCrossSectionModes
   :members:

.. autofunction:: gbt_decay_rates

.. autofunction:: benscoter_decay_rates
```

## Spin and prestress ([R17](../r/R17_section_dynamics.md))

`prestress_stiffness`, `spin_softening` and `gyroscopic` are with the mode basis, on
[the section contract's page](contract.md).

## Corners, free edges and jumps ([R18](../r/R18_corners_and_jumps.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autofunction:: corner_field

.. autoclass:: CornerField
   :members:

.. autofunction:: corner_spectrum

.. autoclass:: CornerSpectrum
   :members:

.. autoclass:: CornerMode
   :members:

.. autofunction:: corner_sectors

.. autoclass:: CornerSector
   :members:

.. autoclass:: SectionJump
   :members:

.. autoclass:: JumpResponse
   :members:

.. autofunction:: drop_mesh

.. autofunction:: interface_length

.. autofunction:: delamination_release

.. autoclass:: DelaminationRelease
   :members:

.. autofunction:: ply_end_field

.. autoclass:: PlyEndField
   :members:
```

## Taper and layup derivatives ([R9](../r/R9_pretwist_taper.md), [R8](../r/R8_layup_derivatives.md))

The derivatives of thermal loads, mode bases, spectra, distributed loads and end zones are on
[Sections](sections.md).

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autofunction:: solid_section_taper

.. autofunction:: solid_taper_derivative

.. autoclass:: TiltParameter
   :members:

.. autofunction:: solid_section_derivative

.. autofunction:: point_stress_derivative
```

## Comparing two section models

```{eval-rst}
.. currentmodule:: anisotropic_section_model.solid

.. autofunction:: compare_analyses

.. autofunction:: compare_cut

.. autofunction:: compare_thick_stations

.. autoclass:: StationComparison
   :members:

.. autoclass:: TermComparison
   :members:

.. autofunction:: named_stiffness

.. autofunction:: published_from_record

.. autodata:: ABSENT
```
