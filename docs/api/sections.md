# Sections

Thin-walled sections built from laminate walls, and 2D finite-element sections, in
the public frame B [U4].

```{eval-rst}
.. currentmodule:: anisotropic_section_model

.. autoclass:: ThinWalledSection
   :members:

.. autoclass:: Wall
   :members:

.. autofunction:: condensed_wall_stiffness

.. autoclass:: SolidSection
   :members:

.. autoclass:: anisotropic_section_model.solid.WallMesh
   :members: from_thin_walled
```

Distortion of a thin-walled section that changes along the beam ([R5](../r/R5_gbt.md) section 3.12):

```{eval-rst}
.. autoclass:: anisotropic_section_model.thin_walled.cross_section_modes.CrossSectionModes

.. autoclass:: anisotropic_section_model.thin_walled.gbt_taper.TaperedCrossSectionModes
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.warping_lag.WarpingLag

.. autofunction:: anisotropic_section_model.thin_walled.matched_walls.matched_sections

.. autoclass:: anisotropic_section_model.thin_walled.from_geometry.GeometrySection
```

The trailing-edge bond of a medial trailing edge ([R1](../r/R1_thin_wall.md) section 3.9):

```{eval-rst}
.. automodule:: anisotropic_section_model.thin_walled.trailing_edge_bond
   :members: own_bond_laminate, pressed_bond_laminate, pressed_skin_laminate, medial_trailing_edge, MedialTrailingEdge, BondSegment
```

Fluid pressure on the walls ([R2](../r/R2_coupled_thin_walled.md) section 3.22):

```{eval-rst}
.. autoclass:: anisotropic_section_model.thin_walled.pressure.BeamPressure

.. autoclass:: anisotropic_section_model.thin_walled.pressure.PressureResponse
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.foam_fill.FillStress
   :members: traction

.. autofunction:: anisotropic_section_model.thin_walled.outside_walls

.. autofunction:: anisotropic_section_model.thin_walled.end_thrust
```

Wall strains on a tapered beam ([R9](../r/R9_pretwist_taper.md) section 3.10):

```{eval-rst}
.. autofunction:: anisotropic_section_model.thin_walled.wall_slopes

.. autofunction:: anisotropic_section_model.thin_walled.ply_slopes

.. autoclass:: anisotropic_section_model.thin_walled.TaperedWalls
   :members:
```

Shear flow across two skins that touch ([R1](../r/R1_thin_wall.md) section 3.10):

```{eval-rst}
.. automodule:: anisotropic_section_model.thin_walled.skin_contact
   :members: TouchingSkins, SkinContact, skin_contacts, sharp_edges
```

Thermal and moisture loads ([R14](../r/R14_hygrothermal_sections.md)):

```{eval-rst}
.. autoclass:: anisotropic_section_model.thin_walled.hygrothermal.LinearSectionField
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.hygrothermal.HygrothermalBeamLoad

.. autoclass:: anisotropic_section_model.thin_walled.hygrothermal.HygrothermalSectionResponse
   :members:

.. autoclass:: anisotropic_section_model.solid.hygrothermal.SolidHygrothermalResponse
   :members:

.. autofunction:: anisotropic_section_model.solid.hygrothermal_rate.hygrothermal_gradient

.. autoclass:: anisotropic_section_model.solid.hygrothermal_rate.HygrothermalGradientResponse

.. autofunction:: anisotropic_section_model.solid.hygrothermal_derivative.hygrothermal_derivative

.. autoclass:: anisotropic_section_model.solid.hygrothermal_derivative.HygrothermalDerivative

.. autofunction:: anisotropic_section_model.solid.mode_basis_derivative.mode_basis_derivative

.. autoclass:: anisotropic_section_model.solid.mode_basis_derivative.ModeBasisDerivative

.. autofunction:: anisotropic_section_model.solid.spectrum_derivative.spectrum_derivative

.. autoclass:: anisotropic_section_model.solid.spectrum_derivative.SpectrumDerivative

.. autofunction:: anisotropic_section_model.solid.section_loads_derivative.section_load_derivative

.. autoclass:: anisotropic_section_model.solid.section_loads_derivative.LoadResponseDerivative

.. autofunction:: anisotropic_section_model.solid.end_zone_derivative.end_zone_derivative

.. autoclass:: anisotropic_section_model.solid.end_zone_derivative.EndZoneDerivative
```
