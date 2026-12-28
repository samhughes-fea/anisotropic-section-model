# The section contract

What a beam code reads from a section: `SectionAnalysis` in the engine frame, and the
contract version. The fields, frames and versions are in
[D10](../d/D10_package_boundary.md).

```{eval-rst}
.. currentmodule:: anisotropic_section_model

.. autodata:: SECTION_API_VERSION

.. autoclass:: anisotropic_section_model.section_analysis.SectionAnalysis
   :members:

.. autoclass:: anisotropic_section_model.section_analysis.SectionHygrothermal

.. autoclass:: anisotropic_section_model.gbt_alignment.GBTFields
```

## Mode bases (contract 3.5; curved and twisted sections 3.6)

```{eval-rst}
.. autoclass:: anisotropic_section_model.solid.mode_basis.ModeBasis
   :members:

.. autoclass:: anisotropic_section_model.solid.mode_basis.ModeLabel

.. autofunction:: anisotropic_section_model.solid.mode_basis.solid_mode_basis
```

## A section's energy on its nodal unknowns (not part of the contract, R3 section 3.6)

```{eval-rst}
.. autofunction:: anisotropic_section_model.solid.nodal_operators.nodal_operators

.. autoclass:: anisotropic_section_model.solid.nodal_operators.NodalOperators
   :members:
```

## Continuing a mode basis along the beam (contract 3.20, R5 section 3.11)

```{eval-rst}
.. automodule:: anisotropic_section_model.mode_basis_alignment
   :members:

.. autofunction:: anisotropic_section_model.solid.mode_basis.mode_moments
```

## Section dynamics, general prestress and Brazier terms (contracts 3.16, 3.18 and 3.19, R17)

The spectrum at a frequency and the cut-on frequencies are `SectionSpectrum(omega=)` and
`SectionSpectrum.cut_on_frequencies`; a basis' frequency limit is
`ModeBasis.frequency_limit` (`solid.mode_basis.CUT_ON_TOL`). The general geometric tensor and
the Brazier terms of a basis are `ModeBasis.geometric_tensor` and `brazier`
(`solid_mode_basis(geometric_tensor=, brazier=)`, `solid.mode_basis.TENSOR_WARN_BYTES`).

```{eval-rst}
.. automodule:: anisotropic_section_model.solid.section_dynamics
   :members:
```

## Thin-walled engine and layup parameters

```{eval-rst}
.. autoclass:: anisotropic_section_model.thin_walled.ThinWalledSectionAnalysis
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.MidlineGeometry
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.MidlineWall
   :members:

.. autoclass:: anisotropic_section_model.thin_walled.WallLaminate
   :members:

.. autofunction:: anisotropic_section_model.thin_walled.laminate.card_from_constants

.. autofunction:: anisotropic_section_model.thin_walled.laminate.make_ply

.. autoclass:: anisotropic_section_model.thin_walled.layup_sensitivity.LayupParameter
   :members:
```
