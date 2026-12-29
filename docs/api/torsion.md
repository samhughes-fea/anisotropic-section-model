# Restrained torsion and generalised beam theory

Benscoter and Vlasov torsion of a prismatic beam, and generalised beam theory
(warping, shear lag, distortion and ribs). Both are reference checks of a section,
not beam solvers ([D10](../d/D10_package_boundary.md)).

```{eval-rst}
.. currentmodule:: anisotropic_section_model

.. autoclass:: RestrainedTorsionBeam
   :members:

.. autoclass:: TorsionResponse
   :members:

.. autoclass:: GeneralizedBeam
   :members:

.. autoclass:: SectionModes
   :members:

.. autoclass:: GBTSolution
   :members:
```

## Joining the GBT modes of two sections ([R5](../r/R5_gbt.md))

```{eval-rst}
.. currentmodule:: anisotropic_section_model.gbt_alignment

.. autofunction:: gbt_signature

.. autofunction:: align_gbt_pair

.. autofunction:: rotate_gbt_basis

.. autofunction:: metric_turn

.. autofunction:: mass_transform

.. autodata:: MIN_MATCH
```
