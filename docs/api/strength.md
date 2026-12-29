# Strength

Ply stresses and failure exposures over a section under its six forces, the critical
ply and point, and their layup derivatives at fixed section forces.

```{eval-rst}
.. currentmodule:: anisotropic_section_model

.. autoclass:: SectionStrength
   :members:

.. autoclass:: SectionStrengthResult
   :members:

.. autoclass:: CriticalPoint
   :members:

.. autoclass:: SectionStrengthDerivative
   :members:

.. autoclass:: CriticalDerivative
   :members:
```

## Ply strengths and criteria

```{eval-rst}
.. autofunction:: anisotropic_section_model.ply_failure.material_strength
```

The criteria on ply stresses, and what they are built from ([R7](../r/R7_stress_recovery_failure.md) section 3.8):

```{eval-rst}
.. currentmodule:: anisotropic_section_model.ply_failure

.. autofunction:: max_stress

.. autofunction:: tsai_wu

.. autofunction:: hashin

.. autofunction:: puck

.. autofunction:: exposures

.. autofunction:: exposure_gradients

.. autofunction:: ply_stress_from_wall

.. autofunction:: is_strength

.. autodata:: Strength
   :no-value:

.. autodata:: CRITERIA
   :no-value:

.. autodata:: GRADIENT_CRITERIA

.. autodata:: DEFAULT_GRADIENT_CRITERIA
```
