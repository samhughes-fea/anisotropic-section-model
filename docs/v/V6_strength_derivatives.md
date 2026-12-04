# V6 · Strength and layup derivatives

Checks the ply stresses and exposures of [R7](../r/R7_stress_recovery_failure.md) and the
layup derivatives of [R8](../r/R8_layup_derivatives.md).

## Method

The exposure of each criterion must equal one at each uniaxial strength and scale
linearly with the load. The derivatives are compared with central differences of sections
rebuilt with the ply angle or thickness changed, on an off-centre box with unbalanced,
unsymmetric walls so that every coupling is non-zero; the step is chosen where truncation
and round-off balance. Example 14 checks the recovered ply stresses of a blade section
against a shell model of the same blade, the statics of its section forces, and the critical
ply by every criterion. Example 15 checks the critical-point exposure derivatives of every
criterion, Hashin and Puck included, on a thin-walled and a 2D-meshed box against two
sections rebuilt with the ply changed. The interlaminar stress derivatives, which come from the
recovery's numerical $s$ rates, are checked in `tests/test_strength_layup_derivative.py`
with looser tolerances and are not repeated here.

## Results

```{include} measured/V6.md
```
