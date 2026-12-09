# V4 · Shell models

Checks the section analyses of [R2](../r/R2_coupled_thin_walled.md) and
[R3](../r/R3_solid_section.md), restrained torsion [R4](../r/R4_restrained_torsion.md),
GBT [R5](../r/R5_gbt.md) and the taper coupling of [R9](../r/R9_pretwist_taper.md) against
shell finite-element models of the same structure.

## Method

The worked examples build a box spar or a blade segment as a shell model in shell-fem,
load it, and compare the shell's response with the beam built on the package's section:
stiffness terms recovered from the shell, tip deflection and twist, bimoment and warping
stress at a clamp, shear lag under a corner load, cap and web deflection under pressure.
The thin-walled section is also compared with the solid section of the same walls, and
with sections cut from the implicit geometry. Each comparison is a check of its example,
with the tolerance stated there; the rows below are re-checked from the examples' saved
results, and CI's `examples` job re-solves every example in full. Examples 01 and 02 (box
spar and blade torsion against shell models) always solve and keep no saved results, so
their checks run only in that job.

## Results

```{include} measured/V4.md
```

## What it shows

The $6\times6$ of a thin-walled box agrees with the shell's to 0.1 % in extension and
bending and to 0.6 % in torsion; the shear stiffness, which the shell model recovers less
precisely, within 4 %. Beam responses built on the section agree with the shell to a few per
cent, and GBT with its distortional and shear-lag modes closes most of the remaining gap.

The taper models are checked without a shell (example 42): the Resal coupling of a thin box
equals the closed form (R9.5), and the section solved on its tapered beam has the
plane-stress energy of a homogeneous tapered strip to $5\times10^{-7}$. On a layered strip it
misses 4 to 6 % of the change the taper makes
([#150](https://github.com/samhughes-fea/anisotropic-section-model/issues/150)), and on
boxes it stays up to 11 % below the Resal coupling, by an amount set by the webs. A shell
model of a tapered box would settle which is right there.
