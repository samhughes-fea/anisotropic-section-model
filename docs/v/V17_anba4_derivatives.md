# V17 · Layup derivatives against ANBA4

A code-to-code check of [R8](../r/R8_layup_derivatives.md) for the solid section: ASM's exact
derivatives with respect to a ply's angle, tilt and thickness, against finite differences of
ANBA4 {cite:p}`morandini2010`, an independent open-source code for the same section problem.

## Method

`benchmarks/anba4_layup_derivatives` takes three made-up sections: a two-cell box with sandwich
skins and three webs, a closed curved wall with an uneven outline, and an inclined strip whose plies
are tilted out of its plane. For each of eleven parameters the section is meshed again from its
changed layup at six values, ANBA4 solves all six on the same triangles as ASM, and their
seven-point central difference is the reference. It owes nothing to ASM's derivative code, nor to
the node velocities that the thickness derivative reads.

Compared are the derivatives of the 6 × 6, the mass matrix and the ply stresses (cell means in the
ply's axes, at fixed section forces). ANBA4 turns a ply by two angles only, so the tilted strip uses
a material that is isotropic across its fibre: the fibre's direction then fixes the ply.

**Tolerance: 1e-7** of the largest entry of each derivative. It is set by the reference: the
truncation of the difference at a 0.5° step (2.5 % of a ply's thickness) and ANBA4's round-off over that
step. Halving the step cut the largest difference by $2^6$, the order of the difference, so what is left
belongs to the difference and not to ASM. The benchmark's
[README](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/anba4_layup_derivatives/README.md)
gives the numbers.

## Results

```{include} measured/V17.md
```

## What it shows

ASM's derivatives are those of the section that ANBA4 solves, for turning, tilting and thickening
a ply, in skins, webs and cores. Not covered, because ANBA4 models straight, prismatic sections
under section forces only: curved, twisted and tapered sections, thermal loads and the mode basis.
Those derivatives are checked against ASM's own rebuilt sections (R8 section 7).
