# V18 · Section damping against ANBA4

A code-to-code check of [R16](../r/R16_section_damping.md) for the solid section: ASM's damping
matrix, solved with complex moduli, against what ANBA4's {cite:p}`morandini2010` elastic solution
of the same section says is lost.

## Method

`benchmarks/anba4_damping` takes three made-up sections (a two-cell sandwich box, a closed curved
wall and an inclined strip, on the same triangles in both codes) with a different loss factor on
every modulus of each ply. ANBA4 has no damping, so its elastic answers are used in two ways:

1. **The energy lost in each ply.** From ANBA4's own stresses under each unit section force, ply $p$
   loses $\int_p \boldsymbol\sigma^\mathsf{T}\mathbf{S}\mathbf{C}''\mathbf{S}\boldsymbol\sigma\,dA$, which
   is the loss of the section's flexibility, $\mathbf{F}\mathbf{D}\mathbf{F}$, for an axial force, bending
   and torque. ASM damps one ply at a time.
2. **The whole matrix.** ANBA4 solves the section at $\mathbf{C} + t\,\mathbf{C}''$ for six real $t$. The odd
   polynomial through its answers, taken at $t = i$, is $\operatorname{Im}\mathbf{K}(\mathbf{C} + i\mathbf{C}'')$ (R16.1).

**Tolerance: 1e-7** of the largest entry, each entry scaled by the section's own diagonal. It is
set by the polynomial's first missing term, 3e-8 at a loss factor of 3 %, and by ANBA4's round-off
over a loss a hundred times smaller than the stiffness. The benchmark's
[README](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/anba4_damping/README.md)
gives the numbers.

## Results

```{include} measured/V18.md
```

## What it shows

ASM puts the right loss in every ply and adds it up to the right matrix, shear terms included.
The energies alone would not: under shear forces they miss 0.7 to 13 % of the loss on these sections,
as R16 section 3.3 derives, and ANBA4's second answer agrees with ASM and not with them.

The ply's loss stiffness $\mathbf{C}''$ comes from laminate-constitutive-model on both sides, so
the ply law is not checked here. Curved, twisted and tapered sections are not covered either: ANBA4
models straight, prismatic ones. They wait for VABS ([V12](V12_vabs.md)).
