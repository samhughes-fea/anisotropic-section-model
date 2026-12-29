# V19 · Section dynamics against CalculiX

A code-to-code check of [R17](../r/R17_section_dynamics.md) for the solid section: the waves that travel
along a beam, the frequencies at which its section starts to vibrate by itself (cut-ons), and what a steady stress
and a spin do to them. CalculiX (`C3D20` bricks) solves a slab of the beam on ASM's own section mesh.

## Method

A wave $\mathbf g(y, z)\,e^{i(\omega t - kx)}$ repeats itself along the beam up to a phase. A slab one brick
long whose two faces are tied by the phase $kh$ therefore vibrates at the frequencies of the waves of
wavenumber $k$. A second copy of the slab carries the imaginary part. With $k = 0$ the frequencies are the cut-ons,
and both codes solve the same discrete problem.

`benchmarks/calculix_section_waves` has eight cases on three made-up sections: a solid block with its fibres at
30°, an oval tube of two off-axis plies (carbon at 35°, glass at −20°), and the same tube cross-ply.

- **At rest:** the lowest six cut-ons, and the lowest six waves at $k$ = 15 /m.
- **Under a steady stress:** the waves under an axial force, two bending moments and a torque together. CalculiX
  gets ASM's stresses as initial stresses and must find them in equilibrium: its displacements vanish.
- **Spinning at 600 rad/s about the beam's axis**, with the centrifugal stresses, the spin softening and
  the Coriolis term: cut-ons, and waves at $k$ = 40 /m under an axial force.

CalculiX 2.24 gives a wrong Coriolis term once faces are tied by `*EQUATION`. A rigid translation stays still in
space, so in the turning frame it whirls at exactly 600 rad/s; CalculiX gives 608 rad/s without ties (a double root, which its
round-off splits) and 2287 rad/s with them. The spinning cases therefore use no ties. A cross-ply section is symmetric
about any plane across the beam, so plain supports hold its cut-ons and a quarter of its standing wave exactly.

**Tolerance: 2e-6 at rest, 1e-4 spinning**, from CalculiX's own errors. A tied slab's error falls fourfold when the slab is
halved, and is at most 1e-6 at the length used. The spinning frequencies come from a truncated set of modes and
move by up to 5e-5 with their number. The benchmark's
[README](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/calculix_section_waves/README.md)
gives the numbers.

## Results

```{include} measured/V19.md
```

## What it shows

ASM's inertia, geometric stiffness, spin softening and Coriolis term are right for laminated solid sections, off-axis
plies included for all but the Coriolis term. Leaving the stress and the spin out would show: the
frequencies or wavenumbers would be off by 3 to 21 %.

## What stays unchecked by a separate code

- The Coriolis term with off-axis plies, or with the spin axis across the beam, as on a rotor blade: these need the ties
  that CalculiX gets wrong.
- A steady shear force. Its bending moment grows along the beam, so no slab repeats itself.
- The steady stresses themselves, which are ASM's here. [V9](V9_anba4_same_mesh.md) and [V10](V10_opensg.md) check those of the
  section forces.
- Curved, twisted and tapered sections, and the shear-deformable walls.
- The terms of R17 section 3.9 (a general prestress on a mode basis, Brazier flattening).
