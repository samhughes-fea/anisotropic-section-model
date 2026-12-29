# ASM's section dynamics against CalculiX

**Code to code.** `SectionSpectrum(omega=, prestress=, spin=)` and its `cut_on_frequencies` (R17) against the natural frequencies
CalculiX (http://www.calculix.de/, GPL-2.0, run as a program) finds for a slab of the beam in 20-node
bricks, extruded from the same `Q8` section mesh. Sections, materials and loads are made up.

```bash
python benchmarks/calculix_section_waves/run.py              # ASM against the stored frequencies (half a minute)
python benchmarks/calculix_section_waves/run.py --calculix   # runs CalculiX again (ccx on PATH or CCX_PATH; 1 min more)
pytest tests/test_benchmark_calculix_section_waves.py
```

- **Waves.** The two faces of a slab one brick long are tied by the phase `k h`, on two copies for the real and
  the imaginary part. Its vibrations are the section's waves of wavenumber `k`. ASM finds the wavenumber at a frequency,
  so a secant step brings its answer to the same `k`.
- **Cut-ons.** The same with no phase.
- **Steady stress.** ASM's stresses go in as initial stresses, with their tractions on the faces. CalculiX's static step must
  leave them where they are (largest displacement 2e-7 m, a free rigid motion; 1e-14 m where the slab is held), and its
  frequency step then carries their geometric stiffness.
- **Spin.** `*DLOAD, CENTRIF` gives the softening and `*COMPLEX FREQUENCY, CORIOLIS` the Coriolis term.

## CalculiX's Coriolis term and ties

With `*EQUATION` ties CalculiX 2.24 gets the Coriolis term wrong. The run repeats a check with an exact answer: a slab turning at 600
rad/s and free to move in its plane must whirl at 600 rad/s, because a rigid translation stays still in space.
CalculiX gives 608 without ties, a double root split by round-off, and 2287 with them. The spinning cases use no ties.
The cross-ply tube is symmetric about any plane across the beam, so holding `u_x` gives its in-plane cut-ons,
and holding `u_y, u_z` at one end and `u_x` at the other gives a quarter of a standing wave.

## Tolerance

**2e-6** at rest and **1e-4** spinning, relative, on each frequency. Both come from the reference:

- CalculiX prints seven digits: up to 5e-7.
- One brick along the wave: the largest error on the tube is 1.6e-5, 3.9e-6 and 8.9e-7 for slabs of 8, 4 and 2 mm, so it
  falls to zero with the slab, fourfold per halving. The runs use 2 mm.
- `*COMPLEX FREQUENCY` works on the first modes of the slab at rest. With 20, 40, 60 and 100 of them (on a 4 mm slab) the
  spinning cut-ons differ from ASM's by 1.1e-5, 1.5e-6, 3.9e-6 and 5.5e-5, without a trend. The runs use 60.
- The quarter wave has 24 bricks: 1.5e-5, against 4.3e-5 with 12.

`RESULTS.md` holds the last run, with the difference there would be if ASM left the stress and the spin out.

Not checked here: the Coriolis term with off-axis plies or a spin axis across the beam, a steady shear force, and
curved, twisted and tapered sections ([V19](../../docs/v/V19_calculix_section_waves.md)).
