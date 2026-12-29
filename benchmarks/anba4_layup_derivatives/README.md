# ASM's layup derivatives against ANBA4's finite differences

**Code to code.** `solid.solid_section_derivative` and `point_stress_derivative` differentiate a
section exactly with respect to a ply's angle, tilt or thickness. ANBA4
(https://github.com/ANBA4/anba4) has no derivatives, so here it solves each section six more
times, with one parameter changed by one, two and three steps either way, and the seven-point
central difference of its answers is the reference.

```bash
python benchmarks/anba4_layup_derivatives/run.py            # ASM against the stored numbers
ANBA4_PYTHON=/path/to/env/bin/python ANBA4_VERSION=<commit> \
  python benchmarks/anba4_layup_derivatives/run.py --anba4  # runs ANBA4 again (69 runs, 90 s)
pytest tests/test_benchmark_anba4_layup_derivatives.py
```

[../anba4_same_mesh/README.md](../anba4_same_mesh/README.md) says how to install ANBA4.

## Sections and parameters

All made up (`layup_sections.py`), with a carbon, a glass and a core of ordinary size.

| section | what it is | parameters |
|---|---|---|
| `box` | two closed cells, sandwich skins, three webs of another laminate | a carbon skin ply's angle, the skin core's thickness, a web ply's angle and another's thickness |
| `shell` | one closed curved wall with an uneven outline, every wall angle different | two plies' angles, one thickness |
| `strip` | an inclined strip off the origin, its plies tilted out of its plane | an angle, two tilts, one thickness |

Each changed section is meshed again from its changed layup, so the reference uses neither
ASM's derivatives nor the node velocities that ASM's thickness derivative reads.

ANBA4 turns a ply by two angles and has no tilt. The strip's carbon is isotropic across its
fibre, so the fibre's direction fixes the ply, and `without_tilt` gives that direction by two
angles. ANBA4's stresses are then turned about the fibre back to the tilted ply's axes.

## What is compared

The derivatives of the 6 × 6, of the mass matrix and of the ply stresses (mean over a cell, in
the ply's axes, 16 cells per section, for one load with all six section forces held fixed). The
error is the largest difference over the largest entry of the derivative; the matrices are first
scaled by the section's own diagonal.

## Tolerance

**1e-7**, from the error of the reference and not from the result:

- **Truncation.** The seven-point difference is off by `h^6 f^(7) / 140`. A stiffness varies with
  an angle as `cos 4θ` at its fastest, so with a 0.5° step this is about 1e-11 for one ply and is raised by
  the section's own response. Halving the step from 1° to 0.5° (and the thickness step from 5 % to
  2.5 % of the ply) cut the largest difference from 1.0e-6 to 1.5e-8, by 2^6, so what
  is left is ANBA4's difference and not ASM's derivative.
- **Round-off.** The two codes agree to about 1e-12 on one mesh
  ([V9](../../docs/v/V9_anba4_same_mesh.md)). Divided by a step that changes the section by 1e-3 to
  1e-2, that is 1e-10 to 1e-9.

`RESULTS.md` holds the last run. ANBA4 models straight, prismatic sections, so the derivatives of
curved, twisted and tapered sections, and those of the thermal loads and the mode basis, are not
checked here.
