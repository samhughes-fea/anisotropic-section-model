# ASM's section damping matrix against ANBA4

**Code to code.** `SolidSectionAnalysis.damping_matrix` solves the section with complex moduli
`C + i C''` (R16). ANBA4 (https://github.com/ANBA4/anba4) has no damping, so its elastic answers are
used in two ways, on the made-up sections of [../anba4_layup_derivatives](../anba4_layup_derivatives/README.md)
(the strip without its tilts), with made-up loss factors, a different one on every modulus.

```bash
python benchmarks/anba4_damping/run.py            # ASM against the stored numbers
ANBA4_PYTHON=/path/to/env/bin/python ANBA4_VERSION=<commit> \
  python benchmarks/anba4_damping/run.py --anba4  # runs ANBA4 again (21 runs, 1 min)
pytest tests/test_benchmark_anba4_damping.py
```

1. **Energies, ply by ply.** ANBA4 gives the stresses in each ply under each unit section force. A
   ply loses `int s^T S C'' S s dA` of them, `S` its compliance: Adams and Bacon's strain-energy
   method. This is the loss of the section's flexibility, `F D F`, under an axial force, bending and
   torque, whose warping minimises the energy. ASM damps one ply at a time, 14 in all.
   First, ANBA4's strain energies must add up to its own flexibility.
2. **The whole 6 × 6.** ANBA4 solves the section with every ply's stiffness changed to `C + t C''`,
   at `t` = ±1, ±2 and ±3. The odd polynomial through the six answers, taken at `t = i`, is
   `Im K(C + i C'')`, shear included.

With shear forces the energies miss 0.7 to 13 % of the loss: their warping does not minimise the
energy (R16 section 3.3). ANBA4's second answer includes that part and agrees with ASM.

The ply's own loss stiffness `C''` comes from laminate-constitutive-model on both sides, so this checks the
section and not the ply law.

## Tolerance

**1e-7** of the largest entry, from the error of the reference:

- The polynomial leaves out terms from `t^7` on: about `36 η^6`, 3e-8 at the largest loss factor (3 %) if
  the whole section had it. Stopping at the first power would be wrong by up to 1.2e-4.
- ANBA4's round-off, 1e-12 of a stiffness, is 1e-10 to 1e-9 of a loss a hundred to a thousand times smaller.
- The energy check has no truncation: its loss factors are scaled by 1e-5, where the loss is
  linear in them to 1e-14, and complex arithmetic keeps its digits.

`RESULTS.md` holds the last run. Not checked here: curved, twisted and tapered sections, which
ANBA4 does not model.
