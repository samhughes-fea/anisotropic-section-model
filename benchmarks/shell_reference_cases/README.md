# ASM against shell-fem's reference cases R1 to R7

shell-fem solves clamped boxes and tubes as shells and publishes the answers for section models
to compare with (its V12 page). This benchmark builds the same beams from ASM's sections alone.

```bash
python benchmarks/shell_reference_cases/run.py                        # every case, about two minutes on four cores
python benchmarks/shell_reference_cases/run.py R1 R7                  # some cases, printed only
python benchmarks/shell_reference_cases/run.py --read ../shell-fem    # copy the shell's numbers again, then run
```

Two beams are compared with each shell:

- `6x6`: section forces from equilibrium and strains from the 6 × 6 flexibility of the stations,
  integrated along the span. Nothing at the clamp or the free end is in it.
- `modes`: a cantilever on the section's `"spectral"` mode basis with every amplitude held at the
  root, as the shell's clamp holds every degree of freedom (`mode_beam.py`, only what these cases
  need; the project's beam elements are 1d-fem's).

`shell_reference.json` holds a copy of shell-fem's stored results with their commit. Nothing in it
enters ASM's side. Results: [RESULTS.md](RESULTS.md); discussion:
[V14](../../docs/v/V14_shell_reference_cases.md).
