# ASM's sections against whole beams in 3D solid elements

Uniform, tapered and twisted beams in 20-node bricks, solved by CalculiX and Abaqus from one
deck. The strain energy of a slab far from both ends, for every pair of section forces, is
compared with ASM's section flexibility integrated over the slab.

```bash
python benchmarks/solid_beam_3d/run.py              # compare with the recorded numbers
python benchmarks/solid_beam_3d/run.py --calculix   # rerun CalculiX (ccx on PATH or CCX_PATH; about 2 minutes)
python benchmarks/solid_beam_3d/run.py --abaqus     # rerun Abaqus (licensed; ABAQUS_COMMAND)
```

`solid_beam_reference.json` holds only the programs' energies, with their provenance and the
SHA-256 of each deck. Results: [RESULTS.md](RESULTS.md); discussion:
[V11](../../docs/v/V11_solid_beams_3d.md).
