# ASM's thin-walled section against OpenSG's shell walls

Nine synthetic sections given as wall mid-lines and laminates, solved by ASM's
`ThinWalledSectionAnalysis`, by OpenSG as an SG of shell walls (`msg: shell`) and by ASM's solid
section on the same walls meshed through their plies.

```bash
python benchmarks/opensg_same_walls/run.py            # compare with the recorded numbers
OPENSG_PYTHON=/path/to/opensg-env/bin/python \
python benchmarks/opensg_same_walls/run.py --opensg   # rerun OpenSG (about half a minute) and record it
```

`opensg_walls_reference.json` holds only OpenSG's numbers, with their provenance and the SHA-256
of each input. Results: [RESULTS.md](RESULTS.md); discussion: [V10](../../docs/v/V10_opensg.md).
The two-cell box shows what a section rigid in its own plane leaves out: its webs share a shear
force differently (`benchmarks/two_cell_web_shear`).
