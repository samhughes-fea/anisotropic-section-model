# How the webs of a two-cell box share a shear force

ASM's thin-walled section gives the inner web of an aluminium two-cell box 10 % more shear stress
than its solid section and OpenSG do ([#377](https://github.com/samhughes-fea/anisotropic-section-model/issues/377)).
This benchmark finds out why, with four solutions of the same box.

```bash
python benchmarks/two_cell_web_shear/run.py       # rewrites RESULTS.md and results.json (half a minute)
pytest tests/test_benchmark_two_cell_web_shear.py
```

- The code is right: it gives the textbook shear flow, solved separately here, to 0.012 %.
- With Poisson's ratio zero it agrees with the solid section to 0.33 % at 4 mm walls and 0.18 % at
  2 mm, so the rest is the walls' thickness.
- With Poisson's ratio 0.3 the 10 % stays as the walls get thinner.
- Thin walls that are free to move in the section plane agree with the solid section to 0.7 %.

So the difference comes from the assumption that the section is rigid in its own plane (R2, A1),
not from thin walls as such. No correction is applied. Results: [RESULTS.md](RESULTS.md).
