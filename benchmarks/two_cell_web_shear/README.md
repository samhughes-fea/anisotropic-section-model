# How the webs of a two-cell box share a shear force

Kept rigid in its own plane, ASM's thin-walled section gives the inner web of an aluminium two-cell
box 10 % more shear stress than the solid section and OpenSG do
([#377](https://github.com/samhughes-fea/anisotropic-section-model/issues/377)). This benchmark
finds out why, and compares both thin-walled options on ten composite layups.

```bash
python benchmarks/two_cell_web_shear/run.py       # rewrites RESULTS.md and results.json
pytest tests/test_benchmark_two_cell_web_shear.py
```

- The rigid section (`hoop="free"`) gives the textbook shear flow, solved separately here, to
  0.012 %.
- With Poisson's ratio zero it agrees with the solid section to 0.33 % at 4 mm walls and 0.18 % at
  2 mm, so the rest is the walls' thickness. With Poisson's ratio 0.3 the 10 % stays as the walls
  get thinner.
- The standard section, whose walls move in the section plane (`hoop="deformable"`), agrees with
  the solid section to 0.4 % at 4 mm and half that at 2 mm.
- On the composite layups the standard section is within 2.3 % on shear stiffness and 1.8 % on web
  shear. The rigid one is up to 136 % and 79 % off, and over 20 times on one layup.

So the difference comes from the assumption that the section is rigid in its own plane, not from
thin walls as such (decision [0010](../../docs/decisions/0010-deformable-thin-walled-section.md)).
No correction factor is applied. Results: [RESULTS.md](RESULTS.md).
