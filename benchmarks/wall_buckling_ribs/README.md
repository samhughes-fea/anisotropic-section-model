# How good a half-wave capped at the rib spacing is

The wall buckling check ([R19](../../docs/r/R19_wall_buckling.md)) knows ribs only as the longest half-wave. This benchmark
compares it with a shell model (shell-fem) of three bays of a made-up box, 0.4 by 0.2 m, whose walls are held in the section
plane at each rib. All walls have the same glass plies, 0.5 mm each, with or without a foam core.

```bash
python benchmarks/wall_buckling_ribs/run.py       # prints the table, about 3 minutes
pytest tests/test_benchmark_wall_buckling_ribs.py
```

Load factor of the strips against the shells. Negative: the strips are on the safe side.

| Faces | Core | Rib spacing | Compression | Torque | Torque the other way | Both |
|---|---|---|---|---|---|---|
| [45, -45] | 10 mm | 0.2 m | +0.0 % | -20.4 % | -19.0 % | -12.9 % |
| [45, -45] | 10 mm | 0.4 m | -2.2 % | -14.3 % | -13.3 % | -9.1 % |
| [45, -45] | 10 mm | 0.8 m | -0.2 % | -3.9 % | -3.6 % | -2.6 % |
| [45, 45] | 10 mm | 0.4 m | -5.0 % | -20.8 % | -9.4 % | -14.5 % |
| [45, -45] | 0 mm | 0.2 m | -7.3 % | -67.9 % | -60.7 % | -33.7 % |
| [45, -45] | 0 mm | 0.4 m | -5.6 % | -43.5 % | -41.0 % | -28.2 % |
| [45, -45] | 0 mm | 0.8 m | -2.9 % | -16.5 % | -16.0 % | -10.9 % |
| [45, 45] | 0 mm | 0.4 m | -12.6 % | -43.9 % | -40.5 % | -30.8 % |

- **Compression** agrees within 0.2 % where a whole number of buckles fits between the ribs. Where it does not, the strips are low,
  because they try every half-wave up to the rib spacing.
- **Shear:** the buckles are skewed and cannot meet the ribs, which hold the wall more than the strips know.
- **Ribs that let the walls' cross lines turn along the rib** (`shell(upright=False)`): the foam-cored box in compression
  buckles 2 % earlier, and the strips are 1.8 % and 1.1 % too high at 0.2 and 0.8 m.
- **Mesh:** 50 mm quadratic shells. With 33 mm ones the four loads of the foam-cored box at 0.4 m move by less than 0.3 %.
