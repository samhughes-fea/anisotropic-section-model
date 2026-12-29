# How a clamped channel distorts, against folded plates

An aluminium channel (70 GPa, web 0.12 m) is clamped at one end and carries a torque of 20 N m at the other,
which keeps its shape. The number is the turn of a flange's chord less that of the web's, a quarter from the clamp. The
reference is folded-plate theory, solved without choosing modes: walls are Kirchhoff plates that keep their
length around the section and are free of the force across it, as GBT assumes. GBT has eight modes.
Theory: [R5](../../docs/r/R5_gbt.md) section 3.15.

```bash
python benchmarks/gbt_channel_distortion/folded_plate.py      # the reference (a minute)
pytest tests/test_warping_lag.py -k channel_bends             # GBT against it, at 1.2 m
```

GBT over folded plates, rigid tip / tip that warps:

| Wall, flange [mm] | Poisson's ratio | 0.6 m | 1.2 m | 2.4 m |
|---|---:|---:|---:|---:|
| 2, 100 | 0.3 | 1.116 / 1.031 | 1.000 / 1.003 | 0.998 / 1.003 |
| 4, 140 | 0.3 | 1.587 / 1.097 | 1.018 / 1.009 | 0.999 / 1.004 |
| 2, 100 | 0 | 1.041 / 1.008 | 0.994 / 0.997 | 0.994 / 0.998 |
| 4, 140 | 0 | 1.178 / 1.033 | 1.001 / 1.000 | 0.994 / 0.998 |

Without the bending of the walls by the changing twist (D6 GB-010) the first two rows are 1.24 to 1.28 at 1.2 m and 2.4 m.
The 0.6 m beam is only four to six flanges long, and GBT leaves out the shear of a distortion's own membrane.

## Caps of angled plies

`laminated_plates.py` (half a minute) twists carbon channels and I-sections with laminated plates, the section rigid in its plane and the warping
free, and with GBT beams that have none, two or all of the shear-lag modes. With all of them GBT is within 1 % of the plates. Without,
it is up to 47 % too stiff on sections with [30] caps (D6 GB-029), and within 2 % on [0] sections.
