# GBT sections of tubes that change shape, against shells

Three clamped isotropic tubes, 12 m long with a 30 mm wall, start as a circle of 1 m radius and
turn into an ellipse. Each carries a rigid plate at the tip with a flapwise force, an edgewise force and a
torque. A small beam reads its sections through the section contract, as 1d-fem does; the
reference is shell-fem's curved 8-node shell on 24 x 36 elements. Theory: [R5](../../docs/r/R5_gbt.md) section 3.12.

```bash
python benchmarks/gbt_changing_tube/run.py            # the beams, against the stored shells (minutes)
python benchmarks/gbt_changing_tube/run.py --shell    # rerun the shells too (needs shell-fem)
```

Tip displacement, beam over shell, 48 elements and 32 walls (`results.json`). "Modes" are the six softest distortional modes.

| Tube | Sections | Flap | Edge | Twist |
|---|---|---:|---:|---:|
| linear: changes evenly over the span | rigid | 1.036 | 0.981 | 0.430 |
| | modes, each section prismatic | 1.036 | 0.981 | 0.434 |
| | modes, changing sections | 1.013 | 1.002 | 0.995 |
| transition: changes over the first 6 m | rigid | 0.896 | 0.880 | 0.364 |
| | modes, each section prismatic | 0.897 | 0.880 | 0.367 |
| | modes, changing sections | 1.005 | 0.976 | 0.980 |
| steep: changes over the first 4 m, then tapers to half its size | rigid | 0.709 | 0.840 | 0.695 |
| | modes, each section prismatic | 0.709 | 0.840 | 0.700 |
| | modes, changing sections | 0.986 | 0.935 | 0.971 |

The twist needs short elements. On the transition, with 20 walls and four modes, it is 0.953, 0.973 and 0.983 of the
shell's with 24, 48 and 96 elements.

The modes alone do nothing: on prismatic sections no load reaches them. Straight walls inscribed in the
curve leave the 32-wall section about 1 % soft.
