# V15 · Exit test of the shear-deformable walls

`solid.WallMesh` with corners that strain (`corners="straining"`,
[R2](../r/R2_coupled_thin_walled.md) sections 3.13 and 3.17) and walls that end at each other's faces
(`junctions="faces"`, R2 section 3.16) is meant to replace the Kirchhoff walls as the thin-walled default.
This page is the test it has to pass first. The limits were set before the runs.

**Result, 2026-12-29, on 0.25.0: not ready.** On solid laminates the walls agree with the 2D mesh as well as or
better than today's. What stands against the switch is listed under [What fails](#what-fails). No default has changed.
Since then #573 has mended the joints of sandwich walls ([D6](../d/D6_bug_log.md) SM-035) and of thin webs under thick caps, and the rows of
those two sections are its results; the others were not run again.

## Method

Made-up sections only: boxes, two-cell boxes, channels and tubes of 0.4 m by 0.2 m with walls of 3 to 20 mm. The
reference is the 2D mesh of the same section (`SectionMesh.from_thin_walled`) with short walls near
the corners and no tied nodes. Both use the same operators, so this is a numerical check. The closed forms check
the equations, and OpenSG's shell-wall sections ([V10](V10_opensg.md)) are a code-to-code check.

| Quantity | Limit | Why |
|---|---|---|
| Outputs of the coverage grid | none refused that the 2D mesh gives | a default must not lose an output |
| EA, EI | 1 % | the 2D mesh itself moves by about that with which wall owns a corner |
| GA, GJ | 3 % | corners and feet matter more here |
| Mass | 1 % | shows that the walls' ends were taken off |
| Six slowest decay rates | 3 % | the documented limit on solid laminates |
| The part of the stiffness that a taper adds | 5 % of its largest term | a first-order part of a small term |
| Layup derivatives | 3 % of the largest term | the documented agreement on one cell is 2 % |
| Twist and extension under pressure | 7 % | the documented limit |

## Results

Errors against the 2D mesh in percent. "Today" is `ThinWalledSectionAnalysis`.

| Section | Walls | EA | EI flap | EI edge | GA flap | GA edge | GJ |
|---|---|---|---|---|---|---|---|
| Box, quasi-isotropic | today | +0.10 | +0.10 | +0.16 | −0.11 | −0.04 | −0.10 |
| | shear-deformable | +0.10 | +0.10 | +0.16 | −0.11 | −0.04 | −0.10 |
| Two cells, [20/−20]s | today | +0.31 | +0.41 | +0.02 | −1.28 | −0.27 | −0.33 |
| | shear-deformable | +0.02 | +0.02 | −0.01 | +0.02 | −0.25 | −0.33 |
| Two cells, [45/−45]s | today | +0.29 | +0.38 | +0.01 | −14.73 | +0.14 | +0.40 |
| | shear-deformable | +0.01 | −0.01 | −0.01 | −0.05 | +0.16 | +0.39 |
| Two cells, [30/−10] | today | +0.56 | +0.77 | +0.51 | +0.13 | −0.20 | −0.19 |
| | shear-deformable | +0.13 | +0.17 | +0.23 | −0.32 | +0.17 | −0.38 |
| Channel, quasi-isotropic | today | +0.31 | +0.41 | +0.83 | −0.20 | +0.27 | +1.53 |
| | shear-deformable | +0.31 | +0.41 | +0.83 | −0.20 | +0.26 | −1.37 |
| Two cells, 6 mm caps, 3 mm webs | today | −0.14 | −0.15 | −0.62 | +5.33 | +0.92 | +3.19 |
| | shear-deformable | −0.22 | −0.24 | −0.64 | −0.33 | −0.17 | −0.07 |
| Box, sandwich | today | −0.01 | −0.70 | −0.85 | −0.64 | −0.30 | +1.52 |
| | shear-deformable | +0.00 | −0.90 | −0.87 | −1.66 | −1.08 | −0.70 |
| Two cells, sandwich | today | +0.91 | +0.40 | +0.14 | +6.53 | +116.98 | +1.67 |
| | shear-deformable | −0.05 | −0.46 | −0.34 | −0.72 | −1.24 | +0.04 |

- **Decay rates** are within 2.5 % on solid laminates of 4 mm and 5.9 % off where the wall is a tenth of the depth.
- **Closed forms.** A box and a tube's EA and EI, and Bredt's GJ of one and two cells, are within 0.25 %. The
  nine shell-wall sections of OpenSG are within 0.7 %.
- **Pressure.** Twist is within 4.7 % and extension within 4.4 % on solid laminates; one box with 0° caps and ±45° webs has 7.1 %.
- **Taper.** One-cell boxes are within 4.9 %, a two-cell box of [45/−45]s walls has 6.5 %.
- **Layup derivatives.** Two-cell boxes are within 2.7 %, but 9.6 % for a ply angle of [45/−45]s walls (today's walls: 38 %).

## What fails

| Finding | Size | Kept by |
|---|---|---|
| Walls that change along the beam (tapered, steered or graded) cannot end at faces | every output refused | strict expected failure |
| Mode bases with decaying modes on such walls, and damping where the loss stiffness changes along the beam | refused | strict expected failures |
| Decay rate of two cells of sandwich walls, one of the six slowest | 4.7 % | strict expected failure |
| EI edge of a [20/−20]s channel, and of two cells with 6 mm 0° caps on 4 mm webs | +1.3 % and −1.1 % (today the same) | – |
| Decay rate of a box whose walls are a tenth of its depth | 5.9 % | – |
| Loss stiffness of two cells with 6 mm caps on 3 mm webs, and of a quasi-isotropic channel (limit 3 % of the largest term) | 10.8 % and 3.2 % | – |
| EA and EI of a made-up blade section with sandwich webs (NACA 0024, 2 m chord) | +1.5 % (today +1.8 %) | – |
| Feet of finely drawn webs ([#526](https://github.com/samhughes-fea/anisotropic-section-model/issues/526)) | the ends are not taken off | – |
| Taper of a two-cell box of [45/−45]s walls | 6.5 % | strict expected failure |
| GBT and third-order terms, and the wall strains read by thin-walled users | not given | GBT: strict expected failures |
| Time on a section of 350 walls | about 40 s (today under 1 s) | – |

Neither engine's walls show the twist of an open section that cools (a [20/−20]s channel cooled by 100 K
twists by 1.0e-3 rad/m on the 2D mesh and by nothing on walls).

## Tests

`tests/test_wall_mesh_exit.py` runs every output of the coverage grid on a two-cell box of these walls on every
geometry, and seven sections against the 2D mesh. A check that fails is a strict expected failure with its
reason, so that it is reported as soon as it passes.
