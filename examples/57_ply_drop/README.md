# 57 · Ply drops

Where a ply stops, the section changes at one station. Away from the drop each side carries
its own Saint-Venant state; next to it the stresses differ from both, with interlaminar peel
and shear that load the plies under the drop. `solid.jump`
([R18](../../docs/r/R18_corners_and_jumps.md) section 3.5) builds the section after the drop
from the section before (`drop_mesh`: the dropped ply's elements removed, or turned into resin
for an internal drop) and matches every decaying mode of the two sides at the drop
(`SectionJump`), so the field is that of the 3D body made of the two prisms.

The example takes an 8 × 4 mm `[0/45/−45/0]` strip of Pipes and Pagano's graphite-epoxy whose
top 0 ply stops, under 1 kN of tension and 1 N m of bending (forces about the strip's tool
face, `z = 0`, which stays flat across the drop), and the same strip with its 45 ply stopping
inside the laminate and leaving a resin pocket.

![Stresses in the −45 ply under the drop at mid-width, either side of it](figures/ply_drop.png)

## What it checks

| Check | Result |
|---|---|
| Matching residual of the two sides' spectra | round-off (5e-14; 4e-13 for the resin pocket) |
| Stresses at 0.2, 1 and 5 mm either side of the drop, against a 3D body of the two prisms (linear elements along the span, graded toward the drop) | within 2e-4 to 2e-3 of the peak; the Saint-Venant state alone is off by up to 42 % (tension) and 82 % (bending) |
| Section forces carried 0.1 mm either side of the drop | to 1e-11 |
| Decay length (end effect below 1e-3 of its size at the drop) | 33 mm before, 22 mm after: a few strip widths |
| Largest ply exposure 0.1 ply before the drop, 5 kN of tension | 1.78, against 0.74 from the Saint-Venant state |

## How to read the results

- **The −45 ply under the drop takes over the dropped ply's load within about a ply
  thickness**, with interlaminar shear and peel on the interface the 0 ply leaves. These
  stresses grow toward the drop's corner, which is singular (R18 section 3.1): the values
  right at the drop depend on the mesh. Read strength a characteristic distance away, as for
  a free edge (example 56).
- **The end effect reaches several strip widths**, far beyond a ply thickness: a drop
  changes the whole section's warping, and its slowest modes are those of the section, not
  of the ply.
- **A drop is a step at one station here.** The cover plies' step down after an internal
  drop is a taper (layup changes, B2c); the kernel's layered 3D solid ramps a dropped ply
  over a shell bay instead.
- **Size.** Every decaying mode of each side comes from a dense eigensolution, so the cost
  grows as the cube of the nodes: seconds for coupons, about a minute at 600 nodes. For a
  blade, mesh a strip of the wall around the drop (R18 limit 6). Example 58 goes on to the
  ply end's intensity, the energy a delaminating dropped ply releases and a web end.

Run: `python ply_drop.py` (about 2 minutes, most of it the 3D reference; `--reuse` reads
`data/results.json`).
