# 58 · Ply ends and web ends

Example 57 solved the 3D field at a ply drop from the two sections' spectra. This example
takes three results from such a field (`solid.jump`,
[R18](../../docs/r/R18_corners_and_jumps.md) sections 3.5 to 3.7): the energy a dropped ply
releases if it delaminates, the intensity of the singular field at the ply end, and the
field where a web stops.

![Delamination energy against its length, the ply-end intensity against the mesh, and the stresses either side of a web end](figures/ply_ends_and_web_ends.png)

## What it checks

| Check | Result |
|---|---|
| Delamination front of both outer plies of an 8 mm strip (`interface_length`) | 16 mm, to round-off |
| Energy release rate `G(a)` of a delamination of length `a` in a 3D body of the strip (both outer 0 plies of `[0/45/−45/0]` drop and peel off, 1 kN tension), against the steady value from two flexibilities (R18.9) | 0.88 at 0.25 mm, 0.91 at 0.5 mm, 0.99 at 2 mm, within 2.5e-5 at 32 mm |
| Exponent of the ply-end corner (0 ply ending on a −45 ply, 270°) | 0.51761 on every mesh, close to a crack's 1/2 |
| Intensity `K_1` on meshes graded toward the ply end | the two finest within 0.9 %, while the peak stress 0.01 ply before the drop grows from 36 to 142 MPa |
| A 40 × 20 mm aluminium box whose web stops, 10 N m torsion: matching residual | 1e-10 |
| Largest stress next to the web end | 436 MPa, 100 times the closed box's Saint-Venant 4.4 MPa (5.6 times the open channel's) |
| Decay length (end effect below 1e-3 of its size at the jump) | 333 mm on the closed side, 999 mm on the open side |
| Saint-Venant state three decay lengths past the web end | to 2e-9 |

## How to read the results

- **A long delamination releases the steady rate.** Once it is longer than the end effects
  at its tip and at the drop, growing it turns intact section into detached section, so `G`
  is half the change of the section's complementary energy over the front's length. A short
  one releases less: the ply end's corner (exponent 0.518) is a little milder than a crack's
  square root. Mode partition and contact of the faces are not modelled.
- **The ply end is a singular point**, so its peak stress depends on the mesh and is not a
  strength value; the intensity and exponent are. The fit uses the jump's own field on the
  line through the ply end along the wall normal, and stations along the span at the same
  distances, so a mesh graded toward the ply end grades the fit in both directions.
- **A web end turns a closed section into an open one.** The box's torsion goes by shear
  flow round the cell; past the web end the channel carries it by warping, which builds up
  over a distance much longer than the box. Next to the web end the flanges carry that
  change, with stresses a hundred times the closed box's.
- **Size.** The jump uses every decaying mode of each side (dense), so its cost grows as the
  cube of the nodes. For a blade, mesh a strip of the wall around the drop.

Run: `python ply_ends_and_web_ends.py` (about 80 s, most of it the 3D bodies and the finest
graded mesh; `--reuse` reads `data/results.json`).
