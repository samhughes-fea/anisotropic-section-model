# 59 · Layup derivatives of a blade cut

A beam code reads a station's section through the contract (`SectionAnalysis`, frame B)
and its layup derivatives through `section_analysis_derivative`. Since contract 3.17
([R8](../../docs/r/R8_layup_derivatives.md) section 3.16) that derivative carries every
field of a 2D section solved on its own beam, curved, twisted or tapered, including the
beam mode basis and each named thermal load's free beam. This example checks them on a
real blade cut, against the same stations rebuilt.

The blade is a 2 m segment from the geometry kernel: a NACA 0024 whose chord falls from
1.2 m to 0.8 m while it twists from 8° to 2°, with two webs and carbon spar caps. It is cut
at mid-span and the kernel meshes the cut's material (`section_solid_mesh`, 656 nodes),
with the plies bound by `SectionMesh.from_kernel`; the nodes' taper rates are the central
difference of the cuts 1 mm either side (up to 0.14 m per m). The cut is solved twice on
its tapered beam: pretwisted (3° per metre), and pretwisted and prebent (curvature 0.05 1/m,
a 20 m bend radius). Every ply expands with temperature, and the station carries a temperature
change that varies across the section.

![The cut's nodes, and each field's error against rebuilt stations](figures/blade_cut_derivatives.png)

## What it checks

`SectionAnalysis.from_solid(an, mode_basis="beam", hygrothermal={"hot": field})` builds the
station. `solid_section_derivative(an, param, mode_basis="beam", hygrothermal=...)` with the
same arguments, passed through `section_analysis_derivative`, gives its derivative. Ten
fields are compared, in frame B: the 6 × 6, the classical stiffness, the mass matrix, the
thermal load's free strains and forces, and the mode basis' stiffness, mass, stiffness
rate along the beam, load vector and load-vector rate.

| Parameter | How the stations are rebuilt | Step |
|---|---|---|
| Angle of the cap's 30° ply | new laminates bound to the cut's mesh, solved | 0.5° |
| Thickness of that ply | the nodes moved by the mesh's ply velocities, the taper rates held | 20 µm (1 % of the ply) |

Each check passes when the derivative is within 1e-4 of five-point differences, plus three
times what the stations' own round-off puts into those differences. The example measures
that round-off as the largest change of each field when every node moves by 1e-13 m, in
three directions (one sample can fall several times low), and takes at least 5e-6 for the
thermal free beam, which CI's BLAS once reached where this machine measured 5e-7.

| Fields | Error | Round-off of the station |
|---|---|---|
| Mode basis (stiffness, rate, load vector and its rate) | 3e-7 to 1e-5 | 2e-8 to 2e-7 |
| Mass matrix, basis mass | up to 1e-10 | 1e-12 |
| 6 × 6 and classical stiffness | 4e-8 to 1.4e-5 | 3e-10 to 2e-7 |
| Thermal free strains and forces | 1e-6 to 2e-4 | 5e-6 to 7e-6 |

## How to read the results

- **The mode basis and the 6 × 6 are both safe to use.** Their derivatives agree with the
  rebuilt stations to 1.4e-5 or better at both steps, also on the cut that is prebent,
  pretwisted and tapered at once.
- **The thermal free strains are the noisiest check.** They change by only 2e-4 of themselves
  per degree of ply angle, so a difference over a small step sees the stations' round-off. The
  derivatives are exact. The rebuilt stations are what is noisy.
- **A sliver of an element spoils a tapered 6 × 6.** An earlier mesh of this cut had a column of
  elements 3 µm wide beside a web, and the prebent, pretwisted and tapered 6 × 6
  moved by 3e-5 when the nodes moved by 1e-13 m (SM-020,
  [D6](../../docs/d/D6_bug_log.md#sm-020)). A mesh from elsewhere with elements that thin would
  do the same.
- **A thickness derivative holds the taper rates.** It assumes the ply changes by the same
  amount along the beam. A blade built with the thicker cap and meshed again also has other
  taper rates. The example reports that gap
  (4 % on the prebent and pretwisted cut's 6 × 6 diagonal, 0.2 % on the pretwisted one) without checking it. The derivative
  follows the mesh's velocities, which is what an optimiser that moves the nodes sees.

Run: `python blade_cut_derivatives.py` (about 5 min; `--reuse` reads `data/results.json`).
