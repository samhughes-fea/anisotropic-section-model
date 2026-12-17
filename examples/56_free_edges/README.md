# 56 · Free edges and corners

Where plies of different angles meet a free edge, the interlaminar stresses are singular,
`σ ~ K r^(λ−1)`, so the finite-element peak at the edge grows without bound as the mesh is
refined. `solid.corner` ([R18](../../docs/r/R18_corners_and_jumps.md)) solves a small
eigenproblem around the point for the exponents `λ` and the angular shapes, fits each
singular mode's intensity `K` to the section's displacements near it, and averages the
stress over a distance for a strength check (`CornerField.averaged_stress`, checked with the
ply criteria).

The example takes Pipes and Pagano's high-modulus graphite-epoxy: the exponents of the
`[θ/−θ]s` free edge at five angles, and a 16 × 4 mm `[45/−45]s` coupon under 1 kN of tension
and cooled by 100 K, on three meshes graded toward the edges and the ply interfaces
(`solid.structured.graded`).

![Interlaminar shear along the +45/−45 interface on three meshes, and the two-term asymptote](figures/free_edges.png)

## What it checks

| Check | Result |
|---|---|
| Exponent `δ = 1 − λ` of the `[θ/−θ]s` free edge at 15, 30, 45, 60 and 75° | within 3e-4 of Wang and Choi (1981), e.g. 0.025576 against 0.025575 at 45° |
| Isotropic 270° re-entrant corner | 0.5445, 0.6667 and 0.9085, Williams' roots to 1e-7 |
| `K` of the coupon in tension, two finest meshes | 0.2 % apart |
| Interlaminar shear averaged over 0.1 ply, two finest meshes | 0.3 % apart |
| Peak shear at the edge | 10.8, 15.1 and 19.8 MPa: it keeps growing |
| `K` of the coupon cooled by 100 K, two finest meshes | 0.2 % apart |

## How to read the results

- **Read strength from the averaged stress.** A free edge of an angle-ply laminate is a weak
  singularity (`λ = 0.974` at ±45°): `K r^(λ−1)` is nearly a constant, and a large regular
  part (−90 MPa here) offsets it. `K` converges, but only `K` with the regular part
  describes the stress (the dashed line). The average over a characteristic distance (a
  material property, measured, as in Whitney and Nuismer's average-stress criterion)
  converges and goes through the ply criteria.
- **Grade the mesh into the corner.** The fit uses the nodes within 0.3 of a ply thickness
  of the edge; the coarsest mesh has too few there, and its `K` is 5 % off.
- **Cure stresses are the larger part.** Cooling by 100 K gives an averaged edge shear six
  times that of 1 kN of tension.

Run: `python free_edges.py` (about 20 s; `--reuse` reads `data/results.json`).
