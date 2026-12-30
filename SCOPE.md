# Scope

**Type: tool** ([repository types](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/repo-types.md)),
layer 5 of the suite: it imports laminate-constitutive-model.

`anisotropic-section-model` (ASM) answers *what is this cross-section?*: the
stiffness, mass and stress recovery of one beam cross-section, isotropic or
anisotropic.

## In scope

- The 6 × 6 Timoshenko stiffness (and 4 × 4 classical), rigid-section mass,
  shear, tension and mass centres, and second-order terms.
- Thin-walled and solid (2D finite-element) section models, warping, GBT and
  station modifiers (pretwist, taper). The solid engine is the general one: asymptotic
  corrections for initial twist, curvature and taper, and thermal and hygral section
  loads, belong here ([0008](docs/decisions/0008-one-general-engine.md)).
- The section terms a beam code needs for geometric nonlinearity and stability:
  second-order (Wagner) terms, GBT geometric terms and Brazier terms.
- Local buckling of the walls of one section, with the buckle's half-wavelength scanned as
  a number: no elements along the span and no pass or fail limits
  ([0009](docs/decisions/0009-modelling-scope.md)).
- Stress recovery, ply stresses and failure exposures of a section, and layup
  derivatives.
- Section builders for a section that is given: walls and laminates, and 2D meshes of a
  geometry-kernel cut read by duck typing (never imported), with the laminates a layup
  tool binds to each wall. Twist, curvature and taper enter as local rates in B, never
  derived from two cuts. One exception (owner, 2026-12-26): the distortion of a GBT section
  that changes shape compares the section with the same section at the neighbouring stations
  1d-fem hands over (`gbt_neighbours`, `gbt_step`, contract 3.21). BeamDyn / windIO export of section tables.
- Checks of a section against published results in its own tests and examples, and the
  adapters its checks use for external section codes (`external`, G-0024).

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Ply and laminate constitutive behaviour | [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) |
| Shell and solid models of the whole blade, and buckling of panels and whole blades | [shell-fem](https://github.com/samhughes-fea/shell-fem) |
| Anything along the span: beam elements, beam solves and their load cases, buckling of the blade as a beam and the GBT signature curve | [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Layups: building, choosing or editing a laminate, drop and stagger rules, and binding a wall or layer to its laminate | [plybook](https://github.com/samhughes-fea/plybook) (handed over as a laminates map or callable; ASM does not import it) |
| Where a ply lies on the blade in metres, and exact rates along the span | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Studies of reference or private blades against other section codes (global V&V), orchestration | tidalshell |
| Nonlinear material, damage, fatigue and temperature-dependent stiffness | Not modelled ([0009](docs/decisions/0009-modelling-scope.md)) |
| Oblique sections | Not planned ([0009](docs/decisions/0009-modelling-scope.md)) |

The line with every neighbour is listed in tidalshell's `docs/boundaries.md` ("Section:
anisotropic-section-model"), which wins where the two disagree; the detailed contract with
1d-fem is in [D10 · Package boundary](docs/d/D10_package_boundary.md).
