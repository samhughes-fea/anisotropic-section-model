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
- Stress recovery, ply stresses and failure exposures of a section, and layup
  derivatives.
- Section builders (walls and laminates, 2D meshes, geometry-kernel cuts) and
  BeamDyn / windIO export of section tables.
- Section benchmarks against published and external results.

## Out of scope

| Topic | Where it belongs |
| --- | --- |
| Blade and section geometry | [implicit-geometry-kernel](https://github.com/samhughes-fea/implicit-geometry-kernel) |
| Ply and laminate constitutive behaviour | [laminate-constitutive-model](https://github.com/samhughes-fea/laminate-constitutive-model) |
| Shell and solid models of the whole blade | [shell-fem](https://github.com/samhughes-fea/shell-fem) |
| Anything along the span: beam elements, beam solves and their load cases, buckling and the GBT signature curve | [1d-fem](https://github.com/samhughes-fea/1d-fem) |
| Nonlinear material, damage and fatigue | Not modelled ([0009](docs/decisions/0009-modelling-scope.md)) |
| Oblique sections | Not planned ([0009](docs/decisions/0009-modelling-scope.md)) |

The detailed line with 1d-fem is in [D10 · Package boundary](docs/d/D10_package_boundary.md).
