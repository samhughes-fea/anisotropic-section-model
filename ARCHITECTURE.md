# Architecture

How the package is put together: the two section engines and the public layer over
them, the import layers, the frames and where to add things. The reasons behind the
big choices are in [docs/decisions/](docs/decisions/README.md); the line with 1d-fem
is in [D10](docs/d/D10_package_boundary.md).

## What the package is

`anisotropic_section_model` answers one question: what is this beam cross-section? It
gives the $6\times6$ Timoshenko stiffness, the mass matrix, the centres, the warping and
second-order terms, the ply stresses and failure exposures, and their layup derivatives,
for one section at a time. [SCOPE.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/SCOPE.md)
lists what belongs here, and [D10](docs/d/D10_package_boundary.md) draws the line with 1d-fem,
which solves along the span.

## Two engines, public wrappers

The package has two section engines and a layer of public classes over them.

- **Thin-walled engine** (`thin_walled`): walls as mid-lines with laminates
  ([R1](docs/r/R1_thin_wall.md), [R2](docs/r/R2_coupled_thin_walled.md)). Wall laws, the
  coupled Saint-Venant solution, GBT modes, stress recovery, layup derivatives, taper.
- **Solid engine** (`solid`): a 2D finite-element mesh of the section
  ([R3](docs/r/R3_solid_section.md)). The same quantities by the Giavotto/BECAS method,
  with its own layup derivatives and taper.
  Its solver and everything built on it (spectrum, mode bases, loads, dynamics, derivatives)
  know the section only through the quadrature points, the element stiffnesses and what the
  mesh says of its unknowns and size (`solid.node_map.NodeMap`, `SectionMesh.node_map`). A
  section discretised with other unknowns than three per node brings its own map:
  `solid.WallMesh` is a thin-walled section's walls as shear-deformable elements for the same
  solver ([R2](docs/r/R2_coupled_thin_walled.md) section 3.12), opt-in and on straight sections
  so far. Solid GBT and jumps between sections still read a 2D mesh.
- **Public layer**: `ThinWalledSection` and `SolidSection` build a section from walls,
  meshes or geometry cuts; `SectionAnalysis` is the station record 1d-fem reads (the
  section contract, [D10](docs/d/D10_package_boundary.md)); `SectionStrength` and `ply_failure`
  check it; `beamdyn` writes it out; `axes` converts frames.
- **Reference beams** (`beam`, `torsion`, `gbt`): exact prismatic beams used by the
  examples and tests to check a section. They are frozen ([0002](docs/decisions/0002-reference-beams-frozen.md)).

## Imports point down

Each layer imports only from the layers below it, and `src/` imports nothing of the suite
except laminate-constitutive-model. The geometry kernel is read by duck typing and
shell-fem appears only in tests and examples. `tests/test_import_boundary.py` and
`tests/test_package_boundary.py` enforce this.

```mermaid
graph TD
    LCM[laminate-constitutive-model<br/>ply laws, failure criteria]
    subgraph thin_walled
        TL[laminate, thin_walled_geometry]
        TWS[wall_stiffness]
        TSA[section_analysis]
        TX[stress_recovery, cross_section_modes,<br/>layup_sensitivity, stress_derivative, taper, gbt_taper, matched_walls, fields]
    end
    subgraph solid
        SM[material, elements, node_map, mesh]
        SSA[section_analysis]
        SX[layup_sensitivity, taper, cross_section_modes, compare]
    end
    PUB[thin_wall.ThinWalledSection, solid_section,<br/>section_analysis.SectionAnalysis]
    STR[section_strength, ply_failure]
    OUT[axes, beamdyn, gbt, closed_form]
    TWS --> TL
    TSA --> TWS
    TX --> TSA
    SSA --> SM
    SSA --> TSA
    SX --> SSA
    SX --> TX
    PUB --> TSA
    PUB --> SSA
    STR --> TX
    STR --> SX
    STR --> LCM
    OUT --> PUB
    PUB --> LCM
```

## Frames

The engines work in the engine frame E (beam axis $x$, section $(y, z)$) and the public
classes report in the blade frame B of the geometry kernel ([R0](docs/r/R0_notation.md),
[0003](docs/decisions/0003-public-frame-b.md)). `axes` holds every conversion; no other
module re-signs a vector (`section_analysis` maps the contract's fields with the same
signed permutations). The section contract 3.0 carries every matrix and point in B with a
frame tag ([0004](docs/decisions/0004-section-contract-versions.md)); the engine frame stays
inside the package.

## Where to add things

| Change | Where |
|---|---|
| A new wall or section quantity | the engine that computes it (`thin_walled`, `solid`), then the public wrapper, then the contract if 1d-fem needs it ([D10](docs/d/D10_package_boundary.md)) |
| A new failure criterion | laminate-constitutive-model first; `ply_failure` maps onto it |
| A new output format | beside `beamdyn`, reading the public classes |
| Anything along the span | 1d-fem, not here |
