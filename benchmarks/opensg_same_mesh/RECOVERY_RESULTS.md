# Results: stresses, thermal loads and failure against OpenSG

OpenSG 2.4.0, recorded 2026-12-24 (`python benchmarks/opensg_same_mesh/recovery.py --opensg`). Written by `recovery.py`.

All on the straight `T6` meshes of `benchmarks/anba4_same_mesh`. Stresses are cell means, the largest difference over the stored cells relative to the largest stress there; thermal stresses relative to the largest eigenstress; exposures relative to the largest exposure.

## Stresses under each section force

| section | 6 x 6 | `N` | `M_y` | `M_z` | `V_y` | `V_z` | `T` | OpenSG against ANBA4 | excess taken off |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `S1` | 1.5e-12 | 3.2e-14 | 2.9e-12 | 1.8e-12 | 2.8e-12 | 3.8e-12 | 1.4e-12 | 3.8e-13 | 1.4e-12 |
| `S2` | 1.3e-12 | 1.4e-12 | 2.9e-12 | 2.2e-12 | 5.8e-13 | 2.8e-12 | 1.3e-12 | 8.2e-13 | 1.1e+00 |
| `S3_22.5` | 1.4e-12 | 1.3e-12 | 1.3e-12 | 3.0e-13 | 1.4e-12 | 3.9e-12 | 8.8e-13 | 1.4e-12 | 1.9e-12 |
| `C2` | 2.0e-12 | 9.2e-13 | 1.9e-12 | 3.2e-12 | 1.8e-12 | 2.0e-11 | 1.9e-11 | 3.1e-12 | 6.5e-05 |
| `tube` | 2.1e-12 | 2.9e-14 | 8.7e-13 | 5.4e-13 | 2.2e-12 | 5.4e-13 | 4.0e-12 | 9.9e-14 | 2.7e-12 |
| `pipe` | 2.5e-12 | 2.1e-12 | 1.7e-12 | 5.9e-13 | 1.4e-12 | 2.3e-12 | 6.6e-12 | 1.7e-12 | 1.1e-12 |
| `layered_cylinder` | 5.7e-13 | 1.1e-12 | 3.4e-12 | 2.3e-12 | 1.5e-12 | 1.9e-12 | 2.4e-12 | 5.2e-12 | 4.1e-13 |
| `box_cus` | 2.4e-12 | 3.2e-12 | 4.1e-12 | 1.6e-12 | 3.8e-12 | 5.6e-12 | 1.7e-11 | 8.1e-12 | 4.9e-12 |
| `box_cas` | 3.2e-12 | 1.1e-11 | 3.7e-12 | 3.0e-12 | 1.5e-11 | 7.2e-12 | 3.0e-11 | 1.5e-11 | 4.1e-03 |
| `mh104` | 4.5e-11 | 6.9e-11 | 3.8e-10 | 8.3e-11 | 2.9e-09 | 5.7e-10 | 1.4e-09 | 9.8e-11 | 2.4e-01 |

`excess taken off`: the largest force that OpenSG's shear-force stresses carry beyond the applied one, relative to that force in the general load. `OpenSG against ANBA4`: the general load, neither code being ASM.

## Thermal loads and failure exposures

| section | free strains | residual stress | largest residual / eigenstress | Tsai-Wu (Hoffman) | Hashin | maximum stress |
| --- | --- | --- | --- | --- | --- | --- |
| `S1` | 2.1e-15 | 1.6e-14 | 7.2e-15 | 9.7e-13 | 9.8e-13 | 9.2e-13 |
| `S2` | 6.3e-14 | 1.7e-13 | 0.091 | 2.9e-12 | 2.5e-12 | 2.2e-12 |
| `S3_22.5` | 1.7e-14 | 1.8e-14 | 1.1e-14 | 2.7e-12 | 3.0e-12 | 3.6e-12 |
| `C2` | 7.7e-14 | 1.5e-12 | 9.7e-13 | 3.0e-12 | 2.9e-12 | 2.9e-12 |
| `tube` | 1.4e-14 | 2.6e-14 | 1.1e-14 | 1.0e-12 | 9.3e-13 | 1.0e-12 |
| `pipe` | 1.1e-12 | 7.1e-12 | 0.99 | 2.7e-12 | 2.1e-12 | 4.7e-12 |
| `layered_cylinder` | 8.5e-14 | 4.7e-12 | 0.73 | 2.7e-12 | 2.5e-12 | 1.6e-12 |
| `box_cus` | 1.9e-12 | 6.9e-11 | 0.21 | 1.5e-11 | 1.4e-11 | 8.0e-12 |
| `box_cas` | 6.7e-12 | 4.6e-11 | 0.36 | 3.6e-11 | 4.1e-11 | 3.9e-11 |
| `mh104` | 5.2e-11 | 1.2e-09 | 0.7 | 8.3e-11 | 1.5e-10 | 1.1e-10 |
