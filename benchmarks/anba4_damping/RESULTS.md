# ASM's damping matrix against ANBA4's solution

Written by `run.py`. ANBA4 commit 9204862, Python 3.9.23, DOLFIN 2019.1.0, Linux x86_64, 2026-12-29.

Largest difference over the largest entry, each entry scaled by the section's own diagonal.

| section | ANBA4's strain energy against its own flexibility | loss of each ply by its energy (axial force, bending, torque), worst ply | whole 6 × 6 |
|---|---|---|---|
| box | 1.9e-12 | 2.2e-12 (7 plies) | 2.6e-09 |
| shell | 4.3e-13 | 4.6e-13 (3 plies) | 1.4e-11 |
| strip | 1.2e-13 | 2.4e-12 (4 plies) | 6.9e-11 |

What the energies miss once shear forces are included, because their warping does not minimise the energy (R16 section 3.3):

| section | difference |
|---|---|
| box | 7.7e-02 |
| shell | 7.2e-03 |
| strip | 1.3e-01 |
