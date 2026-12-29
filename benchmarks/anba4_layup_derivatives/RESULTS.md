# ASM's layup derivatives against ANBA4's finite differences

Written by `run.py`. ANBA4 commit 9204862, Python 3.9.23, DOLFIN 2019.1.0, Linux x86_64, 2026-12-29.

Largest difference over the largest entry of each derivative (6 × 6 and mass matrix entries
scaled by the section's own diagonal). "5 to 7" is how far ANBA4's difference moves when
two more runs are used: what is left of its own error is smaller still.

| section | parameter | 6 × 6 | (5 to 7) | mass matrix | cell-mean stresses | (5 to 7) |
|---|---|---|---|---|---|---|
| box | L1.p2.angle | 2.4e-09 | 5.5e-07 | 0.0e+00 | 1.4e-09 | 1.9e-07 |
| box | L1.p3.thickness | 2.0e-10 | 9.5e-08 | 2.3e-12 | 6.6e-10 | 1.7e-07 |
| box | L2.p1.angle | 1.1e-10 | 1.8e-07 | 0.0e+00 | 8.0e-11 | 2.7e-08 |
| box | L2.p3.thickness | 3.0e-10 | 1.0e-07 | 8.5e-13 | 1.4e-09 | 4.2e-07 |
| shell | L1.p1.angle | 6.5e-11 | 9.2e-08 | 0.0e+00 | 9.3e-11 | 2.3e-08 |
| shell | L1.p2.angle | 5.9e-10 | 3.2e-07 | 0.0e+00 | 5.7e-11 | 1.2e-08 |
| shell | L1.p2.thickness | 3.0e-12 | 2.0e-09 | 5.8e-14 | 4.5e-09 | 1.0e-06 |
| strip | L1.p2.angle | 2.9e-10 | 2.0e-07 | 0.0e+00 | 3.0e-11 | 1.8e-08 |
| strip | L1.p2.tilt | 2.1e-09 | 6.3e-07 | 0.0e+00 | 9.3e-09 | 4.7e-07 |
| strip | L1.p1.tilt | 1.5e-08 | 3.9e-06 | 0.0e+00 | 2.0e-08 | 2.5e-06 |
| strip | L1.p4.thickness | 1.8e-10 | 4.4e-08 | 7.1e-14 | 1.7e-09 | 3.2e-07 |
