# ASM's section dynamics against CalculiX

Written by `run.py`. CalculiX 2.24, 2026-12-29.

| case | frequencies | range [rad/s] | largest difference | tolerance | difference without stress and spin |
|---|---|---|---|---|---|
| block, cut-ons | 6 | 53030 to 130741 | 3.7e-07 | 2e-06 | – |
| tube, cut-ons | 6 | 4326 to 23042 | 1.9e-07 | 2e-06 | – |
| block, waves | 6 | 8700 to 74616 | 2.3e-07 | 2e-06 | – |
| tube, waves | 6 | 12704 to 23419 | 8.9e-07 | 2e-06 | – |
| block, waves under axial force, bending and torque | 6 | 10182 to 74804 | 2.3e-07 | 2e-06 | 8.9e-02 |
| tube, waves under axial force, bending and torque | 6 | 13095 to 25001 | 9.6e-07 | 2e-06 | 2.1e-01 |
| cross-ply tube, cut-ons at 600 rad/s | 6 | 6593 to 34513 | 1.1e-06 | 1e-04 | 3.0e-02 |
| cross-ply tube, waves at 600 rad/s under axial force | 6 | 30871 to 46678 | 1.5e-05 | 1e-04 | 8.1e-02 |

CalculiX's Coriolis term: a slab turning at 600 rad/s and free to move in its plane whirls at exactly 600 rad/s. CalculiX gives 608 rad/s without ties (a double root, which round-off splits) and 2287 rad/s once its faces are tied by `*EQUATION`.
