# Results: ASM's solid section against VABS

Written by `run.py`.

## Published VABS 4.1 run: isotropic rectangle, two 9-node quads

ASM solves the same two cells as 8-node quads, so the shear terms differ by the element.

| term | difference |
| --- | --- |
| EA | +1.6e-15 |
| EI_y | +1.9e-11 |
| EI_z | +7.7e-12 |
| GA_y | -2.5e-11 |
| GA_z | -2.8e-05 |
| GJ | +6.9e-12 |
| stress N | +6.7e-16 |
| stress M_y | +2.3e-11 |
| stress M_z | +1.1e-11 |
| stress V_y | +6.2e-12 |
| stress V_z | +4.6e-03 |
| stress T | +2.6e-11 |

## Same meshes

Not run yet: waiting for a VABS licence (`run.py --vabs`).
