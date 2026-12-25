# Results: the webs of a two-cell box under a shear force

Written by `run.py`. Mid-height shear stress of the left / inner / right web, relative differences in %.

| Poisson's ratio | wall [mm] | rigid thin-walled against textbook | rigid thin-walled against solid | deformable thin-walled against solid |
|---:|---:|---|---|---|
| 0 | 4 | -0.012 / -0.011 / -0.009 | -0.12 / +0.10 / -0.04 | -0.12 / +0.10 / -0.04 |
| 0 | 2 | -0.003 / -0.003 / -0.002 | -0.07 / +0.07 / -0.03 | -0.07 / +0.07 / -0.03 |
| 0.15 | 4 | -0.012 / -0.011 / -0.009 | -2.03 / +5.23 / -4.06 | -0.15 / +0.19 / -0.10 |
| 0.15 | 2 | -0.003 / -0.003 / -0.002 | -1.97 / +5.16 / -4.03 | -0.08 / +0.12 / -0.07 |
| 0.3 | 4 | -0.012 / -0.011 / -0.009 | -3.45 / +9.54 / -6.94 | -0.17 / +0.26 / -0.14 |
| 0.3 | 2 | -0.003 / -0.003 / -0.002 | -3.38 / +9.44 / -6.89 | -0.09 / +0.16 / -0.09 |

Stresses [MPa] at Poisson's ratio 0.3 and 4 mm walls:

| web | textbook | rigid | deformable | solid |
|---|---:|---:|---:|---:|
| left | 4.833 | 4.832 | 4.996 | 5.005 |
| inner | 5.169 | 5.168 | 4.730 | 4.718 |
| right | 3.749 | 3.748 | 4.022 | 4.028 |

## Composite walls

Errors in % against a solid mesh whose elements meet at the joints: the shear stiffnesses `1 / F[V, V]` and, under a vertical force, the worst web's shear flow as a share of the largest.

| walls | wall [mm] | GA_y rigid | GA_y deformable | GA_z rigid | GA_z deformable | web shear rigid | web shear deformable |
|---|---:|---:|---:|---:|---:|---:|---:|
| aluminium | 4 | -0.5 | -0.5 | -0.2 | -0.9 | 9.0 | 0.3 |
| aluminium | 2 | -0.3 | -0.3 | +0.3 | -0.4 | 9.0 | 0.2 |
| carbon 0 | 4 | -0.5 | -0.5 | -0.9 | -0.9 | 1.0 | 0.2 |
| carbon 0 | 2 | -0.3 | -0.3 | -0.5 | -0.5 | 0.9 | 0.1 |
| carbon 0/90 | 4 | -0.5 | -0.5 | -0.8 | -0.8 | 0.3 | 0.2 |
| carbon 0/90 | 2 | -0.2 | -0.2 | -0.4 | -0.4 | 0.3 | 0.1 |
| carbon quasi-isotropic | 4 | +0.1 | +0.1 | +1.5 | +0.8 | 9.1 | 0.1 |
| carbon quasi-isotropic | 2 | +0.1 | +0.1 | +1.1 | +0.4 | 9.1 | 0.1 |
| glass triax 0/+-45 | 4 | -0.3 | -0.3 | +1.9 | -0.4 | 15.3 | 0.3 |
| glass triax 0/+-45 | 2 | -0.1 | -0.1 | +2.1 | -0.2 | 15.2 | 0.2 |
| carbon +-30 | 4 | +0.4 | +0.4 | +36.4 | +0.9 | 50.5 | 0.4 |
| carbon +-30 | 2 | +0.2 | +0.2 | +35.8 | +0.4 | 50.7 | 0.2 |
| carbon +-45 | 4 | +0.6 | +0.6 | +136.2 | -0.7 | 79.2 | 1.8 |
| carbon +-45 | 2 | +0.3 | +0.3 | +136.0 | -0.7 | 79.5 | 1.2 |
| carbon 0 flanges, +-45 webs | 4 | -1.0 | -1.0 | -1.4 | -1.5 | 2.7 | 0.9 |
| carbon 0 flanges, +-45 webs | 2 | -0.5 | -0.5 | -0.7 | -0.8 | 2.3 | 0.4 |
| quasi-isotropic flanges, +-45 webs | 4 | -0.3 | -0.3 | +3.7 | +1.6 | 15.3 | 0.3 |
| quasi-isotropic flanges, +-45 webs | 2 | -0.1 | -0.1 | +2.8 | +0.8 | 15.2 | 0.2 |
| carbon 20 all round, +-45 inner web | 4 | +2345.2 | -2.2 | +0.9 | -0.1 | 6.5 | 0.1 |
| carbon 20 all round, +-45 inner web | 2 | +9483.1 | -1.2 | +0.8 | -0.2 | 6.0 | 0.5 |
