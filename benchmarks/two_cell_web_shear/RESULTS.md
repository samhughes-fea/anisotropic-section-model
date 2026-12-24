# Results: the webs of a two-cell box under a shear force

Written by `run.py`. Mid-height shear stress of the left / inner / right web, relative differences in %.

| Poisson's ratio | wall [mm] | rigid thin-walled against textbook | rigid thin-walled against solid | deformable thin-walled against solid |
|---:|---:|---|---|---|
| 0 | 4 | -0.012 / -0.011 / -0.009 | -0.11 / +0.33 / -0.25 | -0.11 / +0.33 / -0.25 |
| 0 | 2 | -0.003 / -0.003 / -0.002 | -0.06 / +0.18 / -0.13 | -0.06 / +0.18 / -0.13 |
| 0.15 | 4 | -0.012 / -0.011 / -0.009 | -2.00 / +5.44 / -4.22 | +0.03 / +0.53 / -0.06 |
| 0.15 | 2 | -0.003 / -0.003 / -0.002 | -1.95 / +5.25 / -4.10 | +0.09 / +0.35 / +0.06 |
| 0.3 | 4 | -0.012 / -0.011 / -0.009 | -3.41 / +9.73 / -7.07 | +0.13 / +0.69 / +0.09 |
| 0.3 | 2 | -0.003 / -0.003 / -0.002 | -3.35 / +9.52 / -6.95 | +0.19 / +0.50 / +0.22 |

Stresses [MPa] at Poisson's ratio 0.3 and 4 mm walls:

| web | textbook | rigid | deformable | solid |
|---|---:|---:|---:|---:|
| left | 4.833 | 4.832 | 5.009 | 5.003 |
| inner | 5.169 | 5.168 | 4.743 | 4.710 |
| right | 3.749 | 3.748 | 4.037 | 4.033 |
