# Results: ASM's thin-walled section against OpenSG's shell walls

OpenSG 2.4.0, recorded 2026-12-24 (`python benchmarks/opensg_same_walls/run.py --opensg`). Written by `run.py`.

Relative differences of the diagonal terms; `couplings` is the largest off-diagonal difference over the square root of the diagonal terms it couples. The solid section has its walls meshed through their plies.

## ASM thin-walled against OpenSG shell walls

| section | EA | EI_y | EI_z | GA_y | GA_z | GJ | couplings |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `tube` (aluminium tube, 64 walls) | -0.000 % | -0.000 % | -0.000 % | -0.006 % | -0.006 % | +0.001 % | 0.000 % |
| `box` (aluminium box) | +0.000 % | +0.000 % | -0.000 % | -0.009 % | -0.042 % | +0.000 % | 0.000 % |
| `two_cell` (aluminium two-cell box) | -0.000 % | -0.000 % | -0.000 % | -0.011 % | -0.023 % | +0.000 % | 0.002 % |
| `channel` (aluminium channel, open) | +0.000 % | +0.000 % | +0.000 % | -0.043 % | -0.000 % | +0.015 % | 0.000 % |
| `box_cus` (carbon box, 20 deg all round) | -0.000 % | -0.009 % | -0.001 % | -0.030 % | -0.056 % | +0.001 % | 0.008 % |
| `box_cas` (carbon box, top 20 and bottom -20 deg) | -0.009 % | +0.000 % | -0.032 % | -0.024 % | -0.009 % | +0.000 % | 0.015 % |
| `box_unsymmetric` (carbon box, unsymmetric 0/90 walls) | +0.000 % | +0.000 % | +0.000 % | -0.006 % | -0.039 % | +0.000 % | 0.000 % |
| `channel_angle_ply` (carbon channel, 30/-30/-30/30) | +0.000 % | +0.000 % | +0.000 % | +0.073 % | -0.000 % | +0.034 % | 0.002 % |
| `box_sandwich` (carbon faces on 20 mm foam) | +0.000 % | +0.394 % | +0.336 % | +1.842 % | +2.126 % | +4.578 % | 0.840 % |

## ASM thin-walled against ASM solid

| section | EA | EI_y | EI_z | GA_y | GA_z | GJ | couplings |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `tube` (aluminium tube, 64 walls) | +0.000 % | -0.007 % | -0.007 % | -0.037 % | -0.037 % | -0.024 % | 0.000 % |
| `box` (aluminium box) | +0.000 % | -0.017 % | -0.012 % | -0.385 % | -1.134 % | -0.730 % | 0.000 % |
| `two_cell` (aluminium two-cell box) | +0.000 % | -0.016 % | -0.012 % | -0.637 % | -0.767 % | -0.809 % | 0.001 % |
| `channel` (aluminium channel, open) | -0.000 % | -0.030 % | -0.000 % | -1.861 % | -0.980 % | -0.670 % | 0.824 % |
| `box_cus` (carbon box, 20 deg all round) | -0.000 % | -0.148 % | -0.018 % | -0.531 % | -1.264 % | -0.412 % | 0.189 % |
| `box_cas` (carbon box, top 20 and bottom -20 deg) | -0.470 % | -0.533 % | -0.993 % | -0.347 % | -0.631 % | -0.088 % | 0.127 % |
| `box_unsymmetric` (carbon box, unsymmetric 0/90 walls) | -0.563 % | -0.729 % | -1.016 % | -0.499 % | -1.452 % | -0.638 % | 0.000 % |
| `channel_angle_ply` (carbon channel, 30/-30/-30/30) | +0.280 % | +0.395 % | +1.681 % | +3.026 % | -0.310 % | +1.245 % | 0.707 % |
| `box_sandwich` (carbon faces on 20 mm foam) | -0.016 % | -1.879 % | -0.758 % | -0.196 % | -1.105 % | +3.183 % | 0.534 % |

## OpenSG shell walls against ASM solid

| section | EA | EI_y | EI_z | GA_y | GA_z | GJ | couplings |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `tube` (aluminium tube, 64 walls) | +0.000 % | -0.007 % | -0.007 % | -0.031 % | -0.031 % | -0.025 % | 0.000 % |
| `box` (aluminium box) | +0.000 % | -0.017 % | -0.012 % | -0.376 % | -1.092 % | -0.730 % | 0.000 % |
| `two_cell` (aluminium two-cell box) | +0.000 % | -0.016 % | -0.012 % | -0.625 % | -0.744 % | -0.809 % | 0.003 % |
| `channel` (aluminium channel, open) | -0.000 % | -0.030 % | -0.000 % | -1.819 % | -0.980 % | -0.685 % | 0.824 % |
| `box_cus` (carbon box, 20 deg all round) | -0.000 % | -0.139 % | -0.017 % | -0.501 % | -1.209 % | -0.413 % | 0.184 % |
| `box_cas` (carbon box, top 20 and bottom -20 deg) | -0.461 % | -0.533 % | -0.962 % | -0.323 % | -0.622 % | -0.088 % | 0.113 % |
| `box_unsymmetric` (carbon box, unsymmetric 0/90 walls) | -0.563 % | -0.729 % | -1.016 % | -0.493 % | -1.414 % | -0.639 % | 0.000 % |
| `channel_angle_ply` (carbon channel, 30/-30/-30/30) | +0.280 % | +0.395 % | +1.681 % | +2.951 % | -0.309 % | +1.211 % | 0.707 % |
| `box_sandwich` (carbon faces on 20 mm foam) | -0.016 % | -2.263 % | -1.090 % | -2.001 % | -3.164 % | -1.333 % | 1.039 % |

## Wall strains, ASM thin-walled against OpenSG

Axial strain, shear strain and surface shear strain of the wall's twist under each section force: root mean square difference over the contour more than 2 thicknesses from the wall ends, relative to that of the strains.

| section | `N` | `M_y` | `M_z` | `V_y` | `V_z` | `T` |
| --- | --- | --- | --- | --- | --- | --- |
| `tube` | 0.00 % | 0.00 % | 0.00 % | 0.72 % | 0.71 % | 0.30 % |
| `box` | 0.00 % | 0.00 % | 0.00 % | 0.71 % | 1.48 % | 0.03 % |
| `two_cell` | 0.00 % | 0.00 % | 0.00 % | 0.95 % | 1.44 % | 0.01 % |
| `channel` | 0.00 % | 0.00 % | 0.00 % | 1.86 % | 1.67 % | 1.68 % |
| `box_cus` | 0.06 % | 0.94 % | 1.16 % | 1.09 % | 1.27 % | 0.07 % |
| `box_cas` | 0.00 % | 0.01 % | 1.52 % | 0.46 % | 0.30 % | 0.04 % |
| `box_unsymmetric` | 0.00 % | 0.00 % | 0.00 % | 0.72 % | 1.46 % | 0.03 % |
| `channel_angle_ply` | 0.02 % | 0.06 % | 0.04 % | 0.91 % | 4.07 % | 4.07 % |
| `box_sandwich` | 4.88 % | 2.42 % | 2.15 % | 3.77 % | 2.05 % | 8.91 % |
