# ASM against shell-fem's reference cases

Written by `run.py` from `results.json`; the shell's numbers are shell-fem's at `ab29d63` (2026-12-26).
Percentages are ASM over the shell, less one. `6x6` and `modes` are the two beams of [README.md](README.md).

## R1 · Boxes and a pressurised tube

| Quantity (m) | shell | modes | 6x6 |
| --- | --- | --- | --- |
| gravity | 1.5496e-05 | -0.2 % | +1.8 % |
| centrifugal | 8.6845e-06 | +0.0 % | +2.3 % |
| pressure | 4.0255e-04 | -0.1 % | – |
| tube pressure | 3.5714e-05 | -0.3 % | – |

## R2 · Straight, pretwisted and curved tubes

`couplings` is the largest error of the other motions over the geometric mean of the two direct ones.

| Tube | model | u under fx | v under fy | w under fz | twist under mz | couplings |
| --- | --- | --- | --- | --- | --- | --- |
| aluminium/straight | 6x6 | +0.5 % | +0.4 % | +0.4 % | -1.2 % | +0.0 % |
| aluminium/straight | modes | -0.2 % | +0.0 % | -0.0 % | -0.0 % | +0.0 % |
| aluminium/pretwisted | 6x6 | +0.5 % | +0.5 % | +0.3 % | +9.5 % | +2.6 % |
| aluminium/pretwisted | modes | -0.2 % | +0.0 % | +0.1 % | -0.5 % | +0.6 % |
| aluminium/curved | 6x6 | +5.4 % | +5.9 % | +3.0 % | -1.5 % | +5.0 % |
| aluminium/curved | modes | -0.1 % | +0.7 % | +0.3 % | -0.6 % | +0.9 % |
| aluminium/curved pretwisted | 6x6 | +5.8 % | +6.1 % | +3.4 % | +9.7 % | +11.1 % |
| aluminium/curved pretwisted | modes | +0.0 % | +0.7 % | +0.1 % | -0.2 % | +1.0 % |
| cross ply/straight | 6x6 | +0.4 % | +0.5 % | +0.1 % | -2.0 % | +0.0 % |
| cross ply/straight | modes | +0.1 % | -0.1 % | +0.1 % | -0.1 % | +0.0 % |
| cross ply/pretwisted | 6x6 | +1.3 % | +1.1 % | +0.4 % | +9.9 % | +3.9 % |
| cross ply/pretwisted | modes | +0.8 % | +0.4 % | +1.0 % | +0.0 % | +0.7 % |
| cross ply/curved | 6x6 | +12.9 % | +14.5 % | +9.6 % | -2.5 % | +13.7 % |
| cross ply/curved | modes | +0.1 % | +0.2 % | +0.6 % | -0.5 % | +1.2 % |
| cross ply/curved pretwisted | 6x6 | +14.2 % | +16.4 % | +10.0 % | +9.1 % | +17.3 % |
| cross ply/curved pretwisted | modes | +0.7 % | +0.7 % | +0.7 % | -0.0 % | +1.2 % |
| angle ply/straight | 6x6 | +2.7 % | +3.8 % | +2.2 % | -0.4 % | +0.1 % |
| angle ply/straight | modes | -0.1 % | -0.6 % | -0.8 % | +0.4 % | +0.2 % |
| angle ply/pretwisted | 6x6 | +2.7 % | +4.0 % | +2.5 % | +8.2 % | +2.9 % |
| angle ply/pretwisted | modes | -0.1 % | +0.0 % | -0.6 % | -1.2 % | +1.5 % |
| angle ply/curved | 6x6 | +5.3 % | +6.8 % | +3.6 % | -0.2 % | +5.3 % |
| angle ply/curved | modes | -0.0 % | +0.1 % | -0.1 % | -1.0 % | +1.0 % |
| angle ply/curved pretwisted | 6x6 | +5.7 % | +7.3 % | +4.2 % | +10.7 % | +11.4 % |
| angle ply/curved pretwisted | modes | -0.3 % | +0.4 % | +0.2 % | +0.1 % | +0.8 % |
| off axis/straight | 6x6 | +1.6 % | +0.6 % | +0.6 % | -2.6 % | +2.5 % |
| off axis/straight | modes | -0.1 % | -0.0 % | +0.1 % | -0.4 % | +0.3 % |
| off axis/pretwisted | 6x6 | +1.9 % | +0.7 % | +0.3 % | +28.6 % | +6.4 % |
| off axis/pretwisted | modes | +0.0 % | +0.1 % | +0.2 % | -0.6 % | +1.1 % |
| off axis/curved | 6x6 | +23.5 % | +25.3 % | +15.7 % | -2.8 % | +22.7 % |
| off axis/curved | modes | -0.0 % | +0.6 % | +0.7 % | -0.8 % | +1.2 % |
| off axis/curved pretwisted | 6x6 | +22.1 % | +28.0 % | +15.7 % | +26.2 % | +38.0 % |
| off axis/curved pretwisted | modes | +0.3 % | +0.7 % | +0.2 % | -0.4 % | +1.4 % |

## R3 · Tapered and sandwich tubes

`couplings` is the largest error of the other motions over the geometric mean of the two direct ones.

| Tube | model | u under fx | v under fy | w under fz | twist under mz | couplings |
| --- | --- | --- | --- | --- | --- | --- |
| sandwich/straight | 6x6 | +0.3 % | +0.5 % | +0.1 % | +0.2 % | +0.0 % |
| sandwich/straight | modes | +0.1 % | +0.2 % | +0.1 % | +0.8 % | +0.0 % |
| aluminium/tapered | 6x6 | +0.3 % | +0.0 % | +0.4 % | +0.1 % | +0.0 % |
| aluminium/tapered | 6x6, prismatic stations | +1.9 % | +2.9 % | +0.2 % | -0.2 % | +0.0 % |
| aluminium/tapered | modes | +0.3 % | -0.0 % | +0.1 % | +0.1 % | +0.0 % |
| sandwich/tapered | 6x6 | +0.2 % | +0.1 % | +0.2 % | +1.1 % | +0.0 % |
| sandwich/tapered | 6x6, prismatic stations | +10.6 % | +10.6 % | -0.1 % | +0.6 % | +0.0 % |
| sandwich/tapered | 6x6, 0 degrees along the generators | -2.4 % | +2.4 % | -0.1 % | +1.4 % | +0.0 % |
| sandwich/tapered | modes | +0.2 % | +0.1 % | +0.1 % | +0.4 % | +0.0 % |

## R4 · Heated and moist tubes

Extension and twist at the tip (µm, µrad); growth and distortion of the section at mid-span (1e-6).

| Tube / state | model | extension | twist | growth | distortion |
| --- | --- | --- | --- | --- | --- |
| aluminium/heated | shell | 2371.4 | 0.0 | 1181.1 | -22.8 |
| aluminium/heated | modes | 2371.1 | 0.0 | 1178.8 | -17.5 |
| aluminium/heated | 6x6 | 2360.0 | -0.0 | – | – |
| aluminium/heated | modes, 2D mesh | 2375.2 | -0.0 | 1182.4 | 27.9 |
| aluminium/gradient | shell | -3.6 | -0.0 | -5.4 | 152.4 |
| aluminium/gradient | modes | 15.0 | 0.0 | 5.7 | 123.2 |
| aluminium/gradient | 6x6 | 15.0 | 0.0 | – | – |
| aluminium/gradient | modes, 2D mesh | 10.2 | 0.0 | -5.3 | 143.9 |
| cross ply/heated | shell | 152.4 | 0.0 | 75.9 | 9.2 |
| cross ply/heated | modes | 152.5 | 0.0 | 119.2 | 633.5 |
| cross ply/heated | 6x6 | 152.4 | 0.0 | – | – |
| cross ply/heated | modes, 2D mesh | 153.0 | -0.0 | 176.9 | 955.3 |
| cross ply/moist | shell | 401.5 | 0.0 | 199.9 | 24.2 |
| cross ply/moist | modes | 401.6 | 0.0 | 315.5 | 1690.5 |
| cross ply/moist | 6x6 | 401.4 | 0.0 | – | – |
| cross ply/moist | modes, 2D mesh | 402.9 | -0.0 | 471.7 | 2554.0 |
| cross ply/gradient | shell | -0.1 | -0.0 | -0.4 | 10.5 |
| cross ply/gradient | modes | 0.3 | -0.0 | -0.9 | 1.0 |
| cross ply/gradient | 6x6 | 0.3 | -0.0 | – | – |
| cross ply/gradient | modes, 2D mesh | -0.1 | -0.0 | 1.8 | 46.5 |
| angle ply/heated | shell | 154.6 | -0.6 | 76.6 | -8.9 |
| angle ply/heated | modes | 154.1 | 15.0 | 123.1 | 688.8 |
| angle ply/heated | 6x6 | 151.5 | 4.6 | – | – |
| angle ply/heated | modes, 2D mesh | 160.6 | 13.4 | 332.3 | 1401.2 |
| angle ply/moist | shell | 407.1 | -1.6 | 201.6 | -23.4 |
| angle ply/moist | modes | 405.9 | 40.2 | 325.9 | 1838.8 |
| angle ply/moist | 6x6 | 399.2 | 12.3 | – | – |
| angle ply/moist | modes, 2D mesh | 423.2 | 35.8 | 884.0 | 3739.5 |
| angle ply/gradient | shell | -0.6 | 93.9 | 2.9 | -85.0 |
| angle ply/gradient | modes | 2.5 | 103.3 | -2.6 | 10.7 |
| angle ply/gradient | 6x6 | 2.7 | 38.9 | – | – |
| angle ply/gradient | modes, 2D mesh | 2.4 | 148.6 | 2.3 | 19.4 |
| off axis/heated | shell | 265.5 | 11408.8 | 977.1 | 461.0 |
| off axis/heated | modes | 268.3 | 11287.2 | 1038.0 | 680.0 |
| off axis/heated | 6x6 | 263.9 | 11536.2 | – | – |
| off axis/heated | modes, 2D mesh | 269.0 | 11278.4 | 1038.6 | 662.1 |
| off axis/moist | shell | 703.3 | 30451.0 | 2605.3 | 1229.3 |
| off axis/moist | modes | 710.7 | 30126.6 | 2767.6 | 1813.9 |
| off axis/moist | 6x6 | 699.0 | 30790.6 | – | – |
| off axis/moist | modes, 2D mesh | 712.5 | 30103.0 | 2769.4 | 1766.2 |
| off axis/gradient | shell | 1.5 | 171.3 | 2.5 | -59.1 |
| off axis/gradient | modes | 2.9 | 157.5 | -0.5 | 19.0 |
| off axis/gradient | 6x6 | 2.9 | 68.1 | – | – |
| off axis/gradient | modes, 2D mesh | 2.4 | 166.8 | -0.4 | 34.5 |
| sandwich/heated | shell | 151.8 | 0.0 | 75.9 | -1.3 |
| sandwich/heated | modes | 151.7 | -0.0 | 77.8 | 24.0 |
| sandwich/heated | 6x6 | 151.7 | 0.0 | – | – |
| sandwich/heated | modes, 2D mesh | 152.0 | -0.0 | 108.2 | 62.3 |
| sandwich/moist | shell | 399.8 | 0.0 | 199.9 | -3.5 |
| sandwich/moist | modes | 399.6 | -0.0 | 205.1 | 65.5 |
| sandwich/moist | 6x6 | 399.6 | 0.0 | – | – |
| sandwich/moist | modes, 2D mesh | 400.5 | -0.0 | 287.9 | 171.1 |
| sandwich/gradient | shell | -0.3 | -0.0 | -0.2 | 5.6 |
| sandwich/gradient | modes | 1.4 | 0.0 | 0.1 | 12.3 |
| sandwich/gradient | 6x6 | 1.4 | 0.0 | – | – |
| sandwich/gradient | modes, 2D mesh | 0.6 | 0.0 | -119.3 | -77.7 |

## R5 · Clamp and ply drop

Wall forces and strains over the far-field value (`shear` over beam bending, `torque` over the shear flow).

| Quantity | shell | modes |
| --- | --- | --- |
| clamp: shear corner | 1.037, 0.993, 0.990, 0.998 | 1.037, 0.993, 0.990, 0.998 |
| clamp: shear centre | 0.930, 0.990, 1.007, 1.001 | 0.927, 0.989, 1.007, 1.001 |
| clamp: shear centre root | 0.823 | 0.900 |
| clamp: torque corner | -0.185, -0.157, -0.103, -0.058 | -0.185, -0.157, -0.103, -0.058 |
| clamp: torque quarter | -0.091, -0.079, -0.053, -0.031 | -0.091, -0.079, -0.053, -0.031 |
| drop: outer | 1.052, 1.402, 1.517, 1.632, 0.713, 0.811, 0.875 | 1.053, 1.392, 1.516, 1.629, 0.722, 0.812, 0.873 |
| drop: outer thin side | 0.604 | 0.603 |
| drop: extension | 1.0945e-04 | 1.0946e-04 |

## R6 · A tape at a rule's angle

Tip extension (µm) and twist (µrad) under the axial load and the torque.

| Tube | model | axial: extension | axial: twist | torque: extension | torque: twist |
| --- | --- | --- | --- | --- | --- |
| cylinder | shell | 244.72 | 36.27 | 3.72 | 581.96 |
| cylinder | 6x6 | 239.35 | 44.57 | 4.46 | 581.37 |
| cylinder | modes | 245.63 | 36.13 | 3.59 | 581.85 |
| cone | shell | 284.13 | 57.04 | – | 965.07 |
| cone | 6x6 | 278.03 | 66.64 | 6.66 | 963.49 |
| cone, constant angle | shell | 284.33 | 57.39 | – | 965.03 |
| cone, constant angle | 6x6 | 278.29 | 67.22 | 6.72 | 963.45 |

## R7 · A general anisotropic material

| Section | general over turned plies | u under fx | v under fy | w under fz | twist under mz | couplings |
| --- | --- | --- | --- | --- | --- | --- |
| walls | 4e-15 | +1.6 % | +0.6 % | +0.6 % | -2.6 % | +2.5 % |
| 2D mesh | 4e-15 | +1.6 % | +0.6 % | +0.6 % | -2.6 % | +2.5 % |
