# Results: ASM's sections against 3D solid beams

- CalculiX 2.21, C3D20R, recorded 2026-12-24 (`python benchmarks/solid_beam_3d/run.py --calculix`)

Written by `run.py`. `couplings` is the largest off-diagonal difference over the square root of the diagonal terms it couples.

## Uniform beams: the 6 x 6 stiffness, ASM against the 3D model

| beam | program | ASM's stations | EA | EI_y | EI_z | GA_y | GA_z | GJ | couplings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `layered_rectangle` (carbon 0.1 x 0.05, +45 over -20 deg, the right half's walls turned by 90 deg) | CalculiX | uniform | +0.13 % | +0.15 % | +0.10 % | +0.12 % | +0.01 % | +0.09 % | 0.08 % |
| `composite_box` (carbon box 0.3 x 0.1, walls at 30 deg, glass in the left web) | CalculiX | uniform | +0.07 % | +0.08 % | +0.16 % | +0.09 % | +0.38 % | +0.14 % | 0.12 % |

## Tapered and twisted beams: the slab's strain energy per tip force, ASM against the 3D model

| beam | program | ASM's stations | N | M_y | M_z | V_y | V_z | T | couplings |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `alu_box_taper` (aluminium box 0.3 x 0.1, depth slope 0.05) | CalculiX | solved | +0.03 % | -0.12 % | +0.03 % | +0.03 % | -0.12 % | +0.40 % | 0.12 % |
| `alu_box_taper` (aluminium box 0.3 x 0.1, depth slope 0.05) | CalculiX | prismatic | -0.08 % | -0.87 % | -0.05 % | -0.06 % | -2.02 % | -12.44 % | 1.45 % |
| `composite_box_taper` (carbon box 0.3 x 0.1, depth slope 0.05) | CalculiX | solved | +1.98 % | +0.06 % | +0.22 % | +0.23 % | +0.05 % | -3.02 % | 2.09 % |
| `composite_box_taper` (carbon box 0.3 x 0.1, depth slope 0.05) | CalculiX | prismatic | -0.24 % | -0.54 % | -0.25 % | -0.35 % | -1.28 % | -22.73 % | 0.91 % |
| `strip_twist` (carbon strip 0.1 x 0.01 at 20 deg, pretwisted 0.2 rad per width) | CalculiX | solved | -0.00 % | +0.13 % | -0.03 % | -0.03 % | +0.32 % | -0.01 % | 0.22 % |
| `strip_twist` (carbon strip 0.1 x 0.01 at 20 deg, pretwisted 0.2 rad per width) | CalculiX | prismatic | -27.10 % | +14.73 % | +17.58 % | +21.18 % | +8.51 % | +36.94 % | 50.23 % |
