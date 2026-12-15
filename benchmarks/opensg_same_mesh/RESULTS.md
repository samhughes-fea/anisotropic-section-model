# Results: ASM against OpenSG

OpenSG 2.4.0, recorded 2026-12-15 (`python benchmarks/opensg_same_mesh/run.py --opensg`). Written by `run.py`.

## Same mesh (Q4), 6 x 6 and mass

| section | 6 x 6, max scaled | mass, max relative |
| --- | --- | --- |
| `iso_rectangle` | 1.0e-14 | 2.2e-15 |
| `carbon_rectangle_30` | 1.6e-14 | 2.9e-15 |
| `layered_rectangle` | 1.3e-14 | 5.2e-15 |
| `composite_box` | 1.1e-13 | 1.6e-14 |

## Segments, classical law (ASM stations folded into the segment law)

Relative difference of each diagonal term, ASM / OpenSG - 1, with ASM's solved stations (tapered or pretwisted) and, in brackets, with the prismatic stations of the same geometry.

| segment | EA | EI_y | EI_z | GJ | extension-twist |
| --- | --- | --- | --- | --- | --- |
| `prismatic_layered` (prismatic, OpenSG's aperiodic route: the 2D law) | 6 x 6 max scaled 1.4e-14 | | | | |
| `strip_taper_05` (unit strip, h'/h = 0.05 per depth, L = 4 h) | -5.0e-05 (+3.8e-04) | +5.0e-04 (-7.5e-04) | +6.5e-05 (+5.0e-04) | -5.8e-04 (-1.1e-04) |  |
| `strip_taper_10` (unit strip, h'/h = 0.10 per depth, L = 4 h) | -2.1e-04 (+1.5e-03) | +1.9e-03 (-2.8e-03) | +2.6e-04 (+2.0e-03) | -3.1e-03 (-9.2e-04) |  |
| `sandwich_taper_10` (faces on a core 1/100 as stiff, h'/h = 0.10 per depth, L = 4 h) | +2.3e-04 (+4.3e-03) | -1.2e-02 (-5.3e-02) | +7.9e-04 (+4.8e-03) | +4.1e-02 (-3.2e-03) |  |
| `composite_box_taper` (carbon box 0.3 x 0.1, depth slope 0.05, L = 4 depths) | -6.1e-02 (+6.2e-03) | +1.0e-02 (-2.5e-03) | -1.4e-03 (+2.4e-03) | -2.4e-01 (-4.4e-03) |  |
| `alu_box_taper` (aluminium box 0.3 x 0.1, depth slope 0.05, L = 4 depths) | -1.9e-04 (+8.8e-04) | +4.2e-03 (-1.1e-02) | +6.1e-05 (+7.3e-04) | -1.2e-01 (-7.7e-03) |  |
| `strip_twist_02` (strip 1 x 0.1 pretwisted 0.2 rad per width, L = 2 widths) | -2.2e-04 (+8.2e-03) | -6.6e-03 (-2.8e-02) | -3.5e-04 (-2.8e-02) | +1.7e-03 (-2.7e-01) | +2.6e-04 (coupling 0.391) |
| `strip_twist_04` (strip 1 x 0.1 pretwisted 0.4 rad per width, L = 2 widths) | -9.1e-04 (+3.3e-02) | -5.5e-02 (-4.6e-02) | -4.8e-03 (-9.7e-02) | +3.7e-03 (-5.9e-01) | -2.9e-04 (coupling 0.571) |
