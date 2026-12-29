# 46 · PreComp halves the torsional stiffness of a two-web blade section

PreComp ([Bir 2006](https://docs.nrel.gov/docs/fy06osti/38929.pdf)) is the thin-wall section
code that most blade design tools call. ASM runs it through WISDEM with the adapter
`external.precomp`. This example gives PreComp and ASM the same sections and finds each place
where PreComp's thin-wall model differs. Each difference comes with a prediction of its size,
and the prediction is checked.
[V8](../../docs/v/V8_precomp_same_section.md) gates the same adapter on four tubes. This
example adds the wall thickness, a blade section with webs and a sweep of the skin angle.

![PreComp against ASM: tubes against their closed forms, the blade section, its terms and its GJ against the skin angle](figures/precomp.png)

## The models

| Model | What it is |
|---|---|
| PreComp | WISDEM's `precomp.properties` (WISDEM 4.3.0), called by `external.precomp.run_precomp` |
| ASM thin-walled | `ThinWalledSectionAnalysis` on the walls' mid-lines, hoop resultant free |
| ASM solid | `SolidSectionAnalysis` of the same walls meshed in 2D (`SectionMesh.from_thin_walled`, 2,070 elements), the reference |

1. **Tubes.** Aluminium, 1 m outer diameter, t/D from 1/200 to 1/10, against the closed
   forms of a thick annulus.
2. **A blade section.** A 2 m chord with a NACA four-digit profile: 21 % thick, with 4 %
   camber at 40 % chord. The pitch axis is at 30 % chord. The walls are:
   - skins: [±45 glass 1 mm, 0° glass 1 mm];
   - foam-cored panels ahead of the front web and aft of the rear web (10 mm foam);
   - 10 mm carbon caps between the two webs (at 15 % and 45 % chord);
   - [±45] glass webs, 4 mm thick;
   - bare skin aft of 85 % chord.

   Both codes take the laminae from the outer surface inward. ASM's mid-line is that surface
   offset by half the local thickness.
3. **The skin angle.** The same section with skins of ±θ, for θ from 0° to 60°.

## Results

**1. Tubes: the outer perimeter.** PreComp measures each lamina inward from the outer surface
but integrates along the outer perimeter. Its EA is therefore R_outer / R_mid = 1 + t / (2 R_mid)
times the closed form, and EI and GJ follow within 1e-3 of the same factor applied to the
mid-line values:

| t/D | PreComp EA | PreComp EI | PreComp GJ | R_outer / R_mid − 1 | ASM thin-walled EI | ASM thin-walled GJ |
|---|---:|---:|---:|---:|---:|---:|
| 1/200 | +0.50 % | +0.50 % | +0.50 % | 0.50 % | −1.4e-4 | −1.7e-4 |
| 1/100 | +1.01 % | +1.00 % | +1.00 % | 1.01 % | −1.9e-4 | −1.4e-4 |
| 1/50 | +2.04 % | +2.01 % | +2.00 % | 2.04 % | −4.0e-4 | −3.7e-5 |
| 1/20 | +5.26 % | +5.07 % | +4.97 % | 5.26 % | −2.0e-3 | +7.5e-4 |
| 1/10 | +11.1 % | +10.2 % | +9.75 % | 11.1 % | −8.3e-3 | +3.9e-3 |

ASM's tube sits on the mid-line. Its EA is exact, with 2.5e-5 from the 256-sided polygon, and
its EI and GJ are exact to (t/D)². PreComp's GJ is Bredt's closed cell alone. It leaves out
the walls' own Saint-Venant torsion, G S t³ / 3, which ASM keeps. With that term taken out,
PreComp's GJ is the outer-perimeter factor times ASM's to within 1e-3.

**2. The blade section.**

| | EA [N] | EI flap [N m²] | EI edge [N m²] | GJ [N m²] | m [kg/m] | tension centre (y, z) [mm] | shear centre (y, z) [mm] |
|---|---:|---:|---:|---:|---:|---|---|
| PreComp | 1.974e9 | 7.051e7 | 1.933e8 | 5.27e6 | 47.78 | (55.5, 68.9) | (56.4, 69.0)* |
| ASM thin-walled | 1.969e9 | 7.085e7 | 1.921e8 | 10.49e6 | 47.37 | (56.2, 68.1) | (−14.7, 91.8) |
| ASM thin-walled, no webs, rigid in its plane | 1.933e9 | 7.041e7 | 1.887e8 | 6.46e6 | 41.75 | (57.0, 68.1) | (−264, 90.8) |
| ASM solid | 1.957e9 | 7.043e7 | 1.916e8 | 10.01e6 | 47.10 | (56.8, 68.1) | (−19.0, 92.0) |

\* PreComp's tension centre, under another name.

- **EA, EI, centres and mass agree.** PreComp's EA and EI are within 0.9 % of the solid
  section's. Its tension centre is within 2 mm of the solid section's and its mass centre
  within 4 mm. Its mass is 1.5 % high, from the
  outer perimeter and from the webs' feet, which it runs to the mid-line. The thin-walled engine is within 0.6 % of the solid on every one of
  these.
- **GJ is half.** PreComp's GJ is 53 % of the solid section's. There are two separate causes:
  - **No webs in torsion.** PreComp's torsion is that of the outer cell alone. On an
    aluminium copy of this section, PreComp's GJ is the same with or without the webs. Here
    the webs add 62 % to ASM's GJ. The foam-cored panels make the outer cell soft, and the
    webs close the stiff box between the caps.
  - **Per-ply hoop condensation.** PreComp condenses the hoop stress out of each ply on its
    own, Q̃66 = Q̄66 − Q̄26² / Q̄22. A ±45° skin therefore keeps only part of its shear
    stiffness (see V8). Bredt's formula for the outer cell with both codes' wall shear
    stiffnesses predicts PreComp / ASM-without-webs = 0.820. The ratio measured is 0.816.
- **The "shear centre" is the tension centre.** WISDEM's PreComp reports as its shear centre
  the modulus-weighted centroid of a first pass. That point is within 1 mm of its tension
  centre. The solid section puts the real shear centre 8 cm forward of it and 2 cm towards the
  suction side. That offset is what couples bending to twist in a beam model built from
  PreComp's numbers.
- **No transverse shear.** PreComp returns no GA. ASM's thin-walled engine gives GA flap
  3.0e7 N and GA edge 9.9e7 N, as the solid section does. Kept rigid in its plane
  (`hoop="free"`) it gives 2.6e7 and 1.0e8.

**3. The skin angle.** At every angle from 0° to 60°, PreComp's GJ is ASM's GJ without webs
(kept rigid in its plane, `hoop="free"`, as PreComp's theory is) times the Bredt ratio, to within
0.55 %. The ratio is 1 at 0°, 0.93 at ±30° and 0.80 at ±60°.
At every angle ASM's webs add between 62 % and 110 % to GJ, which PreComp leaves out.

The solid mesh stands the four ends of the webs on the faces of the skins and caps. It warns of three other points, the two steps from
panel to bare skin and the trailing edge, where walls of 2 to 4 mm are too short for that and stay tied.

## What to take from it

PreComp's axial and bending terms are good to the outer-perimeter factor, about t / D. Its
torsion is the weak point. It leaves out the webs and most of a ±45° skin's shear, and it
places the shear centre at the tension centre. When a beam model of a multi-web blade needs
GJ or the bend-twist offset, use ASM's thin-walled or solid section.

## Running

```bash
python examples/46_thin_walled_vs_precomp/thin_walled_vs_precomp.py           # about 15 s with WISDEM
python examples/46_thin_walled_vs_precomp/thin_walled_vs_precomp.py --reuse   # re-check from data/results.json
```

PreComp needs WISDEM (`pip install wisdem`). Without it, a full run re-solves ASM and keeps
the PreComp numbers saved in `data/results.json`, with the WISDEM version that made them.

## Checks

58 checks:
- for each tube: PreComp's EA and EI against the outer-perimeter factor times ASM's, and its
  GJ against that factor times ASM's closed-cell part;
- for each tube: ASM against the closed forms;
- for the blade section: PreComp and the thin-walled engine against the solid on EA, EI,
  mass and the tension centre;
- for the blade section: PreComp's shear centre at its own tension centre, and its GJ against
  the prediction (no webs × the Bredt ratio);
- the skin sweep against the same prediction at every angle.

## References

- Bir, G. S. (2006). *User's guide to PreComp (pre-computing tool for blade properties).*
  NREL/TP-500-38929.
- Bredt, R. (1896). Kritische Bemerkungen zur Drehungselastizität. *Z. VDI* 40, 785–790.
