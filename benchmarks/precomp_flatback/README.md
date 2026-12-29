# PreComp at a flatback trailing edge

PreComp (Bir 2006, NREL/TP-500-38929) lays every lamina inward from the outer surface at its
full thickness, and runs a flatback's trailing-edge web over the full face height. At the face
the web and the two skins can then fill the same space, and PreComp counts it more than once.
This benchmark measures that against the same section with each piece of material counted once.

The section is made up: a 1 m chord with a symmetric wedge-shaped nose (30° half angle), flat
parallel sides and a flat face; a 3 mm skin, a further 27 mm of reinforcement aft of 80 %
chord and a 10 mm web on the face. The face height runs from 120 mm (twice the two 30 mm
reinforced stacks) down to 20 mm. `composite_30mm` repeats one height with ±45° glass skins and
web and a 0° carbon reinforcement.

The reference is `solid.SolidSectionAnalysis` on a mesh built here: the skins are mitred at
the corners, each side keeps its own half of a face too thin for both stacks, and the web takes
only the area the skins leave. It does not use `SectionMesh.from_thin_walled`.

```bash
python benchmarks/precomp_flatback/run.py            # compare with the recorded numbers, rewrite RESULTS.md
python benchmarks/precomp_flatback/run.py --precomp  # rerun PreComp (needs `pip install wisdem`) and record it
pytest tests/test_benchmark_precomp_flatback.py
```

## The checks

| Check | Reference | Tolerance | Why |
|---|---|---|---|
| Solid section's EA, EI flap, EI edge | area integrals of E over the meshed pieces | 1e-6 | one Poisson's ratio, so exact; the nose's elements are not parallelograms (measured below 2e-8) |
| The same, `composite_30mm` | area integrals of each ply's own modulus | 5e-3 | ±45° and 0° plies strain each other across the wall; about 2e-3 on every mesh |
| PreComp's EA, EI flap, EI edge, tension centre | closed form (below) | 1e-9 | PreComp integrates straight segments exactly |

## What PreComp computes

PreComp's numbers follow from the once-counted section and four effects
(`run.predicted_precomp`):

1. **Face.** Each skin stack beyond the chord line, where the face is thinner than the two
   stacks, and the web over the ends of the skins.
2. **Corners.** Two bands cut square at a corner overlap: at the nose's tip and shoulders.
3. **Web place.** WISDEM 4.3.0 centres a web lamina half its depth aft of the web's position
   (`y0 = yseg - tbar / 2` in `precomp.properties`), so a web on the face sits outside it.
4. **Axis.** `EI_flap` and `EI_edge` are about the centroid of the two surfaces without the
   webs, not about the tension centre (D6 DC-003).

## When PreComp's edge stiffness can be a reference

See [RESULTS.md](RESULTS.md) (written by `run.py`).

- **Both face stacks fit in the face height** (`h >= t_upper + t_lower`): PreComp's `EI_edge`
  is 1.7 % high here, the same at every such height. About 0.7 % is the web over the skin ends,
  0.9 % the nose's corners and 0.15 % the web's place. The web's share grows with its thickness
  and with `E_web t_web (t_upper + t_lower)` against the section's edge stiffness.
- **The stacks do not fit** (`h < t_upper + t_lower`): the two skins are counted over each
  other along the whole reinforced length. `EI_edge` is 7 % high at `h / 2t = 0.75`, 16 % at
  0.5 and 28 % at 0.33, and EA and EI flap are wrong by far more. PreComp is not a reference
  there.

The percentages belong to this section. For another, the face's share is the second moment,
about PreComp's axis, of `E` over the areas that are filled twice
(`run.face_double_count` is that integral for this shape).

The overlap-once section is one convention: a real trailing edge presses the two stacks into the
face, which keeps plies that this reference cuts. The comparison says how much PreComp adds by
counting material twice, not which bond a blade has. It is code to code, not validation.
