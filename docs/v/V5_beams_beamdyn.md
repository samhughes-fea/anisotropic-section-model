# V5 · Reference beams and BeamDyn

Checks `TimoshenkoBeam` ([R6](../r/R6_timoshenko_beam.md)) against closed-form beams and
the BeamDyn and windIO tables ([R10](../r/R10_beamdyn_windio.md)) against BeamDyn and the
IEA 15 MW reference files.

## Method

The beam checks load a uniform cantilever and a simply supported span with the closed-form
Timoshenko and Euler–Bernoulli solutions known; because the elements are exact, one to
three elements must reproduce them to round-off. Example 07 reads the IEA 15 MW windIO file,
converts it to BeamDyn and compares with the official BeamDyn deck, rewrites decks for
OpenFAST 4 and 5, and round-trips its own blade through both formats. With
`BEAMDYN_DRIVER` set, `tests/test_beamdyn_export.py` also runs BeamDyn on a written deck and
compares its tip response with `TimoshenkoBeam`.

## Results

```{include} measured/V5.md
```
