# V5 · Reference beams and BeamDyn

Checks `TimoshenkoBeam` ([R6](../r/R6_timoshenko_beam.md)) against closed-form beams and
the BeamDyn and windIO tables ([R10](../r/R10_beamdyn_windio.md)) against BeamDyn and
files written without this package.

## Method

The beam checks load a uniform cantilever and a simply supported span with the closed-form
Timoshenko and Euler–Bernoulli solutions known; because the elements are exact, one to
three elements must reproduce them to round-off. Example 07 reads a made-up
blade's windIO file, converts it to BeamDyn and compares with the blade's BeamDyn deck, both
written by a separate script from the same fibres, and rewrites the deck for OpenFAST 4 and 5.
Its option `--iea15` makes the same comparison on the IEA 15 MW reference turbine's public
files, on the reader's own machine; no result for a published blade is stored here. With
`BEAMDYN_DRIVER` set, `tests/test_beamdyn_export.py` also runs BeamDyn on a written deck and
compares its tip response with `TimoshenkoBeam`.

## Results

```{include} measured/V5.md
```
