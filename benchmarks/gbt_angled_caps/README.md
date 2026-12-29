# How far a clamped open section with caps of angled plies twists

Carbon channels and I-sections with 4 mm walls carry a torque at the tip. The reference is laminated folded plates: the section keeps its
shape, as in GBT without distortional modes, but its warping is free, with no field chosen. The check is numerics: both sides use the same wall laws.

```bash
python benchmarks/gbt_angled_caps/laminated_plates.py         # half a minute
pytest tests/test_gbt_angled_caps.py
```

With all shear-lag modes GBT is within 1 % of the plates. With none, the default, it is within 2 % on sections with [0] caps and up to
47 % too stiff with [30] caps on a 1.5 m beam ([D6](../../docs/d/D6_bug_log.md) GB-029), and `SectionAnalysis.from_thin_walled` warns.
