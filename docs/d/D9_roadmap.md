# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

The modelling-gaps plan ([0008](../decisions/0008-one-general-engine.md),
[0009](../decisions/0009-modelling-scope.md)), in order:

1. Document the section terms for nonlinear and buckling solves
   ([R11](../r/R11_second_order_terms.md)) and the modelling scope.
2. Asymptotic corrections in the solid engine: initial twist, then initial curvature
   (prebend, sweep), then taper, each with its check (R9.2 and R9.5 included). Optional
   build arguments, section contract minor versions, paired with 1d-fem.
3. A checked example measuring where the thin-walled engine is good enough against the
   solid one: sandwich cores, curved walls, pretwisted and prebent cuts.
4. Thin-walled: shear-deformable (Reissner–Mindlin) walls, opt-in first, and the helical
   stretch of the warping and distortional fields under pretwist and curvature.
5. Curved thin walls, only if step 3 shows faceting matters.
6. Thermal and hygral section loads and residual ply stresses, last.

The GBT signature curve and the corotational GBT element's local modes are 1d-fem's.

## Later

- **Checks for the station modifiers.** The pretwist coupling (R9.2) and the tapered-box
  closed form (R9.5) have no check of their own ([V](../v/index.md)).
- **Typing.** Raise `thin_walled`, then `solid`, then the top-level modules to typing level
  3 (`pyproject.toml`).

## Not planned

- PyPI and version 1.0, for now ([0006](../decisions/0006-no-pypi-no-1-0-yet.md)).
- Anything along the span: beam elements, solves, load cases, aggregation of exposures over
  stations ([0001](../decisions/0001-package-boundary.md)).
- New features in the reference beams ([0002](../decisions/0002-reference-beams-frozen.md)).
