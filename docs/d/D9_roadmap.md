# D9 · Roadmap

**Audience: internal.** What is planned, in rough order. GitHub Issues ([D8](D8_tracker.md))
holds the live state; this page says why.

## Next

- **1d-fem on 0.11.0.** 0.11.0 shipped frame B ([0003](../decisions/0003-public-frame-b.md),
  breaking), the Hashin and Puck layup derivatives
  ([0005](../decisions/0005-strength-derivatives-forces-fixed.md)) and contract 2.4;
  1d-fem moves its pin to it ([D4](D4_releases.md)).
- **Section contract v3.** Matrices and points in frame B with a frame tag (#75), released
  as a pair with 1d-fem, which converts once on read
  ([0004](../decisions/0004-section-contract-versions.md), [D10](D10_package_boundary.md)).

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
