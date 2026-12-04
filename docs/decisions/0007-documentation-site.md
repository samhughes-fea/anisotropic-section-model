# 0007. One documentation site, four manuals

*Decided by the maintainer on 2026-12-04.*

**Decision.** The documentation is a Sphinx site on GitHub Pages built from `docs/` and the
docstrings, organised as the shared standard's U, R, V and D manuals, as
laminate-constitutive-model's is. The V manual's tables are measured by
`scripts/validation.py` at every build.

**Why.** One home for the manual, with derivations, evidence and development records kept
apart, and published errors that are always those of the code documented.

**Follows.** Markdown elsewhere in the repository is a signpost to a manual page
(`docs/package_boundary.md`, `docs/RELEASING.md`). The build fails on a warning, an
unresolved cross-reference or a validation error above its tolerance.
