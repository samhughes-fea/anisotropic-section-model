# D5 · Decisions

Short records of choices the maintainer has made for this repository, so they are not
reopened by accident. Each says what was decided, why, and what follows. To change one,
add a record that supersedes it; do not edit history. Decisions shared by every
repository are in the
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/decisions/README.md);
the suite-wide Tsai–Wu default is laminate-constitutive-model's
[0001](https://samhughes-fea.github.io/laminate-constitutive-model/decisions/0001-tsai-wu-default.html).

| No. | Decision | Date |
|-----|----------|------|
| [0001](0001-package-boundary.md) | One section, no span: ASM and 1d-fem | 2026-11-19 |
| [0002](0002-reference-beams-frozen.md) | The reference beams are frozen | 2026-11-19 |
| [0003](0003-public-frame-b.md) | The public frame is the geometry kernel's blade frame B | 2026-12-04 |
| [0004](0004-section-contract-versions.md) | Section contract versions, and v3 in frame B | 2026-12-04 |
| [0005](0005-strength-derivatives-forces-fixed.md) | Strength derivatives are per point, with the forces fixed | 2026-12-04 |
| [0006](0006-no-pypi-no-1-0-yet.md) | No PyPI release and no 1.0 for now | 2026-12-03 |
| [0007](0007-documentation-site.md) | One documentation site, four manuals | 2026-12-04 |
| [0008](0008-one-general-engine.md) | One general engine, with VAM-style corrections | 2026-12-05 |
| [0009](0009-modelling-scope.md) | What ASM does not model | 2026-12-05 |
| [0010](0010-deformable-thin-walled-section.md) | The standard thin-walled section deforms in its own plane | 2026-12-24 |
| [0011](0011-shear-deformable-walls.md) | Thin walls reach the solid engine's results as shear-deformable walls on its operators | 2026-12-25 |

```{toctree}
:hidden:
:glob:

0*
```
