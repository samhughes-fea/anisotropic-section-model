# D3 · Testing and CI

## What runs where

| Workflow | Job | What it checks | Time (Dec 2026) |
|---|---|---|---|
| `tests.yml` | `lint` | `ruff check .` and `mypy` at the pinned versions (`requirements/lint.txt`) | 1 min |
| `tests.yml` | `pytest` (3.11; 3.12 nightly) | the test suite, one worker per core with one maths thread each. A pull request leaves out the tests marked `slow` (`tests/slow_tests.txt`, over about 5 s); `main`, the nightly run and the label `full-ci` run them all | about 5 min on a pull request, 20 in full |
| `tests.yml` | `examples` (four parallel shards) | every worked example solved in full, each in one shard (`run_all.py` balances them by `RUN_TIMES`, and leaves those of a minute or more out of a pull request); each fails if a check drifts | about 5 min of examples per shard (17–26 min in one job before) |
| `docs.yml` | `build` | docstring coverage, the tracker page, the [validation tables](../v/index.md), `sphinx-build -W` with every cross-reference resolved | 5 min |
| `docs.yml` | `linkcheck` | external links (weekly too) | 2 min |
| `pr-title.yml` | `conventional` | the pull request title | seconds |
| `codeql.yml` | `analyze` | CodeQL for Python and the workflows | 1 min |

Full suites and long builds run on GitHub from a pushed branch, not on a laptop or in a
cloud session; re-run only what failed while fixing it.

## Dependencies of the tests

`src/` needs only NumPy, SciPy and laminate-constitutive-model. The tests and examples
also use the geometry kernel and shell-fem, installed from the tags pinned in
`tests.yml`, and the kernel needs GEOS (`libgeos-dev`). A few tests skip without
optional inputs: `BECAS_HOME` (a licensed BECAS) for the same-mesh benchmark,
`BEAMDYN_DRIVER` for BeamDyn runs, and the private blade data checkout for part of
example 03.

## The test suite

| Tests | Cover |
|---|---|
| `test_thin_walled_*`, `test_coupled_torsion`, `test_closed_form` | the thin-walled engine and closed forms, [R1](../r/R1_thin_wall.md), [R2](../r/R2_coupled_thin_walled.md) |
| `test_solid_*`, `test_benchmark_*` | the solid engine against closed forms, BECAS and VABS, [R3](../r/R3_solid_section.md) |
| `test_torsion`, `test_gbt_alignment`, `test_beam_stiffness` | restrained torsion and GBT against shell models, [R4](../r/R4_restrained_torsion.md), [R5](../r/R5_gbt.md) |
| `test_timoshenko_beam`, `test_beamdyn_export` | reference beams and BeamDyn, [R6](../r/R6_timoshenko_beam.md), [R10](../r/R10_beamdyn_windio.md) |
| `test_ply_failure`, `test_strength_*`, `test_*layup_sensitivity`, `test_taper` | strength and derivatives, [R7](../r/R7_stress_recovery_failure.md)–[R9](../r/R9_pretwist_taper.md) |
| `test_section_contract_v2`, `test_section_matrices`, `test_section_mesh_2d_velocities` | the section contract, [D10](D10_package_boundary.md) |
| `test_axes`, `test_deprecated_names` | frames and the deprecation path, [U4](../u/U4_conventions.md), [U6](../u/U6_stability.md) |
| `test_import_boundary`, `test_package_boundary` | the import and package boundaries, [D1](D1_architecture.md) |
| `test_examples` | every example re-checks its saved results (`--reuse`) |

## Running them

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check . && mypy
pytest -q tests/test_closed_form.py          # one file while working on it
MPLBACKEND=Agg python examples/run_all.py 08 # one example, full solve
python scripts/validation.py --check         # the V manual's checks
python ../repository-guidelines/shared/public_api.py . --repo anisotropic-section-model   # the API record (below)
```

## API record

`tests/golden/public-api.json` records every name that the package, and each directory
in it, lists in its `__all__`: a function's signature, a class's members and
attributes, a constant's value. `tests/golden/doors.txt`, where there is one, lists the
imports that still go past a directory's `__all__`; it only shrinks. The suite's shared
check compares both with the code and with `main`
([API stability](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/api-stability.md#checks)).
Adding a name or an optional last parameter passes. Removing or changing a public name
needs a deprecation first, then the `breaking` label; a name that only an inner
directory lists needs the `internal-breaking` label.
`SECTION_API_VERSION` is listed as provisional in `[tool.public-api]` of `pyproject.toml`:
its value rises with every addition to the section contract ([D10](D10_package_boundary.md)), which is not a break.

A pull request that adds or changes such a name rewrites the record. With a checkout
of the guidelines beside this one, on Python 3.11 (the version CI checks with):

```bash
pip install pyyaml
python ../repository-guidelines/shared/public_api.py . --repo anisotropic-section-model --update
```

## Typing

mypy checks the whole package in the `lint` job, at the levels of the shared
[typing standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/typing.md),
set in `pyproject.toml`. A module or subpackage moves up in the pull request that
annotates it, and never moves down.

| Level | mypy settings | Modules |
|-------|---------------|---------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | the package root, `closed_form`, `geometry_to_properties`, `stage_log` |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | `solid`, `thin_walled`, `external` and the other top-level modules |
| 1, default | annotated functions only | none |

### Next

1. `thin_walled` to level 3 (about 40 unannotated or partly annotated signatures,
   16 in `layup_sensitivity`), then `solid` (about 95), then the top-level modules.
   Many private helpers take duck-typed cut and laminate objects; give them protocols
   rather than `Any` as they move up.

## Examples are tests

Every example ends with `Checks` (`examples/_shared/checks.py`), which compares its
results with its references and raises if one is out of tolerance. `--reuse` re-checks
from the committed `data/results.json` in seconds; the `examples` job solves in full.
Commit a regenerated figure only when the example's subject changed.
