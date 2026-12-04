# D3 · Testing and CI

## What runs where

| Workflow | Job | What it checks | Time (Dec 2026) |
|---|---|---|---|
| `tests.yml` | `lint` | `ruff check .` and `mypy` at the pinned versions (`requirements/lint.txt`) | 1 min |
| `tests.yml` | `pytest` (3.11, 3.12) | the test suite, then `python -m build` | 5–10 min |
| `tests.yml` | `examples` (one job per example) | every worked example solved in full; each fails if a check drifts | 1–4 min each |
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
`BEAMDYN_DRIVER` for BeamDyn runs, and the private reference-blades checkout for part of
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
```

## Examples are tests

Every example ends with `Checks` (`examples/_shared/checks.py`), which compares its
results with its references and raises if one is out of tolerance. `--reuse` re-checks
from the committed `data/results.json` in seconds; the `examples` job solves in full.
Commit a regenerated figure only when the example's subject changed.
