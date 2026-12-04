# Contributing

The rules are in [AGENTS.md](AGENTS.md) and the shared standard in
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards): work through a
pull request with a Conventional Commit title, one concern per pull request, and a
`CHANGELOG.md` line under `## [Unreleased]` ending with the PR number.

## Checks

CI runs the same checks (`tests.yml`). System package: `libgeos-dev`. The
constitutive model, the geometry kernel and shell-fem (tests and examples only)
are installed from their tags, as pinned in `tests.yml`.

```bash
pip install -e ".[dev]"
pip install -r requirements/lint.txt
ruff check .                            # lint (pinned ruff)
mypy                                    # typecheck (pinned mypy; level in pyproject.toml)
pytest -q                               # the test suite
MPLBACKEND=Agg python examples/run_all.py 01   # one example; CI runs each
python -m build                         # sdist and wheel
```

The documentation site (`docs.yml`) builds with warnings as errors and every
cross-reference resolved:

```bash
pip install -e ".[docs]"
interrogate src/anisotropic_section_model      # docstring coverage
sphinx-build -W --keep-going -b html docs docs/_build/html
```

Commit regenerated example figures only when the example's subject changed.
