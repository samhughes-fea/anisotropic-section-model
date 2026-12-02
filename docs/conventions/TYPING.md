# Typing

mypy (pinned in `requirements/lint.txt`) checks `src/anisotropic_section_model` in
the CI `lint` job; run `mypy` from the repository root. Levels are those of the
shared [typing standard](standard/typing.md).

| Level | mypy settings | Subpackages |
|-------|---------------|-------------|
| 3, strict | `disallow_untyped_defs`, `disallow_incomplete_defs`, `check_untyped_defs` | none yet |
| 2, checked bodies | `check_untyped_defs`, `warn_unused_ignores` | the whole package |
| 1, default | annotated functions only | none |

mypy checks as Python 3.12 (`python_version` in `pyproject.toml`): with 3.11,
NumPy 2.5's stubs reject `ndarray.min()` with no arguments. laminate-constitutive-model,
the geometry kernel and shell-fem are read as `Any` (`follow_imports = "skip"`), so the
result does not depend on which versions are installed; the CI job installs only NumPy.

## Next

1. `thin_walled` to level 3, then `solid`, then the top-level modules. Many
   private helpers take duck-typed cut and laminate objects; give them protocols
   rather than `Any` as they move up.
