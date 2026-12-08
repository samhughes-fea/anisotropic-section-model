# U1 · Installation

## Requirements

| Requirement | Version | Why |
|---|---|---|
| Python | 3.11 or newer (3.11 and 3.12 in CI) | |
| NumPy | 1.22 or newer | Arrays |
| SciPy | 1.8 or newer | Sparse solves of the section and GBT problems |
| [laminate-constitutive-model](https://samhughes-fea.github.io/laminate-constitutive-model/) | 0.4.0 or newer (0.5.0 for the Hashin and Puck derivatives) | Walls are its `Laminate`s; ply exposures and their stress gradients |

## Install a release

The package is not on PyPI, and neither is laminate-constitutive-model. Install a
release tag of each from GitHub and pin it:

```bash
pip install "laminate-constitutive-model @ git+https://github.com/samhughes-fea/laminate-constitutive-model@v0.5.0"
pip install "anisotropic-section-model @ git+https://github.com/samhughes-fea/anisotropic-section-model@v0.17.1"
```

A package that depends on this one pins it the same way; 1d-fem does.

## Install from a clone

```bash
git clone https://github.com/samhughes-fea/anisotropic-section-model
cd anisotropic-section-model
pip install -e .
```

## Optional extras

| Extra | Adds | Needed for |
|---|---|---|
| `examples` | SciPy, Matplotlib | The worked examples and their figures |
| `windio` | PyYAML | `BeamDynBlade.write_windio` and `from_windio` |
| `docs` | Sphinx and its extensions | Building this site |
| `dev` | SciPy, Matplotlib, PyYAML, pytest, build, interrogate | Contributing: the checks in [CONTRIBUTING.md](../../CONTRIBUTING.md) |

```bash
pip install -e ".[dev]"
```

## The tests and examples

The tests and most examples check the section theory against shell models, so they
also need shell-fem and the implicit-geometry-kernel, which in turn needs the GEOS
library (`libgeos-dev`, or `GEOS_LIBRARY_PATH` pointing at a `libgeos_c`). The
versions CI uses are pinned in
[requirements/geometry.txt](../../requirements/geometry.txt) and
[requirements/suite.txt](../../requirements/suite.txt):

```bash
pip install -r requirements/geometry.txt -r requirements/suite.txt
pytest
python examples/run_all.py --reuse   # re-check every example from its committed results
```

## Check the install

```bash
python -c "import anisotropic_section_model as asm; print(asm.__version__, asm.SECTION_API_VERSION)"
```
