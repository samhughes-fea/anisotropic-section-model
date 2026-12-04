# D · Development

The D manual is for anyone who changes the package or wants to know how it is
built, tested, released and governed. It also holds the project's running record:
the bug log, the feature log and the tracker. Anything shared by every repository
of the suite is in the
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards)
and is linked, not restated.

## Documents

| Key | Title | Status |
|---|---|---|
| D1 | Architecture: the two section engines, the public wrappers, frames and down-only imports | Planned |
| D2 | Contributing and workflow | Planned; for now [AGENTS.md](../../AGENTS.md) and [CONTRIBUTING.md](../../CONTRIBUTING.md) |
| D3 | Testing and CI | Planned; for now [CONTRIBUTING.md](../../CONTRIBUTING.md) |
| D4 | Releases and consumers | Planned; for now [docs/RELEASING.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/docs/RELEASING.md) |
| D5 | [Decisions](../decisions/README.md) | Index of this repository's decision records |
| D6 | Bug log | Planned |
| D7 | Feature log | Planned |
| D8 | [Tracker](D8_tracker.md) | Written from GitHub Issues at each build |
| D9 | Roadmap | Planned |
| D10 | [Package boundary and the section contract](D10_package_boundary.md) | What belongs here and what in 1d-fem; the contract's fields and versions |

## Tracking

GitHub Issues is the one live tracker; D8 shows its state at each build. D6 and D7
will keep the curated technical record of defects and features.

```{toctree}
:maxdepth: 1
:caption: D documents

../decisions/README
D8_tracker
D10_package_boundary
```
