# D · Development

The D manual is for anyone who changes the package or wants to know how it is
built, tested, released and governed. It also holds the project's running record:
the bug log, the feature log and the tracker. Anything shared by every repository
of the suite is in the
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards)
and is linked, not restated.

## Documents

| Key | Title | Holds |
|---|---|---|
| [D1](D1_architecture.md) | Architecture | The two section engines, the public layer, frames and down-only imports |
| [D2](D2_workflow.md) | Contributing and workflow | A change from branch to squash merge; docs in the same pull request |
| [D3](D3_testing.md) | Testing and CI | Workflows and jobs, the test suite by subject, running checks locally |
| [D4](D4_releases.md) | Releases and consumers | Making a release, pins up and down the suite, version history |
| [D5](../decisions/README.md) | Decisions | This repository's decision records |
| [D6](D6_bug_log.md) | Bug log | Defects by area, found to fixed |
| [D7](D7_feature_log.md) | Feature log | Features since 0.5.0, with their theory and validation |
| [D8](D8_tracker.md) | Tracker | Written from GitHub Issues at each build |
| [D9](D9_roadmap.md) | Roadmap | What is next, later and not planned, and why |
| [D10](D10_package_boundary.md) | Package boundary and the section contract | What belongs here and what in 1d-fem; the contract's fields and versions |

## Tracking

GitHub Issues is the one live tracker; D8 shows its state at each build. D6 and D7
keep the curated technical record of defects and features.

```{toctree}
:maxdepth: 1
:caption: D documents

D1_architecture
D2_workflow
D3_testing
D4_releases
../decisions/README
D6_bug_log
D7_feature_log
D8_tracker
D9_roadmap
D10_package_boundary
```
