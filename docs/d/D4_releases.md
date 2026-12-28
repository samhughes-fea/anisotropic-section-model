# D4 · Releases and consumers

Releases follow the shared
[releasing](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/releasing.md) and
[versioning](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/versioning.md)
standards. This page has this repository's specifics; it replaces `docs/RELEASING.md`,
which is now a signpost.

## Making a release

1. Open a pull request titled `chore(release): prepare X.Y.Z`.
2. In it, set `__version__` in `src/anisotropic_section_model/__init__.py`
   (`pyproject.toml` reads it from there), rename `## [Unreleased]` in `CHANGELOG.md` to
   `## [X.Y.Z] - YYYY-MM-DD` above a new empty `## [Unreleased]`, and update `version` and
   `date-released` in `CITATION.cff`. If the section contract changed, `SECTION_API_VERSION`
   and its section in [D10](D10_package_boundary.md) say which version this release ships.
3. When it merges, `release.yml` tags the squash commit `vX.Y.Z` and makes the GitHub
   release from the changelog section. Never push or move a tag by hand.

Changelog sections up to 0.7.0 use the older heading without brackets
(`## 0.7.0 - 2026-11-24`), which the workflow still accepts. Every release from v0.2.0 is
tagged.

## Dependencies and consumers

```mermaid
graph LR
    LCM[laminate-constitutive-model] -->|tag pin| ASM[anisotropic-section-model]
    IGK[implicit-geometry-kernel] -.->|tests and examples| ASM
    SF[shell-fem] -.->|tests and examples| ASM
    ASM -->|tag pin, section contract| FEM[1d-fem]
```

ASM depends on laminate-constitutive-model by tag, and its tests and examples use the
geometry kernel and shell-fem by tag: release those first and move the pins in
`tests.yml` and `docs.yml`. 1d-fem pins ASM by tag and reads the section contract, so it
moves its pin in its own pull request after a release here; a contract change is agreed
with 1d-fem first ([D10](D10_package_boundary.md)).

The package is below 1.0.0 and is not on PyPI, both by decision for now
([0006](../decisions/0006-no-pypi-no-1-0-yet.md)). Until 1.0.0 a deprecated name may be
removed in any minor release, but only after a release that warns
([U6](../u/U6_stability.md)). A default that changes results carries the
`golden-change` label and a changelog entry. To publish on PyPI later: add a `publish`
job to `release.yml` as the releasing standard describes, a PyPI trusted publisher for
`anisotropic-section-model` (workflow `release.yml`, environment `pypi`), and the `pypi`
environment in the repository settings.

## History

| Version | Date | Contract | Notes |
|---|---|---|---|
| 0.25.0 | 2026-12-28 | 3.25 | Shear-deformable walls to parity with the 2D mesh: general materials, loads and modes on tapered walls, spin and prestress, layup derivatives; ply-thickness derivatives that keep a face in place; exact joining of GBT modes (GB-012) changes results of varying GBT beams |
| 0.24.0 | 2026-12-28 | 3.23 | Thin-walled sections with very short walls (TW-007); shear-deformable walls: tapers, joints, curves and ramps; the Benscoter stiffness (GB-011) changes; plies that end inside a wall; needs laminate-constitutive-model 0.14.0 |
| 0.23.0 | 2026-12-26 | 3.23 | Heat, moisture and loads on tapered 2D sections that turn along the beam (SM-029); mode bases for one basis per element on tapered beams; the kernel's medial trailing edge; the principal-axes angle (SA-003) |
| 0.22.0 | 2026-12-26 | 3.22 | The solid engine on every geometry and load, section dynamics, ply drops and free edges, layup derivatives on both engines; shear-deformable walls (opt-in); the thin-walled section moves in its own plane by default; names deprecated since 0.17.0 to 0.19.0 removed |
| 0.12.0 to 0.21.0 | 2026-12 | 3.0 to 3.5 | See the changelog |
| 0.11.0 | 2026-12-04 | 2.4 | Public vectors in frame B (breaking); Hashin and Puck layup derivatives; optional wall stations; documentation site (U, R, V manuals) |
| 0.10.0 | 2026-12-04 | 2.3 | Layup derivatives of the strength results (ply stresses and exposures) |
| 0.9.0 | 2026-12-03 | 2.2 | API clean-up towards 1.0; closed-form fixes (CF-001) |
| 0.8.1 | 2026-12-03 | 2.1 | Blade-mesh cuts and stacked laminates (TW-001, SM-001, GB-001) |
| 0.8.0 | 2026-11-24 | 2.1 | Ply-thickness sensitivities of 2D blade cuts |
| 0.7.0 | 2026-11-24 | 2.1 | `section_mesh_2d.txt` velocities |
| 0.6.1 | 2026-11-24 | 2.0 | `from_isotropic` couples shear and twist about the shear centre (SA-001) |
| 0.6.0 | 2026-11-24 | 2.0 | Section contract v2, section constants, station derivatives |
| 0.5.0 | 2026-11-19 | 1.0 | The package boundary with 1d-fem; contract v1; one axis convention; section strength checks |
| 0.4.0 | 2026-11-19 | – | Worked-example suite; solid section against BECAS and VABS |
| 0.3.0 | 2026-11-11 | – | Eccentric walls (laminate offsets); geometry kernel 0.9.1 |
| 0.2.0 | 2026-11-05 | – | One section engine: `ThinWalledSection` on the coupled thin-walled analysis |

The full record is the [changelog](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/CHANGELOG.md).
