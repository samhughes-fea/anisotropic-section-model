# D2 · Contributing and workflow

The rules are in [AGENTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/AGENTS.md),
for people and coding agents alike, and the shared
[development guidelines](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards);
this page says how they apply here.

## A change, start to finish

1. Read `AGENTS.md`, then `SCOPE.md`, then [D10](D10_package_boundary.md) if the change
   touches what 1d-fem reads.
2. Branch from `main` and open a pull request. One concern per pull request.
3. Title it as a Conventional Commit with a lower-case subject, `feat: add ...`,
   `fix(solid): release ...`. The allowed scopes are `solid`, `thin-walled` and
   `benchmarks` (`pr-title.yml`); leave the scope out otherwise. The title becomes the
   squash commit.
4. Add a line under `## [Unreleased]` in `CHANGELOG.md`, ending with the pull request
   number. A change that moves golden numbers says why and carries the `golden-change`
   label.
5. Label it: one type, its areas, any flag ([labels](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/labels.md)).
6. Run the checks in [D3](D3_testing.md). CI must be green before the squash merge; the
   head branch is deleted on merge.

## Docs in the same pull request

A change to a formula updates its R document; a new check gets a row in the V manual's
script (`scripts/validation.py`); a new public name gets a docstring with Parameters,
Returns, Raises and units, and appears in the [API reference](../api/index.md). The
documentation standard is the shared
[documentation standard](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/documentation.md).

## Decisions

A lasting choice gets a record in [D5](../decisions/README.md). An issue labelled
`needs-decision` keeps the label until the maintainer decides; the decision is then
recorded, and the record is superseded rather than edited if it changes.
