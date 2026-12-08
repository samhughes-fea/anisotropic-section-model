<!-- guidelines:start (shared development standard 0.2.1; edit it there, not here) -->
<!-- Title: a Conventional Commit, e.g. "fix(scope): ...". It becomes the squash commit. -->

## What and why

Closes #

## Labels

One type (a check asks for it), the areas the change touches, and any flag that applies ([labels](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/labels.md)).

## Checks

- [ ] Title is a Conventional Commit; labels and milestone set
- [ ] Answers an issue: `Closes #N` or `Refs #N` above
- [ ] Checks in `CONTRIBUTING.md` pass locally
- [ ] `CHANGELOG.md` updated under the next version, line ending with this PR number
- [ ] Plan doc status updated (when the repository has one)
- [ ] A `bug` pull request: its bug log entry is **Fixed**, with the test that fails before the fix
- [ ] No public name removed or changed without a release of `DeprecationWarning`
- [ ] No private data and no downstream project names in `src/` or `tests/`
- [ ] Regenerated example figures committed only where the subject changed
<!-- guidelines:end -->
