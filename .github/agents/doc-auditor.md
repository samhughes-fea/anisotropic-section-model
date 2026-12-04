<!-- >>> devloop:generated (sync-manifest rewrites this block) -->
# doc-auditor

A thin adapter. The prompt is
[`machinery/documentation/judges/doc-auditor/v1.md`](https://github.com/samhughes-fea/repository-guidelines/blob/doc-v0.5.1/machinery/documentation/judges/doc-auditor/v1.md)
at `doc-v0.5.1`, with its tool surface in `tools.json` beside it: `graphify` and
`read` of files the bundle surfaced, nothing else. Run it only through the judge
harness in that package, which enforces the protocol; this file does not.

- Policy: `.docs-policy.yml` (manifest `2027-q2`).
- Findings: `.docs-findings/`, written only through `emit-finding`.
- Run the deterministic detectors first; call the auditor only for
  `structural_ambiguity`, `code_bug` and wrong doc content.
<!-- <<< devloop:generated -->

## Notes for this repository

Anything the auditor should know about anisotropic-section-model goes here. This section is yours.
