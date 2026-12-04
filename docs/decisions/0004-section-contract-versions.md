# 0004. Section contract versions, and v3 in frame B

*Decided by the maintainer on 2026-12-04.*

**Decision.** The section contract is versioned as `SECTION_API_VERSION = (major, minor)`:
a new optional field is a minor version, a renamed or re-signed field a major one. ASM
0.11.0 shipped frame B ([0003](0003-public-frame-b.md)) with contract 2.x, whose matrices stay
in the engine frame. Contract v3 puts the matrices and points in frame B with a frame tag,
and 1d-fem converts once, on read; v3 is released as a pair with 1d-fem.

**Why.** 1d-fem reads the contract on every station of every blade. Moving the frame in a
major version, agreed and released together, keeps every intermediate pair of releases
consistent.

**Follows.** [D10](../d/D10_package_boundary.md) lists each version's fields. A change to
the contract is agreed with 1d-fem before it is merged here (AGENTS.md rule 15).
