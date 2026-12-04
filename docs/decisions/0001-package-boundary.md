# 0001. One section, no span: ASM and 1d-fem

*Decided by the maintainer on 2026-11-19.*

**Decision.** Anything within one cross-section belongs to anisotropic-section-model;
anything solved along the span belongs to 1d-fem. ASM is the single source of section
properties at a station for every blade section (isotropic, with geometric couplings,
anisotropic): the stiffness and mass matrices, section constants, stress recovery, ply
failure and layup derivatives, with no shape functions and no mesh along the span. 1d-fem
owns beam elements, their stiffness, geometric stiffness and loads, assembly and solves,
and has ASM as a required dependency.

**Why.** Two packages had each grown parts of the other. One owner per quantity removes
duplicate implementations and makes the interface explicit.

**Follows.** The interface is the versioned section contract ([D10](../d/D10_package_boundary.md),
[0004](0004-section-contract-versions.md)). AGENTS.md rule 13 and
`tests/test_package_boundary.py` keep the line.
