# 0008. One general engine, with VAM-style corrections

*Decided by the maintainer on 2026-12-05.*

**Decision.** ASM aims to be the most general and extendible section model for doubly
curved composite shell sections such as wind turbine blade cuts. The solid (2D
finite-element) engine is its general engine. It gains asymptotic corrections, in the
manner of the variational asymptotic method (VAM) {cite:p}`yu2002`, for the spanwise
initial twist, the two initial curvatures (prebend and sweep) and the taper, all in one
framework, solved on the same mesh. ASM does not build a separate VAM engine. The
thin-walled engine stays as the fast design engine and is checked against the solid one;
it gains shear-deformable walls and the helical stretch of its warping fields. Thermal and
hygral loads are the last step.

**Why.** For a straight, prismatic section the solid engine (Giavotto's method, as BECAS
uses) and VAM give the same 6 × 6 on the same mesh: ASM matches VABS to round-off
([V2](../v/V2_becas_same_mesh.md)). VAM's generality is in its systematic corrections for
small spanwise effects, and those can be added to the solid engine. A second engine would
need its own stress recovery, layup derivatives, GBT terms and contract wiring for the
same numbers. VABS itself is commercial and not available.

**Follows.** The corrections take local rates at one station (twist, curvature, taper
rate), never neighbouring stations or a span coordinate, so they keep the package
boundary ([0001](0001-package-boundary.md)); 1d-fem works the rates out and keeps the frame
turning in its element geometry. They are optional build arguments and fields, so each is
a minor version of the section contract ([0004](0004-section-contract-versions.md)).
