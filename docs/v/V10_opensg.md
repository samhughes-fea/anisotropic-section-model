# V10 · OpenSG on the same mesh and on 3D segments

Checks [R3](../r/R3_solid_section.md) and [R9](../r/R9_pretwist_taper.md): OpenSG, the
mechanics-of-structure-genome code of Yu's group (Purdue, Apache-2.0), solves the same
Saint-Venant section problem as ASM's solid section on a 2D cross-section. It also solves a 3D
segment of a beam whose section changes along the span, which ASM does not. This is check C3
of the parity plan.

## Method

`benchmarks/opensg_same_mesh` builds synthetic sections and segments. ASM's adapter
`anisotropic_section_model.external.opensg` ([API](../api/external.md)) writes them as OpenSG
yaml, runs OpenSG in its own Python (`OPENSG_PYTHON`, `pip install opensg`) through the driver
`run_opensg.py`, and reads the laws back. OpenSG is not a dependency. Its numbers are stored
in `opensg_reference.json` with their provenance (version, date, command and each input's
SHA-256), under the shared standard's
[external-codes](https://github.com/samhughes-fea/repository-guidelines/blob/main/standards/verification_and_validation/external-codes.md)
rule, and the tests gate ASM against them on every build. Each distinct material and angle of
the mesh is written as its full 6 x 6 in section axes, so no angle convention of OpenSG's
enters.

- **Same mesh.** Four `Q4` sections (isotropic, a carbon ply at 30°, an unsymmetric layered
  rectangle, a closed composite box). Both codes integrate `Q4` with 2 x 2 points, so the
  6 x 6 Timoshenko stiffness and the mass matrix must agree to round-off.
- **Segments.** Each segment is the section's `Q4` mesh extruded through 8-node hexahedra
  along the beam, with the depth growing linearly (taper) or the section turning (pretwist).
  OpenSG solves it with its end faces held at their own 2D solutions and the interior free.
  Its law is therefore the law of the **whole segment**, not of a station: a tapered strip's
  axial stiffness is the series average of its sections', and its classical terms drift by
  about $(h' L)^2/12$ from the middle station's as the segment lengthens. ASM's station
  flexibilities $\mathbf{S}(x)$ are folded into the same segment law. The ends move as a
  uniform strain $\boldsymbol\psi$ would move them, and the beam between them is free, so

  \begin{equation*}
  \mathbf{A} = \mathbf{P}^\top\mathbf{H}^\top\boldsymbol\Phi^{-1}\mathbf{H}\mathbf{P}/L,
  \qquad
  \boldsymbol\Phi = \int \mathbf{G}^\top\mathbf{S}\,\mathbf{G}\,dx,
  \qquad
  \mathbf{H} = \int \mathbf{G}^\top dx,
  \qquad
  \mathbf{G} = e^{\mathbf{T}x},
  \end{equation*}

  with $\mathbf{T}$ the beam's force rate and $\mathbf{P}$ the end faces' shear-free strains
  (`run.segment_law`). The classical (Euler–Bernoulli) laws are compared, because OpenSG's
  shear terms on a tapered segment come from a fit over the segment that a station law
  cannot be folded into. A pretwisted segment's stations are turned into the fixed axes
  first.

- **Stresses, thermal loads and failure** (`recovery.py`). On ANBA4's ten straight `T6` meshes
  ([V9](V9_anba4_same_mesh.md)): cell-mean stresses under each section force, the free strains and
  residual stresses of a uniform temperature change, and the exposures of three failure
  criteria. OpenSG and ANBA4 are also compared with each other.
- **Shell walls** (`benchmarks/opensg_same_walls`). OpenSG also takes a section as the mid-lines of
  its walls with a laminate on each (`msg: shell`), which is the model of ASM's thin-walled
  section ([R2](../r/R2_coupled_thin_walled.md)). OpenSG's walls are Reissner–Mindlin shells that
  bend in the section plane; ASM's are Kirchhoff with the hoop resultants released. Nine
  sections, open, closed and two-cell, isotropic, coupled, unsymmetric and sandwich, are compared
  with each other and with the 2D mesh of the same walls.

## Results

```{include} measured/V10.md
```

The full table, with each segment's terms against the prismatic stations as well, is in the
benchmark's
[RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/opensg_same_mesh/RESULTS.md).

## What it shows

- On the same mesh ASM and OpenSG agree to 1e-14 (8e-14 on the box) on every term of the
  6 x 6 and of the mass. A prismatic segment on OpenSG's aperiodic route gives the 2D law to
  1e-14.
- **Pretwist.** The extension–twist coupling of a pretwisted strip, the first-order effect of
  pretwist (R9.2, here solved on the twisted beam, R12), matches the 3D segment to 3e-4 at
  0.2 and 0.4 rad per width. EA and GJ match to 0.4 %, where the straight section's GJ
  would be 27 to 59 % off. The match also confirms the sign: frame B's `k_Z` is minus the
  engine's twist rate. Flatwise bending is not compared, because OpenSG's 8-node hexahedra
  converge slowly on it along a strongly twisted strip (9.5, 5.8 and 4.9 % with 16, 32 and
  64 elements per width at 0.4 rad per width).
- **Taper, homogeneous strips.** At depth slopes of 0.05 and 0.1, the classical
  terms of ASM's tapered stations match the 3D segment within 0.3 %. The taper's own effect
  on these terms is of the same size, because it is of second order.
- **Taper, thin boxes: a limit of the segment law.** On a thin closed box whose depth grows
  at a slope of 0.05, ASM's solved taper puts GJ 12 % (aluminium) and 24 % (carbon) below
  OpenSG's segment. The prismatic stations of the same geometry are within 0.8 %, and the gap
  stays (12 to 17 %) as the segment lengthens from 4 to 16 depths. An independent hex8 model
  of the aluminium box (2 elements through each wall, depth growing as exp(0.5 x) so the
  relative rate is the same everywhere, torque at the tip, energy taken in an interior slab)
  has 12.1 % more torsional energy than the prismatic stations, and ASM's solved taper is
  within 0.5 % of it (0.14 % at a quarter of the rate). So the drop in GJ is physical. OpenSG's
  segment law imposes a uniform twist and holds the end faces at their prismatic warping, which
  does not represent a tapered box's local torsional compliance
  ([#283](https://github.com/samhughes-fea/anisotropic-section-model/issues/283)). Only the
  boxes' prismatic stations are gated against OpenSG.

- **Stresses.** Under every section force ASM's stresses match OpenSG's to 3e-9 on all ten
  sections. For a shear force this holds after one correction. OpenSG's recovered shear-force
  stresses also carry an axial force, moments and a torque that were not applied: none on
  symmetric sections, up to 24 % of the general load's on the MH-104-style section and 110 % on
  the two-material square. OpenSG's changelog describes this as the "classical excess" and says
  VABS does the same. The benchmark takes it off with OpenSG's own unit solutions, after
  which OpenSG, ANBA4 and ASM agree.
- **Thermal and failure.** Free strains agree to 5e-11, residual stresses to 1e-9 and exposures to
  2e-10. OpenSG returns no free shear strains for a Timoshenko beam, so those are not compared.
- **Shell walls.** EA, EI and GJ agree within 0.21 %, and the shear stiffness within 0.5 %, on all
  but two sections. On the sandwich box the difference is 1.1 %, because a Kirchhoff wall leaves
  out the core's shear. On the two-cell box GA_z is 0.7 % high whatever the wall thickness, and
  the inner web's shear stress is 10 % high against both OpenSG and ASM's solid section. That is
  the approximation of thin-walled theory, which keeps the section rigid in its own plane and so
  leaves out the in-plane (Poisson) bending that a shear force builds up along the beam
  ([R2](../r/R2_coupled_thin_walled.md) section 6). ASM's web stresses are the textbook shear
  flows of this box to 0.02 %, and with Poisson's ratio zero they agree with the solid section to 0.4 %.

Curvature is not checked here. OpenSG 2.4.0 takes no initial curvature or twist for a 2D
section, and its 3D segments are solved in a straight frame. The curved section is checked
against exact solutions (R12) and waits for VABS (C2).
