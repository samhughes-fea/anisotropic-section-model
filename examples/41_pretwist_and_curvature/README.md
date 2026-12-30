# 41 · Pretwist and initial curvature

A blade's sections sit on a reference axis that twists along the span (pretwist) and bends
(prebend and sweep). The section properties at a station depend on those rates as well as
on the cut itself. ASM takes the rates at the station and nothing else: the turning of the
frame along the span, and the forces it carries round, belong to the beam element
([D10](../../docs/d/D10_package_boundary.md)). It has two models:

- **`SectionAnalysis.with_pretwist(k)`**, the station modifier
  ([R9.2](../../docs/r/R9_pretwist_taper.md)). Each fibre lies on a helix, so a change
  κ_Z of the twist rate stretches it by k r² κ_Z. The model is first order in k r, and the
  section warps as the straight one does. It works on either engine.
- **`SolidSectionAnalysis(mesh, initial_curvature=(k_X, k_Y, k_Z))`**
  ([R12](../../docs/r/R12_initial_curvature.md)), the 2D section solved on the twisted and
  curved beam. Nothing is truncated in the rate times the section size, and the section is
  free to distort in its own plane.

![Pretwisted strip, curved bar and curved tube](figures/pretwist_curvature.png)

## The models

| Part | Section | Rates | Reference |
|---|---|---|---|
| 1 | Strip 100 × 1 mm, aluminium (E = 70 GPa), ν = 0 and 0.3; 80 × 1 Q8 | pretwist, k b = 0.005 to 2 | Rosen's first-order terms (Hodges 2006, sec. 3.4); the helical-fibre model |
| 2 | Bar 100 × 20 mm, ν = 0; 24 × 4 Q8 | curvature in the plane of the 100 mm depth, about X and (the mesh turned) about Y; R / h = 1 to 100 | Golovin's plane-elasticity solution (Timoshenko and Goodier, sec. 29) |
| 3 | Thin tube, r = 0.1 m, t = 2 mm, ν = 0.3, 48 walls meshed in 2D | curvature in its plane, pipe factor l = t R / r² = 1 to 5 (R = 5 to 25 m) | von Kármán's flexibility factor (10 + 12 λ²) / (1 + 12 λ²), λ = l / √(1 − ν²) |
| 4 | Bar 40 × 20 mm, centred 30 mm off the axis | curvature 2 1/m | ρ A (1 − k y_c); the contract |

The **helical-fibre model** keeps every power of k b. A fibre at distance y from the axis
of a strip twisted at k runs along a helix at angle a, with tan a = k y. If the section
stays rigid in its plane and ν = 0, an axial strain ε and a change κ_Z of the twist rate
stretch that fibre by (ε + k y² κ_Z) cos² a. Each stiffness term is then
∫ E a_i a_j cos⁴ a dA. For small k b it reduces to Rosen's terms: the coupling
E k b³ t / 12 and the twist stiffening E k² b⁵ t / 80.

## Results

**1. A pretwisted strip** (ν = 0; each term over Rosen's first-order value, EA over the
straight strip's):

| k b | EA, solved | EA, helical | coupling, solved | coupling, helical | coupling, `with_pretwist` | twist stiffening, solved | twist stiffening, helical |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.05 | 0.9996 | 0.9996 | 0.999 | 0.999 | 1.000 | 0.998 | 0.999 |
| 0.2 | 0.993 | 0.993 | 0.988 | 0.988 | 1.000 | 0.985 | 0.986 |
| 0.5 | 0.960 | 0.961 | 0.929 | 0.930 | 1.000 | 0.915 | 0.917 |
| 1 | 0.859 | 0.864 | 0.756 | 0.764 | 1.000 | 0.717 | 0.725 |
| 2 | 0.618 | 0.643 | 0.394 | 0.428 | 1.000 | 0.332 | 0.360 |

On a thin strip `with_pretwist` is exact to first order and stays at Rosen's values; on closed or
compact sections its coupling is too large, and it warns (D6 SA-005). The solved section
follows the helical fibres to 0.2 % up to k b = 0.5 and to 1.1 % at k b = 1. At k b = 1 the
strip has lost 14 % of its EA and a quarter of its coupling, which a first-order modifier
cannot show. Beyond that the in-plane deformation the helical model leaves out begins to
matter. With ν = 0.3 the solved section is softer again: EA is 0.824 at k b = 1, because
the helical fibres' stretch also strains the strip across its width.

For a blade, k b is the twist rate times the chord. A 5 m root chord twisting at
0.05 rad/m gives k b = 0.25, where the first-order terms are within about 2 %.

**2. A curved bar in pure bending.** The solved section matches Golovin's solution to
3e-7 at R / h = 1 and to 2e-9 or better from R / h = 5, in both planes. The straight
section is 3.7 % off at R / h = 1, 0.9 % at 2 and 0.13 % at 5.

**3. A thin curved tube.** A curved tube under bending ovalises: the hoop stresses that
carry its bending stresses round the curve flatten it. It is then more flexible than a
straight tube, by von Kármán's factor:

| l = t R / r² | R [m] | solved | von Kármán |
|---:|---:|---:|---:|
| 1 | 5 | 1.631 | 1.634 |
| 1.5 | 7.5 | 1.291 | 1.293 |
| 2 | 10 | 1.166 | 1.168 |
| 3 | 15 | 1.075 | 1.075 |
| 5 | 25 | 1.027 | 1.027 |

The solved section is within 0.3 %, and von Kármán's two-term solution is itself within
about 1 % of the exact one here. The thin walls of a blade or box section bow the same way
when it is curved (the curved-flange effect), and the solved section sees it.
[Example 40](../40_thin_walled_range_of_use/) measures how far the thin-walled engine's
`with_pretwist` is from the solved section on boxes. Where diaphragms or bulkheads hold
the section's shape, the solved section is too soft (R12 section 6).

**4. Mass and the contract.** The offset curved bar weighs ρ A (1 − k y_c) per unit length
of the axis, to round-off, against ρ A for a straight one: the inner fibres are shorter.
`SectionAnalysis.from_solid` records the rates in the contract field `initial_curvature`
(frame B). `with_pretwist` refuses a section solved with its pretwist, so the twist is
never counted twice, and accepts one that is only curved.

## Running

```bash
python examples/41_pretwist_and_curvature/pretwist_curvature.py           # solve, about 10 s
python examples/41_pretwist_and_curvature/pretwist_curvature.py --reuse   # re-check from data/results.json
```

## Checks

78 checks:
- the strip against Rosen up to k b = 0.1 (within 1e-3 + (k b)²) and against the helical
  fibres up to k b = 1 (0.2 %, then 1.5 %);
- `with_pretwist` against Rosen at every k b;
- the bar against Golovin (1e-6) in both planes;
- the tube against von Kármán (1 %);
- the mass and the contract.

## References

- R9, [Station modifiers](../../docs/r/R9_pretwist_taper.md); R12,
  [Initial twist and curvature](../../docs/r/R12_initial_curvature.md).
- D. H. Hodges, *Nonlinear Composite Beam Theory*, AIAA, 2006, sec. 3.4 (pretwisted strip,
  after Rosen).
- S. Timoshenko and J. N. Goodier, *Theory of Elasticity*, sec. 29 (Golovin's curved bar).
- Th. von Kármán, "Über die Formänderung dünnwandiger Rohre, insbesondere federnder
  Ausgleichrohre", *Z. VDI* 55, 1911.
