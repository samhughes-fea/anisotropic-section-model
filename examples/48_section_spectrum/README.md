# 48 · The exact decaying spectrum of a section

A prismatic section's linear response has two parts. The Saint-Venant (central) solutions
reach everywhere along the beam and give the 6 × 6. The decaying solutions are the end
effects: self-equilibrated fields that die out away from a clamp, a load or a change of
section. Every restrained mode of a beam theory is a kinematic approximation of part of
them: Benscoter's restrained torsion ([R4](../../docs/r/R4_restrained_torsion.md)), shear
lag and distortion in GBT ([R5](../../docs/r/R5_gbt.md), examples
[18](../18_out_of_plane_warping/) and [19](../19_section_distortion/)), restrained Poisson
contraction, wall-level end effects.

`solid.SectionSpectrum` computes them exactly on the 2D mesh
([R13](../../docs/r/R13_section_spectrum.md)). Solutions `g = φ e^{λx}` solve

$$\left(\mathbf E + \lambda \mathbf G - \lambda^2 \mathbf M\right)\boldsymbol\varphi = \mathbf 0 ,$$

with `E`, `G` and `M` the in-plane, mixed and axial parts of the section's stiffness. The
eigenvalues come in pairs ±λ, one decaying from each end. λ = 0 carries the six rigid
motions and their Jordan chains (12 in all, Giavotto's central solutions); the spectrum
builds them exactly and projects them out, then finds the slowest decaying modes by
shift-and-invert Arnoldi. Each mode decays over `1/|Re λ|`, oscillates with wavelength
`2π/|Im λ|` and is labelled by where its strain energy sits: out-of-plane warping,
in-plane deformation, or through-thickness.

![The decaying spectrum of a thin strip against the Papkovich–Fadle roots, and of a thin box against GBT's distortional root](figures/section_spectrum.png)

## What it checks

| Part | Section | Reference | Result |
|---|---|---|---|
| 1 | strip, tube, I-section, box at 4 meshes | the 6 × 6 of `SolidSectionAnalysis` | from the central space alone, to 3e-11 |
| 2 | strip 1 m × 10 mm, 40 × 1 Q8 | Papkovich–Fadle roots of plane stress (Fadle 1941) | 2.10620 + 1.12536 i and 3.74885 + 1.38434 i, to 5e-6 |
| 3 | tube R/t = 100 | shell theory's axisymmetric boundary layer, λ = β(−1 ± i) | −1.00137 + 0.99864 i times β, 0.14 % (an O(t/R) term) |
| 4 | aluminium I-section 0.1 × 0.2 m, 2 mm walls | Vlasov's k = √(GJ / EΓ) | 0.345763 against 0.345795 1/m, 1e-4; real, out-of-plane warping |
| 5 | aluminium box 0.4 × 0.2 m, 2 mm walls | thin-walled GBT distortion, C r⁴ − D r² + B = 0 | 0.6 % on the finest mesh; 6e-4 after Richardson extrapolation; GCI 0.6 % |
| 6 | the same box, walls 10⁴ times stiffer in their own plane | Benscoter's k² = GJ S / (EΓ (GJ + S)) | −7.54 ± 2.65 i against 7.05 1/m: within 7 % in its real part (measured) |

## How to read the results

- **The strip** has three kinds of decaying mode at these rates: the plane-stress
  Papkovich–Fadle modes of the strip's own plane (complex), and the plate-bending end
  effects of its free edges (real). The spectrum finds the first two Papkovich–Fadle roots
  to six figures on a mesh one element thick.
- **The I-section's** slowest mode is Vlasov's restrained torsion, with nothing else
  slower: open sections warp freely and that warping is the far-reaching end effect.
- **The box's** slowest mode is distortion, a complex pair, as a beam on an elastic
  foundation gives. It decays over 1.8 m on a 0.4 m box, as example 19 found from GBT.
  Its axial displacement is the torsional warping function (correlation 1.00): in a box
  with no diaphragms, restrained torsional warping is not a separate mode at Benscoter's
  rate (7.05 1/m, 0.14 m) but rides on the distortion, which reaches 13 times as far.
  The mesh converges at order 1.2 on refining along the walls, slower than Q8 elements'
  h⁴, from the corners.
- **Benscoter's limit.** With the walls made rigid in their own plane the distortion is
  gone, and the torsional-warping mode comes out at −7.54 ± 2.65 i against Benscoter's
  real 7.05. The exact mode oscillates: the warping field changes shape along the beam
  (shear lag), which Benscoter's one-term field cannot. Measuring such differences for
  every GBT and Benscoter basis is the next package (P3), so this check is loose (10 %).

The spectrum is for prismatic sections. A section solved with `initial_curvature` is
refused for now, and a tapered one has no `e^{λx}` solutions (R13 section 6).

## Running

```bash
python examples/48_section_spectrum/section_spectrum.py           # about 15 s
python examples/48_section_spectrum/section_spectrum.py --reuse   # re-check from data/results.json
```

33 checks: the central space and the 6 × 6 on seven meshes, the Papkovich–Fadle roots, the
tube's boundary layer, Vlasov's k, the box against GBT with its grid convergence index,
Benscoter's limit, and every eigenpair's residual.
