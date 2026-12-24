# 43 · Second-order section terms against their closed forms

A section's stiffness is linear. To follow a blade under large deflection, buckle it or
stiffen it under a preload, a beam code also needs the work the section's stresses do
through quadratic strains: the trapeze (Wagner) term, the quartic axial term, the GBT
geometric terms of local and distortional buckling, and the Brazier terms of a flattening
section ([R11](../../docs/r/R11_second_order_terms.md)). Each is an integral over one
section, so ASM computes it. The solves along the span that use them (linear buckling,
the GBT signature curve, the corotational elements) are 1d-fem's. This example checks
every term against a closed form, which R11 §7 listed as missing.

```bash
python examples/43_second_order_terms/second_order_terms.py           # about 10 s
python examples/43_second_order_terms/second_order_terms.py --reuse   # figures and checks from data/results.json
```

![The trapeze effect on six sections, and the Brazier flattening of a long tube](figures/second_order_terms.png)

## The physics

**The trapeze effect.** A fibre at a distance r from the axis of twist is tilted by the
twist rate θ′ to the angle r θ′, so it shortens the beam by ½ r² θ′². Under an axial
stress σ that does the work ½ (∫ σ r² dA) θ′², the Wagner term W. For a homogeneous
section under an axial force N it is W = N I_p / A, and the torsional stiffness under a
stress σ becomes G J_t + σ I_p. How much that matters depends on I_p / J_t, the ratio
example 12 measures: about 1 for a closed section and thousands for an open one. At
100 MPa the closed sections stiffen by 0.4 to 1.9 %. The I-beam stiffens by more than 20 times.
It is the same effect by which centrifugal tension stiffens a rotor blade in twist.

**The Wagner coefficient.** Under a bending moment the same integral, now about the
reference axis, is −M_Y ∫ X r² dA / I_YY. It is zero for a doubly symmetric section and
sets the lateral-torsional buckling of a monosymmetric one (a T-section here).

**The quartic term.** At moderate rotation the shortening ½ |d′|² also works against
itself, with the energy ½ ∫ E (½ |d′|²)² dA. `axial_points` is a quadrature
[X, Y, k] with Σ k f = ∫ E f dA, exact up to the fourth powers this needs.

**GBT geometric terms.** Under a uniform axial strain every wall carries N_xx = E t, so
the geometric matrix of the in-plane motions q = [u_X, u_Y, θ_Z, a(M)] is E/ρ times
their in-plane mass: EA for the translations, E I_p for the twist, and E/ρ times the
modal mass for each cross-section mode. These are the matrices of local and distortional
buckling. The buckling stress itself needs a half-wavelength, which is the GBT signature
curve in 1d-fem.

**Brazier flattening.** A long tube bent to a uniform curvature κ ovalises: the
compressed and stretched fibres both move towards the neutral axis. Brazier (1927) gives
the ovalisation ζ = (1 − ν²) κ² R⁴ / t² (as a fraction of R) and a bending stiffness that
falls by 1.5 ζ. The section's Brazier terms (`gbt_brazier_terms`) with its four
cross-section modes free, minimised at each κ, reproduce both while ζ is small. At larger
ζ they part from Brazier's series, which keeps higher-order terms of the flattened ring.
So Brazier's limit moment, at ζ = 2/9, is outside what these terms claim.

**The same terms on a mode basis.** A mode basis of a section meshed in 2D carries its own
Brazier terms (`solid_mode_basis(brazier=True)`, R17 section 3.9): the lever arm of the
bending strain changes by the in-plane motion of every non-rigid field. With all of them
free the energy is quadratic in their amplitudes at a given κ, so the minimum is one
linear solve. The solid-GBT basis (4 modes) and the spectral basis (8 decaying modes) of
the tube meshed in 2D give Brazier's ovalisation and stiffness drop as the thin-walled GBT
terms do. Beyond small ζ they part from the thin-walled curve as well, since the 2D ring is
extensible and its fields are not the inextensional ring's. The basis' general geometric
tensor (`geometric_tensor=True`: the geometric stiffness of each unit state of `[q'; q]`,
for a prebuckling state that holds warping, distortion or decaying fields) holds the
geometric stiffness per unit section force once contracted with the amplitudes of the
Saint-Venant states.

## The models

| Item | Value |
|---|---|
| Material | aluminium 6061-T6, every wall 2 mm |
| Thin-walled sections | a cruciform of two 0.2 m strips; an I-beam and a T-section, 0.1 m flanges, 0.2 m deep; a 0.3 × 0.15 m box; a tube R = 0.1 m as 48 walls. Each about its centroid, 16 segments per wall |
| Solid section | a 0.2 × 0.05 m rectangle, 32 × 8 Q8 (16 × 4 for the quadrature) |
| GBT | the box with 4 cross-section modes; the tube with 4 cross-section modes, under uniform curvature κ_Y with no mode gradient along the span |
| Mode bases | the tube's 48 walls meshed in 2D (`SectionMesh.from_thin_walled`); solid-GBT with 4 modes (27 fields) and spectral with 8 decaying modes (28 fields), every non-rigid field free; the beam basis for the tensor check |

## Results

| Term | Section | Computed / closed form |
|---|---|---|
| W per N = I_p / A | cruciform, I-beam, box, tube, T-section, solid rectangle | 1 to 10⁻¹⁵ |
| W per M_Y = −∫ X r² dA / I_YY | T-section | 0.99998 (0.99986 against the mid-line form) |
| S_X per M_Y, S_Y per M_X | I-beam, box, T-section | −1 and +1, to round-off |
| Σ k X^p Y^q, p + q ≤ 4 | box (mid-lines), solid rectangle | exact to round-off |
| GBT geometric matrix under unit strain | box, 4 modes | (E/ρ) × in-plane mass, to 3 × 10⁻⁷ |
| Ovalisation | tube, ζ ≤ 1.2 % | 0.98 to 0.99 of Brazier's ζ |
| Bending stiffness drop | tube, ζ from 0.2 to 2 % | within 3 % of 1.5 ζ |
| Ovalisation, mode bases | 2D tube, ζ from 0.2 to 1.2 % | 0.989 to 0.992 of Brazier's ζ, both kinds |
| Stiffness drop, mode bases | 2D tube, ζ from 0.2 to 1.2 % | 0.989 to 0.993 of 1.5 ζ, both kinds |
| Geometric tensor on the Saint-Venant amplitudes | 2D tube, beam basis | the geometric stiffness per unit force to 6 × 10⁻¹⁰ |

The thin-walled quadrature points sit on the walls' mid-lines, so `axial_points` leaves
out each wall's own t²/12 across its thickness: 3 × 10⁻⁵ of EI on this box. The mass keeps
it, which is the 3 × 10⁻⁷ left in the GBT comparison.

## Checks

82 checks.
- W per N against I_p / A on all six sections; on the T-section W per M_Y against the
  closed form with the walls' thickness (within 10⁻⁴) and W per M_X zero by symmetry.
- N, S_X and S_Y per unit force on the I-beam, box and T-section, and W per M_Y zero on the
  doubly symmetric ones.
- Every monomial up to degree 4 of `axial_points` on the box and the solid rectangle.
- The box's whole GBT geometric matrix under unit strain against (E/ρ) times its in-plane
  mass, and its twist row against `geometric_terms`.
- The tube's ovalisation against Brazier for ζ ≤ 1.2 % (2 %), and its stiffness drop
  against 1.5 ζ for ζ from 0.2 to 2 % (3 %).
- The same two on the 2D tube's solid-GBT and spectral mode bases for ζ from 0.2 to 1.2 %
  (2 % and 3 %), and the beam basis' geometric tensor against its geometric stiffness per
  unit force (10⁻⁸ of its largest entry).

## Running

The tube's Brazier curve takes 30 small minimisations over the four mode amplitudes (BFGS);
everything else is a single section analysis.

## References

Brazier, L. G. (1927), On the flexure of thin cylindrical shells and other "thin"
sections, *Proc. R. Soc. Lond. A* 116, 104–114; Hodges, D. H. (2006), *Nonlinear composite
beam theory*, the second-order beam terms; Schardt, R. (1994), Generalized beam theory, and
Silvestre, N. and Camotim, D. (2002), the GBT geometric terms; Trahair, N. S. (1993),
*Flexural-torsional buckling of structures*, the Wagner coefficient.
