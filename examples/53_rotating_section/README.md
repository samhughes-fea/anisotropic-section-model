# 53 · A rotating section

A blade spinning at `Ω` about a rotor axis is analysed in the frame that turns with it.
Linearised about its steady state, three section terms join the stiffness and the mass
([R17](../../docs/r/R17_section_dynamics.md)):

- the geometric stiffness of the prestress, per unit section force
  (`ModeBasis.geometric`), and of the centrifugal load's own stresses at zero section
  force (`ModeBasis.load_geometric`, from [R15](../../docs/r/R15_section_loads.md));
- the spin softening, from the mass split by displacement direction
  (`ModeBasis.mass_blocks`, `spin_softening(omega, axis)`), for any rotor axis;
- the Coriolis matrix (`gyroscopic`), formed the same way, which this example leaves out.

The section is a flat carbon strip, 0.2 × 0.02 m, fibres along the span.

![First flap and lag frequencies against rotor speed: mode basis (solid) and Euler-Bernoulli (dashed)](figures/rotating_section.png)

## What it checks

| Check | Result |
|---|---|
| A shaft spinning about its own axis: a rigid rotation about the spin axis costs no energy | residual 2.5e-16 of the largest term |
| Spun about an axis normal to span and chord: the propeller moment on the twist | `Ω²(∫ρy² − ∫ρz²)` to 6e-15 |
| A 12 m cantilever built from the mode basis: flap Southwell coefficients | 1.1936 and 6.4796, against 1.1933 and 6.4782 for a rotating Euler-Bernoulli beam on the same 6 × 6 |
| Lag Southwell coefficients: the flap ones less 1 | 0.1916 and 5.4513, within 0.4 % of the flap scale |

## How to read the results

- **The section gives the terms, the beam code the span.** The cantilever here is the
  example's own: two-node elements on `[q', q]` with one-point quadrature on the stiffness
  and two points on the mass and the spin softening, as 1d-fem's mode-basis element. The
  axial force `N(x) = mΩ²(L² − x²)/2` comes from the span; ASM gives `geometric[0]` per
  unit `N` and `load_geometric` per `Ω²` at a radius, linear in the radius.
- **The symmetry checks are exact.** A rotation about the spin axis is a rigid motion of
  the spinning body, so the prestress and the spin softening must cancel on it, whatever
  the material. The propeller moment follows from the same equilibrium for a section
  whose stresses do not change along the beam.
- **The lag coefficient is a little lower than Euler-Bernoulli's.** The strip's shear and
  the spin softening of its rotary inertia in the plane of rotation, both missing from an
  Euler-Bernoulli beam, lower it by 0.0017 for the first mode.
- **Southwell coefficients are slopes.** `K = φᵀ K_rot φ / φᵀ M φ` at `Ω = 0`; at speed
  the modes change, so `ω² = ω₀² + KΩ²` is the start of the curve.

Run: `python rotating_section.py` (about 5 s; `--reuse` reads `data/results.json`).
