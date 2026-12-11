# 47 · Thermal and moisture loads

A change of temperature or moisture from the stress-free state makes every ply want to
expand by its free strain: α ΔT + β ΔC in its own axes. laminate-constitutive-model's
`HygrothermalEngine` gives that strain and its wall resultants. A beam sees two things
([R14](../../docs/r/R14_hygrothermal_sections.md)):

- **The free beam strains** ψ_T. These are how a beam free of supports stretches, bends,
  shears and twists. The thermal section forces are F_T = K ψ_T, so the beam law under the
  load is F = K (ψ − ψ_T), and a beam held straight carries −F_T.
- **The residual stresses.** These are the wall forces left in the free beam, and they add
  up to zero section forces. Examples are cure stresses between plies, or a hot wall held
  back by cool ones. A beam never sees them, but the ply check must.

`ThinWalledSection.hygrothermal(load)` gives both. The load can be:
- one LCM `HygrothermalState` for every wall;
- a state per wall, by index or name;
- a `LinearSectionField` over the section;
- a function of the wall and the point.

Each state is uniform or linear through the wall. A cure residual is the change
T_service − T_stress-free. `SaintVenantRecovery.at(..., hygrothermal=)` gives the residual
wall and ply stresses.

![Residual wall forces, cure stresses, free strains against the shell, and a CAS box's end zone](figures/thermal_and_moisture.png)

## The models

| Part | Section | Load | Reference |
|---|---|---|---|
| 1 | Aluminium box 0.4 × 0.2 m, 4 mm walls (α = 23e-6 /K) | 100 K uniform; a field linear over the section; 60 K on the top wall | closed forms, elementary beam theory |
| 1 | Bimetal strip: 1 mm steel under 1.5 mm aluminium | 100 K | Timoshenko (1925) |
| 1 | Box with one 2 mm T300/5208 ply at 30° or −20° in every wall (helical, CUS) | −100 K and 0.5 % moisture | free twist P γ / (2 A) from CLT's free shear strain γ |
| 1 | Box with [0/90]s T300/5208 walls | cure, −150 K | the free CLT plate |
| 2 | 0.4 × 0.2 m T300/5208 box (example 10's spar box), 6 m long, clamped at the root | CUS walls cooled 100 K; [0/90]s walls with the top cap 60 K hot; CUS walls with the top cap 60 K hot and 0.5 % wet | shell-fem, Quad8 FSDT, 48 × 24 elements |
| 3 | The same box with CAS walls (caps [θ]₄, webs [±θ]₂) | cooled 100 K, box 3 to 20 m long | shell-fem |

The shell's free strains are measured between 45 % and 70 % of the span. The stretch and
curvatures come from a plane fitted to the axial displacements of each section. The twist
is the mean of two rotation rates: the caps' and the webs'. Their difference measures
how much the section distorts.

## Results

**1. Closed forms.** Every closed form is matched to round-off:
- the uniform and linear fields give their elementary strains and no stress at all;
- one hot wall gives N_T = E α ΔT A and M_T = E α ΔT A z;
- the bimetal strip's curvature is Timoshenko's to 1e-12;
- the cure stresses in the cross-ply box are the free CLT plate's (σ₁₁ = −31.9 MPa,
  σ₂₂ = +31.9 MPa in every ply).

The bimetal strip's ply stresses are those of a plate free in both directions,
E / (1 − ν) (ε − α ΔT). The wall's hoop is free, so the strip also curls across its width.
The helical box twists by P γ / (2 A) to 2e-4. That gap is real: each wall's own twisting
stiffness (κ_xs = −2φ) holds the twist back, by about (t / b)².

**2. The shell model.** For the CUS and cross-ply boxes the thin-walled free strains match
the shell to 0.03 % or better. The residual axial wall force round the section of the hot
cross-ply box matches to 0.02 % of its peak (25 kN/m at the hot cap's corners).

On the CUS box with a hot, wet cap the two models differ by 0.8 % of the peak. On the
uniformly cooled CUS box the shell has small corner forces of 0.8 % of the free
resultant, where the thin-walled section has none.

**3. A long end zone.** The CAS box's webs are antisymmetric angle-ply walls, so under a
temperature change they carry a thermal twisting moment and want to twist. The caps do
not. Near the clamp, which holds the section square, the section distorts:
- at mid-span of a 3 m box the caps and webs rotate 25 times the beam's twist rate, in
  opposite directions;
- their mean, the beam's twist, is within 3 %.

The distortion dies away slowly: to 8 times the twist at 6 m, and to less than half of it
at 20 m. At 20 m the stretch, curvature and twist are within 0.6 %, 3.5 % and 2.4 % of
the thin-walled section's.

A beam with a rigid section has no distortion, so for walls with thermal twisting moments
the beam strains hold only well away from a clamp or a rib. The distortion is a GBT mode;
thermal loads on such modes are part of the generalised section model
([D9](../../docs/d/D9_roadmap.md)).

## Running

```bash
python examples/47_thermal_and_moisture/thermal_and_moisture.py           # about 90 s (shell models)
python examples/47_thermal_and_moisture/thermal_and_moisture.py --reuse   # from data/results.json
```
