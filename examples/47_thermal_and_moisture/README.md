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

`ThinWalledSection.hygrothermal(load)` gives both, and so does
`SolidSection.hygrothermal(load)` on a 2D mesh, with the plies resolved through the
thickness (part 4). The load can be:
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
| 4 | Part 1's bimetal strip, cross-ply and 30° helical boxes, meshed in 2D (`SectionMesh.from_thin_walled`, a row of elements per ply) | as part 1 | Timoshenko, the thin-walled section |
| 4 | [0/90]s T300/5208 strip, 20 mm wide, 1 mm thick, meshed 40 × 2 and 80 × 4 per ply | cure, −150 K | CLT; equilibrium of the free-edge stresses |
| 5 | Thick [0/90/0/90]s T300/5208 wall, 8 plies of 0.5 mm, as a 0.1 m strip and as part 1's box (meshed in 2D with two rows per ply) | cure from the gel state: −150 K with a parabolic exotherm of 40 K at the middle of the wall, and a transverse chemical shrinkage ε*₂₂ = ε*₃₃ = −2e-3 per ply (LCM `ThroughThicknessProfile`) | CLT ply by ply; the thin-walled section |
| 5 | Homogeneous T300/5208 rectangle with fibres at 30°, expansion with a shear term α₁₂ = 4e-6 /K | −150 K and the same shrinkage (LCM `PlyProfile`) | compatible: no stress |
| 6 | Part 4's bimetal strip, 6 × 1 elements, its whole spectrum | 100 K | the exact end condition |
| 6 | Part 3's CAS box meshed in 2D (8 elements a wall, a row per ply), clamped root and free tip from its 24 slowest decaying modes each | cooled 100 K, box 3 to 20 m long | shell-fem (part 3) |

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

**4. The section meshed in 2D.** The bimetal strip's curvature is Timoshenko's to 4e-13,
with the plate stresses at its centre. The cross-ply box meshed ply by ply has the
thin-walled stretch to 1e-5. The helical box is within 1.3 % on the stretch and 0.9 % on
the twist (16 elements a wall; the corners overlap, and 32 × 2 elements bring it to 0.8 %).

The [0/90]s strip cooled from cure shows what the walls cannot. Away from the edges the
0° ply's transverse stress σ_yy is CLT's (31.90 MPa) to 1e-4. Its axial stress is 0.9 %
low, because a strip only ten times as wide as it is thick stretches a little less than an
infinite plate. At the free edges the plies' transverse forces must go to zero, so the
0/90 interface carries shear and peeling stress within about five ply thicknesses of the
edge. The shear from the centre to the edge adds up to the ply's transverse force to
1.8 %. The peeling stress has no resultant across the width (1e-3), and its peak is
singular: 18 MPa on the coarse mesh, 25 MPa on the fine one.

**5. General free strains.** A wall's state need not be uniform or linear through the
thickness, and need not be a temperature at all. Here a thick wall gels hotter in its
middle (an exotherm), so it cools further there, and its plies shrink across the fibres as
the resin cures. Each ply's free strain is then a quadratic in its thickness coordinate
plus an eigenstrain. A strip of the wall, free to stretch and curl, has CLT's mid-surface
strains and ply stresses to round-off (5e-16), ply by ply through the thickness. The box
meshed through the plies has the thin walls' stretch to 2e-5. A profile written from a
linear state gives the state's results exactly. A homogeneous section whose expansion has
a shear term (fibres at 30°, α₁₂ ≠ 0) is compatible: it stretches and shears as a free
beam (ψ_T is the uniform strain's ε_xx, γ_xy, γ_xz) with no stress.

**6. End zones from the spectrum.** Far from its ends a beam under a uniform change is the
free beam of parts 1 to 5. At an end the section's decaying solutions restore the end
condition. The bimetal strip has exactly n − 6 of them (153 for 159 unknowns), and with all
of them a free end is traction free to 1e-10 and a clamped end holds every node to 1e-14.

On the CAS box the clamp and the free tip excite the section's slowest decaying mode, a
distortion with λ = −0.668 ± 0.647i /m: it falls by e in 1.5 m and turns over a 9.7 m
wavelength. That is part 3's long end zone. Built from the 24 slowest modes at each end,
the caps' and webs' rotation rates at mid-span follow the shell from 3 m to 20 m: their
difference is within 3 %, 5 %, 0.8 % and 4 %, sign change at 12 m included. The webs and
caps there turn the opposite way to a 3 m box's, because the distortion oscillates.

The rates themselves are offset by the free twist, which the 2D mesh puts at 2.5e-5 rad/m
against the thin walls' 3.7e-5 and the shell's 3.65e-5. The twist is the small difference
of the two caps' thermal torques (each about 150 times larger), and the solid corners move
each by 0.3 %. The mesh is converged (8 to 32 elements a wall): it is the corner model,
not the end zone.

A beam with a rigid section has no distortion, so for walls with thermal twisting moments
the beam strains hold only well away from a clamp or a rib. The distortion is the section's slowest
decaying mode (part 6), and a beam on a mode basis takes the load through
`solid_mode_basis(loads=)` ([D9](../../docs/d/D9_roadmap.md)).

## Running

```bash
python examples/47_thermal_and_moisture/thermal_and_moisture.py           # about 3 minutes (shell models, end zones)
python examples/47_thermal_and_moisture/thermal_and_moisture.py --reuse   # from data/results.json
```
