# 50 · Lateral loads and body forces on the section

A 6 × 6 is built from the central (Saint-Venant) solutions, whose section forces are
constant along the beam (or linear, for the shears). A beam loaded along its length by skin
pressure, its own weight or centrifugal force has more: the transverse stress a pressure
puts through a wall, the Poisson strain it leaves along the beam, a tube's extension under
internal pressure. These are Giavotto's load-dependent solutions. `solid.SectionLoads`
solves them on the section's 2D mesh ([R15](../../docs/r/R15_section_loads.md)), and
`SectionLoad` builds the loads:

- `pressure(mesh, p, where=)`: pressure on the outline, or on the part `where(y, z)` picks;
- `body_force(mesh, b, rate=)`: any body force, with its change along the beam;
- `gravity(mesh, g)`: self-weight from each material's density;
- `centrifugal(mesh, omega, axis, radius=)`: rotation about a rotor axis, whose axial part
  grows along the beam.

At the section where the section forces are zero, `SectionLoads.response(load)` gives:
- the 3D stresses;
- the section's displacement;
- the beam strain offset `psi_f`, with `psi = S F + psi_f`;
- `F′ = −r`, beam equilibrium, as a check.

![σ_x and σ_y of a strip under a uniform edge load against Timoshenko and Goodier; the hoop stress of a tube under internal pressure against Lamé; a carbon box's section under suction on its upper skin](figures/section_loads.png)

## What it checks

| Part | Section | Reference | Result |
|---|---|---|---|
| 1 | aluminium tube a = 80, b = 100 mm, internal pressure | Lamé, open ends | axial strain −2νA/E to 1e-14; stresses within 0.42 % of p on 64 × 4 Q8, falling with the mesh |
| 2 | steel strip 200 × 2 mm, load q on one edge | Timoshenko & Goodier §22 (plane stress) | σ_x correction to 1e-4 q and σ_y to 3e-4 q; axial strain νq/2E and the curvature offset to 1e-7 |
| 3 | aluminium cylinder a = 50, b = 100 mm, spinning at 300 rad/s about its own axis | plane strain with free ends | axial strain −νρΩ²(a² + b²)/2E to 3e-7; stresses within 0.27 % of the peak |
| 4 | carbon [45/−45]s box 0.4 × 0.2 m: 2 kPa suction on the upper skin; edgewise self-weight; centrifugal at 50 m, 0.8 rad/s | beam equilibrium; mesh convergence | F′ = −r to 1e-7; strain offsets converge within 2 % from 16 to 32 elements per wall |

## How to read the results

- **The strip and the tube** are exact checks: the section solution is the elasticity
  solution, to discretisation error.
- **Strain offsets are small for a slender beam.** On the box the suction's offsets equal
  the strains of a 14 N·m moment and a 5 N·m torque, against 40 kN·m at the root of a
  10 m span under the same load. What the load-dependent solution adds is local: the
  skins bend as a ring frame (right panel), and the stresses through each wall are what a
  ply check near a load needs.
- **Twist from suction.** The [45/−45]s box also twists slightly under the suction
  (−2.4e-6 rad/m), through the anisotropy of its walls.

The sections are straight and prismatic. A curved, twisted or tapered section is refused
for now (P6). Loads may be uniform or linear along the beam.

## Running

```bash
python examples/50_section_loads/section_loads.py           # about 35 s
python examples/50_section_loads/section_loads.py --reuse   # re-check from data/results.json
```

15 checks.
