# U2 · Tutorial

This tutorial builds a single-cell composite box section from two laminates, reads
its stiffness and centres, checks its plies under a set of section forces, and
checks the section's torsional stiffness against an exact reference beam. Every
number below is what the code prints; the axes and strain order are in [U4].

## 1. The laminates

Walls are laminates of laminate-constitutive-model. Take the T300/5208 card from its
default library and make a ±45/0 skin for the caps and a ±45 laminate for the webs:

```python
import numpy as np
from laminate_constitutive_model import Laminate, create_default_library

card = create_default_library().get("T300/5208")
skin = Laminate.from_angles(card, [45, -45, 0, 0, -45, 45], ply_thickness=0.25e-3)
web = Laminate.from_angles(card, [45, -45, -45, 45], ply_thickness=0.25e-3)
```

## 2. The section

A `ThinWalledSection` is a list of section points on the wall midlines and the walls
joining them. Points are `(X, Y)` in the blade frame B: X flapwise towards the suction
side, Y edgewise towards the trailing edge, Z along the beam. This box is 0.1 m deep
(X) and 0.3 m wide (Y), centred on the origin, with its points anticlockwise seen
from the tip:

```python
from anisotropic_section_model import ThinWalledSection

points = [(0.05, -0.15), (0.05, 0.15), (-0.05, 0.15), (-0.05, -0.15)]
section = ThinWalledSection(points, [
    (0, 1, skin, "suction_cap"),
    (1, 2, web, "te_web"),
    (2, 3, skin, "pressure_cap"),
    (3, 0, web, "le_web"),
])
```

Each wall is `(start, end, laminate, name)`. The laminate's bottom ply is on the
wall's inner side for walls that run anticlockwise. Building the section solves the
coupled section analysis once, so every property below is a lookup.

## 3. Stiffness and centres

```python
section.n_cells                  # 1
section.centroid                 # tension centre (X, Y): (0, 0) to round-off
section.shear_centre             # (0, 0): the box is doubly symmetric
section.EA                       # 7.496e7 N
section.EI_XX, section.EI_YY     # 6.374e5, 1.791e5 N m^2 (edgewise ∫E Y², flapwise ∫E X²)
section.GJ                       # 2.216e5 N m^2
section.EGamma                   # 312.8 N m^4
```

The 6 × 6 Timoshenko stiffness is in BeamDyn's order, strains
`[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]` against forces
`[F_X, F_Y, N, M_X, M_Y, M_Z]` (`axes.STRAINS`, `axes.FORCES`), about a reference
point you choose (the origin by default):

```python
K = section.timoshenko_stiffness()          # or timoshenko_stiffness(reference=(X, Y))
np.diag(K) / 1e6                             # [4.942, 26.43, 74.96, 0.637, 0.179, 0.222]
M = section.mass_matrix()                    # 6 x 6 rigid-section mass, BeamDyn's form
M[0, 0]                                      # 1.76 kg/m
```

This layup is balanced and symmetric in every wall, so the off-diagonal terms are
zero to round-off. Make both caps `[30, 30, 30, 30]` and the extension–twist term
`K[2, 5]` and the shear–bending terms `K[0, 3]` and `K[1, 4]` appear;
[example 09](../../examples/09_composite_box_couplings/) follows the couplings
through every ply angle.

`section.summary()` returns the headline numbers as one dictionary, and
`section.timoshenko_stiffness`, `vlasov_stiffness` (7 × 7, warping as the seventh
strain) and `mass_matrix` are what a beam code or BeamDyn reads ([U3](U3_how_to.md)).

## 4. Ply stresses and failure

`SectionStrength` samples every ply of every wall and evaluates four criteria at each
point. The ply strengths come from the laminate's material cards:

```python
from anisotropic_section_model import SectionStrength

check = SectionStrength.from_thin_walled(section)   # 300 sampling points
result = check.evaluate([0.0, 2e3, 0.0, 5e3, 0.0, 500.0])   # F_X, F_Y, N, M_X, M_Y, M_Z
critical = result.critical()
critical.exposure, critical.criterion, critical.name, critical.ply
# 0.248, 'tsai_wu', 'te_web', 2
```

An exposure is the inverse strength ratio: linear in the load and 1 at failure, so
these forces could grow by a factor of 1 / 0.248 = 4.0 before the first ply fails.
`result.exposure(criterion)` gives every point's exposure and `result.by_wall()` the
largest on each wall, by wall index.

## 5. A reference beam

`TimoshenkoBeam` is an exact prismatic beam for a given 6 × 6. Clamp a 5 m beam of
this section and twist its tip with 1 kN m:

```python
from anisotropic_section_model import TimoshenkoBeam

beam = TimoshenkoBeam(K, length=5.0)
solution = beam.clamp(0.0).add_force(5.0, [0, 0, 0, 0, 0, 1e3]).solve()
np.degrees(solution.node_displacement(5.0)[5])      # 1.293 degrees = T L / GJ_free
```

The clamp holds the warping in the real structure, which a Timoshenko beam cannot
show. `RestrainedTorsionBeam` adds it (Benscoter's theory):

```python
from anisotropic_section_model import RestrainedTorsionBeam

torsion = RestrainedTorsionBeam.from_section(section, length=5.0)
response = torsion.cantilever_tip_torque(1e3)
np.degrees(response.twist[-1])     # 1.288 degrees: the clamp stiffens the beam slightly
response.bimoment[0]               # -17.7 N m^2 at the clamp
```

The restraint dies out over `section.decay_length` (0.08 m), so it changes the tip
twist of a 5 m beam by 0.4 %.

## Where next

- [U3](U3_how_to.md): sections from shell meshes and geometry cuts, solid sections,
  layup derivatives and BeamDyn export.
- [U4](U4_conventions.md): the frames, units, defaults and errors.
- The [worked examples](../../examples/README.md), each of which checks itself
  against closed forms, BECAS, VABS or a shell model.
