# U9 · How-to guides: thin-walled sections and shear-deformable walls

[U3](U3_how_to.md) builds a thin-walled section and reads its stiffness, its strength and its
derivatives. These recipes take the same walls further: onto curved, twisted and tapered beams,
under heat and distributed loads, into distortion, and onto walls that shear through their
thickness. The first recipe says which of the package's three section models to pick. Each recipe says what to call and how to
read the answer; the theory is in the [R manual](../r/index.md) page it names, and how closely
the models agree is in the [V manual](../v/index.md) and [U7](U7_limitations.md).

The recipes share the box of the [tutorial](U2_tutorial.md):

```python
import numpy as np
from laminate_constitutive_model import HygrothermalState, Laminate, create_default_library
from anisotropic_section_model import *
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid import *
from anisotropic_section_model.thin_walled import *

card = create_default_library().get("T300/5208")
skin = Laminate.from_angles(card, [45, -45, 0, 0, -45, 45], ply_thickness=0.25e-3)
web = Laminate.from_angles(card, [45, -45, -45, 45], ply_thickness=0.25e-3)
points = [(0.05, -0.15), (0.05, 0.15), (-0.05, 0.15), (-0.05, -0.15)]
section = ThinWalledSection(points, [(0, 1, skin, "suction_cap"), (1, 2, web, "te_web"),
                                     (2, 3, skin, "pressure_cap"), (3, 0, web, "le_web")])
geometry, laminates = section.geometry, section.analysis.laminates   # for the engine
```

`ThinWalledSection` works in the public frame B, `(X, Y)`; the classes of `thin_walled` and `solid`
work in the engine frame, whose section axes `(y, z)` are B's `(Y, X)`.
[U8](U8_solid_how_to.md#know-which-axes-a-call-takes) lists which call takes which. The one exception is
the same in both engines: `initial_curvature` is always in B.

## Choose a section model

Three models solve the same section. All three give the coupled 6 × 6, the mass and the ply
stresses, and hand them to a beam code through the same section contract.

| | `ThinWalledSection` | `solid.WallMesh` | `SolidSection` on a 2D mesh |
|---|---|---|---|
| Walls | thin plates that do not shear through their thickness | plates that do | every ply meshed |
| Theory | [R2](../r/R2_coupled_thin_walled.md) sections 3.1 to 3.11 | R2 sections 3.12 to 3.21 | [R3](../r/R3_solid_section.md) |
| Input | points and laminates | the same points and laminates | a mesh |
| Curved, twisted beam | 6 × 6, centres, mass | everything | everything but solid GBT |
| Tapered beam | the coupling, added with `with_taper` | solved | solved |
| Thermal and moisture loads | straight beams | all beams | all beams |
| Loads along the beam, end effects, frequencies, damping | no | yes | yes |
| Distortion for a beam code | GBT modes | decaying modes | decaying modes or solid GBT |
| Stress concentrations at corners, free edges and ply drops | no | no | yes |

Start with `ThinWalledSection`: it is the quickest and the one to use in a design loop on thin, solid
laminates. Move to `WallMesh` for sandwich walls, or for an output that the first
column does not have. Move to the 2D mesh for thick walls, for the shape of the stress through the wall at a corner, and
to check either of the others. [U7](U7_limitations.md#limitations) gives the limits of thickness, curvature
and layup to choose by.

To see what the choice costs on your own section, solve it with two models and compare:

```python
thin = section.analysis                                                     # thin plates
walls = SolidSectionAnalysis(WallMesh.from_thin_walled(geometry, laminates))    # walls that shear
solid = SolidSectionAnalysis(SectionMesh.from_thin_walled(geometry, laminates))    # every ply meshed
for name, model in (("thin", thin), ("walls", walls)):
    print(name, np.diag(model.stiffness) / np.diag(solid.stiffness) - 1.0)      # N, V_y, V_z, T, M_y, M_z
```

`compare_analyses(solid, thin)` gives the same comparison as a table of named terms.

## Choose what a thin-walled section does in its own plane

A section under load moves in its own plane: its walls contract and bend round.
`wall_bending=` says whether they push against each other as they do
([R2](../r/R2_coupled_thin_walled.md) sections 3.1 and 3.10):

```python
rigid = ThinWalledSection(points, section.walls, wall_bending="restrained")
```

| `wall_bending` | The section |
|---|---|
| `"deformable"` (default) | moves in its plane as a frame of its walls |
| `"restrained"` | keeps its shape, and no wall curves round |
| `"free"` | keeps its shape, and each wall curves as if it were alone |

Keep the default, unless you compare with textbook shear flow, which is `"restrained"`. The engine class
`ThinWalledSectionAnalysis` calls the option `hoop=`.

Where a web stands on a thick cap, the section points put part of the web inside the cap. Where a thick skin is drawn on its
outside, its laminates do not meet at the corners, and the section is a few per cent too soft in torsion ([U7](U7_limitations.md)). With
`junctions="faces"` each wall ends where its own material does (R2 section 3.11):

```python
faces = ThinWalledSectionAnalysis(geometry, laminates, junctions="faces")
wall_ends(geometry, laminates)            # {wall: (start, end)}; `clear` is the length inside the wall it meets
```

**If it warns that it leaves the walls at some section points running to the point**, a wall there would keep less than a
fifth of its length, or turns by more than 30° close to the joint. Those points are solved as with `"points"`, and
all others end at faces. Like the default, that counts the material inside the other
walls twice. The warning names the first eight points; `trimmed_walls(geometry, laminates).left` has them all. For each:

- **A web drawn in pieces with a sliver of another laminate at its foot.** Only pieces of one `laminate_id` that run the same way
  count as one wall. Give the sliver the web's laminate and draw it from the same end, and the web has room.
- **A wall that bends sharply beside the joint.** Draw the bend where the corner is, or with a larger radius, if that is the real shape.
- **Walls that really are too thick for the space**, such as a short web between thick caps. Redrawing does not help. Solve the section
  as a 2D mesh (`SectionMesh.from_thin_walled`, or from the geometry) at least once, and use that where the difference
  matters. The mesher has a warning of its own where it cannot stand a wall on a face either; then mesh the real geometry.

If the points are few and the walls there are thin or short, little is counted twice and the warning can be accepted: compare the mass with
that of the real section to see how much.

## Solve a thin-walled section on a curved or twisted beam

Give the local curvatures about X and Y and the pretwist rate about +Z, in 1/m. They enter the solve,
so the walls may warp and move in the plane in response ([R12](../r/R12_initial_curvature.md)
section 8):

```python
rate = (0.0, 0.0, np.radians(1.0))                                          # 1 deg/m about +Z
twisted = ThinWalledSectionAnalysis(geometry, laminates, initial_curvature=rate)
twisted.stiffness, twisted.shear_centre, twisted.mass_properties             # engine frame
sa_twisted = SectionAnalysis.from_thin_walled(twisted)                      # the same in B, for a beam code
```

On a closed cell with off-axis plies use the 2D section, or `WallMesh` with `corners="straining"`, instead: the rigid corners here make the
extension–twist coupling up to 45 % too small ([R12](../r/R12_initial_curvature.md) section 8).
Do not call `with_pretwist` on it afterwards: that adds the twist a second time. Wall strains, ply
stresses and thermal loads on a curved beam need [walls that shear](#give-the-walls-their-shear-through-the-thickness)
or a 2D mesh.

## Add a taper to a thin-walled section

On a tapered beam the walls lean towards each other, so an axial force or a bending moment also makes a shear
force ([R9](../r/R9_pretwist_taper.md)). For a blade from the geometry kernel,
`section_taper_from_geometry` works the coupling out from the cuts on either side of a station, and
`with_taper` adds it. `blade` is a `BladeGeometry`, and `bind` gives each wall its `WallLaminate`, as in
[U3](U3_how_to.md#on-the-geometry-kernels-own-solid-mesh):

```python
taper = section_taper_from_geometry(blade, 1.0, bind, step=0.05)
cut = thin_walled_from_cut(blade.section_at(1.0), bind)
sa = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(cut.section, cut.laminates)).with_taper(taper)
```

`with_taper` keeps the section's shape. If the tapered section also distorts, use
[GBT on neighbouring cuts](#follow-distortion-on-a-section-that-changes-along-the-beam) or a tapered `WallMesh`.

## Find thermal and residual stresses in the walls

The load is the change from the stress-free state, the service temperature less the cure
temperature for a cure residual ([R14](../r/R14_hygrothermal_sections.md)). The plies' expansion
coefficients come from their material cards:

```python
cooling = section.hygrothermal(HygrothermalState(delta_temperature=-100.0))
cooling.free_strains                       # B: the strains of a beam left free
cooling.forces                             # the thermal forces: F = K @ (strains - free_strains) = K @ strains - forces

heated_cap = section.hygrothermal({"suction_cap": HygrothermalState(delta_temperature=40.0)})   # one wall only
sun = section.hygrothermal(LinearSectionField(delta_temperature=20.0,                  # at the origin
                                              temperature_gradient=(100.0, 0.0)))     # K/m along X and Y
```

`cooling.response` has the walls' residual stresses. To check strength under heat and section forces together, name the load
when the check is built and give its amplitude when it is evaluated:

```python
check = SectionStrength.from_thin_walled(section, loads={"cure": HygrothermalState(delta_temperature=-100.0)})
forces = np.array([2.0e3, 0.0, 5.0e3, 0.0, 1.0e3, 200.0])          # [F_X, F_Y, N, M_X, M_Y, M_Z] in B
check.evaluate(forces, loads={"cure": 1.0}).critical()
```

## Put fluid pressure on the walls

A number is a pressure round the outside of the section. It bends the walls between their joints and stretches them round the
section ([R2](../r/R2_coupled_thin_walled.md) section 3.22):

```python
water = section.pressure(5.0e2)                      # Pa, pushing inward all round
water.resultant                                      # B: load per unit length, zero for an even pressure
water.strain_offset                                  # B: the beam's strains with no section force
uneven = section.pressure({"pressure_cap": 6.0e2, "suction_cap": lambda X, Y: 3.0e2 * (1.0 - Y)})
```

With a mapping, each pressure is positive along its wall's `normal` and net of both sides. The strains of a wall, in the order
`eps_xx, eps_ss, gamma_xs, kappa_xx, kappa_ss, kappa_xs`, are `water.response.law_strains_at(wall, s)`: the second and fifth are the hoop strain
and the hoop curvature. To check the plies under pressure and section forces together:

```python
check = SectionStrength.from_thin_walled(section, loads={"water": water})
check.evaluate(forces, loads={"water": 1.0}).critical()
```

**The thrust on a closed end is yours to add.** The pressure on a blade's tip is part of the axial force and moments, and the response leaves it out.
`axes.from_engine(end_thrust(section.geometry, 5.0e2))` (`from anisotropic_section_model import axes`) gives it for a cut whose whole outboard end is closed.

**Cells full of foam** bend their walls far less, so say so where they are: hollow cells overstate the stresses, on a glass box with 8 mm
skins and foam of 60 MPa by ten times.

```python
foam = SolidMaterial.isotropic(E=60e6, nu=0.3, rho=100.0)      # from anisotropic_section_model.solid
section.pressure(5.0e2, fill=foam)                             # every closed cell
section.pressure(5.0e2, fill={(0.0, 0.3): foam})               # only the cell round this point (X, Y)
```

The fill acts in the pressure response only: the stiffness, the mass and the section forces' stresses stay those of the walls. Within a joint
the walls read the strains at its face, where they bend most ([R2](../r/R2_coupled_thin_walled.md) section 6 says how close they come). The strength check
is of the walls' plies. **Check the foam yourself**, from its stresses on the faces of the walls:

```python
for cell in section.pressure(5.0e2, fill=foam).response.fill_stresses():
    clear = cell.to_corner > 0.004                             # half a skin's thickness: the corners are sharp notches
    crushing, shear = cell.traction()                          # on the bond, tension positive; cell.stress has all six
    print(crushing[clear].min(), shear[clear].max())
```

They are the pressure's alone. Section forces add `E_foam` times their axial strain along the beam. The largest shear is up to 11 % low.

**The foam also carries shear** under section forces, and the walls do not know it (D6 TW-019). Add it as walls of foam from skin to skin, each as thick as
they are apart, so that together they fill the cell:

```python
from laminate_constitutive_model import Laminate, Ply
strips = [Wall(lower, upper, Laminate([Ply(FOAM_CARD, spacing, 0.0)]), f"foam {lower}") for lower, upper in pairs]   # section points above each other
filled = ThinWalledSection(section.points, [*section.walls, *strips])
check = SectionStrength.from_thin_walled(filled)       # for the section forces; leave the strips out of the result
```

On a made-up aerofoil with strips 30 to 60 mm apart the exposures of skins and webs are then within 6 % of the 2D section's, but for webs that carry next to nothing. Take pressure on the section
without strips (`fill=`), or the foam counts twice.

For stresses inside a corner or at a web's foot, and for the beam strains of
unbalanced off-axis walls under pressure, use a 2D mesh and `SectionLoads`.

## Check the plies of a tapered section

Where the section shrinks along the beam, its sloping walls carry a part of the shear force and the torque, and the shear flows change
([R9](../r/R9_pretwist_taper.md) section 3.10). Give the check the slopes of the section's points, from the sections either side of it:

```python
taper = inboard.taper_to(outboard, 0.5)              # two ThinWalledSections with the same walls and plies, 0.5 m apart
check = SectionStrength.from_thin_walled(section, **taper, loads={"water": water})
check.evaluate(forces, loads={"water": 1.0}).critical()
```

`taper_to` gives `slopes`, how the points move, and `ply_slopes`, how the laminates get thinner or thicker. A cap that thins sheds axial force into the webs: on a made-up
box with 30 mm carbon caps that lose 2 mm per metre the webs carry 11 % more shear for it under a load 10 m outboard and 21 % more under one 20 m outboard. `slopes_to` gives the points' slopes alone, and warns where the laminates differ. Where a ply ends
between the two sections, take both on the same side of its end.

The forces are the beam's own, about the same axes: do not take the walls' share off them first. Give all sections in the same fixed axes: on a pretwisted
blade the slopes then hold the pretwist, which belongs in the stresses. A stiffness solved with `taper_rates` would count it twice where the beam has its own
pretwist term (`with_pretwist`): turn the neighbours back to the section's axes for that. Ply angles are measured from the lines that the points follow. This
changes the stresses only: the taper's part of the section's stiffness is `with_taper` or a section solved with `taper_rates`.

**Webs that stand in thick caps** carry more shear than the default walls say: 3 to 12 % more on a box 0.25 m deep with 50 mm caps. End the walls at
faces for the check. The analysis' axes are the engine's, `(y, z) = (Y, X)`:

```python
from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis
faces = ThinWalledSectionAnalysis(section.geometry, section.analysis.laminates, junctions="faces")
check = SectionStrength.from_thin_walled(faces, slopes={p: (dY, dX) for p, (dX, dY) in taper["slopes"].items()}, ply_slopes=taper["ply_slopes"])
```

## Give a beam code the section's distortion

A closed section under a torque or a load on one wall also changes shape, and that change of shape travels along the
beam. GBT carries it as extra unknowns of the beam element ([R5](../r/R5_gbt.md) sections 3.1 to 3.4):

```python
sa = SectionAnalysis.from_thin_walled(section.analysis, gbt_modes=2, gbt_shear_modes=1)
sa.gbt_stiffness.shape
```

`gbt_modes` counts the distortional modes and `gbt_shear_modes` the extra shear-lag ones.
[U3](U3_how_to.md#follow-restrained-torsion-and-distortion) solves a whole prismatic beam with them.
A sandwich wall bends round mostly by shearing its core: give it
`gbt_wall_theory="mindlin"` (R5 section 3.5), which leaves the 6 × 6 as it is.

The other route is a mode basis: the section's own decaying modes, solved on walls that shear
(R2 section 3.12):

```python
sa = SectionAnalysis.from_thin_walled(section.analysis, mode_basis="spectral", mode_basis_modes=4)
sa.mode_basis.stiffness.shape
```

| Use | When |
|---|---|
| `gbt_modes=` | 1d-fem's GBT element; thin walls on a straight beam; comparison with published GBT |
| `mode_basis="spectral"` | sandwich walls, curved or twisted beams, or end effects that must decay at the section's own rate |

With `mode_basis=` the whole section is solved again on walls that shear, so its 6 × 6 can differ a little from
`section.analysis.stiffness`.

## Follow distortion on a section that changes along the beam

When a section changes shape along the beam, bending, shear and torsion themselves drive the distortion.
GBT then needs the section at five stations around the one you want
([R5](../r/R5_gbt.md) section 3.12). Cuts of a blade have their points in different places, so put them on the same walls first:

```python
z, step = 1.0, 0.25                                      # take step as half the element's length
cuts = [thin_walled_from_cut(blade.section_at(z + k * step), bind) for k in (-2, -1, 0, 1, 2)]
same = matched_sections(cuts, n_around=40)
stations = [ThinWalledSectionAnalysis(s.section, s.laminates) for s in same]
sa = SectionAnalysis.from_thin_walled(stations[2], gbt_modes=2,
                                      gbt_neighbours=[stations[i] for i in (0, 1, 3, 4)], gbt_step=step)
sa.tapered                                               # True: the 6 x 6 has the taper's coupling too
```

A section that keeps its shape takes `gbt=True` in place of `gbt_modes`. An open one needs its neighbours then too, since its warping changes along the beam.
All five stations must use the same fixed section axes. At the end of a beam repeat the end station. The coupling of the taper is in the result, so
`with_taper` refuses it.

## Give the walls their shear through the thickness

`WallMesh.from_thin_walled` takes the same points and laminates and gives a section whose walls shear, which is what
makes a sandwich wall soft. It goes to the solid engine's solver in place of a 2D mesh
([R2](../r/R2_coupled_thin_walled.md) section 3.12):

```python
mesh = WallMesh.from_thin_walled(geometry, laminates)
an = SolidSectionAnalysis(mesh)
SolidSection(mesh).timoshenko_stiffness()                 # the same, in B
SectionAnalysis.from_solid(an)                            # the same, for a beam code
```

Each wall is one element of fourth order. Give `elements_along=2` or more where a wall
meets many others or carries a load that varies along it, and repeat with twice as many to see that the answer has settled.
Do not use `order=2` with one element per wall: it locks, and a warning says so.

Four options say what happens where walls meet and along them:

| Option | Default | Use the other value when |
|---|---|---|
| `corners=` | `"rigid"`: the angle between two walls stays | `"straining"` for pressure on off-axis plies, for spring-in under temperature, for ±45° webs, and for sandwich webs with their face laminate on one side of the core (R2 sections 3.13 and 3.17, D6 SM-040) |
| `junctions=` | `"points"`: walls run to their section points | `"faces"` for webs on thick caps (R2 section 3.16) |
| `curves={wall: points}` | straight walls | a wall is curved and you know points on it (R2 section 3.14) |
| `ramps={wall: laminate}` | one laminate along a wall | the plies thicken along the wall; give the laminate at its end (R2 section 3.18) |

```python
strained = WallMesh.from_thin_walled(geometry, laminates, corners="straining")

first = geometry.walls[0]                                 # the suction cap, from (y, z) = (-0.15, 0.05) on
crowned = WallMesh.from_thin_walled(geometry, laminates, elements_along=2,
                                    curves={first.wall_id: [(-0.075, 0.058), (0.0, 0.061), (0.075, 0.058)]})

thicker = WallLaminate.from_laminate(Laminate.from_angles(card, [45, -45, 0, 0, -45, 45], ply_thickness=0.35e-3))
ramped = WallMesh.from_thin_walled(geometry, laminates, elements_along=2, ramps={first.wall_id: thicker})
```

What each option is worth, and what the walls still leave out, is in
[R2](../r/R2_coupled_thin_walled.md) section 6 and [example 64](../../examples/64_corner_boxes/).

## Use the solid engine's recipes on walls

A `WallMesh` is a mesh, so the recipes of [U8](U8_solid_how_to.md) work with it. Build it as above, then call the same functions:

```python
cool = HygrothermalState(delta_temperature=-100.0)
curved = SolidSectionAnalysis(mesh, initial_curvature=rate)                      # curved and twisted beams
curved.hygrothermal(cool).free_strains                                           # heat, on any of them

pressure = SectionLoad.pressure(mesh, 1.0e4)                                     # loads along the beam
SectionLoads(an).response(pressure).strain_offset

spectrum = SectionSpectrum(an, n_modes=4)                                        # how far an end effect reaches
[m.decay_length for m in spectrum.modes]
spectrum.cut_on_frequencies(2) / (2.0 * np.pi)                                   # Hz

check = SectionStrength.from_solid(an, SectionStrength.ply_strengths(section),
                                   loads={"cure": cool, "pressure": pressure})   # ply strength
check.evaluate(forces, loads={"cure": 1.0, "pressure": 1.0}).critical()

basis = SectionAnalysis.from_solid(an, mode_basis="spectral", mode_basis_modes=4).mode_basis
```

| Recipe in U8 | On a `WallMesh` |
|---|---|
| [Orient the plies](U8_solid_how_to.md#orient-the-plies) | `with_tilt`, `with_helical_fibres`, `angle_rates=` and general materials work the same way (R2 section 3.19) |
| [Find the frequency range](U8_solid_how_to.md#find-the-frequency-range-of-a-beam-model) | works, with spin and prestress too; take four elements along each wall for a prestress by a torque (R2 section 3.21) |
| [Get the damping matrix](U8_solid_how_to.md#get-the-damping-matrix) | `an.damping_matrix` (R2 section 3.19) |
| `mode_basis="solid_gbt"` | refused with a `NotImplementedError`: use `"spectral"` |
| Free edges, corners, ply drops | not available: these need the plies meshed |

## Taper walls that shear

Give the rate at which each section point moves along the beam, in the engine's `(y, z)`, and
how fast each laminate thickens relative to its thickness ([R2](../r/R2_coupled_thin_walled.md) sections 3.15 and 3.20):

```python
moves = {i: (0.0, -0.05 * z) for i, (y, z) in geometry.points.items()}           # depth falls by 5 % per metre
rates = mesh.taper_rates(moves, thickness_rates={0: -0.02})                      # and the skins thin by 2 % per metre
tapered = SolidSectionAnalysis(mesh, taper_rates=rates, wall_rates=mesh.wall_rates(rates))
tapered.hygrothermal(cool).free_strains
```

`wall_rates=` turns the plies with their walls, as laid-up plies do; without it they keep their directions in
the section. A tapered section needs straight walls and `junctions="points"`, and cannot carry decaying modes in a mode basis yet.

## Differentiate walls with respect to the layup

Both kinds of wall have exact derivatives in the ply angles and thicknesses, through the parameters of
[U3](U3_how_to.md#take-layup-derivatives) ([R8](../r/R8_layup_derivatives.md) sections 3.17 to 3.21):

```python
p = LayupParameter(laminate_id=0, ply=0, kind="angle")            # the skin's innermost ply, per degree
section_derivative(section.analysis, p).stiffness                 # thin plates
section_derivative(twisted, p).stiffness                          # on a twisted beam

modes = CrossSectionModes(section.analysis)                       # the GBT matrices: stiffness, mass, geometric
dK, dM, dG = gbt_section_derivative(modes, section_derivative(modes.analysis, p), n_modes=2)

d = solid_section_derivative(an, p, mode_basis="spectral", mode_basis_modes=4,
                             hygrothermal={"cure": cool})         # walls that shear
d.stiffness
```

`gbt_section_derivative` warns where the ply's turn breaks a symmetry of the layup and brings a new warping field, as in balanced laminates (D6 GB-027). Then take the mean of the beam's derivatives with the ply 0.1° to either side.

Check a derivative against a finite difference once on your own section: change the ply, build the section again and
compare.
