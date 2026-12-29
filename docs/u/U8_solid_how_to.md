# U8 · How-to guides: the solid section

Recipes for what the solid (2D finite-element) engine does beyond the 6 × 6 of
[U3](U3_how_to.md#use-a-solid-2d-finite-element-section): sections on curved, twisted and
tapered beams, thermal and distributed loads, end effects, mode bases, frequencies,
damping, corners and ply drops, and their layup derivatives. Each recipe says what to call
and how to read the answer; the theory is in the [R manual](../r/index.md) page it names.

The recipes share this set-up, the box of the [tutorial](U2_tutorial.md) meshed in 2D:

```python
import numpy as np
from laminate_constitutive_model import Laminate, create_default_library
from anisotropic_section_model import *
from anisotropic_section_model.solid import *

card = create_default_library().get("T300/5208")
skin = Laminate.from_angles(card, [45, -45, 0, 0, -45, 45], ply_thickness=0.25e-3)
web = Laminate.from_angles(card, [45, -45, -45, 45], ply_thickness=0.25e-3)
points = [(0.05, -0.15), (0.05, 0.15), (-0.05, 0.15), (-0.05, -0.15)]
section = ThinWalledSection(points, [(0, 1, skin, "suction_cap"), (1, 2, web, "te_web"),
                                     (2, 3, skin, "pressure_cap"), (3, 0, web, "le_web")])
mesh = SectionMesh.from_thin_walled(section.geometry, section.analysis.laminates)
solid = SolidSection(mesh)            # the public class, in frame B
an = solid.analysis                   # the engine, a SolidSectionAnalysis
```

Walls that are thin but shear through their thickness, such as sandwich panels, can go to the
same engine without a 2D mesh, as `WallMesh.from_thin_walled(section.geometry, section.analysis.laminates)`.
Its options for corners, web joints and wall ends (`corners=`, `junctions=`), and what it does not
do yet, are in [U7](U7_limitations.md#limitations).

## Know which axes a call takes

`SolidSection`, `SectionStrength` and `SectionAnalysis` work in the public frame B
([U4](U4_conventions.md)). The classes of the `solid` subpackage work in the engine frame:
beam axis x, section axes `(y, z)`, which are B's `(Y, X)`, and forces
`axes.ENGINE_FORCES`. Convert at the boundary:

```python
F_B = np.array([2.0e3, 0.0, 5.0e3, 0.0, 1.0e3, 200.0])   # [F_X, F_Y, N, M_X, M_Y, M_Z]
F = axes.to_engine(F_B)                                  # the same forces for the engine
```

| Input | Frame |
|---|---|
| `initial_curvature` `(k_X, k_Y, k_Z)`, everywhere | B |
| `SolidSection(node_rates=, node_accelerations=)` | B, `(X, Y)` per node |
| `SolidSectionAnalysis(taper_rates=, taper_accelerations=)` | the mesh's `(y, z)` per node |
| `SectionLoad` vectors, `HygrothermalEndZone`, `SectionJump` and `corner_field` forces | the engine's |

## Solve a section on its curved, twisted or tapered beam

Give the beam's local rates at the station. They enter the 2D solve itself, so warping and
in-plane distortion respond to them ([R12](../r/R12_initial_curvature.md),
[R9](../r/R9_pretwist_taper.md) section 3.5):

```python
twisted = SolidSection(mesh, initial_curvature=(0.0, 0.0, np.radians(1.0)))   # 1 deg/m about +Z
twisted.GJ_free / solid.GJ_free                         # 0.908

XY = mesh.nodes[:, ::-1]                                # the nodes in B
rates = np.column_stack([-0.2 * XY[:, 0], np.zeros(len(XY))])   # depth falls by 20 % per metre
tapered = SolidSection(mesh, node_rates=rates)
tapered.timoshenko_stiffness()[0, 4]                    # F_X per kappa_Y, -2.80e4 (72 when prismatic)

station = SolidSection(mesh, initial_curvature=(0.0, 0.02, np.radians(1.0)), node_rates=rates)
```

When two cuts of the same topology are at hand, `SolidSectionAnalysis.between(start, end,
distance)` takes the rates from them. `taper_order=2` keeps the second order in the taper;
it pays on layered and sandwich walls and not on thin boxes in torsion (R9 section 3.6).

Do not add `with_pretwist` to a section solved with its twist, or `with_taper` to one
solved with its taper: the solve has the coupling already. The station modifiers are for
sections known only as a table.

The solved section may distort as in a long beam of constant rates. Thin flat walls
then soften: the effect shows when `k b² / t` nears 1 for a wall of width `b` and
thickness `t`. It is 1.05 for the caps of the box above, whose GJ falls by 9 %. If ribs or bulkheads hold the shape, the solved section is too soft.

## Orient the plies

Each element has a ply angle, a wall angle and, optionally, a tilt out of the wall plane
([R3](../r/R3_solid_section.md) section 2). Fibres laid on the skin of a twisted blade
follow a helix; set that tilt with `with_helical_fibres` and solve with the same rate:

```python
rate = (0.0, 0.0, np.radians(1.0))
helical = SolidSection(mesh.with_helical_fibres(rate), initial_curvature=rate)
```

A material with all 21 constants is a `GeneralSolidMaterial(C, rho)`, `C` in the order
`[11, 22, 33, 23, 13, 12]`; `material_from_card` picks the right class for a material card.

A ply whose angle turns along the span (steered fibres), or a stiffness that grades along
it, enters as a rate per element ([R18](../r/R18_corners_and_jumps.md) section 3.8):

```python
turning = np.array([2.0 if tag == (1, 0) else 0.0 for tag in mesh.plies])   # laminate 1, ply 0: 2 deg/m
steered = SolidSectionAnalysis(mesh, angle_rates=turning)
```

Such a section has no layup derivatives yet, and `taper_order=2` refuses it.

## Find the thermal strains and residual stresses

A load is the change from the stress-free state, so for cure residuals it is the service
temperature less the cure temperature. The expansion coefficients come from the material
cards ([R14](../r/R14_hygrothermal_sections.md)):

```python
from laminate_constitutive_model import HygrothermalState

cooling = HygrothermalState(delta_temperature=-100.0)
thermal = solid.hygrothermal(cooling)
thermal.free_strains                  # the free beam's strains in B: eps = -6.71e-6
thermal.forces                        # K @ free_strains, so F = K (psi - free_strains)

residual = an.point_stresses(hygrothermal=thermal.response)      # no section force
max(p.stress_material[1] for p in residual) / 1e6                # 29.0 MPa across the fibres
loaded = an.point_stresses(F, hygrothermal=thermal.response)     # with section forces on top
```

A field that varies over the section is a `LinearSectionField`, a state per material id, or
`load(element, (X, Y))`. The call is the same on curved, twisted and tapered sections.

Two things follow from the free beam, both on the engine:

```python
from anisotropic_section_model.solid import HygrothermalEndZone, hygrothermal_gradient

# a temperature that also changes along the beam, here by 5 K/m
along = hygrothermal_gradient(an, cooling, HygrothermalState(delta_temperature=5.0))
along.free_strains, along.stresses

# the zone where the free beam's stresses build up from a stress-free end
zone = HygrothermalEndZone(an, cooling, n_modes=20, end="free")
zone.traction_residual                # 0.965: the share of the end traction these modes leave
zone.point_stresses(0.05)             # 50 mm from the end
cap = [e for e, nodes in enumerate(mesh.elements) if mesh.nodes[nodes][:, 1].mean() > 0.049]
[zone.section_force_of(cap, x) for x in (0.0, 0.05, 0.5)]     # -130, -260, -364 N in the upper cap
```

Far from the end the cap carries −363 N, balanced by the webs. The modes release most of that
at the end, and it has built up again within 0.5 m. The residual is still near 1 because cure stresses
balance mostly between the plies: they die out within a few wall thicknesses, which these slow
modes do not resolve. Read `zone` as the section's end effect, not as ply stresses at the end.
Interlaminar stresses at a free edge are singular, so they grow with the mesh; see
[below](#read-stresses-at-free-edges-and-corners).

## Load the section along the beam

The 6 × 6 knows only end forces. `SectionLoads` gives the stresses and beam strains of a
load spread along the beam, at a section with no section force
([R15](../r/R15_section_loads.md)):

```python
suction = SectionLoad.pressure(mesh, -2.0e3, where=lambda y, z: z > 0.0505)   # pulls the upper skin out
weight = SectionLoad.gravity(mesh, (0.0, 0.0, -9.81))
spin = SectionLoad.centrifugal(mesh, omega=1.0, axis=(0.0, 0.0, 1.0), radius=30.0)

response = SectionLoads(an).response(suction + weight)
response.resultant                    # force per metre, engine order
response.strain_offset                # psi_f in psi = S F + psi_f
response.stresses                     # (element, y, z, stress) at the quadrature points
```

`where` picks outline edges by their mid-point; a pressure pushes into the material. On a
curved, twisted or tapered section give the load the same `initial_curvature` or
`taper_rates` as the section, because they change the loaded surface. The strain offsets
are small on slender beams; the stresses are what a ply check near the load needs.

## Check ply strength under several loads at once

`SectionStrength` superposes thermal and distributed loads on the section forces
([R7](../r/R7_stress_recovery_failure.md) section 3.10). Each load has a name when the
check is built and an amplitude when it is evaluated:

```python
check = SectionStrength.from_solid(an, SectionStrength.ply_strengths(section),
                                   loads={"cure": cooling, "suction": suction})
check.evaluate(F_B).critical().exposure                                       # 0.244
check.evaluate(F_B, loads={"cure": 1.0, "suction": 1.5}).critical().exposure  # 1.38
```

The exposure is not a sum of the separate ones, since the failure criteria are not linear.
The peak at a free edge or a sharp corner depends on the mesh.

## See how far an end effect reaches

A clamp, a rib or a load introduced at a point disturbs the section over a distance that
the section itself sets. `SectionSpectrum` solves its decaying modes
([R13](../r/R13_section_spectrum.md)):

```python
spectrum = SectionSpectrum(an, n_modes=6)
[m.decay_length for m in spectrum.modes]        # 1.238, 1.238, 0.155, 0.110, 0.110, 0.108
spectrum.modes[0].label                         # 'in-plane deformation': the box distorts
```

The amplitude of a mode falls by `e` over its `decay_length`, in metres. When the first is
not small against the beam's length, a beam on the 6 × 6 alone is not enough: carry the
modes along the span with a mode basis. On a tapered section each mode also has its rate
along the beam, `lam_rate`, and its first order in the taper, `local_rate`.

## Give a beam code a mode basis

A mode basis is a set of section fields whose amplitudes a beam element carries as
unknowns ([R5](../r/R5_gbt.md) section 3.6). It travels in the section contract:

```python
from anisotropic_section_model.section_analysis import SectionAnalysis

sa = SectionAnalysis.from_solid(an, mode_basis="spectral", mode_basis_modes=4,
                                hygrothermal={"cure": cooling})
basis = sa.mode_basis
basis.stiffness.shape                 # (44, 44): on [q', q], in B
sa.hygrothermal["cure"].free_strains
```

| `mode_basis` | Fields | Use it for |
|---|---|---|
| `"beam"` | rigid motions and Saint-Venant warping | a beam equal to the 6 × 6, with restrained warping |
| `"spectral"` | those and the `mode_basis_modes` slowest decaying modes | end effects: the kept modes decay exactly as the section's |
| `"solid_gbt"` | the warping and distortion fields of the solid GBT, each with its own amplitude | distortion that vibrates; comparison with GBT |

Once the beam is solved, its amplitudes `[q', q]` at a station give the 3D stresses there,
restrained warping and end effects included: `an.point_stresses(mode_basis=basis, modes=...)`
([R7](../r/R7_stress_recovery_failure.md) section 5).

GBT matrices (`gbt_modes=`) of a curved or twisted section are refused by design, because
their kinematics over-stiffen it (R5 section 3.10): use `"spectral"` there. Between two
stations, `mode_basis_alignment.align_mode_basis(reference, section)` turns the second
basis to continue the first, which an element that interpolates amplitudes needs. Both need the
same number of fields: give every `"solid_gbt"` basis of a blade the smallest number of warping
fields any station has (`mode_basis_warping=`). On a tapered
blade, a beam that takes one basis per element needs `mode_basis_description="rebuilt"`; the
default describes the taper about one station only and is wrong along a span (R5 section 3.16):

```python
an_tapered = SolidSectionAnalysis(mesh, taper_rates=rates[:, ::-1])     # the engine's (y, z)
SectionAnalysis.from_solid(an_tapered, mode_basis="beam", mode_basis_description="rebuilt").mode_basis
```

## Give a beam code the section's own unknowns

A beam that chooses its section fields itself, and may choose others at each end of an element, takes
the section's energy on its nodal displacements ([R3](../r/R3_solid_section.md) section 3.6):

```python
from anisotropic_section_model.solid import SolidSectionAnalysis, nodal_operators

station = SolidSectionAnalysis.between(mesh_1, mesh_2, length)     # corresponding meshes of the two ends
ops = nodal_operators(station)
ops.xx, ops.xs, ops.ss, ops.mass      # sparse, (N, N), in the mesh's axes (x, y, z)
ops.rigid                             # (N, 6): the section's rigid motions
ops.load(section_load)                # a SectionLoad on the same unknowns
ops.strain, ops.stiffness             # strains at the section's points and their stiffness times area
```

It is not part of the section contract: `SectionAnalysis` does not carry it.

## Find the frequency range of a beam model

Above a section's first cut-on frequency its cross-section vibrates in a shape of its own
and a beam model without that shape is wrong ([R17](../r/R17_section_dynamics.md)):

```python
spectrum.cut_on_frequencies(3) / (2.0 * np.pi)     # Hz: 56.6, 63.1, 114.7
basis.frequency_limit / (2.0 * np.pi)              # 56.6 Hz: the first cut-on this basis misses
SectionSpectrum(an, n_modes=6, omega=2.0 * np.pi * 20.0).modes[0].propagating   # waves at 20 Hz
```

The four-mode spectral basis has the static end effects but not this box's first resonance:
a `"solid_gbt"` basis with four modes reaches 279 Hz. Check `frequency_limit` before you
choose a basis for dynamics.

For a rotating blade, ask for the geometric stiffness of the prestress. The beam code
scales the parts by its section forces and by the square of the speed:

```python
rotating = SectionAnalysis.from_solid(an, mode_basis="spectral", mode_basis_modes=4,
                                      mode_basis_geometric=True, prestress_loads={"spin": spin})
rotating.mode_basis.geometric         # per unit section force
rotating.mode_basis.load_geometric["spin"]
rotating.mode_basis.mass_blocks       # from which spin softening and Coriolis terms follow
```

`spin` was built at 1 rad/s, so its matrix is per `Ω²`. The steady deformation under the
prestress is not included.

## Get the damping matrix

Put ply loss factors on the material cards (`MaterialCard.damping`); `an.damping_matrix` is
then the section's loss stiffness ([R16](../r/R16_section_damping.md)), and
`SectionAnalysis.damping` its form in B. [U3](U3_how_to.md#write-beamdyn-and-windio-files)
turns it into BeamDyn's coefficients. Solve a tapered or twisted section with its rates:
`with_pretwist` and `with_taper` refuse a damped section.

## Read stresses at free edges and corners

Where plies of different angles meet a free edge the elastic stress is infinite, so the
finite-element peak depends on the mesh. `corner_field` fits the singular field, and its
average over a distance converges ([R18](../r/R18_corners_and_jumps.md) section 3.4):

```python
from anisotropic_section_model.solid import graded, rectangle_patch, structured_mesh

t, b = 1.0e-3, 8.0e-3                                   # ply thickness and half width of a [45/-45]s strip
ply = material_from_card(card)
patches = [graded(rectangle_patch(-b, (k - 2) * t, 2 * b, t, 24, 6, lambda u, v, a=a: (1, a, 0.0)),
                  30.0, 8.0, "both", "both") for k, a in enumerate([45, -45, -45, 45])]
strip = SolidSectionAnalysis(structured_mesh(patches, {1: ply}, "Q8"))
edge = int(np.argmin(np.hypot(strip.mesh.nodes[:, 0] - b, strip.mesh.nodes[:, 1] - t)))

corner = corner_field(strip, edge, [1.0e3, 0, 0, 0, 0, 0], radius=0.3 * t)   # N = 1 kN
corner.modes[0].lam.real                                # 0.970: stress grows as r^(lam - 1)
corner.averaged_stress(0.1 * t, np.pi).stress[4] / 1e6  # tau_xz over 0.1 ply along the interface: -10.95 MPa
```

Use the averaged stress for strength, over a distance from tests on the material. The mesh
must be graded toward the corner, and `radius` must hold no other corner.

## Solve a ply drop or a web end

`SectionJump` matches the sections on the two sides of a step, so it gives the 3D stresses
beside it (R18 section 3.5). Build the side after the drop from the side before:

```python
coarse = structured_mesh([rectangle_patch(-b, (k - 2) * t, 2 * b, t, 6, 1, lambda u, v, a=a: (1, a, 0.0))
                          for k, a in enumerate([45, -45, -45, 45])], {1: ply}, "Q8")
dropped = [e for e, nodes in enumerate(coarse.elements) if coarse.nodes[nodes][:, 1].min() > t - 1e-9]
after, node_map = drop_mesh(coarse, removed=dropped)    # the top ply stops
before = SolidSectionAnalysis(coarse)
jump = SectionJump(before, SolidSectionAnalysis(after), node_map=node_map)
field = jump.solve([1.0e3, 0, 0, 0, 0, 0])
field.point_stresses(0.5e-3)                            # 0.5 mm past the drop; negative x is before it
field.decay_length("after")                             # 0.045 m
delamination_release(before, dropped, [1.0e3, 0, 0, 0, 0, 0]).rate   # 27.6 J/m²
```

The solve is dense and its cost grows with the cube of the nodes: seconds for a coupon,
hours for a whole blade section. For a blade, mesh a strip of the wall around the drop.
Both sides must be straight and prismatic, with conforming meshes.

## Differentiate a solid section with respect to its layup

The solid engine takes the ply parameters of [U3](U3_how_to.md#take-layup-derivatives) and
one more, a ply's tilt. The derivatives are exact, on straight, curved, twisted and tapered
sections ([R8](../r/R8_layup_derivatives.md) sections 3.9 to 3.16):

```python
from anisotropic_section_model.solid import TiltParameter
from anisotropic_section_model.thin_walled import LayupParameter, section_analysis_derivative

p = LayupParameter(laminate_id=0, ply=0, kind="angle")          # per degree; "thickness" is per metre
d = solid_section_derivative(an, p, mode_basis="spectral", mode_basis_modes=4,
                             hygrothermal={"cure": cooling})
d.stiffness[5, 5]                                               # dGJ/dθ: -0.267 N m²/deg
ds = section_analysis_derivative(sa, d)                      # every field of sa, as 1d-fem reads them
tilt = solid_section_derivative(an, TiltParameter(laminate_id=0, ply=0))
```

Give the derivative the same basis and loads as the section it belongs to. The mesh must
carry ply tags, and for a thickness also node velocities: `SectionMesh.from_thin_walled`
and `SolidSection.from_kernel_mesh` fill both, as does the deprecated `SolidSection.from_cut`.
