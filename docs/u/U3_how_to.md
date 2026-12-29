# U3 · How-to guides

Short recipes for common tasks. Each assumes the laminates and the box section of the
[tutorial](U2_tutorial.md):

```python
import numpy as np
from laminate_constitutive_model import Laminate, create_default_library
from anisotropic_section_model import *

card = create_default_library().get("T300/5208")
skin = Laminate.from_angles(card, [45, -45, 0, 0, -45, 45], ply_thickness=0.25e-3)
web = Laminate.from_angles(card, [45, -45, -45, 45], ply_thickness=0.25e-3)
points = [(0.05, -0.15), (0.05, 0.15), (-0.05, 0.15), (-0.05, -0.15)]
section = ThinWalledSection(points, [(0, 1, skin, "suction_cap"), (1, 2, web, "te_web"),
                                     (2, 3, skin, "pressure_cap"), (3, 0, web, "le_web")])
```

## Build a thin-walled section

There are four ways in, and all give the same `ThinWalledSection`:

| Source | Call | Coordinates |
|---|---|---|
| Points and walls | `ThinWalledSection(points, walls)` | `(X, Y)` in B |
| Segments with their own end points | `ThinWalledSection.from_segments([(p0, p1, laminate, name), ...])` | `(X, Y)` in B; coincident ends are merged |
| A shell model of a blade (shell-fem) | `ThinWalledSection.from_blade_mesh(blade, z=5.0)` | the mesh's own, converted on the way in |
| A cut of the implicit geometry | `ThinWalledSection.from_geometry(geometry.section_at(z), laminates)` | the cut's own, converted on the way in |

`from_geometry` binds laminates by the wall's full label
(`"skin_suction_surface:bay_0"`), or by a callable that is given each wall and returns its
laminate, for example from the wall's `kind` (`"skin"`, `"web"`, `"cap"`). Spar caps are merged into the skin they are bonded
to. Each skin and cap laminate must be within `thickness_tol` (1 %) of the cut's
thickness:

```python
from implicit_geometry_kernel import BladeGeometry

geometry = BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=1.5e-3, spar_cap_thickness=8e-3,
                         shear_web_thickness=1e-3, web_positions=(0.18, 0.48), pitch_axis=0.3)
laminates = lambda wall: {"skin": skin, "cap": cap, "web": web}[wall.kind]
section = ThinWalledSection.from_geometry(geometry.section_at(1.0), laminates)
```

Where the two skins meet at the trailing edge, their plies are pressed into the room there
is. To put another laminate in the bond behind that point, pass `bond_laminate`. Plies go from
the pressure side to the suction side. A laminate is scaled to the bond's thickness; a function
of the thickness gives each wall its own, here two glass plies with adhesive between them:

```python
def glued(h):
    return Laminate([Ply(glass, 5e-4, 0.0), Ply(adhesive, h - 1e-3, 0.0), Ply(glass, 5e-4, 0.0)])

section = ThinWalledSection.from_geometry(geometry.section_at(1.0), laminates, bond_laminate=glued)
```

Shear flow crosses between the two skins wherever they touch there. Walls read off a shell mesh or given one by one do not know
that their skins touch: they give a `UserWarning` where it matters, and `touching="find"` lets the shear flow cross:

```python
section = ThinWalledSection.from_blade_mesh(blade, z=1.0, touching="find")
```

`touching="omit"` keeps the skins apart without the warning, to compare with a shell model, whose skins join only at the trailing edge itself.

Laminates list their plies from the inside of the section out; web normals point
towards the trailing edge. [Example 06](../../examples/06_blade_from_implicit_geometry/)
cuts all 40 section layouts this way.

## Take the stiffness about another point

Every matrix method takes a `reference` point `(X, Y)`. BeamDyn wants the stiffness
and mass about the reference axis (usually the pitch axis):

```python
K_ref = section.timoshenko_stiffness(reference=(0.0, 0.05))
M_ref = section.mass_matrix(reference=(0.0, 0.05))
K7 = section.vlasov_stiffness()                       # warping as a seventh strain, the bimoment its force
K_shifted = axes.stiffness_about(section.analysis.stiffness, (0.0, 0.05))   # an engine 6 x 6 to B, about a point
```

## Use a solid (2D finite-element) section

For thick walls, solid sections, or to check thin-wall theory, mesh the section and
use `SolidSection`, which reports in B like `ThinWalledSection`:

```python
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, rectangle_patch, structured_mesh

# the box's walls as layered strips, one element row per ply
mesh = SectionMesh.from_thin_walled(section.geometry, section.analysis.laminates)
solid = SolidSection(mesh)
solid.timoshenko_stiffness(), solid.shear_centre, solid.GJ_free, solid.EGamma

# an aluminium bar 0.1 m (Y) by 0.02 m (X), Q8 elements
mesh = structured_mesh([rectangle_patch(-0.05, -0.01, 0.1, 0.02, 20, 4, lambda u, v: (1, 0.0))],
                       {1: SolidMaterial.isotropic(70e9, 0.33, rho=2700.0)}, "Q8")
SolidSection(mesh).GJ_free                             # 6.13e3 N m^2
```

The engine-level mesh builders take engine coordinates `(y, z)`, which are B's
`(Y, X)` [U4]. A geometry-kernel cut is meshed by the kernel itself (next section), and
`SectionMesh.from_gmsh` reads a Gmsh mesh. On the box above the solid section's
diagonal stiffness is within 0.7 % of the thin-walled one.

### On the geometry kernel's own solid mesh

The geometry kernel meshes a section's material itself (kernel 0.9.15 and later):
layered elements on the regions that tile the section, each tagged with its layer key.
ASM binds the laminates and builds no geometry of its own. The kernel places layers in
metres and knows no plies, so the plies go to it as the split of each layer:

```python
from implicit_geometry_kernel.mesh import section_solid_mesh
from anisotropic_section_model.solid import kernel_layer_split
from anisotropic_section_model.thin_walled import WallLaminate

by_kind = {kind: WallLaminate.from_laminate(lam)          # the solid mesh binds WallLaminates
           for kind, lam in {"skin": skin, "cap": cap, "web": web}.items()}
bind = lambda wall: by_kind[wall.kind]
cut = geometry.section_at(1.0)
kernel_mesh = section_solid_mesh(cut, order=2, regions="walls",
                                 split=kernel_layer_split(cut, bind))
solid = SolidSection.from_kernel_mesh(kernel_mesh, bind, origin=cut.offset)
```

The binding is by wall label or by a callable, as for `from_geometry`, to `WallLaminate`s
built once each: walls that share one share its layup parameters. With `regions="all"` the
kernel also meshes the cells' cores; give their material as `fill=` (one material, or a
mapping by region name or kind). The mesh's area is the kernel's regions' to 1e-4;
`SolidSection.from_cut`, ASM's own mesher of the same cut, moves cap edges under the
webs and differs by 0.1 to 0.2 % in area and up to 1.4 % in stiffness. The mesh
carries the kernel's ply-thickness velocities, which keep the outer mould line where
`from_cut` keeps the skin's mid-line ([U7]; [R3](../r/R3_solid_section.md) section 3.5
derives both). `from_cut`, `section_mesh_from_cut` and `compare_cut` without `mesh=` are
deprecated from 0.22.0 ([U6]). They go once the kernel's mesher handles the sections they
do, not before 0.26.0: it can still fold an element where a thick cap ends beside a web.
ASM then builds no section geometry of its own.

What the solid engine does beyond the 6 × 6 is in [U8](U8_solid_how_to.md): curved, twisted and
tapered beams, thermal and distributed loads, end effects, mode bases, frequencies, corners,
ply drops, and their layup derivatives.

### Plies that end inside a wall

When plies drop around the arc, a wall's laminate changes along it. The kernel takes such
layers as `extents` (a kernel with `section_solid_mesh(extents=)`), and
`laminate_for(keys, thicknesses, z)` gives the laminate of each stack of layers, innermost
first: the callable that `ThinWalledSection.from_layered_cut` takes, so one ply book serves
both engines. The mesh is made twice, once to learn which stacks the walls have and once
with their plies:

```python
from anisotropic_section_model.solid import kernel_stack_split

stacks = section_solid_mesh(cut, order=2, regions="walls", extents=extents)
kernel_mesh = section_solid_mesh(cut, order=2, regions="walls", extents=extents,
                                 split=kernel_stack_split(stacks, laminate_for))
solid = SolidSection.from_kernel_mesh(kernel_mesh, laminate_for=laminate_for, origin=cut.offset)
```

Each layer key is a laminate of its own on the mesh, so a ply that runs through several
stacks is one `(laminate_id, ply)` and one design variable. Where `laminate_for` gives a
layer other plies in one stack than in another, the mesh carries the interfaces of both and
has no ply-thickness derivatives. With `extents=[]` the section is the one `laminates`
gives, to 1e-9.

## Give a section to 1d-fem

1d-fem reads a `section_analysis.SectionAnalysis` in frame B (section contract v3,
[D10](../d/D10_package_boundary.md)); 1d-fem converts it to its own element frame. Make one from either engine, or from a table
of matrices when a section is known only as its 6 × 6 stiffness and mass (BeamDyn,
windIO, VABS or BECAS output):

```python
from anisotropic_section_model.section_analysis import SectionAnalysis

sa = SectionAnalysis.from_thin_walled(section.analysis)       # or from_solid(solid.analysis)
sa = SectionAnalysis.from_matrices(K, M)                      # a B table (frame="public"); also "beamdyn"
sa = SectionAnalysis.from_isotropic(E=70e9, G=26e9, A=2e-3, I_XX=1.7e-6, I_YY=6.7e-8, J_t=2.5e-7)
sa = sa.with_pretwist(np.radians(1.0))                        # rad/m about +Z: helical-fibre coupling
```

`with_taper(taper)` adds the Resal coupling of a tapered station. 1d-fem checks
`SECTION_API_VERSION` and refuses a provider whose major version differs from its own.

## Follow restrained torsion and distortion

`RestrainedTorsionBeam` gives the bimoment and the split of the torque, and
`GeneralizedBeam` adds shear lag and distortion:

```python
torsion = RestrainedTorsionBeam.from_section(section, length=5.0)     # Benscoter; vlasov=True for Vlasov
r = torsion.cantilever_tip_torque(1e3)                                # twist, bimoment, warping torque
r = torsion.solve(distributed_torque=50.0, supports={0.0: (True, True)})

gbt = GeneralizedBeam(section, 5.0, warping="full", distortional_modes=4,
                      z_nodes=GeneralizedBeam.graded_nodes(5.0, 40, stations=[2.5]))
gbt.clamp(0.0).diaphragm(2.5).add_wall_load(5.0, gbt.walls_named("te_web"), (0.0, -2e3))
solution = gbt.solve()
solution.mean_twist(5.0), solution.bimoment(0.0), solution.distortion(5.0, 0)
```

`warping="classical", distortional_modes=0` is Benscoter's beam; `warping="full"` adds
shear lag, `distortional_modes=n` adds distortion and `extensible=True` lets the walls
stretch round the contour. Loads and supports must sit at element ends, so put their
positions in `z_nodes`. [Examples 01](../../examples/01_box_spar_torsion/) to
[05](../../examples/05_blade_bending_axial_hierarchy/) take each layer in turn.

## Check ply strength

Ply strengths come from the laminate's material cards by default. To use other
allowables, pass one strength (laminate-constitutive-model's `StrengthProperties3D`, or its
`MaterialStrength` with the material's own Tsai–Wu interaction and Puck parameters, which
`material_strength` builds), a mapping from the material card, or a callable:

```python
from anisotropic_section_model.ply_failure import material_strength

allowables = material_strength(Xt=1.2e9, Xc=0.9e9, Yt=40e6, Yc=150e6, S12=70e6)
check = SectionStrength.from_thin_walled(section, strengths={card: allowables},
                                         points_per_wall=9, points_per_ply=3)
result = check.evaluate(forces, reference=(0.0, 0.05))   # forces about the reference point
result.critical("puck")                                  # one criterion, or the envelope
```

Forces are `[F_X, F_Y, N, M_X, M_Y, M_Z]` in B. For a solid section, build the check
with `SectionStrength.from_solid(solid.analysis, SectionStrength.ply_strengths(section))`,
which samples every quadrature point. [Example 14](../../examples/14_blade_section_strength/)
runs both at every cut of a blade.

## Take layup derivatives

A layup parameter is one ply's angle (per degree) or thickness (per metre):

```python
from anisotropic_section_model.thin_walled import LayupParameter, section_derivative

p = LayupParameter(laminate_id=0, ply=0, kind="angle")     # the skin's bottom ply
d = section_derivative(section.analysis, p)                 # d.stiffness: dK/dθ, frame B
dd = check.derivative(p, forces)                            # exposures and their derivatives
dd.critical()                                               # CriticalDerivative at the most exposed point
```

A thickness keeps the laminate's mid-plane in place unless the parameter says otherwise. A
blade built again with a thicker skin or cap ply keeps its outer mould line, so for a section
cut from a blade take the surface from the section:

```python
held = section.fixed_surfaces                               # {laminate id: "top" or "mid-plane"}
t = LayupParameter(0, 0, "thickness", fixed_surface=held[0])
```

`"top"` is the face the last ply ends on (skins and caps list their plies from the inside
out); webs keep their mid-plane. For a 2D mesh of the same walls pass
`SectionMesh.from_thin_walled(..., fixed_surfaces=held)`.

Laminate ids follow the order in which each laminate first appears in the walls; in
the box, `skin` is 0 and `web` is 1. The exposure derivative is exact at fixed section forces, by default for maximum stress
and Tsai–Wu; pass `criteria=("hashin",)` or `("puck",)` for the others (they need
laminate-constitutive-model 0.5.0). When `critical()` sets `near_tie`, another point,
criterion or mode (a maximum-stress component, a Hashin mode, a Puck fracture plane) is within `tol` of
the maximum, so the derivative is one-sided: a gradient-based optimiser should treat
the maximum as non-smooth there.

## Write BeamDyn and windIO files

```python
blade = BeamDynBlade.from_sections([root, mid, tip], z=[0.0, 30.0, 60.0], twist=[13.0, 4.0, 0.0])
blade = BeamDynBlade.from_geometry(geometry, laminates, z=np.linspace(0.0, 60.0, 11))
blade.write("blade_BeamDyn.dat", damping=[3e-3] * 6)   # primary and blade files, OpenFAST 5
blade.write("blade_BeamDyn.dat", version=4)            # the format OpenFAST 3 and 4 read
blade.write_windio("blade.yaml")                       # needs the windio extra
BeamDynBlade.read("blade_BeamDyn.dat"), BeamDynBlade.from_windio("blade.yaml")
```

With ply loss factors on the material cards (laminate-constitutive-model's
`DampingProperties` on `MaterialCard.damping`), a section meshed in 2D has a damping
matrix, and BeamDyn's stiffness-proportional coefficients follow from the stations'
loss stiffness at the frequency of the mode to match [R16]:

```python
sa = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))      # sa.damping: loss stiffness in B
blade = BeamDynBlade(eta, K, M, key_points, twist, loss_stiffness=D)   # D: (n, 6, 6), BeamDyn frame
blade.write("blade_BeamDyn.dat", damping=blade.stiffness_proportional_damping(0.7))  # matched at 0.7 Hz
```

Twist is in degrees, positive towards feather, the same number BeamDyn and windIO
use. The geometry kernel's twist input has the opposite sign, and `from_geometry`
converts it [U4].

## Export the formulation fields

`FormulationWriter` turns a thin-walled analysis's Gauss-point cache into arrays at
four levels, for plotting or post-processing elsewhere:

```python
w = FormulationWriter.from_section(section, forces=[F_X, F_Y, N, M_X, M_Y, M_Z])   # B
w.section(), w.walls(), w.gauss(), w.ply()
w.to_csv("fields/")                                   # one CSV per level, FORMULATION_CSV_SCHEMA
```
