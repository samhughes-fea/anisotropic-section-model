# 06 · A blade from its implicit section geometry

`implicit_geometry_kernel` holds an implicit (signed-distance) section geometry with 40
structural layouts: skins, spar caps, any number of shear webs, cap bands and boxes.
This example lofts one of them along a blade, cuts it at any span position, and feeds
the same geometry to both downstream models. `ThinWalledSection.from_geometry` builds the
beam section straight from the cut. The kernel's own shell mesh (`shell_mesh`, curved with
`quadratic_shell_mesh`) meshes the walls' mid-surfaces along the span, and shell-fem reads it
(`BladeBuilder.from_shell_mesh`). The sections from the meshes are checked against the one
from the cut on the section of shell-fem's [example 20](https://github.com/samhughes-fea/shell-fem/tree/main/examples/20_blade_beam_properties), and then followed along a
tapered, twisted segment.

![Sections of a tapered, twisted segment and its stiffness along the span](figures/tapered_segment.png)

## The model

| Item | Value |
|---|---|
| Layout | 2D-F: two flapwise shear webs, continuous box spar caps between them |
| Section check | NACA 0024, 1 m chord, pitch axis at 30% chord, webs at 18% and 48% (example 20's section) |
| Skins | E-glass/epoxy [0/45/−45]s, 0.5 mm plies (3 mm) |
| Spar caps | 16 plies of T300/5208 at 0° (8 mm), inside the skin |
| Webs | E-glass/epoxy [±45]s (2 mm) |
| Tapered segment | 10 m long; NACA 0030, 2 m chord, 10° twist at the root to NACA 0018, 1 m chord, 0° at the tip; webs straight at 0.3 m and 0.75 m from the leading edge; caps 12 mm thinning to 7 mm |
| Shells | the kernel's shell mesh, 5 cm round the section, 12 elements along the span (10 on the tapered segment): curved 8-node quads (`quadratic_shell_mesh`), or flat 4-node ones, as FSDT shells |
| Reference | the thin-walled section straight from the cut |

```bash
python examples/06_blade_from_implicit_geometry/blade_from_implicit_geometry.py
python examples/06_blade_from_implicit_geometry/blade_from_implicit_geometry.py --reuse  # redraw only
```

## Walkthrough

1. **The geometry.** A `BladeGeometry` takes spanwise `Station`s (airfoil, chord,
   twist, pitch axis), a layout key, and wall thicknesses. It has no materials. The thicknesses only set
   where the walls lie: skins grow inward from the mould line, caps sit inside the
   skin, and webs end on the skin mid-surface. Any thickness can be a function of z.

   ```python
   from implicit_geometry_kernel import BladeGeometry
   geo = BladeGeometry(stations, "2D-F-LC-0R", skin_thickness=0.003, spar_cap_thickness=0.008,
                       shear_web_thickness=0.002, web_positions=(0.18, 0.48),
                       pitch_axis=0.3)
   cut = geo.section_at(3.0)  # wall midlines, thicknesses, labels and cells at z = 3 m
   ```

   Webs sit at chord fractions (`web_positions`) or at fixed distances from the
   leading edge (`web_offsets`), as on a blade whose webs are straight. Flapwise
   (`-F`) webs stay normal to the rotor plane as the section twists, as at the root
   of the tapered segment above, while chord-normal (`-CN`) webs turn with the chord.

2. **The thin-walled section, from the cut.** Laminates are bound to the walls by
   exact label (`"skin_suction_surface:bay_0"`) or by a callable `laminates(wall)`; here
   it picks them by kind (`"skin"`, `"cap"`, `"web"`).
   A spar cap is merged with the skin it is bonded to.
   Along the bond the wall is the cap and skin stacked on their combined
   mid-surface, as a cap laid on a skin is.

   ```python
   from anisotropic_section_model import ThinWalledSection
   by_kind = {"skin": skin, "cap": cap, "web": web}
   section = ThinWalledSection.from_geometry(cut, lambda wall: by_kind[wall.kind])
   section.GJ, section.EI_YY, section.shear_centre   # frame B: EI_YY = ∫E X² is flapwise
   ```

3. **The shell model, from the geometry's mesh.** The kernel meshes the walls'
   mid-surfaces itself: quads on the skins and webs, partition by partition, with the
   spar cap stacked on the skin and offset inward by half its thickness, and a tip
   closure at the tip. `quadratic_shell_mesh` adds a mid-side node on the surface to
   every edge, for curved 8-node quads. shell-fem reads either with no remeshing.

   ```python
   from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
   mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.05, zs=np.linspace(0, 6, 13)), geo)
   laminates = {"skin_suction_surface": skin, "skin_pressure_surface": skin,       # by region, or by label
                "spar_cap_suction_surface": cap, "spar_cap_pressure_surface": cap,
                "shear_web_0": web, "shear_web_1": web}
   blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(laminates, FSDTModel())
   props = beam_section_properties(blade)
   ```

   Element sets carry the kernel's region names: `spar_cap_suction_surface`,
   `skin_pressure_surface:leading_edge`, `shear_web_0`, and also `skin`, `caps`, `webs`
   and `all`. The prismatic segment leaves the tip closure out, so its ends are open, as
   `beam_section_properties` assumes.

## Results

On example 20's section, the thin-walled section is read off each shell mesh at mid-span
and compared with the one from the cut; the shell models' own stiffness
(`beam_section_properties`) is compared between the two meshes:

![The mesh routes against the section from the cut](figures/routes.png)

| Route | EA | EI flap | EI edge | GJ |
|---|---|---|---|---|
| Thin wall from the curved mesh, against the thin wall from the cut | 0.0% | −0.1% | 0.0% | −0.3% |
| Thin wall from the flat mesh, against the same | 0.0% | −0.3% | −0.1% | −0.6% |
| Shell (`beam_section_properties`), flat mesh against curved mesh | +0.7% | +0.4% | +0.3% | −0.2% |

The curved mesh follows the section: its mid-side nodes lie on the skin, so the section
it gives is the cut's to 0.1%, but for 0.2% in torsion: a mesh does not say where the two skins
touch at the trailing edge, so no shear flow crosses there ([R1](../../docs/r/R1_thin_wall.md) section 3.10).
The flat mesh also cuts the corners of the airfoil and reads
0.6% low in torsion. The shell on the curved mesh agrees with the thin wall from the cut
within 0.1% in EA, flapwise EI and GJ.

The thin-walled section's edgewise stiffness is about 11% below the shell's (2.13
against 2.39 × 10⁷ N m²). The gap is between the two methods, not the meshes, and it is not
investigated here. Flapwise, the two methods agree: 1.1509 against 1.1509 × 10⁷ N m².

Along the tapered segment, the thin-walled section from the curved shell mesh matches
`from_geometry` (with `trailing_edge_bond="omit"`, for the same reason) to within 0.09% at every element-edge section. The root is 17
times stiffer than the tip in torsion and 28 times in flapwise bending. Most of that
comes from the chord: the section scales roughly with chord³ for bending and torsion.

Any of the 40 layouts can be cut and meshed in the same way:

![Six of the 40 layouts, with their torsional and axial stiffness](figures/layouts.png)

## Limits

- The geometry has one skin thickness per section here. Panels with a core in some
  regions and not others (the IEA 15 MW blade's panels against its nose skin) need the
  kernel's sub-partitions.
- The section's walls must be the same along the meshed span. A web that a fixed
  `web_offsets` drops at a thin station needs a separate mesh either side.
- Laminates are constant over each element. A cap that thins along the span is
  stepped at element boundaries, so the mesh section at an element edge takes the
  element below it. The kernel takes every shell field of an element, its wall
  thickness and the cap's offset among them, from its lower station, so the example
  gives the shell model that station's laminate too, and checks the mesh section
  against the cut with that station's cap.
