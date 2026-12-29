# 02 · Blade torsion, layer by layer: Saint-Venant, the bimoment and GBT distortion

A blade section twists in three ways at once. Saint-Venant shear flows circulate in
its cells. The section warps out of its plane, and where that warping is stopped (at
a clamp, a stiff rib, or a change of section) a bimoment builds up. And the cells
distort in their own plane. This example takes the three-cell section of shell-fem's [example 20](https://github.com/samhughes-fea/shell-fem/tree/main/examples/20_blade_beam_properties)
and adds each contribution in turn. Each layer is checked against a shell model of
the same blade segment, on the geometry kernel's own curved shell mesh.

![The section: Saint-Venant shear flows in the three cells, the warping function, and distortional modes 1 to 5, softest first](figures/blade_torsion_section.png)

![1 · Saint-Venant twist and GJ. 2 · The bimoment near the clamped root and the warping stresses round the skin](figures/blade_torsion_warping.png)

![3 · A torque introduced as forces on the skins: twist for each GBT level, ribs, and the distorted tip section](figures/blade_torsion_distortion.png)

## The hierarchy

| Layer | Physics added | Model | API |
|---|---|---|---|
| 1 · Saint-Venant | Shear flows in every cell, free warping, GJ | Multi-cell Bredt-Batho plus wall twisting | `ThinWalledSection.GJ`, `.shear_flow` |
| 2 · Restrained warping | Warping function ω, warping constant EΓ, bimoment B, warping torque | Vlasov (warping tied to the twist rate) or Benscoter (its own amplitude, shear-deformable) | `RestrainedTorsionBeam`, `GeneralizedBeam(warping="classical", distortional_modes=0)` |
| 2b · Shear lag | Warping free at every section point | GBT, full warping | `GeneralizedBeam(warping="full", distortional_modes=0)` |
| 3 · Distortion | The cells' in-plane deformation, resisted by wall bending; ribs | GBT distortional modes, softest first | `GeneralizedBeam(distortional_modes=n)`, `.diaphragm(z)` |
| 3b · Wall stretching | Walls stretching round the contour (GBT transverse extension) | GBT with the full wall ABD | `GeneralizedBeam(extensible=True)` |

```python
geo = BladeGeometry(stations, "2D-F-LC-0R", 0.003, spar_cap_thickness=0.008, shear_web_thickness=0.002,
                    web_positions=(0.18, 0.48), pitch_axis=0.3)
mesh = quadratic_shell_mesh(shell_mesh(geo, h=0.06, zs=np.linspace(0, 6, 25)), geo)
blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build(
    laminates, FSDTModel())                                    # {"skin_suction_surface": skin, "shear_web_0": web, ...}
section = ThinWalledSection.from_blade_mesh(blade, z=6.0)      # walls from the shell edges on that section

beam = RestrainedTorsionBeam.from_section(section, 6.0)
r = beam.cantilever_tip_torque(1e3)                             # twist, warping amplitude, bimoment, torque split

z = GeneralizedBeam.graded_nodes(6.0, 24, stations=ribs)
gbt = GeneralizedBeam(section, 6.0, warping="full", distortional_modes=None, z_nodes=z, extensible=True)
gbt.clamp(0.0)
for zr in ribs:
    gbt.diaphragm(zr)
gbt.add_wall_load(6.0, le_walls, (0, F)).add_wall_load(6.0, te_walls, (0, -F))
sol = gbt.solve()
```

## The model

| Item | Value |
|---|---|
| Section | NACA 0024, chord 1 m, pitch axis at 30% chord, webs at 18% and 48%, spar caps between them (sharp TE): three cells. The geometry kernel builds it (`BladeGeometry`, layout `2D-F-LC-0R`) |
| Laminates | Skins [0/45/−45/−45/45/0] E-glass (3 mm); caps 16 × 0.5 mm T300/5208 at 0° (8 mm), stacked on the skin; webs [±45]s E-glass (2 mm) |
| Shell | The kernel's curved shell mesh (`quadratic_shell_mesh`: 8-node quads with their mid-side nodes on the surface, 6 cm round the section), FSDT on the skins' mid-surface, 24 elements along the 6 m segment; caps and skin stacked in one laminate offset inward by half the cap thickness; tip left open (no tip closure); root clamped |
| Section for the beams | The 98 points and 100 walls on the shell's tip section (two walls per quadratic edge), cap walls with their offset |
| GBT | 24 elements graded towards the clamp and each rib; 98 warping DOFs; 191 distortional modes (inextensible) or 291 (extensible); wall laws about the wall, offsets included |
| Loads | 1 kN m at the tip, (a) through a tip rib (rigid in its plane, free to warp) or (b) as +F on the leading-edge panels and −F on the trailing-edge panels (both surfaces), spread uniformly, with no tip rib |
| Ribs | Rigid in their plane, free to warp: RBE2 on the in-plane translations in the shell, a diaphragm in GBT |
| Twist | Least-squares rotation of the section's nodes, the same measure in both models |

```bash
python examples/02_blade_torsion_hierarchy/blade_torsion_hierarchy.py    # about 3 minutes
```

## Results

### 1 · Saint-Venant

| GJ [N m²] | | Against thin-wall |
|---|---:|---:|
| `ThinWalledSection` (Saint-Venant, free warping) | 1.907 × 10⁶ | |
| Shell with ribs every 0.5 m (no distortion), twist rate between 2 and 4 m | 1.894 × 10⁶ | −0.7% |
| `beam_section_properties` (6 m segment, no ribs) | 1.913 × 10⁶ | +0.3% |
| `beam_section_properties` (6 m segment, end ribs) | 1.897 × 10⁶ | −0.5% |

The thin-wall Saint-Venant GJ and the shell agree within 0.7% once ribs keep the section
in shape. `beam_section_properties` measures the twist of the whole segment, with its
clamped root and rigid tip restraining warping and the section distorting between them,
so it reads a little differently with and without end ribs. Use the thin-wall GJ as the
Saint-Venant value. The shear centre sits 5 mm aft of the pitch axis.

### 2 · Restrained warping (tip torque through a tip rib)

| | Root bimoment [N m²] | Tip twist [mrad] |
|---|---:|---:|
| Saint-Venant | 0 | 3.1469 |
| Vlasov | −38.9 | 3.1265 |
| Benscoter | −7.14 | 3.1431 |
| GBT, rigid section | −6.45 | 3.1388 |
| GBT + distortion | −4.37 | 3.1420 |
| Shell | | 3.1642 |
| First element row (0 to 0.25 m, average): shell / GBT + distortion | −2.82 / −2.65 | |

- The section is closed and stiff in shear, so warping restraint barely changes the
  twist (Benscoter μ = 0.03, decay length 0.21 m). It does create axial warping
  stresses at the root. Vlasov's theory, which treats warping as shear-rigid,
  overstates the bimoment more than five times over. The shell twists 0.7% more than every beam
  model, the same gap as its GJ.
- Distortion relieves the restraint further. Near the clamp the cells shear and the
  bimoment drops to 64% of Benscoter's. Over the first element row the shell's bimoment
  is 6% above GBT's: the clamp holds the stacked caps on their reference surface, and
  the bimoment decays within the row. The warping stress resultant round the skin
  (right-hand panel) follows the shell point for point with distortion included. The
  rigid-section model puts large spurious peaks at the spar-cap edges.

### 3 · Distortion (torque from forces on the skins, no tip rib)

| GBT level | Twist at z = 5 m [mrad] | Tip twist [mrad] |
|---|---:|---:|
| Rigid section | 2.62 | 3.14 |
| 1 distortional mode | 16.64 | 22.80 |
| 2 modes | 20.95 | 58.15 |
| 3 modes | 20.96 | 58.18 |
| 4 modes | 19.71 | 68.66 |
| 5 modes | 19.72 | 68.67 |
| 8 modes | 21.75 | 77.27 |
| All 191 modes | 21.91 | 78.34 |
| All modes + wall stretching | 22.11 | 85.30 |
| **Shell** | **22.13** | **84.77** |

| Ribs (no tip rib) | Shell, z = 5 m / tip | GBT + wall stretching, z = 5 m / tip |
|---|---:|---:|
| none | 22.13 / 84.77 | 22.11 / 85.30 |
| every 3 m | 20.33 / 82.74 | 20.32 / 83.26 |
| every 1.5 m | 13.65 / 75.95 | 13.64 / 76.40 |
| every 0.75 m | 1.36 / 47.18 | 1.23 / 47.30 |

- Put into the skins instead of through a rib, the same torque twists the tip 27
  times more. Almost all of that is the section distorting near the load: the
  trailing-edge cell shears and the panels bow (right-hand panel).
- The distortional modes converge in order. Modes 1, 2 and 4 are antisymmetric and
  carry the response: mode 1 racks the whole section, modes 2 and 4 add waves in the
  trailing-edge panels. Modes 3 and 5 are symmetric (the trailing-edge panels breathe),
  so the antisymmetric skin couple does almost no work on them and they change the twist
  by about 0.05%. Eight modes give the twist 1 m from the load within about 2%. At the loaded section itself, the skins also stretch round the
  contour under the local loads. Adding that (the extensible walls) brings the tip
  within 0.7% of the shell. Classical inextensible GBT is 8% stiff there.
- Ribs confine the distortion to the bay that carries the load (middle panel, logarithmic
  above 1 mrad). The twist inboard of the last rib drops to the rigid-section line, but
  the unribbed tip bay still distorts. A rib at the load introduction is what stops it.

## Notes

- The section must be prismatic, as in shell-fem's example 20 and example 01 here. For a tapered blade, cut
  sections along the span and use them station by station.
- GBT and the shell differ in two assumptions: GBT's walls are Kirchhoff strips on
  straight facets between section points, and inextensible GBT carries no hoop
  stress. Section 3 shows where each matters.
- Linear static only. The large distortional rotations under the skin couple are
  for comparison between the models, not a physical load level.
