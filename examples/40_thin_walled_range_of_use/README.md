# 40 · Where the thin-walled engine is good enough

ASM has two section engines. The **solid engine** (`SolidSectionAnalysis`) meshes the
section in 2D. It is the general one: thick walls, sandwich cores, curved walls and the
beam's initial twist and curvature are all in it exactly
([decision 0008](../../docs/decisions/0008-one-general-engine.md)). The **thin-walled
engine** (`ThinWalledSectionAnalysis`) is the fast design engine. Each wall is a Kirchhoff
laminate on a straight mid-line, and the section keeps its shape in its own plane except
through its GBT distortion modes.

This example measures how far the thin-walled engine is from the solid one, case by case,
so that its range of use can be stated in numbers. Each case builds both engines from the
same walls (`SectionMesh.from_thin_walled` meshes the thin-walled walls ply by ply), and
compares:

- the named section terms EA, EI (flap and edge), GA (flap and edge) and GJ
  (`solid.compare.named_stiffness`: frame-free, about the tension and shear centres);
- the shear centre, as a shift over the box width;
- the lowest **distortion frequency**: the squared frequency of the section's lowest
  in-plane distortion mode at infinite wavelength. It is the eigenvalue of the GBT modes'
  transverse bending stiffness against their in-plane mass, which does not depend on how
  each engine scales its modes. A local or distortional buckling stress scales with it.

The thresholds are **1 % on a section term** and **5 % on a distortion frequency**.

![Thin-walled against solid: monolithic walls against wall thickness, sandwich walls against core thickness](figures/walls.png)

![A tube drawn as a polygon of straight walls](figures/tube.png)

![Pretwist and curvature: the largest gap in a normalised 6 × 6 term](figures/rates.png)

![Sandwich distortion mode: Kirchhoff against Mindlin walls, on a ring and on the box](figures/mindlin.png)

## The models

| Case | Walls | What varies |
|---|---|---|
| Monolithic box | 0.4 × 0.2 m on the mid-line, E-glass [0/45/−45]s | wall thickness 2.5 to 40 mm (t/D = 1/80 to 1/5) |
| Sandwich box | same box; 2 mm glass faces [0/45/−45] and their mirror, foam or balsa core; the leading web's faces unidirectional, so the shear centre moves | core 5 to 40 mm |
| Laminate symmetry | the box with 4 mm of glass, [0/45/−45]s against [0/45/−45/0] | symmetric or not |
| Tube | R = 0.2 m, 6 mm glass [0/45/−45]s; solid on the true arc (128 × 12 Q8) | 8 to 128 straight walls round it |
| Sandwich ring | the sandwich walls (one laminate) on a ring of 32 walls, R = 0.2 m: no corners | core 5 to 40 mm; Kirchhoff or Mindlin walls |
| Rates | the 4 mm glass box and a 20 mm foam sandwich box; `with_pretwist` against the solid section solved with `initial_curvature` | pretwist, flap and edge curvature, k = 0.003 to 0.03 1/m |

The foam is a PVC foam of about 100 kg/m³ (E = 105 MPa, G = 40 MPa). The balsa is
end-grain: its grain runs through the wall, so the solid engine gets its 3D material
(E₃ = 4 GPa, G₁₃ = G₂₃ = 150 MPa) and the thin-walled one the in-plane part. Every box wall
has the same ply thicknesses, so every corner is mitred and each face runs on round the
corner into the next wall's face. (A tied corner between walls of different thickness
would join one wall's faces to the other's core, and the core's softness would then show up
as a torsion and shear-centre error that is an artefact of the mesh.)

Each side of the box is split into 8 thin-walled walls, so the GBT distortion modes are
resolved; on straight walls the 6 × 6 does not depend on the split
([example 17](../17_solution_verification_gci/)).

## Results

**Monolithic walls.** Thin-walled minus solid, in % (SC/W: shear-centre shift over the
width; mode 1: lowest distortion frequency):

| t/D | EA | EI flap | EI edge | GA flap | GA edge | GJ | SC/W | mode 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1/80 | 0.00 | −0.01 | −0.01 | −0.58 | −0.19 | −0.38 | 0.00 | −2.8 |
| 1/40 | 0.00 | −0.04 | −0.03 | −0.84 | −0.29 | −0.52 | 0.00 | −2.3 |
| 1/20 | 0.00 | −0.15 | −0.10 | −1.50 | −0.54 | −0.82 | 0.00 | −2.3 |
| 1/10 | 0.01 | −0.61 | −0.42 | −3.09 | −1.19 | −1.35 | 0.00 | −2.6 |
| 1/5 | 0.02 | −2.38 | −1.69 | −6.91 | −2.91 | −2.01 | 0.00 | −2.9 |

EA and EI stay within 1 % up to t/D = 1/10; the flapwise shear stiffness is the first term
to leave 1 %, at about t/D = 1/30. The thin-walled section is always the softer: it lumps
each wall on its mid-line and leaves out the solid corner, which a thick wall fills. The
distortion frequency is within 3 % at every thickness.

**Sandwich walls**, in %:

| Core | EA | EI flap | EI edge | GA flap | GA edge | GJ | SC/W | mode 1 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| foam 5 mm | 0.00 | −0.19 | −0.13 | −1.17 | −0.87 | −0.81 | 0.13 | **64** |
| foam 10 mm | 0.00 | −0.53 | −0.35 | −1.80 | −1.23 | −0.86 | 0.19 | **128** |
| foam 20 mm | 0.00 | −1.67 | −1.12 | −3.47 | −2.10 | −0.79 | 0.34 | **229** |
| foam 40 mm | 0.00 | −5.49 | −3.82 | −7.01 | −3.38 | 0.14 | 0.59 | **336** |
| balsa 5 mm | 0.00 | −0.20 | −0.13 | −1.44 | −1.07 | −1.03 | 0.16 | **12** |
| balsa 10 mm | −0.01 | −0.54 | −0.36 | −2.42 | −1.70 | −1.35 | 0.25 | **25** |
| balsa 20 mm | −0.02 | −1.69 | −1.15 | −5.11 | −3.36 | −1.92 | 0.49 | **44** |
| balsa 40 mm | −0.04 | −5.55 | −3.91 | −12.0 | −7.31 | −2.42 | 1.07 | **54** |

The 6 × 6 of a sandwich box behaves much like that of a monolithic box of the same total
thickness: the gaps grow mainly with the wall's thickness (a 20 mm core makes a 24 mm wall,
t/D ≈ 1/8), a little more with balsa, whose core carries more of the load. The **distortion mode is where Kirchhoff walls fail**. A Kirchhoff wall
keeps its normals straight, so its faces bend together as one plate and the core never
shears. A real core does shear, and the wall's own bending stiffness falls far below
Kirchhoff's. The thin-walled distortion frequency is 64 % too high with a 5 mm foam core and
more than four times too high with 40 mm; balsa, about four times stiffer in shear, still
gives 12 % at 5 mm. A buckling stress taken from these modes is too high by the same
factor, on the unsafe side.

**Mindlin walls** (`gbt_wall_theory="mindlin"`, [R5](../../docs/r/R5_gbt.md) §3.5) let each
wall's ring bending shear, with the core's shear stiffness G_c d² / t_c from
laminate-constitutive-model. Mode 1, thin-walled minus solid, in %, Kirchhoff / Mindlin:

| Core | ring, Kirchhoff | ring, Mindlin | box, Kirchhoff | box, Mindlin |
|---|---:|---:|---:|---:|
| foam 5 mm | 20 | 2.2 | 64 | 37 |
| foam 10 mm | 40 | 3.3 | 128 | 62 |
| foam 20 mm | 80 | 4.0 | 229 | 81 |
| foam 40 mm | 157 | 3.8 | 336 | 62 |
| balsa 5 mm | 4.5 | −0.2 | 12 | 6.2 |
| balsa 10 mm | 9.4 | −0.2 | 25 | 13 |
| balsa 20 mm | 19 | −0.3 | 44 | 19 |
| balsa 40 mm | 38 | −1.0 | 54 | 6.8 |

On the ring, which has no corners, Mindlin walls bring every one of the four modes within
4 % of the solid. On the box they close half to five sixths of the gap, but mode 1 stays up
to 81 % too stiff with foam. That mode racks the box, so its corners carry the bending, and
the frame of walls joins two sandwich walls rigidly at their mid-lines. In the solid the
corner is a block of soft core with the faces running round it. Stiffening only the solid's
core with a 5 mm foam core (G₁₃, G₂₃ and E₃ a hundred times) raises its mode 1 by 64 %, the
whole Kirchhoff gap; E₃ alone, which Mindlin walls also leave out, gives 31 % of it. The corner of
two sandwich walls is a joint flexibility that walls alone cannot give. In a blade the
sandwich panels usually end on monolithic caps or bond lines; check sections where two cored
panels meet against the solid section.

**Laminate symmetry.** With the symmetric 4 mm wall the thin-walled box is within 0.7 % on
every term. With the unsymmetric [0/45/−45/0] the shear stiffness and GJ are 4.0 to 4.5 %
lower than the solid's, ten times the symmetric gap, at the same thickness. The likely
source is the wall's membrane–bending coupling B: the thin-walled engine releases the hoop
resultants N_ss and M_ss (`thin_walled.wall_stiffness`), and an unsymmetric wall couples
them to its shear flow. It is not traced yet.

**Tube drawn as a polygon**, thin-walled minus solid, in %:

| Walls | EA | EI | GA | GJ | mode 1 |
|---:|---:|---:|---:|---:|---:|
| 8 | −2.55 | −12.1 | −7.35 | −16.8 | 17.1 |
| 16 | −0.64 | −3.18 | −1.91 | −4.41 | 4.0 |
| 32 | −0.16 | −0.82 | −0.49 | −1.10 | 1.0 |
| 64 | −0.04 | −0.22 | −0.13 | −0.26 | 0.3 |
| 128 | −0.01 | −0.07 | −0.04 | −0.05 | 0.1 |

Every term converges at h², as [example 17](../17_solution_verification_gci/) found. All
terms are within 1 % from about 32 walls round the tube, which is **5 walls per radian of
turn** (a wall turning through 11° at most). Blade cuts drawn at that density or finer need
no curved wall elements.

**Pretwist and curvature.** Two different effects show up, both missing from the
thin-walled engine:

- **First-order rate couplings.** The solid section on a pretwisted beam couples shear and
  bending (F_X with M_X) to first order in the rate, which `with_pretwist` does not give;
  a curved beam couples extension and bending (N with M_X), as a curved bar's neutral axis
  moves towards the centre of curvature, and the thin-walled engine has no curvature
  modifier at all. Both grow linearly: about 0.27 k (k in 1/m) of the normalised term on
  the foam box, so under 1 % below k = 0.03 1/m.
- **In-plane flexibility of thin flat walls.** The solid section is free to distort in its
  plane, as in a long beam of constant rates; thin flat walls then bow under the turning
  of their own stresses and the section softens ([R12](../../docs/r/R12_initial_curvature.md)
  §6). This grows with (k b² / t)²: on the 4 mm glass box (flange 0.4 m) it is 1.2 % at
  k = 0.01 1/m in pretwist and 2.5 % in edge curvature, and 10 to 19 % at 0.03 1/m. On the
  20 mm sandwich box, b² / t is six times smaller and it stays below 1 %. The thin-walled
  engine keeps the section's shape, which is right where bulkheads or the neighbouring
  structure hold it.

## Range of use

From these measurements, the thin-walled engine is within 1 % on the 6 × 6 and 5 % on the
distortion modes when **all** of these hold:

| Condition | Limit |
|---|---|
| Wall thickness over box depth, monolithic or sandwich (EA, EI) | ≤ 1/10 |
| Wall thickness over box depth, for GA and GJ | ≤ 1/30 |
| Curved walls | ≥ 5 walls per radian of turn |
| Wall laminates | symmetric, or check the unsymmetric walls against the solid section |
| Sandwich walls with a foam or balsa core | 6 × 6 with any walls; distortion modes with Mindlin walls where no corner joins two sandwich walls (within 4 % on the ring); **not** where cored walls meet at a corner |
| Pretwist and curvature rates | k ≤ 0.03 1/m, and k b² / t ≤ 0.2 for the widest flat wall |

Outside them, use the solid section. The first-order rate couplings and the helical stretch
of the warping are the plan's next step.

## Checks

The script checks the reference before it uses it, then the thin-walled engine where it
should agree:

- the solid section of a 20 mm aluminium box against the exact EA and EI of a rectangle
  minus a rectangle (1e-6);
- the solid mesh converged: the thinnest glass box and the thickest foam box on a mesh
  twice as fine each way (0.3 % for glass, 2 % for foam, a tenth of the gaps measured);
- at t/D = 1/80, every thin-walled term within 1 % and the shear centre within 0.1 % of
  the width;
- the GJ gap grows with the wall thickness; Kirchhoff walls make distortion stiffer as a
  core thickens; the unsymmetric laminate's GJ gap is larger than the symmetric one's;
- the tube: the polygon's error falls at h² from 16 to 32 walls, and 128 walls are within
  0.1 % of the solid on the true arc;
- at the smallest pretwist, `with_pretwist` within 1 % of the solid section;
- the sandwich ring: Mindlin walls within 5 % on every mode, for both cores and every core
  thickness; on the ring and the box, Mindlin walls close at least 40 % of the Kirchhoff
  walls' mode-1 gap.

## Running

```bash
python examples/40_thin_walled_range_of_use/thin_walled_range_of_use.py           # solve (about 4 min)
python examples/40_thin_walled_range_of_use/thin_walled_range_of_use.py --reuse   # redraw and re-check
```

Most of the run is the solid sections solved with their rates, one sparse solve per rate.
