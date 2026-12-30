# 42 · Taper

A tapered beam is not a row of prismatic sections. Where the depth changes, the caps run at
an angle to the beam axis, so they carry part of the shear force and the webs carry less.
The same forces then strain the beam differently from a prismatic beam with the same local
section ([R9](../../docs/r/R9_pretwist_taper.md)). ASM has three models of this. All work
station by station, from two cuts a short distance apart:

- **Resal** (`SectionTaper.coupling` and `shear`, R9.4): each inclined fibre stretches under the shear
  strains, and the section warps as the prismatic one does. Before contract 3.26 `with_taper` added this alone.
- **First order** (`thin_walled.taper.section_taper`, `solid.taper.solid_section_taper`, added
  with `SectionAnalysis.with_taper`, R9 section 3.11): the section solved on its tapered beam, to first order in the taper.
- **Solved** (`SolidSectionAnalysis.between`, or `SolidSectionAnalysis(taper_rates=)`, R9
  section 3.5): the 2D section's warping is solved on the tapered beam, with its free,
  inclined surfaces.

This example checks each model where the answer is known and measures where they part.

![Taper: the homogeneous strip, the layered strip, and boxes with different webs](figures/taper.png)

## The models

| Part | Section | Reference |
|---|---|---|
| 1 | Thin aluminium box, 0.3 × 0.15 m on the mid-line, 2 mm walls; depth rate h'/h from −0.033 to −0.33; thin-walled engine | closed form (R9.5), tapered-beam shear strain (Megson) |
| 2 | Strip of unit width, depth 1 at the clamp, length 6, losing 1/16 to 1/4 of its depth; E = 1, ν = 0 | plane-stress Q8 model of the whole cantilever (48 × 10 elements), energy of the slab from 1.5 to 4.5 under a unit tip shear |
| 3 | The same strip, losing 1/8 of its depth, with faces of E = 1 (each 10 % of the depth) on a core of E = 1 to 0.01 | the same plane-stress model with the layers |
| 4 | Boxes meshed in 2D from their walls (`SectionMesh.from_thin_walled`): aluminium with webs as thick as the caps or thinner, CFRP (T300/5208) with UD walls, UD caps on ±45° webs, and [0/45/−45] caps on [45/−45/0] webs | solved against Resal and the first order |

In parts 2 and 3 each model's flexibility gives the beam energy ½ ∫ Fᵀ S(x) F dx over the
slab, which is compared with the plane-stress energy of the same slab. The slab is far
enough from the clamp and the tip for their end effects to have died out: the prismatic
strips match it to 1.5e-7, and the softest core to 5e-5.

## Results

**1. A thin box of varying depth.** Resal's coupling is exactly the closed form (R9.5) and
nothing else: the bending–shear coupling −(h'/h) EI_YY and its square on the shear
stiffness, to 1e-11. The webs' shear strain under F_X = 1 kN and M_Y = 5 kN m is the
tapered-beam formula (F_X + (h'/h) M_Y) / GA to 1e-4, even at h'/h = −1/3. At
h'/h = −0.13 the webs strain a third as much as a prismatic box's (3.2e-5 against 9.6e-5);
at −1/3 the caps carry more than all the shear force and the webs' strain changes sign.
The closed form leaves out that the webs bend. The first order counts it, and its coupling is 6.9 % larger; the 2D section's
(part 4, first row) is 6.6 % larger.

**2. A homogeneous tapered strip.** Energy of the slab, relative to the plane-stress model:

| depth lost | solved | first order | prismatic stations | Resal | coupling, solved / Resal |
|---:|---:|---:|---:|---:|---:|
| 1/16 | +2.7e-7 | −2.7e-5 | +5.8e-4 | −6.3e-4 | 0.500 |
| 1/8 | +1.6e-7 | −1.1e-4 | +1.1e-3 | −1.3e-3 | 0.500 |
| 1/4 | +2.5e-7 | −4.3e-4 | +1.8e-3 | −2.5e-3 | 0.500 |

The solved stations are exact to first order. Resal overshoots by about as much as the
prismatic stations undershoot, because its coupling is twice the true one: on a solid
section the inclined surfaces carry a normal stress that the fibre model has no room for. The first order has the solved coupling, and its
error falls with the square of the taper.

**3. A layered strip.** Taper 1/8, the error as a share of the change the taper makes (the
prismatic stations' error):

| core E / face E | solved | first order | Resal |
|---:|---:|---:|---:|
| 1 | 0.0 % | 10 % | 116 % |
| 0.5 | 0.0 % | 7 % | 77 % |
| 0.1 | 0.1 % | 2 % | 18 % |
| 0.01 | 0.6 % | 0.3 % | 2 % |

The solved stations have the layered strip's energy to 2e-7 down to a core of half the
faces' modulus, and 5e-6 at a tenth. On the softest core they miss 0.6 % of the taper's
effect, which grows as the square of the taper (−1.5e-5, 7.2e-5 and 3.3e-4 of the energy
at tapers of 1/32, 1/16 and 1/8): a second-order remainder, which R9 section 6 leaves out.
They used to miss 4 to 6 % at first order, because the tapered solve was never called
(bug log SM-002, [#150](https://github.com/samhughes-fea/anisotropic-section-model/issues/150)).
Resal gets better as the core softens. A soft core is a web that carries little bending, so
the faces act as inclined caps, the case Resal is exact for.

**4. Boxes.** Solved coupling over Resal's, at h'/h = −0.1, −0.01 and −0.001:

| box | −0.1 | −0.01 | −0.001 |
|---|---:|---:|---:|
| aluminium, walls 2 mm | 1.074 | 1.066 | 1.066 |
| aluminium, walls 0.5 mm | 1.447 | 1.068 | 1.066 |
| aluminium, caps 2 mm, webs 0.5 mm | 1.013 | 1.013 | 1.013 |
| aluminium, caps 2 mm, webs 0.2 mm | 1.004 | 1.004 | 1.004 |
| aluminium 0.2 × 0.12 m, walls 0.5 mm | 1.074 | 1.034 | 1.034 |
| CFRP, UD caps and webs | 1.046 | 1.042 | 1.042 |
| CFRP, UD caps, ±45° webs | 1.017 | 1.020 | 1.020 |
| CFRP, [0/45/−45] caps, [45/−45/0] webs | 1.194 | 1.194 | 1.194 |

Resal agrees with it where the webs carry little: webs much thinner than the caps. The two
part by 2 to 7 % on the other aluminium and UD boxes, the same at every wall thickness as
the taper shrinks, so the difference is a first-order effect of the webs. The [0/45/−45]
caps couple extension and shear, which Resal's fibre model (only the axial stiffness
enters, R9 A2) leaves out, and there the two part by 19 %. At h'/h = −0.1 the thinnest
walls show the second-order terms. Before #150 was fixed the solved coupling sat 0 to 11 %
*below* Resal. The first order has the solved coupling of all eight boxes, to 1e-4 at the smallest taper.

## What it means

- `with_taper` will do for thin-walled, solid and layered sections. On fast tapers use the solved stations, which count more than the
  first order.
- A taper read from an old file of nine numbers holds Resal's coupling. It doubles the
  coupling of a solid strip, and lacks that of bending with twist, which these symmetric sections do not show.
- For a box with stiff or coupled webs, Resal is up to 19 % low in the coupling. The
  taper's effect itself is small next to the section's own stiffness (1e-3 to 6e-2 of the
  energy here), so a few per cent of it is usually well below other modelling errors.

## Running

```bash
python examples/42_taper/taper.py           # solve, about 100 s
python examples/42_taper/taper.py --reuse   # re-check from data/results.json
```

## Checks

61 checks: the closed forms of part 1, and the first order over Resal there against the 2D box to 1 %; the solved strip energy to 1e-6, the prismatic and
Resal strips off by more than 4e-4, the coupling ratio 0.5 to 2e-3, and the first order with the solved coupling to 2e-3 and under a fifth of Resal's error; the layered strips'
energy to 1e-5 down to a core of a tenth, and under 1 % of the taper's effect on the
softest; every box within 25 % of Resal with the same ratio at two small tapers (first
order), the box with 0.2 mm webs within 1 %, and the aluminium ratio the same at two wall
thicknesses, and the first order the same as solved to 1e-3.

## References

- R9: [Station modifiers: pretwist and taper](../../docs/r/R9_pretwist_taper.md).
- T. H. G. Megson, *Aircraft Structures for Engineering Students*, 6th ed., 2017: shear of
  tapered beams.
