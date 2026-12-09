# 45 · The section contract

`SectionAnalysis` is what ASM hands a beam code for one section at one station. It is in
frame B (beam axis Z; X flapwise, Y edgewise; BeamDyn's order), per unit length, about the
beam reference axis, with no mesh or shape functions. `SECTION_API_VERSION` (now 3.4)
versions it, and [D10](../../docs/d/D10_package_boundary.md) lists every field. This
example builds one aluminium channel four ways and checks what a beam code may rely on.

![Four builders of one channel, and the channel on and off the axis and twisted](figures/section_contract.png)

## The model

An aluminium 6061-T6 channel: web 200 mm deep along X, flanges 60 mm wide towards +Y,
3 mm walls (mid-line), centroid on the reference axis. It is built four ways:

| Builder | From |
|---|---|
| `SectionAnalysis.from_isotropic` | the classical constants of `channel_properties` (A, I, J_t, shear centre) with E, G and ρ |
| `SectionAnalysis.from_thin_walled` | `ThinWalledSectionAnalysis` of the three walls |
| `SectionAnalysis.from_solid` | `SolidSectionAnalysis` of the walls meshed in 2D (8 elements along, 2 rows through each wall) |
| `SectionAnalysis.from_matrices` | a 6 × 6 stiffness and 6 × 6 mass and nothing else, as from a BeamDyn file, windIO or VABS; here the thin-walled section's own |

The same channel is then built with its centroid at (X, Y) = (0.1, 0.05) m, and twisted by
20°.

## Results

**Four builders, one section** (classical terms, then the 6 × 6 shear terms):

| | EA [N] | EI_XX [N m²] | EI_YY [N m²] | G J_t [N m²] | GA_X [N] | GA_Y [N] | Y_sc [mm] |
|---|---:|---:|---:|---:|---:|---:|---:|
| `from_isotropic` | 6.614e7 | 2.142e4 | 3.859e5 | 74.60 | 2.07e7 | 2.07e7 | −30.536 |
| `from_thin_walled` | 6.614e7 | 2.142e4 | 3.859e5 | 74.60 | 1.40e7 | 4.43e6 | −30.533 |
| `from_solid` | 6.614e7 | 2.144e4 | 3.860e5 | 76.02 | 1.42e7 | 4.59e6 | −30.497 |
| `from_matrices` | 6.614e7 | 2.142e4 | 3.859e5 | 74.60 | 1.40e7 | 4.43e6 | −30.533 |

- **Axial, bending and torsion.** The thin-walled section reproduces the classical
  constants: EA, EI and G J_t = G Σ b t³ / 3 to 1e-12, and the shear centre to 8e-5. The
  solid section adds what the wall thickness adds: 0.05 % on EI and 1.9 % on G J_t, where
  the corners are solid.
- **Mass.** m, I_XX, I_YY and I_p are the same to round-off from every builder.
- **Shear.** `from_isotropic` puts κ G A with κ = 5/6 on both shear terms. That is a solid
  section's rule, not a thin-walled one's: the channel's flapwise shear is carried by the
  web alone, so its GA_Y is 4.7 times too high. For thin-walled sections, build from the
  walls.

**The centres a 6 × 6 implies.** `from_matrices` gets back the classical stiffness and the
shear, tension and mass centres from the two matrices alone, to 1e-10. The twist term of
the 6 × 6 about the centroid, K[5, 5] = 1.315e4 N m², is not G J_t (74.6 N m²). It is
G J_t + GA_X Y_sc², because the twist is about the reference axis, 30.5 mm from the shear
centre. The classical stiffness keeps G J_t. `from_matrices` carries no Benscoter,
second-order or GBT data, so elements that need them can refuse such a section.

**The reference axis and the twist.** Built 0.1 m and 0.05 m off the axis, the tension and
mass centres move by exactly the offset, the shear centre with them, and EA is unchanged.
`from_matrices` finds the same shear centre from the moved matrices. Built twisted by 20°,
`axes.to_beamdyn_frame(K, 20)` gives back the untwisted stiffness and mass matrices to
1e-14. The opposite sign does not: the twist is the kernel's θ, BeamDyn's sign.

**The guards.** The section's `frame` is `"B"`. `axes.to_engine` and `axes.from_engine`
are exact inverses: they are signed permutations, and the solvers' engine frame is a
reflection of B. A copy that a beam code has re-signed into its own frame (here
`dataclasses.replace(sa, frame="1d-fem")`) is refused by `with_pretwist` and `with_taper`,
so a station modifier is never applied in the wrong frame or a conversion done twice.

## Running

```bash
python examples/45_section_contract/section_contract.py           # about 5 s
python examples/45_section_contract/section_contract.py --reuse   # re-check from data/results.json
```

## Checks

48 checks:
- the four builders against the closed forms and each other;
- the `from_matrices` round trip and the centres it finds;
- the shear-centre transfer in K[5, 5];
- the off-axis and twisted channels;
- the contract version, the frame and the refusals.

## References

- [D10, Package boundary and the section contract](../../docs/d/D10_package_boundary.md).
- `closed_form.channel_properties` (thin-walled channel constants).
