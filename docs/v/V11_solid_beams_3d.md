# V11 · Whole beams in 3D solid elements

Checks [R3](../r/R3_solid_section.md), [R9](../r/R9_pretwist_taper.md) and
[R12](../r/R12_initial_curvature.md) without another section code: the beam itself is solved
as a 3D solid, in CalculiX and (once run) in Abaqus, and the section model must account for its strain
energy.

## Method

`benchmarks/solid_beam_3d` extrudes a `Q8` section mesh through 20-node bricks (`C3D20R`). The
beam is clamped at the root and takes the six unit section forces at the tip, one at a time.
In a slab away from both ends the body is in its Saint-Venant state, so for every pair of
forces $i, j$

\begin{equation*}
W_{ij} = \int_{\text{slab}} \boldsymbol\varepsilon_i\cdot\boldsymbol\sigma_j\,dV
       = \int_{\text{slab}} \mathbf F_i(x)^\top\,\mathbf S(x)\,\mathbf F_j(x)\,dx ,
\end{equation*}

with $\mathbf S$ the section flexibility and $\mathbf F$ the section forces along the beam. The
left side is the program's stresses and strains at its integration points. The right side is
ASM's stations. For a uniform beam the 21 energies give the whole 6 × 6 back, couplings
included. For a tapered or twisted beam the energies are compared, with ASM's solved stations
(`taper_rates`, `initial_curvature`) and with prismatic ones, which show the size of the effect.

One deck serves both programs (`anisotropic_section_model.external.solid_beam`,
[API](../api/external.md)). The recorded energies carry the version, date, command and the
deck's SHA-256. The numbers below are CalculiX's; Abaqus has not been run on the deck yet. It is
licensed, and only its numbers for our own decks will be stored.

The slab must be far from the ends compared with the slowest decaying solution of the section
([R13](../r/R13_section_spectrum.md)). On the carbon box that solution decays over 0.38 m. With
the slab 1.3 m from each end the box's GJ was still 3 % off; at 2.7 m it is within 0.2 %.

## Results

```{include} measured/V11.md
```

Every term is in the benchmark's
[RESULTS.md](https://github.com/samhughes-fea/anisotropic-section-model/blob/main/benchmarks/solid_beam_3d/RESULTS.md).

## What it shows

- **Uniform composite beams.** The full 6 × 6 of a layered carbon rectangle and of a carbon box
  with extension–twist and bending–shear couplings agree with the 3D solid within 0.4 % on
  every term, on section meshes of one element through each wall.
- **Pretwist.** A 20° carbon strip twisted by 0.2 rad per width matches within 0.4 %, where the
  straight section is 9 to 37 % off.
- **Taper.** On thin boxes whose depth grows at a slope of 0.05 the taper raises the torsional
  energy by 14 % (aluminium) and 29 % (carbon) over the prismatic stations. ASM's solved taper
  has it within 0.4 % and 3 %. The 3D solids therefore confirm that the drop in GJ is real,
  and that OpenSG's segment law, which leaves it out, is not a reference for it
  ([V10](V10_opensg.md), [#283](https://github.com/samhughes-fea/anisotropic-section-model/issues/283)).
- **Limit.** The carbon box is where the first-order taper is weakest: 3 % on the torsional
  energy and 2 % on the axial. The second order (`taper_order=2`) must not be used there: it
  puts the torsional energy 60 % too high, because the taper is fast against the box's slow end
  zone and the expansion is asymptotic (R9 section 6).
