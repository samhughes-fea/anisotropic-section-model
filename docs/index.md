---
myst:
  html_meta:
    description: Beam-section theory for anisotropic thin-walled and solid sections, one cross-section at a time.
---

# anisotropic-section-model

<div class="asm-hero">
<p class="lead">The properties of one beam cross-section, isotropic or anisotropic:
the 6 × 6 Timoshenko and 7 × 7 Timoshenko–Vlasov stiffness, the rigid-section mass,
the shear and tension centres, warping, ply stresses and failure exposures, and their
layup derivatives, from thin-walled laminate walls or a 2D finite-element mesh. It
works on one section at a time and has no beam mesh; 1d-fem solves the beam along its
span.</p>
</div>

![Largest ply exposure at each cut of a three-cell blade for two load cases](../examples/14_blade_section_strength/figures/exposure_at_each_cut.png)

```bash
pip install "anisotropic-section-model @ git+https://github.com/samhughes-fea/anisotropic-section-model@v0.17.1"
```

The documentation is four manuals, after the structure used by large open-source
engineering codes: **U** says how to use the package, **R** derives what it
computes, **V** shows the evidence that it computes it correctly, and **D** records
how it is developed. Pages are cited by key, for example [U4], and equations by
number, (R1.4).

::::{grid} 1 2 2 2
:gutter: 3

:::{grid-item-card} U · Use
:link: u/index
:link-type: doc

Installation, a tutorial, how-to guides, the axes and strain order, defaults and
errors, and the API reference.
:::

:::{grid-item-card} R · Reference theory
:link: r/index
:link-type: doc

Thin-wall theory, the coupled section analysis, the solid section, restrained
torsion, GBT, stress recovery and layup derivatives, derived equation by equation.
:::

:::{grid-item-card} V · Validation
:link: v/index
:link-type: doc

Closed forms, BECAS on the same mesh, published BECAS and VABS results, shell models
and the worked examples, each with its tolerance and the test that keeps it in CI.
:::

:::{grid-item-card} D · Development
:link: d/index
:link-type: doc

Architecture, the package boundary and section contract with 1d-fem, workflow,
testing, releases, decisions and the tracker.
:::

::::

```{toctree}
:hidden:
:maxdepth: 2

u/index
r/index
v/index
d/index
```
