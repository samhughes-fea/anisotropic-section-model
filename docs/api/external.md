# External section codes

ASM's adapters to other section codes, used for its local verification on the same mesh
([V2](../v/V2_becas_same_mesh.md), [V8](../v/V8_precomp_same_section.md), [V9](../v/V9_anba4_same_mesh.md)). Optional: nothing in
the section solvers imports them. The programs are found on the machine and never bundled;
BECAS is licensed and only a local copy, through `BECAS_HOME`, is ever run; PreComp comes
from WISDEM (`pip install wisdem`), which is not a dependency; ANBA4 (GPL-3.0) and DOLFIN run in
their own interpreter, named by `ANBA4_PYTHON`, through ASM's driver `run_anba4.py`.

```{eval-rst}
.. automodule:: anisotropic_section_model.external.becas
   :members:
```

```{eval-rst}
.. automodule:: anisotropic_section_model.external.precomp
   :members:
```

```{eval-rst}
.. automodule:: anisotropic_section_model.external.anba4
   :members:
```
