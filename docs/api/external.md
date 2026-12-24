# External section codes

ASM's adapters to other section codes, used for its local verification on the same mesh
([V2](../v/V2_becas_same_mesh.md), [V8](../v/V8_precomp_same_section.md), [V9](../v/V9_anba4_same_mesh.md), [V10](../v/V10_opensg.md), [V11](../v/V11_solid_beams_3d.md),
[V12](../v/V12_vabs.md)). Optional: nothing in
the section solvers imports them. The programs are found on the machine and never bundled;
BECAS is licensed and only a local copy, through `BECAS_HOME`, is ever run; PreComp comes
from WISDEM (`pip install wisdem`), which is not a dependency; ANBA4 (GPL-3.0) and DOLFIN run in
their own interpreter, named by `ANBA4_PYTHON`, through ASM's driver `run_anba4.py`; OpenSG runs in its own Python
(`OPENSG_PYTHON`, `pip install opensg`) through the driver `run_opensg.py`. VABS is licensed
and found through `VABS_PATH`; CalculiX (`ccx`, `CCX_PATH`) and Abaqus (`ABAQUS_COMMAND`) solve whole beams in 3D.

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

```{eval-rst}
.. automodule:: anisotropic_section_model.external.opensg
   :members:
```

```{eval-rst}
.. automodule:: anisotropic_section_model.external.vabs
   :members:
```

```{eval-rst}
.. automodule:: anisotropic_section_model.external.solid_beam
   :members:
```
