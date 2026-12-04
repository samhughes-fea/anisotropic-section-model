# anisotropic_section_model

The package: the properties, stress recovery and layup derivatives of one beam
cross-section. Import the public names from the package itself; module paths other
than `axes`, `section_analysis`, `thin_walled` and `solid` are internal.

```python
from anisotropic_section_model import ThinWalledSection, SolidSection, SectionStrength, axes
```

| Module | Holds | Theory |
|---|---|---|
| `thin_wall.py` | `ThinWalledSection`, `Wall`: laminate walls in the public frame B | R1, R2 |
| `solid_section.py` | `SolidSection`: 2D finite-element sections in B | R3 |
| `thin_walled/` | the thin-walled engine (engine frame): wall laws, the coupled analysis, stress recovery, layup derivatives, taper, formulation fields | R2, R7 to R9 |
| `solid/` | the solid engine: meshes, elements, the analysis, layup derivatives, taper, BECAS comparison | R3, R8, R9 |
| `section_analysis.py` | `SectionAnalysis`, the section contract 1d-fem reads | D10 |
| `section_strength.py`, `ply_failure.py` | `SectionStrength` and the ply criteria | R7, R8 |
| `torsion.py`, `gbt.py`, `beam.py` | reference beams: Benscoter and Vlasov, GBT, exact Timoshenko | R4 to R6 |
| `beamdyn.py` | `BeamDynBlade`: BeamDyn and windIO 2.0 section tables | R10 |
| `closed_form.py`, `geometry_to_properties.py` | isotropic closed forms, properties from area integrals | R1 |
| `axes.py` | the public frame B and every conversion out of it | R0 |
| `gbt_alignment.py` | aligning GBT bases of neighbouring sections (for 1d-fem) | R5 |
| `stage_log.py` | wall-clock stage reports (internal) | |

Manual: <https://samhughes-fea.github.io/anisotropic-section-model/>; the API
reference is generated from the docstrings
([U5](https://samhughes-fea.github.io/anisotropic-section-model/api/index.html)).
