# 07 · Blade properties for OpenFAST BeamDyn and windIO

`BeamDynBlade` sweeps a blade: it cuts a `BladeGeometry` at each station, builds the
`ThinWalledSection` of every cut, and writes the beam model OpenFAST's BeamDyn reads
(a primary input file with the reference axis and twist, and a blade file with the
6 × 6 stiffness and mass at each station) and the windIO 2.0 blade fields WISDEM reads.
It reads both formats back. This example checks the conversion against files the package did
not write, runs the decks in BeamDyn, and writes a tapered blade.

![Stiffness, couplings and mass along the tapered blade](figures/tapered_blade_properties.png)

```bash
python examples/07_beamdyn_windio_export/beamdyn_windio_export.py
BEAMDYN_DRIVER=/path/to/beamdyn_driver python examples/07_beamdyn_windio_export/beamdyn_windio_export.py
python examples/07_beamdyn_windio_export/beamdyn_windio_export.py --reuse   # redraw only
python examples/07_beamdyn_windio_export/beamdyn_windio_export.py --iea15   # the IEA 15 MW files, printed only
```

The files come from [`_shared/made_up_blade.py`](../_shared/made_up_blade.py): a made-up 60 m
blade of six fibres per station, prebent, swept and twisted, with all 21 stiffness terms.
The script writes it as a windIO file and as a BeamDyn deck in OpenFAST 4's format, from
separate sums and without this package.

`--iea15` makes the same comparison on the IEA 15 MW reference turbine's own two files. They
(public, Apache-2.0) are downloaded from the
[IEA-15-240-RWT repository](https://github.com/IEAWindTask37/IEA-15-240-RWT) at a fixed
commit into `data/reference/`, which git ignores. The option prints its checks and stores
nothing, because results for published blades are not kept in this repository. The BeamDyn runs need OpenFAST's
`beamdyn_driver` (`cmake .. && make beamdyn_driver` in an OpenFAST checkout, 4.x or
5.x); without it they are skipped.

## Using it

```python
from anisotropic_section_model import BeamDynBlade

blade = BeamDynBlade.from_geometry(geo, laminates, z=np.linspace(0.0, 20.0, 11))
blade.write("blade_BeamDyn.dat", damping=[3e-3] * 6)   # + blade_BeamDyn_blade.dat
blade.write("blade_BeamDyn.dat", version=4)            # for OpenFAST 3 and 4
blade.write_windio("blade.yaml")                       # components.blade fields
blade.stiffness, blade.mass, blade.key_points, blade.twist, blade.eta
```

`laminates` can be a function of z, for layups that change along the span. Sections
you already have (from `from_blade_mesh`, say) go through `BeamDynBlade.from_sections`.

## Axes

BeamDyn's blade frame has X towards the suction side, Y towards the trailing edge and Z
along the span, and each station's matrices are about the reference (pitch) axis in the
chord-aligned frame that BeamDyn turns by the initial twist. That is the geometry
kernel's blade frame B, the package's public frame, so the export only takes the twist
off the section's matrices. The kernel's twist input (`Station(twist=...)`, nose up)
turns the leading edge towards the suction side and BeamDyn's twist towards the pressure
side, so the twist changes sign; a section cut at any twist gives the same local matrices
(`tests/test_beamdyn_export.py`). The kernel's cut and its offsets are in its Cartesian
order (x towards the trailing edge, y towards the suction side), a mirror image of B:
`axes.point_from_swapped` turns an offset into B's (X, Y).

windIO 2.0's `elastic_properties` are the same numbers: WISDEM writes them into BeamDyn
unchanged. In the IEA 15 MW files, K44 is the edgewise and K55 the flapwise bending
stiffness, `cm_y` is the mass centre's distance towards the trailing edge, and
`i_edge`, `i_flap` and `i_cp` are BeamDyn's M44, M55 and −M45.
<!-- blade-numbers: public-inputs, no blade number here, only the windIO version -->

## Results

| Check | Result |
|---|---|
| Made-up blade, windIO file → BeamDyn, against its deck (13 stations, 21 key points) | stiffness, reference axis and twist the same; mass to 1.5e-16 of the largest entry |
| The made-up blade's deck read and rewritten (OpenFAST 4 and 5 formats) | read back bit for bit |
| BeamDyn (OpenFAST 5.0.0), 10 kN flapwise tip load on the made-up blade | 4.1136 m tip deflection from its deck and from the deck written from windIO |
| BeamDyn against `TimoshenkoBeam` on the section: 20 m blade, 12° twist, off the pitch axis, 20° caps (all strains coupled), six tip loads and self-weight in three directions | largest tip difference 1.7e-5 of the tip motion; the axial and moment loads agree to 3e-8, and the rest is BeamDyn's geometric nonlinearity, which grows with the load |

The tapered blade (NACA 0030, 2 m chord, 10° twist at the root to NACA 0018, 1 m, 0° at
the tip; 0.4 m prebend; 2D-CN layout with carbon caps at 15° thinning from 12 mm to
7 mm) is written to [`data/tapered_BeamDyn.dat`](data/tapered_BeamDyn.dat),
[`data/tapered_BeamDyn_blade.dat`](data/tapered_BeamDyn_blade.dat) (OpenFAST 5) and
[`data/tapered_windio.yaml`](data/tapered_windio.yaml). Its caps at the same angle in
both skins give an extension-twist coupling of 0.25 to 0.30 (K36 / √(K33 K66)); the
flapwise bending-twist coupling would need opposite angles.

## Limitations

- Sections are cut normal to z; BeamDyn takes them normal to its curved reference
  axis. The difference is second order in the slope of the prebend and sweep.
- BeamDyn's reference axis here passes through the stations' pitch-axis points (one
  member, the stations as key points). Trapezoidal quadrature between few stations is
  coarse, so compare `refine=1` with `refine=2` on your own blade.
- The windIO export holds the beam fields only (reference axis, twist, elastic
  properties); merge them into a turbine file for WISDEM. windIO requires
  `structural_damping`, which is written only if given.
