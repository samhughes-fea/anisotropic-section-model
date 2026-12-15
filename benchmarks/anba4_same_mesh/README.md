# ASM's solid section against ANBA4 on the same meshes

`solid.SolidSectionAnalysis` and ANBA4 (Morandini et al. 2010; https://github.com/ANBA4/anba4)
solve the same prismatic cross-section problem by different routes: ASM solves Giavotto's
equations for the warping, ANBA4 builds the Saint-Venant solutions from Jordan chains of the
section operator. On the same mesh, with the same element and materials, they should give the
same 6 x 6, mass matrix, centres and 3D stresses to round-off. This benchmark checks that on
ten sections: the BECAS user guide's squares S1, S2 and S3 at 22.5 deg and half tube C2, the
Chen et al. aluminium tube and the Yu et al. composite pipe (`../vabs_becas`), and the layered
cylinder, the CUS and CAS boxes and the MH-104-style blade section (`../becas_same_mesh`).

ANBA4 meshes are straight-sided triangles with quadratic Lagrange elements. Each case's mesh is
cut into straight `T6` triangles by `anisotropic_section_model.external.anba4.straight_t6`, and
both codes solve that mesh; both integrate every term exactly on it.

```bash
python benchmarks/anba4_same_mesh/run.py            # rewrites RESULTS.md and results.json
ANBA4_PYTHON=/path/to/env/bin/python ANBA4_VERSION=<commit> \
  python benchmarks/anba4_same_mesh/run.py --anba4  # also runs ANBA4, rewrites anba4_reference.json
pytest tests/test_benchmark_anba4_same_mesh.py
```

ANBA4 needs DOLFIN 2019 (legacy FEniCS), so it runs on Linux or macOS (on Windows, in WSL), in
its own environment, never ASM's:

```bash
micromamba create -p ./anba4-env -c conda-forge "fenics=2019.1.0" "mshr=2019.1.0" python=3.9
git clone https://github.com/ANBA4/anba4 && ./anba4-env/bin/pip install -e anba4
export PKG_CONFIG_PATH=$PWD/anba4-env/lib/pkgconfig PATH=$PWD/anba4-env/bin:$PATH
```

`run.py --anba4` writes each mesh with `external.anba4.write_anba4` (JSON: vertices, cells,
materials in ANBA4's axes, fibre and plane angles, loads), runs ASM's driver
`external/run_anba4.py` in that interpreter, and keeps only ANBA4's numbers: the 6 x 6, the
mass matrix and the cell-mean stresses at up to 96 cells per case, for one general load with
all six section forces, in section and material axes. `anba4_reference.json` records under
`_provenance` the ANBA4 commit, the DOLFIN and Python versions, the date and the command, and
under each case a fingerprint of the input; a test fails if the writer would now write another
input, so the numbers are rerun rather than silently stale. No ANBA4 code enters this
repository (`_work/` is git-ignored).

## What the comparison shows

ANBA4 commit 9204862 with DOLFIN 2019.1.0 was run on all ten cases (`RESULTS.md`):

| quantity | largest difference over the ten cases |
| --- | --- |
| 6 x 6, scaled `|dK_ij| / sqrt(K_ii K_jj)` over all 36 terms | 1.2e-9 (MH-104); 2e-12 or better on the other nine |
| mass matrix, scaled likewise | 3e-14 |
| shear and tension centres, over the section size | 8e-12 |
| cell-mean stresses, section and material axes, over the largest stress | 5e-10 (MH-104); 1e-11 or better on the other nine |

Refined (each cell cut 2 x 2 and 4 x 4), ANBA4's 6 x 6 converges at second order on ASM's
converged quadratic-quadrilateral one (pipe 6.4e-3 -> 3.8e-4, CUS box 3.5e-3 -> 2.0e-4, CAS box
3.2e-3 -> 1.8e-4, scaled), while the two codes stay equal to round-off on every refined mesh.

The adapter's angle conventions are fixed by ANBA4: flipping the fibre angle or the plane angle
moves the composite pipe's 6 x 6 off ANBA4's by 8 % and 41 % (scaled).

ANBA4 models straight, prismatic sections only: twist, curvature, taper and thermal loads are
not checked here (they are checked against VABS and OpenSG).

## Provenance

- ANBA4: Morandini M., Chierichetti M., Mantegazza P., *Characteristic behavior of prismatic
  anisotropic beam via generalized eigenvectors*, IJSS 47(10) (2010) 1327-1337; its verification
  against VABS: Feil R., Pflumm T., Bortolotti P., Morandini M., Composite Structures 253 (2020)
  112755. GPL-3.0, https://github.com/ANBA4/anba4.
- The sections' sources are in `../vabs_becas/README.md` and `../becas_same_mesh/README.md`.
