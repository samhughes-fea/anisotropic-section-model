# ASM's solid section against OpenSG: same mesh, tapered and pretwisted segments

OpenSG (Bagla, Camarena and Yu; Purdue University; Apache-2.0) computes a beam's law from a
structure genome: a 2D cross-section, as ASM's `solid.SolidSectionAnalysis` does, or a 3D
segment of a beam whose section changes along the span. This benchmark is check C3 of the
parity plan. It has two parts:

- **Same mesh.** Four `Q4` sections (`opensg_cases.SECTIONS`): an aluminium rectangle, a carbon ply
  at 30°, an unsymmetric layered rectangle and a closed composite box with extension-twist
  and bending-shear couplings. Both codes integrate `Q4` with 2 x 2 points, so the 6 x 6 and
  the mass must agree to round-off.
- **Segments** (`opensg_cases.SEGMENTS`). The section's `Q4` mesh is extruded through 8-node
  hexahedra along the beam, with its depth growing linearly or the section turning.
  OpenSG solves the segment with its end faces held at their own 2D solutions and the
  interior free, so its result is the law of the whole segment, not of a station. ASM's
  station flexibilities are folded into the same segment law (`run.segment_law`), and the
  classical laws are compared.

```bash
python benchmarks/opensg_same_mesh/run.py                 # compare with the recorded numbers, rewrite RESULTS.md
OPENSG_PYTHON=/path/to/opensg-env/bin/python \
python benchmarks/opensg_same_mesh/run.py --opensg        # rerun OpenSG (about 2 minutes) and record it
pytest tests/test_benchmark_opensg.py                     # the segments are marked slow
```

OpenSG runs in its own environment (`pip install opensg`, Python 3.11 or newer).
`anisotropic_section_model.external.opensg` writes its yaml, runs our driver `run_opensg.py`
there (it calls OpenSG's public `msg_homo`) and reads the numbers back as JSON at full precision.
Nothing in ASM imports OpenSG. `opensg_reference.json` holds only OpenSG's numbers, with the
version, date, command and SHA-256 of every input. A test fails if the writer would now write
anything else, so a changed input is rerun (`--opensg`, `golden-change`) and never silently stale.
`_work/`, where the yaml and OpenSG's output go, is git-ignored.

`recovery.py` adds the stresses under each section force, a uniform temperature change and three
failure criteria on ANBA4's ten `T6` meshes; `--opensg` reruns it (about 2.5 minutes) and its
numbers are in `opensg_recovery_reference.json` and [RECOVERY_RESULTS.md](RECOVERY_RESULTS.md).
The thin-walled section is compared with OpenSG's shell walls in `benchmarks/opensg_same_walls`.

## Results

See [RESULTS.md](RESULTS.md), which `run.py` writes, and [V10](../../docs/v/V10_opensg.md).
On the same mesh every term agrees to 1e-14 (8e-14 on the box), and so does a prismatic segment
on OpenSG's aperiodic route. The extension-twist coupling of a pretwisted strip agrees to 3e-4,
and the tapered homogeneous strips' classical terms to 0.3 %. On the thin boxes, ASM's solved taper puts GJ
12 to 24 % below OpenSG's segment at a depth slope of 0.05, while the prismatic stations are
within 0.8 %. An independent hex8 model under a tip torque agrees with ASM's solved taper to 0.5 %, so the
drop is physical and OpenSG's segment law (uniform twist, prismatic end warping) misses it
(#283). Only the boxes' prismatic stations are gated.

Curvature is not checked: OpenSG 2.4.0 takes no initial curvature for a 2D section, and its
segments are solved in a straight frame.
