# ASM's solid section against VABS

A published VABS 4.1 run, compared on every call, and the same-mesh cases that wait for a
licence (parity check C2).

```bash
python benchmarks/vabs_same_mesh/run.py          # the published run; recorded numbers if any
VABS_PATH=/path/to/VABS VABS_VERSION=4.1 \
python benchmarks/vabs_same_mesh/run.py --vabs   # run a local, licensed VABS and record it
```

`vabs_public_reference.json` is taken from OpenSG's tests (Apache-2.0; its `_source` says what and
where). VABS's own files are never committed: its input and output go to `_work/`, which is
git-ignored. Results: [RESULTS.md](RESULTS.md); discussion: [V12](../../docs/v/V12_vabs.md).
