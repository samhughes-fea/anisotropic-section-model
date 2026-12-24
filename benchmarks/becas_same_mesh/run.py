"""ASM's solid section against BECAS on the same meshes: the full 6 x 6, the mass matrix and both centres.

    python benchmarks/becas_same_mesh/run.py            # ASM; BECAS too where it is available
    python benchmarks/becas_same_mesh/run.py --becas    # fail if BECAS cannot be run

Cases (``becas_cases.py``): BECAS's own validation meshes (``EXAMPLES``, needs ``BECAS_HOME``) and
the composite sections built here (``BUILT``), written to BECAS input with ASM's adapter
``anisotropic_section_model.external.becas``.

BECAS is licensed and never part of this repository. With ``BECAS_HOME`` set and MATLAB or
GNU Octave on ``PATH`` (or ``BECAS_RUNTIME`` naming one), each case is run through BECAS with
the adapter's driver ``run_becas.m`` and the resulting numbers are stored in
``becas_reference.json`` (numbers only, no BECAS files), with their provenance under
``_provenance``: BECAS's version (set ``BECAS_VERSION`` from your copy; BECAS does not report
it), the runtime's version, the date, this command, and the SHA-256 of each built case's
input as our writer wrote it. Without BECAS the stored numbers are used, so ``RESULTS.md`` can be
regenerated and ``tests/test_benchmark_becas_same_mesh.py`` can gate the built cases anywhere.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import shutil
import sys
import tempfile
import time
from pathlib import Path
from typing import Dict, Optional

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.append(str(HERE.parent / "vabs_becas"))

from anisotropic_section_model.axes import _mass_matrix_swapped  # noqa: E402
from anisotropic_section_model.solid import SolidSectionAnalysis  # noqa: E402

from anisotropic_section_model.external.becas import (  # noqa: E402
    becas_home,
    becas_runtime,
    read_becas_results,
    read_vabs_point,
    read_vabs_timoshenko,
    run_becas,
    write_becas,
)
from becas_cases import BUILT, EXAMPLES, example  # noqa: E402
from becas_interpolation import mass_properties as mass_as_becas  # noqa: E402
from becas_published import USER_GUIDE  # noqa: E402
from reference import BECAS_FROM_ASM, PUBLISHED  # noqa: E402

REFERENCE = HERE / "becas_reference.json"
WORK = HERE / "_work"                     # generated BECAS input and output (git-ignored)
INPUT_FILES = ("N2D.in", "E2D.in", "EMAT.in", "MATPROPS.in")
#: BECAS order -> VABS Timoshenko order: VABS [F1 F2 F3 M1 M2 M3] = BECAS [N Vx Vy Mz Mx My]
VABS_FROM_BECAS = [2, 0, 1, 5, 3, 4]
#: a term counts as a coupling worth comparing when |K_ij| / sqrt(K_ii K_jj) exceeds this
SIGNIFICANT = 1e-6
#: The ``BECASresults.txt`` shipped in some example folders belongs to another folder's input.
#: Case -> folder whose shipped results were made on this case's input, found by running ASM
#: on every example mesh (agreement to 1e-11 against the right one, tens of % against the
#: folder the file sits in): S2_1's file is the E1/E2 = 10 square (S2_10), and the 22.5 and 45
#: deg squares' files are the 0 deg square's.
SHIPPED_RESULTS = {"S1": "S1", "S2_10": "S2_1", "S3_0": "S3_0", "C1": "C1", "C2": "C2", "C4": "C4"}
NOTES = {
    "S1": "S1's shipped result was made with G = 41.667; its MATPROPS.in now holds G = E / 2.4 = "
          "41.6667. The shear and torsion terms (proportional to G) differ by -8.0e-6 = "
          "41.6667 / 41.667 - 1; the terms that depend only on E agree to 1e-9.",
    "S2_10": "Compared with the BECASresults.txt in BECAS's S2_1 folder: that file is the E1/E2 = 10 "
             "result (S2_1's two materials are identical).",
    "S3_22.5": "The BECASresults.txt in this folder is the 0 deg square's result, so it is not used.",
    "S3_45": "The BECASresults.txt in this folder is the 0 deg square's result, so it is not used.",
    "T1": "User-guide table: the rows labelled K26 and K35 are swapped (becas_published.py).",
    "T2": "BECAS's T2 MATPROPS.in swaps G13 / G23 and nu13 / nu23 of orthotropic #1 relative to "
          "T3 and the user guide's table; ASM uses the file as given.",
    "C3_1": "User-guide table: columns relabelled (becas_published.py); VABS on the same mesh is "
            "the full-precision check.",
}


def input_sha256(folder: Path) -> str:
    """SHA-256 over the four BECAS input files our writer wrote in ``folder``, in a fixed order:
    the exact input BECAS ran on, as recorded, with ``\n`` line ends (Python writes ``\r\n`` on Windows)."""
    h = hashlib.sha256()
    for name in INPUT_FILES:
        h.update((Path(folder) / name).read_bytes().replace(b"\r\n", b"\n"))
    return h.hexdigest()


def input_fingerprint(folder: Path) -> Dict:
    """What identifies the input across machines, for the test that the recorded numbers still
    describe it. The SHA-256 cannot: the writer prints reals at 17 digits so BECAS gets the
    exact doubles, and their last bits follow the platform's maths library (MH104's wall angles
    differ in the 17th digit with and without AVX-512), while many MH104 coordinates sit on a
    rounding boundary at 12 or 13 digits, so no rounding is stable either. Per file: the SHA-256
    of the integer tokens (ids, connectivity, material numbers), which are exact, and three
    sums of the real tokens (plain, absolute, weighted by position), compared to a relative
    1e-10, which any change to the writer or the case moves."""
    out: Dict = {}
    for name in INPUT_FILES:
        ints, reals = [], []
        for token in (Path(folder) / name).read_text().split():
            (ints if token.lstrip("+-").isdigit() else reals).append(token)
        x = np.array([float(t) for t in reals])
        w = np.arange(1, len(x) + 1)
        out[name] = {"ints_sha256": hashlib.sha256(" ".join(ints).encode()).hexdigest(),
                     "reals": len(x),
                     "sums": [float(x.sum()), float(np.abs(x).sum()), float((w * x).sum())]}
    return out


def fingerprints_match(a: Dict, b: Dict, rtol: float = 1e-10) -> bool:
    """Whether two :func:`input_fingerprint` results describe the same input."""
    if set(a) != set(b):
        return False
    for name in a:
        fa, fb = a[name], b[name]
        if fa["ints_sha256"] != fb["ints_sha256"] or fa["reals"] != fb["reals"]:
            return False
        scale = max(abs(fa["sums"][1]), 1.0)
        if not np.allclose(fa["sums"], fb["sums"], rtol=rtol, atol=rtol * scale):
            return False
    return True


def provenance(stored: Dict, ran_on: list) -> Dict:
    """``_provenance`` for ``becas_reference.json`` after BECAS has run on ``ran_on``."""
    prov = dict(stored.get("_provenance", {}))
    prov.pop("note", None)                # it described the run being replaced
    first = stored[ran_on[0]] if ran_on else {}
    prov.update(program="BECAS", version=first.get("program_version", "") or prov.get("version", ""),
                runtime=first.get("runtime", "") or prov.get("runtime", ""),
                recorded=datetime.date.today().isoformat(),
                command="python benchmarks/becas_same_mesh/run.py --becas",
                driver="src/anisotropic_section_model/external/run_becas.m")
    hashes = dict(prov.get("input_sha256", {}))
    prints = dict(prov.get("input_fingerprint", {}))
    for c in ran_on:
        if c in BUILT:
            hashes[c], prints[c] = built_input_identity(c)
    prov["input_sha256"] = hashes
    prov["input_fingerprint"] = prints
    return prov


def built_input_identity(case: str):
    """``(input_sha256, input_fingerprint)`` of the BECAS input our writer writes today for
    built case ``case``."""
    with tempfile.TemporaryDirectory() as tmp:
        folder = write_becas(BUILT[case](1), Path(tmp) / case)
        return input_sha256(folder), input_fingerprint(folder)


def mesh_for(case: str):
    return example(case) if case in EXAMPLES else BUILT[case](1)


def becas_input(case: str, mesh) -> Path:
    if case in EXAMPLES:
        # BECAS changes into its input folder: run it on a copy, never inside BECAS_HOME
        dest = WORK / case
        dest.mkdir(parents=True, exist_ok=True)
        for name in ("N2D.in", "E2D.in", "EMAT.in", "MATPROPS.in"):
            shutil.copyfile(becas_home() / "examples" / case / name, dest / name)
        return dest
    return write_becas(mesh, WORK / case)


def asm(mesh) -> Dict:
    t = time.perf_counter()
    a = SolidSectionAnalysis(mesh)
    p = BECAS_FROM_ASM
    # BECAS needs a density: ``write_becas`` gives a material without one 1.0, so there is no
    # mass to compare on such a mesh
    dense = all(m.rho > 0.0 for m in mesh.materials.values())
    return dict(K=a.stiffness[np.ix_(p, p)].tolist(),
                M=_mass_matrix_swapped(a.mass_properties).tolist() if dense else None,
                M_as_becas=_mass_matrix_swapped(mass_as_becas(mesh)).tolist() if dense else None,
                shear_centre=list(a.shear_centre),
                tension_centre=list(a.tension_centre), seconds=time.perf_counter() - t,
                elements=len(mesh.elements), nodes=int(mesh.nodes.shape[0]), dof=a.n_dof,
                kinds=sorted(set(mesh.kinds)))


def compare(K, R) -> Dict:
    """Term by term ``K / R - 1`` on the significant terms of ``R``, and the largest
    difference scaled by the diagonal, ``|K_ij - R_ij| / sqrt(R_ii R_jj)``, over all 36."""
    K, R = np.asarray(K, float), np.asarray(R, float)
    d = np.sqrt(np.abs(np.outer(np.diag(R), np.diag(R))))
    scaled = np.abs(K - R) / d
    terms = {}
    for i in range(6):
        for j in range(i, 6):
            if abs(R[i, j]) / d[i, j] > SIGNIFICANT:
                terms[f"K{i + 1}{j + 1}"] = dict(asm=K[i, j], ref=R[i, j], rel=K[i, j] / R[i, j] - 1.0)
    return dict(terms=terms, max_scaled=float(scaled.max()),
                max_rel=float(max(abs(t["rel"]) for t in terms.values())))


def mass_diff(M, R) -> float:
    """The largest mass-matrix difference, scaled by the diagonal terms each entry couples."""
    M, R = np.asarray(M, float), np.asarray(R, float)
    d = np.sqrt(np.outer(np.diag(R), np.diag(R)))
    return float((np.abs(M - R) / d).max())


def centre_diff(a, b, size: float) -> float:
    return float(np.hypot(a[0] - b[0], a[1] - b[1]) / size)


def size_of(mesh) -> float:
    lo, hi = mesh.nodes.min(axis=0), mesh.nodes.max(axis=0)
    return float(np.max(hi - lo))


def run(require_becas: bool = False):
    stored = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    can_run = becas_home() is not None and becas_runtime() is not None
    if require_becas and not can_run:
        raise SystemExit("BECAS cannot be run here: set BECAS_HOME and put MATLAB or Octave on PATH")
    out = {}
    ran_on: list = []
    cases = (list(EXAMPLES) if becas_home() else []) + list(BUILT)
    for case in cases:
        mesh = mesh_for(case)
        row = dict(case=case, description=EXAMPLES.get(case) or (BUILT[case].__doc__ or "").split("\n")[0],
                   source="BECAS example mesh" if case in EXAMPLES else "built here", asm=asm(mesh))
        size = size_of(mesh)
        if can_run:
            folder = becas_input(case, mesh)
            WORK.mkdir(exist_ok=True)
            stored[case] = run_becas(folder, WORK / f"{case}_becas_out.txt")
            ran_on.append(case)
            stored[case].update(elements=len(mesh.elements), nodes=int(mesh.nodes.shape[0]))
        refs = {}
        if case in stored:
            b = stored[case]
            refs["BECAS, same mesh"] = dict(K=b["K"], M=b.get("M"), shear_centre=b["shear_centre"],
                                            tension_centre=b["tension_centre"], runtime=b.get("runtime"))
        home = becas_home()
        shipped = (home / "examples" / SHIPPED_RESULTS[case] / "BECASresults.txt"
                   if case in SHIPPED_RESULTS and home is not None else None)
        if shipped is not None and shipped.exists():
            b = read_becas_results(shipped)
            refs["BECAS output shipped with the example"] = dict(K=b["K"], shear_centre=b["shear_centre"],
                                                                 tension_centre=b["tension_centre"])
        if case in USER_GUIDE:
            refs["BECAS user guide"] = dict(terms=USER_GUIDE[case]["terms"], centres=USER_GUIDE[case].get("centres"))
        if case.startswith("C3_") and becas_home():
            kfile = becas_home() / "examples" / case / f"{case}.vabs.K"
            Kv = read_vabs_timoshenko(kfile)
            if Kv is not None:
                inv = np.argsort(VABS_FROM_BECAS)
                refs["VABS, same mesh"] = dict(K=Kv[np.ix_(inv, inv)].tolist(),
                                               shear_centre=read_vabs_point(kfile, "Shear Center"),
                                               tension_centre=read_vabs_point(kfile, "Tension Center"))
        if case == "W3":
            alt = PUBLISHED["pipe"]["alternatives"]["PreVABS docs, YU2005"]
            refs["VABS (Yu 2005), pipe"] = dict(vabs_terms=alt)
        row["comparisons"] = {}
        A = row["asm"]
        for name, ref in refs.items():
            c: Dict = {}
            if "K" in ref:
                c.update(compare(A["K"], ref["K"]))
                if ref.get("M") and A["M"]:
                    c["mass_max_scaled"] = mass_diff(A["M"], ref["M"])
                    c["mass_as_becas_max_scaled"] = mass_diff(A["M_as_becas"], ref["M"])
                for which in ("shear_centre", "tension_centre"):
                    if ref.get(which) and None not in ref[which]:
                        c[which] = dict(asm=A[which], ref=list(ref[which]),
                                        diff_over_size=centre_diff(A[which], ref[which], size))
            if "terms" in ref:
                K = np.asarray(A["K"])
                c["terms"] = {t: dict(asm=float(K[int(t[1]) - 1, int(t[2]) - 1]), ref=v,
                                      rel=float(K[int(t[1]) - 1, int(t[2]) - 1] / v - 1.0) if v else None)
                              for t, v in ref["terms"].items()}
                for which, key in (("shear_centre", "shear"), ("tension_centre", "tension")):
                    if ref.get("centres"):
                        c[which] = dict(asm=A[which], ref=list(ref["centres"][key]),
                                        diff_over_size=centre_diff(A[which], ref["centres"][key], size))
            if "vabs_terms" in ref:
                Kv = np.asarray(A["K"])[np.ix_(VABS_FROM_BECAS, VABS_FROM_BECAS)]
                c["terms"] = {t: dict(asm=float(Kv[int(t[1]) - 1, int(t[2]) - 1]), ref=v,
                                      rel=float(Kv[int(t[1]) - 1, int(t[2]) - 1] / v - 1.0))
                              for t, v in ref["vabs_terms"].items()}
            row["comparisons"][name] = c
        out[case] = row
        print(f"{case}: done", flush=True)
    if can_run:
        stored["_provenance"] = provenance(stored, ran_on)
        REFERENCE.write_text(json.dumps(stored, indent=1) + "\n")
    (HERE / "results.json").write_text(json.dumps(out, indent=1))
    (HERE / "RESULTS.md").write_text(report(out, can_run))
    return out


def _fmt(v: Optional[float], spec: str = ".4g") -> str:
    return "" if v is None else format(v, spec)


def report(out: Dict, ran: bool) -> str:
    L = ["# ASM solid section against BECAS on the same meshes: results", "",
         "Generated by `run.py`. `rel` is ASM / reference - 1 in %. `max scaled` is the largest "
         "`|K_ij(ASM) - K_ij(ref)| / sqrt(K_ii K_jj)` over all 36 terms, so a coupling is judged "
         "against the diagonal terms it couples. Matrices are in BECAS's order "
         "`[Vx, Vy, N, Mx, My, Mz]`; centres in the mesh's own coordinates and their difference "
         "as a fraction of the section's size. `mass max scaled` is the same measure of the mass "
         "matrix, and `mass, BECAS's points` repeats it with ASM's integration points moved to where "
         "BECAS puts them in a curved element (`becas_interpolation.py`).", ""]
    if not any("BECAS, same mesh" in r["comparisons"] for r in out.values()):
        L += ["**BECAS has not been run on these meshes yet** (no MATLAB or Octave where this was "
              "generated). The comparisons below are against BECAS's published values and VABS.", ""]
    head = ("| case | mesh | elements | reference | max scaled | max term % | mass max scaled | mass, BECAS's points | "
            "shear centre / size | tension centre / size |")
    L += ["## Summary", "", head,
          "|---|---|---|---|---|---|---|---|---|---|"]
    for case, r in out.items():
        if not r["comparisons"]:
            L.append(f"| {case} | {r['source']} | {r['asm']['elements']} {'/'.join(r['asm']['kinds'])} | "
                     "BECAS run pending | | | | | | |")
        for name, c in r["comparisons"].items():
            terms = c.get("terms", {})
            mx = c.get("max_rel")
            if mx is None and terms:
                mx = max(abs(t["rel"]) for t in terms.values() if t["rel"] is not None)
            L.append(f"| {case} | {r['source']} | {r['asm']['elements']} {'/'.join(r['asm']['kinds'])} | {name} | "
                     f"{_fmt(c.get('max_scaled'), '.1e')} | {_fmt(None if mx is None else 100 * mx, '.3g')} | "
                     f"{_fmt(c.get('mass_max_scaled'), '.1e')} | {_fmt(c.get('mass_as_becas_max_scaled'), '.1e')} | "
                     f"{_fmt(c.get('shear_centre', {}).get('diff_over_size'), '.1e')} | "
                     f"{_fmt(c.get('tension_centre', {}).get('diff_over_size'), '.1e')} |")
    for case, r in out.items():
        L += ["", f"## {case}", "", r["description"], ""]
        if case in NOTES:
            L += [f"Note: {NOTES[case]}", ""]
        A = r["asm"]
        L += [f"ASM: {A['elements']} {'/'.join(A['kinds'])} elements, {A['dof']} dof, {A['seconds']:.1f} s. "
              f"Shear centre ({A['shear_centre'][0]:.6g}, {A['shear_centre'][1]:.6g}), "
              f"tension centre ({A['tension_centre'][0]:.6g}, {A['tension_centre'][1]:.6g}).", ""]
        for name, c in r["comparisons"].items():
            L += [f"Against {name}:", "", "| term | ASM | reference | rel % |", "|---|---|---|---|"]
            for t, v in c.get("terms", {}).items():
                L.append(f"| {t} | {v['asm']:.6g} | {v['ref']:.6g} | {_fmt(None if v['rel'] is None else 100 * v['rel'], '+.4f')} |")
            for which in ("shear_centre", "tension_centre"):
                if which in c:
                    v = c[which]
                    L.append(f"| {which.replace('_', ' ')} | ({v['asm'][0]:.6g}, {v['asm'][1]:.3g}) | "
                             f"({v['ref'][0]:.6g}, {v['ref'][1]:.3g}) | {v['diff_over_size']:.1e} of size |")
            L.append("")
    return "\n".join(L) + "\n"


if __name__ == "__main__":
    run(require_becas="--becas" in sys.argv)
