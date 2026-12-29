"""ASM's section dynamics (R17) against CalculiX on a slab of the same section mesh.

    python benchmarks/calculix_section_waves/run.py              # ASM against the stored frequencies
    python benchmarks/calculix_section_waves/run.py --calculix   # runs CalculiX again first (ccx on PATH or CCX_PATH)

A wave ``g exp(i (omega t - k x))`` repeats itself along the beam up to a phase. So a slab of
20-node bricks, one element long and extruded from ASM's ``Q8`` mesh, whose two faces are tied by
the phase ``k h``, has the section's waves of wavenumber ``k`` as its natural vibrations. Two copies
of the slab carry the real and the imaginary part. With no phase the frequencies are the cut-ons.

CalculiX 2.24 gets the Coriolis term wrong where ``*EQUATION`` ties are present (``whirl`` below
shows it on a rigid motion). The spinning cases therefore use no ties: a cross-ply section, whose
planes across the beam are planes of symmetry, vibrates in standing waves that plain supports hold.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import os
import re
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np

from anisotropic_section_model.external.solid_beam import SolidBeam, find_calculix
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidMaterial, SolidSectionAnalysis, material_axes
from anisotropic_section_model.solid.section_loads import SectionLoads
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.structured import Patch, structured_mesh

HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "calculix_reference.json"
WORK = HERE / "_work"

#: made-up materials
CARBON = SolidMaterial(E1=130e9, E2=9e9, E3=8.5e9, nu12=0.30, nu13=0.32, nu23=0.42, G12=5e9, G13=4.6e9, G23=3.2e9, rho=1600.0)
GLASS = SolidMaterial(E1=42e9, E2=13e9, E3=12e9, nu12=0.27, nu13=0.29, nu23=0.40, G12=4.5e9, G13=4.2e9, G23=3.8e9, rho=1950.0)
AXIS = (1.0, 0.0, 0.0)
#: ASM's integration points in either direction of a ``Q8``
GAUSS = (-np.sqrt(0.6), 0.0, np.sqrt(0.6))
#: largest relative difference of a frequency, at rest and spinning (README, "Tolerance")
TOLERANCE, TOLERANCE_SPINNING = 2e-6, 1e-4
#: frequencies below this are the rigid motions of a slab with no phase [rad/s]
RIGID = 1.0


def block() -> SectionMesh:
    return SectionMesh.rectangle(0.10, 0.04, 6, 3, CARBON, theta=30.0)


def tube(inner: float, outer: float) -> SectionMesh:
    """An oval tube of two plies, carbon inside glass, at the fibre angles given."""
    def at(u, v):
        a = -2.0 * np.pi * u
        return (0.09 + 0.012 * v) * np.cos(a), (0.05 + 0.012 * v) * np.sin(a)

    return structured_mesh([Patch(at, 16, 2, lambda u, v: (1, inner) if v < 0.5 else (2, outer))],
                           {1: CARBON, 2: GLASS}, "Q8")


SECTIONS = {"block": block, "tube": lambda: tube(35.0, -20.0), "cross-ply tube": lambda: tube(90.0, 0.0)}


@dataclass(frozen=True)
class Case:
    """``k`` [1/m] (0: cut-ons), the steady ``force`` ``[N, My, Mz, Vy, Vz, T]`` and the ``spin`` [rad/s]
    about the beam's own axis, whose centrifugal stresses join the steady ones. ``layers`` bricks
    along the beam: one in a tied slab, several over the quarter wave of a spinning one."""

    section: str
    k: float = 0.0
    force: Tuple[float, ...] = (0.0,) * 6
    spin: float = 0.0
    layers: int = 1
    keep: int = 6
    slab: float = 0.002

    @property
    def tolerance(self) -> float:
        return TOLERANCE_SPINNING if self.spin else TOLERANCE

    @property
    def length(self) -> float:
        return 0.5 * np.pi / self.k if self.spin and self.k else self.slab


LOADS = {"block": (8e5, 8e3, -6e3, 0.0, 0.0, 2e3), "tube": (1.2e6, 1.2e4, -9e3, 0.0, 0.0, 3e4)}
CASES: Dict[str, Case] = {
    "block, cut-ons": Case("block"),
    "tube, cut-ons": Case("tube"),
    "block, waves": Case("block", k=15.0),
    "tube, waves": Case("tube", k=15.0),
    "block, waves under axial force, bending and torque": Case("block", k=15.0, force=LOADS["block"]),
    "tube, waves under axial force, bending and torque": Case("tube", k=15.0, force=LOADS["tube"]),
    "cross-ply tube, cut-ons at 600 rad/s": Case("cross-ply tube", spin=600.0),
    "cross-ply tube, waves at 600 rad/s under axial force": Case(
        "cross-ply tube", k=40.0, force=(1e6, 0.0, 0.0, 0.0, 0.0, 0.0), spin=600.0, layers=24),
}


# ------------------------------------------------------------------ the steady stress
def steady_stress(an: SolidSectionAnalysis, case: Case) -> Optional[np.ndarray]:
    """The case's stresses ``(m, 6)`` at ASM's quadrature points, ``[xx, yy, zz, yz, xz, xy]``."""
    S = np.zeros((9 * len(an.mesh.elements), 6))
    if not (any(case.force) or case.spin):
        return None
    if any(case.force):
        S += [an.stress_at(e, r, s, case.force).stress for e in range(len(an.mesh.elements)) for r in GAUSS for s in GAUSS]
    if case.spin:
        load = SectionLoads(an).response(SectionLoad.centrifugal(an.mesh, 1.0, AXIS))
        S += case.spin ** 2 * np.array([row[-1] for row in load.stresses])
    return S


def face_forces(mesh: SectionMesh, S: np.ndarray) -> np.ndarray:
    """Nodal forces ``(n, 3)`` of the stresses' tractions on a cut across the beam."""
    F = np.zeros((len(mesh.nodes), 3))
    for q, s in zip(mesh.quadrature_points(), S):
        F[np.asarray(q.nodes)] += q.weight * np.outer(q.N, s[[0, 5, 4]])
    return F


# ------------------------------------------------------------------ CalculiX
def _num(v: float) -> str:
    return f"{float(v):.12g}"


def deck(mesh: SectionMesh, case: Case, S: Optional[np.ndarray], tied: bool = True) -> str:
    """The input deck. ``tied``: the two faces are tied by the phase ``k h``; else plain supports."""
    h, n2, ne = case.length, len(mesh.nodes), len(mesh.elements)
    X, cells = SolidBeam(lambda x: mesh, np.linspace(0.0, h, case.layers + 1), (0.0, h)).body()
    n, copies, top = len(X), 2 if tied and case.k else 1, len(X) - n2
    out = ["*NODE, NSET=NALL"]
    out += [", ".join([str(c * n + i + 1), *map(_num, p)]) for c in range(copies) for i, p in enumerate(X)]
    out.append("*ELEMENT, TYPE=C3D20, ELSET=EALL")
    for c in range(copies):
        for i, cell in enumerate(cells):
            ids = [str(c * len(cells) + i + 1), *(str(c * n + int(v) + 1) for v in cell)]
            out += [", ".join(ids[:16]) + ",", ", ".join(ids[16:])]
    for m, p in mesh.materials.items():
        out += [f"*MATERIAL, NAME=M{m}", "*ELASTIC, TYPE=ENGINEERING CONSTANTS",
                ", ".join(map(_num, (p.E1, p.E2, p.E3, p.nu12, p.nu13, p.nu23, p.G12, p.G13))), _num(p.G23),
                "*DENSITY", _num(p.rho)]
    for e in range(ne):
        A = np.asarray(material_axes(mesh.theta[e], mesh.alpha[e], mesh.tilt_of(e)))
        out += [f"*ORIENTATION, NAME=O{e}", ", ".join(map(_num, np.r_[A[:, 0], A[:, 1]])), f"*ELSET, ELSET=S{e}"]
        out += [str(e + 1 + i * ne) for i in range(copies * case.layers)]
        out.append(f"*SOLID SECTION, ELSET=S{e}, MATERIAL=M{mesh.material_ids[e]}, ORIENTATION=O{e}")
    if tied:
        c, s = _num(-np.cos(case.k * h)), np.sin(case.k * h)
        for a in range(1, n2 + 1):
            for d in (1, 2, 3):
                if copies == 1:
                    out += ["*EQUATION", "2", f"{top + a}, {d}, 1, {a}, {d}, -1"]
                    continue
                out += ["*EQUATION", "3", f"{top + a}, {d}, 1, {a}, {d}, {c}, {n + a}, {d}, {_num(s)}",
                        "*EQUATION", "3", f"{n + top + a}, {d}, 1, {n + a}, {d}, {c}, {a}, {d}, {_num(-s)}"]
    elif case.k:            # u_y, u_z ~ sin k x and u_x ~ cos k x over a quarter wave
        out += ["*NSET, NSET=NODE_END, GENERATE", f"1, {n2}", "*NSET, NSET=CREST, GENERATE", f"{top + 1}, {n}",
                "*BOUNDARY", "NODE_END, 2, 3", "CREST, 1, 1"]
    else:                   # the in-plane motions, uniform along the beam
        out += ["*BOUNDARY", "NALL, 1, 1"]
    if S is not None:
        # CalculiX's integration points run along the element's first direction first, ASM's along its second
        s = S.reshape(ne, 9, 6)[:, [0, 3, 6, 1, 4, 7, 2, 5, 8]][:, :, [0, 1, 2, 5, 4, 3]]
        out.append("*INITIAL CONDITIONS, TYPE=STRESS")
        for i in range(copies * len(cells)):
            out += [", ".join([str(i + 1), str(p + 1), *map(_num, s[i % ne, p % 9])]) for p in range(27)]
        out += ["*STEP", "*STATIC"]
        if case.spin:
            out += ["*DLOAD", ", ".join(["EALL, CENTRIF", _num(case.spin ** 2), "0, 0, 0", *map(_num, AXIS)])]
        out.append("*CLOAD")
        for a, force in enumerate(face_forces(mesh, S)):
            for c in range(copies):
                for d in range(3):
                    out += [f"{c * n + top + a + 1}, {d + 1}, {_num(force[d])}", f"{c * n + a + 1}, {d + 1}, {_num(-force[d])}"]
        out += ["*NODE PRINT, NSET=NALL", "U", "*END STEP"]
    step = "*STEP" if S is None else "*STEP, PERTURBATION"
    out += [step, "*FREQUENCY, STORAGE=YES" if case.spin else "*FREQUENCY",
            "60" if case.spin else str(2 * case.keep + 4), "*END STEP"]
    if case.spin:
        out += [step, "*COMPLEX FREQUENCY, CORIOLIS", "20", "*END STEP"]
    return "\n".join(out) + "\n"


def run_ccx(text: str, name: str) -> Tuple[str, str]:
    exe = find_calculix()
    if exe is None:
        raise SystemExit("CalculiX not found: install ccx or set CCX_PATH")
    WORK.mkdir(exist_ok=True)
    (WORK / f"{name}.inp").write_text(text)
    p = subprocess.run([exe, "-i", name], cwd=WORK, env=dict(os.environ, OMP_NUM_THREADS="1"), capture_output=True,
                       text=True, timeout=1800)
    if "*ERROR" in p.stdout or "Job finished" not in p.stdout:
        raise RuntimeError(f"CalculiX failed on {name}:\n{p.stdout[-3000:]}")
    version = re.search(r"Version ([\d.]+)", p.stdout)
    return (WORK / f"{name}.dat").read_text(), version.group(1) if version else "unknown"


def _table(text: str, column: int) -> np.ndarray:
    rows = [line.split() for line in text.splitlines() if re.match(r"^\s+\d+(\s+[-+]?[\d.]+(E[-+]\d+)?){3,4}\s*$", line)]
    return np.array([float(r[column]) for r in rows])


def frequencies(dat: str, spinning: bool) -> np.ndarray:
    """The natural frequencies [rad/s] as printed (seven digits), rigid motions included."""
    if spinning:
        return _table(dat.split("MODE NO                     FREQUENCY")[1].split("P A R T")[0], 1)
    return _table(dat.split("E I G E N V A L U E   O U T P U T")[1].split("P A R T")[0], 2)


def largest_displacement(dat: str) -> float:
    rows = re.findall(r"^\s+\d+((?:\s+[-+]?\d\.\d+E[-+]\d+){3})\s*$", dat.split("displacements")[1].split("E I G E N")[0], re.M)
    return max(abs(float(v)) for r in rows for v in r.split())


def inputs(mesh: SectionMesh, case: Case) -> Dict:
    """What identifies a run on any machine: the mesh's integers, and sums of its reals."""
    ints = json.dumps([[list(map(int, c)) for c in mesh.elements], list(map(int, mesh.material_ids)), case.layers, case.keep])
    p = [getattr(m, a) for m in mesh.materials.values()
         for a in ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13", "G23", "rho")]
    reals = [np.ravel(mesh.nodes), mesh.theta, mesh.alpha, p, case.force, [case.k, case.spin, case.length]]
    return dict(ints_sha256=hashlib.sha256(ints.encode()).hexdigest(), sums=[float(np.abs(r).sum()) for r in reals])


def solve(case: Case, name: str) -> Dict:
    mesh = SECTIONS[case.section]()
    S = steady_stress(SolidSectionAnalysis(mesh), case)
    dat, version = run_ccx(deck(mesh, case, S, tied=not case.spin), name)
    w = frequencies(dat, bool(case.spin))
    if case.spin and not case.k:        # the plane rigid motions whirl at the spin rate, a double root
        w = w[w > 1.5 * case.spin]
    w = w[w > RIGID]
    if case.k and not case.spin:        # the two copies give every wave twice
        w = w[::2]
    out = dict(omega=w[:case.keep].tolist(), inputs=inputs(mesh, case), version=version)
    if S is not None:
        out["steady_displacement"] = largest_displacement(dat)
    return out


def whirl(tied: bool) -> float:
    """The lowest whirl [rad/s] CalculiX gives a slab turning at 600 rad/s and free to move in its plane.
    A rigid translation keeps still in space, so it whirls at exactly the spin rate, a double root
    that round-off splits: the mean of the pair is given."""
    mesh = block()
    case = Case("block", spin=600.0, slab=0.05)
    text = deck(mesh, case, np.zeros((9 * len(mesh.elements), 6)), tied=tied)
    w = frequencies(run_ccx(text, "whirl")[0], True)
    w = w[(w > 100.0) & (w < 10e3)]
    return float(w.mean())


# ------------------------------------------------------------------ comparison
def wavenumber(an: SolidSectionAnalysis, k: float, omega: float, **state) -> complex:
    """ASM's wavenumber nearest ``k`` at the frequency ``omega`` (complex where the wave decays)."""
    found = np.asarray(SectionSpectrum(an, n_modes=2, omega=omega, shift=1j * k, **state).all_eigenvalues)
    return complex(found[np.argmin(np.abs(found - 1j * k))] / 1j)


def asm_frequency(an: SolidSectionAnalysis, k: float, near: float, **state) -> float:
    """ASM's frequency at the wavenumber ``k`` nearest ``near``: ``SectionSpectrum`` gives the
    wavenumber at a frequency, so a secant step goes from its wavenumber at ``near`` to ``k``."""
    a, b = near, near * (1.0 + 1e-4)
    ka, kb = wavenumber(an, k, a, **state), wavenumber(an, k, b, **state)
    if max(abs(ka.imag), abs(kb.imag)) > 1e-6 * k:
        return np.nan                   # not a travelling wave
    return a + (k - ka.real) * (b - a) / (kb.real - ka.real)


def compare(name: str, ref: Dict) -> Dict:
    """The largest relative difference of a frequency, and the difference if ASM left the steady
    stress and spin out: of a cut-on, or of a wave's wavenumber at CalculiX's frequency."""
    case = CASES[name]
    an = SolidSectionAnalysis(SECTIONS[case.section]())
    S = steady_stress(an, case)
    state = {} if S is None else dict(prestress=S)
    if case.spin:
        state["spin"] = (case.spin, AXIS)
    w = np.asarray(ref["omega"])

    def cut_ons(**state):
        every = SectionSpectrum(an, **state).cut_on_frequencies(3 * case.keep)
        return np.array([every[np.argmin(np.abs(every - o))] for o in w])

    asm = np.array([asm_frequency(an, case.k, o, **state) for o in w]) if case.k else cut_ons(**state)
    out = dict(error=float(np.abs(asm / w - 1.0).max()), modes=len(w), lowest=float(w[0]), highest=float(w[-1]))
    if state:
        without = [wavenumber(an, case.k, o) / case.k for o in w] if case.k else cut_ons() / w
        out["left_out"] = float(np.abs(np.array(without) - 1.0).max())
    return out


def results_md(res: Dict, stored: Dict) -> str:
    prov = stored["_provenance"]
    lines = ["# ASM's section dynamics against CalculiX", "", f"Written by `run.py`. CalculiX {prov['version']}, {prov['date']}.", "",
             "| case | frequencies | range [rad/s] | largest difference | tolerance | difference without stress and spin |", "|---|---|---|---|---|---|"]
    for name, r in res.items():
        left_out = f"{r['left_out']:.1e}" if "left_out" in r else "–"
        lines.append(f"| {name} | {r['modes']} | {r['lowest']:.0f} to {r['highest']:.0f} "
                     f"| {r['error']:.1e} | {CASES[name].tolerance:.0e} | {left_out} |")
    tied, free = stored["_whirl"]["tied"], stored["_whirl"]["free"]
    lines += ["", "CalculiX's Coriolis term: a slab turning at 600 rad/s and free to move in its plane whirls at exactly 600 rad/s. "
              f"CalculiX gives {free:.0f} rad/s without ties (a double root, which round-off splits) and {tied:.0f} rad/s once "
              "its faces are tied by `*EQUATION`."]
    return "\n".join(lines) + "\n"


def main(argv: List[str]) -> int:
    stored = json.loads(REFERENCE.read_text()) if REFERENCE.exists() else {}
    if "--calculix" in argv:
        stored = {name: solve(case, f"case{i}") for i, (name, case) in enumerate(CASES.items())}
        version = {ref.pop("version") for ref in stored.values()}
        stored["_whirl"] = dict(tied=whirl(True), free=whirl(False))
        stored["_provenance"] = dict(program="CalculiX", version=", ".join(sorted(version)), date=datetime.date.today().isoformat(),
                                     command="python benchmarks/calculix_section_waves/run.py --calculix")
        REFERENCE.write_text(json.dumps(stored, indent=1) + "\n")
    res = {name: compare(name, stored[name]) for name in CASES}
    text = results_md(res, stored)
    (HERE / "RESULTS.md").write_text(text, encoding="utf-8")
    print(text)
    return int(not all(r["error"] <= CASES[name].tolerance for name, r in res.items()))


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
