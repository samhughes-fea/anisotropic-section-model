"""The exact decaying spectrum of a section, against the closed forms and beam theories it
contains.

A prismatic section's linear response is its Saint-Venant (central) solutions plus its
decaying solutions ``g = phi e^{lambda x}``. ``SectionSpectrum`` solves the quadratic
eigenproblem ``(E + lambda G - lambda^2 M) phi = 0`` on the 2D mesh for the slowest
decaying modes, after building the 12-dimensional central space at ``lambda = 0`` exactly.
Every restrained mode of a beam theory approximates part of this spectrum. This example
checks the spectrum where the answer is known:

1. **The central space gives the 6 x 6.** The energy of the ``lambda = 0`` chains alone
   reproduces ``SolidSectionAnalysis.flexibility`` on every section here, to round-off.
2. **A thin strip** has the Papkovich-Fadle roots of plane stress (Fadle 1941):
   ``lambda c = 2.1062 + 1.1254 i`` (symmetric) and ``3.7488 + 1.3843 i`` (antisymmetric).
3. **A thin tube** has the axisymmetric bending boundary layer of shell theory,
   ``lambda = beta (-1 +- i)`` with ``beta = (3 (1 - nu^2))^(1/4) / sqrt(R t)``, to ``O(t / R)``.
4. **An open I-section**: the slowest mode is restrained torsion, decaying at Vlasov's
   ``k = sqrt(GJ / E Gamma)``.
5. **A thin box**: the slowest mode is distortion, a complex pair (a beam on an elastic
   foundation). On refining the mesh it converges to the thin-walled GBT's distortional
   root ``C r^4 - D r^2 + B = 0`` (example 19). The grid convergence index of the slowest
   ``lambda`` measures the mesh error.
6. **Benscoter's limit.** Benscoter's restrained torsion keeps the section rigid in its
   plane. Making the same box's walls 10^4 times stiffer in their own plane (the axial and
   shear moduli kept) suppresses the distortion; the torsional-warping mode is then the one
   whose axial displacement is the torsional warping function, and it is measured against
   Benscoter's ``k^2 = GJ S / (E Gamma (GJ + S))``. The exact mode is a complex pair: the
   one-term Benscoter field misses the shear lag of the warping. P3 measures such
   differences for every GBT and Benscoter basis.

Each mode is labelled by where its energy sits (module notes of ``solid.spectrum``):
out-of-plane warping, in-plane deformation, or through-thickness.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.structured import arc_patch, structured_mesh  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,  # noqa: E402
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

#: first Papkovich-Fadle roots, lambda c for a strip of half-width c (Fadle 1941)
PF = {"symmetric": [2.10620, 1.12536], "antisymmetric": [3.74884, 1.38434]}
STRIP = {"b": 1.0, "t": 0.01, "n": 40}
TUBE = {"R": 1.0, "t": 0.01, "nu": 0.3, "n": 128}
BOX = {"b": 0.4, "h": 0.2}
BOX_MESHES = [8, 16, 32, 64]                 # elements along each wall


def _modes(s, n=None):
    out = []
    for m in s.modes[:n]:
        out.append({"lam": [m.lam.real, m.lam.imag], "label": m.label, "in_plane": m.in_plane_fraction,
                    "wall": m.wall_fraction, "residual": m.residual})
    return out


def _flex_error(an, s):
    F = an.flexibility
    return float(np.abs(s.central_flexibility - F).max() / np.abs(F).max())


def strip_results():
    an = SolidSectionAnalysis(SectionMesh.rectangle(STRIP["b"], STRIP["t"], STRIP["n"], 1,
                                                    SolidMaterial.isotropic(200e9, 0.3)))
    s = SectionSpectrum(an, n_modes=8)
    c = STRIP["b"] / 2
    found = {}
    for name, (re, im) in PF.items():
        lam_c = -s.eigenvalues * c
        k = int(np.argmin(np.abs(lam_c - complex(re, im))))
        found[name] = [float(lam_c[k].real), float(lam_c[k].imag)]
    return {"central": int(s.central_basis.shape[1]), "flex error": _flex_error(an, s), "roots": found,
            "modes": _modes(s), "half width": c}


def tube_results():
    R, t, nu = TUBE["R"], TUBE["t"], TUBE["nu"]
    mesh = structured_mesh([arc_patch((0.0, 0.0), R - t / 2, R + t / 2, 0.0, 2 * np.pi, TUBE["n"], 1,
                                      lambda u, v: (1, 0.0))], {1: SolidMaterial.isotropic(70e9, nu)})
    an = SolidSectionAnalysis(mesh)
    beta = (3 * (1 - nu ** 2)) ** 0.25 / np.sqrt(R * t)
    s = SectionSpectrum(an, n_modes=4, shift=beta * (-1 + 1j))
    y, z = mesh.nodes[:, 0], mesh.nodes[:, 1]
    best = None
    for m in s.modes:
        ur = np.abs(m.phi[:, 1] * y + m.phi[:, 2] * z)
        spread = float(np.std(ur) / np.mean(ur))
        if spread < 1e-2 and (best is None or abs(m.lam - beta * (-1 + 1j)) < abs(best[0] - beta * (-1 + 1j))):
            best = (m.lam, m.label)
    return {"beta": float(beta), "lam": [best[0].real, best[0].imag], "label": best[1],
            "flex error": _flex_error(an, s), "central": int(s.central_basis.shape[1])}


def _al_walls(t=2e-3):
    al = create_default_library().get("Al-6061-T6")
    return {1: WallLaminate.from_laminate(Laminate.from_angles(al, [0], t))}


def i_beam_results():
    b, h = 0.1, 0.2
    pts = {1: (-b / 2, -h / 2), 2: (0.0, -h / 2), 3: (b / 2, -h / 2), 4: (-b / 2, h / 2), 5: (0.0, h / 2),
           6: (b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1),
             MidlineWall(5, 2, 5, 1)]
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), _al_walls(),
                                                           elements_along=16, rows_per_ply=2))
    s = SectionSpectrum(an, n_modes=6)
    k = float(np.sqrt(an.stiffness[5, 5] / an.benscoter_stiffness[7, 7]))
    return {"k Vlasov": k, "modes": _modes(s), "flex error": _flex_error(an, s),
            "central": int(s.central_basis.shape[1])}


def box_geometry():
    b, h = BOX["b"], BOX["h"]
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    return MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])


def box_results():
    g, lams = box_geometry(), _al_walls()
    fm = CrossSectionModes(ThinWalledSectionAnalysis(g, lams)).frame_matrices(1)
    # C r^4 - D r^2 + B = 0: the root decaying into x > 0 with the smallest decay rate
    r = np.sqrt(np.roots([fm["C"][0, 0], -fm["D"][0, 0], fm["B"][0, 0]]).astype(complex))
    r = r[int(np.argmin(r.real))]
    gbt = complex(-r.real, abs(r.imag))
    meshes = []
    for n in BOX_MESHES:
        an = SolidSectionAnalysis(SectionMesh.from_thin_walled(g, lams, elements_along=n, rows_per_ply=2))
        s = SectionSpectrum(an, n_modes=12)
        meshes.append({"elements along": n, "n_dof": int(an.n_dof), "modes": _modes(s),
                       "flex error": _flex_error(an, s), "central": int(s.central_basis.shape[1])})
    # Richardson / GCI on |lambda| of the slowest mode over the three finest meshes
    f = [abs(complex(*m["modes"][0]["lam"])) for m in meshes[-3:]]
    ratio = BOX_MESHES[-1] / BOX_MESHES[-2]
    p = float(np.log(abs(f[0] - f[1]) / abs(f[1] - f[2])) / np.log(ratio))
    extrap = f[2] + (f[2] - f[1]) / (ratio ** p - 1)
    gci = 1.25 * abs(f[2] - f[1]) / (ratio ** p - 1) / abs(f[2])
    return {"gbt": [gbt.real, gbt.imag], "meshes": meshes, "order": p, "extrapolated |lam|": float(extrap),
            "gci": float(gci)}


def benscoter_results():
    g, lams = box_geometry(), _al_walls()
    ply = lams[1].plies[0].material
    out = []
    for f in (1.0, 1e4):
        mat = SolidMaterial(70e9, 70e9 * f, 70e9 * f, 26e9, 26e9, 26e9 * f, 0.0, 0.0, 0.3)
        mesh = SectionMesh.from_thin_walled(g, lams, elements_along=32, rows_per_ply=2, materials={ply: mat})
        an = SolidSectionAnalysis(mesh)
        GJ, S, EG = an.stiffness[5, 5], an.benscoter_stiffness[6, 6], an.benscoter_stiffness[7, 7]
        s = SectionSpectrum(an, n_modes=10)
        w = np.asarray(an.warping_function()).ravel()
        corr = [float(abs(np.vdot(w, m.phi[:, 0])) / (np.linalg.norm(w) * np.linalg.norm(m.phi[:, 0])))
                for m in s.modes]
        k = int(np.argmax(corr))
        out.append({"in-plane stiffness factor": f, "k Benscoter": float(np.sqrt(GJ * S / (EG * (GJ + S)))),
                    "torsion mode": [s.modes[k].lam.real, s.modes[k].lam.imag], "correlation": corr[k],
                    "slowest": [s.modes[0].lam.real, s.modes[0].lam.imag], "slowest label": s.modes[0].label})
    return out


def solve():
    return {"strip": strip_results(), "tube": tube_results(), "I-beam": i_beam_results(), "box": box_results(),
            "Benscoter": benscoter_results()}


def check(r) -> Checks:
    c = Checks("48 section spectrum")
    sections = [("strip", r["strip"]), ("tube", r["tube"]), ("I-beam", r["I-beam"])]
    sections += [(f"box, {m['elements along']} along", m) for m in r["box"]["meshes"]]
    for name, v in sections:
        c.true(f"{name}: central space is 12-dimensional", v["central"] == 12, "6 rigid motions + Jordan chains")
        c.close(f"{name}: 6 x 6 from the central space", v["flex error"], 0.0, 1e-8, "SolidSectionAnalysis",
                scale=1.0)
    for name, (re, im) in PF.items():
        got = r["strip"]["roots"][name]
        c.close(f"strip {name} root, Re lambda c", got[0], re, 2e-5, "Papkovich-Fadle")
        c.close(f"strip {name} root, Im lambda c", got[1], im, 2e-5, "Papkovich-Fadle")
    tb = r["tube"]
    c.close("tube axisymmetric mode, Re lambda / beta", tb["lam"][0] / tb["beta"], -1.0, 3e-3, "shell theory, O(t/R)")
    c.close("tube axisymmetric mode, Im lambda / beta", tb["lam"][1] / tb["beta"], 1.0, 3e-3, "shell theory, O(t/R)")
    c.true("tube axisymmetric mode is in-plane deformation", tb["label"] == "in-plane deformation")
    ib = r["I-beam"]
    first = ib["modes"][0]
    c.close("I-beam slowest mode, -Re lambda", -first["lam"][0], ib["k Vlasov"], 1e-3, "Vlasov sqrt(GJ / E Gamma)")
    c.true("I-beam slowest mode is real", abs(first["lam"][1]) < 1e-9 * abs(first["lam"][0]))
    c.true("I-beam slowest mode is out-of-plane warping", first["label"] == "out-of-plane warping")
    bx = r["box"]
    fine = bx["meshes"][-1]["modes"][0]
    gbt = complex(*bx["gbt"])
    c.true("box slowest mode is a complex pair (distortion)",
           abs(fine["lam"][1]) > 0.5 * abs(fine["lam"][0]) and fine["label"] == "in-plane deformation")
    c.close("box slowest |lambda|, Richardson-extrapolated, against thin-walled GBT", bx["extrapolated |lam|"],
            abs(gbt), 2e-3, "GBT distortion, example 19")
    c.close("box slowest |lambda|, finest mesh, against thin-walled GBT", abs(complex(*fine["lam"])), abs(gbt), 2e-2,
            "GBT distortion, example 19")
    c.true("box slowest |lambda| converges monotonically",
           all(abs(complex(*a["modes"][0]["lam"])) > abs(complex(*b_["modes"][0]["lam"]))
               for a, b_ in zip(bx["meshes"][:-1], bx["meshes"][1:])))
    c.close("box GCI of the slowest |lambda|, finest mesh", bx["gci"], 0.0, 1e-2, "Roache GCI", scale=1.0)
    free, rigid = r["Benscoter"]
    c.true("box, isotropic walls: the slowest mode is distortion, slower than Benscoter",
           free["slowest label"] == "in-plane deformation" and -free["slowest"][0] < 0.2 * free["k Benscoter"])
    c.true("box, walls rigid in their plane: the torsional-warping mode is found (correlation > 0.9)",
           rigid["correlation"] > 0.9, "warping_function")
    c.close("box, walls rigid in their plane: -Re lambda of the torsional-warping mode", -rigid["torsion mode"][0],
            rigid["k Benscoter"], 0.1, "Benscoter (one-term warping; measured, P3)")
    worst = max(m["residual"] for v in (r["strip"], r["I-beam"]) for m in v["modes"])
    worst = max([worst] + [m["residual"] for mm in bx["meshes"] for m in mm["modes"]])
    c.close("largest eigenpair residual", worst, 0.0, 1e-10, "|Q(lambda) phi| / (|E| |phi|)", scale=1.0)
    return c


def figures(r):
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    st = r["strip"]
    c = st["half width"]
    lam = np.array([complex(*m["lam"]) for m in st["modes"]]) * c
    ax[0].scatter(-lam.real, lam.imag, color=SERIES[0], s=22, label="SectionSpectrum, 40 × 1 Q8")
    pf = np.array([complex(*v) for v in PF.values()])
    pf = np.concatenate([pf, np.conj(pf)])
    ax[0].scatter(pf.real, pf.imag, facecolors="none", edgecolors=REFERENCE, s=90, lw=1,
                  label="Papkovich-Fadle roots")
    ax[0].axhline(0.0, color=TEXT_SECONDARY, lw=0.5)
    ax[0].set_xlabel("decay rate, -Re λ c")
    ax[0].set_ylabel("Im λ c")
    ax[0].set_title("Thin strip (plane stress in its plane)")
    ax[0].legend(frameon=False, fontsize=8, loc="lower center")

    bx = r["box"]
    colours = {"out-of-plane warping": SERIES[0], "in-plane deformation": SERIES[1],
               "through-thickness": SERIES[2]}
    modes = bx["meshes"][-1]["modes"]
    seen = set()
    for m in modes:
        lab = m["label"]
        ax[1].scatter(-m["lam"][0], m["lam"][1], color=colours[lab], s=24, label=None if lab in seen else lab)
        seen.add(lab)
    g = complex(*bx["gbt"])
    ax[1].scatter([-g.real, -g.real], [g.imag, -g.imag], facecolors="none", edgecolors=REFERENCE, s=90, lw=1,
                  label="thin-walled GBT distortion")
    ax[1].axhline(0.0, color=TEXT_SECONDARY, lw=0.5)
    ax[1].set_xscale("log")
    ax[1].set_xlabel("decay rate, -Re λ [1/m]")
    ax[1].set_ylabel("Im λ [1/m]")
    ax[1].set_title(f"{BOX['b']:g} × {BOX['h']:g} m aluminium box, 2 mm walls")
    ax[1].legend(frameon=False, fontsize=8, loc="upper left")
    fig.tight_layout()
    save(fig, __file__, "section_spectrum.png")


def report(r):
    st = r["strip"]
    print("1. Strip: Papkovich-Fadle roots, lambda c")
    for name, (re, im) in PF.items():
        got = st["roots"][name]
        print(f"   {name:<14s} {got[0]:.5f} + {got[1]:.5f} i   (Fadle {re:.5f} + {im:.5f} i)")
    tb = r["tube"]
    print(f"2. Tube R/t = {TUBE['R'] / TUBE['t']:g}: lambda / beta = {tb['lam'][0] / tb['beta']:+.5f} "
          f"{tb['lam'][1] / tb['beta']:+.5f} i (shell theory -1 + i)")
    ib = r["I-beam"]
    print(f"3. I-beam: slowest lambda {ib['modes'][0]['lam'][0]:+.6f} 1/m, Vlasov k {ib['k Vlasov']:.6f} 1/m")
    bx = r["box"]
    print(f"4. Box: thin-walled GBT distortion lambda = {bx['gbt'][0]:+.5f} {bx['gbt'][1]:+.5f} i 1/m")
    for m in bx["meshes"]:
        lam = complex(*m["modes"][0]["lam"])
        print(f"   {m['elements along']:>3d} along ({m['n_dof']:>5d} dof): {lam.real:+.5f} {lam.imag:+.5f} i, |lambda| "
              f"{abs(lam):.5f}")
    print(f"   observed order {bx['order']:.2f}, extrapolated |lambda| {bx['extrapolated |lam|']:.5f}, "
          f"GCI {100 * bx['gci']:.2f} %")
    for v in r["Benscoter"]:
        lam = complex(*v["torsion mode"])
        print(f"5. Box, in-plane stiffness x {v['in-plane stiffness factor']:g}: torsional-warping mode "
              f"{lam.real:+.4f} {lam.imag:+.4f} i (correlation {v['correlation']:.2f}), Benscoter k "
              f"{v['k Benscoter']:.4f}; slowest {v['slowest'][0]:+.4f} {v['slowest'][1]:+.4f} i ({v['slowest label']})")
    print("   finest mesh, slowest modes:")
    for m in bx["meshes"][-1]["modes"]:
        print(f"     {m['lam'][0]:+9.4f} {m['lam'][1]:+9.4f} i  {m['label']:<22s} in-plane {m['in_plane']:.2f}"
              f"  wall {m['wall']:.3f}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reuse", action="store_true", help="read data/results.json instead of solving")
    args = ap.parse_args(argv)
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        r = solve()
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1, default=float))
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
