"""Pretwist and initial curvature: the section on a twisted or curved beam, against closed
forms.

A blade's sections sit on a reference axis that twists (pretwist) and bends (prebend,
sweep). ASM has two models of that, both per station, from the local rates alone:

- ``SectionAnalysis.with_pretwist(k)`` (R9.2): the station modifier. Each fibre lies on a
  helix, so a change of twist rate stretches it by ``k r^2 kappa_Z``. First order in
  ``k r`` on thin open sections; the warping's part is left out (D6 SA-005).
- ``SolidSectionAnalysis(mesh, initial_curvature=(k_X, k_Y, k_Z))`` (R12): the 2D section
  solved on the twisted and curved beam, with nothing truncated in the rate times the
  section size.

This example checks both:

1. **A pretwisted strip.** The extension-twist coupling ``E k b^3 t / 12`` and twist
   stiffening ``E k^2 b^5 t / 80`` (Rosen; Hodges 2006, sec. 3.4) at small ``k b``, and the
   helical-fibre model, which keeps every power of ``k b``, beyond it: the strip's
   EA falls by 14 % at ``k b = 1``. ``with_pretwist`` is exact to first order and stays
   there; the solved section follows the helical fibres.
2. **A curved bar in pure bending** against the exact plane-elasticity solution (Golovin)
   from ``R / h = 1`` to 100, in both planes: the solved section within 1e-6, where the
   straight one is 4 % off at ``R / h = 1``.
3. **A thin curved tube** against von Kármán's pipe-bend flexibility factor: the section
   ovalises and is 1.6 times as flexible in bending at a pipe factor of 1, which a beam with the straight
   section misses entirely.
4. **Mass and the contract.** Mass per unit length of the reference axis on an offset
   curved bar; the rates recorded in the contract field; ``with_pretwist`` refusing to count
   a solved pretwist twice.

The turning of the frame along the span, and the forces it carries round, are the beam
element's (1d-fem).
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
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model import axes  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402

DATA = HERE / "data" / "results.json"

E, RHO = 70e9, 2700.0
STRIP_B, STRIP_T = 0.1, 0.001                  # pretwisted strip: width, thickness [m]
STRIP_KB = (0.005, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0)  # twist rate times width
BAR_H, BAR_W = 0.1, 0.02                       # curved bar: depth (in the plane of curvature), width
BAR_R_OVER_H = (1.0, 2.0, 5.0, 20.0, 100.0)
TUBE_R, TUBE_T, TUBE_NU, TUBE_N = 0.1, 2e-3, 0.3, 48
TUBE_L = (1.0, 1.5, 2.0, 3.0, 5.0)             # pipe factor t R / r^2
#: frame B: strains and forces (gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z)
EPS, K_Z = 2, 5


# ----------------------------------------------------------------------------- 1: strip
def helical_fibres(k, nu_free=True):
    """The strip's (EA, coupling, twist stiffening) with every fibre on its helix, the section
    rigid in its plane and nu = 0: a fibre at y stretches by (eps + k y^2 kappa_Z) cos^2(a),
    tan(a) = k y, so each term is int E a_i a_j cos^4(a) dA."""
    y, w = np.polynomial.legendre.leggauss(60)
    y, w = y * STRIP_B / 2, w * STRIP_B / 2 * STRIP_T
    c = 1.0 / (1.0 + (k * y) ** 2) ** 2
    return E * np.sum(w * c), E * np.sum(w * k * y * y * c), E * np.sum(w * (k * y * y) ** 2 * c)


def strip_results():
    out = {"b": STRIP_B, "t": STRIP_T, "cases": []}
    for nu in (0.0, 0.3):
        mesh = SectionMesh.rectangle(STRIP_B, STRIP_T, 80, 1, SolidMaterial.isotropic(E, nu, RHO))
        straight = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))
        K0 = straight.stiffness
        for kb in STRIP_KB:
            k = kb / STRIP_B
            K = axes.from_engine(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, k)).stiffness)
            Km = straight.with_pretwist(k).stiffness
            EA_h, C_h, D_h = helical_fibres(k)
            out["cases"].append({
                "nu": nu, "kb": kb, "EA0": K0[EPS, EPS],
                "solved EA": K[EPS, EPS], "solved coupling": K[EPS, K_Z], "solved dGJ": K[K_Z, K_Z] - K0[K_Z, K_Z],
                "modifier EA": Km[EPS, EPS], "modifier coupling": Km[EPS, K_Z], "modifier dGJ": Km[K_Z, K_Z] - K0[K_Z, K_Z],
                "Rosen coupling": E * k * STRIP_B**3 * STRIP_T / 12, "Rosen dGJ": E * k * k * STRIP_B**5 * STRIP_T / 80,
                "helical EA": EA_h, "helical coupling": C_h, "helical dGJ": D_h})
    return out


# ----------------------------------------------------------------------------- 2: curved bar
def golovin_flexibility(R, h, width):
    """Curvature change per unit moment of a curved bar of depth h at mid-depth radius R
    (plane stress, nu = 0): the section turns by 4 B / E per radian (Golovin)."""
    a, b = R - h / 2, R + h / 2
    N = (b * b - a * a) ** 2 - 4 * a * a * b * b * np.log(b / a) ** 2
    return 8 * (b * b - a * a) / (E * N * R * width)


def bar_results():
    mat = SolidMaterial.isotropic(E, 0.0, RHO)
    out = []
    # depth along the engine y (B's Y): curved about B's X; then along the engine z, about B's Y
    in_plane = SectionMesh.rectangle(BAR_H, BAR_W, 24, 4, mat)
    other = SectionMesh.rectangle(BAR_W, BAR_H, 4, 24, mat)
    f_straight = SolidSectionAnalysis(in_plane).flexibility[2, 2]
    f_other = SolidSectionAnalysis(other).flexibility[1, 1]
    for roh in BAR_R_OVER_H:
        R = roh * BAR_H
        f1 = SolidSectionAnalysis(in_plane, initial_curvature=(-1.0 / R, 0.0, 0.0)).flexibility[2, 2]
        f2 = SolidSectionAnalysis(other, initial_curvature=(0.0, -1.0 / R, 0.0)).flexibility[1, 1]
        out.append({"R/h": roh, "Golovin": golovin_flexibility(R, BAR_H, BAR_W), "solved about X": f1,
                    "solved about Y": f2, "straight": f_straight, "straight other": f_other})
    return out


# ----------------------------------------------------------------------------- 3: tube
def tube_results():
    r, t, n = TUBE_R, TUBE_T, TUBE_N
    pts = {i + 1: (r * np.cos(2 * np.pi * i / n), r * np.sin(2 * np.pi * i / n)) for i in range(n)}
    walls = [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)]
    lams = {1: WallLaminate.isotropic(E, TUBE_NU, t, rho=RHO)}
    mesh = SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), lams, elements_along=2)
    straight = SolidSectionAnalysis(mesh).flexibility[2, 2]
    out = []
    for lam in TUBE_L:
        R = lam * r * r / t
        curved = SolidSectionAnalysis(mesh, initial_curvature=(-1.0 / R, 0.0, 0.0)).flexibility[2, 2]
        lp = lam / np.sqrt(1 - TUBE_NU**2)
        out.append({"lambda": lam, "R": R, "solved": curved / straight,
                    "Karman": (10 + 12 * lp**2) / (1 + 12 * lp**2)})
    return out


# ----------------------------------------------------------------------------- 4: mass, contract
def contract_results():
    b, h, yc, kX = 0.04, 0.02, 0.03, -2.0          # engine k3 = 2: sqrt(g) = 1 - 2 y
    mesh = SectionMesh.rectangle(b, h, 8, 4, SolidMaterial.isotropic(E, 0.3, RHO), centre=(yc, 0.0))
    an = SolidSectionAnalysis(mesh, initial_curvature=(kX, 0.0, 0.0))
    sa = SectionAnalysis.from_solid(an)
    try:
        sa.with_pretwist(0.1)
        refused = False
    except ValueError:
        refused = True
    twisted = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, 0.5)))
    try:
        twisted.with_pretwist(0.1)
        twist_refused = False
    except ValueError:
        twist_refused = True
    return {"mass": an.mass_properties["m"], "mass closed form": RHO * b * h * (1 + kX * yc),
            "mass straight": RHO * b * h, "contract rates": list(sa.initial_curvature),
            "frame": sa.frame, "with_pretwist on curved refused": refused,
            "with_pretwist on twisted refused": twist_refused}


def solve():
    return {"strip": strip_results(), "bar": bar_results(), "tube": tube_results(), "contract": contract_results()}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("41 pretwist and curvature")
    for s in r["strip"]["cases"]:
        tag = f"strip nu {s['nu']:g}, kb {s['kb']:g}"
        if s["kb"] <= 0.1:
            tol = 1e-3 + s["kb"] ** 2
            c.close(f"{tag}: solved coupling = E k b^3 t / 12", s["solved coupling"], s["Rosen coupling"], tol, "Rosen")
            c.close(f"{tag}: solved twist stiffening = E k^2 b^5 t / 80", s["solved dGJ"], s["Rosen dGJ"], tol, "Rosen")
        c.close(f"{tag}: with_pretwist coupling = E k b^3 t / 12", s["modifier coupling"], s["Rosen coupling"], 2e-4,
                "R9.2")
        c.close(f"{tag}: with_pretwist leaves EA", s["modifier EA"], s["EA0"], 1e-12, "R9.2")
        if s["nu"] == 0.0 and s["kb"] <= 1.0:
            tol = 2e-3 if s["kb"] <= 0.5 else 1.5e-2
            c.close(f"{tag}: solved EA = helical fibres", s["solved EA"], s["helical EA"], tol, "helical fibres")
            c.close(f"{tag}: solved coupling = helical fibres", s["solved coupling"], s["helical coupling"], tol,
                    "helical fibres")
            c.close(f"{tag}: solved twist stiffening = helical fibres", s["solved dGJ"], s["helical dGJ"], tol,
                    "helical fibres")
    for b in r["bar"]:
        tag = f"curved bar R/h {b['R/h']:g}"
        c.close(f"{tag}: bending about X = Golovin", b["solved about X"], b["Golovin"], 1e-6, "Golovin")
        c.close(f"{tag}: bending about Y = Golovin", b["solved about Y"], b["Golovin"], 1e-6, "Golovin")
    worst = r["bar"][0]
    c.true("curved bar R/h 1: the straight section is over 3 % off", abs(worst["straight"] / worst["Golovin"] - 1) > 0.03,
           "Golovin", worst["straight"] / worst["Golovin"])
    for tb in r["tube"]:
        c.close(f"curved tube l {tb['lambda']:g}: flexibility factor = von Karman", tb["solved"], tb["Karman"], 1e-2,
                "von Karman")
    ct = r["contract"]
    c.close("offset curved bar: mass per unit length of the axis = rho A (1 - k y_c)", ct["mass"], ct["mass closed form"],
            1e-12, "R12 section 5")
    c.true("contract: rates recorded in frame B", ct["frame"] == "B" and ct["contract rates"] == [-2.0, 0.0, 0.0],
           "contract 3.3")
    c.true("contract: with_pretwist refuses a section solved with its pretwist", ct["with_pretwist on twisted refused"],
           "R12 section 6")
    c.true("contract: with_pretwist on a curved, untwisted section is allowed", not ct["with_pretwist on curved refused"],
           "R12 section 6")
    return c


# ----------------------------------------------------------------------------- figures, report
def figures(r):
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    cs = [s for s in r["strip"]["cases"] if s["nu"] == 0.0]
    kb = [s["kb"] for s in cs]
    ax[0].semilogx(kb, [s["helical EA"] / s["EA0"] for s in cs], color=REFERENCE, ls="--", label="EA, helical fibres")
    ax[0].semilogx(kb, [s["solved EA"] / s["EA0"] for s in cs], "o", color=SERIES[0], label="EA, solved")
    ax[0].semilogx(kb, [s["helical coupling"] / s["Rosen coupling"] for s in cs], color=REFERENCE, ls=":",
                   label="coupling, helical fibres")
    ax[0].semilogx(kb, [s["solved coupling"] / s["Rosen coupling"] for s in cs], "s", color=SERIES[1],
                   label="coupling, solved")
    ax[0].semilogx(kb, [s["modifier coupling"] / s["Rosen coupling"] for s in cs], "^", color=SERIES[2],
                   label="coupling, with_pretwist")
    ax[0].set_xlabel("twist rate × width, k b")
    ax[0].set_ylabel("over the straight EA, or Rosen's first-order coupling")
    ax[0].set_title("Pretwisted strip (nu = 0)")
    ax[0].legend(frameon=False, fontsize=8)

    bars = r["bar"]
    roh = [b["R/h"] for b in bars]
    ax[1].loglog(roh, [abs(b["straight"] / b["Golovin"] - 1) for b in bars], "o-", color=SERIES[0],
                 label="straight section")
    ax[1].loglog(roh, [max(abs(b["solved about X"] / b["Golovin"] - 1), 1e-12) for b in bars], "s-", color=SERIES[1],
                 label="solved, about X")
    ax[1].loglog(roh, [max(abs(b["solved about Y"] / b["Golovin"] - 1), 1e-12) for b in bars], "^--", color=SERIES[2],
                 label="solved, about Y")
    ax[1].set_xlabel("radius of curvature / depth, R / h")
    ax[1].set_ylabel("|bending flexibility / Golovin - 1|")
    ax[1].set_title("Curved bar in pure bending")
    ax[1].legend(frameon=False)

    tube = r["tube"]
    lam = np.linspace(1.0, 5.5, 100)
    lp = lam / np.sqrt(1 - TUBE_NU**2)
    ax[2].plot(lam, (10 + 12 * lp**2) / (1 + 12 * lp**2), color=REFERENCE, ls="--", label="von Kármán")
    ax[2].plot([t["lambda"] for t in tube], [t["solved"] for t in tube], "o", color=SERIES[0], label="solved")
    ax[2].axhline(1.0, color=SERIES[1], lw=1, label="straight section")
    ax[2].set_xlabel("pipe factor t R / r²")
    ax[2].set_ylabel("bending flexibility / straight tube's")
    ax[2].set_title("Thin curved tube")
    ax[2].legend(frameon=False)
    fig.tight_layout()
    save(fig, __file__, "pretwist_curvature.png")


def report(r):
    print("1. Pretwisted strip: solved, with_pretwist and helical fibres over Rosen's first-order terms")
    for s in r["strip"]["cases"]:
        print(f"   nu {s['nu']:.1f} kb {s['kb']:<5g} EA solved/helical/straight {s['solved EA'] / s['EA0']:.4f}/"
              f"{s['helical EA'] / s['EA0']:.4f}/1  coupling solved {s['solved coupling'] / s['Rosen coupling']:.4f}"
              f" helical {s['helical coupling'] / s['Rosen coupling']:.4f} modifier {s['modifier coupling'] / s['Rosen coupling']:.4f}"
              f"  dGJ solved {s['solved dGJ'] / s['Rosen dGJ']:.4f} helical {s['helical dGJ'] / s['Rosen dGJ']:.4f}")
    print("2. Curved bar: flexibility over Golovin's")
    for b in r["bar"]:
        print(f"   R/h {b['R/h']:<5g} solved X {b['solved about X'] / b['Golovin']:.8f}  Y {b['solved about Y'] / b['Golovin']:.8f}"
              f"  straight {b['straight'] / b['Golovin']:.4f}")
    print("3. Curved tube: flexibility factor")
    for t in r["tube"]:
        print(f"   l {t['lambda']:<4g} R {t['R']:.1f} m  solved {t['solved']:.4f}  von Karman {t['Karman']:.4f}")
    ct = r["contract"]
    print(f"4. Offset curved bar mass {ct['mass']:.6f} (closed form {ct['mass closed form']:.6f}, straight {ct['mass straight']:.6f})")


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
