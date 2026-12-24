"""Solution verification: the grid convergence index (GCI) of every 6 x 6 term.

A section stiffness from a 2D finite-element mesh carries a discretisation error. Code
verification (examples 08, 11 and 16) shows the solver converges to the right answer where
an exact one exists. Solution verification estimates the error of a result where none
exists, from the result itself on a sequence of refined meshes: the observed order of
convergence p, the Richardson-extrapolated value and the GCI, a relative error band on the
fine-mesh value (Roache; Celik et al. 2008, as ASME V&V 20 adopts it). The GCI is computed
by the suite's ``gci`` package (``gci.grid_convergence_index``), not in this one.

1. A solid isotropic square (nu = 0), where GA = 5/6 G A and GJ (Saint-Venant series) are
   exact: Q8 converges at h^4 and Q4 at h^2, the extrapolated values land on the exact ones,
   and the GCI bounds the fine mesh's true error. EA and EI are exact on any mesh (GCI 0).
2. The Chandra et al. (1990) CAS and CUS box beams at 15 deg (examples 09 and 10), solved on
   four uniformly refined meshes: every term and every coupling of the 6 x 6, with two
   three-mesh windows to show the order holds. They converge at about h^(4/3), not h^4:
   the box's inner corners are re-entrant (270 deg), where the Saint-Venant warping is
   singular, and the torsion energy converges at h^(2 lambda) with lambda = 2/3. The GCI is
   the number to quote for such a section; the element's nominal order would overstate the
   accuracy.
3. The thin-walled section (``ThinWalledSection``), whose discretisation is the number of
   straight segments along each wall. Straight walls are exact with any number (the box's
   terms are identical, GCI 0). Curved walls converge at h^2 in the segment length, the
   polygon's error in area and perimeter: a thin aluminium tube against the exact ring
   values, a +30 deg carbon tube (extension-twist coupled), and a two-cell elliptical
   composite section with a web.

Figures: error against element size for the square, and the box's distance from its
extrapolated value; the GCI of every box term on the finest mesh.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
from gci import grid_convergence_index  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.composite_box import cas, cus, solid, thin  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model import SolidSection, ThinWalledSection  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

TERMS = ["GA_X", "GA_Y", "EA", "EI_X", "EI_Y", "GJ"]   # frame B order of the 6 x 6
B = 0.1                                               # square side [m]
E, NU = 1.0, 0.0                                      # nu = 0: kappa = 5/6 exactly
SQUARE_N = {"Q8": [8, 16, 32], "Q4": [8, 16, 32]}      # elements per side
BOX_REFINE = [1, 2, 3, 4]                             # composite_box.solid's refine factor
BOX_ANGLE = 15.0                                      # ply angle of the CAS and CUS boxes [deg]
THIN_N = [16, 32, 64, 128]                            # segments round the tube
TWO_CELL_N = [32, 64, 128, 256]                       # segments round the ellipse
TUBE_R, TUBE_T = 0.1, 0.002                           # thin tube mid-line radius and wall [m]
ELL_A, ELL_B, ELL_PLY = 0.5, 0.12, 0.5e-3             # two-cell ellipse semi-axes and ply [m]
COUPLING_MIN = 0.05                                   # couplings reported: |K_ij| / sqrt(K_ii K_jj) above this


def rectangle_torsion(a, b, terms=400):
    """Saint-Venant torsion constant of an a x b rectangle, a >= b (Timoshenko & Goodier)."""
    s = sum(math.tanh(n * math.pi * a / (2 * b)) / n**5 for n in range(1, 2 * terms, 2))
    return a * b**3 / 3 * (1 - 192 * b / (math.pi**5 * a) * s)


def gci_of(sizes, values):
    """``gci.grid_convergence_index`` of one term, fine first; the result as a dict."""
    g = grid_convergence_index(sizes, values)
    return {"order": g.order, "extrapolated": g.extrapolated, "gci": g.gci, "fine": g.fine,
            "converged": g.converged, "oscillatory": g.oscillatory,
            "in_asymptotic_range": g.in_asymptotic_range()}


# ----------------------------------------------------------------------------- solve
def square():
    mat = {1: SolidMaterial.isotropic(E, NU)}
    G = E / (2 * (1 + NU))
    exact = {"GA_X": 5 / 6 * G * B * B, "GA_Y": 5 / 6 * G * B * B, "EA": E * B * B,
             "EI_X": E * B**4 / 12, "EI_Y": E * B**4 / 12, "GJ": G * rectangle_torsion(B, B)}
    out = {"exact": exact}
    for kind, ns in SQUARE_N.items():
        Ks = []
        for n in ns:
            mesh = structured_mesh([rectangle_patch(-B / 2, -B / 2, B, B, n, n, lambda u, v: (1, 0.0))], mat, kind)
            Ks.append(SolidSection(mesh).timoshenko_stiffness().tolist())
        out[kind] = {"n": ns, "K": Ks}
    return out


def box(layup):
    lib = create_default_library()
    Ks = [SolidSection(solid(lib, layup, refine=r)).timoshenko_stiffness().tolist() for r in BOX_REFINE]
    return {"refine": BOX_REFINE, "K": Ks}


def _tube(n, lam):
    th = np.linspace(0.0, 2 * np.pi, n + 1)
    p = np.c_[TUBE_R * np.cos(th), TUBE_R * np.sin(th)]
    return ThinWalledSection.from_segments([(p[k], p[k + 1], lam) for k in range(n)])


def _two_cell(n, skin, web):
    th = np.linspace(0.0, 2 * np.pi, n + 1)                 # n divisible by 4: nodes at the web's ends
    p = np.c_[ELL_A * np.cos(th), ELL_B * np.sin(th)]
    segs = [(p[k], p[k + 1], skin) for k in range(n)]
    m = n // 8
    z = np.linspace(ELL_B, -ELL_B, m + 1)
    segs += [(np.array([0.0, z[k]]), np.array([0.0, z[k + 1]]), web) for k in range(m)]
    return ThinWalledSection.from_segments(segs)


def thin_walled():
    lib = create_default_library()
    al, cf = lib.get("Al-6061-T6"), lib.get("AS4/3501-6")
    E, G = al.elastic.E1, al.elastic.G12
    R, t = TUBE_R, TUBE_T
    iso = Laminate.from_angles(al, [0], t)
    cus30 = Laminate.from_angles(cf, [30, 30, 30, 30], t / 4)
    skin = Laminate.from_angles(cf, [20, 20, -45, 45], ELL_PLY)
    web = Laminate.from_angles(cf, [45, -45, -45, 45], ELL_PLY)
    out = {
        "box": {name: [np.array(thin(lib, lay, per_wall=n).timoshenko_stiffness()).tolist() for n in (2, 4, 8)]
                for name, lay in (("CAS", cas(BOX_ANGLE)), ("CUS", cus(BOX_ANGLE)))},
        # thin ring; GJ adds the wall's own Saint-Venant share, 2 pi R t^3 / 3, which thin-wall theory carries
        "tube_exact": {"EA": E * 2 * np.pi * R * t, "EI_X": E * np.pi * R**3 * t,
                       "GJ": G * 2 * np.pi * R**3 * t + G * 2 * np.pi * R * t**3 / 3},
        "tube_iso": [np.array(_tube(n, iso).timoshenko_stiffness()).tolist() for n in THIN_N],
        "tube_cus": [np.array(_tube(n, cus30).timoshenko_stiffness()).tolist() for n in THIN_N],
        "two_cell": [np.array(_two_cell(n, skin, web).timoshenko_stiffness()).tolist() for n in TWO_CELL_N],
    }
    return out


def solve():
    return {"square": square(), "CAS": box(cas(BOX_ANGLE)), "CUS": box(cus(BOX_ANGLE)), "thin": thin_walled()}


# ----------------------------------------------------------------------------- analysis
def square_gci(r):
    """Per element kind and term: the GCI of the three meshes, and the exact value."""
    s = r["square"]
    out = {}
    for kind in SQUARE_N:
        h = [1.0 / n for n in s[kind]["n"]][::-1]               # fine first
        Ks = [np.array(K) for K in s[kind]["K"]][::-1]
        out[kind] = {t: gci_of(h, [K[i, i] for K in Ks]) | {"exact": s["exact"][t]} for i, t in enumerate(TERMS)}
    return out


def box_terms(K):
    """The diagonal terms and the couplings above COUPLING_MIN, as (name, i, j)."""
    d = np.sqrt(np.abs(np.diag(K)))
    out = [(t, i, i) for i, t in enumerate(TERMS)]
    for i in range(6):
        for j in range(i + 1, 6):
            if abs(K[i, j]) > COUPLING_MIN * d[i] * d[j]:
                out.append((f"{TERMS[i]}-{TERMS[j]}", i, j))
    return out


def box_gci(r, name):
    """Per term: the GCI of the two three-mesh windows (coarse window first)."""
    b = r[name]
    Ks = [np.array(K) for K in b["K"]]
    h = [1.0 / f for f in b["refine"]]
    out = {}
    for label, i, j in box_terms(Ks[-1]):
        rho = Ks[-1][i, j] / math.sqrt(abs(Ks[-1][i, i] * Ks[-1][j, j]))
        windows = []
        for w in range(len(Ks) - 2):
            idx = [w + 2, w + 1, w]                              # fine first
            windows.append(gci_of([h[k] for k in idx], [Ks[k][i, j] for k in idx]))
        out[label] = {"rho": rho, "windows": windows}
    return out


def series_gci(Ks, ns):
    """GCI of every diagonal term and coupling above COUPLING_MIN, two windows, from
    stiffnesses on meshes of ``ns`` segments (coarse first); h = 1 / n."""
    Ks = [np.array(K) for K in Ks]
    h = [1.0 / n for n in ns]
    out = {}
    for label, i, j in box_terms(Ks[-1]):
        rho = Ks[-1][i, j] / math.sqrt(abs(Ks[-1][i, i] * Ks[-1][j, j]))
        windows = [gci_of([h[k] for k in (w + 2, w + 1, w)], [Ks[k][i, j] for k in (w + 2, w + 1, w)])
                   for w in range(len(Ks) - 2)]
        out[label] = {"rho": rho, "windows": windows}
    return out


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("17 solution verification gci")
    sq = square_gci(r)
    for kind, (lo, hi), tol in (("Q8", (3.5, 4.5), 1e-6), ("Q4", (1.9, 2.1), 1e-4)):
        for t in ("GA_X", "GJ"):
            g = sq[kind][t]
            c.true(f"square {kind} {t}: observed order {g['order']:.2f} in [{lo}, {hi}]", lo <= g["order"] <= hi,
                   f"{kind}: h^{4 if kind == 'Q8' else 2}", g["order"])
            c.close(f"square {kind} {t}: extrapolated value", g["extrapolated"], g["exact"], tol,
                    "5/6 G A" if t == "GA_X" else "Saint-Venant series")
            true_err = abs(g["fine"] - g["exact"]) / abs(g["exact"])
            c.true(f"square {kind} {t}: GCI {g['gci']:.1e} bounds the true error {true_err:.1e}",
                   true_err <= g["gci"], "Celik et al. (2008)", true_err)
        for t in ("EA", "EI_X", "EI_Y"):
            g = sq[kind][t]
            c.true(f"square {kind} {t}: exact on every mesh (GCI 0)", g["converged"] and g["gci"] == 0.0,
                   "linear displacement field")
            c.close(f"square {kind} {t}", g["fine"], g["exact"], 1e-10, "b h, b h^3 / 12")
    for name in ("CAS", "CUS"):
        bg = box_gci(r, name)
        gj = bg["GJ"]["windows"]
        for w, g in enumerate(gj):
            c.true(f"{name} GJ, window {w + 1}: order {g['order']:.3f} near 4/3", abs(g["order"] - 4 / 3) <= 0.05,
                   "re-entrant corner, lambda = 2/3", g["order"])
        for label, v in bg.items():
            fine = v["windows"][-1]
            orders = [g["order"] for g in v["windows"]]
            if label in TERMS:
                c.true(f"{name} {label}: order {orders[-1]:.2f} between 1.1 and 1.8", 1.1 <= orders[-1] <= 1.8,
                       "singular corners", orders[-1])
                c.true(f"{name} {label}: windows agree in order ({orders[0]:.2f}, {orders[1]:.2f})",
                       abs(orders[1] - orders[0]) <= 0.25, "asymptotic range", orders[1] - orders[0])
            c.true(f"{name} {label}: GCI on the finest mesh {fine['gci']:.1e} below 1e-3", fine["gci"] < 1e-3,
                   "solution verification", fine["gci"])
            c.true(f"{name} {label}: GCI falls with refinement", v["windows"][1]["gci"] < v["windows"][0]["gci"],
                   "monotone convergence")
    th = r["thin"]
    for name, Ks in th["box"].items():
        K0 = np.array(Ks[0])
        scale = np.sqrt(np.abs(np.outer(np.diag(K0), np.diag(K0))))
        diff = max(float(np.max(np.abs(np.array(K) - K0) / scale)) for K in Ks)
        c.true(f"thin-walled {name} box: straight walls give the same 6 x 6 for 2, 4 and 8 segments a wall "
               f"(largest normalised difference {diff:.0e})", diff < 1e-12, "piecewise-exact wall integrals", diff)
    tube = series_gci(th["tube_iso"], THIN_N)
    for label, ref in (("EA", th["tube_exact"]["EA"]), ("EI_X", th["tube_exact"]["EI_X"]),
                       ("GJ", th["tube_exact"]["GJ"])):
        g = tube[label]["windows"][-1]
        c.true(f"thin-walled Al tube {label}: order {g['order']:.3f} near 2", abs(g["order"] - 2) <= 0.05,
               "polygon error ~ h^2", g["order"])
        c.close(f"thin-walled Al tube {label}: extrapolated value", g["extrapolated"], ref, 1e-4,
                "thin ring (+ wall's own torsion for GJ); the rest is O((t/R)^2) wall bending")
        err = abs(g["fine"] / ref - 1)
        c.true(f"thin-walled Al tube {label}: GCI {g['gci']:.1e} bounds the true error {err:.1e}", err <= g["gci"],
               "Celik et al. (2008)", err)
    for name, Ks, ns in (("+30 carbon tube", th["tube_cus"], THIN_N), ("two-cell ellipse", th["two_cell"], TWO_CELL_N)):
        for label, v in series_gci(Ks, ns).items():
            w = v["windows"]
            c.true(f"thin-walled {name} {label}: order {w[-1]['order']:.3f} near 2, the coarse window's within 0.15",
                   abs(w[-1]["order"] - 2) <= 0.05 and abs(w[0]["order"] - 2) <= 0.15, "polygon error ~ h^2", w[-1]["order"])
            c.true(f"thin-walled {name} {label}: GCI on the finest {w[-1]['gci']:.1e} below 1e-3",
                   w[-1]["gci"] < 1e-3, "solution verification", w[-1]["gci"])
    return c


# ----------------------------------------------------------------------------- figures
def figure_convergence(r):
    s, sq = r["square"], square_gci(r)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.2))
    ax = axes[0]
    for k, kind in enumerate(SQUARE_N):
        h = np.array([B / n for n in s[kind]["n"]])
        for m, (t, i) in enumerate((("GA_X", 0), ("GJ", 5))):
            err = [abs(K[i][i] / s["exact"][t] - 1) for K in s[kind]["K"]]
            ax.loglog(h, err, "o-" if m == 0 else "s--", color=SERIES[k], label=f"{kind} {t}")
        p = sq[kind]["GJ"]["order"]
        ax.text(h[-1], abs(s[kind]["K"][-1][5][5] / s["exact"]["GJ"] - 1) * 0.4, f"p = {p:.2f}", fontsize=8,
                color=SERIES[k])
    ax.set_xlabel("element size h [m]")
    ax.set_ylabel("relative error against the exact value")
    ax.set_title("Isotropic square: Q8 at h^4, Q4 at h^2", loc="left")
    ax.legend(fontsize=8)
    ax = axes[1]
    for k, name in enumerate(("CAS", "CUS")):
        Ks = [np.array(K) for K in r[name]["K"]]
        bg = box_gci(r, name)
        h = np.array([1.0 / f for f in r[name]["refine"]])
        for m, (t, i) in enumerate((("GJ", 5), ("GA_X", 0))):
            ext = bg[t]["windows"][-1]["extrapolated"]
            ax.loglog(h[:-1], [abs(K[i, i] / ext - 1) for K in Ks[:-1]], "o-" if m == 0 else "s--",
                      color=SERIES[k + 2], label=f"{name} {t}")
    ax.loglog(h[:2], 2e-3 * h[:2] ** (4 / 3), color=REFERENCE, ls=":", label="slope 4/3")
    ax.set_xlabel("relative element size (1 = the example 09 mesh)")
    ax.set_ylabel("distance from the extrapolated value")
    ax.set_title("CAS and CUS boxes: h^(4/3), set by the inner corners", loc="left")
    ax.legend(fontsize=8)
    fig.text(0.0, -0.04, "The box's error is measured against its own Richardson-extrapolated value; the finest mesh "
             "is left out because its distance is the extrapolation's own residual.", fontsize=7.5,
             color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "convergence.png")


def figure_gci(r):
    fig, ax = plt.subplots(figsize=(10, 4.2))
    labels = []
    for k, name in enumerate(("CAS", "CUS")):
        bg = box_gci(r, name)
        for label, v in bg.items():
            x = len(labels)
            labels.append(f"{name}\n{label.replace('-', '-')}")
            ax.bar(x, 100 * v["windows"][-1]["gci"], color=SERIES[k + 2])
    ax.set_xticks(range(len(labels)), labels, fontsize=7, rotation=60)
    ax.set_yscale("log")
    ax.set_ylabel("GCI on the finest mesh [%]")
    ax.set_title(f"Every term of the CAS and CUS boxes ({BOX_ANGLE:g} deg): within 0.1 % on the finest mesh",
                 loc="left")
    fig.tight_layout()
    save(fig, __file__, "box_gci.png")


def figure_thin(r):
    th = r["thin"]
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for k, (name, Ks, ns, t) in enumerate((("Al tube GJ", th["tube_iso"], THIN_N, 5),
                                           ("+30 carbon tube GJ", th["tube_cus"], THIN_N, 5),
                                           ("two-cell ellipse GJ", th["two_cell"], TWO_CELL_N, 5),
                                           ("two-cell ellipse GA_Y", th["two_cell"], TWO_CELL_N, 1))):
        ext = series_gci(Ks, ns)[TERMS[t]]["windows"][-1]["extrapolated"]
        ax.loglog([1.0 / n for n in ns[:-1]], [abs(K[t][t] / ext - 1) for K in Ks[:-1]], "o-" if k < 2 else "s--",
                  color=SERIES[k], label=name)
    hh = np.array([1 / 16, 1 / 64])
    ax.loglog(hh, 2.0 * hh**2, color=REFERENCE, ls=":", label="slope 2")
    ax.set_xlabel("1 / number of segments")
    ax.set_ylabel("distance from the extrapolated value")
    ax.set_title("Thin-walled section: curved walls converge at h^2; straight walls are exact", loc="left")
    ax.legend(fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "thin_walled_convergence.png")


def report(r):
    sq = square_gci(r)
    for kind, terms in sq.items():
        for t, g in terms.items():
            print(f"square {kind} {t:5s} p {g['order']:7.3f}  GCI {g['gci']:.2e}  ext/exact {g['extrapolated'] / g['exact']:.9f}")
    for name in ("CAS", "CUS"):
        for label, v in box_gci(r, name).items():
            w = v["windows"]
            print(f"{name} {label:12s} rho {v['rho']:+.3f}  p {w[0]['order']:.3f} {w[1]['order']:.3f}  "
                  f"GCI {w[0]['gci']:.2e} {w[1]['gci']:.2e}")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse", action="store_true", help="redraw from data/results.json")
    args = parser.parse_args()
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        r = solve()
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1, default=float))
    report(r)
    figure_convergence(r)
    figure_gci(r)
    figure_thin(r)
    check(r).report()


if __name__ == "__main__":
    main()
