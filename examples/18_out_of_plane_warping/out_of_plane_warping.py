"""Out-of-plane deformation of a section: its warping modes and how far they reach.

A section deforms out of its own plane by warping: points move along the beam axis,
so plane sections do not stay plane. Three kinds are kept apart:

1. **Saint-Venant torsional warping**, the function omega that a free twist produces.
   Restraining it at a clamp gives the bimoment and the warping stresses (Vlasov,
   Benscoter; examples 01 and 02).
2. **Shear (flexural) warping**, the warping a shear force produces, behind the shear
   coefficient (example 16).
3. **Shear-lag modes**, the warping beyond the Saint-Venant fields. They are excited
   only where the Saint-Venant state is disturbed (a clamp, a point load, a ply drop)
   and decay along the beam with their own lengths. ``CrossSectionModes`` finds them
   from ``E x = mu A x`` (membrane shear stiffness against axial stiffness): mode
   ``j`` decays as ``exp(-sqrt(mu_j) x)``, so ``1 / sqrt(mu_j)`` is its decay length.

The example does this on the three-cell blade section of example 02, built by the
geometry kernel (NACA 0024, 1 m chord, glass skins and webs, carbon spar caps), and
reports each mode's decay length in chords against the Benscoter torsional decay
length. That says how far from a clamp, a load or a ply drop the Saint-Venant 6 x 6
can be trusted along a blade.

Closed-form checks:

- the torsional warping of a single-cell box at its corners, Bredt and Benscoter:
  |omega_c| = (b h / 4) |b / (G t)_f - h / (G t)_w| / (b / (G t)_f + h / (G t)_w),
  for walls of different thickness and for a composite box;
- the lowest shear-lag eigenvalue of a thin circular tube, mu_2 = (A66 / A11) (2 / R)^2
  with the wall's membrane stiffnesses (hoop force released), for an aluminium wall
  and a balanced [45/-45]s carbon wall, and the polygon converging to it at second
  order in the segment length.

Figures: the blade section's torsional warping and first shear-lag modes; the decay
lengths; the tube's convergence.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
from matplotlib.collections import LineCollection  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import DIVERGING, REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from _shared.binding import by_kind  # noqa: E402
from anisotropic_section_model import ThinWalledSection  # noqa: E402
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library, integrate_abd  # noqa: E402

DATA = HERE / "data" / "results.json"

# the blade section of example 02
CHORD, LENGTH = 1.0, 6.0
WEBS = (0.18, 0.48)
N_SHOWN = 5                       # shear-lag modes drawn and tabulated
# single-cell box: mid-line width and depth, flange and web walls
BOX_B, BOX_H = 0.4, 0.2
# thin tube
R_TUBE = 0.1
TUBE_N = [32, 64, 128, 256]


# ----------------------------------------------------------------------------- sections
def blade_laminates(lib):
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    return by_kind({"skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
            "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
            "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)})


def blade_section(lib):
    """Example 02's section, cut from the geometry kernel's blade at mid-span."""
    lams = blade_laminates(lib)
    airfoil = Airfoil.naca4("0024")
    stations = [Station(0.0, CHORD, airfoil, pitch_axis=0.3), Station(LENGTH, CHORD, airfoil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", lams["skin"].thickness, spar_cap_thickness=lams["cap"].thickness,
                        shear_web_thickness=lams["web"].thickness, web_positions=WEBS, pitch_axis=0.3, trailing_edge="pinch")
    return ThinWalledSection.from_geometry(geo.section_at(0.5 * LENGTH), lams)


def segments(a, b, n, lam):
    a, b = np.asarray(a, float), np.asarray(b, float)
    p = [a + (b - a) * k / n for k in range(n + 1)]
    return [(p[k], p[k + 1], lam) for k in range(n)]


def box(flange, web, n=8):
    b, h = BOX_B, BOX_H
    return ThinWalledSection.from_segments(
        segments((b / 2, -h / 2), (b / 2, h / 2), n, web) + segments((b / 2, h / 2), (-b / 2, h / 2), 2 * n, flange)
        + segments((-b / 2, h / 2), (-b / 2, -h / 2), n, web) + segments((-b / 2, -h / 2), (b / 2, -h / 2), 2 * n, flange))


def tube(n, lam):
    th = np.linspace(0.0, 2 * np.pi, n + 1)
    p = np.c_[R_TUBE * np.cos(th), R_TUBE * np.sin(th)]
    return ThinWalledSection.from_segments([(p[k], p[k + 1], lam) for k in range(n)])


def membrane(lam):
    """Membrane axial and shear stiffness of a wall with the hoop force released: (A11, A66) [N/m]."""
    A = integrate_abd(lam)[:3, :3]            # order (xx, ss, xs)
    cond = A - np.outer(A[:, 1], A[1, :]) / A[1, 1]
    return float(cond[0, 0]), float(cond[2, 2])


# ----------------------------------------------------------------------------- results
def mode_on_points(modes, j):
    """Warping mode ``j`` at the section points (the analysis' point DOFs)."""
    an = modes.analysis
    om = modes.warping_mode(j)
    return np.array([om[an.point_dof[pid]] for pid in sorted(an.point_dof)])


def blade_results(lib):
    sec = blade_section(lib)
    modes = CrossSectionModes(sec.analysis)
    p = modes.n_sv_warping
    mu = modes.warping_eigenvalues
    shown = list(range(p, p + N_SHOWN))
    return {"points": sec.points.tolist(), "start": sec.start.tolist(), "end": sec.end.tolist(),
            "n_cells": int(sec.n_cells), "n_walls": len(sec.walls),
            "omega": np.asarray(sec.omega).tolist(),
            "n_sv": p, "mu_sv": mu[:p].tolist(), "mu_shear_lag": mu[p:p + N_SHOWN].tolist(),
            "modes": [mode_on_points(modes, j).tolist() for j in shown],
            "benscoter_decay": float(sec.decay_length), "GJ": float(sec.GJ), "EGamma": float(sec.EGamma)}


def box_results(lib):
    al, cf = lib.get("Al-6061-T6"), lib.get("T300/5208")
    cases = {"Al, equal walls": (Laminate.from_angles(al, [0], 2e-3), Laminate.from_angles(al, [0], 2e-3)),
             "Al, webs half as thick (warping-free)": (Laminate.from_angles(al, [0], 2e-3), Laminate.from_angles(al, [0], 1e-3)),
             "carbon flanges [0/45/-45/90]s, carbon +-45 webs": (
                 Laminate.from_angles(cf, [0, 45, -45, 90, 90, -45, 45, 0], 0.25e-3),
                 Laminate.from_angles(cf, [45, -45, -45, 45], 0.25e-3))}
    out = {}
    for name, (flange, web) in cases.items():
        s = box(flange, web)
        gt_f, gt_w = membrane(flange)[1], membrane(web)[1]
        b, h = BOX_B, BOX_H
        exact = (b * h / 4) * abs(b / gt_f - h / gt_w) / (b / gt_f + h / gt_w)
        P = np.asarray(s.points)
        corners = [int(np.argmin(np.hypot(P[:, 0] - x, P[:, 1] - y)))
                   for x, y in ((b / 2, h / 2), (-b / 2, h / 2), (-b / 2, -h / 2), (b / 2, -h / 2))]
        om = np.asarray(s.omega)
        out[name] = {"corners": om[corners].tolist(), "exact": exact, "mean": float(np.mean(om))}
    return out


def tube_results(lib):
    al, cf = lib.get("Al-6061-T6"), lib.get("T300/5208")
    walls = {"Al-6061-T6": Laminate.from_angles(al, [0], 2e-3),
             "T300/5208 [45/-45]s": Laminate.from_angles(cf, [45, -45, -45, 45], 0.5e-3)}
    out = {}
    for name, lam in walls.items():
        a11, a66 = membrane(lam)
        mu = []
        for n in TUBE_N:
            m = CrossSectionModes(tube(n, lam).analysis)
            mu.append(float(m.warping_eigenvalues[m.n_sv_warping]))
        out[name] = {"exact": a66 / a11 * (2.0 / R_TUBE) ** 2, "mu": mu}
    return out


def solve():
    lib = create_default_library()
    return {"blade": blade_results(lib), "box": box_results(lib), "tube": tube_results(lib)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("18 out-of-plane warping")
    for name, d in r["box"].items():
        for k, v in enumerate(d["corners"]):
            c.close(f"box, {name}: |omega| at corner {k + 1}", abs(v), d["exact"], 1e-6, "Bredt / Benscoter")
        c.true(f"box, {name}: corners alternate in sign", np.all(np.sign(d["corners"]) == np.sign(d["corners"][0])
                                                                 * np.array([1, -1, 1, -1])), "antisymmetric warping")
    for name, d in r["tube"].items():
        c.close(f"tube, {name}: lowest shear-lag eigenvalue mu_2 on {TUBE_N[-1]} segments", d["mu"][-1], d["exact"],
                1e-3, "(A66 / A11) (2 / R)^2")
        err = np.abs(np.array(d["mu"]) / d["exact"] - 1.0)
        order = np.polyfit(np.log(1.0 / np.array(TUBE_N, float)), np.log(err), 1)[0]
        c.close(f"tube, {name}: polygon converges at second order", order, 2.0, 0.05, "chord error ~ h^2")
    b = r["blade"]
    c.true(f"blade section: three cells from the kernel's cut ({b['n_cells']})", b["n_cells"] == 3, "geometry kernel")
    mu = np.array(b["mu_shear_lag"])
    c.true("blade section: shear-lag eigenvalues ascend", bool(np.all(np.diff(mu) >= 0)), "mode ordering")
    ls = 1.0 / np.sqrt(mu)
    c.true(f"blade section: every shear-lag mode decays within half a chord ({ls.max():.3f} m)",
           bool(ls.max() < 0.5 * CHORD), "decay length 1 / sqrt(mu)")
    c.true(f"blade section: the first shear-lag mode reaches as far as the Benscoter torsional warping, within 2x "
           f"({ls[0]:.3f} against {b['benscoter_decay']:.3f} m)", bool(ls[0] < b["benscoter_decay"] * 2.0),
           "same order as restrained torsion")
    return c


# ----------------------------------------------------------------------------- figures
def draw(ax, b, values, title):
    P = np.array(b["points"])
    s, e = np.array(b["start"]), np.array(b["end"])
    v = np.asarray(values)
    lim = max(np.abs(v).max(), 1e-30)
    segs = np.stack([P[s][:, ::-1], P[e][:, ::-1]], axis=1)  # draw chordwise across: (Y, X)
    lc = LineCollection(segs, cmap=DIVERGING, linewidths=2.2)
    lc.set_array(0.5 * (v[s] + v[e]))
    lc.set_clim(-lim, lim)
    ax.add_collection(lc)
    ax.autoscale()
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, loc="left", fontsize=9)


def figure_modes(r):
    b = r["blade"]
    fig, axes = plt.subplots(3, 2, figsize=(9.0, 6.0))
    ax = axes.ravel()
    draw(ax[0], b, b["omega"], f"Torsional warping omega (Benscoter decay {b['benscoter_decay'] / CHORD:.2f} c)")
    for k, (m, mu) in enumerate(zip(b["modes"], b["mu_shear_lag"])):
        draw(ax[k + 1], b, m, f"Shear-lag mode {k + 1}: decays in {1 / np.sqrt(mu) / CHORD:.2f} c")
    fig.suptitle("Out-of-plane deformation of the blade section: warping (blue and red: opposite axial motion)",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    save(fig, __file__, "blade_warping_modes.png")


def figure_decay(r):
    b = r["blade"]
    ls = 1.0 / np.sqrt(np.array(b["mu_shear_lag"])) / CHORD
    labels = ["torsional\n(Benscoter)"] + [f"shear lag {k + 1}" for k in range(len(ls))]
    vals = [b["benscoter_decay"] / CHORD] + list(ls)
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    ax.bar(range(len(vals)), vals, color=[SERIES[1]] + [SERIES[0]] * len(ls), width=0.6)
    ax.set_xticks(range(len(vals)), labels, fontsize=8)
    ax.set_ylabel("decay length / chord")
    for k, v in enumerate(vals):
        ax.text(k, v, f"{v:.2f}", ha="center", va="bottom", fontsize=8, color=TEXT_SECONDARY)
    ax.set_title("How far each out-of-plane mode reaches from a disturbance", loc="left", fontsize=10)
    fig.tight_layout()
    save(fig, __file__, "decay_lengths.png")


def figure_tube(r):
    fig, ax = plt.subplots(figsize=(5.0, 3.6))
    h = 2 * np.pi * R_TUBE / np.array(TUBE_N, float)
    for (name, d), col in zip(r["tube"].items(), SERIES):
        err = np.abs(np.array(d["mu"]) / d["exact"] - 1.0)
        ax.loglog(h, err, "o-", color=col, label=name)
    ax.loglog(h, err[0] * (h / h[0]) ** 2, "--", color=REFERENCE, lw=1, label="h²")
    ax.set_xlabel("segment length h [m]")
    ax.set_ylabel("|mu_2 / exact - 1|")
    ax.set_title("Thin tube: lowest shear-lag eigenvalue against (A66/A11)(2/R)²", loc="left", fontsize=9)
    ax.legend(fontsize=8, frameon=False)
    fig.tight_layout()
    save(fig, __file__, "tube_shear_lag_convergence.png")


def report(r):
    b = r["blade"]
    print(f"blade section: {b['n_cells']} cells, {b['n_walls']} walls; Saint-Venant warping modes {b['n_sv']} "
          f"(mu {np.round(b['mu_sv'], 2).tolist()} 1/m^2); Benscoter decay {b['benscoter_decay']:.3f} m")
    for k, mu in enumerate(b["mu_shear_lag"]):
        print(f"  shear-lag mode {k + 1}: mu {mu:9.2f} 1/m^2, decay length {1 / np.sqrt(mu):.3f} m")
    for name, d in r["box"].items():
        print(f"box {name}: corners {np.round(d['corners'], 7).tolist()}, exact {d['exact']:.7f}")
    for name, d in r["tube"].items():
        print(f"tube {name}: mu_2 {np.round(d['mu'], 3).tolist()} exact {d['exact']:.3f}")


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
    figure_modes(r)
    figure_decay(r)
    figure_tube(r)
    check(r).report()


if __name__ == "__main__":
    main()
