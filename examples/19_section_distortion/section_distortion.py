"""In-plane distortion of a section: its modes, the wall bending that resists them, and how far they reach.

A section can change shape in its own plane. Its walls stay the same length but rotate at
the corners, so a box becomes a parallelogram. Nothing in the 6 x 6 resists this; only
the walls' own bending across their width does (the transverse bending stiffness D22 of
the laminate). Along the beam, the distortion also warps the section, which the walls'
axial stiffness resists. GBT puts the two together in each distortional mode k:

    C_k a'''' - D_k a'' + B_k a = q_k,

with C the warping stiffness, D the shear and twisting stiffness and B the transverse
wall-bending (frame) stiffness. This is a beam on an elastic foundation: a distortion
started by an eccentric load, a missing rib or a ply drop decays along the beam over a
length set by C, D and B. The section's in-plane distortion is carried by the walls
bending out of their own plane: in-plane for the section, out-of-plane for the wall.

Closed form: on a rectangular box (width b, depth h) with the same wall law everywhere,
the inextensible distortional mode turns the box into a parallelogram with its corners
warping +-U. The frame energy is 12 D22 gamma^2 / (b + h) for a shear angle
gamma = 8 U / (b h), and the warping energy is (1/3) Et U^2 (b + h), so

    lambda_d = B / C = 2304 D22 / (Et b^2 h^2 (b + h)^2),

leaving out the walls' bending along the beam (kappa_xx in C), a (t / b)^2 term.

The example checks this on three boxes of two shapes, its t^2 scaling, then computes the
distortional modes of the three-cell blade section of examples 02, 12 and 18 (cut by the
geometry kernel) and compares their decay lengths with the warping decay lengths of
example 18.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402

from _shared.binding import by_kind  # noqa: E402
from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model import ThinWalledSection  # noqa: E402
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes  # noqa: E402
from anisotropic_section_model.thin_walled.wall_stiffness import gbt_wall_stiffness  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"
SHAPES = [(0.4, 0.2), (0.3, 0.3)]          # box mid-line width b and depth h [m]
CHORD, LENGTH, PITCH_AXIS, WEBS = 1.0, 6.0, 0.3, (0.18, 0.48)
#: airfoil points of the blade cut; finer cuts make the distortional eigenproblem ill-conditioned
#: (very short walls near the trailing edge and the cap edges), so the cut is converged over these
AIRFOIL_POINTS = [31, 41, 61]
N_SHOWN = 3


# ----------------------------------------------------------------------------- helpers
def box_laminates(lib):
    al, cf = lib.get("Al-6061-T6"), lib.get("T300/5208")
    return {"Al 2 mm": Laminate.from_angles(al, [0], 2e-3),
            "Al 1 mm": Laminate.from_angles(al, [0], 1e-3),
            "carbon [0/90]s": Laminate.from_angles(cf, [0, 90, 90, 0], 0.5e-3),
            "carbon [45/-45]s": Laminate.from_angles(cf, [45, -45, -45, 45], 0.5e-3)}


def segments(a, b, n, lam):
    a, b = np.asarray(a, float), np.asarray(b, float)
    p = [a + (b - a) * k / n for k in range(n + 1)]
    return [(p[k], p[k + 1], lam) for k in range(n)]


def box(b, h, lam, n=4):
    c = [np.array(p) for p in ((-h / 2, -b / 2), (-h / 2, b / 2), (h / 2, b / 2), (h / 2, -b / 2))]
    return ThinWalledSection.from_segments(segments(c[0], c[1], n, lam) + segments(c[1], c[2], n, lam)
                                           + segments(c[2], c[3], n, lam) + segments(c[3], c[0], n, lam))


def decay(C, D, B):
    """Decay length of C a'''' - D a'' + B a = 0: 1 / Re(r) of the root with the smallest positive real part,
    and the D = 0 (beam on elastic foundation) value (4 C / B)^(1/4)."""
    r2 = np.roots([C, -D, B])
    r = np.concatenate([np.sqrt(r2.astype(complex)), -np.sqrt(r2.astype(complex))])
    re = r.real[r.real > 0]
    return float(1.0 / re.min()), float((4 * C / B) ** 0.25)


def mode_decays(m, n):
    fm = m.frame_matrices(n)
    return [decay(fm["C"][k, k], fm["D"][k, k], fm["B"][k, k]) for k in range(n)]


# ----------------------------------------------------------------------------- boxes
def box_results(lib):
    out = {}
    for name, lam in box_laminates(lib).items():
        for b, h in SHAPES:
            sec = box(b, h, lam)
            K = gbt_wall_stiffness(next(iter(sec.analysis.laminates.values()))).matrix   # the 5 x 5 GBT wall law
            Et, D22 = float(K[0, 0]), float(K[3, 3])
            m = CrossSectionModes(sec.analysis)
            (ld, ld0), = mode_decays(m, 1)
            out[f"{name}, {b:.1f} x {h:.1f}"] = {
                "laminate": name, "b": b, "h": h, "Et": Et, "D22": D22, "lambda": float(m.eigenvalues[0]),
                "closed": 2304 * D22 / (Et * b**2 * h**2 * (b + h) ** 2), "decay": ld, "decay_bef": ld0,
                "benscoter_decay": float(sec.decay_length), "mode": mode_xy(m, 0)}
    return out


def mode_xy(m, k):
    """Undeformed and modal in-plane displacement on the section's walls, in B: X up, Y across."""
    md = m.mode(k)
    xy, dy, dz = md["xy"], md["dy"], md["dz"]
    sec = m.section
    idx = {pid: i for i, pid in enumerate(sorted(sec.points))}
    walls = [[idx[w.start], idx[w.end]] for w in sec.walls]
    # analysis order (y, z) is the kernel's (x, y) = B's (Y, X)
    return {"Y": xy[:, 0].tolist(), "X": xy[:, 1].tolist(), "dY": dy.tolist(), "dX": dz.tolist(), "walls": walls}


# ----------------------------------------------------------------------------- blade
def blade_section(lib, n_points):
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    lams = {"skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
            "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
            "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)}
    airfoil = Airfoil.naca4("0024")
    stations = [Station(0.0, CHORD, airfoil, pitch_axis=PITCH_AXIS), Station(LENGTH, CHORD, airfoil, pitch_axis=PITCH_AXIS)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", lams["skin"].thickness, spar_cap_thickness=lams["cap"].thickness,
                        shear_web_thickness=lams["web"].thickness, web_positions=WEBS, pitch_axis=PITCH_AXIS,
                        n_airfoil_points=n_points, trailing_edge="pinch")
    return ThinWalledSection.from_geometry(geo.section_at(0.5 * LENGTH), by_kind(lams))


def blade_results(lib):
    out = {"points": AIRFOIL_POINTS, "lambda": [], "n_walls": [], "n_cells": []}
    for n in AIRFOIL_POINTS:
        sec = blade_section(lib, n)
        m = CrossSectionModes(sec.analysis)
        out["lambda"].append(m.eigenvalues[:N_SHOWN].tolist())
        out["n_walls"].append(len(sec.walls))
        out["n_cells"].append(int(sec.n_cells))
        if n == 41:
            out["decays"] = mode_decays(m, N_SHOWN)
            out["modes"] = [mode_xy(m, k) for k in range(N_SHOWN)]
            out["benscoter_decay"] = float(sec.decay_length)
    return out


def solve():
    lib = create_default_library()
    return {"box": box_results(lib), "blade": blade_results(lib)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("19 section distortion")
    bx = r["box"]
    for key, v in bx.items():
        c.close(f"box {key}: lowest distortional eigenvalue against 2304 D22 / (Et b^2 h^2 (b + h)^2)",
                v["lambda"], v["closed"], 2e-4, "parallelogram mode, wall bending along the beam left out")
    for b, h in SHAPES:
        thick, thin = bx[f"Al 2 mm, {b:.1f} x {h:.1f}"], bx[f"Al 1 mm, {b:.1f} x {h:.1f}"]
        c.close(f"box Al {b:.1f} x {h:.1f}: halving the wall divides the eigenvalue by 4", thick["lambda"] / thin["lambda"],
                4.0, 1e-3, "D22 / Et ~ t^2")
    for key, v in bx.items():
        if v["b"] != v["h"]:    # a square box with equal walls does not warp in torsion (example 18)
            c.true(f"box {key}: distortion reaches further than restrained warping "
                   f"({v['decay']:.2f} against {v['benscoter_decay']:.2f} m)", v["decay"] > v["benscoter_decay"],
                   "frame much softer than the walls in shear")
    bl = r["blade"]
    c.true(f"blade: three cells at every cut ({bl['n_cells']})", all(n == 3 for n in bl["n_cells"]), "geometry kernel")
    lam = np.array(bl["lambda"])
    for k in range(2):
        c.close(f"blade: distortional eigenvalue {k + 1} on the 41-point cut against the 61-point cut", lam[1, k], lam[2, k],
                5e-3, "converged cut")
    c.true("blade: eigenvalues ascend on every cut", bool(np.all(np.diff(lam, axis=1) > 0)), "mode ordering")
    d = [x[0] for x in bl["decays"]]
    c.true(f"blade: the first distortional mode reaches further than the Benscoter warping "
           f"({d[0]:.2f} against {bl['benscoter_decay']:.2f} m)", d[0] > bl["benscoter_decay"], "frame vs warping")
    return c


# ----------------------------------------------------------------------------- figures
def draw_mode(ax, md, title, scale):
    Y, X, dY, dX = (np.array(md[k]) for k in ("Y", "X", "dY", "dX"))
    for i, j in md["walls"]:
        ax.plot([Y[i], Y[j]], [X[i], X[j]], color=TEXT_SECONDARY, lw=0.8, ls=":")
        ax.plot([Y[i] + scale * dY[i], Y[j] + scale * dY[j]], [X[i] + scale * dX[i], X[j] + scale * dX[j]],
                color=SERIES[0], lw=1.6)
    ax.set_aspect("equal")
    ax.set_title(title, loc="left", fontsize=9)
    ax.axis("off")


def figures(r):
    bl, bx = r["blade"], r["box"]
    fig, axs = plt.subplots(1, 4, figsize=(13, 2.8), gridspec_kw={"width_ratios": [0.7, 1, 1, 1]})
    v = bx["Al 2 mm, 0.4 x 0.2"]
    draw_mode(axs[0], v["mode"], f"Box: decays over {v['decay']:.2f} m", 0.04)
    for k in range(N_SHOWN):
        draw_mode(axs[k + 1], bl["modes"][k], f"Blade mode {k + 1}: decays over {bl['decays'][k][0]:.2f} c", 0.05)
    save(fig, __file__, "distortional_modes.png")

    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    names = [k for k in bx if k.startswith(("Al 2", "carbon")) and bx[k]["b"] != bx[k]["h"]]
    x = np.arange(len(names))
    ax.bar(x - 0.2, [bx[k]["decay"] for k in names], 0.4, color=SERIES[0], label="distortion")
    ax.bar(x + 0.2, [bx[k]["benscoter_decay"] for k in names], 0.4, color=SERIES[1], label="restrained warping (Benscoter)")
    ax.set_xticks(x, [k.split(",")[0] for k in names], fontsize=8)
    ax.set_ylabel("decay length [m]")
    ax.set_title("How far a disturbance reaches along a 0.4 x 0.2 m box", loc="left")
    ax.legend(frameon=False, fontsize=8)
    ax.axhline(0, color=REFERENCE, lw=0.8)
    save(fig, __file__, "box_decay_lengths.png")


# ----------------------------------------------------------------------------- main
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
    for k, v in r["box"].items():
        print(f"box {k:26s} lambda {v['lambda']:.5g} (closed form {v['closed']:.5g}); decay {v['decay']:.3f} m "
              f"(D = 0: {v['decay_bef']:.3f}); Benscoter {v['benscoter_decay']:.3f} m")
    bl = r["blade"]
    for n, lam, nw in zip(bl["points"], bl["lambda"], bl["n_walls"]):
        print(f"blade cut on {n} airfoil points ({nw} walls): lambda {np.round(lam, 3).tolist()}")
    print("blade decay lengths [chord]: " + ", ".join(f"{d:.3f} (D = 0: {d0:.3f})" for d, d0 in bl["decays"])
          + f"; Benscoter {bl['benscoter_decay']:.3f}")
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
