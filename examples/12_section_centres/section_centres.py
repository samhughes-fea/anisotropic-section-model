"""Centres and axes of a section, and how the webs and spar caps move them.

A beam model reduces a section to a point on its reference axis, but four different
points of the section matter, and on a composite blade section none of them coincide:

- the **geometric centroid**, the centroid of the wall area, ignoring the materials;
- the **tension (elastic) centre**, where an axial force stretches the section without
  bending it: the stiffness-weighted centroid, int E X dA / int E dA for walls without
  couplings;
- the **shear centre**, where a transverse force bends the section without twisting it;
- the **mass centre**, the density-weighted centroid, where the inertia force of a
  translation acts.

The **elastic axis** is the line of shear centres along the span: a force on it bends
the blade without twisting it. It is a property of the blade, not of one section.

The example computes the four on two sections:

1. **A single-cell box** (0.4 x 0.2 m on the mid-line) of aluminium walls whose top
   flange is a thicker unidirectional carbon cap. The tension and mass centres move
   towards the cap by amounts the closed forms give exactly; the shear centre moves
   too, and is checked against the solid section of the same box. Every centre moves
   rigidly with the section when it is translated.
2. **The three-cell blade section** of examples 02 and 18 (NACA 0024, 1 m chord), built by
   the geometry kernel: the four centres in chord fraction as the rear web moves aft,
   with glass and with carbon spar caps.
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
from anisotropic_section_model import SolidSection, ThinWalledSection  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.structured import Patch, structured_mesh  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library, integrate_abd  # noqa: E402

DATA = HERE / "data" / "results.json"

# box: mid-line width (along Y, edgewise) and depth (along X, flapwise)
BOX_B, BOX_H = 0.4, 0.2
T_AL, N_CAP, T_PLY = 2e-3, 8, 0.5e-3          # aluminium walls; carbon cap of 8 plies (4 mm)
# blade section of examples 02 and 18
CHORD, LENGTH, PITCH_AXIS = 1.0, 6.0, 0.3
FRONT_WEB = 0.18
REAR_WEBS = [0.36, 0.42, 0.48, 0.54, 0.60, 0.66]
CENTRES = ("geometric centroid", "tension centre", "shear centre", "mass centre")


# ----------------------------------------------------------------------------- helpers
def segments(a, b, n, lam, name=""):
    a, b = np.asarray(a, float), np.asarray(b, float)
    p = [a + (b - a) * k / n for k in range(n + 1)]
    return [(p[k], p[k + 1], lam, name) for k in range(n)]


def geometric_centroid(sec):
    """Area centroid (X, Y) of the walls on their mid-lines, materials ignored."""
    P = sec.points
    mid = 0.5 * (P[sec.start] + P[sec.end])
    w = sec.thickness * sec.length
    return tuple((w[:, None] * mid).sum(axis=0) / w.sum())


def mass_centre(m6):
    """(X, Y) of the mass centre from a 6 x 6 mass matrix about the origin (BeamDyn's form)."""
    m = m6[0, 0]
    return (-m6[2, 4] / m, m6[2, 3] / m)


def centres(sec):
    return {"geometric centroid": geometric_centroid(sec), "tension centre": tuple(sec.centroid),
            "shear centre": tuple(sec.shear_centre), "mass centre": mass_centre(sec.mass_matrix())}


# ----------------------------------------------------------------------------- the box
#: top flanges: (material, ply angles), 0.5 mm plies for carbon; the other walls are 2 mm aluminium
TOPS = {"Al 4 mm": ("Al-6061-T6", [0] * 2, 2e-3),
        "carbon [0]8": ("T300/5208", [0] * 8, T_PLY),
        "carbon [45/-45/-45/45]2": ("T300/5208", [45, -45, -45, 45] * 2, T_PLY)}


def box_laminates(lib, top):
    mat, angles, t = TOPS[top]
    return {"al": Laminate.from_angles(lib.get("Al-6061-T6"), [0], T_AL),
            "top": Laminate.from_angles(lib.get(mat), angles, t)}


def box_thin(lib, top, shift=(0.0, 0.0), per_wall=8):
    """Thin-walled box in B: X flapwise (depth), Y edgewise (width); the chosen top flange at X = +h/2."""
    lams = box_laminates(lib, top)
    b, h, s = BOX_B, BOX_H, np.asarray(shift, float)
    c = [np.array(p) + s for p in ((-h / 2, -b / 2), (-h / 2, b / 2), (h / 2, b / 2), (h / 2, -b / 2))]
    return ThinWalledSection.from_segments(
        segments(c[0], c[1], 2 * per_wall, lams["al"], "bottom") + segments(c[1], c[2], per_wall, lams["al"], "web")
        + segments(c[2], c[3], 2 * per_wall, lams["top"], "top") + segments(c[3], c[0], per_wall, lams["al"], "web"))


def box_solid(lib, top, refine=1):
    """The same box as a Q8 solid mesh in the mesh's (x, y) = (Y, X), walls centred on the mid-lines,
    one element row per top-flange ply."""
    mat, angles, tp = TOPS[top]
    mats = {1: SolidMaterial.from_material_card(lib.get("Al-6061-T6")), 2: SolidMaterial.from_material_card(lib.get(mat))}
    b, h, ta, tc, n = BOX_B, BOX_H, T_AL, len(angles) * tp, len(angles)
    r = refine

    def al(u, v):
        return (1, 0.0)

    def ply(u, v):        # v runs from the inner face out
        return (2, float(angles[min(int(v * n), n - 1)]))

    patches = []
    xs = [-b / 2 - ta / 2, -b / 2 + ta / 2, b / 2 - ta / 2, b / 2 + ta / 2]
    for (a, e), cells in zip(zip(xs[:-1], xs[1:]), (2 * r, 40 * r, 2 * r)):
        patches.append(Patch(lambda u, v, a=a, e=e: (a + u * (e - a), -h / 2 - ta / 2 + v * ta), cells, 2 * r, al))
        patches.append(Patch(lambda u, v, a=a, e=e: (a + u * (e - a), h / 2 - tc / 2 + v * tc), cells, n * r, ply))
    y0, y1 = -h / 2 + ta / 2, h / 2 - tc / 2
    for xw in (-b / 2, b / 2):
        patches.append(Patch(lambda u, v, xw=xw: (xw + ta / 2 - v * ta, y0 + u * (y1 - y0)), 20 * r, 2 * r, al))
    return SolidSection(structured_mesh(patches, mats, "Q8"))


def wall_props(lib, lam):
    """Axial stiffness E t (the other wall forces free), shear stiffness G t, mass rho t and thickness t."""
    F = np.linalg.inv(integrate_abd(lam)[:3, :3])
    return {"Et": 1.0 / F[0, 0], "Gt": 1.0 / F[2, 2], "rt": sum(p.thickness * p.material.density for p in lam.plies),
            "t": lam.thickness}


def box_closed_forms(lib, top):
    """X of the tension, mass and area centres: each wall weighted by E t, rho t or t over its length."""
    lams = box_laminates(lib, top)
    w = {k: wall_props(lib, lam) for k, lam in lams.items()}
    b, h = BOX_B, BOX_H

    def weighted(key):
        return (w["top"][key] - w["al"][key]) * b * (h / 2) / ((w["top"][key] + w["al"][key]) * b + 2 * w["al"][key] * h)

    return {"tension centre": weighted("Et"), "mass centre": weighted("rt"), "geometric centroid": weighted("t"),
            "walls": w}


def box_results(lib):
    out = {}
    shift = (0.13, -0.27)
    for top in TOPS:
        thin, solid, moved = box_thin(lib, top), box_solid(lib, top), box_thin(lib, top, shift)
        out[top] = {"thin": {k: list(v) for k, v in centres(thin).items()},
                    "solid": {"tension centre": list(solid.tension_centre), "shear centre": list(solid.shear_centre),
                              "mass centre": list(mass_centre(solid.mass_matrix()))},
                    "moved": {k: list(v) for k, v in centres(moved).items()}, "shift": list(shift),
                    "closed": box_closed_forms(lib, top),
                    "contour": [[list(map(float, thin.points[i])), list(map(float, thin.points[j]))]
                                for i, j in zip(thin.start, thin.end)],
                    "kind": ["cap" if w.name == "top" else "al" for w in thin.walls]}
    return out


# ----------------------------------------------------------------------------- the blade
def blade_section(lib, rear_web, caps):
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    lams = {"skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
            "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
            "cap": Laminate.from_angles(carbon if caps == "carbon" else glass, [0] * 16, 0.5e-3)}
    airfoil = Airfoil.naca4("0024")
    stations = [Station(0.0, CHORD, airfoil, pitch_axis=PITCH_AXIS), Station(LENGTH, CHORD, airfoil, pitch_axis=PITCH_AXIS)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", lams["skin"].thickness, spar_cap_thickness=lams["cap"].thickness,
                        shear_web_thickness=lams["web"].thickness, web_positions=(FRONT_WEB, rear_web),
                        pitch_axis=PITCH_AXIS)
    return ThinWalledSection.from_geometry(geo.section_at(0.5 * LENGTH), lams)


def blade_results(lib):
    out = {}
    for caps in ("glass", "carbon"):
        rows = []
        for rw in REAR_WEBS:
            sec = blade_section(lib, rw, caps)
            P = sec.points
            le = float(P[:, 1].min())
            c = centres(sec)
            rows.append({"rear_web": rw, "n_cells": int(sec.n_cells), "le": le,
                         "chordwise": {k: (v[1] - le) / CHORD for k, v in c.items()},
                         "flapwise": {k: v[0] / CHORD for k, v in c.items()}})
        out[caps] = rows
    sec = blade_section(lib, 0.48, "carbon")
    out["drawing"] = {"contour": [[list(map(float, sec.points[i])), list(map(float, sec.points[j]))]
                                  for i, j in zip(sec.start, sec.end)],
                      "centres": {k: list(v) for k, v in centres(sec).items()},
                      "kind": ["cap" if "cap" in w.name else "al" for w in sec.walls]}
    return out


def solve():
    lib = create_default_library()
    return {"box": box_results(lib), "blade": blade_results(lib)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("12 section centres")
    h = BOX_H
    for top, bx in r["box"].items():
        for k in ("tension centre", "mass centre", "geometric centroid"):
            c.close(f"box, {top}: {k} X against the weighted wall centroid", bx["thin"][k][0],
                    bx["closed"][k], 1e-9, "closed form", scale=h)
        for k in CENTRES:
            c.close(f"box, {top}: {k} on the axis of symmetry, Y = 0", bx["thin"][k][1], 0.0, 1e-9, "symmetry", scale=h)
        for k in ("tension centre", "shear centre", "mass centre"):
            c.close(f"box, {top}: {k} X, thin-walled against the solid section", bx["thin"][k][0], bx["solid"][k][0],
                    0.01, "solid section, 1 % of the depth", scale=h)
        w = bx["closed"]["walls"]
        tc, sc = bx["thin"]["tension centre"][0], bx["thin"]["shear centre"][0]
        c.true(f"box, {top}: tension centre on the side of the flange with more E t ({tc:+.4f} m)",
               np.sign(tc) == np.sign(w["top"]["Et"] - w["al"]["Et"]), "axial stiffness")
        c.true(f"box, {top}: shear centre on the side of the flange with more G t ({sc:+.4f} m)",
               np.sign(sc) == np.sign(w["top"]["Gt"] - w["al"]["Gt"]), "shear stiffness")
        sx, sy = bx["shift"]
        for k in CENTRES:
            moved = [bx["moved"][k][i] - bx["thin"][k][i] for i in (0, 1)]
            c.true(f"box, {top}: {k} moves rigidly with the section",
                   bool(np.allclose(moved, [sx, sy], rtol=0, atol=1e-9 * h)), "rigid translation")
    bl = r["blade"]
    for caps in ("glass", "carbon"):
        rows = bl[caps]
        c.true(f"blade, {caps} caps: three cells at every rear-web position", all(x["n_cells"] == 3 for x in rows),
               "geometry kernel")
        s = [x["chordwise"]["shear centre"] for x in rows]
        c.true(f"blade, {caps} caps: shear centre moves aft as the rear web moves aft ({s[0]:.3f} to {s[-1]:.3f} c)",
               bool(np.all(np.diff(s) > 0)), "web position")
        for x in rows:
            for k in CENTRES:
                if not 0.0 < x["chordwise"][k] < 1.0:
                    c.true(f"blade, {caps} caps: {k} inside the chord", False, "geometry")
    g = [x["chordwise"]["tension centre"] - x["chordwise"]["geometric centroid"] for x in bl["carbon"]]
    gg = [x["chordwise"]["tension centre"] - x["chordwise"]["geometric centroid"] for x in bl["glass"]]
    c.true("blade: carbon caps pull the tension centre further from the geometric centroid than glass caps",
           bool(np.all(np.abs(g) > np.abs(gg))), "cap stiffness")
    return c


# ----------------------------------------------------------------------------- figures
MARK = {"geometric centroid": ("o", REFERENCE), "tension centre": ("s", SERIES[0]),
        "shear centre": ("D", SERIES[1]), "mass centre": ("^", SERIES[2])}


def draw_section(ax, contour, kinds, cs, title):
    for (p, q), k in zip(contour, kinds):
        ax.plot([p[1], q[1]], [p[0], q[0]], color=TEXT_SECONDARY if k == "al" else SERIES[3], lw=1.2 if k == "al" else 3)
    for k, v in cs.items():
        m, col = MARK[k]
        ax.plot(v[1], v[0], m, color=col, ms=8, mec="white", mew=1.5, label=k, ls="none")
    ax.set_aspect("equal")
    ax.set_title(title, loc="left")
    ax.set_xlabel("Y, edgewise [m]")
    ax.set_ylabel("X, flapwise [m]")


def figures(r):
    bl = r["blade"]
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.0), sharey=True)
    for ax, (top, bx) in zip(axs, r["box"].items()):
        draw_section(ax, bx["contour"], bx["kind"], bx["thin"], f"Top flange {top}")
    axs[0].legend(loc="lower center", frameon=False, fontsize=7, ncol=2)
    save(fig, __file__, "box_centres.png")
    fig, ax = plt.subplots(figsize=(10, 3.4))
    d = bl["drawing"]
    draw_section(ax, d["contour"], d["kind"], d["centres"], "Blade section, carbon caps, rear web at 0.48 c")
    ax.legend(loc="upper right", frameon=False, fontsize=8)
    save(fig, __file__, "blade_centres.png")

    fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
    for ax, caps in zip(axs, ("glass", "carbon")):
        rows = bl[caps]
        rw = [x["rear_web"] for x in rows]
        for k in CENTRES:
            m, col = MARK[k]
            ax.plot(rw, [x["chordwise"][k] for x in rows], marker=m, color=col, lw=2, ms=7, label=k)
        ax.plot(rw, rw, ls="--", color=TEXT_SECONDARY, lw=1, label="rear web")
        ax.axhline(FRONT_WEB, ls=":", color=TEXT_SECONDARY, lw=1, label="front web")
        ax.set_title(f"{caps.capitalize()} spar caps", loc="left")
        ax.set_xlabel("rear web position [chord]")
    axs[0].set_ylabel("chordwise position of the centre [chord]")
    axs[0].legend(frameon=False, fontsize=8)
    save(fig, __file__, "centres_against_web.png")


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
    for top, b in r["box"].items():
        w = b["closed"]["walls"]
        print(f"box, top flange {top}: E t {w['top']['Et'] / 1e6:.0f} MN/m, G t {w['top']['Gt'] / 1e6:.1f} MN/m "
              f"(other walls {w['al']['Et'] / 1e6:.0f}, {w['al']['Gt'] / 1e6:.1f})")
        for k in CENTRES:
            t, s = b["thin"][k], b["solid"].get(k)
            print(f"  {k:20s} X thin {t[0]:+.5f} m" + (f", solid {s[0]:+.5f} m" if s else "")
                  + (f", closed form {b['closed'][k]:+.5f} m" if k in b["closed"] else ""))
    for caps in ("glass", "carbon"):
        for x in r["blade"][caps]:
            print(f"blade {caps:6s} rear web {x['rear_web']:.2f} c: " + ", ".join(
                f"{k.split()[0]} {x['chordwise'][k]:.3f}" for k in CENTRES))
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
