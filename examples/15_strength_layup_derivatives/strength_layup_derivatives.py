"""Layup derivatives of a section's strength results, checked against rebuilt sections.

How much does the most exposed ply of a section gain or lose when one ply gets thicker or
turns? ``SectionStrength.derivative`` answers that exactly, for one ply angle or thickness,
with the section forces held fixed: the derivative of every ply stress through the section
solution and the stress recovery, times each criterion's stress gradient from
laminate-constitutive-model.

1. A composite box spar with different top and bottom flanges and ±45 webs, under all six
   section forces, as a thin-walled section and as a 2D-meshed (solid) section.
2. The exposure of every criterion (maximum stress, Tsai-Wu, Hashin, Puck) at its most
   exposed point, and its derivative for four layup parameters: the thickness of each
   flange's 0-degree ply, the angle of a top-flange 30-degree ply and of a web ply.
3. Each derivative against a central difference of two sections rebuilt with the ply
   changed, at the same point. A derivative is one-sided where the most exposed point,
   the governing criterion or the criterion's mode is about to switch; ``critical()``
   flags that as ``near_tie`` and the check then only records it.

Figure: the critical-point derivatives of both section models, exact bars and finite
difference markers.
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
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model.ply_failure import GRADIENT_CRITERIA, material_strength  # noqa: E402
from anisotropic_section_model.section_strength import SectionStrength  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall,  # noqa: E402
                                                   ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter  # noqa: E402

DATA = HERE / "data" / "results.json"

#: a representative unidirectional carbon/epoxy ply
CFRP = card_from_constants(E1=135e9, E2=10e9, G12=5e9, nu12=0.3, G13=5e9, G23=3.8e9, rho=1550.0)
STRENGTH = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
#: laminate id -> plies (angle in degrees, thickness in m), from the wall's bottom face
LAYUPS = {
    1: [(45.0, 0.5e-3), (-45.0, 0.5e-3), (0.0, 2.0e-3), (-45.0, 0.5e-3), (45.0, 0.5e-3)],   # bottom flange
    2: [(45.0, 1.0e-3), (-45.0, 1.0e-3), (-45.0, 1.0e-3), (45.0, 1.0e-3)],                  # webs
    3: [(0.0, 1.5e-3), (30.0, 0.5e-3), (-30.0, 0.5e-3)],                                     # top flange
}
#: mid-line box, m: WIDTH edgewise (along B's Y), DEPTH flapwise (along B's X); the top
#: flange is the one on the suction side (X > 0), the bottom flange on the pressure side
WIDTH, DEPTH = 0.4, 0.2
#: section forces in B, beam order [F_X, F_Y, N, M_X, M_Y, M_Z] (N, N m)
FORCES = [2.0e4, 1.0e4, 2.0e5, 4.0e4, 2.0e4, 1.5e4]
PARAMS = [LayupParameter(3, 0, "thickness"), LayupParameter(1, 2, "thickness"),
          LayupParameter(3, 1, "angle"), LayupParameter(2, 0, "angle")]
PARAM_NAMES = {"L3.p1.thickness": "top flange 0° ply thickness", "L1.p3.thickness": "bottom flange 0° ply thickness",
               "L3.p2.angle": "top flange 30° ply angle", "L2.p1.angle": "web +45° ply angle"}
#: central-difference steps (degrees, metres): the thin-walled recovery's interlaminar
#: stencil and the meshed section's sparse solves set them
STEPS = {"thin": {"angle": 1e-4, "thickness": 1e-8}, "solid": {"angle": 1e-2, "thickness": 1e-7}}
RTOL = {"thin": 1e-6, "solid": 1e-4}
TIE = 1e-3


def laminates(param=None, h=0.0):
    out = {}
    for lid, plies in LAYUPS.items():
        ps = []
        for j, (angle, t) in enumerate(plies):
            if param is not None and (param.laminate_id, param.ply) == (lid, j):
                angle, t = (angle + h, t) if param.kind == "angle" else (angle, t + h)
            ps.append(make_ply(CFRP, t, angle))
        out[lid] = WallLaminate(ps)
    return out


def place(position):
    """Which wall a point in B, (X, Y), lies on."""
    x, y = position
    if abs(abs(x) - DEPTH / 2) <= abs(abs(y) - WIDTH / 2):
        return "top flange" if x > 0 else "bottom flange"
    return "trailing web" if y > 0 else "leading web"


def geometry():
    """The box in the thin-walled engine's section coordinates, edgewise first."""
    w, d = WIDTH / 2, DEPTH / 2
    pts = {1: (-w, -d), 2: (w, -d), 3: (w, d), 4: (-w, d)}
    return MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2), MidlineWall(3, 3, 4, 3),
                                 MidlineWall(4, 4, 1, 2)])


def build(model, param=None, h=0.0):
    lams = laminates(param, h)
    if model == "thin":
        return SectionStrength.from_thin_walled(ThinWalledSectionAnalysis(geometry(), lams), STRENGTH,
                                                points_per_wall=6, points_per_ply=3)
    mesh = SectionMesh.from_thin_walled(geometry(), lams, elements_along=4)
    return SectionStrength.from_solid(SolidSectionAnalysis(mesh), STRENGTH)


def model_results(model):
    check = build(model)
    derivs = check.derivatives(PARAMS, FORCES, criteria=GRADIENT_CRITERIA, tol=TIE)
    out = {"n_points": int(check.n_points), "params": {}}
    for p, d in zip(PARAMS, derivs):
        h = STEPS[model][p.kind]
        plus = build(model, p, h).derivative(p, FORCES, criteria=GRADIENT_CRITERIA)
        minus = build(model, p, -h).derivative(p, FORCES, criteria=GRADIENT_CRITERIA)
        row = {}
        for c in GRADIENT_CRITERIA:
            cr = d.critical(c)
            fd = (plus.exposures[c][cr.index] - minus.exposures[c][cr.index]) / (2.0 * h)
            row[c] = {"exposure": cr.exposure, "d_exposure": cr.d_exposure, "fd": float(fd), "index": cr.index,
                      "position": check.position[cr.index].tolist(), "ply": int(check.ply[cr.index]),
                      "near_tie": cr.near_tie, "gap_point": cr.gap_point, "gap_criterion": cr.gap_criterion,
                      "gap_mode": cr.gap_mode}
        out["params"][p.label] = row
    return out


def per_unit(label):
    """Derivatives are per degree and per metre; the figure shows per degree and per 0.1 mm."""
    return 1e-4 if label.endswith("thickness") else 1.0


def report(r):
    for model in ("thin", "solid"):
        print(f"\n{model} section ({r[model]['n_points']} sampling points): critical exposure and its derivative")
        for label, row in r[model]["params"].items():
            print(f"  {PARAM_NAMES[label]} (per {'0.1 mm' if 'thickness' in label else 'degree'}):")
            for c, v in row.items():
                s = per_unit(label)
                tie = "  near tie" if v["near_tie"] else ""
                print(f"    {c:<10} f = {v['exposure']:.4f} in the {place(v['position'])}, ply {v['ply'] + 1}"
                      f"  df = {v['d_exposure'] * s:+.4e}"
                      f"  FD {v['fd'] * s:+.4e}{tie}")


def figure(r):
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6), sharey=True)
    labels = list(PARAM_NAMES)
    y = np.arange(len(labels))
    hgt = 0.8 / len(GRADIENT_CRITERIA)
    for ax, model, title in zip(axes, ("thin", "solid"), ("Thin-walled section", "2D-meshed section")):
        for k, (c, col) in enumerate(zip(GRADIENT_CRITERIA, SERIES)):
            yy = y - 0.4 + (k + 0.5) * hgt
            rows = [r[model]["params"][lab][c] for lab in labels]
            rel = [v["d_exposure"] * per_unit(lab) / v["exposure"] for v, lab in zip(rows, labels)]
            fdr = [v["fd"] * per_unit(lab) / v["exposure"] for v, lab in zip(rows, labels)]
            ax.barh(yy, rel, height=hgt * 0.9, color=col, label=c.replace("_", " "))
            ax.plot(fdr, yy, "|", color="k", ms=8, mew=1.2, label="finite difference" if k == 0 else None)
        ax.axvline(0.0, color="k", lw=0.6)
        ax.set_yticks(y, [PARAM_NAMES[lab] for lab in labels])
        ax.invert_yaxis()
        ax.set_xlabel("change of the critical exposure / exposure, per degree or per 0.1 mm")
        ax.set_title(title, loc="left")
    axes[1].legend(fontsize=8, loc="lower right")
    fig.suptitle("A thicker 0° ply in the critical flange relieves every criterion; the exact derivatives sit on "
                 "the finite differences", x=0.0, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.0, -0.03, f"Box {WIDTH:g} x {DEPTH:g} m on the mid-line, carbon/epoxy; forces [F_X, F_Y, N, M_X, M_Y, M_Z]"
             f" = [{', '.join(f'{v / 1e3:g}' for v in FORCES)}] kN, kN m in B. Each bar is the derivative at that criterion's most exposed point.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "strength_layup_derivatives.png")


def check(r):
    c = Checks("15 strength layup derivatives")
    for model in ("thin", "solid"):
        for label, row in r[model]["params"].items():
            for crit, v in row.items():
                name = f"{model}, {PARAM_NAMES[label]}, {crit}"
                if v["gap_mode"] < TIE:
                    # the criterion's mode switches at this point: a one-sided derivative
                    c.true(f"{name}: mode switch flagged as a near tie", v["near_tie"], ref="critical().near_tie")
                    continue
                # exact at the point, whether or not another point is close to it
                # (a derivative below 1 % of the exposure per degree is lost in the difference's round-off, so it is
                # checked against that)
                floor = 1e-2 * v["exposure"] if label.endswith("angle") else 0.0
                c.close(name, v["d_exposure"], v["fd"], rtol=RTOL[model], ref="rebuilt sections, central difference",
                        scale=max(abs(v["fd"]), floor))
    for model in ("thin", "solid"):
        row = r[model]["params"]["L3.p1.thickness"]
        top = [v["d_exposure"] for v in row.values() if place(v["position"]) == "top flange"]
        c.true(f"{model}: a thicker top-flange 0° ply lowers each critical exposure in that flange ({len(top)})",
               len(top) > 0 and all(d < 0 for d in top), ref="load path")
    return c


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse", action="store_true", help="redraw from data/results.json")
    args = parser.parse_args()
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        r = {model: model_results(model) for model in ("thin", "solid")}
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1))
    report(r)
    figure(r)
    check(r).report()


if __name__ == "__main__":
    main()
