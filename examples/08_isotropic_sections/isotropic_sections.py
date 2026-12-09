"""Isotropic sections against the closed forms: thin-wall theory and the solid section.

The starting point of the suite. Before laminates and couplings, both section engines
are checked where the answer is known exactly.

1. Thin-wall theory (``ThinWalledSection``) on five aluminium sections with textbook
   solutions: a closed circular tube (Bredt-Batho), the same tube slit along its length
   (open section: torsion only from the wall twisting, shear centre 2R from the centre,
   Vlasov warping constant), a doubly symmetric I-beam, a channel (shear centre off the
   web) and an unsymmetric two-cell box (Bredt-Batho for several cells).
2. The tube's polygon converging to the circle, at second order in the wall size.
3. The solid section (``SolidSectionAnalysis``) on rectangles from square to 10 : 1, against
   Saint-Venant's series for the torsion constant and the 5/6 shear factor, and its
   convergence with mesh size for Q4, Q8 and T6 elements.
4. Where thin-wall theory stops: a tube of growing wall thickness, thin-wall and solid
   against the exact thick-tube stiffness.
5. Warping from the solid section: the I-beam and the channel meshed through their wall
   thickness, with the solid engine's warping constant ``E Gamma`` and shear centre against
   the closed forms, and the shear-rigid 4 x 4 ``classical_stiffness`` of the tube and the
   thick annulus against ``diag(EA, EI, EI, GJ)``.
6. Restrained warping from the solid section: a thin closed box meshed wall by wall
   (``SectionMesh.from_thin_walled``), its Benscoter shear stiffness ``S`` and decay length
   ``sqrt(E Gamma / S)`` against the thin-walled engine (Benscoter's closed form), and the
   same mesh with no walls, where ``S`` also carries the secondary warping's through-thickness
   shear (GB-003).

Figures: the five sections with their warping and shear centres; the convergence of the
polygon and of the solid mesh; the thick tube; the solid I-beam and channel's warping.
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

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import DIVERGING, REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model import ThinWalledSection  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.structured import arc_patch, rectangle_patch, structured_mesh  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall,  # noqa: E402
                                                   ThinWalledSectionAnalysis, WallLaminate)
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

T = 2.0e-3            # wall thickness of the thin-walled sections [m]
R = 0.1               # tube mid-line radius
B, H = 0.1, 0.2       # I-beam and channel: flange width and mid-line height
CELL_A, CELL_B, CELL_H = 0.3, 0.15, 0.12   # two-cell box: cell widths and height
WEB_T = 1.0e-3        # two-cell box: middle web thickness
SLIT = 1.0e-4         # slit tube: the gap angle [rad]
BOX_B, BOX_H = 0.3, 0.15                   # restrained-warping box: mid-line width and height
BOX_T = (1.0e-3, 2.0e-3, 4.0e-3)           # its wall thicknesses


# ----------------------------------------------------------------------------- sections
def segments(a, b, n, lam, name=""):
    a, b = np.asarray(a, float), np.asarray(b, float)
    p = [a + (b - a) * k / n for k in range(n + 1)]
    return [(p[k], p[k + 1], lam, name) for k in range(n)]


def arc(n, lam, theta0=0.0, theta1=2 * np.pi, radius=R):
    th = np.linspace(theta0, theta1, n + 1)
    p = np.c_[radius * np.cos(th), radius * np.sin(th)]
    return [(p[k], p[k + 1], lam) for k in range(n)]


def thin_sections(lam, web):
    return {
        "tube": ThinWalledSection.from_segments(arc(256, lam)),
        "slit tube": ThinWalledSection.from_segments(arc(256, lam, SLIT / 2, 2 * np.pi - SLIT / 2)),
        "I-beam": ThinWalledSection.from_segments(
            segments((-B / 2, H / 2), (0, H / 2), 8, lam) + segments((0, H / 2), (B / 2, H / 2), 8, lam)
            + segments((-B / 2, -H / 2), (0, -H / 2), 8, lam) + segments((0, -H / 2), (B / 2, -H / 2), 8, lam)
            + segments((0, -H / 2), (0, H / 2), 16, lam)),
        "channel": ThinWalledSection.from_segments(
            segments((B, H / 2), (0, H / 2), 10, lam) + segments((0, H / 2), (0, -H / 2), 20, lam)
            + segments((0, -H / 2), (B, -H / 2), 10, lam)),
        "two-cell box": ThinWalledSection.from_segments(_two_cell(lam, web)),
    }


def _two_cell(lam, web):
    a, b, h = CELL_A, CELL_B, CELL_H
    xs = [-a, 0.0, b]
    out = []
    for x0, x1 in zip(xs[:-1], xs[1:]):
        out += segments((x0, -h / 2), (x1, -h / 2), 6, lam) + segments((x1, h / 2), (x0, h / 2), 6, lam)
    out += segments((-a, h / 2), (-a, -h / 2), 4, lam) + segments((b, -h / 2), (b, h / 2), 4, lam)
    out += segments((0.0, -h / 2), (0.0, h / 2), 4, web)
    return out


# ----------------------------------------------------------------------------- closed forms
def closed_forms(E, G):
    t = T
    wall_twist = lambda length, tt=t: G * length * tt**3 / 3.0  # noqa: E731 Saint-Venant of a thin strip
    out = {}
    out["tube"] = {"EA": E * 2 * np.pi * R * t, "EI": E * np.pi * R**3 * t,
                   "GJ": G * 2 * np.pi * R**3 * t + wall_twist(2 * np.pi * R),
                   "kappa": 0.5, "x_sc": 0.0, "EGamma": 0.0}
    out["slit tube"] = {"EA": E * 2 * np.pi * R * t, "EI": E * np.pi * R**3 * t, "GJ": wall_twist(2 * np.pi * R),
                        "x_sc": -2.0 * R, "EGamma": E * 2 * np.pi * R**5 * t * (np.pi**2 / 3 - 2)}
    out["I-beam"] = {"EA": E * (2 * B + H) * t, "EI": E * (t * H**3 / 12 + 2 * B * t * (H / 2) ** 2),
                     "GJ": wall_twist(2 * B + H), "x_sc": 0.0, "EGamma": E * t * B**3 * H**2 / 24}
    out["channel"] = {"EA": E * (2 * B + H) * t, "EI": E * (t * H**3 / 12 + 2 * B * t * (H / 2) ** 2),
                      "GJ": wall_twist(2 * B + H), "x_sc": -3 * B**2 / (H + 6 * B),
                      "EGamma": E * t * B**3 * H**2 / 12 * (3 * B + 2 * H) / (6 * B + H)}
    # two cells: Bredt-Batho, q_i * delta_i - q_j * delta_ij = 2 A_i G theta (per unit twist rate)
    a, b, h = CELL_A, CELL_B, CELL_H
    A = np.array([a * h, b * h])
    d_web = h / WEB_T
    d = np.array([(2 * a + h) / t + d_web, (2 * b + h) / t + d_web])
    M = np.array([[d[0], -d_web], [-d_web, d[1]]])
    q = np.linalg.solve(M, 2 * A * G)
    walls = wall_twist(2 * (a + b) + 2 * h) + wall_twist(h, WEB_T)
    out["two-cell box"] = {"GJ": 2 * float(q @ A) + walls, "q_ratio": float(q[1] / q[0])}
    return out


def thin_results(lib):
    al = lib.get("Al-6061-T6")
    E, G = al.elastic.E1, al.elastic.G12
    lam = Laminate.from_angles(al, [0], T)
    web = Laminate.from_angles(al, [0], WEB_T)
    secs = thin_sections(lam, web)
    out = {"E": E, "G": G, "exact": closed_forms(E, G), "computed": {}, "drawing": {}}
    for name, s in secs.items():
        K = s.timoshenko_stiffness(s.shear_centre)
        out["computed"][name] = {"EA": s.EA, "EI": s.EI_XX, "GJ": s.GJ, "EGamma": s.EGamma,
                                 "x_sc": s.shear_centre[0], "y_sc": s.shear_centre[1],
                                 "x_c": s.centroid[0], "kappa": K[1, 1] / (G * s.EA / E)}
        out["drawing"][name] = {"points": s.points.tolist(), "start": s.start.tolist(), "end": s.end.tolist(),
                                "omega": np.asarray(s.omega).tolist()}
    # two-cell: the shear flows of the two cells per unit twist, from the walls' flows
    s = secs["two-cell box"]
    mid = 0.5 * (s.points[s.start] + s.points[s.end])
    top = np.isclose(mid[:, 1], CELL_H / 2)
    q = np.asarray(s.shear_flow)
    q_a = np.mean(np.abs(q[top & (mid[:, 0] < 0)]))
    q_b = np.mean(np.abs(q[top & (mid[:, 0] > 0)]))
    out["computed"]["two-cell box"]["q_ratio"] = float(q_b / q_a)

    # the tube as a polygon of n walls: second-order convergence to the circle
    conv = {"n": [], "EA": [], "EI": [], "GJ": []}
    ex = out["exact"]["tube"]
    for n in (8, 16, 32, 64, 128, 256):
        t_ = ThinWalledSection.from_segments(arc(n, lam))
        conv["n"].append(n)
        for k, v in (("EA", t_.EA), ("EI", t_.EI_XX), ("GJ", t_.GJ)):
            conv[k].append(abs(v / ex[k] - 1))
    out["polygon"] = conv
    return out


# ----------------------------------------------------------------------------- solid
def rectangle_torsion(a, b, terms=400):
    """Saint-Venant torsion constant of an a x b rectangle, a >= b (Timoshenko & Goodier)."""
    s = sum(math.tanh(n * math.pi * a / (2 * b)) / n**5 for n in range(1, 2 * terms, 2))
    return a * b**3 / 3 * (1 - 192 * b / (math.pi**5 * a) * s)


def solid_results():
    # nu = 0: the elasticity solution of a shear-loaded rectangle is the parabola, so kappa = 5/6 exactly
    E, nu = 1.0, 0.0
    G = E / (2 * (1 + nu))
    mat = {1: SolidMaterial.isotropic(E, nu)}
    iso = lambda u, v: (1, 0.0)  # noqa: E731
    b = 0.1
    out = {"aspect": {}, "convergence": {}}
    for ar in (1, 2, 5, 10):
        a = ar * b
        mesh = structured_mesh([rectangle_patch(-a / 2, -b / 2, a, b, 8 * ar, 8, iso)], mat, "Q8")
        K = SolidSectionAnalysis(mesh).stiffness
        out["aspect"][str(ar)] = {"J": K[5, 5] / G, "J_exact": rectangle_torsion(a, b),
                                  "kappa_y": K[3, 3] / (G * a * b), "kappa_z": K[4, 4] / (G * a * b),
                                  "EA": K[0, 0] / (E * a * b), "EI": K[2, 2] / (E * b * a**3 / 12)}
    # mesh convergence of the square's torsion constant
    J0 = rectangle_torsion(b, b)
    for kind in ("Q4", "Q8", "T6"):
        rows = []
        for n in (2, 4, 8, 16, 32 if kind == "Q4" else 24):
            mesh = structured_mesh([rectangle_patch(-b / 2, -b / 2, b, b, n, n, iso)], mat, kind)
            K = SolidSectionAnalysis(mesh).stiffness
            rows.append((1.0 / n, abs(K[5, 5] / G / J0 - 1)))
        out["convergence"][kind] = rows

    # thick tube: thin-wall and solid against the exact stiffness, t / R from 1 % to 100 %
    al = create_default_library().get("Al-6061-T6")
    E_al, G_al = al.elastic.E1, al.elastic.G12
    mat_al = {1: SolidMaterial.isotropic(E_al, al.elastic.v12)}
    thick = {"t_over_R": [], "thin_GJ": [], "thin_EI": [], "solid_GJ": [], "solid_EI": []}
    for ratio in (0.01, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0):
        t = ratio * R
        ro, ri = R + t / 2, R - t / 2
        EI_x, GJ_x = np.pi / 4 * (ro**4 - ri**4), np.pi / 2 * (ro**4 - ri**4)
        mesh = structured_mesh([arc_patch((0.0, 0.0), ri, ro, 0.0, 2 * np.pi, 96, 4, iso)], mat_al, "Q8")
        K = SolidSectionAnalysis(mesh).stiffness
        lam = Laminate.from_angles(al, [0], t)
        s = ThinWalledSection.from_segments(arc(256, lam))
        thick["t_over_R"].append(ratio)
        thick["solid_GJ"].append(K[5, 5] / (G_al * GJ_x))
        thick["solid_EI"].append(K[2, 2] / (E_al * EI_x))
        thick["thin_GJ"].append(s.GJ / (G_al * GJ_x))
        thick["thin_EI"].append(s.EI_XX / (E_al * EI_x))
    out["thick_tube"] = thick
    return out


# ----------------------------------------------------------------------------- solid warping
def solid_open_section(name, refine=1):
    """The I-beam or channel of part 1 as a Q8 mesh through the wall thickness, in the mesh's
    (x, y) = (Y, X): flanges along x at y = +-H/2, the web along y at x = 0."""
    iso = lambda u, v: (1, 0.0)  # noqa: E731
    t, n = T, refine
    patches = []
    for yc in (-H / 2, H / 2):
        if name == "I-beam":
            patches += [rectangle_patch(-B / 2, yc - t / 2, (B - t) / 2, t, 12 * n, 2 * n, iso),
                        rectangle_patch(-t / 2, yc - t / 2, t, t, 2 * n, 2 * n, iso),
                        rectangle_patch(t / 2, yc - t / 2, (B - t) / 2, t, 12 * n, 2 * n, iso)]
        else:
            patches += [rectangle_patch(-t / 2, yc - t / 2, t, t, 2 * n, 2 * n, iso),
                        rectangle_patch(t / 2, yc - t / 2, B - t / 2, t, 20 * n, 2 * n, iso)]
    patches.append(rectangle_patch(-t / 2, -H / 2 + t / 2, t, H - t, 2 * n, 40 * n, iso))
    return patches


def solid_warping_results(lib):
    al = lib.get("Al-6061-T6")
    E, G = al.elastic.E1, al.elastic.G12
    mat = {1: SolidMaterial.from_material_card(al)}
    ex = closed_forms(E, G)
    out = {"sections": {}, "classical": {}}
    for name in ("I-beam", "channel"):
        rows = []
        for n in (1, 2):
            mesh = structured_mesh(solid_open_section(name, n), mat, "Q8")
            a = SolidSectionAnalysis(mesh)
            # the mesh's (x, y) is (Y, X): the shear centre's X is the mesh's y and its Y the mesh's x
            rows.append({"elements through t": 2 * n, "EGamma": a.warping_constant,
                         "X_sc": float(a.shear_centre[1]), "Y_sc": float(a.shear_centre[0])})
            if n == 1:
                out.setdefault("drawing", {})[name] = {
                    "nodes": mesh.nodes.tolist(), "omega": np.asarray(a.warping_function()).tolist(),
                    "elements": [list(map(int, e[:4])) for e in mesh.elements]}
        # in part 1 the channel's web is at x = 0 with its flanges along +x: here they run along
        # the mesh's +x, which is +Y, so its closed-form shear centre is at Y = -3 B^2 / (H + 6 B)
        out["sections"][name] = {"solid": rows, "EGamma": ex[name]["EGamma"],
                                 "Y_sc": ex[name]["x_sc"], "thin": None}
    # shear-rigid 4 x 4 [eps, kappa_X, kappa_Y, kappa_Z]: the thin tube and the solid annulus t = R
    lam = Laminate.from_angles(al, [0], T)
    tube = SectionAnalysis.from_thin_walled(ThinWalledSection.from_segments(arc(256, lam)).analysis)
    t = R
    ro, ri = R + t / 2, R - t / 2
    mesh = structured_mesh([arc_patch((0.0, 0.0), ri, ro, 0.0, 2 * np.pi, 96, 4, lambda u, v: (1, 0.0))],
                           {1: SolidMaterial.isotropic(E, al.elastic.v12)}, "Q8")
    annulus = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))
    I_ann = np.pi / 4 * (ro**4 - ri**4)
    out["classical"] = {
        "tube": {"computed": tube.classical_stiffness.tolist(),
                 "exact": [ex["tube"]["EA"], ex["tube"]["EI"], ex["tube"]["EI"], ex["tube"]["GJ"]]},
        "annulus t = R": {"computed": annulus.classical_stiffness.tolist(),
                          "exact": [E * np.pi * (ro**2 - ri**2), E * I_ann, E * I_ann, G * 2 * I_ann]}}
    return out


def box_benscoter_results(lib):
    """Benscoter's S and E Gamma of a thin closed box: thin-walled, solid meshed wall by wall,
    and the same solid mesh with no walls (its secondary warping strained by ``d``)."""
    al = lib.get("Al-6061-T6")
    G = al.elastic.G12
    pts = {1: (-BOX_B / 2, -BOX_H / 2), 2: (BOX_B / 2, -BOX_H / 2), 3: (BOX_B / 2, BOX_H / 2), 4: (-BOX_B / 2, BOX_H / 2)}
    geom = MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    rows = []
    for t in BOX_T:
        lams = {1: WallLaminate.from_laminate(Laminate.from_angles(al, [0], t))}
        thin = ThinWalledSectionAnalysis(geom, lams).benscoter_stiffness
        mesh = SectionMesh.from_thin_walled(geom, lams, elements_along=32, rows_per_ply=2)
        solid = SolidSectionAnalysis(mesh).benscoter_stiffness
        bare = SectionMesh(mesh.nodes, mesh.elements, mesh.kinds, mesh.material_ids, mesh.theta, mesh.alpha,
                           mesh.materials, ties=mesh.ties)
        no_walls = SolidSectionAnalysis(bare).benscoter_stiffness
        rows.append({"t": t, "S thin": float(thin[6, 6]), "EGamma thin": float(thin[7, 7]),
                     "S solid": float(solid[6, 6]), "EGamma solid": float(solid[7, 7]),
                     "S no walls": float(no_walls[6, 6]),
                     # the through-thickness shear of the secondary warping, G t int r_t^2 ds
                     "G t int r_t^2": float(G * t * 2 * (BOX_B**3 + BOX_H**3) / 12)})
    return rows


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("08 isotropic sections")
    t, ex = r["thin"]["computed"], r["thin"]["exact"]
    scale = {"x_sc": R}
    for name, terms in ex.items():
        for k, ref in terms.items():
            if k not in t[name]:
                continue
            tol = {"tube": 3e-4, "slit tube": 3e-3}.get(name, 1e-3)
            if k == "EGamma" and ref == 0.0:
                c.close(f"{name} EGamma (zero for a closed tube)", t[name][k], 0.0, 1e-6, "closed tube: no warping",
                        scale=ex[name]["EI"] * R**2)
                continue
            src = {"tube": "Bredt-Batho, thin ring", "slit tube": "open thin ring", "I-beam": "Vlasov, thin I",
                   "channel": "thin channel", "two-cell box": "Bredt-Batho, two cells"}[name]
            c.close(f"{name} {k}", t[name][k], ref, tol, src, scale=scale.get(k) if ref == 0.0 or k == "x_sc" else None)
    s = r["solid"]
    for ar, v in s["aspect"].items():
        c.close(f"solid rectangle {ar}:1 J", v["J"], v["J_exact"], 1e-4, "Saint-Venant series")
        c.close(f"solid rectangle {ar}:1 kappa (nu = 0)", v["kappa_z"], 5 / 6, 1e-4, "parabolic shear")
        c.close(f"solid rectangle {ar}:1 EI", v["EI"], 1.0, 1e-9, "b h^3 / 12")
    q8 = s["convergence"]["Q8"]
    rate = math.log(q8[-2][1] / q8[-1][1]) / math.log(q8[-2][0] / q8[-1][0])
    c.true(f"Q8 torsion error converges at order >= 3.5 (got {rate:.2f})", rate >= 3.5, "h^4 expected", rate)
    th = r["solid"]["thick_tube"]
    for k in ("solid_GJ", "solid_EI"):
        c.close(f"thick tube t = R, {k.replace('_', ' ')}", th[k][-1], 1.0, 1e-4, "exact annulus")
    c.close("thin-wall tube t = 0.01 R, GJ", th["thin_GJ"][0], 1.0, 1e-3, "exact annulus")
    w = r.get("solid_warping")
    if w:
        for name, v in w["sections"].items():
            src = "Vlasov, thin I" if name == "I-beam" else "thin channel"
            for row in v["solid"]:
                k = row["elements through t"]
                c.close(f"solid {name}, {k} elements through t: EGamma", row["EGamma"], v["EGamma"], 1e-3, src)
                c.close(f"solid {name}, {k} elements through t: shear centre Y", row["Y_sc"], v["Y_sc"], 1e-3, src,
                        scale=B)
                c.close(f"solid {name}, {k} elements through t: shear centre X (symmetry)", row["X_sc"], 0.0, 1e-9,
                        "symmetry", scale=H)
        for name, v in w["classical"].items():
            C = np.asarray(v["computed"])
            for i, term in enumerate(("EA", "EI_XX", "EI_YY", "GJ")):
                c.close(f"{name}: classical 4 x 4 {term}", C[i, i], v["exact"][i],
                        3e-4 if name == "tube" else 1e-6, "thin ring" if name == "tube" else "exact annulus")
            off = C - np.diag(np.diag(C))
            c.close(f"{name}: classical 4 x 4 uncoupled", float(np.max(np.abs(off))), 0.0, 1e-9, "isotropic, symmetric",
                    scale=float(np.max(np.diag(C))))
    for row in r.get("box_benscoter", []):
        tag = f"solid box t = {row['t'] * 1e3:g} mm"
        c.close(f"{tag}: Benscoter S", row["S solid"], row["S thin"], 8e-2, "Benscoter, thin-walled engine")
        c.close(f"{tag}: decay length sqrt(E Gamma / S)", math.sqrt(row["EGamma solid"] / row["S solid"]),
                math.sqrt(row["EGamma thin"] / row["S thin"]), 1e-2, "Benscoter, thin-walled engine")
        c.close(f"{tag}, no walls: S = S thin + G t int r_t^2 ds (GB-003)", row["S no walls"],
                row["S thin"] + row["G t int r_t^2"], 3e-2, "secondary warping strained by d")
    return c


# ----------------------------------------------------------------------------- figures
def figure_sections(r):
    names = list(r["thin"]["drawing"])
    fig, axes = plt.subplots(1, len(names), figsize=(15, 3.6), gridspec_kw={"width_ratios": [1, 1.5, 0.55, 0.75, 2.2]})
    for ax, name in zip(axes, names):
        d = r["thin"]["drawing"][name]
        P, om = np.array(d["points"]), np.array(d["omega"])
        lim = max(np.max(np.abs(om)), 1e-6)  # a closed tube's omega is round-off: draw it as zero
        for i, j in zip(d["start"], d["end"]):
            ax.plot(P[[i, j], 0], P[[i, j], 1], color=DIVERGING(0.5 + 0.5 * (om[i] + om[j]) / (2 * lim)), lw=3.2,
                    solid_capstyle="round")
        cp = r["thin"]["computed"][name]
        ax.plot(cp["x_c"], 0.0, "+", color=TEXT_SECONDARY, ms=9, mew=1.5, label="centroid")
        ax.plot(cp["x_sc"], cp["y_sc"], "o", color=SERIES[1], ms=7, label="shear centre")
        ex = r["thin"]["exact"][name]
        if "x_sc" in ex:
            ax.plot(ex["x_sc"], 0.0, "x", color=REFERENCE, ms=9, mew=1.5, label="closed form")
        ax.set_aspect("equal")
        ax.set_title(name, loc="left")
        ax.tick_params(labelsize=7)
    axes[0].legend(fontsize=7, loc="lower left")
    fig.suptitle("Thin-wall shear centres sit on the closed forms; colour is the warping function ω "
                 "(zero round the closed tube)", x=0.0, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.0, -0.03, f"Aluminium 6061-T6, walls {T * 1e3:g} mm. Tube R = {R:g} m (256 walls); I-beam and channel "
             f"{B:g} x {H:g} m mid-line; two-cell box {CELL_A:g} + {CELL_B:g} x {CELL_H:g} m, middle web "
             f"{WEB_T * 1e3:g} mm.", fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "isotropic_sections.png")


def figure_convergence(r):
    fig, axes = plt.subplots(1, 3, figsize=(14, 4.0))
    ax = axes[0]
    p = r["thin"]["polygon"]
    for k, col in zip(("EA", "EI", "GJ"), SERIES):
        ax.loglog(p["n"], p[k], "o-", color=col, label=k)
    n = np.array(p["n"], float)
    ax.loglog(n, 2.0 * p["GJ"][0] * (n[0] / n) ** 2, ls="--", color=REFERENCE, lw=1, label="slope -2")
    ax.set_xlabel("walls round the tube")
    ax.set_ylabel("relative error against the circle")
    ax.set_title("Polygon tube: second order in the wall size", loc="left")
    ax.legend()
    ax = axes[1]
    for kind, col in zip(("Q4", "Q8", "T6"), SERIES):
        h, e = np.array(r["solid"]["convergence"][kind]).T
        ax.loglog(1 / h, e, "o-", color=col, label=kind)
    h = np.array(r["solid"]["convergence"]["Q8"])[:, 0]
    ax.loglog(1 / h, 0.5 * r["solid"]["convergence"]["Q8"][1][1] * (h / h[1]) ** 4, ls="--", color=REFERENCE, lw=1,
              label="slope -4")
    ax.set_xlabel("elements along each side")
    ax.set_ylabel("torsion constant error")
    ax.set_title("Solid square: Q8 and T6 converge at h^4, Q4 at h^2", loc="left")
    ax.legend()
    ax = axes[2]
    th = r["solid"]["thick_tube"]
    ax.semilogx(th["t_over_R"], th["thin_GJ"], "o-", color=SERIES[0], label="thin-wall GJ")
    ax.semilogx(th["t_over_R"], th["thin_EI"], "s-", color=SERIES[1], label="thin-wall EI")
    ax.semilogx(th["t_over_R"], th["solid_GJ"], "o--", color=SERIES[2], mfc="none", label="solid GJ")
    ax.semilogx(th["t_over_R"], th["solid_EI"], "s--", color=SERIES[3], mfc="none", label="solid EI")
    ax.axhline(1.0, color=REFERENCE, lw=1, ls=":")
    ax.set_xlabel("wall thickness / mid-line radius")
    ax.set_ylabel("stiffness / exact annulus")
    ax.set_title("Thick tube: thin-wall error grows as (t/R)^2", loc="left")
    ax.legend(fontsize=7.5)
    fig.text(0.0, -0.04, "Left: aluminium tube R = 0.1 m, t = 2 mm, as a polygon. Middle: unit square, E = 1, ν = 0, "
             "against Saint-Venant's series. Right: aluminium annulus of mid-line radius 0.1 m, solid 96 x 4 Q8.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "isotropic_convergence.png")


def figure_solid_warping(r):
    w = r.get("solid_warping")
    if not w:
        return
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.6))
    for ax, name in zip(axes, ("I-beam", "channel")):
        d = w["drawing"][name]
        P, om = np.array(d["nodes"]), np.array(d["omega"])
        lim = np.max(np.abs(om))
        for e in d["elements"]:
            q = P[e]
            col = DIVERGING(0.5 + 0.5 * om[e].mean() / lim)
            ax.fill(q[:, 0], q[:, 1], facecolor=col, edgecolor=col, lw=3)   # widened so a 2 mm wall shows
        v = w["sections"][name]
        row = v["solid"][-1]
        ax.plot(row["Y_sc"], row["X_sc"], "o", color=SERIES[1], ms=8, label="solid shear centre")
        ax.plot(v["Y_sc"], 0.0, "x", color=REFERENCE, ms=10, mew=1.5, label="closed form")
        ratio = row["EGamma"] / v["EGamma"]
        ax.set_title(f"{name}: solid EΓ / closed form = {ratio:.4f}", loc="left")
        ax.set_aspect("equal")
        ax.set_xlabel("Y [m]")
        ax.set_ylabel("X [m]")
        ax.tick_params(labelsize=7)
    axes[0].legend(fontsize=7, loc="center left")
    fig.suptitle("The solid section's warping constant and shear centre sit on the thin-wall closed forms",
                 x=0.0, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.0, -0.02, f"Aluminium 6061-T6, walls {T * 1e3:g} mm meshed with 2 and 4 Q8 elements through the "
             f"thickness; {B:g} x {H:g} m on the mid-line. Colour: the solid section's warping function ω.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "solid_warping.png")


def report(r):
    t, ex = r["thin"]["computed"], r["thin"]["exact"]
    print("Thin-wall sections against the closed forms (computed / exact):")
    for name in ex:
        parts = []
        for k, v in ex[name].items():
            if k in t[name] and v != 0.0:
                parts.append(f"{k} {t[name][k] / v:.5f}")
        print(f"  {name:<13} " + ", ".join(parts))
    print("Solid rectangles (J / series, kappa_z / (5/6)):")
    for ar, v in r["solid"]["aspect"].items():
        print(f"  {ar:>2}:1  J {v['J'] / v['J_exact']:.6f}  kappa {v['kappa_z'] / (5 / 6):.6f}")
    th = r["solid"]["thick_tube"]
    print("Thick tube GJ / exact: " + ", ".join(f"t/R {a:g}: thin {b:.3f}, solid {c:.5f}"
                                                for a, b, c in zip(th["t_over_R"], th["thin_GJ"], th["solid_GJ"])))
    for name, v in r.get("solid_warping", {}).get("sections", {}).items():
        print(f"Solid {name}: EGamma / closed form " + ", ".join(
            f"{row['EGamma'] / v['EGamma']:.5f} ({row['elements through t']} through t)" for row in v["solid"]))
    for row in r.get("box_benscoter", []):
        print(f"Box t = {row['t'] * 1e3:g} mm: S solid / thin {row['S solid'] / row['S thin']:.4f}, "
              f"no walls {row['S no walls'] / row['S thin']:.3f}; decay solid "
              f"{math.sqrt(row['EGamma solid'] / row['S solid']):.4f} m, thin "
              f"{math.sqrt(row['EGamma thin'] / row['S thin']):.4f} m")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse", action="store_true", help="redraw from data/results.json")
    args = parser.parse_args()
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        lib = create_default_library()
        r = {"thin": thin_results(lib), "solid": solid_results(), "solid_warping": solid_warping_results(lib),
             "box_benscoter": box_benscoter_results(lib)}
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1))
    report(r)
    figure_sections(r)
    figure_convergence(r)
    figure_solid_warping(r)
    check(r).report()


if __name__ == "__main__":
    main()
