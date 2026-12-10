"""Where the thin-walled engine is good enough: measured against the solid engine.

ASM has two section engines. The solid engine meshes the section in 2D and is the general
one: thick walls, sandwich cores, curved walls and the initial twist and curvature of the
beam are all in it exactly. The thin-walled engine is the fast design engine: each wall is a
Kirchhoff laminate on a straight mid-line, and the section keeps its shape in its own plane.
This example measures, case by case, how far the thin-walled engine is from the solid one,
so its range of use can be stated in numbers:

- thick monolithic walls, wall thickness to box depth from 1/80 to 1/5;
- sandwich walls with a foam or a balsa core from 5 to 40 mm;
- a wall laminate that is not symmetric about its mid-surface;
- a curved wall drawn as a polygon of 8 to 128 straight walls;
- a pretwisted or curved beam (``with_pretwist`` against ``initial_curvature``);
- sandwich walls again with Mindlin ring bending (``gbt_wall_theory="mindlin"``), on the box
  and on a sandwich ring with no corners.

Each case reports the named section terms (EA, EI, GA, GJ), the shear centre and the
lowest in-plane distortion mode of the section (its GBT ring frequency, which sets local and
distortional buckling). The thresholds are 1 % on a section term and 5 % on a distortion
frequency squared (a buckling stress).

The solid engine is the reference. It is checked against the exact stiffness of a thick
isotropic box, and by refining its mesh.

Figures: the thin-walled error against wall thickness and core thickness; against the number
of walls on a tube; against the rate parameter ``k b^2 / t``; Kirchhoff against Mindlin walls
on sandwich cores.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import scipy.linalg as sl  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.compare import named_stiffness  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.structured import arc_patch, structured_mesh  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall,  # noqa: E402
                                                   ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply  # noqa: E402

DATA = HERE / "data" / "results.json"

#: a unidirectional E-glass/epoxy ply (blade-skin glass), and an isotropic aluminium
GLASS = card_from_constants(E1=39e9, E2=8.6e9, G12=3.8e9, nu12=0.28, G13=3.8e9, G23=3.0e9, rho=1900.0)
ALU = card_from_constants(E1=70e9, E2=70e9, G12=70e9 / 2.6, nu12=0.3, G13=70e9 / 2.6, G23=70e9 / 2.6, rho=2700.0)
#: a PVC foam core (about 100 kg/m3) and an end-grain balsa core (about 150 kg/m3). Balsa's
#: grain runs through the wall (axis 3), so its 3D material is given to the solid engine.
FOAM = card_from_constants(E1=105e6, E2=105e6, G12=40e6, nu12=0.31, G13=40e6, G23=40e6, rho=100.0)
BALSA = card_from_constants(E1=110e6, E2=110e6, G12=20e6, nu12=0.3, G13=150e6, G23=150e6, rho=150.0)
BALSA_3D = SolidMaterial(110e6, 110e6, 4.0e9, 20e6, 150e6, 150e6, 0.3, 0.01, 0.01, 150.0)
CORES = {"foam": (FOAM, None), "balsa": (BALSA, {BALSA: BALSA_3D})}

#: the box on its mid-line, m: WIDTH along y (edgewise), DEPTH along z (flapwise)
WIDTH, DEPTH = 0.4, 0.2
PER_SIDE = 8                   # thin-walled walls on each side (resolves the distortion modes)
ALONG = 2                      # solid elements along each thin-walled wall
QUASI = (0.0, 45.0, -45.0, -45.0, 45.0, 0.0)   # symmetric wall layup
FACE = (0.0, 45.0, -45.0)      # sandwich face, 2 mm, mirrored on the inner side
FACE_PLY = 2.0e-3 / 3
UD_FACE = (0.0, 0.0, 0.0)      # the leading web's faces in the sandwich box
CORE_SPLIT = 4                 # the core meshed as four sub-layers
MODES = 4                      # GBT distortion modes
TERMS = ("EA", "EI_flap", "EI_edge", "GA_flap", "GA_edge", "GJ")
LABELS = {"EA": "EA", "EI_flap": "EI flap", "EI_edge": "EI edge", "GA_flap": "GA flap", "GA_edge": "GA edge",
          "GJ": "GJ"}

THICK = [2.5e-3, 5e-3, 10e-3, 20e-3, 40e-3]     # monolithic walls, t / DEPTH = 1/80 ... 1/5
CORE_T = [5e-3, 10e-3, 20e-3, 40e-3]
TUBE_R = 0.2
TUBE_N = [8, 16, 32, 64, 128]
RING_N = 32                                     # walls round the sandwich ring
RATE_WALL = 4e-3                                # the rate cases' monolithic wall
RATES = [0.003, 0.01, 0.03]                     # 1/m

TERM_TOL = 0.01                # 1 % on a section term
MODE_TOL = 0.05                # 5 % on a distortion frequency squared


# ---------------------------------------------------------------- models
def box_geometry(per_side=PER_SIDE, lids=(1, 1, 1, 2)):
    """The box mid-line, counter-clockwise from the bottom-left corner; ``lids`` gives the
    laminate of the bottom flange, trailing web, top flange and leading web."""
    w, d = WIDTH / 2, DEPTH / 2
    corners = [(-w, -d), (w, -d), (w, d), (-w, d)]
    pts, walls, k = {}, [], 1
    for side in range(4):
        a, b = np.array(corners[side]), np.array(corners[(side + 1) % 4])
        for j in range(per_side):
            pts[k] = tuple(a + (b - a) * j / per_side)
            k += 1
    n = len(pts)
    for i in range(1, n + 1):
        walls.append(MidlineWall(i, i, i % n + 1, lids[(i - 1) // per_side]))
    return MidlineGeometry(pts, walls)


def monolithic(t, material=GLASS, layup=QUASI):
    return WallLaminate([make_ply(material, t / len(layup), a) for a in layup])


def sandwich(core, tc, face_angles=FACE):
    face = [make_ply(GLASS, FACE_PLY, a) for a in face_angles]
    return WallLaminate(face + [make_ply(core, tc / CORE_SPLIT, 0.0)] * CORE_SPLIT + face[::-1])


def ring_frequencies(section):
    """Squared frequencies of the in-plane distortion modes at infinite wavelength:
    eigenvalues of the modes' transverse bending stiffness against their in-plane mass.
    They do not depend on how each engine scales its modes."""
    K, M = section.gbt_matrices(MODES)
    return np.sort(sl.eigh(K[-MODES:, -MODES:], M[-2 * MODES:-MODES, -2 * MODES:-MODES], eigvals_only=True))


def pair(geometry, laminates, materials=None, along=ALONG, rows=1, gbt=True, mindlin=False):
    """Thin-walled and solid analyses of the same walls: named terms and distortion modes
    (with ``mindlin``, also the thin-walled modes with Mindlin ring bending)."""
    thin = ThinWalledSectionAnalysis(geometry, laminates)
    mesh = SectionMesh.from_thin_walled(geometry, laminates, elements_along=along, rows_per_ply=rows,
                                        materials=materials)
    solid = SolidSectionAnalysis(mesh)
    out = {"thin": named_stiffness(thin), "solid": named_stiffness(solid), "elements": len(mesh.elements)}
    if gbt:
        out["thin_modes"] = ring_frequencies(SectionAnalysis.from_thin_walled(thin, gbt_modes=MODES)).tolist()
        out["solid_modes"] = ring_frequencies(SectionAnalysis.from_solid(solid, gbt_modes=MODES)).tolist()
    if gbt and mindlin:
        out["mindlin_modes"] = ring_frequencies(SectionAnalysis.from_thin_walled(
            thin, gbt_modes=MODES, gbt_wall_theory="mindlin")).tolist()
    return out


def errors(row):
    """Thin-walled relative to solid, per term; the shear-centre shift over the width; the
    lowest distortion frequency squared."""
    e = {k: row["thin"][k] / row["solid"][k] - 1.0 for k in TERMS}
    e["shear_centre"] = (row["thin"]["shear_centre_y"] - row["solid"]["shear_centre_y"]) / WIDTH
    if "thin_modes" in row:
        e["mode_1"] = row["thin_modes"][0] / row["solid_modes"][0] - 1.0
    if "mindlin_modes" in row:
        e["mindlin_1"] = row["mindlin_modes"][0] / row["solid_modes"][0] - 1.0
        e["mindlin_worst"] = max(abs(a / b - 1.0) for a, b in zip(row["mindlin_modes"], row["solid_modes"]))
    return e


# ---------------------------------------------------------------- cases
def thick_walls():
    rows = []
    for t in THICK:
        lams = {1: monolithic(t), 2: monolithic(t)}
        rows.append({"t": t, **pair(box_geometry(), lams, along=3)})
    return rows


def thick_exact():
    """A thick isotropic box against its exact stiffness (rectangle minus rectangle)."""
    t = 20e-3
    lams = {1: monolithic(t, ALU, (0.0,)), 2: monolithic(t, ALU, (0.0,))}
    mesh = SectionMesh.from_thin_walled(box_geometry(), lams, elements_along=ALONG, rows_per_ply=4)
    named = named_stiffness(SolidSectionAnalysis(mesh))
    bo, ho, bi, hi = WIDTH + t, DEPTH + t, WIDTH - t, DEPTH - t
    E = ALU.elastic.E1
    exact = {"EA": E * (bo * ho - bi * hi), "EI_flap": E * (bo * ho ** 3 - bi * hi ** 3) / 12,
             "EI_edge": E * (ho * bo ** 3 - hi * bi ** 3) / 12}
    return {"solid": {k: named[k] for k in exact}, "exact": exact}


def sandwich_walls():
    """Every wall a sandwich; the leading web's faces unidirectional, so the shear centre moves.
    Every wall has the same ply thicknesses, so ``SectionMesh.from_thin_walled`` mitres every
    corner and each face runs on round the corner into the next wall's face."""
    out = {}
    for name, (core, materials) in CORES.items():
        rows = []
        for tc in CORE_T:
            lams = {1: sandwich(core, tc), 2: sandwich(core, tc, UD_FACE)}
            rows.append({"tc": tc, **pair(box_geometry(), lams, materials, mindlin=True)})
        out[name] = rows
    return out


def ring_geometry(n=RING_N, radius=TUBE_R):
    pts = {i + 1: (radius * np.cos(2 * np.pi * i / n), radius * np.sin(2 * np.pi * i / n)) for i in range(n)}
    return MidlineGeometry(pts, [MidlineWall(i, i, i % n + 1, 1) for i in range(1, n + 1)])


def sandwich_ring():
    """The sandwich walls on a ring of ``RING_N`` walls: no corners, so the walls' own ring
    bending and core shear are all that differ from the solid."""
    out = {}
    for name, (core, materials) in CORES.items():
        out[name] = [{"tc": tc, **pair(ring_geometry(), {1: sandwich(core, tc)}, materials, mindlin=True)}
                     for tc in CORE_T]
    return out


def solid_convergence():
    """The thinnest glass and the thickest foam case again on a mesh twice as fine each way."""
    out = {}
    for name, lams, along in (("glass", {1: monolithic(THICK[0]), 2: monolithic(THICK[0])}, 3),
                              ("foam", {1: sandwich(FOAM, CORE_T[-1]), 2: sandwich(FOAM, CORE_T[-1], UD_FACE)}, ALONG)):
        coarse, fine = (named_stiffness(SolidSectionAnalysis(SectionMesh.from_thin_walled(
            box_geometry(), lams, elements_along=a, rows_per_ply=rp))) for a, rp in ((along, 1), (2 * along, 2)))
        out[name] = {"coarse": {k: coarse[k] for k in TERMS}, "fine": {k: fine[k] for k in TERMS}}
    return out


def unsymmetric_walls():
    """The same 4 mm of glass, symmetric [0/45/-45]s and unsymmetric [0/45/-45/0]x1.5."""
    out = {}
    for name, layup in (("symmetric", QUASI), ("unsymmetric", (0.0, 45.0, -45.0, 0.0))):
        lams = {1: monolithic(4e-3, layup=layup), 2: monolithic(4e-3, layup=layup)}
        out[name] = pair(box_geometry(), lams, along=4, rows=2, gbt=False)
    return out


def tube():
    """A glass tube, R = 0.2 m, 6 mm [0/45/-45]s: thin-walled polygons against the true arc."""
    lam = monolithic(6e-3)
    t = lam.thickness
    p = len(QUASI)

    def data(u, v):
        return 1, QUASI[min(int(v * p), p - 1)]

    mesh = structured_mesh([arc_patch((0.0, 0.0), TUBE_R - t / 2, TUBE_R + t / 2, 0.0, 2 * np.pi, 128, 2 * p,
                                      data)], {1: SolidMaterial.from_ply(GLASS)})
    solid = SolidSectionAnalysis(mesh)
    out = {"solid": named_stiffness(solid), "thin": {},
           "solid_modes": ring_frequencies(SectionAnalysis.from_solid(solid, gbt_modes=MODES)).tolist(),
           "thin_modes": {}}
    for n in TUBE_N:
        pts = {i + 1: (TUBE_R * np.cos(2 * np.pi * i / n), TUBE_R * np.sin(2 * np.pi * i / n)) for i in range(n)}
        geo = MidlineGeometry(pts, [MidlineWall(i, i, i % n + 1, 1) for i in range(1, n + 1)])
        thin = ThinWalledSectionAnalysis(geo, {1: lam})
        out["thin"][str(n)] = named_stiffness(thin)
        out["thin_modes"][str(n)] = ring_frequencies(SectionAnalysis.from_thin_walled(thin, gbt_modes=MODES)).tolist()
    return out


def rates():
    """Pretwist and curvature: ``with_pretwist`` on the thin-walled section, and the solid section
    solved with the same rates, on a 4 mm glass box and on a box of 20 mm foam sandwich."""
    out = {}
    for name, lams, materials in (("glass 4 mm", {1: monolithic(RATE_WALL), 2: monolithic(RATE_WALL)}, None),
                                  ("foam 20 mm", {1: sandwich(FOAM, 20e-3), 2: sandwich(FOAM, 20e-3)}, None)):
        geo = box_geometry(per_side=4)
        thin = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(geo, lams))
        mesh = SectionMesh.from_thin_walled(geo, lams, elements_along=ALONG, materials=materials)
        straight = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh))
        K0 = np.asarray(straight.stiffness)
        scale = np.sqrt(np.outer(np.diag(K0), np.diag(K0)))
        Kt0 = np.asarray(thin.stiffness)
        rows = {"twist": [], "flap_curvature": [], "edge_curvature": []}
        for k in RATES:
            for key, r in (("twist", (0.0, 0.0, k)), ("flap_curvature", (k, 0.0, 0.0)),
                           ("edge_curvature", (0.0, k, 0.0))):
                Ks = np.asarray(SectionAnalysis.from_solid(SolidSectionAnalysis(mesh, initial_curvature=r)).stiffness)
                dKs = (Ks - K0) / scale
                if key == "twist":
                    dKt = (np.asarray(thin.with_pretwist(k).stiffness) - Kt0) / scale
                else:
                    dKt = np.zeros_like(dKs)        # the thin-walled engine has no curvature modifier
                i, j = np.unravel_index(np.abs(dKs - dKt).argmax(), dKs.shape)
                rows[key].append({"k": k, "solid": float(dKs[i, j]), "thin": float(dKt[i, j]),
                                  "gap": float(abs(dKs[i, j] - dKt[i, j])), "term": [int(i), int(j)]})
        out[name] = {"wall": float(lams[1].thickness), "rows": rows}
    return out


def solve():
    return {"thick": thick_walls(), "thick_exact": thick_exact(), "sandwich": sandwich_walls(),
            "convergence": solid_convergence(), "unsymmetric": unsymmetric_walls(), "tube": tube(),
            "rates": rates(), "sandwich_ring": sandwich_ring()}


# ---------------------------------------------------------------- report
def first_above(xs, ys, tol):
    for x, y in zip(xs, ys):
        if abs(y) > tol:
            return x
    return None


def report(r):
    print("\nThick monolithic glass walls, thin-walled against solid (%):")
    print(f"  {'t/D':>6} " + " ".join(f"{LABELS[k]:>8}" for k in TERMS) + f" {'SC/W':>7} {'mode 1':>7}")
    for row in r["thick"]:
        e = errors(row)
        print(f"  1/{DEPTH / row['t']:<4.0f} " + " ".join(f"{100 * e[k]:8.2f}" for k in TERMS)
              + f" {100 * e['shear_centre']:7.2f} {100 * e['mode_1']:7.1f}")
    for name, rows in r["sandwich"].items():
        print(f"\nSandwich walls, {name} core, 2 mm glass faces (%):")
        print(f"  {'core':>6} " + " ".join(f"{LABELS[k]:>8}" for k in TERMS) + f" {'SC/W':>7} {'mode 1':>7}")
        for row in rows:
            e = errors(row)
            print(f"  {1e3 * row['tc']:4.0f}mm " + " ".join(f"{100 * e[k]:8.2f}" for k in TERMS)
                  + f" {100 * e['shear_centre']:7.2f} {100 * e['mode_1']:7.1f}")
    for where in ("sandwich", "sandwich_ring"):
        for name, rows in r[where].items():
            print(f"\nDistortion mode 1, {where.replace('_', ' ')}, {name} core: Kirchhoff / Mindlin walls (%):")
            for row in rows:
                e = errors(row)
                print(f"  {1e3 * row['tc']:4.0f}mm {100 * e['mode_1']:7.1f} {100 * e['mindlin_1']:7.1f}"
                      f"   (Mindlin, worst of {MODES} modes {100 * e['mindlin_worst']:5.1f})")
    print("\nWall laminate symmetry, 4 mm glass box (%):")
    for name, row in r["unsymmetric"].items():
        e = errors(row)
        print(f"  {name:<12} " + " ".join(f"{LABELS[k]}={100 * e[k]:6.2f}" for k in TERMS))
    print("\nTube drawn as a polygon (%):")
    for n in TUBE_N:
        th = r["tube"]["thin"][str(n)]
        mode = r["tube"]["thin_modes"][str(n)][0] / r["tube"]["solid_modes"][0] - 1
        print(f"  {n:4d} walls " + " ".join(f"{LABELS[k]}={100 * (th[k] / r['tube']['solid'][k] - 1):7.3f}"
                                            for k in TERMS) + f" mode 1={100 * mode:6.1f}")
    print("\nRates: largest change of a normalised 6 x 6 term, solid against thin-walled:")
    for name, case in r["rates"].items():
        for key, rows in case["rows"].items():
            print(f"  {name}, {key}: " + ", ".join(f"k={row['k']:g}: {row['solid']:+.4f} vs {row['thin']:+.4f}"
                                                   for row in rows))


# ---------------------------------------------------------------- figures
def figure_walls(r):
    fig, axes = plt.subplots(1, 3, figsize=(13, 3.8), sharey=True)
    x = [row["t"] / DEPTH for row in r["thick"]]
    for k, term in enumerate(TERMS):
        axes[0].plot(x, [100 * abs(errors(row)[term]) for row in r["thick"]], "o-", color=SERIES[k],
                     label=LABELS[term])
    axes[0].plot(x, [100 * abs(errors(row)["mode_1"]) for row in r["thick"]], "s--", color=REFERENCE,
                 label="mode 1")
    axes[0].set_xscale("log")
    axes[0].set_xticks(x, [f"1/{1 / v:.0f}" for v in x])
    axes[0].minorticks_off()
    axes[0].set_xlabel("wall thickness / box depth")
    axes[0].set_title("Monolithic glass walls")
    for ax, (name, rows) in zip(axes[1:], r["sandwich"].items()):
        tc = [1e3 * row["tc"] for row in rows]
        for k, term in enumerate(TERMS):
            ax.plot(tc, [100 * abs(errors(row)[term]) for row in rows], "o-", color=SERIES[k])
        ax.plot(tc, [100 * abs(errors(row)["mode_1"]) for row in rows], "s--", color=REFERENCE)
        ax.set_xlabel("core thickness (mm)")
        ax.set_title(f"Sandwich, {name} core")
    for ax in axes:
        ax.set_yscale("log")
        ax.axhline(100 * TERM_TOL, color=TEXT_SECONDARY, lw=1, ls=":")
        ax.axhline(100 * MODE_TOL, color=TEXT_SECONDARY, lw=1, ls="-.")
    axes[0].set_ylabel("|thin-walled / solid - 1| (%)")
    axes[0].legend(ncol=2, fontsize=7.5)
    save(fig, __file__, "walls.png")


def figure_tube(r):
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    for k, term in enumerate(TERMS):
        ax.loglog(TUBE_N, [100 * abs(r["tube"]["thin"][str(n)][term] / r["tube"]["solid"][term] - 1)
                           for n in TUBE_N], "o-", color=SERIES[k], label=LABELS[term])
    ax.loglog(TUBE_N, [100 * abs(r["tube"]["thin_modes"][str(n)][0] / r["tube"]["solid_modes"][0] - 1)
                       for n in TUBE_N], "s--", color=REFERENCE, label="mode 1")
    ax.axhline(100 * TERM_TOL, color=TEXT_SECONDARY, lw=1, ls=":")
    ax.set_xlabel("walls round the tube")
    ax.set_ylabel("|thin-walled / solid - 1| (%)")
    ax.set_title("Curved wall drawn as a polygon")
    ax.legend(ncol=2, fontsize=7.5)
    save(fig, __file__, "tube.png")


def figure_rates(r):
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    styles = {"twist": "o-", "flap_curvature": "s-", "edge_curvature": "^-"}
    for c, (name, case) in enumerate(r["rates"].items()):
        for key, rows in case["rows"].items():
            ax.loglog([row["k"] for row in rows], [max(row["gap"], 1e-6) for row in rows], styles[key],
                      color=SERIES[c], label=f"{name}, {key.replace('_', ' ')}")
    ax.axhline(TERM_TOL, color=TEXT_SECONDARY, lw=1, ls=":")
    ax.set_xlabel("rate k (1/m)")
    ax.set_ylabel("largest gap in a normalised 6 × 6 term")
    ax.set_title("Pretwist and curvature")
    ax.legend(fontsize=7)
    save(fig, __file__, "rates.png")


def figure_mindlin(r):
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.8), sharey=True)
    for ax, where, title in zip(axes, ("sandwich_ring", "sandwich"), (f"Sandwich ring, {RING_N} walls",
                                                                      "Sandwich box (corners)")):
        for c, (name, rows) in enumerate(r[where].items()):
            tc = [1e3 * row["tc"] for row in rows]
            ax.plot(tc, [100 * abs(errors(row)["mode_1"]) for row in rows], "o--", color=SERIES[c],
                    label=f"{name}, Kirchhoff")
            ax.plot(tc, [100 * abs(errors(row)["mindlin_1"]) for row in rows], "s-", color=SERIES[c],
                    label=f"{name}, Mindlin")
        ax.set_yscale("log")
        ax.axhline(100 * MODE_TOL, color=TEXT_SECONDARY, lw=1, ls="-.")
        ax.set_xlabel("core thickness (mm)")
        ax.set_title(title)
    axes[0].set_ylabel("|mode 1 thin-walled / solid - 1| (%)")
    axes[0].legend(fontsize=7.5)
    save(fig, __file__, "mindlin.png")


# ---------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("40 thin-walled range of use")
    ex = r["thick_exact"]
    for k in ("EA", "EI_flap", "EI_edge"):
        c.close(f"solid thick isotropic box {k}", ex["solid"][k], ex["exact"][k], rtol=1e-6,
                ref="rectangle minus rectangle")
    for name, tol in (("glass", 3e-3), ("foam", 2e-2)):
        conv = r["convergence"][name]
        for k in TERMS:
            c.close(f"solid mesh converged, {name} {k}", conv["coarse"][k], conv["fine"][k], rtol=tol,
                    ref="mesh twice as fine")
    thinnest = errors(r["thick"][0])
    for k in TERMS:
        c.close(f"t/D = 1/80: thin-walled {k} within 1 %", r["thick"][0]["thin"][k], r["thick"][0]["solid"][k],
                rtol=TERM_TOL, ref="solid section")
    c.true("t/D = 1/80: shear centre within 0.1 % of the width", abs(thinnest["shear_centre"]) < 1e-3,
           value=thinnest["shear_centre"])
    gj = [abs(errors(row)["GJ"]) for row in r["thick"]]
    c.true("thick walls: the GJ gap grows with t/D", all(b > a for a, b in zip(gj, gj[1:])), value=gj[-1])
    for name, rows in r["sandwich"].items():
        m = [errors(row)["mode_1"] for row in rows]
        c.true(f"{name} core: Kirchhoff walls make distortion stiffer as the core thickens",
               m[-1] > m[0], ref="no core shear in the thin-walled walls", value=m[-1])
    for name, rows in r["sandwich_ring"].items():
        for row in rows:
            e = errors(row)
            c.true(f"{name} ring, {1e3 * row['tc']:.0f} mm core: Mindlin walls within 5 % on every mode",
                   e["mindlin_worst"] < MODE_TOL, ref="solid section", value=e["mindlin_worst"])
    for where in ("sandwich", "sandwich_ring"):
        for name, rows in r[where].items():
            c.true(f"{name} {where.replace('_', ' ')}: Mindlin walls close most of the mode-1 gap",
                   all(abs(errors(row)["mindlin_1"]) < 0.6 * errors(row)["mode_1"] for row in rows),
                   ref="Kirchhoff walls", value=max(abs(errors(row)["mindlin_1"]) for row in rows))
    sym, uns = errors(r["unsymmetric"]["symmetric"]), errors(r["unsymmetric"]["unsymmetric"])
    c.true("unsymmetric wall laminate: the GJ gap is larger than for the symmetric one",
           abs(uns["GJ"]) > abs(sym["GJ"]), value=uns["GJ"])
    tb = r["tube"]
    for k in ("EA", "EI_flap", "GJ"):
        e = [abs(tb["thin"][str(n)][k] / tb["solid"][k] - 1) for n in TUBE_N]
        c.close(f"tube {k}: polygon error falls at h^2 (16 to 32 walls)", e[1] / e[2], 4.0, rtol=0.25,
                ref="second-order faceting")
        c.close(f"tube {k}: 128 walls within 0.1 %", tb["thin"]["128"][k], tb["solid"][k], rtol=1e-3,
                ref="solid section on the true arc")
    for name, case in r["rates"].items():
        small = case["rows"]["twist"][0]
        c.true(f"{name}: smallest pretwist, with_pretwist within 1 % of the solid",
               small["gap"] < TERM_TOL, ref="solid initial_curvature", value=small["gap"])
    return c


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
    figure_walls(r)
    figure_tube(r)
    figure_rates(r)
    figure_mindlin(r)
    check(r).report()


if __name__ == "__main__":
    main()
