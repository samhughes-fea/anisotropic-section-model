"""A blade from its implicit section geometry: cut it anywhere, mesh it, get its section.

``BladeGeometry`` lofts one of the section geometry's 40 structural layouts (here 2D-F:
two shear webs and continuous box spar caps between them) between spanwise stations.
``section_at(z)`` cuts the walls at any span position. The same cut feeds both
downstream models:

1. ``ThinWalledSection.from_geometry`` builds the thin-walled beam section directly
   from the cut, with no mesh.
2. The kernel's shell mesh (``shell_mesh``, and ``quadratic_shell_mesh`` for curved
   8-node quads with their mid-side nodes on the surface) meshes the walls' mid-surfaces
   along the span; shell-fem's ``BladeBuilder.from_shell_mesh`` reads it as FSDT shells.

The example checks the sections from the curved and flat meshes against the one from the
cut on the section of shell-fem's example 20 (NACA 0024, 1 m chord, glass skins and webs,
carbon spar caps), then follows a tapered, twisted segment along its span, and draws a few
other layouts from the catalogue.

Figures: the tapered segment's sections and stiffness along the span; the routes on the
example 20 section; six layouts with their torsional and axial stiffness.
"""

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np

from _shared.checks import Checks
from _shared.frames import mesh_xy
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save
from _shared.binding import by_kind, by_label  # noqa: E402
from anisotropic_section_model import ThinWalledSection
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from laminate_constitutive_model import FSDTModel, Laminate, create_default_library
from shell_fem import BladeBuilder, beam_section_properties

DATA = Path(__file__).resolve().parent / "data" / "results.json"
SKIN_T, CAP_T, WEB_T = 0.003, 0.008, 0.002  # m: wall thicknesses, which place the walls
WEBS_AT = (0.18, 0.48)  # chord fractions, as in example 20
LENGTH = 6.0
H = 0.05  # m: the shell mesh's element size round the section
KIND_COLOURS = {"skin": SERIES[0], "cap": SERIES[1], "web": SERIES[2]}
GALLERY = ["0A", "1C-F", "2B-F", "2D-F", "3C-CN", "5D-F"]


def laminates(lib):
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    return by_kind({
        "skin": Laminate.from_angles(glass, [0, 45, -45, -45, 45, 0], 0.5e-3),
        "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
        "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3),
    })


def prismatic():
    af = Airfoil.naca4("0024")
    return [Station(0.0, 1.0, af, pitch_axis=0.3), Station(LENGTH, 1.0, af, pitch_axis=0.3)]


def section_numbers(sec):
    """In B: EI_YY = int E X^2 is flapwise, EI_XX = int E Y^2 edgewise; Y is chordwise."""
    return {"EA": sec.EA, "EI_flap": sec.EI_YY, "EI_edge": sec.EI_XX, "GJ": sec.GJ,
            "shear_centre_Y": float(sec.shear_centre[1])}


def beam_numbers(props):
    """shell-fem's results are in the mesh's order (x, y) = (Y, X): its EI_x = int E y^2 is
    flapwise, and the chordwise shear centre is its x."""
    return {"EA": props.EA, "EI_flap": props.EI_x, "EI_edge": props.EI_y, "GJ": props.GJ,
            "shear_centre_Y": float(props.shear_centre[0])}


def kernel_blade(geo, lams, zs, curved=True, exclude=(), thickness_tol=0.01):
    """The geometry kernel's shell mesh of ``geo`` (curved 8-node quads, or flat 4-node ones) as a shell model."""
    mesh = shell_mesh(geo, h=H, zs=list(zs))
    if curved:
        mesh = quadratic_shell_mesh(mesh, geo)
    return BladeBuilder.from_shell_mesh(mesh, geo, exclude=exclude).build(
        by_label(mesh, lams), FSDTModel(), thickness_tol=thickness_tol)


def routes(lams):
    """The example 20 section from the cut and from the kernel's curved and flat shell meshes."""
    geo = BladeGeometry(prismatic(), "2D-F-LC-0R", SKIN_T, CAP_T, WEB_T, web_positions=WEBS_AT, pitch_axis=0.3, trailing_edge="pinch")
    zs = np.linspace(0.0, LENGTH, 13)
    # an open segment, as beam_section_properties assumes: the tip closure is left out
    curved = kernel_blade(geo, lams, zs, exclude=("tip_closure",))
    flat = kernel_blade(geo, lams, zs, curved=False, exclude=("tip_closure",))
    z = LENGTH / 2
    return {
        "thin wall": {
            "from the cut (from_geometry)": section_numbers(ThinWalledSection.from_geometry(geo.section_at(z), lams)),
            "from the curved mesh": section_numbers(ThinWalledSection.from_blade_mesh(curved, z=z, touching="omit")),
            "from the flat mesh": section_numbers(ThinWalledSection.from_blade_mesh(flat, z=z, touching="omit")),
        },
        "shell (beam_section_properties)": {
            "curved mesh": beam_numbers(beam_section_properties(curved)),
            "flat mesh": beam_numbers(beam_section_properties(flat)),
        },
        "mesh": {"curved": [len(curved.mesh.node_ids), len(curved.mesh.element_ids)],
                 "flat": [len(flat.mesh.node_ids), len(flat.mesh.element_ids)]},
    }


def tapered(lams):
    """A tapered, twisted segment with straight webs and spar caps thinning towards the tip."""
    stations = [Station(0.0, 2.0, Airfoil.naca4("0030"), twist=10.0, pitch_axis=0.3),
                Station(10.0, 1.0, Airfoil.naca4("0018"), twist=0.0, pitch_axis=0.3)]
    cap_t = lambda z: 0.012 - 0.0005 * z  # noqa: E731  12 mm at the root to 7 mm at the tip
    geo = BladeGeometry(stations, "2D-F-LE-0R", SKIN_T, cap_t, 0.004, web_offsets=(0.3, 0.75),
                        pitch_axis=0.3, trailing_edge="pinch")
    carbon = create_default_library().get("T300/5208")
    cap = lambda z: Laminate.from_angles(carbon, [0] * 16, cap_t(z) / 16)  # noqa: E731
    stations_z = np.linspace(0.0, 10.0, 11)
    # the kernel takes every shell field of an element, its thickness and the cap's
    # eccentricity among them, from its bay's root station (ShellMesh.owner_z, kernel 0.9.8);
    # the shell model asks for the laminate at the element's middle, so give it the root's
    bay_root = lambda z: stations_z[max(np.searchsorted(stations_z, z, side="right") - 1, 0)]  # noqa: E731
    lam = dict(lams, cap=lambda z: cap(bay_root(z)))
    blade = kernel_blade(geo, lam, stations_z, thickness_tol=0.01)
    zs = np.asarray(blade.span_positions, float)
    out = {"z": zs.tolist(), "sections": {}, "geometry": {}, "mesh": {},
           "elements": len(blade.mesh.element_ids)}
    for i, z in enumerate(zs):
        cut = geo.section_at(float(z))
        # the mesh section at z reads the element below it (above it at the root), whose
        # fields all come from that bay's root station, so the direct section takes that
        # station's cap for a like-for-like check of the mesh
        z_owner = zs[max(i, 1) - 1]
        owned = BladeGeometry(stations, "2D-F-LE-0R", SKIN_T, float(cap_t(z_owner)), 0.004,
                              web_offsets=(0.3, 0.75), pitch_axis=0.3, trailing_edge="pinch")
        # A shell mesh does not say where its two skins touch, so its section has no shear flow
        # across the trailing edge (R1 section 3.10): "omit" leaves it out of the direct one too.
        direct = ThinWalledSection.from_geometry(owned.section_at(float(z)), by_kind(lams, cap=cap(z_owner)),
                                                 trailing_edge_bond="omit")
        meshed = ThinWalledSection.from_blade_mesh(blade, z=float(z), touching="omit")
        for name, sec in (("geometry", direct), ("mesh", meshed)):
            for k, v in section_numbers(sec).items():
                out[name].setdefault(k, []).append(v)
        if z in (0.0, 5.0, 10.0):
            out["sections"][f"{z:g}"] = {
                "walls": [{"kind": w.kind, "xy": np.round(w.xy, 5).tolist()} for w in cut.walls],
                "cells": [np.round(c.points[:, :2], 5).tolist() for c in cut.cells],
                "shear_centre": [float(v) for v in mesh_xy(direct.shear_centre)],  # drawn on the cut's (x, y)
                "chord": cut.chord, "twist": cut.twist,
            }
    return out


def gallery(lams):
    out = {}
    for key in GALLERY:
        cut = BladeGeometry(prismatic(), f"{key}-LC-0R", SKIN_T, CAP_T, 0.004, pitch_axis=0.3, trailing_edge="pinch").section_at(0.0)
        sec = ThinWalledSection.from_geometry(cut, lams)
        out[key] = {"walls": [{"kind": w.kind, "xy": np.round(w.xy, 5).tolist()} for w in cut.walls],
                    "cells": [np.round(c.points[:, :2], 5).tolist() for c in cut.cells], "GJ": sec.GJ, "EA": sec.EA,
                    "n_cells": sec.n_cells}
    return out


def draw_section(ax, s, title):
    for poly in s["cells"]:
        P = np.asarray(poly)
        ax.fill(P[:, 0], P[:, 1], color=SERIES[0], alpha=0.06, lw=0)
    for w in s["walls"]:
        P = np.asarray(w["xy"])
        ax.plot(P[:, 0], P[:, 1], color=KIND_COLOURS[w["kind"]], lw=1.6 if w["kind"] != "cap" else 2.6)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=9.5)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(False)


def figure_tapered(t):
    fig = plt.figure(figsize=(10, 6.4))
    grid = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.15])
    for i, (z, s) in enumerate(t["sections"].items()):
        ax = fig.add_subplot(grid[0, i])
        draw_section(ax, s, f"z = {z} m: chord {s['chord']:.2f} m, twist {s['twist']:.1f}°")
        ax.plot(*s["shear_centre"], "+", color=TEXT_SECONDARY, ms=8)
    ax = fig.add_subplot(grid[1, :])
    z = np.asarray(t["z"])
    for k, c in zip(("EA", "EI_flap", "EI_edge", "GJ"), SERIES):
        v = np.asarray(t["geometry"][k])
        ax.semilogy(z, v / v[-1], "-", color=c, label=f"{k}, from_geometry")
        ax.semilogy(z, np.asarray(t["mesh"][k]) / v[-1], "o", color=c, ms=4, mfc="none")
    ax.plot([], [], "o", color=TEXT_SECONDARY, mfc="none", ms=4, label="from the geometry's shell mesh")
    ax.set_xlabel("span position z [m]")
    ax.set_ylabel("stiffness / tip value")
    ax.set_title("Thin-walled section along the tapered segment")
    ax.legend(ncol=3, fontsize=8)
    handles = [plt.Line2D([], [], color=c, lw=2, label=k) for k, c in KIND_COLOURS.items()]
    fig.legend(handles=handles, loc="upper right", ncol=3, fontsize=8.5)
    fig.tight_layout()
    save(fig, __file__, "tapered_segment.png")


def figure_routes(r):
    keys = ["EA", "EI_flap", "EI_edge", "GJ"]
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.6), sharey=True)
    groups = [("thin wall", "from the cut (from_geometry)", "Thin-walled section from the meshes, against the cut's"),
              ("shell (beam_section_properties)", "curved mesh", "Shell model on the flat mesh, against the curved")]
    for ax, (group, ref_name, title) in zip(axes, groups):
        ref = r[group][ref_name]
        others = [n for n in r[group] if n != ref_name]
        width = 0.8 / len(others)
        for i, (name, c) in enumerate(zip(others, SERIES)):
            dv = [100 * (r[group][name][k] / ref[k] - 1) for k in keys]
            ax.bar(np.arange(len(keys)) + (i - 0.5 * (len(others) - 1)) * width, dv, width, color=c, label=name)
        ax.axhline(0, color=TEXT_SECONDARY, lw=0.8)
        ax.set_xticks(range(len(keys)), keys)
        ax.set_ylim(-1.5, 1.5)
        ax.set_title(title, fontsize=9.5)
        ax.legend(fontsize=8, loc="lower left")
    axes[0].set_ylabel("difference [%]")
    fig.tight_layout()
    save(fig, __file__, "routes.png")


def figure_gallery(g):
    fig, axes = plt.subplots(2, 3, figsize=(10, 4.2))
    for ax, (key, s) in zip(axes.ravel(), g.items()):
        cells = f"{s['n_cells']} cell{'s' if s['n_cells'] > 1 else ''}"
        draw_section(ax, s, f"{key}: {cells}, GJ {s['GJ'] / 1e6:.2f} MN m², EA {s['EA'] / 1e6:.0f} MN")
    fig.tight_layout()
    save(fig, __file__, "layouts.png")


def report(r, t, g):
    print("Example 20 section (NACA 0024, 1 m chord):")
    for group, ref_name in (("thin wall", "from the cut (from_geometry)"), ("shell (beam_section_properties)", "curved mesh")):
        ref = r[group][ref_name]
        print(f"  {group}, against the {ref_name.replace('from the ', '')}:")
        for name, v in r[group].items():
            print(f"    {name}: " + ", ".join(f"{k} {v[k]:.4g} ({v[k] / ref[k] - 1:+.2%})"
                                          for k in ("EA", "EI_flap", "EI_edge", "GJ"))
                  + f", shear centre Y {1e3 * v['shear_centre_Y']:.1f} mm")
    print(f"  meshes (nodes, elements): curved {r['mesh']['curved']}, flat {r['mesh']['flat']}")
    err = {k: max(abs(m / d - 1) for m, d in zip(t["mesh"][k], t["geometry"][k])) for k in t["geometry"]
           if k != "shear_centre_Y"}
    print(f"Tapered segment ({t['elements']} elements), root / tip: " + ", ".join(
        f"{k} {t['geometry'][k][0] / t['geometry'][k][-1]:.2f}" for k in err)
        + "; largest mesh vs from_geometry difference: " + ", ".join(f"{k} {v:.2%}" for k, v in err.items()))
    print("Layouts: " + ", ".join(f"{k} GJ {v['GJ']:.3g} EA {v['EA']:.3g}" for k, v in g.items()))


def check(r, t) -> Checks:
    c = Checks("06 blade from its implicit geometry")
    thin, shell = r["thin wall"], r["shell (beam_section_properties)"]
    ref = thin["from the cut (from_geometry)"]
    for k in ("EA", "EI_flap", "EI_edge", "GJ"):
        c.close(f"example 20 section {k}: thin wall from the curved mesh against the cut", thin["from the curved mesh"][k],
                ref[k], 0.005, "same geometry")
        c.close(f"example 20 section {k}: thin wall from the flat mesh against the cut", thin["from the flat mesh"][k],
                ref[k], 0.015, "same geometry")
    for k, tol in (("EA", 0.01), ("EI_flap", 0.01), ("GJ", 0.02)):
        c.close(f"example 20 section {k}: shell on the curved mesh against the thin wall from the cut",
                shell["curved mesh"][k], ref[k], tol, "shell model")
    c.true("example 20 section: the curved mesh's GJ is closer to the cut's than the flat mesh's",
           abs(thin["from the curved mesh"]["GJ"] / ref["GJ"] - 1) < abs(thin["from the flat mesh"]["GJ"] / ref["GJ"] - 1))
    for k in ("EA", "EI_flap", "EI_edge", "GJ"):
        err = max(abs(m / d - 1) for m, d in zip(t["mesh"][k], t["geometry"][k]))
        c.close(f"tapered segment {k}: from_geometry against the meshed cut, every station", err, 0.0, 2e-3,
                "same geometry", scale=1.0)
    return c


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse", action="store_true", help="redraw from data/results.json")
    args = parser.parse_args()
    if args.reuse and DATA.exists():
        data = json.loads(DATA.read_text())
    else:
        lams = laminates(create_default_library())
        data = {"routes": routes(lams), "tapered": tapered(lams), "gallery": gallery(lams)}
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_text(json.dumps(data))
    report(data["routes"], data["tapered"], data["gallery"])
    figure_tapered(data["tapered"])
    figure_routes(data["routes"])
    figure_gallery(data["gallery"])
    check(data["routes"], data["tapered"]).report()


if __name__ == "__main__":
    main()
