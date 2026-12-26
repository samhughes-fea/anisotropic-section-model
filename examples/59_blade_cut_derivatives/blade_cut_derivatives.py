"""Layup derivatives of a tapered, prebent and pretwisted blade cut, as a beam code reads them.

A beam code takes a station's section through the contract (``SectionAnalysis``, frame B)
and its layup derivatives through ``section_analysis_derivative`` (contract 3.17, R8
section 3.16). This example cuts a tapered blade from the geometry kernel at mid-span and
meshes the cut in 2D. The nodes' taper rates are the central difference of the cuts either
side. The cut is solved on its beam twice: tapered and prebent (curvature 0.05 1/m, a
20 m bend radius), and tapered and pretwisted (3 degrees per metre).
``SectionAnalysis.from_solid`` builds the station with its beam mode basis and a temperature
field across the section; ``solid_section_derivative`` with the same arguments gives the
derivative of every field, which ``section_analysis_derivative`` turns into the station's.

Each derivative is checked against five-point differences of the station rebuilt. For the
angle of the spar cap's 30 degree ply, the laminates are changed and the blade cut and
meshed again, the section solved and the station built. For the thickness of that ply, the
cut's nodes move by the mesh's ply velocities (``SectionMesh.velocities``, the motion the
derivative differentiates) with the taper rates held (the ply changes by the same amount
along the beam, R8 limits). Re-running the mesher for a thicker ply slides web feet and cap
edges by other amounts; the example reports that gap (0.2 to 1.7 % on the 6 x 6 diagonal;
``tests/test_solid_section_from_geometry_thickness.py`` holds it to 0.5 % on a straight cut)
without checking it.

Each check allows 1e-4 plus the rebuilt stations' own round-off, measured by moving every
node 1e-13 m. A cut both prebent and pretwisted as well as tapered is left out: its 6 x 6
carries a round-off of about 2e-5 of itself (SM-020), which differences of rebuilt cuts
cannot see past. The example measures it.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402

from _shared.binding import by_kind  # noqa: E402
from _shared.checks import Checks  # noqa: E402
from _shared.frames import mesh_xy  # noqa: E402
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from laminate_constitutive_model.laminate_mechanics import Ply  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.from_geometry import section_mesh_from_cut  # noqa: E402
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants  # noqa: E402
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField  # noqa: E402
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter,  # noqa: E402
                                                                     section_analysis_derivative)
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from laminate_constitutive_model import HygrothermalProperties  # noqa: E402

DATA = HERE / "data" / "results.json"
GLASS = card_from_constants(E1=38.6e9, E2=8.27e9, G12=4.14e9, nu12=0.26, G13=4.14e9, G23=3.063e9, rho=1800.0)
CARBON = card_from_constants(E1=181e9, E2=10.3e9, G12=7.17e9, nu12=0.28, G13=7.17e9, G23=3.679e9, rho=1600.0)
EXPANSION = HygrothermalProperties(-0.5e-6, 30e-6)        # every ply: fibre and transverse expansion [1/K]
Z, DZ = 1.0, 1e-3                                         # the cut, and the half-gap of the cuts either side [m]
ELEMENT_SIZE = 0.08                                       # [m] along the walls
#: the beams the cut is solved on: (k_X, k_Y, k_Z) [1/m] in frame B, with the taper rates
CASES = {"tapered and prebent": (0.0, -0.05, 0.0), "tapered and pretwisted": (0.0, 0.0, np.radians(-3.0))}
BOTH = (0.0, -0.05, np.radians(-3.0))
HOT = LinearSectionField(50.0, (30.0, -80.0))             # a temperature change [K] varying across the section
STATION = {"mode_basis": "beam", "hygrothermal": {"hot": HOT}}
CAP_PLY = 1                                               # the cap's 30 degree ply
PARAMETERS = {"cap ply angle [per degree]": ("angle", 0.5), "cap ply thickness [per m]": ("thickness", 2e-5)}
FIELDS = ("stiffness", "classical_stiffness", "mass_matrix", "free_strains", "forces", "basis stiffness",
          "basis mass", "basis stiffness_rate", "basis load", "basis load rate")


def laminates(kind=None, h=0.0):
    """Skin, web and cap laminates (each as thick as the kernel's wall); the cap's
    ``CAP_PLY`` changed by ``h`` in ``kind``."""
    cap = [Ply(CARBON, 2e-3, a) for a in (0.0, 30.0, 0.0, 0.0)]
    p = cap[CAP_PLY]
    if kind == "angle":
        cap[CAP_PLY] = Ply(CARBON, p.thickness, p.angle + h)
    elif kind == "thickness":
        cap[CAP_PLY] = Ply(CARBON, p.thickness + h, p.angle)
    return by_kind({"skin": WallLaminate([Ply(GLASS, 1e-3, a) for a in (45.0, 0.0, -45.0)]),
                    "web": WallLaminate([Ply(GLASS, 1e-3, a) for a in (45.0, -45.0)]),
                    "cap": WallLaminate(cap)})


def blade() -> BladeGeometry:
    """A 2 m segment whose chord, thickness and twist all change along the span."""
    af = Airfoil.naca4("0024")
    return BladeGeometry([Station(0.0, 1.2, af, twist=8.0, pitch_axis=0.3),
                          Station(2.0, 0.8, af, twist=2.0, pitch_axis=0.3)],
                         "2D-F-LC-0R", 0.003, 0.008, 0.002, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch")


def cut(geo, lams, z):
    return section_mesh_from_cut(geo.section_at(z), lams, element_size=ELEMENT_SIZE)


def taper_rates(geo, lams):
    """The nodes' rates along the beam: the central difference of the cuts either side (the
    kernel's mesher keeps the topology over the gap)."""
    lo, hi = cut(geo, lams, Z - DZ), cut(geo, lams, Z + DZ)
    if lo.nodes.shape != hi.nodes.shape:
        raise RuntimeError("the cuts either side mesh differently")
    return (hi.nodes - lo.nodes) / (2.0 * DZ)


#: least round-off of a station's thermal free beam, of its size (R8 section 6)
NOISE_FLOOR = 5e-6


def moved(mesh, step, velocity):
    return dataclasses.replace(mesh, nodes=mesh.nodes + step * velocity)


def heated(mesh):
    return dataclasses.replace(mesh, materials={k: dataclasses.replace(m, hygrothermal=EXPANSION)
                                                for k, m in mesh.materials.items()})


def solved(geo, lams, k, rates=None):
    """The cut solved on its tapered beam with initial rates ``k``; taper ``rates`` held, or
    the rebuilt cuts' own."""
    mesh = cut(geo, lams, Z)
    V = taper_rates(geo, lams) if rates is None else rates
    lid = {id(v): key for key, v in mesh.laminates.items()}[id(lams["cap"])]
    return SolidSectionAnalysis(heated(mesh), initial_curvature=k, taper_rates=V), lid


def fields(sa_or_d, d=False):
    """The frame-B fields of a station (or of its derivative), keyed by ``FIELDS``."""
    s = sa_or_d
    mb, hot = s.mode_basis, s.hygrothermal["hot"]
    return {"stiffness": s.stiffness, "classical_stiffness": s.classical_stiffness,
            "mass_matrix": s.mass_matrix if d else s.mass_matrix(), "free_strains": hot.free_strains,
            "forces": hot.forces, "basis stiffness": mb.stiffness, "basis mass": mb.mass,
            "basis stiffness_rate": mb.stiffness_rate, "basis load": mb.loads["hot"],
            "basis load rate": mb.load_rates["hot"]}


def _engine_stiffness(K):
    """A frame-B 6 x 6 in the engine frame, as ``SolidSectionAnalysis.stiffness`` gives it."""
    from anisotropic_section_model.section_analysis import _FIELD_MAPS

    return _FIELD_MAPS["stiffness"](np.asarray(K), False)


def station(an):
    return SectionAnalysis.from_solid(an, **STATION)


def case(geo, k):
    """Every field's derivative against the rebuilt stations, for each parameter."""
    lams = laminates()
    an, lid = solved(geo, lams, k)
    V = an.taper_rates
    sa = station(an)
    base = fields(sa)
    # the stations' round-off: each field's largest change when the nodes move by 1e-13 m, in
    # three directions (one sample of round-off can fall low by chance; CI saw 6x)
    signs = np.where(np.arange(V.shape[0]) % 2 == 0, 1.0, -1.0)[:, None] * np.ones_like(V)
    noise = dict.fromkeys(FIELDS, 0.0)
    for direction in (np.ones_like(V), -np.ones_like(V), signs):
        nudged = fields(station(SolidSectionAnalysis(moved(an.mesh, 1e-13, direction), initial_curvature=k,
                                                     taper_rates=V)))
        for key in FIELDS:
            noise[key] = max(noise[key], float(np.abs(nudged[key] - base[key]).max() / np.abs(base[key]).max()))
    # the free beam's solves on the tapered station: CI's BLAS reached 5e-6 of it where this
    # measure gave 5e-7, so it takes no less
    for key in ("free_strains", "forces"):
        noise[key] = max(noise[key], NOISE_FLOOR)
    out = {"noise": noise}
    for name, (kind, h) in PARAMETERS.items():
        param = LayupParameter(lid, CAP_PLY, kind)
        d = fields(section_analysis_derivative(sa, solid_section_derivative(an, param, **STATION)), True)
        if kind == "angle":
            vals = {s: fields(station(solved(geo, laminates(kind, s * h), k, V)[0])) for s in (-2, -1, 1, 2)}
        else:
            vel = an.mesh.velocities[(lid, CAP_PLY)]
            vals = {s: fields(station(SolidSectionAnalysis(moved(an.mesh, s * h, vel), initial_curvature=k,
                                                           taper_rates=V))) for s in (-2, -1, 1, 2)}
        row = {}
        for key in FIELDS:
            fd = (vals[-2][key] - 8.0 * vals[-1][key] + 8.0 * vals[1][key] - vals[2][key]) / (12.0 * h)
            scale = max(float(np.abs(fd).max()), 1e-5 * float(np.abs(base[key]).max()))
            # a five-point difference carries 1.5 noise / h of the field; allow twice that
            allowed = 1e-4 + 3.0 * noise[key] * float(np.abs(base[key]).max()) / (h * scale)
            row[key] = {"error": float(np.abs(np.asarray(d[key]) - fd).max() / scale),
                        "size": float(np.abs(fd).max() / np.abs(base[key]).max()), "allowed": allowed}
        if kind == "thickness":
            # the cuts rebuilt with the thicker ply (the mesher re-run, the taper rates the
            # rebuilt cuts' own): the diagonal of the 6 x 6
            own = {s: solved(geo, laminates(kind, s * h), k)[0].stiffness for s in (-1, 1)}
            fd = np.diag(own[1] - own[-1]) / (2.0 * h)
            ex = np.diag(_engine_stiffness(d["stiffness"]))
            row["rebuilt"] = float(np.abs(ex - fd).max() / np.abs(fd).max())
        out[name] = row
    return out, an


def solve():
    geo = blade()
    t0 = time.time()
    out = {"cases": {}, "noise": {}}
    for label, k in CASES.items():
        rows, an = case(geo, k)
        out["noise"][label] = rows.pop("noise")
        out["cases"][label] = rows
    out.update(nodes=int(an.mesh.nodes.shape[0]), elements=len(an.mesh.elements), outline=an.mesh.nodes.tolist(),
               rate_max=float(np.abs(an.taper_rates).max()))
    # SM-020: prebent, pretwisted and tapered, the 6 x 6 moves by 3e-5 when the nodes move by 1e-13 m
    mesh, V = an.mesh, an.taper_rates
    K0, K1 = (SolidSectionAnalysis(moved(mesh, e, np.ones_like(V)), initial_curvature=BOTH, taper_rates=V).stiffness
              for e in (0.0, 1e-13))
    out["round_off_both"] = float(np.abs(K1 - K0).max() / np.abs(K0).max())
    out["seconds"] = time.time() - t0
    return out


def report(r):
    print(f"blade cut at z = {Z} m: {r['nodes']} nodes, {r['elements']} elements; "
          f"largest node taper rate {r['rate_max']:.3f} m/m")
    for label, rows in r["cases"].items():
        for name, row in rows.items():
            print(f"\n{label}, {name}: derivative against five-point differences of rebuilt stations")
            for k in FIELDS:
                print(f"  {k:22s} error {row[k]['error']:.1e}, allowed {row[k]['allowed']:.1e} "
                      f"(round-off {r['noise'][label][k]:.0e} of the field; derivative {row[k]['size']:.1e} of it)")
            if "rebuilt" in row:
                print(f"  6 x 6 diagonal against cuts rebuilt by the mesher (not checked): {row['rebuilt']:.1e}")
    print(f"\nprebent, pretwisted and tapered: the 6 x 6 moves by {r['round_off_both']:.1e} of itself when the "
          "nodes move by 1e-13 m (SM-020)")


def check(r) -> Checks:
    c = Checks("59 blade cut derivatives")
    for label, rows in r["cases"].items():
        for name, row in rows.items():
            for k in FIELDS:
                c.close(f"{label}, {name}: {k}", row[k]["error"], 0.0, row[k]["allowed"],
                        "five-point differences of rebuilt stations, 1e-4 plus their round-off", scale=1.0)
    return c


def figures(r):
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(10, 4.8), gridspec_kw={"width_ratios": [0.6, 1]})
    xy = mesh_xy(np.asarray(r["outline"]))
    ax0.plot(xy[:, 0], xy[:, 1], ".", ms=1.5, color=SERIES[0])
    ax0.set_aspect("equal")
    ax0.set_xlabel("mesh x [m]")
    ax0.set_ylabel("mesh y [m]")
    ax0.set_title(f"the cut's {r['nodes']} nodes", fontsize=9, color=TEXT_SECONDARY)
    y = np.arange(len(FIELDS))
    series = [(f"{label}, {name.split(' [')[0]}", row) for label, rows in r["cases"].items()
              for name, row in rows.items()]
    w = 0.8 / len(series)
    for j, (label, row) in enumerate(series):
        ax1.barh(y + w * (j - (len(series) - 1) / 2), [max(row[k]["error"], 1e-14) for k in FIELDS], height=w,
                 color=SERIES[j], label=label)
    ax1.axvline(1e-4, color=TEXT_SECONDARY, ls="--", lw=1)
    ax1.set_xscale("log")
    ax1.set_yticks(y, FIELDS, fontsize=8)
    ax1.invert_yaxis()
    ax1.set_xlabel("error against rebuilt stations (relative; dashed: 1e-4)")
    ax1.legend(frameon=False, fontsize=7, loc="upper center", bbox_to_anchor=(0.4, -0.18), ncol=2)
    fig.tight_layout()
    save(fig, __file__, "blade_cut_derivatives.png")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reuse", action="store_true", help="read data/results.json instead of solving")
    args = ap.parse_args(argv)
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        r = solve()
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1))
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
