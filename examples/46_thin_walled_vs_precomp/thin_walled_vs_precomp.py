"""PreComp against the thin-walled and the solid section: where its thin-wall model differs.

PreComp (Bir 2006, run through WISDEM by ``external.precomp``) is the thin-wall section code
most blade design tools call. This example gives it and ASM the same sections and finds each
difference in what PreComp computes, with a prediction for its size:

1. **Isotropic tubes from t/D = 1/200 to 1/10.** PreComp measures each lamina inward from the
   outer surface but integrates along the outer perimeter, so EA, EI and GJ come out larger
   than the closed forms by R_outer / R_mid = 1 + t / (2 R_mid): 1 % at t/D = 1/100, 11 % at
   1/10. Its GJ is Bredt's closed cell alone, without the walls' own Saint-Venant torsion
   G S t^3 / 3. ASM's thin-walled tube sits on the mid-line and is exact to second order.
2. **A blade section (NACA 4421-type, two webs, carbon caps, foam-cored panels)** in PreComp,
   ASM's thin-walled engine and ASM's solid engine (the same walls meshed in 2D). EA, EI, the
   tension centre and the mass agree within 1 %. GJ does not: PreComp's is half of the
   others'. Two causes, each predicted on its own: PreComp's torsion is that of the outer
   cell alone, so it leaves the webs out (here they double GJ), and it condenses the hoop
   stress out of each ply on its own, so a +-45 skin keeps only part of its shear stiffness
   (Bredt's formula with both walls' shear stiffness predicts the ratio within 0.5 %).
   PreComp's "shear centre" is its tension centre; the solid section puts the shear centre
   7 cm forward of it. PreComp has no transverse shear stiffness.
3. **The skin angle from 0 to 60 degrees.** PreComp's GJ over ASM's without webs follows the
   per-ply condensation; the webs' share of GJ is there at every angle.

The PreComp numbers are saved in ``data/results.json`` with the WISDEM version that made them.
Without WISDEM (``pip install wisdem``) a full run re-solves ASM and keeps the saved PreComp
numbers.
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
from anisotropic_section_model.external.precomp import (PrecompLamina, PrecompMaterial,  # noqa: E402
                                                        PrecompSection, PrecompSurface, PrecompWeb,
                                                        aerofoil_nodes, precomp_available, run_precomp)
from anisotropic_section_model.solid.compare import named_stiffness  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall,  # noqa: E402
                                                   ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply  # noqa: E402
from anisotropic_section_model.thin_walled.section_analysis import wall_law  # noqa: E402

DATA = HERE / "data" / "results.json"

# In-plane constants PreComp takes (Pa, kg/m^3); ASM's cards add transverse shear moduli,
# which the Saint-Venant terms compared here do not use.
MATERIALS = {
    "alu": dict(E1=70e9, E2=70e9, G12=70e9 / 2.6, nu12=0.3, rho=2700.0),
    "glass": dict(E1=39e9, E2=8.6e9, G12=3.8e9, nu12=0.28, rho=1900.0),
    "carbon": dict(E1=135e9, E2=9e9, G12=5e9, nu12=0.3, rho=1580.0),
    "foam": dict(E1=105e6, E2=105e6, G12=40e6, nu12=0.31, rho=100.0),
}
INDEX = {name: i for i, name in enumerate(MATERIALS)}
CARDS = {name: card_from_constants(G13=m["G12"], G23=m["G12"], name=name, **m) for name, m in MATERIALS.items()}

# ---- part 1: tubes
R_OUTER = 0.5
TUBE_T_OVER_D = [1 / 200, 1 / 100, 1 / 50, 1 / 20, 1 / 10]
TUBE_SIDES = 256               # ASM's polygon tube
TUBE_NODES = 401               # PreComp's nodes per surface

# ---- part 2: the blade section. Laminae are listed from the outer surface inward.
CHORD = 2.0
PITCH_AXIS = 0.3               # chord fraction aft of the leading edge
THICKNESS, CAMBER, CAMBER_AT = 0.21, 0.04, 0.4
SKIN_ANGLE = 45.0


def skin(angle=SKIN_ANGLE):
    return [("glass", 0.5e-3, angle), ("glass", 0.5e-3, -angle), ("glass", 1e-3, 0.0)]


def sectors(angle=SKIN_ANGLE):
    """Chord-fraction boundaries and each sector's laminae, the same on both surfaces:
    a foam-cored leading panel, the carbon cap between the webs, a foam-cored trailing
    panel and the bare skin at the trailing edge."""
    s = skin(angle)
    panel = s + [("foam", 10e-3, 0.0), ("glass", 1e-3, 0.0)]
    cap = s + [("carbon", 10e-3, 0.0)]
    return [0.0, 0.15, 0.45, 0.85, 1.0], [panel, cap, panel, s]


WEB = [("glass", 2e-3, 45.0), ("glass", 2e-3, -45.0)]
WEBS = (0.15, 0.45)
SWEEP = [0.0, 15.0, 30.0, 45.0, 60.0]

TERMS = ("EA", "EI_flap", "EI_edge", "GJ")


def thickness(laminae):
    return sum(t for _, t, _ in laminae)


def wall_laminate(laminae):
    """ASM lists plies from the inside out."""
    return WallLaminate([make_ply(CARDS[m], t, a) for m, t, a in reversed(laminae)])


def precomp_laminae(laminae):
    return [PrecompLamina(INDEX[m], t, a) for m, t, a in laminae]


def precomp_materials():
    return [PrecompMaterial(**m) for m in MATERIALS.values()]


def precomp_terms(r):
    """PreComp's results in ASM's thin-walled engine axes: y chordwise (aft), z flapwise
    (towards the suction side), both from the pitch axis. PreComp's x is flapwise and its
    y chordwise."""
    return {"EA": r.EA, "EI_flap": r.EI_flap, "EI_edge": r.EI_edge, "GJ": r.GJ,
            "tension_centre": [r.y_tc, r.x_tc], "shear_centre": [r.y_sc, r.x_sc],
            "mass": r.mass, "mass_centre": [r.y_cg, r.x_cg], "program_version": r.program_version}


def asm_terms(analysis):
    n = named_stiffness(analysis)
    out = {k: n[k] for k in TERMS + ("GA_flap", "GA_edge", "mass")}
    out["tension_centre"] = [n["tension_centre_y"], n["tension_centre_z"]]
    out["shear_centre"] = [n["shear_centre_y"], n["shear_centre_z"]]
    out["mass_centre"] = [n["mass_centre_y"], n["mass_centre_z"]]
    return out


# ----------------------------------------------------------------------------- part 1: tubes
def tube_precomp(t):
    th = np.linspace(0.0, np.pi, TUBE_NODES)
    upper = np.c_[0.5 - 0.5 * np.cos(th), 0.5 * np.sin(th)]
    lower = np.c_[0.5 - 0.5 * np.cos(th), -0.5 * np.sin(th)]
    x, y = aerofoil_nodes(upper, lower)
    surface = PrecompSurface([0.0, 1.0], [precomp_laminae([("alu", t, 0.0)])])
    return PrecompSection(chord=2 * R_OUTER, le_loc=0.5, xnode=x, ynode=y, materials=precomp_materials(),
                          upper=surface, lower=surface)


def tube_asm(t):
    r = R_OUTER - t / 2
    n = TUBE_SIDES
    pts = {i + 1: (r * np.cos(2 * np.pi * i / n), r * np.sin(2 * np.pi * i / n)) for i in range(n)}
    walls = [MidlineWall(i + 1, i + 1, i % n + 2 if i < n - 1 else 1, 1) for i in range(n)]
    return asm_terms(ThinWalledSectionAnalysis(MidlineGeometry(pts, walls), {1: wall_laminate([("alu", t, 0.0)])}))


def tube_exact(t):
    m = MATERIALS["alu"]
    ro, ri = R_OUTER, R_OUTER - t
    return {"EA": m["E1"] * np.pi * (ro**2 - ri**2), "EI_flap": m["E1"] * np.pi * (ro**4 - ri**4) / 4,
            "EI_edge": m["E1"] * np.pi * (ro**4 - ri**4) / 4, "GJ": m["G12"] * np.pi * (ro**4 - ri**4) / 2}


def tubes(with_precomp):
    rows = []
    for td in TUBE_T_OVER_D:
        t = td * 2 * R_OUTER
        r_mid = R_OUTER - t / 2
        row = {"t/D": td, "t": t, "R_outer / R_mid": R_OUTER / r_mid, "exact": tube_exact(t),
               "GJ walls": MATERIALS["alu"]["G12"] * 2 * np.pi * r_mid * t**3 / 3,
               "asm": {k: v for k, v in tube_asm(t).items() if k in TERMS}}
        if with_precomp:
            row["precomp"] = {k: v for k, v in precomp_terms(run_precomp(tube_precomp(t))).items() if k in TERMS}
        rows.append(row)
    return rows


# ----------------------------------------------------------------------------- part 2: the blade section
def aerofoil(n=241):
    """NACA four-digit thickness on a parabolic camber line, the thickness added normal to the
    chord so the leading edge is the first node (PreComp's requirement); chord fractions."""
    b = np.linspace(0.0, np.pi, n)
    x = 0.5 * (1.0 - np.cos(b))
    yt = 5 * THICKNESS * (0.2969 * np.sqrt(x) - 0.1260 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    m, p = CAMBER, CAMBER_AT
    yc = np.where(x < p, m / p**2 * (2 * p * x - x**2), m / (1 - p) ** 2 * (1 - 2 * p + 2 * p * x - x**2))
    return np.c_[x, yc + yt], np.c_[x, yc - yt]


def blade_precomp(angle=SKIN_ANGLE):
    upper, lower = aerofoil()
    x, y = aerofoil_nodes(upper, lower)
    bounds, laminae = sectors(angle)
    surface = PrecompSurface(bounds, [precomp_laminae(s) for s in laminae])
    webs = [PrecompWeb(p, precomp_laminae(WEB)) for p in WEBS]
    return PrecompSection(chord=CHORD, le_loc=PITCH_AXIS, xnode=x, ynode=y, materials=precomp_materials(),
                          upper=surface, lower=surface, webs=webs)


def blade_asm_geometry(angle=SKIN_ANGLE, webs=True):
    """The same walls on their mid-lines: each surface offset inward by half its sector's
    thickness (the mean of the two at a sector boundary), cut where the two mid-lines come
    within 1 mm of each other near the trailing edge and closed there; the webs join the two
    mid-lines. Coordinates from the pitch axis, y aft, z towards the suction side."""
    bounds, laminae = sectors(angle)
    lams = {i + 1: wall_laminate(s) for i, s in enumerate(laminae)}
    web_lid = len(laminae) + 1
    lams[web_lid] = wall_laminate(WEB)

    def midline(surface, inward):
        xs = np.unique(np.r_[surface[:, 0], bounds, WEBS])
        pts = np.c_[xs, np.interp(xs, surface[:, 0], surface[:, 1])] * CHORD
        d = np.gradient(pts, axis=0)
        normal = inward * np.c_[-d[:, 1], d[:, 0]] / np.hypot(d[:, 0], d[:, 1])[:, None]
        sector = np.clip(np.searchsorted(bounds, xs, side="right") - 1, 0, len(laminae) - 1)
        t = np.array([thickness(laminae[k]) for k in sector])
        for b in bounds[1:-1]:
            j = int(np.argmin(abs(xs - b)))
            t[j] = 0.5 * (thickness(laminae[sector[j] - 1]) + thickness(laminae[sector[j]]))
        return pts + normal * t[:, None] / 2, sector

    upper, lower = aerofoil()
    mu, su = midline(upper, -1.0)
    ml, sl = midline(lower, 1.0)
    open_ = mu[:, 1] - np.interp(mu[:, 0], ml[:, 0], ml[:, 1]) > 1e-3
    x_cut = mu[np.where(open_)[0].max(), 0]
    keep_u, keep_l = mu[:, 0] <= x_cut, ml[:, 0] <= x_cut
    mu, su, ml, sl = mu[keep_u], su[keep_u], ml[keep_l], sl[keep_l]
    pts, walls = {}, []
    ids_u = []
    for p in mu:
        ids_u.append(len(pts) + 1)
        pts[ids_u[-1]] = (p[0] - PITCH_AXIS * CHORD, p[1])
    ids_l = [ids_u[0]]
    for p in ml[1:]:
        ids_l.append(len(pts) + 1)
        pts[ids_l[-1]] = (p[0] - PITCH_AXIS * CHORD, p[1])
    for ids, sec in ((ids_u, su), (ids_l, sl)):
        for a in range(len(ids) - 1):
            walls.append(MidlineWall(len(walls) + 1, ids[a], ids[a + 1], int(sec[a]) + 1))
    walls.append(MidlineWall(len(walls) + 1, ids_u[-1], ids_l[-1], int(su[-1]) + 1))
    if webs:
        for p in WEBS:
            iu = ids_u[int(np.argmin(abs(mu[:, 0] - p * CHORD)))]
            il = ids_l[int(np.argmin(abs(ml[:, 0] - p * CHORD)))]
            walls.append(MidlineWall(len(walls) + 1, iu, il, web_lid))
    return MidlineGeometry(pts, walls), lams


def condensed_ply_shear(material, angle):
    """One ply's shear stiffness with its own hoop stress condensed out, as PreComp does it
    (WISDEM ``precomp.properties.q_tildas``): Q66~ = Q66 - Q26^2 / Q22 in the wall axes."""
    m = MATERIALS[material]
    d = 1.0 - m["nu12"] ** 2 * m["E2"] / m["E1"]
    q11, q22, q12, q66 = m["E1"] / d, m["E2"] / d, m["nu12"] * m["E2"] / d, m["G12"]
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    kmm, kmp = q11 - q12 - 2 * q66, q12 - q22 + 2 * q66
    qb22 = q11 * s**4 + 2 * (q12 + 2 * q66) * s * s * c * c + q22 * c**4
    qb26 = kmm * s**3 * c + kmp * s * c**3
    qb66 = (kmm + q22 - q12) * s * s * c * c + q66 * (s**4 + c**4)
    return qb66 - qb26**2 / qb22


def bredt_ratio(geometry, angle):
    """PreComp's GJ over ASM's for the outer cell, from Bredt's formula GJ = 4 A^2 / sum(ds / (G t)):
    the enclosed area is the same, so the ratio is sum(ds / (G t)_ASM) / sum(ds / (G t)_PreComp),
    with ASM's wall shear stiffness (hoop resultant free, once for the whole wall) and
    PreComp's (each ply condensed on its own)."""
    _, laminae = sectors(angle)
    asm = precomp = 0.0
    for w in geometry.walls:
        if w.laminate_id > len(laminae):
            continue
        (y0, z0), (y1, z1) = geometry.endpoints(w)
        ds = float(np.hypot(y1 - y0, z1 - z0))
        lay = laminae[w.laminate_id - 1]
        asm += ds / wall_law(wall_laminate(lay))[1, 1]
        precomp += ds / sum(condensed_ply_shear(m, a) * t for m, t, a in lay)
    return asm / precomp


def blade(with_precomp):
    # without webs the section is the one Bredt's formula and PreComp describe: rigid in its plane
    geom, lams = blade_asm_geometry()
    thin = ThinWalledSectionAnalysis(geom, lams)
    mesh = SectionMesh.from_thin_walled(geom, lams, elements_along=1)
    out = {"thin": asm_terms(thin), "solid": asm_terms(SolidSectionAnalysis(mesh)), "elements": len(mesh.elements)}
    geom_nw, lams_nw = blade_asm_geometry(webs=False)
    out["thin_no_webs"] = asm_terms(ThinWalledSectionAnalysis(geom_nw, lams_nw, hoop="free"))
    out["bredt_ratio"] = bredt_ratio(geom_nw, SKIN_ANGLE)
    out["outline"] = [[list(p) for p in geom.endpoints(w)] for w in geom.walls]
    if with_precomp:
        out["precomp"] = precomp_terms(run_precomp(blade_precomp()))
    return out


def sweep(with_precomp):
    rows = []
    for angle in SWEEP:
        g, lams = blade_asm_geometry(angle)
        g_nw, lams_nw = blade_asm_geometry(angle, webs=False)
        row = {"angle": angle, "GJ thin": named_stiffness(ThinWalledSectionAnalysis(g, lams))["GJ"],
               "GJ thin no webs": named_stiffness(ThinWalledSectionAnalysis(g_nw, lams_nw, hoop="free"))["GJ"],
               "bredt_ratio": bredt_ratio(g_nw, angle)}
        if with_precomp:
            row["GJ precomp"] = run_precomp(blade_precomp(angle)).GJ
        rows.append(row)
    return rows


def results():
    """Solve everything; keep the saved PreComp numbers when WISDEM is not installed."""
    live = precomp_available()
    r = {"tubes": tubes(live), "blade": blade(live), "sweep": sweep(live)}
    if live:
        r["precomp_from"] = r["blade"]["precomp"]["program_version"]
        return r
    if not DATA.exists():
        raise SystemExit("PreComp is not installed (pip install wisdem) and there are no saved results")
    saved = json.loads(DATA.read_text(encoding="utf-8"))
    for new, old in zip(r["tubes"], saved["tubes"]):
        new["precomp"] = old["precomp"]
    r["blade"]["precomp"] = saved["blade"]["precomp"]
    for new, old in zip(r["sweep"], saved["sweep"]):
        new["GJ precomp"] = old["GJ precomp"]
    r["precomp_from"] = f"saved results ({saved['precomp_from']})"
    return r


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("46 thin-walled against PreComp")
    for row in r["tubes"]:
        td, f = row["t/D"], row["R_outer / R_mid"]
        ex, a, p = row["exact"], row["asm"], row["precomp"]
        for k in ("EA", "EI_flap", "EI_edge"):
            c.close(f"tube t/D = 1/{1 / td:.0f}: PreComp {k} = R_outer/R_mid x ASM", p[k], f * a[k], 1e-3,
                    "Bir 2006 outer perimeter")
        c.close(f"tube t/D = 1/{1 / td:.0f}: PreComp GJ = R_outer/R_mid x ASM's closed-cell part", p["GJ"],
                f * (a["GJ"] - row["GJ walls"]), 1e-3, "Bir 2006 outer perimeter, Bredt")
        c.close(f"tube t/D = 1/{1 / td:.0f}: ASM EA = closed form", a["EA"], ex["EA"], 1e-4, "closed form")
        for k in ("EI_flap", "GJ"):
            c.close(f"tube t/D = 1/{1 / td:.0f}: ASM {k} within (t/D)^2 of the closed form", a[k], ex[k],
                    td**2 + 3e-4, "closed form")
    worst = r["tubes"][-1]
    c.true("tube t/D = 1/10: PreComp overstates EA by more than 10 %",
           worst["precomp"]["EA"] / worst["exact"]["EA"] - 1 > 0.10, "closed form",
           worst["precomp"]["EA"] / worst["exact"]["EA"] - 1)

    b = r["blade"]
    p, th, so, nw = b["precomp"], b["thin"], b["solid"], b["thin_no_webs"]
    for k in ("EA", "EI_flap", "EI_edge"):
        c.close(f"blade: PreComp {k} within 1 % of the solid section", p[k], so[k], 1e-2, "solid section")
        c.close(f"blade: thin-walled {k} within 1 % of the solid section", th[k], so[k], 1e-2, "solid section")
    c.close("blade: thin-walled GJ within 5 % of the solid section", th["GJ"], so["GJ"], 5e-2, "solid section")
    c.close("blade: PreComp mass within 1.5 % of ASM's", p["mass"], so["mass"], 1.5e-2, "solid section")
    for i, axis in enumerate(("chordwise", "flapwise")):
        c.close(f"blade: PreComp tension centre {axis} within 2 mm of the solid section's",
                p["tension_centre"][i], so["tension_centre"][i], 2e-3, "solid section", scale=1.0)
        c.close(f"blade: PreComp's 'shear centre' {axis} within 2 mm of its own tension centre",
                p["shear_centre"][i], p["tension_centre"][i], 2e-3, "WISDEM precomp", scale=1.0)
    gap = float(np.hypot(*np.subtract(p["shear_centre"], so["shear_centre"])))
    c.true("blade: the solid section's shear centre is more than 5 cm from PreComp's", gap > 0.05,
           "solid section", gap)
    c.close("blade: PreComp GJ = Bredt ratio x ASM's GJ without webs", p["GJ"], b["bredt_ratio"] * nw["GJ"], 1e-2,
            "Bredt, per-ply condensation")
    c.true("blade: PreComp's GJ is under 60 % of the solid section's", p["GJ"] / so["GJ"] < 0.6, "solid section",
           p["GJ"] / so["GJ"])
    c.true("blade: the webs add over 40 % to ASM's GJ", th["GJ"] / nw["GJ"] > 1.4, "thin-walled",
           th["GJ"] / nw["GJ"])

    for row in r["sweep"]:
        a = row["angle"]
        c.close(f"skin +-{a:g}: PreComp GJ = Bredt ratio x ASM's GJ without webs", row["GJ precomp"],
                row["bredt_ratio"] * row["GJ thin no webs"], 1.5e-2, "Bredt, per-ply condensation")
    c.close("skin +-0: no per-ply condensation (Bredt ratio 1)", r["sweep"][0]["bredt_ratio"], 1.0, 1e-12,
            "Q26 = 0")
    return c


# ----------------------------------------------------------------------------- figures, report
def figures(r):
    fig, ax = plt.subplots(2, 2, figsize=(14, 10))
    a = ax[0, 0]
    td = np.array([row["t/D"] for row in r["tubes"]])
    for k, (term, mk) in enumerate((("EA", "o"), ("EI_flap", "s"), ("GJ", "^"))):
        a.loglog(td, [row["precomp"][term] / row["exact"][term] - 1 for row in r["tubes"]], mk + "-", color=SERIES[1],
                 label=f"PreComp {term}" if k == 0 else f"PreComp {term}", alpha=1 - 0.25 * k)
        err = [abs(row["asm"][term] / row["exact"][term] - 1) for row in r["tubes"]]
        if term != "EA":
            a.loglog(td, err, mk + "-", color=SERIES[0], label=f"ASM thin-walled {term}", alpha=1 - 0.25 * k)
    a.loglog(td, [row["R_outer / R_mid"] - 1 for row in r["tubes"]], "--", color=REFERENCE,
             label="R_outer / R_mid - 1")
    a.set_xlabel("t / D")
    a.set_ylabel("relative error against the closed form")
    a.set_title("Isotropic tubes")
    a.legend(frameon=False, fontsize=8)

    a = ax[0, 1]
    b = r["blade"]
    for (p0, p1) in b["outline"]:
        a.plot([p0[0], p1[0]], [p0[1], p1[1]], color=TEXT_SECONDARY, lw=1.2)
    marks = (("solid", "tension_centre", "o", SERIES[2], "solid: tension centre"),
             ("solid", "shear_centre", "x", SERIES[2], "solid: shear centre"),
             ("thin", "shear_centre", "+", SERIES[0], "thin-walled: shear centre"),
             ("precomp", "tension_centre", "o", SERIES[1], "PreComp: tension centre"),
             ("precomp", "shear_centre", "x", SERIES[1], "PreComp: 'shear centre'"))
    for src, key, mk, col, lab in marks:
        y, z = b[src][key]
        a.plot(y, z, mk, color=col, ms=9, mfc="none" if mk == "o" else None, label=lab)
    a.plot(0, 0, ".", color=REFERENCE)
    a.set_aspect("equal")
    a.set_xlabel("y [m] (aft of the pitch axis)")
    a.set_ylabel("z [m] (towards the suction side)")
    a.set_title("The blade section and its centres")
    a.legend(frameon=False, fontsize=8, loc="lower right")

    a = ax[1, 0]
    terms = ["EA", "EI_flap", "EI_edge", "GJ"]
    x = np.arange(len(terms))
    for k, (src, col, lab) in enumerate((("precomp", SERIES[1], "PreComp"), ("thin", SERIES[0], "ASM thin-walled"),
                                         ("thin_no_webs", SERIES[3], "ASM thin-walled, webs left out"))):
        a.bar(x + (k - 1) * 0.27, [b[src][t] / b["solid"][t] for t in terms], 0.27, color=col, label=lab)
    a.axhline(1.0, color=REFERENCE, lw=0.8, ls="--")
    a.set_xticks(x, terms)
    a.set_ylabel("over the solid section")
    a.set_title("The blade section: terms against the solid section")
    a.set_ylim(0, 1.25)
    a.legend(frameon=False, fontsize=8, ncol=3, loc="upper center")

    a = ax[1, 1]
    s = r["sweep"]
    ang = [row["angle"] for row in s]
    a.plot(ang, [row["GJ thin"] for row in s], "o-", color=SERIES[0], label="ASM thin-walled")
    a.plot(ang, [row["GJ thin no webs"] for row in s], "s-", color=SERIES[3], label="ASM thin-walled, webs left out")
    a.plot(ang, [row["GJ precomp"] for row in s], "^-", color=SERIES[1], label="PreComp")
    a.plot(ang, [row["bredt_ratio"] * row["GJ thin no webs"] for row in s], "--", color=REFERENCE,
           label="predicted: no webs x per-ply condensation")
    a.set_xlabel("skin angle +-theta [deg]")
    a.set_ylabel("GJ [N m^2]")
    a.set_title("GJ against the skin angle")
    a.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "precomp.png")


def report(r):
    print(f"PreComp from {r['precomp_from']}")
    print("1. Tubes, error against the closed form (PreComp | ASM thin-walled), and R_outer / R_mid - 1:")
    for row in r["tubes"]:
        print(f"   t/D 1/{1 / row['t/D']:<4.0f} " + "  ".join(
            f"{k} {row['precomp'][k] / row['exact'][k] - 1:+.4%} | {row['asm'][k] / row['exact'][k] - 1:+.2e}"
            for k in TERMS) + f"   factor - 1 {row['R_outer / R_mid'] - 1:.4%}")
    b = r["blade"]
    print(f"2. Blade section ({b['elements']} solid elements):")
    for src in ("precomp", "thin", "thin_no_webs", "solid"):
        s = b[src]
        print(f"   {src:<13s} " + "  ".join(f"{k} {s[k]:.4e}" for k in TERMS) + f"  m {s['mass']:.3f}"
              f"  tc ({s['tension_centre'][0]:+.4f}, {s['tension_centre'][1]:+.4f})"
              f"  sc ({s['shear_centre'][0]:+.4f}, {s['shear_centre'][1]:+.4f})")
    print(f"   Bredt ratio (per-ply over wall condensation) {b['bredt_ratio']:.4f};"
          f" PreComp GJ / ASM without webs {b['precomp']['GJ'] / b['thin_no_webs']['GJ']:.4f}")
    print("3. Skin angle sweep: GJ thin, thin without webs, PreComp, predicted")
    for row in r["sweep"]:
        print(f"   +-{row['angle']:4.0f}  {row['GJ thin']:.4e}  {row['GJ thin no webs']:.4e}  {row['GJ precomp']:.4e}"
              f"  {row['bredt_ratio'] * row['GJ thin no webs']:.4e}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reuse", action="store_true", help="read data/results.json instead of solving")
    args = ap.parse_args(argv)
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text(encoding="utf-8"))
    else:
        r = results()
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1, default=float), encoding="utf-8")
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
