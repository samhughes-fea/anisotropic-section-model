"""The section contract: one SectionAnalysis, four ways to build it, and what a beam code may
rely on.

``SectionAnalysis`` is what ASM hands a beam code for one section at one station: frame B
(beam axis Z, BeamDyn's order), per unit length, about the beam reference axis, with no
mesh or shape functions. ``SECTION_API_VERSION`` versions it (D10). This example builds the
same aluminium channel four ways and checks what the contract promises:

1. **Four builders, one section.** ``from_isotropic`` (classical constants from
   ``channel_properties``), ``from_thin_walled``, ``from_solid`` (the walls meshed in 2D) and
   ``from_matrices`` (a 6 x 6 stiffness and mass from elsewhere, here the thin-walled
   section's own). EA, EI, G J_t, the centres and the mass agree; the shear stiffness of
   ``from_isotropic`` is kappa G A, which a thin-walled section does not have.
2. **The centres a 6 x 6 implies.** ``from_matrices`` recovers the shear and tension centres
   and the mass centre from the matrices alone; the twist term of the 6 x 6 about the
   centroid carries the shear centre's offset, the classical one is G J_t.
3. **The reference axis and the twist.** The same channel built 0.1 m and 0.05 m off the axis
   has its centres moved by exactly that; built twisted by 20 degrees, ``axes.to_beamdyn_frame``
   turns its matrices back to the untwisted ones.
4. **The guards.** ``frame`` is ``"B"``; ``axes.to_engine`` and ``from_engine`` are exact
   inverses; a copy a beam code has re-signed into its own frame is refused by the station
   modifiers, so nothing is converted twice; ``from_matrices`` carries no second-order or
   warping data, so the elements that need them can refuse it.
"""

from __future__ import annotations

import argparse
import dataclasses
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model import axes, channel_properties  # noqa: E402
from anisotropic_section_model.section_analysis import SECTION_API_VERSION, SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall,  # noqa: E402
                                                   ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.taper import section_taper  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

B_F, H_W, T = 0.06, 0.2, 3e-3       # channel: flange width, web depth (mid-line), wall thickness [m]
OFFSET = (0.1, 0.05)                # (X, Y) of the off-axis channel's centroid [m]
TWIST = 20.0                        # degrees
#: classical stiffness order [eps, kappa_X, kappa_Y, kappa_Z]; 6 x 6 order axes.STRAINS
TERMS = {"EA": ("c", 0), "EI_XX": ("c", 1), "EI_YY": ("c", 2), "GJ_t": ("c", 3),
         "GA_X": ("k", 0), "GA_Y": ("k", 1)}


def channel(offset=(0.0, 0.0), twist=0.0):
    """The channel in B: the web along X (flapwise) at the web's Y, the flanges towards +Y,
    centroid at ``offset``, twisted by ``twist`` degrees (turned by -twist about Z)."""
    yc = B_F * B_F * T / (H_W * T + 2 * B_F * T)              # centroid from the web
    pts_b = {1: (-H_W / 2, B_F), 2: (-H_W / 2, 0.0), 3: (H_W / 2, 0.0), 4: (H_W / 2, B_F)}
    c, s = np.cos(np.radians(-twist)), np.sin(np.radians(-twist))
    out = {}
    for k, (X, Y) in pts_b.items():
        Y = Y - yc
        Xr, Yr = c * X - s * Y, s * X + c * Y
        out[k] = (Yr + offset[1], Xr + offset[0])           # engine (y, z) = (Y, X)
    return MidlineGeometry(out, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1)])


def summary(sa):
    C, K = sa.classical_stiffness, sa.stiffness
    out = {k: float(C[i, i] if m == "c" else K[i, i]) for k, (m, i) in TERMS.items()}
    out["K twist about the origin"] = float(K[5, 5])
    out["shear centre"] = [float(v) for v in sa.shear_centre]
    out["tension centre"] = [float(v) for v in sa.tension_centre]
    out["mass"] = {k: float(v) for k, v in sa.mass.items()}
    return out


def results():
    al = create_default_library().get("Al-6061-T6")
    E, G, rho = al.elastic.E1, al.elastic.G12, al.density
    lam = {1: WallLaminate.from_laminate(Laminate.from_angles(al, [0], T))}
    p = channel_properties(width_flange=B_F, height_web=H_W, thickness_flange=T, thickness_web=T)
    # channel_properties is in the engine's (y, z) = (Y, X): I_y = int X^2, I_z = int Y^2
    iso = SectionAnalysis.from_isotropic(E=E, G=G, A=p["A"], J_t=p["J_t"], I_XX=p["I_z"], I_YY=p["I_y"],
                                         rho=rho, X_sc=p["z_sc"], Y_sc=p["y_sc"])
    thin = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(channel(), lam))
    solid = SectionAnalysis.from_solid(SolidSectionAnalysis(
        SectionMesh.from_thin_walled(channel(), lam, elements_along=8, rows_per_ply=2)))
    matrices = SectionAnalysis.from_matrices(thin.stiffness, thin.mass_matrix())
    builders = {"from_isotropic": iso, "from_thin_walled": thin, "from_solid": solid, "from_matrices": matrices}
    out = {"E": E, "G": G, "rho": rho, "closed form": {k: float(v) for k, v in p.items()},
           "builders": {k: summary(v) for k, v in builders.items()}}
    out["closed form"]["G J_t"] = G * p["J_t"]
    out["from_matrices"] = {
        "stiffness equal": float(np.abs(matrices.stiffness - thin.stiffness).max() / np.abs(thin.stiffness).max()),
        "mass matrix equal": float(np.abs(matrices.mass_matrix() - thin.mass_matrix()).max()
                                   / np.abs(thin.mass_matrix()).max()),
        "classical equal": float(np.abs(matrices.classical_stiffness - thin.classical_stiffness).max()
                                 / np.abs(thin.classical_stiffness).max()),
        "geometric terms": matrices.geometric_terms is not None,
        "benscoter": matrices.benscoter_stiffness is not None,
        "thin geometric terms": thin.geometric_terms is not None}
    # shear-centre offset carried by the twist term about the centroid: K55 = G J_t + GA_X Y_sc^2 (X_sc = 0)
    Ysc = thin.shear_centre[1]
    out["twist transfer"] = {"K55": float(thin.stiffness[5, 5]),
                             "G J_t + GA_X Y_sc^2": float(thin.classical_stiffness[3, 3]
                                                          + thin.stiffness[0, 0] * Ysc * Ysc)}
    # the reference axis and the twist
    off = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(channel(offset=OFFSET), lam))
    tw = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(channel(twist=TWIST), lam))
    back_K = axes.to_beamdyn_frame(tw.stiffness, TWIST)
    back_M = axes.to_beamdyn_frame(tw.mass_matrix(), TWIST)
    wrong = axes.to_beamdyn_frame(tw.stiffness, -TWIST)
    out["offset"] = {"offset": list(OFFSET), "shear centre": list(off.shear_centre),
                     "tension centre": list(off.tension_centre), "mass centre": [off.mass["X_m"], off.mass["Y_m"]],
                     "EA": float(off.classical_stiffness[0, 0]),
                     "from_matrices shear centre": list(SectionAnalysis.from_matrices(off.stiffness).shear_centre)}
    scale = np.abs(thin.stiffness).max()
    out["twist"] = {"twist": TWIST,
                    "untwisted K error": float(np.abs(back_K - thin.stiffness).max() / scale),
                    "untwisted M error": float(np.abs(back_M - thin.mass_matrix()).max()
                                               / np.abs(thin.mass_matrix()).max()),
                    "wrong-sign K error": float(np.abs(wrong - thin.stiffness).max() / scale),
                    "twisted EI_XY": float(tw.classical_stiffness[1, 2])}
    # guards
    eng = axes.to_engine(thin.stiffness)
    taper = section_taper(channel(), channel(offset=(0.0, 1e-4)), lam, 1e-3)   # any real taper
    resigned = dataclasses.replace(thin, frame="1d-fem")
    refused = {}
    for name, call in (("with_pretwist", lambda: resigned.with_pretwist(0.1)),
                       ("with_taper", lambda: resigned.with_taper(taper))):
        try:
            call()
            refused[name] = False
        except ValueError as e:
            refused[name] = "frame" in str(e)
    out["guards"] = {"version": list(SECTION_API_VERSION), "frame": thin.frame,
                     "engine round trip": float(np.abs(axes.from_engine(eng) - thin.stiffness).max()),
                     "engine differs": bool(np.abs(eng - thin.stiffness).max() > 0),
                     "refused": refused}
    return out


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("45 section contract")
    b = r["builders"]
    th, iso, so, fm = b["from_thin_walled"], b["from_isotropic"], b["from_solid"], b["from_matrices"]
    for k in ("EA", "EI_XX", "EI_YY"):
        c.close(f"from_thin_walled {k} = from_isotropic", th[k], iso[k], 1e-9, "channel_properties")
        c.close(f"from_solid {k} within 0.1 % of from_thin_walled", so[k], th[k], 1e-3, "thin-walled")
        c.close(f"from_matrices {k} = from_thin_walled", fm[k], th[k], 1e-10, "round trip")
    c.close("from_isotropic G J_t = G sum(b t^3) / 3", iso["GJ_t"], r["closed form"]["G J_t"], 1e-12, "closed form")
    c.close("from_thin_walled G J_t = G sum(b t^3) / 3", th["GJ_t"], r["closed form"]["G J_t"], 1e-9,
            "closed form")
    c.close("from_solid G J_t within 3 % of from_thin_walled", so["GJ_t"], th["GJ_t"], 3e-2, "thin-walled")
    for name, s in (("from_thin_walled", th), ("from_solid", so), ("from_matrices", fm)):
        c.close(f"{name} shear centre Y = closed form", s["shear centre"][1], r["closed form"]["y_sc"], 2e-3,
                "channel_properties")
    c.close("from_isotropic shear centre Y = closed form", iso["shear centre"][1], r["closed form"]["y_sc"], 1e-12,
            "input")
    for name, s in (("from_thin_walled", th), ("from_matrices", fm)):
        for k in ("m", "I_XX", "I_YY", "I_p"):
            c.close(f"{name} mass {k} = from_isotropic", s["mass"][k], iso["mass"][k], 1e-12, "rho x constants")
    c.close("from_solid mass m = rho A", so["mass"]["m"], iso["mass"]["m"], 1e-12, "rho A")
    c.true("from_isotropic kappa G A is not a thin-walled shear stiffness (GA_X off by over 10 %)",
           abs(iso["GA_X"] / th["GA_X"] - 1) > 0.1, "thin-walled", iso["GA_X"] / th["GA_X"])
    fmr = r["from_matrices"]
    c.close("from_matrices: stiffness unchanged", fmr["stiffness equal"], 0.0, 1e-14, "round trip", scale=1.0)
    c.close("from_matrices: mass matrix unchanged", fmr["mass matrix equal"], 0.0, 1e-14, "round trip", scale=1.0)
    c.close("from_matrices: classical stiffness recovered", fmr["classical equal"], 0.0, 1e-10, "round trip",
            scale=1.0)
    c.close("from_matrices: shear centre recovered", fm["shear centre"][1], th["shear centre"][1], 1e-10,
            "round trip")
    c.true("from_matrices carries no second-order or Benscoter data",
           not fmr["geometric terms"] and not fmr["benscoter"] and fmr["thin geometric terms"], "contract")
    tt = r["twist transfer"]
    c.close("twist term about the centroid = G J_t + GA_X Y_sc^2", tt["K55"], tt["G J_t + GA_X Y_sc^2"], 1e-9,
            "shear-centre transfer")
    o = r["offset"]
    for k, i in (("X", 0), ("Y", 1)):
        c.close(f"off-axis: tension centre {k} = offset", o["tension centre"][i], o["offset"][i], 1e-9, "contract",
                scale=1.0)
        c.close(f"off-axis: mass centre {k} = offset", o["mass centre"][i], o["offset"][i], 1e-9, "contract",
                scale=1.0)
    c.close("off-axis: shear centre Y = offset + closed form", o["shear centre"][1],
            o["offset"][1] + th["shear centre"][1], 1e-9, "contract")
    c.close("off-axis: from_matrices finds the same shear centre", o["from_matrices shear centre"][1],
            o["shear centre"][1], 1e-9, "contract")
    c.close("off-axis: EA unchanged", o["EA"], th["EA"], 1e-12, "contract")
    tw = r["twist"]
    c.close("twisted by 20 degrees: to_beamdyn_frame gives the untwisted stiffness", tw["untwisted K error"], 0.0,
            1e-12, "axes", scale=1.0)
    c.close("twisted by 20 degrees: to_beamdyn_frame gives the untwisted mass", tw["untwisted M error"], 0.0, 1e-12,
            "axes", scale=1.0)
    c.true("twisted: the opposite sign does not", tw["wrong-sign K error"] > 1e-2, "axes", tw["wrong-sign K error"])
    g = r["guards"]
    c.true(f"SECTION_API_VERSION is {tuple(g['version'])}, major 3", g["version"][0] == 3, "D10")
    c.true("frame is B", g["frame"] == "B", "contract v3")
    c.close("axes.from_engine(to_engine(K)) = K", g["engine round trip"], 0.0, 0.0, "axes", scale=1.0)
    c.true("the engine frame is a different order", g["engine differs"], "axes")
    for name, ok in g["refused"].items():
        c.true(f"{name} refuses a copy re-signed into a beam code's frame", ok, "contract v3")
    return c


# ----------------------------------------------------------------------------- figures, report
def figures(r):
    b = r["builders"]
    names = list(b)
    terms = ["EA", "EI_XX", "EI_YY", "GJ_t", "GA_X", "GA_Y"]
    fig, ax = plt.subplots(1, 2, figsize=(15, 5), gridspec_kw={"width_ratios": [1.4, 1]})
    x = np.arange(len(terms))
    w = 0.2
    for k, n in enumerate(names):
        ax[0].bar(x + (k - 1.5) * w, [b[n][t] / b["from_thin_walled"][t] for t in terms], w, color=SERIES[k], label=n)
    ax[0].axhline(1.0, color=TEXT_SECONDARY, lw=0.8)
    ax[0].set_xticks(x, terms)
    ax[0].set_ylabel("over from_thin_walled")
    ax[0].set_title("One channel, four builders")
    ax[0].legend(frameon=False, fontsize=8, ncol=2)
    ax[0].set_ylim(0, 5)
    # the channel, its centres, and the off-axis copy
    for geom, off, col, lab in ((channel(), (0, 0), SERIES[0], "on the axis"),
                                (channel(offset=OFFSET), OFFSET, SERIES[1], "off the axis"),
                                (channel(twist=TWIST), (0, 0), SERIES[2], f"twisted {TWIST:g}°")):
        for wl in geom.walls:
            (y0, z0), (y1, z1) = geom.endpoints(wl)
            ax[1].plot([y0, y1], [z0, z1], color=col, lw=2.5, label=lab if wl.wall_id == 1 else None)
    th, o = r["builders"]["from_thin_walled"], r["offset"]
    ax[1].plot(th["shear centre"][1], th["shear centre"][0], "x", color=SERIES[0], ms=9)
    ax[1].plot(o["shear centre"][1], o["shear centre"][0], "x", color=SERIES[1], ms=9)
    ax[1].plot(0, 0, "o", color=TEXT_SECONDARY, ms=5)
    ax[1].text(0.005, -0.012, "reference axis", color=TEXT_SECONDARY, fontsize=8)
    ax[1].set_xlabel("Y [m] (edgewise)")
    ax[1].set_ylabel("X [m] (flapwise)")
    ax[1].set_aspect("equal")
    ax[1].set_title("Frame B: shear centres (x)")
    ax[1].set_xlim(-0.07, 0.14)
    ax[1].legend(frameon=False, fontsize=8, loc="upper left", bbox_to_anchor=(1.0, 1.0))
    fig.tight_layout()
    save(fig, __file__, "section_contract.png")


def report(r):
    print("1. Four builders (classical terms, GA from the 6 x 6, shear centre Y):")
    for n, s in r["builders"].items():
        print(f"   {n:<17s} " + "  ".join(f"{k} {s[k]:.4e}" for k in TERMS) + f"  Y_sc {s['shear centre'][1]:+.6f}"
              f"  m {s['mass']['m']:.4f}")
    print(f"   closed form G J_t {r['closed form']['G J_t']:.4e}, Y_sc {r['closed form']['y_sc']:+.6f}")
    tt = r["twist transfer"]
    print(f"2. K55 about the centroid {tt['K55']:.5e} = G J_t + GA_X Y_sc^2 {tt['G J_t + GA_X Y_sc^2']:.5e}")
    o, tw, g = r["offset"], r["twist"], r["guards"]
    print(f"3. off-axis shear centre {o['shear centre']}, tension centre {o['tension centre']};"
          f" twisted back to untwisted: K {tw['untwisted K error']:.1e}, M {tw['untwisted M error']:.1e}")
    print(f"4. SECTION_API_VERSION {tuple(g['version'])}, frame {g['frame']}, refused {g['refused']}")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reuse", action="store_true", help="read data/results.json instead of solving")
    args = ap.parse_args(argv)
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        r = results()
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1, default=float))
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
