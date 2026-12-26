"""Where the off-diagonal terms of a 6 x 6 come from, and how to separate them.

A section's 6 x 6 stiffness has off-diagonal terms for four different reasons, and a
comparison between codes is only meaningful once they are told apart:

1. **Reference coupling.** The matrix is taken about a point that is not the tension or
   shear centre. Axial force then bends the section (K_N,M = EA e) and shear twists it.
   It changes with the reference point and disappears at the centres.
2. **Geometric coupling.** The axes are not the principal bending axes, so EI_XY is not
   zero. It changes with the axes and disappears in principal axes.
3. **Material coupling.** Off-axis, unbalanced plies couple stretching or bending with
   twisting (extension-twist, bending-twist). It does not disappear under any change of
   point or axes.
4. **Symmetry** decides which terms of each kind can be non-zero: mirror symmetry of the
   geometry removes reference and geometric terms about the symmetry axis, mirror
   symmetry of the layup removes the material terms.

The example takes a section's 6 x 6 about an arbitrary point, moves it to the tension
centre, then turns it to the principal axes, and reads what is left. It does this for an
asymmetric aluminium box, the same box with a bend-twist (CAS-type) carbon layup, and a
three-cell blade section from the geometry kernel with balanced skins and with skins
whose plies are turned 20 degrees off the span.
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
from _shared.plotting import plt, save  # noqa: E402
from anisotropic_section_model import ThinWalledSection  # noqa: E402
from anisotropic_section_model.axes import rotation6  # noqa: E402
from implicit_geometry_kernel import Airfoil, BladeGeometry, Station  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"
TERMS = ["F_X", "F_Y", "N", "M_X", "M_Y", "M_Z"]
SX, SY, N, MX, MY, MZ = range(6)
#: box on the mid-line, B frame: X flapwise (depth), Y edgewise (width)
BOX_B, BOX_H = 0.4, 0.2
REFERENCE = (0.05, -0.12)          # an arbitrary reference point, as a code might report about
THETA = 20.0                       # off-axis angle of the coupled layups
CHORD, LENGTH, PITCH_AXIS, WEBS = 1.0, 6.0, 0.3, (0.18, 0.48)


# ----------------------------------------------------------------------------- algebra
def rho(K):
    """Normalised coupling K_ij / sqrt(K_ii K_jj)."""
    d = np.sqrt(np.diag(K))
    return K / np.outer(d, d)


def principal_angle(K):
    """Angle [deg] that turns the bending block to principal axes: tan 2a = 2 K_XY / (K_XX - K_YY)."""
    return 0.5 * np.degrees(np.arctan2(2 * K[MX, MY], K[MX, MX] - K[MY, MY]))


def rotate(K, angle):
    T = rotation6(angle)
    return T.T @ K @ T


def stages(sec):
    """The 6 x 6 about REFERENCE, about the tension centre, and about the tension centre in principal axes."""
    K0 = sec.timoshenko_stiffness(REFERENCE)
    tc = sec.centroid
    K1 = sec.timoshenko_stiffness(tc)
    a = principal_angle(K1)
    K2 = rotate(K1, a)
    if abs(K2[MX, MY]) > 1e-9 * np.sqrt(K2[MX, MX] * K2[MY, MY]):    # the other sense of the rotation
        a = -a
        K2 = rotate(K1, a)
    sc = sec.shear_centre
    F = np.linalg.inv(sec.timoshenko_stiffness(sc))
    return {"about_reference": K0.tolist(), "about_tension_centre": K1.tolist(), "principal": K2.tolist(),
            "angle": float(a), "tension_centre": list(tc), "shear_centre": list(sc),
            "F_shear_twist_at_sc": [float(F[MZ, SX] / np.sqrt(F[MZ, MZ] * F[SX, SX])),
                                    float(F[MZ, SY] / np.sqrt(F[MZ, MZ] * F[SY, SY]))]}


# ----------------------------------------------------------------------------- sections
def segments(a, b, n, lam, name=""):
    a, b = np.asarray(a, float), np.asarray(b, float)
    p = [a + (b - a) * k / n for k in range(n + 1)]
    return [(p[k], p[k + 1], lam, name) for k in range(n)]


def box(walls, per_wall=8):
    """Box in B with walls {"bottom", "right", "top", "left"}: laminates, each listed from the inside out."""
    b, h = BOX_B, BOX_H
    c = [np.array(p) for p in ((-h / 2, -b / 2), (-h / 2, b / 2), (h / 2, b / 2), (h / 2, -b / 2))]
    return ThinWalledSection.from_segments(
        segments(c[0], c[1], 2 * per_wall, walls["bottom"], "bottom") + segments(c[1], c[2], per_wall, walls["right"], "right")
        + segments(c[2], c[3], 2 * per_wall, walls["top"], "top") + segments(c[3], c[0], per_wall, walls["left"], "left"))


def aluminium_box(lib):
    al = lib.get("Al-6061-T6")
    thin, thick = Laminate.from_angles(al, [0], 2e-3), Laminate.from_angles(al, [0], 4e-3)
    return box({"bottom": thin, "right": thick, "top": thick, "left": thin})


def carbon_box(lib, theta):
    """The same asymmetric box in T300/5208: thick walls 8 plies, thin walls 4, 0.5 mm. Top and bottom
    at +theta and -theta in their own axes (the same fibre direction seen from outside: bend-twist),
    webs balanced. theta = 0 is the uncoupled reference."""
    cf = lib.get("T300/5208")

    def lam(n, angle):
        return Laminate.from_angles(cf, [angle] * n, 0.5e-3)

    def balanced(n):
        return Laminate.from_angles(cf, [45, -45] * (n // 4) + [-45, 45] * (n // 4), 0.5e-3)

    return box({"bottom": lam(4, -theta), "right": balanced(8), "top": lam(8, theta), "left": balanced(4)})


def blade(lib, skin_angle):
    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    skin = ([0, 45, -45, -45, 45, 0] if skin_angle is None else [0] + [skin_angle] * 4 + [0])
    lams = {"skin": Laminate.from_angles(glass, skin, 0.5e-3),
            "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
            "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)}
    airfoil = Airfoil.naca4("2418")
    stations = [Station(0.0, CHORD, airfoil, pitch_axis=PITCH_AXIS), Station(LENGTH, CHORD, airfoil, pitch_axis=PITCH_AXIS)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", lams["skin"].thickness, spar_cap_thickness=lams["cap"].thickness,
                        shear_web_thickness=lams["web"].thickness, web_positions=WEBS, pitch_axis=PITCH_AXIS, trailing_edge="pinch")
    return ThinWalledSection.from_geometry(geo.section_at(0.5 * LENGTH), by_kind(lams))


def solve():
    lib = create_default_library()
    al = aluminium_box(lib)
    out = {"aluminium box": stages(al), "EA": float(al.timoshenko_stiffness(al.centroid)[N, N])}
    for th in (THETA, -THETA, 0.0):
        out[f"carbon box {th:+.0f}"] = stages(carbon_box(lib, th))
    out["blade, balanced skins"] = stages(blade(lib, None))
    out["blade, skins at 20 deg"] = stages(blade(lib, THETA))
    out["blade, skins at -20 deg"] = stages(blade(lib, -THETA))
    # the reference coupling in closed form: the 6 x 6 about the tension centre moved by d
    tc = np.array(al.centroid)
    d = np.array([0.03, -0.07])
    out["moved"] = {"d": d.tolist(), "K": al.timoshenko_stiffness(tuple(tc + d)).tolist()}
    return out


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("13 coupling sources")
    al = r["aluminium box"]
    K0, K1, K2 = (np.array(al[k]) for k in ("about_reference", "about_tension_centre", "principal"))
    c.true(f"aluminium box: axial-bending coupling about the arbitrary point ({rho(K0)[N, MX]:+.3f}, {rho(K0)[N, MY]:+.3f})",
           abs(rho(K0)[N, MX]) > 0.05 and abs(rho(K0)[N, MY]) > 0.05, "reference coupling")
    for j, name in ((MX, "M_X"), (MY, "M_Y")):
        c.close(f"aluminium box: N-{name} coupling about the tension centre", rho(K1)[N, j], 0.0, 1e-9, "definition", scale=1.0)
    c.close("aluminium box: EI_XY in principal axes", rho(K2)[MX, MY], 0.0, 1e-9, "principal axes", scale=1.0)
    c.true(f"aluminium box: EI_XY about the tension centre in the box's axes ({rho(K1)[MX, MY]:+.3f})",
           abs(rho(K1)[MX, MY]) > 0.02, "geometric coupling")
    for i, j, name in ((N, MZ, "extension-twist"), (MX, MZ, "bending-twist M_X"), (MY, MZ, "bending-twist M_Y")):
        c.close(f"aluminium box: no {name} coupling once moved and turned", rho(K2)[i, j], 0.0, 1e-9, "isotropic walls",
                scale=1.0)
    for k, v in enumerate(al["F_shear_twist_at_sc"]):
        c.close(f"aluminium box: shear force {'XY'[k]} at the shear centre gives no twist", v, 0.0, 1e-9, "definition",
                scale=1.0)
    # reference coupling in closed form: K_N,M = EA d about a point d from the tension centre
    Km, d, EA = np.array(r["moved"]["K"]), r["moved"]["d"], r["EA"]
    c.close("aluminium box: |K_N,M_X| about a point moved from the tension centre against EA |d_Y|",
            abs(Km[N, MX]), EA * abs(d[1]), 1e-9, "K' = T^T K T")
    c.close("aluminium box: |K_N,M_Y| about a point moved from the tension centre against EA |d_X|",
            abs(Km[N, MY]), EA * abs(d[0]), 1e-9, "K' = T^T K T")
    # material coupling survives
    p, m, z = (np.array(r[f"carbon box {s}"]["principal"]) for s in ("+20", "-20", "+0"))
    rp, rm, rz = rho(p), rho(m), rho(z)
    big = max(abs(rp[MX, MZ]), abs(rp[MY, MZ]))
    c.true(f"carbon box +20: bending-twist coupling left in principal axes about the tension centre ({big:.3f})",
           big > 0.1, "material coupling")
    for i, j in ((N, MZ), (MX, MZ), (MY, MZ)):
        c.close(f"carbon box: {TERMS[i]}-{TERMS[j]} coupling changes sign with the ply angle",
                rm[i, j], -rp[i, j], 1e-3, "layup mirror; the webs' D16 does not flip", scale=max(abs(rp[i, j]), 1e-3))
        c.close(f"carbon box at 0 deg: no {TERMS[i]}-{TERMS[j]} coupling", rz[i, j], 0.0, 1e-4,
                "only the webs' D16 left", scale=1.0)
    # blade
    bb = rho(np.array(r["blade, balanced skins"]["principal"]))
    bp = rho(np.array(r["blade, skins at 20 deg"]["principal"]))
    bm = rho(np.array(r["blade, skins at -20 deg"]["principal"]))
    for i, j in ((N, MZ), (MX, MZ), (MY, MZ)):
        c.close(f"blade, balanced skins: no {TERMS[i]}-{TERMS[j]} coupling", bb[i, j], 0.0, 1e-5,
                "balanced, symmetric skins; only their D16 left", scale=1.0)
        c.close(f"blade: {TERMS[i]}-{TERMS[j]} coupling changes sign with the skin angle", bm[i, j], -bp[i, j], 1e-3,
                "layup mirror; the webs' D16 does not flip", scale=max(abs(bp[i, j]), 1e-3))
    c.true(f"blade, skins at 20 deg: extension-twist coupling left, the skins winding as one helix ({bp[N, MZ]:+.3f})",
           abs(bp[N, MZ]) > 0.05, "material coupling (CUS-type)")
    return c


# ----------------------------------------------------------------------------- figures
def heat(ax, K, title):
    R = np.abs(rho(np.array(K)))
    np.fill_diagonal(R, np.nan)
    im = ax.imshow(R, cmap="Blues", vmin=0, vmax=0.6)
    for i in range(6):
        for j in range(6):
            if i != j and R[i, j] >= 0.005:
                ax.text(j, i, f"{R[i, j]:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if R[i, j] > 0.35 else "black")
    ax.set_xticks(range(6), TERMS, fontsize=7)
    ax.set_yticks(range(6), TERMS, fontsize=7)
    ax.set_title(title, loc="left", fontsize=9)
    return im


def figures(r):
    rows = [("aluminium box", "Asymmetric aluminium box"), ("carbon box +20", "Same box, carbon, bend-twist layup"),
            ("blade, skins at 20 deg", "Blade section, skins at 20 deg")]
    cols = [("about_reference", "about an arbitrary point"), ("about_tension_centre", "about the tension centre"),
            ("principal", "and in principal axes")]
    fig, axs = plt.subplots(3, 3, figsize=(10.5, 10.5))
    for i, (key, label) in enumerate(rows):
        for j, (stage, sl) in enumerate(cols):
            im = heat(axs[i, j], r[key][stage], f"{label}\n{sl}")
    fig.colorbar(im, ax=axs, shrink=0.5, label="|K_ij| / sqrt(K_ii K_jj)")
    save(fig, __file__, "coupling_stages.png")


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
    for key in ("aluminium box", "carbon box +20", "carbon box +0", "blade, balanced skins", "blade, skins at 20 deg"):
        s = r[key]
        R = rho(np.array(s["principal"]))
        print(f"{key:24s} principal angle {s['angle']:+7.2f} deg; left in principal axes: "
              + ", ".join(f"{TERMS[i]}-{TERMS[j]} {R[i, j]:+.3f}" for i in range(6) for j in range(i + 1, 6)
                          if abs(R[i, j]) > 1e-3))
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
