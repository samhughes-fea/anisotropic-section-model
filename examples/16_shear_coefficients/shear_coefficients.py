"""Shear coefficients: what kappa means, how it is computed, and what ASM computes.

A Timoshenko beam needs a shear stiffness kappa G A, but a section loaded in shear warps,
so it has no single shear strain or rotation and kappa depends on how they are defined.
The classical definitions give different numbers for the same section, and some depend on
Poisson's ratio in opposite directions. This example takes the solid section
(``SolidSectionAnalysis``) and the thin-walled one (``ThinWalledSection``) through the
cases where the definitions can be told apart:

1. Rectangles from deep (depth = 4 widths) to wide (depth = width / 10), for Poisson's
   ratio from 0 to 0.49. At nu = 0 every rectangle gives 5/6. With nu > 0 the exact
   Saint-Venant flexure stresses pile up at the edges of a wide section (anticlastic
   bending) and kappa falls far below 5/6; Cowper's definition rises instead.
2. A solid circle against the energy of Love's exact flexure solution, computed here by
   quadrature from his stress field, with Cowper's value beside it.
3. A thin tube: the energy value is 1/2 for every nu; Cowper's is 2 (1 + nu) / (4 + 3 nu).
4. Example 03's composite box spar: thin-wall theory against the solid section, which
   carries the Poisson coupling and the in-plane warping in full. They agree in GA and
   E Gamma, so the gap example 03 finds against its shell model is the shell's
   averaged-motion (Cowper-type) definition of the shear strain, not missing physics.

The energy definition is the one every 6 x 6 in the package uses (and BECAS, VABS and
BeamDyn's inputs): 1 / (kappa G A) = (1 / V^2) * integral of tau^2 / G over the section,
with tau the exact flexure stresses.

Figures: kappa against nu for the rectangles; the circle and tube against the definitions;
the box's thin-wall and solid terms side by side.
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
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model import SolidSection, ThinWalledSection  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.structured import Patch, arc_patch, structured_mesh  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

E = 70e9                                   # isotropic sections [Pa]
NUS = [0.0, 0.1, 0.2, 0.3, 0.4, 0.49]      # Poisson's ratios swept
DEPTH_OVER_WIDTH = [4.0, 2.0, 1.0, 0.5, 0.25, 0.1]   # rectangles; the shear force acts along the depth
WIDTH = 0.1                                # rectangle width [m]
R_CIRCLE = 0.05                            # solid circle radius [m]
R_TUBE, T_TUBE = 0.1, 0.002                # thin tube mid-line radius and wall [m]
BOX_W, BOX_H, PLY = 0.5, 0.25, 0.5e-3      # example 03's box spar: mid-line width and depth, ply [m]


# ----------------------------------------------------------------------------- closed forms
def cowper_rectangle(nu):
    return 10 * (1 + nu) / (12 + 11 * nu)


def cowper_circle(nu):
    return 6 * (1 + nu) / (7 + 6 * nu)


def cowper_thin_tube(nu):
    return 2 * (1 + nu) / (4 + 3 * nu)


def love_circle_energy(nu, n=1201):
    """kappa = V^2 / (A * integral of tau^2) from Love's exact flexure stresses of a circle
    (shear force V along z, unit radius and force), by quadrature in polar coordinates."""
    R, V = 1.0, 1.0
    I, A = np.pi * R**4 / 4, np.pi * R**2
    r, th = np.linspace(0.0, R, n), np.linspace(0.0, 2 * np.pi, n)
    rr, tt = np.meshgrid(r, th)
    y, z = rr * np.cos(tt), rr * np.sin(tt)
    txz = (3 + 2 * nu) / (8 * (1 + nu)) * V / I * (R**2 - z**2 - (1 - 2 * nu) / (3 + 2 * nu) * y**2)
    txy = -(1 + 2 * nu) / (4 * (1 + nu)) * V / I * y * z
    energy = np.trapezoid(np.trapezoid((txz**2 + txy**2) * rr, r, axis=1), th)
    return float(V**2 / (A * energy))


# ----------------------------------------------------------------------------- sections
def _kappa(mesh, G, A):
    """Shear coefficient along X (B frame) of a meshed section: K[gamma_X, gamma_X] / (G A)."""
    K = SolidSection(mesh).timoshenko_stiffness()
    return float(K[0, 0] / (G * A))


def rectangles():
    out = {}
    for dw in DEPTH_OVER_WIDTH:
        b, h = WIDTH, WIDTH * dw                    # b along Y (mesh y), h along X (mesh z): shear along h
        n_y, n_z = max(8, int(round(16 / dw))), max(8, int(round(16 * dw)))
        row = []
        for nu in NUS:
            mat = SolidMaterial.isotropic(E, nu)
            row.append(_kappa(SectionMesh.rectangle(b, h, n_y, n_z, mat), mat.G12, b * h))
        out[str(dw)] = row
    return out


def _annulus(r_in, r_out, mat, n_u, n_v):
    def data(u, v):
        return (1, 0.0)

    patches = [arc_patch((0.0, 0.0), r_in, r_out, q * np.pi / 2, (q + 1) * np.pi / 2, n_u, n_v, data) for q in range(4)]
    return structured_mesh(patches, {1: mat}, "Q8")


def circle_and_tube():
    circle, tube = [], []
    for nu in NUS:
        mat = SolidMaterial.isotropic(E, nu)
        # the circle as an annulus with a pin-hole at the centre (1e-4 R): its area and
        # inertia differ from the disc's by 1e-8
        circle.append(_kappa(_annulus(1e-4 * R_CIRCLE, R_CIRCLE, mat, 16, 16), mat.G12, np.pi * R_CIRCLE**2))
        a_tube = np.pi * ((R_TUBE + T_TUBE / 2) ** 2 - (R_TUBE - T_TUBE / 2) ** 2)
        tube.append(_kappa(_annulus(R_TUBE - T_TUBE / 2, R_TUBE + T_TUBE / 2, mat, 24, 2), mat.G12, a_tube))
    return {"circle": circle, "tube": tube, "love": [love_circle_energy(nu) for nu in NUS]}


def _card(lib, name, nu_zero):
    c = lib.get(name)
    if not nu_zero:
        return c
    e = dataclasses.replace(c.elastic, v12=0.0, v13=0.0, v23=0.0, G23=c.elastic.E2 / 2)
    return dataclasses.replace(c, elastic=e)


def box(lib, nu_zero=False):
    """Example 03's box spar: carbon caps [0/0/45/-45/-45/45/0/0], glass webs [45/-45/-45/45],
    0.5 x 0.25 m on the mid-line, as thin walls and as a solid mesh (Q8, a row per ply)."""
    carbon, glass = _card(lib, "T300/5208", nu_zero), _card(lib, "E-glass/epoxy", nu_zero)
    cap_angles, web_angles = [0, 0, 45, -45, -45, 45, 0, 0], [45, -45, -45, 45]
    tc, tw = len(cap_angles) * PLY, len(web_angles) * PLY
    cap = Laminate.from_angles(carbon, cap_angles, PLY, "cap")
    web = Laminate.from_angles(glass, web_angles, PLY, "web")
    # mesh coordinates (x chordwise, y flapwise); B is (X, Y) = (y, x)
    corners = [(-BOX_W / 2, -BOX_H / 2), (BOX_W / 2, -BOX_H / 2), (BOX_W / 2, BOX_H / 2), (-BOX_W / 2, BOX_H / 2)]
    laminates = [cap, web, cap, web]                       # bottom, right, top, left
    segs = []
    for k in range(4):
        a, b = np.array(corners[k]), np.array(corners[(k + 1) % 4])
        for i in range(8):
            p, q = a + (b - a) * i / 8, a + (b - a) * (i + 1) / 8
            segs.append(((p[1], p[0]), (q[1], q[0]), laminates[k], "cap" if k % 2 == 0 else "web"))
    thin = ThinWalledSection.from_segments(segs)

    mats = {1: SolidMaterial.from_material_card(carbon), 2: SolidMaterial.from_material_card(glass)}
    Wo, Ho = BOX_W + tw, BOX_H + tc

    def ply(angles, mid):
        return lambda u, v: (mid, angles[min(int(v * len(angles)), len(angles) - 1)])

    patches = []
    xs = [-Wo / 2, -Wo / 2 + tw, Wo / 2 - tw, Wo / 2]
    for (a, b), cells in zip(zip(xs[:-1], xs[1:]), (4, 40, 4)):          # bottom cap, outer surface first
        patches.append(Patch(lambda u, v, a=a, b=b: (a + u * (b - a), -Ho / 2 + v * tc), cells, 8, ply(cap_angles, 1)))
    xr = xs[::-1]
    for (a, b), cells in zip(zip(xr[:-1], xr[1:]), (4, 40, 4)):          # top cap
        patches.append(Patch(lambda u, v, a=a, b=b: (a + u * (b - a), Ho / 2 - v * tc), cells, 8, ply(cap_angles, 1)))
    patches.append(Patch(lambda u, v: (Wo / 2 - v * tw, -Ho / 2 + tc + u * (Ho - 2 * tc)), 16, 4, ply(web_angles, 2)))
    patches.append(Patch(lambda u, v: (-Wo / 2 + v * tw, Ho / 2 - tc - u * (Ho - 2 * tc)), 16, 4, ply(web_angles, 2)))
    solid = SolidSection(structured_mesh(patches, mats, "Q8"))

    Kt, Ks = thin.timoshenko_stiffness(thin.shear_centre), solid.timoshenko_stiffness(solid.shear_centre)
    return {"thin": {"GA_X": Kt[0, 0], "GA_Y": Kt[1, 1], "GJ": Kt[5, 5], "EGamma": thin.EGamma},
            "solid": {"GA_X": Ks[0, 0], "GA_Y": Ks[1, 1], "GJ": Ks[5, 5], "EGamma": solid.EGamma}}


def shell_box():
    """Example 03's shell values of the same box, when its saved results are present."""
    path = HERE.parent / "03_timoshenko_vlasov_stiffness" / "data" / "results.json"
    if not path.exists():
        return None
    b = json.loads(path.read_text()).get("box", {})
    if "shell_K6" not in b:
        return None
    K = np.array(b["shell_K6"])
    return {"GA_X": K[0, 0], "GA_Y": K[1, 1], "GJ": K[5, 5], "EGamma": b["shell_EGamma"]}


def solve():
    lib = create_default_library()
    return {"nus": NUS, "depth_over_width": DEPTH_OVER_WIDTH, "rectangles": rectangles(),
            "round": circle_and_tube(), "box": box(lib), "box_nu0": box(lib, nu_zero=True)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("16 shear coefficients")
    nus, rect, rnd = r["nus"], r["rectangles"], r["round"]
    for dw, row in rect.items():
        c.close(f"rectangle depth/width {dw}, nu = 0: kappa", row[0], 5 / 6, 1e-3, "5/6 (parabolic shear)")
    c.close("deep rectangle (depth = 4 widths), nu = 0.49: kappa", rect["4.0"][-1], 5 / 6, 2e-3, "5/6")
    i3 = nus.index(0.3)
    c.true(f"wide rectangle (depth = width / 4), nu = 0.3: kappa {rect['0.25'][i3]:.3f} is under 0.75 x 5/6",
           rect["0.25"][i3] < 0.75 * 5 / 6, "anticlastic flexure", rect["0.25"][i3])
    c.true("kappa falls with nu for every rectangle (energy), while Cowper's rises",
           all(np.all(np.diff(row) <= 1e-6) for row in rect.values())
           and cowper_rectangle(0.49) > cowper_rectangle(0.0), "energy against Cowper (1966)")
    for nu, k, kl in zip(nus, rnd["circle"], rnd["love"]):
        c.close(f"solid circle, nu = {nu:g}: kappa", k, kl, 1e-4, "energy of Love's exact flexure stresses")
    c.close("Love's energy at nu = 0 is 6/7", rnd["love"][0], 6 / 7, 1e-5, "closed form")
    for nu, k in zip(nus, rnd["tube"]):
        c.close(f"thin tube r/t = 50, nu = {nu:g}: kappa", k, 0.5, 1e-3, "energy: 1/2 for every nu")
    c.true("thin tube, nu = 0.3: Cowper is 6 % above the energy value",
           abs(cowper_thin_tube(0.3) / rnd["tube"][i3] - 1.061) < 0.002, "Cowper (1966)", cowper_thin_tube(0.3))
    for tag, key in (("", "box"), (", nu = 0", "box_nu0")):
        t, s = r[key]["thin"], r[key]["solid"]
        for k, tol in (("GA_X", 1e-2), ("GA_Y", 1e-2), ("GJ", 1e-2), ("EGamma", 1e-2)):
            c.close(f"example 03 box{tag}: thin-wall {k} against the solid section", t[k], s[k], tol, "solid section")
    return c


# ----------------------------------------------------------------------------- figures
def figure_definitions(r):
    nus = np.array(r["nus"])
    fine = np.linspace(0.0, 0.49, 50)
    fig, axes = plt.subplots(1, 2, figsize=(13, 4.6))
    ax = axes[0]
    for (dw, row), col in zip(r["rectangles"].items(), SERIES):
        ax.plot(nus, row, "o-", color=col, label=f"depth / width {float(dw):g}")
    ax.plot(fine, cowper_rectangle(fine), ls="--", color=REFERENCE, lw=1.2, label="Cowper 10(1+ν)/(12+11ν)")
    ax.axhline(5 / 6, color=REFERENCE, lw=1, ls=":", label="5/6")
    ax.set_xlabel("Poisson's ratio ν")
    ax.set_ylabel("κ = GA_eff / (G A)")
    ax.set_title("Rectangles: 5/6 holds only at ν = 0 or for a deep section", loc="left")
    ax.legend(fontsize=7.5, loc="lower left")
    ax = axes[1]
    rnd = r["round"]
    ax.plot(nus, rnd["circle"], "o", color=SERIES[0], ms=7, label="solid circle, ASM")
    ax.plot(nus, rnd["love"], "-", color=SERIES[0], lw=1, label="solid circle, Love energy")
    ax.plot(fine, cowper_circle(fine), "--", color=SERIES[0], lw=1, label="solid circle, Cowper 6(1+ν)/(7+6ν)")
    ax.axhline(0.9, color=SERIES[0], lw=1, ls=":", label="solid circle, elementary shear 9/10")
    ax.plot(nus, rnd["tube"], "s", color=SERIES[1], ms=7, label="thin tube, ASM")
    ax.axhline(0.5, color=SERIES[1], lw=1, label="thin tube, energy 1/2")
    ax.plot(fine, cowper_thin_tube(fine), "--", color=SERIES[1], lw=1, label="thin tube, Cowper 2(1+ν)/(4+3ν)")
    ax.set_xlabel("Poisson's ratio ν")
    ax.set_ylabel("κ")
    ax.set_title("Energy and Cowper move apart with ν; ASM sits on the energy", loc="left")
    ax.legend(fontsize=7, loc="center right")
    fig.text(0.0, -0.04, "Solid section, Q8. Rectangles 0.1 m wide, shear along the depth. Circle R = 0.05 m; tube "
             "R = 0.1 m, t = 2 mm. Love's value is the complementary energy of his exact flexure stresses, by quadrature.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "shear_coefficient_definitions.png")


def figure_box(r):
    shell = shell_box()
    keys = ["GA_X", "GA_Y", "GJ", "EGamma"]
    labels = ["GA_X (webs)", "GA_Y (caps)", "GJ", "EΓ"]
    s = r["box"]["solid"]
    x = np.arange(len(keys))
    fig, ax = plt.subplots(figsize=(8, 4.2))
    ax.bar(x - 0.2, [100 * (r["box"]["thin"][k] / s[k] - 1) for k in keys], 0.4, color=SERIES[0],
           label="thin-wall against solid")
    if shell:
        ax.bar(x + 0.2, [100 * (shell[k] / s[k] - 1) for k in keys], 0.4, color=SERIES[1],
               label="shell (example 03) against solid")
    ax.axhline(0.0, color=REFERENCE, lw=1)
    ax.set_xticks(x, labels)
    ax.set_ylabel("difference from the solid section [%]")
    ax.set_title("Example 03's box: thin-wall and solid agree; the shell's GA and EΓ sit apart", loc="left")
    ax.legend(fontsize=8)
    fig.text(0.0, -0.05, "The solid section keeps Poisson's ratio and the in-plane warping in full. The shell reads GA "
             "from averaged section motion (a Cowper-type definition) and EΓ from a fitted twist curve.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "box_thin_solid_shell.png")


def report(r):
    print("kappa of rectangles (rows depth/width, columns nu = " + ", ".join(f"{n:g}" for n in r["nus"]) + "):")
    for dw, row in r["rectangles"].items():
        print(f"  {float(dw):>5g}  " + "  ".join(f"{k:.4f}" for k in row))
    rnd = r["round"]
    print("solid circle ASM / Love: " + ", ".join(f"{a:.4f}/{b:.4f}" for a, b in zip(rnd["circle"], rnd["love"])))
    print("thin tube ASM: " + ", ".join(f"{a:.4f}" for a in rnd["tube"]))
    for key in ("box", "box_nu0"):
        t, s = r[key]["thin"], r[key]["solid"]
        print(f"{key}: thin / solid " + ", ".join(f"{k} {t[k] / s[k]:.4f}" for k in t))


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
    figure_definitions(r)
    figure_box(r)
    check(r).report()


if __name__ == "__main__":
    main()
