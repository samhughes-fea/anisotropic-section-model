"""Free edges and corners: singular stresses as intensities, not mesh-dependent peaks.

Where plies of different angles meet a free edge, the interlaminar stresses are singular,
``sigma ~ K r^(lambda - 1)``: the finite-element peak at the edge grows without bound as
the mesh is refined. ``solid.corner`` (R18) gives the corner's exponents and angular shapes
from a small eigenproblem around the point, fits each singular mode's intensity ``K`` to the
section's displacements near it, and averages the stress over a distance for a strength
check. This example:

1. **Exponents.** The free edge of Pipes and Pagano's ``[theta/-theta]s`` graphite-epoxy
   laminate at five angles against Wang and Choi (1981), and an isotropic re-entrant corner
   against Williams (1952).
2. **The [45/-45]s coupon under tension.** On three meshes graded toward the edge, the peak
   interlaminar shear at the edge nearly doubles, while ``K`` and the shear averaged over a
   tenth of a ply converge. The singularity is weak (``lambda = 0.974``), so ``K r^(lambda-1)``
   is nearly a constant and a large regular part offsets it: read strength from the
   averaged stress, not from ``K`` alone.
3. **The same coupon cooled by 100 K** (the residual stresses of cure): the same exponent,
   a converging ``K``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
from laminate_constitutive_model.laminate_hygrothermal import HygrothermalProperties, HygrothermalState  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.corner import CornerSector, corner_field, corner_spectrum  # noqa: E402
from anisotropic_section_model.solid.structured import graded, rectangle_patch, structured_mesh  # noqa: E402

DATA = HERE / "data" / "results.json"
PSI = 6894.757
#: Pipes and Pagano's high-modulus graphite-epoxy; expansion 0.2e-6 / 16e-6 per degF along / across
GR_EP = SolidMaterial(20e6 * PSI, 2.1e6 * PSI, 2.1e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI,
                      0.21, 0.21, 0.21, 0.0, HygrothermalProperties(0.36e-6, 28.8e-6, 28.8e-6))
#: Wang and Choi (1981, NASA CR-165412) Table 1: delta = 1 - lambda of [theta/-theta/-theta/theta]
WANG_CHOI = {15: 0.64322e-3, 30: 0.11658e-1, 45: 0.25575e-1, 60: 0.23346e-1, 75: 0.89444e-2}
H, B = 1.0e-3, 8.0e-3                 # ply thickness, half width
MESHES = [(4, 4, 4.0), (8, 8, 16.0), (16, 16, 64.0)]   # cells along the edge band, per ply, grading ratio
FORCE = np.array([1.0e3, 0, 0, 0, 0, 0])               # N = 1 kN on the 16 x 4 mm coupon


def coupon(n_edge: int, n_ply: int, ratio: float):
    """[45/-45]s, 16 x 4 mm, graded toward both free edges and every ply interface."""
    pats = []
    for k, ang in enumerate([45, -45, -45, 45]):
        z0 = -2 * H + k * H
        for y0, y1, tw in [(-B, -B + 2 * H, "start"), (-B + 2 * H, B - 2 * H, None), (B - 2 * H, B, "end")]:
            p = rectangle_patch(y0, z0, y1 - y0, H, n_edge if tw else 6, n_ply, lambda u, v, a=ang: (1, a, 0.0))
            pats.append(graded(p, ratio if tw else 1.0, ratio, tw or "both", "both"))
    mesh = structured_mesh(pats, {1: GR_EP}, "Q8")
    node = int(np.argmin(np.hypot(mesh.nodes[:, 0] - B, mesh.nodes[:, 1] - H)))
    return mesh, node


def interface_profile(a: SolidSectionAnalysis, forces=None, hygro=None):
    """``(distance from the edge, tau_xz)`` along the upper +45/-45 interface, from the
    elements above it (their ``eta = -1`` edge)."""
    mesh = a.mesh
    out = []
    for e, conn in enumerate(mesh.elements):
        p0, p1 = mesh.nodes[conn[0]], mesh.nodes[conn[1]]
        if abs(p0[1] - H) < 1e-12 and abs(p1[1] - H) < 1e-12 and p0[0] > B - 2 * H:
            for xi in np.linspace(-0.9, 0.9, 4):
                s = a.stress_at(e, xi, -1.0, forces=forces, hygrothermal=hygro)
                out.append((B - s.y, s.stress[4]))
    out.sort()
    return out


def williams(two_alpha: float):
    """In-plane roots in (0, 1) of a free-free isotropic wedge: sin(2 a l) = -+ l sin(2 a)."""
    roots = []
    for sign in (1.0, -1.0):
        f = lambda lam: np.sin(two_alpha * lam) + sign * lam * np.sin(two_alpha)  # noqa: E731
        g = np.linspace(0.05, 0.999, 400)
        v = [f(x) for x in g]
        roots += [brentq(f, x0, x1) for x0, x1, f0, f1 in zip(g, g[1:], v, v[1:]) if f0 * f1 < 0]
    return sorted(roots)


def solve() -> dict:
    r: dict = {"exponents": {}, "coupon": [], "thermal": []}
    for th in WANG_CHOI:
        secs = [CornerSector.from_material(np.pi / 2, np.pi, GR_EP, th, 0.0),
                CornerSector.from_material(np.pi, 1.5 * np.pi, GR_EP, -th, 0.0)]
        r["exponents"][str(th)] = 1.0 - corner_spectrum(secs).singular_modes[0].lam.real
    iso = SolidMaterial.isotropic(70e9, 0.3)
    r["re_entrant"] = sorted(m.lam.real for m in
                             corner_spectrum([CornerSector.from_material(0.0, 1.5 * np.pi, iso)]).singular_modes)
    r["williams"] = williams(1.5 * np.pi) + [2.0 / 3.0]
    for n in MESHES:
        mesh, node = coupon(*n)
        a = SolidSectionAnalysis(mesh)
        cf = corner_field(a, node, FORCE, radius=0.3 * H)
        prof = interface_profile(a, forces=FORCE)
        av = cf.averaged_stress(0.1 * H, np.pi)
        r["coupon"].append({"elements": len(mesh.elements), "lam": cf.modes[0].lam.real,
                            "K": cf.intensities[0].real, "residual": cf.residual,
                            "peak": max(abs(t) for _, t in prof), "tau_avg": av.stress[4],
                            "szz_avg": av.stress[2], "profile": prof,
                            "shape_xz": cf.modes[0].stress(np.pi)[0][4].real,
                            "regular_xz": av.stress[4] - av.singular[4]})
        hy = a.hygrothermal(HygrothermalState(delta_temperature=-100.0))
        cft = corner_field(a, node, hygrothermal=hy, radius=0.3 * H)
        avt = cft.averaged_stress(0.1 * H, np.pi)
        r["thermal"].append({"K": cft.intensities[0].real, "residual": cft.residual, "tau_avg": avt.stress[4],
                             "peak": max(abs(t) for _, t in interface_profile(a, hygro=hy))})
    return r


def report(r: dict) -> None:
    print("Free-edge exponent delta = 1 - lambda, [theta/-theta]s graphite-epoxy:")
    for th, d in r["exponents"].items():
        print(f"  {th:>3} deg: {d:.6f}   Wang and Choi {WANG_CHOI[int(th)]:.6f}")
    print("\n[45/-45]s coupon, N = 1 kN:")
    print("  elements   K [Pa m^(1-lambda)]   peak |tau_xz| [MPa]   tau_xz over 0.1 ply [MPa]   residual")
    for c in r["coupon"]:
        print(f"  {c['elements']:8d}   {c['K']:20.5g}   {c['peak'] / 1e6:18.3f}   {c['tau_avg'] / 1e6:24.3f}"
              f"   {c['residual']:.1e}")
    print("\nCooled by 100 K:")
    for c in r["thermal"]:
        print(f"  K {c['K']:12.5g}   peak {c['peak'] / 1e6:8.2f} MPa   averaged {c['tau_avg'] / 1e6:8.2f} MPa")


def figures(r: dict) -> None:
    fig, ax = plt.subplots(figsize=(6.4, 4.2))
    for c, col in zip(r["coupon"], SERIES):
        d, t = np.array(c["profile"]).T
        ax.loglog(d / H, np.abs(t) / 1e6, color=col, marker="o", ms=2.5, lw=1,
                  label=f"{c['elements']} elements: peak {c['peak'] / 1e6:.1f} MPa")
    c = r["coupon"][-1]
    d = np.logspace(-5, -0.5, 50) * H
    ax.loglog(d / H, np.abs(c["K"] * d ** (c["lam"] - 1.0) * c["shape_xz"] + c["regular_xz"]) / 1e6,
              color=REFERENCE, ls="--", label=f"K r^(λ−1) + regular part, λ = {c['lam']:.4f}")
    ax.set_xlabel("distance from the free edge / ply thickness")
    ax.set_ylabel("|τ_xz| on the +45/−45 interface [MPa]")
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, __file__, "free_edges.png")


def check(r: dict) -> Checks:
    c = Checks("56 free edges")
    for th, d in r["exponents"].items():
        c.close(f"delta, [{th}/-{th}]s", d, WANG_CHOI[int(th)], 3e-4, ref="Wang and Choi 1981")
    for k, (lam, ref) in enumerate(zip(r["re_entrant"], sorted(r["williams"]))):
        c.close(f"re-entrant 270 deg corner, root {k + 1}", lam, ref, 1e-6, ref="Williams 1952")
    K = [m["K"] for m in r["coupon"]]
    c.close("K, two finest meshes", K[2], K[1], 5e-3, ref="convergence")
    c.close("tau_xz averaged over 0.1 ply, two finest meshes", r["coupon"][2]["tau_avg"],
            r["coupon"][1]["tau_avg"], 5e-3, ref="convergence")
    peaks = [m["peak"] for m in r["coupon"]]
    c.true("peak tau_xz at the edge keeps growing (x1.2 per refinement)",
           peaks[2] > 1.2 * peaks[1] and peaks[1] > 1.2 * peaks[0], ref="singular field", value=peaks[2] / peaks[0])
    c.close("coupon's fitted exponent", 1 - r["coupon"][2]["lam"], WANG_CHOI[45], 3e-4, ref="Wang and Choi 1981")
    Kt = [m["K"] for m in r["thermal"]]
    c.close("thermal K, two finest meshes", Kt[2], Kt[1], 5e-3, ref="convergence")
    c.true("fit residual below 1e-3 on the finer meshes",
           all(m["residual"] < 1e-3 for m in r["coupon"][1:] + r["thermal"][1:]), ref="fit")
    return c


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
