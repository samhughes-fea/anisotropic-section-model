"""GBT and Benscoter against the exact spectrum: how many modes a section needs.

A beam theory's restrained modes decay along the beam at rates of their own: the
exponential solutions of its section matrices. ``gbt_decay_rates`` and
``benscoter_decay_rates`` compute them from the GBT and Benscoter section stiffnesses;
``SectionSpectrum.compare`` matches them with the exact decaying spectrum of the same
section on its 2D mesh (example 48). This replaces mode counts chosen by hand with a
measured error for every slow end effect:

1. **An aluminium I-section.** Benscoter (Vlasov) gives the slowest mode, restrained
   torsion, to 1e-4; the flange end effects behind it need GBT's distortional modes.
2. **An aluminium box** (0.4 x 0.2 m, 2 mm walls). Its slowest mode is distortion, which
   Benscoter does not have: Benscoter's restrained torsion decays at 7.1 1/m, and the
   exact spectrum has no mode there. The 2D GBT with two modes has the distortion to 0.2 %,
   the thin-walled GBT to 2.7 %.
3. **A carbon [45/-45]s box** of the same shape: the same counts with coupled walls.

For each section the example finds the fewest GBT modes that bring every exact mode
slower than a cut-off within 2 %.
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
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import (SectionMesh, SectionSpectrum, SolidSectionAnalysis,  # noqa: E402
                                             benscoter_decay_rates, gbt_decay_rates)
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes  # noqa: E402
from anisotropic_section_model.thin_walled import (MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis,  # noqa: E402
                                                   WallLaminate)
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"
N_EXACT = 6                 # exact modes compared, slowest first
MODE_COUNTS = [0, 1, 2, 3, 4, 6]
TOL = 0.02                  # "captured": decay rate within 2 %


def i_section(b=0.1, h=0.2):
    pts = {1: (-b / 2, -h / 2), 2: (0.0, -h / 2), 3: (b / 2, -h / 2), 4: (-b / 2, h / 2), 5: (0.0, h / 2),
           6: (b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 4, 5, 1), MidlineWall(4, 5, 6, 1),
             MidlineWall(5, 2, 5, 1)]
    return MidlineGeometry(pts, walls)


def box(b=0.4, h=0.2):
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    return MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])


def sections():
    lib = create_default_library()
    al = WallLaminate.from_laminate(Laminate.from_angles(lib.get("Al-6061-T6"), [0], 2e-3))
    cf = WallLaminate.from_laminate(Laminate.from_angles(lib.get("T300/5208"), [45, -45, -45, 45], 0.5e-3))
    return {"Al I-section 0.1 x 0.2": (i_section(), {1: al}),
            "Al box 0.4 x 0.2": (box(), {1: al}),
            "carbon [45/-45]s box 0.4 x 0.2": (box(), {1: cf})}


def _c(z):
    return [float(np.real(z)), float(np.imag(z))]


def section_results(geom, lams):
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(geom, lams, elements_along=16, rows_per_ply=2))
    s = SectionSpectrum(an, n_modes=N_EXACT)
    thin = ThinWalledSectionAnalysis(geom, lams)
    solid_modes, thin_modes = SolidCrossSectionModes(an), CrossSectionModes(thin)
    L = s.length
    out = {"exact": [_c(m.lam) for m in s.modes], "labels": [m.label for m in s.modes], "solid GBT": {},
           "thin GBT": {}}
    for name, cm in (("solid GBT", solid_modes), ("thin GBT", thin_modes)):
        for m in MODE_COUNTS:
            if m > cm.n_modes:
                continue
            cmp = s.compare(gbt_decay_rates(cm.stiffness(m), m, L))
            out[name][str(m)] = [c[2] for c in cmp]
    for name, K in (("Benscoter solid", an.benscoter_stiffness), ("Benscoter thin", thin.benscoter_stiffness)):
        rates = benscoter_decay_rates(K, L)
        out[name] = {"rate": _c(rates[0]), "errors": [c[2] for c in s.compare(rates)],
                     "nearest exact": float(np.min(np.abs(s.eigenvalues - rates[0])) / abs(rates[0]))}
    return out


def needed(errors_by_m, n=N_EXACT, tol=TOL):
    """Fewest modes with every one of the first ``n`` exact modes within ``tol``, or None."""
    for m in sorted(errors_by_m, key=int):
        if all(e <= tol for e in errors_by_m[m][:n]):
            return int(m)
    return None


def solve():
    return {name: section_results(g, lams) for name, (g, lams) in sections().items()}


def check(r) -> Checks:
    c = Checks("49 GBT and Benscoter against the exact spectrum")
    I, A, C = r["Al I-section 0.1 x 0.2"], r["Al box 0.4 x 0.2"], r["carbon [45/-45]s box 0.4 x 0.2"]
    c.close("I-section: Benscoter (2D) slowest mode against exact", I["Benscoter solid"]["errors"][0], 0.0, 1e-3,
            "SectionSpectrum", scale=1.0)
    c.close("I-section: Benscoter (thin-walled) slowest mode against exact", I["Benscoter thin"]["errors"][0], 0.0,
            5e-3, "SectionSpectrum", scale=1.0)
    c.true("I-section: GBT without distortional modes misses the flange end effects (> 50 %)",
           I["solid GBT"]["0"][1] > 0.5)
    c.close("I-section: 2D GBT, 4 modes, first three exact modes", max(I["solid GBT"]["4"][:3]), 0.0, 5e-3,
            "SectionSpectrum", scale=1.0)
    c.true("Al box: Benscoter's rate has no exact mode within 20 %", A["Benscoter solid"]["nearest exact"] > 0.2,
           "distortion carries the torsional warping")
    c.close("Al box: 2D GBT, 2 modes, distortion pair", A["solid GBT"]["2"][0], 0.0, 5e-3, "SectionSpectrum",
            scale=1.0)
    c.close("Al box: thin-walled GBT, 2 modes, distortion pair", A["thin GBT"]["2"][0], 0.0, 5e-2,
            "SectionSpectrum (Kirchhoff walls)", scale=1.0)
    c.true("Al box: GBT without distortional modes has no distortion (> 100 %)", A["solid GBT"]["0"][0] > 1.0)
    c.close("carbon box: 2D GBT, 2 modes, distortion pair", C["solid GBT"]["2"][0], 0.0, 1e-2, "SectionSpectrum",
            scale=1.0)
    for name, v in r.items():
        c.true(f"{name}: the 2D GBT needs no more modes than the thin-walled one for 2 % on the slowest two",
               (needed(v["solid GBT"], 2) or 99) <= (needed(v["thin GBT"], 2) or 99))
    return c


def figures(r):
    fig, axs = plt.subplots(1, len(r), figsize=(13, 4), sharey=True)
    for ax, (name, v) in zip(axs, r.items()):
        for k, (key, colour) in enumerate((("solid GBT", SERIES[0]), ("thin GBT", SERIES[1]))):
            ms = sorted(v[key], key=int)
            for j, ls in ((0, "-"), (2, "--")):
                ax.plot([int(m) for m in ms], [max(v[key][m][j], 1e-6) for m in ms], ls, marker="o", color=colour,
                        label=f"{key}, exact mode {j + 1}")
        ax.axhline(TOL, color=REFERENCE, lw=0.8, ls=":")
        ax.set_yscale("log")
        ax.set_xlabel("GBT cross-section modes")
        ax.set_title(name, fontsize=10)
    axs[0].set_ylabel("|λ_GBT − λ_exact| / |λ_exact|")
    axs[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, __file__, "gbt_against_spectrum.png")


def report(r):
    for name, v in r.items():
        print(name)
        print("   exact: " + ", ".join(f"{a:+.3f}{b:+.3f}i ({lab[:3]})" for (a, b), lab in zip(v["exact"], v["labels"])))
        for key in ("Benscoter solid", "Benscoter thin"):
            b = v[key]
            print(f"   {key}: rate {b['rate'][0]:+.4f}, nearest exact {100 * b['nearest exact']:.1f} % away")
        for key in ("solid GBT", "thin GBT"):
            for m, e in sorted(v[key].items(), key=lambda t: int(t[0])):
                print(f"   {key} m={m}: " + "  ".join(f"{100 * x:7.2f}%" for x in e))
            print(f"   {key}: modes for {100 * TOL:g} % on all {N_EXACT}: {needed(v[key])}")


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
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
