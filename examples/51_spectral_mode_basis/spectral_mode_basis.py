"""A mode basis cut from the exact spectrum: the beam reproduces the slow end effects.

``solid_mode_basis(analysis, "spectral", n)`` (P2b) builds the fields a general mode-basis
beam carries (contract 3.5, R5 section 3.6) from the section's own exact decaying modes
(``SectionSpectrum``, example 48): the plane-section motions, the Saint-Venant warping, and
the real and imaginary parts of the ``n`` slowest decaying modes and of their ``-lambda``
partners. The beam built on it has the projected equation
``(lambda^2 A + lambda (B - B^T) - C) c = 0``; this example solves it and matches its roots
with the exact spectrum, on the three sections of example 49:

1. **Kept modes are exact.** Every kept ``lambda`` (and ``-lambda``, and conjugates) makes
   the projected pencil singular to round-off: the beam's end effects decay exactly as the
   section's do, which no fixed GBT basis does (example 49).
2. **More modes, more exact roots.** With ``n`` decaying modes kept, the first ``n`` exact
   modes are roots of the beam (to the accuracy of the computed spectrum, 1e-5 or better);
   the solid GBT basis with nothing slaved (``"solid_gbt"``, 4 modes, more fields) is
   0.2 % to 50 % off on the same modes.
3. **The beam stays a beam.** Condensing every other generalised strain gives the section's
   classical stiffness to round-off, as for the ``"beam"`` basis.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "49_gbt_against_spectrum"))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mode_basis import solid_mode_basis  # noqa: E402
from gbt_against_spectrum import sections  # noqa: E402

DATA = HERE / "data" / "results.json"
N_EXACT = 6                  # exact modes compared, slowest first
SPECTRAL_COUNTS = [1, 2, 4, 6]
GBT_MODES = 4


def smin(mb, lam) -> float:
    """``sigma_min / sigma_max`` of the projected pencil at ``lam``: 0 when ``lam`` is a root."""
    A, B, C = mb.projected_coefficients
    s = np.linalg.svd(lam ** 2 * A + lam * (B - B.T) - C, compute_uv=False)
    return float(s[-1] / s[0])


def roots(mb, length: float) -> np.ndarray:
    """The finite roots of the beam's projected equation (dense, generalised eigenproblem).

    Solved for ``mu = lambda * length`` after a diagonal congruence that brings every field
    to unit size: the fields' stiffnesses span many decades, and unscaled the dense solver
    loses most digits of the roots near the twelvefold root at zero."""
    A, B, C = mb.projected_coefficients
    A, Gm = A / length ** 2, (B - B.T) / length
    d = 1.0 / np.sqrt(np.abs(np.diag(A)) + np.abs(np.diag(C)) + 1e-300)
    A, Gm, C = (d[:, None] * X * d[None, :] for X in (A, Gm, C))
    n = mb.n
    Z, I = np.zeros((n, n)), np.eye(n)
    mu = sla.eig(np.block([[Z, I], [C, -Gm]]), np.block([[I, Z], [Z, A]]), right=False)
    return mu[np.isfinite(mu)] / length


ROOT_TOL = 1e-4  # relative distance of a beam root from an exact mode


def condensed_classical(mb) -> np.ndarray:
    n, K = mb.n, mb.stiffness
    fix = [0, 4, 5, 3]
    free = [1, 2, n + 4, n + 5] + [n + j for j in range(6, n)]
    Kff, Kfx = K[np.ix_(free, free)], K[np.ix_(free, fix)]
    return K[np.ix_(fix, fix)] - Kfx.T @ np.linalg.pinv(Kff) @ Kfx


def _c(z):
    return [float(np.real(z)), float(np.imag(z))]


def nearest(lam: np.ndarray, exact) -> list:
    """For each exact eigenvalue, the relative distance to the beam's nearest root."""
    return [float(np.min(np.abs(lam - e)) / abs(e)) for e in exact]


def section_results(an):
    s = SectionSpectrum(an, n_modes=N_EXACT)
    exact = list(s.eigenvalues[:N_EXACT])
    ref = np.asarray(an.classical_stiffness)
    out = {"exact": [_c(e) for e in exact], "labels": [m.label for m in s.modes[:N_EXACT]], "spectral": {}}
    for n in SPECTRAL_COUNTS:
        t0 = time.time()
        mb = solid_mode_basis(an, "spectral", n)
        kept = sorted({lab.lam for lab in mb.labels if lab.lam is not None}, key=abs)
        out["spectral"][str(n)] = {
            "n_fields": mb.n,
            "kept": [_c(k) for k in kept],
            "kept_smin": max(smin(mb, k) for k in kept),
            "exact_smin": [smin(mb, e) for e in exact],
            "nearest": nearest(roots(mb, s.length), exact),
            "classical": float(np.abs(condensed_classical(mb) - ref).max() / np.abs(ref).max()),
            "seconds": time.time() - t0,
        }
    g = solid_mode_basis(an, "solid_gbt", GBT_MODES)
    out["solid_gbt"] = {"n_fields": g.n, "exact_smin": [smin(g, e) for e in exact],
                        "nearest": nearest(roots(g, s.length), exact)}
    return out


def solve():
    out = {}
    for name, (geom, lams) in sections().items():
        an = SolidSectionAnalysis(SectionMesh.from_thin_walled(geom, lams, elements_along=16, rows_per_ply=2))
        out[name] = section_results(an)
    return out


def check(r) -> Checks:
    c = Checks("51 the spectral mode basis")
    for name, v in r.items():
        sp = v["spectral"]
        c.close(f"{name}: kept eigenvalues are roots of the beam (sigma_min, worst of n = 1..6)",
                max(sp[k]["kept_smin"] for k in sp), 0.0, 1e-9, "singular projected pencil", scale=1.0)
        c.close(f"{name}: condensed classical stiffness, spectral basis (worst)",
                max(sp[k]["classical"] for k in sp), 0.0, 1e-9, "SolidSectionAnalysis", scale=1.0)
        c.close(f"{name}: 6 kept modes, the beam's roots against the six slowest exact modes (worst)",
                max(sp["6"]["nearest"]), 0.0, ROOT_TOL, "SectionSpectrum", scale=1.0)
        # A mode both bases hold is found only to the dense solver's round-off near the
        # twelvefold root at zero (about 1e-5 of |lambda| for the I-section's slow
        # warping mode), so "closer" is judged above the 1e-4 root tolerance used above.
        c.true(f"{name}: with 6 kept modes every exact mode is closer than with the solid GBT basis (4 modes), "
               "within the 1e-4 root tolerance, and GBT misses one by over 1 %",
               all(a <= max(b, ROOT_TOL) for a, b in zip(sp["6"]["nearest"], v["solid_gbt"]["nearest"]))
               and max(v["solid_gbt"]["nearest"]) > 1e-2)
    return c


def figures(r):
    fig, axs = plt.subplots(1, len(r), figsize=(13, 4), sharey=True)
    for ax, (name, v) in zip(axs, r.items()):
        x = np.arange(1, N_EXACT + 1)
        for k, n in enumerate(SPECTRAL_COUNTS):
            ax.semilogy(x, np.maximum(v["spectral"][str(n)]["nearest"], 1e-12), marker="o",
                        color=SERIES[k % len(SERIES)], label=f"spectral, {n} kept")
        ax.semilogy(x, np.maximum(v["solid_gbt"]["nearest"], 1e-12), "--", marker="s", color=REFERENCE,
                    label=f"solid GBT, {GBT_MODES} modes")
        ax.set_xlabel("exact mode (slowest first)")
        ax.set_title(name, fontsize=10)
    axs[0].set_ylabel("|λ_beam − λ_exact| / |λ_exact|")
    axs[0].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, __file__, "spectral_mode_basis.png")


def report(r):
    for name, v in r.items():
        print(name)
        print("   exact: " + ", ".join(f"{a:+.3f}{b:+.3f}i ({lab[:3]})" for (a, b), lab in zip(v["exact"], v["labels"])))
        for n, d in v["spectral"].items():
            print(f"   spectral n={n} ({d['n_fields']} fields, {d['seconds']:.1f} s): kept smin {d['kept_smin']:.1e}, "
                  f"classical {d['classical']:.1e}, nearest root " + " ".join(f"{e:.0e}" for e in d["nearest"]))
        g = v["solid_gbt"]
        print(f"   solid GBT {GBT_MODES} ({g['n_fields']} fields): nearest root " + " ".join(f"{e:.0e}" for e in g["nearest"]))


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
