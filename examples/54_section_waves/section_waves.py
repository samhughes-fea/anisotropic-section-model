"""Waves along a section and the frequency limit of a beam model.

At a frequency ``omega`` the section's spectrum (``SectionSpectrum(omega=)``, R17 section 5)
gains the inertia ``-omega^2 M_rho``. The 12 central solutions of the static section
become the beam's waves (extension, torsion and the two bending pairs), and the decaying
modes slow down until, at a cut-on frequency, one of them stops decaying and travels too:
a section deformation that a beam model without it cannot carry. This example checks:

1. **Cut-on frequencies, exact.** At ``lambda = 0`` the axial motion of an isotropic section
   decouples, so a thick tube's antiplane cut-ons are the roots of
   ``J_n'(k a) Y_n'(k b) - J_n'(k b) Y_n'(k a) = 0``, ``omega = c_s k`` (the
   Pochhammer-Chree waveguide's cut-offs for this family).
2. **Cut-on frequencies, thin ring.** A thin tube's breathing and ovalisation (inextensional
   ``n = 2, 3``) cut-ons against ring theory.
3. **Waves against beam theory.** On a solid rectangle the travelling extension and
   torsion waves match ``omega sqrt(m / EA)`` and ``omega sqrt(rho I_p / GJ)``; the
   bending wave matches Timoshenko's dispersion on the section's own 6 x 6 and mass, to
   0.03 % at 2 % of the first cut-on, drifting to 1.3 % just below it, where the section's
   own deformation (which a Timoshenko beam lacks) joins in.
4. **One more wave past the cut-on.** Four waves travel just below the first cut-on, five
   just above.
5. **Frequency limit of a mode basis.** On the thin tube the beam basis is limited by the
   first ovalisation cut-on (``ModeBasis.frequency_limit``); a solid GBT basis with four
   and eight distortion modes, or a spectral basis, reaches higher. Each basis' own
   cut-ons bound the section's from above, in order.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import jvp, yvp  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mode_basis import solid_mode_basis  # noqa: E402
from anisotropic_section_model.solid.spectrum import SectionSpectrum  # noqa: E402
from anisotropic_section_model.solid.structured import Patch, structured_mesh  # noqa: E402

DATA = HERE / "data" / "results.json"
E_AL, NU, RHO = 70e9, 0.3, 2700.0
ALU = SolidMaterial.isotropic(E_AL, NU, RHO)
C_S = float(np.sqrt(E_AL / (2.0 * (1.0 + NU)) / RHO))
THICK_TUBE = (0.08, 0.10)                         # inner, outer radius [m]
THIN_TUBE = (0.5, 0.02)                           # mean radius, wall [m]
RECT = (0.1, 0.05)                                # width (y), depth (z) [m]
FRACTIONS = (0.02, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.95)
BASES = (("beam", 0), ("solid_gbt", 4), ("solid_gbt", 8), ("spectral", 16))


def annulus(r_in, r_out, n_theta, n_r):
    patch = Patch(lambda u, v: ((r_in + v * (r_out - r_in)) * np.cos(-2 * np.pi * u),
                                (r_in + v * (r_out - r_in)) * np.sin(-2 * np.pi * u)), n_theta, n_r, lambda u, v: (1, 0.0))
    return SolidSectionAnalysis(structured_mesh([patch], {1: ALU}, "Q8"))


def bessel_cut_on(n: int, a: float, b: float) -> float:
    """The lowest antiplane cut-on of order ``n`` of a free annulus [rad/s]."""
    def f(k):
        return jvp(n, k * a) * yvp(n, k * b) - jvp(n, k * b) * yvp(n, k * a)

    ks = np.linspace(1.0, 4.0 * (n + 1) / a, 4000)
    v = f(ks)
    i = int(np.flatnonzero(np.sign(v[:-1]) != np.sign(v[1:]))[0])
    return float(C_S * brentq(f, ks[i], ks[i + 1]))


def timoshenko(om: float, D: float, S: float, m: float, J: float) -> float:
    """The travelling bending wavenumber of a Timoshenko beam: ``(S k^2 - m om^2)
    (D k^2 + S - J om^2) = S^2 k^2``."""
    k2 = np.roots([S * D, S * (S - J * om ** 2) - m * om ** 2 * D - S ** 2, -m * om ** 2 * (S - J * om ** 2)])
    k2 = np.real(k2[np.abs(np.imag(k2)) < 1e-9 * np.abs(k2)])
    return float(np.sqrt(k2[k2 > 0].min()))


def solve():
    a, b = THICK_TUBE
    thick = SectionSpectrum(annulus(a, b, 64, 4)).cut_on_frequencies(30)
    R, h = THIN_TUBE
    thin_an = annulus(R - h / 2, R + h / 2, 64, 2)
    thin = SectionSpectrum(thin_an).cut_on_frequencies(40)

    rect = SolidSectionAnalysis(SectionMesh.rectangle(*RECT, 16, 8, ALU))
    K, mp = rect.stiffness, rect.mass_properties
    Dc = rect.classical_stiffness                  # [eps, kappa_y, kappa_z, phi]
    wc = SectionSpectrum(rect).cut_on_frequencies(2)
    sweep = []
    for f in FRACTIONS:
        spec = SectionSpectrum(rect, n_modes=8, omega=f * wc[0])
        sweep.append(sorted(m.lam.imag for m in spec.modes if m.propagating))
    counts = [sum(m.propagating for m in SectionSpectrum(rect, n_modes=8, omega=s * wc[0]).modes)
              for s in (0.95, 1.05)]

    bases = {}
    for kind, n in BASES:
        mb = solid_mode_basis(thin_an, kind, n)
        bases[f"{kind} {n}"] = {"n": mb.n, "limit": mb.frequency_limit, "cut_on": mb.cut_on.tolist(),
                                "own": mb.basis_cut_on().tolist()}
    return {
        "thick_tube": {"cut_on": thick.tolist(), "bessel": {str(n): bessel_cut_on(n, a, b) for n in (1, 2, 3, 4)}},
        "thin_tube": {"cut_on": thin.tolist()},
        "rectangle": {"cut_on": wc.tolist(), "EA": float(Dc[0, 0]), "GJ": float(Dc[3, 3]), "EI": float(K[2, 2]),
                      "S": float(K[3, 3]), "m": mp["m"], "I_p": mp["I_p"], "I_zz": mp["I_zz"],
                      "fractions": list(FRACTIONS), "waves": sweep, "counts": counts},
        "bases": bases,
    }


def thin_ring(r):
    R, h = THIN_TUBE
    Eps = E_AL / (1.0 - NU ** 2)
    I = h ** 3 / 12.0
    out = {f"ovalisation n={n}": np.sqrt(Eps * I / (RHO * h * R ** 4) * n ** 2 * (n ** 2 - 1) ** 2 / (n ** 2 + 1))
           for n in (2, 3)}
    out["breathing"] = np.sqrt(Eps / (RHO * R ** 2))
    return out


def waves(r):
    """Per fraction of the first cut-on: (omega, extension, torsion, Timoshenko bending, the
    section's waves)."""
    q = r["rectangle"]
    out = []
    for f, w in zip(q["fractions"], q["waves"]):
        om = f * q["cut_on"][0]
        out.append((om, om * np.sqrt(q["m"] / q["EA"]), om * np.sqrt(q["I_p"] / q["GJ"]),
                    timoshenko(om, q["EI"], q["S"], q["m"], q["I_zz"]), np.array(w)))
    return out


def nearest(w, k):
    return float(w[np.argmin(np.abs(w - k))])


def report(r):
    t = r["thick_tube"]
    for n, wb in t["bessel"].items():
        print(f"thick tube, antiplane n={n}: {nearest(np.array(t['cut_on']), wb):.2f} rad/s, Bessel root {wb:.2f}")
    for name, wr in thin_ring(r).items():
        print(f"thin tube, {name}: {nearest(np.array(r['thin_tube']['cut_on']), wr):.2f} rad/s, ring theory {wr:.2f}")
    for om, ext, tor, bend, w in waves(r):
        print(f"omega {om:9.1f}: bending {nearest(w, bend):.5f} 1/m, Timoshenko {bend:.5f}")
    for name, b in r["bases"].items():
        print(f"{name} ({b['n']} fields): frequency limit {b['limit'] / (2 * np.pi):.1f} Hz")


def check(r) -> Checks:
    c = Checks("54 section waves")
    t = r["thick_tube"]
    for n, wb in t["bessel"].items():
        c.close(f"thick tube: antiplane cut-on n={n} [rad/s]", nearest(np.array(t["cut_on"]), wb), wb, 1e-4,
                "Bessel roots of the free annulus")
    for name, wr in thin_ring(r).items():
        c.close(f"thin tube: {name} cut-on [rad/s]", nearest(np.array(r["thin_tube"]["cut_on"]), wr), wr, 5e-3,
                "thin-ring theory, O((h/R)^2)")
    om, ext, tor, bend, w = waves(r)[0]
    c.close("rectangle: extension wave at 2 % of the first cut-on [1/m]", nearest(w, ext), ext, 1e-4,
            "omega sqrt(m / EA)")
    c.close("rectangle: torsion wave at 2 % of the first cut-on [1/m]", nearest(w, tor), tor, 1e-3,
            "omega sqrt(rho I_p / GJ)")
    c.close("rectangle: bending wave at 2 % of the first cut-on [1/m]", nearest(w, bend), bend, 1e-3,
            "Timoshenko, same 6 x 6 and mass")
    for om, ext, tor, bend, w in waves(r):
        if om <= 0.2 * r["rectangle"]["cut_on"][0] * (1 + 1e-9):
            last = (nearest(w, bend), bend)
    c.close("rectangle: bending wave at 20 % of the first cut-on [1/m]", last[0], last[1], 5e-3,
            "Timoshenko, same 6 x 6 and mass")
    below, above = r["rectangle"]["counts"]
    c.true(f"rectangle: waves just below / above the first cut-on ({below} / {above})", (below, above) == (4, 5),
           "a section deformation starts to travel")
    beam = r["bases"]["beam 0"]
    c.close("thin tube: beam basis limited by the first ovalisation cut-on [rad/s]", beam["limit"], beam["cut_on"][0],
            1e-12, "ModeBasis.frequency_limit")
    lim = {k: b["limit"] for k, b in r["bases"].items()}
    # GBT 8 and spectral 16 stop at the same cut-on: equal to the eigensolver's round-off
    richer = (lim["beam 0"] < lim["solid_gbt 4"] < lim["solid_gbt 8"]
              and lim["spectral 16"] >= lim["solid_gbt 8"] * (1.0 - 1e-9))
    c.true("thin tube: richer bases reach higher frequency limits", richer, "beam < GBT 4 < GBT 8 <= spectral 16")
    bound = all(np.all(np.array(b["own"][:k]) >= np.array(b["cut_on"][:k]) * (1 - 1e-8))
                for b in r["bases"].values() for k in [min(len(b["own"]), len(b["cut_on"]))])
    c.true("every basis' cut-ons bound the section's from above, in order", bound, "minimax principle")
    return c


def figures(r):
    q = r["rectangle"]
    wc = q["cut_on"][0]
    fig, ax = plt.subplots(figsize=(6, 4))
    fr = np.array(q["fractions"])
    width = max(len(w) for w in q["waves"])
    K = np.full((fr.size, width), np.nan)
    for i, w in enumerate(q["waves"]):
        K[i, :len(w)] = w
    for j in range(width):
        ax.plot(fr, K[:, j], "o", ms=3, color=SERIES[0], label="section waves" if j == 0 else None)
    om = fr * wc
    ax.plot(fr, [timoshenko(o, q["EI"], q["S"], q["m"], q["I_zz"]) for o in om], color=REFERENCE, ls="--", lw=1,
            label="Timoshenko bending (y)")
    ax.plot(fr, om * np.sqrt(q["m"] / q["EA"]), color=REFERENCE, ls=":", lw=1, label="extension")
    for w in q["cut_on"]:
        ax.axvline(w / wc, color=SERIES[1], lw=0.8)
    ax.set_xlabel("omega / first cut-on frequency")
    ax.set_ylabel("wavenumber Im lambda [1/m]")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "section_waves.png")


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
