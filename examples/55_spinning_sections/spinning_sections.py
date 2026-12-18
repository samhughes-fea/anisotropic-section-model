"""The spectrum of a spinning, prestressed section: whirl and a Campbell diagram.

A section in a frame spinning at ``Omega`` about an axis ``a`` carries, besides its
centrifugal prestress, the spin softening ``Omega^2 M (a a^T - I)`` and the Coriolis term
``2 Omega M [a x]`` (``SectionSpectrum(spin=, prestress=)``, R17 section 3.8). The
Coriolis term splits each pair of equal cut-ons into a backward and a forward whirl. This
example checks:

1. **Campbell diagram of a spinning thin ring.** A thin aluminium tube (``R/h = 25``)
   spinning about its own axis with its centrifugal hoop stress: the backward and forward
   whirl cut-ons of ovalisation ``n = 2, 3`` against the inextensional ring's
   rotating-frame frequencies, over ``Omega`` up to 150 rad/s.
2. **Bryan's split.** Half the gap between the forward and backward whirl is
   ``2 n Omega / (n^2 + 1)``.
3. **Rigid whirl.** A rigid translation normal to the spin axis whirls at ``omega = Omega``.
4. **Tension-stiffened bending.** On a rectangle under an axial force ``N`` (the prestress
   alone, no spin) the travelling bending waves solve ``EI k^4 + N k^2 = m omega^2``.
5. **Reversing the spin reverses the waves.** The Coriolis term breaks the ``+-lambda``
   pairing of the static spectrum; the spectrum at ``-Omega`` is the spectrum at ``Omega``
   with ``lambda -> -lambda``.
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
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.section_loads import SectionLoads  # noqa: E402
from anisotropic_section_model.solid.spectrum import SectionSpectrum  # noqa: E402
from anisotropic_section_model.solid.structured import Patch, structured_mesh  # noqa: E402

DATA = HERE / "data" / "results.json"
E_AL, NU, RHO = 70e9, 0.3, 2700.0
ALU = SolidMaterial.isotropic(E_AL, NU, RHO)
R, H = 0.5, 0.02                                  # thin tube: mean radius, wall [m]
AXIS = (1.0, 0.0, 0.0)                            # the beam axis of the engine frame
SPINS = (0.0, 25.0, 50.0, 75.0, 100.0, 125.0, 150.0)
TENSION, FREQ = 1e6, 2.0 * np.pi * 20.0           # axial force [N], frequency [rad/s]


def thin_tube():
    patch = Patch(lambda u, v: ((R - H / 2 + v * H) * np.cos(-2 * np.pi * u),
                                (R - H / 2 + v * H) * np.sin(-2 * np.pi * u)), 64, 2, lambda u, v: (1, 0.0))
    return SolidSectionAnalysis(structured_mesh([patch], {1: ALU}, "Q8"))


def hoop_per_omega2(an):
    """The centrifugal stresses of a spin about ``AXIS`` per ``Omega^2`` (P4 loads, R15)."""
    return np.array([row[3] for row in SectionLoads(an).response(SectionLoad.centrifugal(an.mesh, 1.0, AXIS)).stresses])


def axial_stresses(an, force):
    """Saint-Venant stresses of an axial force ``force``, per point."""
    sol = an._solution
    return np.array([p.C @ np.real(an._phi(p, sol["P0"], sol["W0"], sol["W1"]))[:, 0] for p in an._points]) * force


def solve():
    tube = thin_tube()
    hoop = hoop_per_omega2(tube)
    campbell = []
    for om in SPINS:
        spin = (om, AXIS) if om else None
        w = SectionSpectrum(tube, spin=spin, prestress=om ** 2 * hoop if om else None).cut_on_frequencies(8)
        whirl = np.abs(w - om) <= 0.05 * om                          # the rigid whirl pair at omega = Omega
        campbell.append(w[~whirl].tolist()[:4])
    rigid = SectionSpectrum(tube, spin=(5.0, AXIS), prestress=25.0 * hoop).cut_on_frequencies(2).tolist()

    rect = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.05, 16, 8, ALU))
    spec = SectionSpectrum(rect, n_modes=8, omega=FREQ, prestress=axial_stresses(rect, TENSION))
    waves = sorted(m.lam.imag for m in spec.modes if m.propagating)
    free = sorted(m.lam.imag for m in SectionSpectrum(rect, n_modes=8, omega=FREQ).modes if m.propagating)

    rhoop = hoop_per_omega2(rect)
    om, spin = 2.0 * np.pi * 400.0, 300.0
    pos = SectionSpectrum(rect, n_modes=6, omega=om, spin=(spin, AXIS), prestress=spin ** 2 * rhoop)
    neg = SectionSpectrum(rect, n_modes=6, omega=om, spin=(-spin, AXIS), prestress=spin ** 2 * rhoop)
    ln = neg.all_eigenvalues
    pairing = max(float(np.min(np.abs(ln + m.lam)) / abs(m.lam)) for m in pos.modes)
    return {
        "spins": list(SPINS), "campbell": campbell, "rigid": rigid,
        "rectangle": {"m": rect.mass_properties["m"], "EI": [float(rect.classical_stiffness[i, i]) for i in (1, 2)],
                      "waves": waves, "free": free},
        "pairing": pairing,
    }


def ring_theory(n, w0, om):
    """Rotating-frame cut-ons of an inextensional thin ring spinning at ``om`` with its hoop
    tension ``rho A Omega^2 R^2`` (Ritz on ``u_r = cos n theta``): backward, forward."""
    b = 2.0 * n * om / (n ** 2 + 1)
    root = np.sqrt(b ** 2 + w0 ** 2 + om ** 2 * ((n ** 2 - 1) ** 2 - (n ** 2 + 1)) / (n ** 2 + 1))
    return root - b, root + b


def tension_wave(EI, m):
    return float(np.sqrt((-TENSION + np.sqrt(TENSION ** 2 + 4 * EI * m * FREQ ** 2)) / (2 * EI)))


def theory(r):
    """Per spin: (backward n=2, forward n=2, backward n=3, forward n=3)."""
    w0 = r["campbell"][0]
    return [sum((list(ring_theory(n, w0[2 * j], om)) for j, n in enumerate((2, 3))), []) for om in r["spins"]]


def nearest(w, k):
    w = np.asarray(w)
    return float(w[np.argmin(np.abs(w - k))])


def report(r):
    for om, w, t in zip(r["spins"], r["campbell"], theory(r)):
        print(f"Omega {om:5.0f} rad/s: " + ", ".join(f"{a:7.2f} ({b:7.2f})" for a, b in zip(w, t)))
    print(f"rigid whirl at Omega = 5 rad/s: {r['rigid']}")
    q = r["rectangle"]
    for EI in q["EI"]:
        print(f"bending wave under tension: {nearest(q['waves'], tension_wave(EI, q['m'])):.5f} 1/m, "
              f"theory {tension_wave(EI, q['m']):.5f}")
    print(f"spectrum at -Omega against lambda -> -lambda: {r['pairing']:.1e}")


def check(r) -> Checks:
    c = Checks("55 spinning sections")
    worst = max(abs(a / b - 1.0) for w, t in zip(r["campbell"], theory(r)) for a, b in zip(w, t))
    c.close("thin ring: whirl cut-ons n = 2, 3 against ring theory, worst over the sweep", 1.0 + worst, 1.0, 3e-3,
            "inextensional ring in the rotating frame")
    bryan = max(abs((w[2 * j + 1] - w[2 * j]) / 2 / (2 * n * om / (n ** 2 + 1)) - 1.0)
                for om, w in zip(r["spins"], r["campbell"]) if om for j, n in enumerate((2, 3)))
    c.close("thin ring: Bryan's split 2 n Omega / (n^2 + 1), worst over the sweep", 1.0 + bryan, 1.0, 5e-3,
            "Bryan (1890)")
    c.close("thin ring: rigid whirl at Omega = 5 rad/s [rad/s]", float(np.mean(r["rigid"])), 5.0, 1e-2,
            "a Jordan pair at omega = Omega")
    q = r["rectangle"]
    for i, EI in zip("yz", q["EI"]):
        k = tension_wave(EI, q["m"])
        c.close(f"rectangle under 1 MN: bending wave about {i} [1/m]", nearest(q["waves"], k), k, 1e-3,
                "EI k^4 + N k^2 = m omega^2")
    c.true("rectangle: tension shortens the bending waves",
           all(nearest(q["waves"], tension_wave(EI, q["m"])) < nearest(q["free"], np.sqrt(FREQ * np.sqrt(q["m"] / EI)))
               for EI in q["EI"]), "compared with the unstressed section")
    c.true(f"Coriolis: spectrum at -Omega is lambda -> -lambda ({r['pairing']:.1e})", r["pairing"] <= 1e-6,
           "Q_Omega(lambda)^T = Q_-Omega(-lambda)")
    return c


def figures(r):
    om = np.array(r["spins"])
    W = np.array(r["campbell"])
    T = np.array(theory(r))
    fig, ax = plt.subplots(figsize=(6, 4))
    for j, (lab, ls) in enumerate((("n = 2", "-"), ("n = 2", "-"), ("n = 3", "-"), ("n = 3", "-"))):
        ax.plot(om, W[:, j], "o", ms=4, color=SERIES[j // 2], label=f"section, {lab}" if j % 2 == 0 else None)
        ax.plot(om, T[:, j], color=REFERENCE, ls="--", lw=1, label="inextensional ring" if j == 0 else None)
    ax.plot(om, om, color=SERIES[2], lw=1, label="rigid whirl, omega = Omega")
    ax.set_xlabel("spin rate Omega [rad/s]")
    ax.set_ylabel("cut-on frequency in the rotating frame [rad/s]")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "campbell.png")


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
