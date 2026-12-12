"""End zones along a tapered beam: the tapered spectrum at leading and first order.

A tapered section has no ``e^{lambda x}`` solutions. ``SectionSpectrum`` of a tapered
analysis gives the frozen station's decaying modes with ``lam_rate = d lambda / dx``
(leading-order WKB, R13 section 6c) and the first order in the taper, ``lam_shift`` (fibre
tilt and drift) and ``transport`` (the amplitude's ``a'/a``), so that a mode runs as
``phi(x) exp(int local_rate dx)`` (R13 section 6d). This example solves a tapered carbon
block along the span as a 3D body, with no WKB in it (a Kantorovich model on the station
meshes moved to each of 240 nodes over 0.8 m), starts its slowest end mode at ``x = 0``,
and reads the mode's amplitude along the span:

1. **The first order is what matters.** The leading order (``lambda`` of each station)
   misses the body's local decay rate by 0.15 to 0.64 per metre; the first order brings it
   within 0.0004 to 0.015, 40 to 400 times closer.
2. **What is left is of second order.** Halving the taper divides the first-order error by
   5 to 8; the leading order's only by two.
3. **The amplitude follows.** Over 0.22 m (under two decay lengths) the leading order's
   amplitude is 3 to 13 % off; the first order's 0.004 to 0.3 %.

For this block almost all of the first order is the transport (the amplitude growing as
the section narrows); the fibre tilt and the drift shift ``lambda`` little.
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
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SectionSpectrum, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mode_basis import _eigenvector  # noqa: E402

DATA = HERE / "data" / "results.json"
CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
SCALES = [1.0, 0.5, 0.25]          # taper r' = s (0.15 y, -0.3 z): the width and the depth shrink
LENGTH, N_EL = 0.8, 240
STATIONS = np.round(np.arange(0.02, 0.241, 0.02), 3)


def block():
    return SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON, theta=30.0)


def taper(mesh, s):
    return s * np.column_stack([0.15 * mesh.nodes[:, 0], -0.3 * mesh.nodes[:, 1]])


def moved(mesh, V, x):
    return dataclasses.replace(mesh, nodes=mesh.nodes + x * V)


def body(mesh, V, phi0):
    """The tapered prism ``r = xi + x V`` solved along ``x`` (linear in ``x``, two Gauss
    points, operators of the station meshes moved to each node), ``g(0) = phi0``,
    ``g(LENGTH) = 0``."""
    xs = np.linspace(0.0, LENGTH, N_EL + 1)
    ops = []
    for x in xs:
        m = SolidSectionAnalysis(moved(mesh, V, x), taper_rates=V)._matrices
        ops.append((m["E"], m["Cx"], m["Mx"]))
    n = ops[0][0].shape[0]
    grid = [[None] * (N_EL + 1) for _ in range(N_EL + 1)]
    g = 0.5 / np.sqrt(3.0)
    for e in range(N_EL):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - g, 0.5 + g):
            E, C, M = ((1 - s) * a + s * b for a, b in zip(ops[e], ops[e + 1]))
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                for b in range(2):
                    k = 0.5 * h * (N[a] * N[b] * E + N[a] * dN[b] * C + dN[a] * N[b] * C.T + dN[a] * dN[b] * M)
                    grid[e + a][e + b] = k if grid[e + a][e + b] is None else grid[e + a][e + b] + k
    K = sp.bmat(grid, format="csr")
    fixed = np.r_[np.arange(n), np.arange(N_EL * n, (N_EL + 1) * n)]
    free = np.setdiff1d(np.arange((N_EL + 1) * n), fixed)
    u = np.zeros((N_EL + 1) * n, complex)
    u[:n] = phi0
    u[free] = spla.spsolve(K[free][:, free].tocsc().astype(complex), -(K[free][:, fixed] @ u[fixed]))
    return xs, u.reshape(N_EL + 1, n)


def station(mesh, V, x, lam_guess, xs, U):
    """The station's slowest mode and its amplitude in the solved body at ``x`` (the
    station's biorthogonality, left state ``(G psi + lambda M psi, psi)``, ``phi`` normalised
    by ``int g . g dA = 1`` as ``transport`` assumes)."""
    spec = SectionSpectrum(SolidSectionAnalysis(moved(mesh, V, x), taper_rates=V), n_modes=2)
    mode = min(spec.modes, key=lambda m: abs(m.lam - lam_guess))
    lam = mode.lam
    _, G, M = spec._ops
    G0, M0 = G * spec.length, M * spec.length ** 2
    st = spec.analysis
    A = st.T.T @ st._mass_matrix @ st.T
    phi = _eigenvector(spec, lam)
    phi = phi / np.sqrt(phi @ (A @ phi))
    psi = _eigenvector(spec, -lam)
    k = int(np.argmin(abs(xs - x)))
    gp = (U[k + 1] - U[k - 1]) / (xs[k + 1] - xs[k - 1])
    wl = G0 @ psi + lam * (M0 @ psi)
    a = (wl @ U[k] + psi @ (M0 @ gp)) / (wl @ phi + lam * (psi @ (M0 @ phi)))
    return mode, a


def solve():
    mesh = block()
    out = {}
    for s in SCALES:
        V = taper(mesh, s)
        spec0 = SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=V), n_modes=2)
        lam0 = spec0.modes[0].lam
        xs, U = body(mesh, V, _eigenvector(spec0, lam0))
        rows = []
        for x in STATIONS:
            mode, a = station(mesh, V, float(x), lam0, xs, U)
            rows.append({"x": float(x), "lam": float(mode.lam.real), "lam_shift": float(mode.lam_shift.real),
                         "transport": float(mode.transport.real), "local_rate": float(mode.local_rate.real),
                         "ln_a": float(np.log(abs(a)))})
        out[str(s)] = rows
    return out


def analyse(rows):
    x = np.array([r["x"] for r in rows])
    ln_a = np.array([r["ln_a"] for r in rows])
    measured = np.gradient(ln_a, x)
    lam = np.array([r["lam"] for r in rows])
    first = np.array([r["local_rate"] for r in rows])
    # amplitudes from the first station on: integrate each rate (trapezoid)
    def integral(rate):
        return np.concatenate([[0.0], np.cumsum(0.5 * (rate[1:] + rate[:-1]) * np.diff(x))])
    amp = {"body": ln_a - ln_a[0], "leading": integral(lam), "first": integral(first)}
    return x, measured, lam, first, amp


def report(r):
    for s, rows in r.items():
        x, measured, lam, first, amp = analyse(rows)
        i = len(x) // 3
        print(f"taper scale {s}: at x = {x[i]:.2f} m body {measured[i]:+.4f}/m, leading {lam[i]:+.4f} "
              f"(error {abs(measured[i] - lam[i]):.4f}), first order {first[i]:+.4f} (error {abs(measured[i] - first[i]):.5f}); "
              f"amplitude at {x[-1]:.2f} m: leading {np.exp(amp['leading'][-1] - amp['body'][-1]) - 1:+.2%}, "
              f"first {np.exp(amp['first'][-1] - amp['body'][-1]) - 1:+.3%}")


def check(r) -> Checks:
    c = Checks("52 tapered end zones")
    err = {}
    for s, rows in r.items():
        x, measured, lam, first, amp = analyse(rows)
        inner = slice(1, len(x) // 2)            # central differences, before the far end's reach
        e0 = float(np.max(np.abs(measured[inner] - lam[inner])))
        e1 = float(np.max(np.abs(measured[inner] - first[inner])))
        err[s] = (e0, e1)
        c.true(f"scale {s}: first order at least 30 times closer to the body's local decay rate than the leading order "
               f"({e1:.2e} against {e0:.2e} per metre)", e1 < e0 / 30.0)
        a1 = float(abs(np.exp(amp["first"][-1] - amp["body"][-1]) - 1))
        c.close(f"scale {s}: first-order amplitude after {x[-1] - x[0]:.2f} m", a1, 0.0, 5e-3, "body solved along the span",
                scale=1.0)
    (e0a, e1a), (e0b, e1b) = err["0.5"], err["0.25"]
    c.true(f"halving the taper divides the first-order error by over 3 ({e1a / e1b:.1f}) and the leading order's by about 2 "
           f"({e0a / e0b:.2f})", e1a / e1b > 3.0 and 1.7 < e0a / e0b < 2.3)
    return c


def figures(r):
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    for k, (s, rows) in enumerate(r.items()):
        x, measured, lam, first, amp = analyse(rows)
        col = SERIES[k % len(SERIES)]
        axs[0].plot(x[1:-1], measured[1:-1], color=REFERENCE, ls="--", lw=1)
        axs[0].plot(x, lam, color=col, ls=":", label=f"s = {s}: leading order")
        axs[0].plot(x, first, color=col, marker="o", ms=3, ls="-", label=f"s = {s}: first order")
        axs[1].plot(x, np.exp(amp["leading"] - amp["body"]) - 1, color=col, ls=":")
        axs[1].plot(x, np.exp(amp["first"] - amp["body"]) - 1, color=col, marker="o", ms=3, label=f"s = {s}")
    axs[0].set_xlabel("x [m]")
    axs[0].set_ylabel("local decay rate d ln a / dx [1/m] (dashed: body)")
    axs[0].legend(frameon=False, fontsize=7)
    axs[1].set_xlabel("x [m]")
    axs[1].set_ylabel("amplitude error (dotted: leading order)")
    axs[1].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, __file__, "tapered_end_zones.png")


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
