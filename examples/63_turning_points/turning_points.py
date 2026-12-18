"""Turning points: decay rates that meet along a tapered beam.

Along a tapered beam each restrained mode's decay rate ``lambda`` changes with the section.
Two branches can meet: here two real decay rates of a carbon block merge into a complex pair
(an oscillating decay) as the block deepens past about 199 mm. Near that point a single
mode's first order fails, since its rate along the beam and its transport grow as the gap
closes. ``SectionSpectrum`` finds such groups (``coupled``, R13 section 6f) and carries them
together, in a basis of their span: the group's ``branches`` follow both roots through the
turning point, and its amplitudes the tapered body. This example:

1. **The branches through the turning point**: the frozen stations' roots at depths from
   195 to 205 mm, against the group's ``branches`` from the station at 200 mm, and each
   single mode's ``lam + x lam_rate``.
2. **The span**: the frozen stations' two modes lie in the carried span
   (``basis + x basis_rate``) on both sides.
3. **The amplitudes against the body**: a block whose depth grows at 25 mm/m from 195 mm,
   solved along its span as a 3D body and started with one of the two real modes: at the
   station, past the turning point, the group's first-order amplitudes against the body's,
   and with the branches alone.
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
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mode_basis import _eigenvector  # noqa: E402
from anisotropic_section_model.solid.spectrum import SectionSpectrum  # noqa: E402

DATA = HERE / "data" / "results.json"
CARBON = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4)
DEPTH, WIDTH = 0.2, 0.3
PAIR = -14.658 - 0.749j
DEPTHS = np.linspace(0.195, 0.205, 21)


def block(depth=DEPTH):
    return SectionMesh.rectangle(WIDTH, depth, 12, 6, CARBON, theta=30.0)


def rates(mesh, depth_rate):
    return np.column_stack([0.0 * mesh.nodes[:, 0], mesh.nodes[:, 1] * depth_rate / DEPTH])


def pair_of(spec):
    return next(c for c in spec.coupled if np.min(np.abs(c.lam - PAIR)) < 1e-2)


def nearest(values, targets):
    return [values[int(np.argmin(np.abs(values - t)))] for t in targets]


def body(mesh, V, phi0, x0, x1, n_el):
    """The tapered block solved along its span: the station meshes moved to each node,
    linear elements in x, ``g(x0) = phi0`` and ``g(x1) = 0``."""
    xs = np.linspace(x0, x1, n_el + 1)
    ops = []
    for x in xs:
        m = SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V), taper_rates=V)._matrices
        ops.append((m["E"], m["Cx"], m["Mx"]))
    n = ops[0][0].shape[0]
    grid = [[None] * (n_el + 1) for _ in range(n_el + 1)]
    g = 0.5 / np.sqrt(3.0)
    for e in range(n_el):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - g, 0.5 + g):
            E, C, M = ((1 - s) * a + s * b for a, b in zip(ops[e], ops[e + 1]))
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                for b in range(2):
                    k = 0.5 * h * (N[a] * N[b] * E + N[a] * dN[b] * C + dN[a] * N[b] * C.T + dN[a] * dN[b] * M)
                    grid[e + a][e + b] = k if grid[e + a][e + b] is None else grid[e + a][e + b] + k
    K = sp.bmat(grid, format="csr")
    fixed = np.r_[np.arange(n), np.arange(n_el * n, (n_el + 1) * n)]
    free = np.setdiff1d(np.arange((n_el + 1) * n), fixed)
    u = np.zeros((n_el + 1) * n, complex)
    u[:n] = phi0
    u[free] = spla.spsolve(K[free][:, free].tocsc().astype(complex), -(K[free][:, fixed] @ u[fixed]))
    return xs, u.reshape(n_el + 1, n)


def solve() -> dict:
    mesh = block()
    depth_rate = 0.1
    V = rates(mesh, depth_rate)
    spec = SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=V), n_modes=12)
    c = pair_of(spec)
    k = len(c.lam)
    T = spec.analysis.T
    B, Br = c.basis.reshape(k, -1).T, c.basis_rate.reshape(k, -1).T
    singles = [spec.modes[i] for i in c.modes]
    rows = []
    for d in DEPTHS:
        x = (d - DEPTH) / depth_rate
        st = SectionSpectrum(SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x * V)), n_modes=12)
        group = c.branches(x)
        exact = nearest(st.eigenvalues, group)
        single = [m.lam + x * m.lam_rate for m in singles]
        Q, Q0 = np.linalg.qr(B + x * Br)[0], np.linalg.qr(B)[0]
        dist = []
        for lam in exact:
            v = T @ _eigenvector(st, lam)
            v = v / np.linalg.norm(v)
            dist.append([float(np.linalg.norm(v - Q @ (Q.conj().T @ v))),
                         float(np.linalg.norm(v - Q0 @ (Q0.conj().T @ v)))])
        rows.append({"depth": float(d), "exact": [[z.real, z.imag] for z in exact],
                     "group": [[z.real, z.imag] for z in group], "single": [[z.real, z.imag] for z in single],
                     "group error": float(np.abs(np.asarray(group)[:, None] - np.asarray(exact)[None]).min(1).max()),
                     "single error": float(np.abs(np.asarray(single)[:, None] - np.asarray(exact)[None]).min(1).max()),
                     "span carried": max(r[0] for r in dist), "span frozen": max(r[1] for r in dist)})
    # 3: the amplitudes against the body, depth rate 25 mm/m
    Vb = rates(mesh, 0.025)
    sb = SectionSpectrum(SolidSectionAnalysis(mesh, taper_rates=Vb), n_modes=12)
    cb = pair_of(sb)
    x0 = -0.2
    start = SectionSpectrum(SolidSectionAnalysis(dataclasses.replace(mesh, nodes=mesh.nodes + x0 * Vb)), n_modes=12)
    lam0 = start.eigenvalues[np.argmin(np.abs(start.eigenvalues + 13.709))]
    xs, U = body(mesh, Vb, _eigenvector(start, lam0), x0, x0 + 0.4, 200)
    Bb, Bbr = cb.basis.reshape(k, -1).T, cb.basis_rate.reshape(k, -1).T

    def amplitude(i):
        return np.linalg.lstsq(Bb + xs[i] * Bbr, T @ U[i], rcond=None)[0]

    a0 = amplitude(0)
    lead = dataclasses.replace(cb, generator=cb.lam_matrix)
    amps = []
    for i in range(0, len(xs), 10):
        if xs[i] > 0.1:
            break
        a = amplitude(i)
        amps.append({"x": float(xs[i]), "body": float(np.linalg.norm(a) / np.linalg.norm(a0)),
                     "first": float(np.linalg.norm(cb.amplitudes(a0, xs[i], x0, 200) - a) / np.linalg.norm(a)),
                     "branches": float(np.linalg.norm(lead.amplitudes(a0, xs[i], x0, 200) - a) / np.linalg.norm(a))})
    return {"station": [[z.real, z.imag] for z in c.lam],
            "single lam_rate": [[m.lam_rate.real, m.lam_rate.imag] for m in singles],
            "single transport": [[m.transport.real, m.transport.imag] for m in singles],
            "sweep": rows, "start lam": lam0.real,
            "start out of span": float(np.linalg.norm(T @ U[0] - (Bb + x0 * Bbr) @ a0) / np.linalg.norm(T @ U[0])),
            "amplitudes": amps}


def report(r: dict) -> None:
    lr = complex(*r["single lam_rate"][0])
    print(f"Station at 200 mm: the pair {complex(*r['station'][0]):.3f} and its conjugate; a single mode's "
          f"lam_rate {lr:.2f} 1/m^2")
    print("  depth [mm]   group branches error   single-mode error   span (carried / frozen)")
    for row in r["sweep"][::4]:
        print(f"  {row['depth'] * 1e3:9.2f}   {row['group error']:20.1e}   {row['single error']:17.1e}"
              f"   {row['span carried']:.1e} / {row['span frozen']:.1e}")
    print(f"\nBody started with the real mode {r['start lam']:.3f} at 195 mm (out of the span "
          f"{r['start out of span']:.1e}); amplitude error against the body:")
    print("     x [m]   |a|/|a0|   first order   branches alone")
    for a in r["amplitudes"]:
        print(f"  {a['x']:+.3f}   {a['body']:8.3f}   {a['first']:11.1e}   {a['branches']:14.1e}")


def figures(r: dict) -> None:
    d = np.array([row["depth"] for row in r["sweep"]]) * 1e3
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.8), sharex=True)
    for j, (ax, part, lab) in enumerate(zip(axes, (0, 1), ("Re λ [1/m]", "|Im λ| [1/m]"))):
        for key, name, col, style in (("exact", "frozen stations", REFERENCE, "--"),
                                      ("group", "group branches", SERIES[0], "-"),
                                      ("single", "single modes, λ + x λ'", SERIES[1], ":")):
            v = np.array([[z[part] for z in row[key]] for row in r["sweep"]])
            v = np.abs(v) if part else v
            for m in range(v.shape[1]):
                ax.plot(d, v[:, m], color=col, ls=style, label=name if m == 0 else None,
                        marker="o" if key == "exact" else None, ms=2.5)
        ax.set_ylabel(lab)
        ax.set_xlabel("depth [mm] (station at 200)")
    axes[1].set_ylim(0, 3)
    axes[0].set_ylim(-16.5, -12.5)
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "turning_points.png")


def check(r: dict) -> Checks:
    c = Checks("63 turning points")
    g = max(row["group error"] for row in r["sweep"])
    s = max(row["single error"] for row in r["sweep"])
    c.true("group branches follow the frozen roots from 195 to 205 mm within 0.03", g < 0.03,
           ref="frozen stations", value=g)
    c.true("single modes miss them by over 10 times as much", s > 10 * g, ref="frozen stations", value=s / g)
    sc = max(row["span carried"] for row in r["sweep"])
    c.true("the frozen stations' modes lie in the carried span within 1e-2", sc < 1e-2, ref="frozen stations",
           value=sc)
    c.true("the body's start mode lies in the carried span", r["start out of span"] < 5e-3, ref="3D body",
           value=r["start out of span"])
    at = min(r["amplitudes"], key=lambda a: abs(a["x"]))
    c.true("amplitudes at the station within 1e-2 of the body", at["first"] < 1e-2, ref="3D body", value=at["first"])
    c.true("first order at least 3 times closer than the branches alone", at["first"] < at["branches"] / 3,
           ref="3D body", value=at["branches"] / at["first"])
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
