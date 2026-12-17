"""Ply drops: the 3D field where a ply stops, from the two sections' spectra.

Where a ply stops, the section changes at one station. Away from it each side carries its
own Saint-Venant state; next to it the stresses differ from both, with interlaminar peel and
shear that load the plies under the drop. ``solid.jump`` (R18 section 3.5) builds the
section after the drop from the section before (``drop_mesh``: the dropped ply's elements
removed, or turned into resin for an internal drop) and matches every decaying mode of the
two sides at the jump, so the field is that of the 3D body made of the two prisms. This
example:

1. **A [0/45/-45/0] strip whose top 0 ply stops**, in tension and in bending. The stresses
   at 0.2, 1 and 5 mm either side of the drop against a 3D body of the two prisms (linear
   elements along the span, graded toward the drop): they agree to a few 1e-4 of the peak,
   where the Saint-Venant state alone is off by up to 90 %. The matching residual is
   round-off and the stresses next to the drop still carry exactly the section forces.
2. **The load path.** The -45 ply under the drop picks up the 0 ply's load within about a
   ply thickness, with peel and shear on the interface the 0 ply leaves; how far the end
   effect reaches either side (the decay length) and the near-field ply exposures.
3. **An internal drop**: the 45 ply stops inside the laminate and leaves a resin pocket.
"""

from __future__ import annotations

import argparse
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
from anisotropic_section_model.ply_failure import exposures, material_strength  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.jump import SectionJump, drop_mesh  # noqa: E402
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh  # noqa: E402

DATA = HERE / "data" / "results.json"
PSI = 6894.757
#: Pipes and Pagano's high-modulus graphite-epoxy, and an epoxy resin for the pocket
GR_EP = SolidMaterial(20e6 * PSI, 2.1e6 * PSI, 2.1e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI,
                      0.21, 0.21, 0.21)
RESIN = SolidMaterial.isotropic(3.5e9, 0.35)
STRENGTH = material_strength(1500e6, 1200e6, 50e6, 200e6, 70e6)
H, W = 1.0e-3, 8.0e-3                     # ply thickness, strip width
ANGLES = (0, 45, -45, 0)
LOADS = {"tension": np.array([1.0e3, 0, 0, 0, 0, 0]), "bending": np.array([0, 1.0, 0, 0, 0, 0])}
BODY_X = (-5e-3, -1e-3, -2e-4, 2e-4, 1e-3, 5e-3)


def strip(n_u: int = 8, n_v: int = 2):
    """The [0/45/-45/0] strip, 8 x 4 mm, ply k between z = k H and (k + 1) H."""
    pats = [rectangle_patch(-W / 2, k * H, W, H, n_u, n_v, lambda u, v, a=a: (1, a, 0.0)) for k, a in enumerate(ANGLES)]
    return structured_mesh(pats, {1: GR_EP, 2: RESIN}, "Q8")


def ply(mesh, k: int):
    return [e for e, c in enumerate(mesh.elements)
            if k * H - 1e-12 <= mesh.nodes[c][:, 1].min() and mesh.nodes[c][:, 1].max() <= (k + 1) * H + 1e-12]


def body(j: SectionJump, F, length=0.2, h0=2e-5, ratio=1.06):
    """3D body of the two prisms (before for x < 0, after for x > 0): the section's elements
    across, linear elements along x graded from the drop; clamped at x = -length, loaded at
    x = +length by the after side's Saint-Venant traction. Returns ``stress(x)``, the stresses
    at the section's quadrature points at the element centre nearest ``x``."""
    def stations():
        xs, h = [0.0], h0
        while xs[-1] < length:
            xs.append(xs[-1] + h)
            h *= ratio
        return np.array(xs)

    Bs, As = j._before, j._after
    nb, na = Bs.analysis.n_full, As.analysis.n_full
    xs = np.r_[-stations()[::-1], stations()[1:]]
    nm = np.full(As.analysis.mesh.nodes.shape[0], -1)
    nm[j._shared_after] = j._shared_before
    amap = (3 * nm[:, None] + np.arange(3)).ravel()
    off = np.cumsum([0] + [nb if x <= 0 else na for x in xs])

    def dofs(e):
        before = xs[e + 1] <= 0
        return (off[e] + (np.arange(nb) if before else amap), off[e + 1] + np.arange(nb if before else na),
                Bs if before else As)

    rows, cols, vals = [], [], []
    g = 0.5 / np.sqrt(3.0)
    for e in range(len(xs) - 1):
        h = xs[e + 1] - xs[e]
        d0, d1, S = dofs(e)
        n = S.E.shape[0]
        K = np.zeros((2 * n, 2 * n))
        for s in (0.5 - g, 0.5 + g):
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for a in range(2):
                for b in range(2):
                    K[a * n:(a + 1) * n, b * n:(b + 1) * n] += 0.5 * h * (
                        N[a] * N[b] * S.E + N[a] * dN[b] * S.Cx + dN[a] * N[b] * S.Cx.T + dN[a] * dN[b] * S.M)
        r, c = np.nonzero(K)
        d = np.r_[d0, d1]
        rows.append(d[r])
        cols.append(d[c])
        vals.append(K[r, c])
    n_tot = off[-1]
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n_tot, n_tot))
    f = np.zeros(n_tot)
    f[off[-2]:] = As.saint_venant(F)[1]
    free = np.arange(nb, n_tot)
    u = np.zeros(n_tot)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])

    def stress(x):
        e = int(np.argmin(np.abs(0.5 * (xs[1:] + xs[:-1]) - x)))
        d0, d1, S = dofs(e)
        u0, u1 = u[d0], u[d1]
        gm, gp = 0.5 * (u0 + u1), (u1 - u0) / (xs[e + 1] - xs[e])
        return 0.5 * (xs[e] + xs[e + 1]), np.array([q.C @ (q.B @ gm[q.dofs] + q.Nx @ gp[q.dofs])
                                                     for q in S.analysis._points])
    return stress


def resultants(points, an):
    out = np.zeros(4)
    for p, q in zip(points, an._points):
        s = p.stress
        out += q.weight * np.array([s[0], s[0] * p.z, -s[0] * p.y, p.y * s[4] - p.z * s[5]])
    return out


def track(r, an, x, y0, z0):
    """``(sigma_xx, tau_xz, sigma_zz)`` at the quadrature point of ``an`` nearest ``(y0, z0)``."""
    k = int(np.argmin([(q.y - y0) ** 2 + (q.z - z0) ** 2 for q in an._points]))
    return r.point_stresses(x)[k].stress[[0, 4, 2]].tolist()


def solve() -> dict:
    out: dict = {"surface": {}, "internal": {}}
    before = strip()
    after, node_map = drop_mesh(before, removed=ply(before, 3))
    j = SectionJump(SolidSectionAnalysis(before), SolidSectionAnalysis(after), node_map=node_map)
    out["nodes"] = [before.nodes.shape[0], after.nodes.shape[0]]
    out["slowest"] = [float(np.min(np.abs(j.eigenvalues(s).real))) for s in ("before", "after")]
    # the -45 ply's top quadrature point at mid-width, just under the interface the 0 ply leaves
    z_top = max(q.z for q in j.before._points if q.z < 3 * H)
    xs = np.r_[-np.geomspace(1e-2, 1e-5, 40), np.geomspace(1e-5, 1e-2, 40)]
    for name, F in LOADS.items():
        r = j.solve(F)
        stress = body(j, F)
        cmp = []
        for x in BODY_X:
            xm, ref = stress(x)
            an = j.before if xm < 0 else j.after
            mine = np.array([p.stress for p in r.point_stresses(xm)])
            sv = np.array([p.stress for p in an.point_stresses(F)])
            scale = float(np.abs(ref).max())
            cmp.append({"x": xm, "jump": float(np.abs(mine - ref).max() / scale),
                        "saint_venant": float(np.abs(sv - ref).max() / scale)})
        res = [resultants(r.point_stresses(x), j.before if x < 0 else j.after).tolist() for x in (-1e-4, 1e-4)]
        out["surface"][name] = {
            "residual": r.residual, "body": cmp, "resultants": res,
            "decay": [r.decay_length("before"), r.decay_length("after")],
            "profile": [[float(x)] + track(r, j.before if x < 0 else j.after, x, 0.0, z_top) for x in xs],
            "sv": [track_sv(j.before, F, 0.0, z_top), track_sv(j.after, F, 0.0, z_top)]}
    F = 5 * LOADS["tension"]
    r = j.solve(F)
    near = r.exposures(-H / 10, STRENGTH)["exposure"]
    sv = exposures(np.array([p.stress_material for p in j.before.point_stresses(F)]), STRENGTH)["exposure"]
    out["exposure"] = {"force": F[0], "near": float(near.max()), "saint_venant": float(sv.max())}

    pocket, same = drop_mesh(before, pocket={e: (2, 0.0) for e in ply(before, 1)})
    ji = SectionJump(SolidSectionAnalysis(before), SolidSectionAnalysis(pocket), node_map=same)
    ri = ji.solve(LOADS["tension"])
    z_mid = min(q.z for q in ji.before._points if q.z > 2 * H)
    out["internal"] = {"residual": ri.residual, "decay": [ri.decay_length("before"), ri.decay_length("after")],
                       "profile": [[float(x)] + track(ri, ji.before if x < 0 else ji.after, x, 0.0, z_mid)
                                   for x in xs]}
    return out


def track_sv(an, F, y0, z0):
    k = int(np.argmin([(q.y - y0) ** 2 + (q.z - z0) ** 2 for q in an._points]))
    return an.point_stresses(F)[k].stress[[0, 4, 2]].tolist()


def report(r: dict) -> None:
    print(f"[0/45/-45/0] strip, top 0 ply stops; {r['nodes'][0]} / {r['nodes'][1]} nodes before / after")
    for name, s in r["surface"].items():
        print(f"\n{name}: matching residual {s['residual']:.1e}; decay length {s['decay'][0] * 1e3:.1f} mm before,"
              f" {s['decay'][1] * 1e3:.1f} mm after")
        print("     x [mm]   jump vs 3D body   Saint-Venant vs 3D body   (max error / peak)")
        for c in s["body"]:
            print(f"  {c['x'] * 1e3:+9.3f}   {c['jump']:15.1e}   {c['saint_venant']:23.1e}")
    e = r["exposure"]
    print(f"\nTension {e['force'] / 1e3:.0f} kN: largest ply exposure 0.1 ply before the drop {e['near']:.3f}, "
          f"Saint-Venant {e['saint_venant']:.3f}")
    i = r["internal"]
    print(f"Internal drop (45 ply -> resin pocket): residual {i['residual']:.1e}, decay length "
          f"{i['decay'][0] * 1e3:.1f} / {i['decay'][1] * 1e3:.1f} mm")


def figures(r: dict) -> None:
    s = r["surface"]["tension"]
    p = np.array(s["profile"])
    fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.8))
    for ax, side in zip(axes, (-1, 1)):
        m = np.sign(p[:, 0]) == side
        d = np.abs(p[m, 0]) / H
        for k, (lab, col) in enumerate(zip(("σ_xx", "τ_xz", "σ_zz"), SERIES)):
            ax.semilogx(d, p[m, k + 1] / 1e6, color=col, label=lab)
            ax.axhline(s["sv"][0 if side < 0 else 1][k] / 1e6, color=col, ls=":", lw=0.8)
        ax.set_xlabel(("before" if side < 0 else "after") + " the drop: |x| / ply thickness")
        ax.axvline(s["decay"][0 if side < 0 else 1] / H, color=REFERENCE, ls="--", lw=0.8)
    axes[0].set_ylabel("−45 ply under the drop, mid-width [MPa]")
    axes[0].invert_xaxis()
    axes[1].legend(fontsize=8, title="dotted: Saint-Venant; dashed: decay length", title_fontsize=7)
    fig.tight_layout()
    save(fig, __file__, "ply_drop.png")


def check(r: dict) -> Checks:
    c = Checks("57 ply drop")
    for name, s in r["surface"].items():
        c.true(f"{name}: matching residual is round-off", s["residual"] < 1e-11, ref="R18.8", value=s["residual"])
        worst = max(b["jump"] for b in s["body"])
        c.true(f"{name}: stresses at 0.2, 1, 5 mm either side within 2e-3 of the 3D body", worst < 2e-3,
               ref="3D body of the two prisms", value=worst)
        sv = max(b["saint_venant"] for b in s["body"])
        c.true(f"{name}: Saint-Venant alone is off by over 20 % next to the drop", sv > 0.2,
               ref="3D body of the two prisms", value=sv)
        F = LOADS[name][[0, 1, 2, 5]]
        for x, res in zip(("before", "after"), s["resultants"]):
            c.close(f"{name}: section forces carried 0.1 mm {x} the drop", np.abs(np.array(res) - F).max(), 0.0,
                    1e-8, ref="equilibrium", scale=np.abs(F).max())
        c.true(f"{name}: end effect reaches under 10 strip widths", max(s["decay"]) < 10 * W, ref="decay length",
               value=max(s["decay"]) / W)
    e = r["exposure"]
    c.true("ply exposure near the drop above the Saint-Venant one", e["near"] > 1.05 * e["saint_venant"],
           ref="near field", value=e["near"] / e["saint_venant"])
    c.true("internal drop: matching residual is round-off", r["internal"]["residual"] < 1e-11, ref="R18.8",
           value=r["internal"]["residual"])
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
