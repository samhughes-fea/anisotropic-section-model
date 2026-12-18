"""Ply ends and web ends: the energy a dropped ply releases, its corner, and a web that stops.

Example 57 solved the 3D field at a ply drop from the two sections' spectra. This example
takes three things from that field (``solid.jump``, R18 sections 3.5 to 3.7):

1. **A dropped ply that delaminates.** Both outer 0 plies of a [0/45/-45/0] strip stop and
   peel off the 45 plies under them. ``delamination_release`` gives the steady energy
   release rate from the two section flexibilities (R18.9). A 3D body of the strip with a
   delamination of length ``a`` (linear elements along the span, the plies' interface nodes
   doubled over the delamination) gives ``G(a)`` by a finite difference of its compliance:
   it rises with ``a`` to the steady value.
2. **The ply-end corner.** Where the top 0 ply ends on the -45 ply, the field in the plane
   through the span and the wall normal is a 270 degree corner of two materials.
   ``ply_end_field`` gives its exponents and fits the intensities to the jump's field; on
   meshes graded toward the ply end the intensity converges while the peak stress keeps
   growing.
3. **A web end.** A 40 x 20 mm aluminium box whose web stops, in torsion: the closed
   section's shear flow turns into the open channel's warping torsion, with stresses next
   to the web end tens of times the Saint-Venant ones, and an end effect that reaches much
   further on the open side.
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
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.jump import (SectionJump, _Side, delamination_release,  # noqa: E402
                                                  drop_mesh, ply_end_field)
from anisotropic_section_model.solid.structured import graded, rectangle_patch, structured_mesh  # noqa: E402

DATA = HERE / "data" / "results.json"
PSI = 6894.757
#: Pipes and Pagano's high-modulus graphite-epoxy
GR_EP = SolidMaterial(20e6 * PSI, 2.1e6 * PSI, 2.1e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI, 0.85e6 * PSI,
                      0.21, 0.21, 0.21)
ALU = SolidMaterial.isotropic(70e9, 0.3)
H, W = 1.0e-3, 8.0e-3                     # ply thickness, strip width
ANGLES = (0, 45, -45, 0)
TENSION = np.array([1.0e3, 0, 0, 0, 0, 0])
CRACKS = (2.5e-4, 5e-4, 1e-3, 2e-3, 4e-3, 8e-3, 1.6e-2, 3.2e-2)
GRADED = ((2, 1.0), (4, 4.0), (8, 16.0), (12, 32.0))      # (cells through the two top plies, grading)


# ---------------------------------------------------------------------------------------- #
# 1. Delamination
# ---------------------------------------------------------------------------------------- #
def centred_strip():
    """The [0/45/-45/0] strip, 8 x 4 mm, centred on z = 0."""
    pats = [rectangle_patch(-W / 2, (k - 2) * H, W, H, 4, 1, lambda u, v, a=a: (1, a, 0.0))
            for k, a in enumerate(ANGLES)]
    return structured_mesh(pats, {1: GR_EP}, "Q8")


def body_energy(mesh, plies, F, a, length=0.15, h=1e-4, ratio=1.08):
    """``1/2 f.u`` of a 3D body of fixed length: ``mesh`` clamped at ``-length``, ``plies``
    delaminated over ``-a < x < 0`` (their interface nodes doubled there), dropped after
    ``x = 0`` and loaded at ``+length`` by the Saint-Venant traction of ``F``."""
    after, nm = drop_mesh(mesh, removed=plies)
    ply_nodes = np.unique(np.concatenate([mesh.elements[e] for e in plies]))
    rest = np.unique(np.concatenate([c for e, c in enumerate(mesh.elements) if e not in set(plies)]))
    iface = np.intersect1d(ply_nodes, rest)
    nB = mesh.nodes.shape[0]
    dup = {int(i): nB + k for k, i in enumerate(iface)}
    cracked = dataclasses.replace(mesh, nodes=np.vstack([mesh.nodes, mesh.nodes[iface]]),
                                  elements=[np.array([dup.get(int(i), int(i)) for i in c]) if e in set(plies) else c
                                            for e, c in enumerate(mesh.elements)])
    sides = {"B": _Side(SolidSectionAnalysis(mesh), 1), "C": _Side(SolidSectionAnalysis(cracked), 1),
             "A": _Side(SolidSectionAnalysis(after), -1)}
    size = {"B": nB, "C": cracked.nodes.shape[0], "A": after.nodes.shape[0]}
    c_to_b = np.r_[np.arange(nB), iface]

    def grade(x0, x1):
        xs, hh = [x0], h
        while abs(xs[-1] - x0) < abs(x1 - x0):
            xs.append(xs[-1] + np.sign(x1 - x0) * hh)
            hh *= ratio
        xs[-1] = x1
        return xs

    left, mid, right = grade(-a, -length)[::-1], list(np.linspace(-a, 0, int(round(a / h)) + 1)), grade(0, length)
    xs = np.array(left[:-1] + mid + right[1:])
    i_tip, i_0 = len(left) - 1, len(left) + len(mid) - 2
    kind = ["B" if i <= i_tip else ("C" if i <= i_0 else "A") for i in range(xs.size)]
    off = np.cumsum([0] + [3 * size[k] for k in kind])
    g = 0.5 / np.sqrt(3.0)
    rows, cols, vals = [], [], []
    for e in range(xs.size - 1):
        k0, k1 = kind[e], kind[e + 1]
        S = sides[k1]
        i0 = {("B", "C"): c_to_b, ("C", "A"): nm}.get((k0, k1), np.arange(size[k1]))
        d = np.r_[off[e] + (3 * i0[:, None] + np.arange(3)).ravel(), off[e + 1] + np.arange(3 * size[k1])]
        hx = xs[e + 1] - xs[e]
        for s in (0.5 - g, 0.5 + g):
            N, dN = (1 - s, s), (-1 / hx, 1 / hx)
            K = sp.bmat([[0.5 * hx * (N[p] * N[q] * S.E + N[p] * dN[q] * S.Cx + dN[p] * N[q] * S.Cx.T
                                      + dN[p] * dN[q] * S.M) for q in range(2)] for p in range(2)]).tocoo()
            rows.append(d[K.row])
            cols.append(d[K.col])
            vals.append(K.data)
    n = off[-1]
    K = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
    f = np.zeros(n)
    f[off[-2]:] = sides["A"].saint_venant(F)[1]
    free = np.arange(3 * nB, n)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free], permc_spec="MMD_AT_PLUS_A")
    return 0.5 * f @ u


def delamination() -> dict:
    mesh = centred_strip()
    plies = [e for e, c in enumerate(mesh.elements) if np.abs(mesh.nodes[c][:, 1]).min() >= H - 1e-12]
    d = delamination_release(SolidSectionAnalysis(mesh), plies, TENSION)
    h = 1e-4
    G = []
    for a in CRACKS:
        G.append((body_energy(mesh, plies, TENSION, a + h) - body_energy(mesh, plies, TENSION, a)) / h / d.width)
    return {"steady": d.rate, "width": d.width, "per_length": d.per_length, "a": list(CRACKS), "G": G}


# ---------------------------------------------------------------------------------------- #
# 2. Ply-end corner
# ---------------------------------------------------------------------------------------- #
def graded_strip(n_v: int, ratio: float):
    """The [0/45/-45/0] strip, the two top plies graded toward the top ply's lower face."""
    pats = []
    for k, a in enumerate(ANGLES):
        toward = "end" if k == 2 else ("start" if k == 3 else "both")
        p = rectangle_patch(-W / 2, k * H, W, H, 4, n_v if k >= 2 else 2, lambda u, v, a=a: (1, a, 0.0))
        pats.append(graded(p, 1.0, ratio if k >= 2 else 1.0, "both", toward))
    return structured_mesh(pats, {1: GR_EP}, "Q8")


def top_ply(mesh):
    return [e for e, c in enumerate(mesh.elements) if mesh.nodes[c][:, 1].min() >= 3 * H - 1e-12]


def ply_end() -> dict:
    out = []
    for n_v, ratio in GRADED:
        mesh = graded_strip(n_v, ratio)
        after, node_map = drop_mesh(mesh, removed=top_ply(mesh))
        r = SectionJump(SolidSectionAnalysis(mesh), SolidSectionAnalysis(after), node_map=node_map).solve(TENSION)
        node = int(np.argmin(np.hypot(mesh.nodes[:, 0], mesh.nodes[:, 1] - 3 * H)))
        f = ply_end_field(r, node, radius=0.3 * H)
        # peak stress next to the ply end: the -45 ply's quadrature point nearest it, 0.01 ply before the drop
        an = r.jump.before
        k = int(np.argmin([q.y ** 2 + (q.z - 3 * H) ** 2 if q.z < 3 * H else np.inf for q in an._points]))
        peak = float(np.abs(r.point_stresses(-0.01 * H)[k].stress).max())
        out.append({"nodes": int(mesh.nodes.shape[0]), "lam": [float(m.lam.real) for m in f.modes],
                    "K": [float(K.real) for K in f.intensities], "residual": f.residual, "peak": peak,
                    "n_points": f.n_points})
    return {"meshes": out}


# ---------------------------------------------------------------------------------------- #
# 3. Web end
# ---------------------------------------------------------------------------------------- #
def box():
    """A 40 x 20 mm aluminium box, 2 mm walls, conforming at the corners; the right web's elements."""
    b, h, t = 0.04, 0.02, 0.002

    def d(u, v):
        return (1, 0.0, 0.0)

    pats = [rectangle_patch(-b / 2, h / 2 - t, t, t, 1, 1, d), rectangle_patch(-b / 2 + t, h / 2 - t, b - 2 * t, t, 8, 1, d),
            rectangle_patch(b / 2 - t, h / 2 - t, t, t, 1, 1, d), rectangle_patch(-b / 2, -h / 2, t, t, 1, 1, d),
            rectangle_patch(-b / 2 + t, -h / 2, b - 2 * t, t, 8, 1, d), rectangle_patch(b / 2 - t, -h / 2, t, t, 1, 1, d),
            rectangle_patch(-b / 2, -h / 2 + t, t, h - 2 * t, 4, 1, d),
            rectangle_patch(b / 2 - t, -h / 2 + t, t, h - 2 * t, 4, 1, d)]
    mesh = structured_mesh(pats, {1: ALU}, "Q8")
    web = [e for e, c in enumerate(mesh.elements)
           if mesh.nodes[c][:, 0].min() >= b / 2 - t - 1e-12 and np.abs(mesh.nodes[c][:, 1]).max() <= h / 2 - t + 1e-12]
    return mesh, web


def web_end() -> dict:
    mesh, web = box()
    after, node_map = drop_mesh(mesh, removed=web)
    B, A = SolidSectionAnalysis(mesh), SolidSectionAnalysis(after)
    F = np.array([0, 0, 0, 0, 0, 10.0])
    r = SectionJump(B, A, node_map=node_map).solve(F)
    decay = [r.decay_length("before"), r.decay_length("after")]
    sv = [float(np.abs(np.array([p.stress for p in an.point_stresses(F)])).max()) for an in (B, A)]
    xs = np.r_[-np.geomspace(0.5, 1e-4, 30), np.geomspace(1e-4, 3.0, 40)]
    peak = [float(np.abs(np.array([p.stress for p in r.point_stresses(x)])).max()) for x in xs]
    x_far = 3 * decay[1]
    far = np.array([p.stress for p in r.point_stresses(x_far)])
    sv_far = np.array([p.stress for p in A.point_stresses(F)])
    return {"residual": r.residual, "decay": decay, "sv": sv, "x": xs.tolist(), "peak": peak,
            "far": float(np.abs(far - sv_far).max() / np.abs(sv_far).max()), "nodes": [mesh.nodes.shape[0],
                                                                                    after.nodes.shape[0]]}


def solve() -> dict:
    return {"delamination": delamination(), "ply_end": ply_end(), "web_end": web_end()}


def report(r: dict) -> None:
    d = r["delamination"]
    print(f"1. Both outer 0 plies drop and delaminate, 1 kN tension: steady G = {d['steady']:.2f} J/m^2 "
          f"(front {d['width'] * 1e3:.0f} mm)")
    print("     a [mm]   G(a) 3D body / steady")
    for a, G in zip(d["a"], d["G"]):
        print(f"  {a * 1e3:9.2f}   {G / d['steady']:.4f}")
    print("\n2. Top 0 ply ends on the -45 ply (270 degree corner of two materials)")
    print("   nodes   lambda_1   K_1 [Pa m^(1-lambda)]   fit residual   peak stress 0.01 ply before [MPa]")
    for m in r["ply_end"]["meshes"]:
        print(f"  {m['nodes']:6d}   {m['lam'][0]:.5f}   {m['K'][0]:+.4e}   {m['residual']:.1e}   {m['peak'] / 1e6:.1f}")
    w = r["web_end"]
    print(f"\n3. Box whose web stops, 10 N m torsion: residual {w['residual']:.1e}; peak stress next to the web end "
          f"{max(w['peak']) / 1e6:.2f} MPa against {w['sv'][0] / 1e6:.3f} MPa Saint-Venant (closed box); decay length "
          f"{w['decay'][0] * 1e3:.0f} mm before, {w['decay'][1] * 1e3:.0f} mm after")


def figures(r: dict) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(12.0, 3.6))
    d = r["delamination"]
    ax = axes[0]
    ax.semilogx(np.array(d["a"]) * 1e3, np.array(d["G"]) / d["steady"], "o-", color=SERIES[0], label="3D body")
    ax.axhline(1.0, color=REFERENCE, ls="--", lw=0.8, label="steady (R18.9)")
    ax.set_xlabel("delamination length a [mm]")
    ax.set_ylabel("G(a) / steady G")
    ax.legend(fontsize=8)
    ax = axes[1]
    m = r["ply_end"]["meshes"]
    n = [x["nodes"] for x in m]
    K = np.array([x["K"][0] for x in m])
    peak = np.array([x["peak"] for x in m])
    ax.semilogx(n, K / K[-1], "o-", color=SERIES[0], label="K_1 / finest")
    ax.semilogx(n, peak / peak[-1], "s-", color=SERIES[1], label="peak stress / finest")
    ax.set_xlabel("section nodes (graded toward the ply end)")
    ax.legend(fontsize=8)
    ax = axes[2]
    w = r["web_end"]
    x = np.array(w["x"])
    for side, col in ((-1, SERIES[0]), (1, SERIES[1])):
        s = np.sign(x) == side
        ax.loglog(np.abs(x[s]), np.array(w["peak"])[s] / 1e6, color=col,
                  label="closed box (before)" if side < 0 else "open channel (after)")
    ax.axhline(w["sv"][0] / 1e6, color=SERIES[0], ls=":", lw=0.8)
    ax.axhline(w["sv"][1] / 1e6, color=SERIES[1], ls=":", lw=0.8)
    ax.set_xlabel("|x| from the web end [m]")
    ax.set_ylabel("largest stress [MPa]")
    ax.legend(fontsize=8, title="dotted: Saint-Venant", title_fontsize=7)
    fig.tight_layout()
    save(fig, __file__, "ply_ends_and_web_ends.png")


def check(r: dict) -> Checks:
    c = Checks("58 ply ends and web ends")
    d = r["delamination"]
    c.close("delamination front is both plies' width", d["width"], 2 * W, 1e-12, ref="interface_length")
    G = np.array(d["G"]) / d["steady"]
    c.true("G of a short delamination (0.5 mm) below 0.95 of the steady value", G[1] < 0.95, ref="R18.9",
           value=G[1])
    c.close("G of a 32 mm delamination is the steady value (R18.9)", G[-1], 1.0, 2e-3, ref="3D body")
    m = r["ply_end"]["meshes"]
    c.true("ply-end exponent between 0.5 and 0.55 (near a crack)", 0.5 < m[-1]["lam"][0] < 0.55, ref="R18.4",
           value=m[-1]["lam"][0])
    c.close("ply-end exponent the same on every mesh", max(abs(x["lam"][0] - m[-1]["lam"][0]) for x in m), 0.0,
            1e-6, ref="R18.4", scale=1.0)
    c.close("K_1 converges: two finest graded meshes", m[-2]["K"][0], m[-1]["K"][0], 2e-2, ref="R18.5")
    c.true("peak stress next to the ply end keeps growing with the mesh", m[-1]["peak"] > 1.1 * m[1]["peak"],
           ref="singular field", value=m[-1]["peak"] / m[1]["peak"])
    w = r["web_end"]
    c.true("web end: matching residual is round-off", w["residual"] < 1e-8, ref="R18.8", value=w["residual"])
    c.true("web end: stresses next to it over 20 times Saint-Venant", max(w["peak"]) > 20 * w["sv"][0],
           ref="near field", value=max(w["peak"]) / w["sv"][0])
    c.true("web end: the open channel's end effect reaches over twice as far", w["decay"][1] > 2 * w["decay"][0],
           ref="decay length", value=w["decay"][1] / w["decay"][0])
    c.close("web end: Saint-Venant recovered 3 decay lengths on", w["far"], 0.0, 1e-2, ref="decay length", scale=1.0)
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
