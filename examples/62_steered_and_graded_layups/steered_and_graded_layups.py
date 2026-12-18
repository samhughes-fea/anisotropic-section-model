"""Steered and graded layups: sections whose material changes along the beam.

A blade's plies are not all straight: a ply's angle can turn along the span (steered fibres,
or a gradual layup change), and a material can grade along it. At a station the section
then sits on a beam whose stiffness changes with x even where its shape does not. The first-
order tapered operator (R13 section 6d) carries each point's stiffness rate ``dC/dx`` beside
the node velocities (R18 section 3.8): ``SolidSectionAnalysis(mesh, angle_rates=...)`` for
turning plies and ``stiffness_rates=`` for a graded material. This example:

1. **A steered carbon block**, 300 x 100 mm, its top half at +30 degrees turning at
   ``r`` deg/m and its bottom half at -30 turning at ``-r/2``, a 2 m cantilever under end
   forces. The mid-span stresses against the 3D body solved along the span (each station's
   own section fields, linear along x): the first-order section is several times closer
   than the prismatic station, and what is left grows as ``r^2``.
2. **A sandwich strip whose bottom face stiffens along the span** (to 1.5 times over 6 m):
   the energy in a slab of the strip against plane-stress elasticity with the modulus
   graded at every Gauss point.
3. **Two exact properties**: a uniformly heated graded section stays stress free (to second
   order in the grading), and one loss factor on a steered section gives
   ``damping = eta * stiffness``.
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
import scipy.linalg as sl  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402
from laminate_constitutive_model import DampingProperties, HygrothermalState  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.jump import _Side  # noqa: E402
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh  # noqa: E402
from anisotropic_section_model.thin_walled.section_analysis import T_RATE  # noqa: E402

DATA = HERE / "data" / "results.json"
CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
ALU = SolidMaterial.isotropic(70e9, 0.3, rho=2700.0, alpha=23e-6)
STEER_RATES = (10.0, 20.0)                          # deg/m, top half; the bottom turns at -r/2
BLOCK_LENGTH, BLOCK_ELEMENTS = 2.0, 400
END_FORCES = np.array([1e4, 2e3, 1e3, 3e3, 5e3, 1e3])
H0, LENGTH, FACE, CORE, GRADE = 1.0, 6.0, 0.2, 0.1, 0.5
SLAB = (1.5, 4.5)


# ------------------------------------------------------------------------- 1: steered block
def block(rate):
    base = SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON)
    top = np.array([base.nodes[c][:, 1].mean() > 0 for c in base.elements])
    theta0 = np.where(top, 30.0, -30.0)
    rates = np.where(top, rate, -0.5 * rate)
    return (lambda x: dataclasses.replace(base, theta=list(theta0 + x * rates))), rates


def body(mesh_at, length, n_el, F_L):
    """The 3D body: each station's own section fields (warping and rigid motions) at nodes
    along the span, linear in x, clamped at 0 and loaded by the Saint-Venant traction of
    ``F_L`` at the far end."""
    xs = np.linspace(0.0, length, n_el + 1)
    ops = []
    for x in xs:
        side = _Side(SolidSectionAnalysis(mesh_at(x)), 1)
        T = side.analysis.T
        ops.append((T.T @ side.E @ T, T.T @ side.Cx @ T, T.T @ side.M @ T))
    n = ops[0][0].shape[0]
    grid = [[None] * (n_el + 1) for _ in range(n_el + 1)]
    gq = 0.5 / np.sqrt(3.0)
    for e in range(n_el):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - gq, 0.5 + gq):
            E, C, M = ((1 - s) * p + s * q for p, q in zip(ops[e], ops[e + 1]))
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for i in range(2):
                for j in range(2):
                    k = 0.5 * h * (N[i] * N[j] * E + N[i] * dN[j] * C + dN[i] * N[j] * C.T + dN[i] * dN[j] * M)
                    grid[e + i][e + j] = k if grid[e + i][e + j] is None else grid[e + i][e + j] + k
    end = _Side(SolidSectionAnalysis(mesh_at(length)), -1)
    rhs = np.zeros((n_el + 1) * n)
    rhs[n_el * n:] = end.analysis.T.T @ end.saint_venant(F_L)[1]
    K = sp.bmat(grid, format="csr")
    free = np.arange(n, (n_el + 1) * n)
    U = np.zeros((n_el + 1) * n)
    U[free] = spla.spsolve(K[free][:, free].tocsc(), rhs[free])
    return xs, U.reshape(n_el + 1, n)


def steered_case(rate):
    mesh_at, rates = block(rate)
    xs, U = body(mesh_at, BLOCK_LENGTH, BLOCK_ELEMENTS, END_FORCES)
    k = BLOCK_ELEMENTS // 2
    hx = xs[1] - xs[0]
    F = END_FORCES + (xs[k] - BLOCK_LENGTH) * (T_RATE @ END_FORCES)
    first = SolidSectionAnalysis(mesh_at(xs[k]), angle_rates=rates)
    prismatic = SolidSectionAnalysis(mesh_at(xs[k]))
    g, gd = first.T @ U[k], first.T @ (U[k + 1] - U[k - 1]) / (2 * hx)
    ref = np.array([p.C @ (p.B @ g[p.dofs] + p.Nx @ gd[p.dofs]) for p in prismatic._points])
    s1 = np.array([q.stress for q in first.point_stresses(F)])
    s0 = np.array([q.stress for q in prismatic.point_stresses(F)])
    peak = np.abs(ref).max()
    # a line through the depth near mid-width, for the figure
    y = np.array([p.y for p in prismatic._points])
    z = np.array([p.z for p in prismatic._points])
    line = np.flatnonzero(np.isclose(y, y[np.argmin(np.abs(y))]))
    line = line[np.argsort(z[line])]
    comp = int(np.argmax(np.abs(s0[line] - ref[line]).max(axis=0)))
    return {"rate": rate, "first": float(np.abs(s1 - ref).max() / peak),
            "prismatic": float(np.abs(s0 - ref).max() / peak),
            "stiffness change": float(np.abs(first.stiffness - prismatic.stiffness).max()
                                      / np.abs(prismatic.stiffness).max()),
            "peak": float(peak), "component": comp, "z": z[line].tolist(), "body": ref[line, comp].tolist(),
            "first line": s1[line, comp].tolist(), "prismatic line": s0[line, comp].tolist()}


# ----------------------------------------------------------------------- 2: graded strip
def _q8(xi, eta):
    nat = ((-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0))
    N, dN = np.zeros(8), np.zeros((8, 2))
    for i, (a, b) in enumerate(nat):
        if i < 4:
            N[i] = 0.25 * (1 + a * xi) * (1 + b * eta) * (a * xi + b * eta - 1)
            dN[i] = 0.25 * a * (1 + b * eta) * (2 * a * xi + b * eta), 0.25 * b * (1 + a * xi) * (a * xi + 2 * b * eta)
        elif a == 0:
            N[i] = 0.5 * (1 - xi * xi) * (1 + b * eta)
            dN[i] = -xi * (1 + b * eta), 0.5 * b * (1 - xi * xi)
        else:
            N[i] = 0.5 * (1 + a * xi) * (1 - eta * eta)
            dN[i] = 0.5 * a * (1 - eta * eta), -eta * (1 + a * xi)
    return N, dN


def modulus(x, eta):
    if eta < -1 + 2 * FACE:
        return 1.0 + GRADE * x / LENGTH
    return 1.0 if eta > 1 - 2 * FACE else CORE


def plane_stress_slab_energy(nx=48, nz=5):
    """Energy in ``SLAB`` of the strip (unit width, depth H0, nu = 0, plane stress, Q8),
    clamped at x = 0 with a unit parabolic shear at x = LENGTH, E taken at each Gauss point."""
    X, Et = np.linspace(0, LENGTH, 2 * nx + 1), np.linspace(-1, 1, 2 * nz + 1)
    idx = -np.ones((X.size, Et.size), int)
    xy = []
    for i in range(X.size):
        for j in range(Et.size):
            if i % 2 == 0 or j % 2 == 0:
                idx[i, j] = len(xy)
                xy.append((X[i], Et[j] * H0 / 2))
    xy = np.array(xy)
    els = [([idx[i, j], idx[i + 2, j], idx[i + 2, j + 2], idx[i, j + 2], idx[i + 1, j], idx[i + 2, j + 1],
             idx[i + 1, j + 2], idx[i, j + 1]], 0.5 * (Et[j] + Et[j + 2]))
           for i in range(0, 2 * nx, 2) for j in range(0, 2 * nz, 2)]
    g, gw = np.polynomial.legendre.leggauss(3)

    def at(conn, eta, a, b):
        N, dN = _q8(a, b)
        J = dN.T @ xy[conn]
        d = dN @ np.linalg.inv(J).T
        B = np.zeros((3, 16))
        B[0, 0::2], B[1, 1::2], B[2, 0::2], B[2, 1::2] = d[:, 0], d[:, 1], d[:, 1], d[:, 0]
        E = modulus(N @ xy[conn, 0], eta)
        return B, np.linalg.det(J), np.diag([E, E, E / 2])

    rows, cols, vals = [], [], []
    for conn, eta in els:
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        Ke = np.zeros((16, 16))
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj, D = at(conn, eta, a, b)
                Ke += wa * wb * dj * B.T @ D @ B
        r, c = np.meshgrid(dofs, dofs, indexing="ij")
        rows += list(r.ravel())
        cols += list(c.ravel())
        vals += list(Ke.ravel())
    n = 2 * len(xy)
    K = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    f = np.zeros(n)
    for j in range(0, 2 * nz, 2):
        conn = np.array([idx[2 * nx, j], idx[2 * nx, j + 1], idx[2 * nx, j + 2]])
        for a, wa in zip(g, gw):
            Nl = np.array([0.5 * a * (a - 1), 1 - a * a, 0.5 * a * (a + 1)])
            z = Nl @ xy[conn, 1]
            dz = np.array([a - 0.5, -2 * a, a + 0.5]) @ xy[conn, 1]
            f[2 * conn + 1] += wa * Nl * 1.5 / H0 * (1 - (2 * z / H0) ** 2) * dz
    fixed = np.ravel([[2 * idx[0, j], 2 * idx[0, j] + 1] for j in range(Et.size)])
    free = np.setdiff1d(np.arange(n), fixed)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    U = 0.0
    for conn, eta in els:
        if not SLAB[0] <= xy[conn, 0].mean() <= SLAB[1]:
            continue
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj, D = at(conn, eta, a, b)
                e = B @ u[dofs]
                U += 0.5 * wa * wb * dj * e @ D @ e
    return U


def strip_mesh(x):
    mats = {1: SolidMaterial.isotropic(1.0, 0.0, 1.0), 2: SolidMaterial.isotropic(CORE, 0.0, 1.0),
            3: SolidMaterial.isotropic(1.0 + GRADE * x / LENGTH, 0.0, 1.0)}
    f = FACE * H0
    return structured_mesh([rectangle_patch(-0.5, -H0 / 2, 1, f, 2, 2, lambda u, v: (3, 0.0)),
                            rectangle_patch(-0.5, -H0 / 2 + f, 1, H0 - 2 * f, 2, 6, lambda u, v: (2, 0.0)),
                            rectangle_patch(-0.5, H0 / 2 - f, 1, f, 2, 2, lambda u, v: (1, 0.0))], mats, "Q8")


def beam_slab_energy(flexibility):
    gx, gw = np.polynomial.legendre.leggauss(12)
    x1, x2 = SLAB
    U = 0.0
    for t, w in zip(gx, gw):
        x = 0.5 * (x1 + x2) + 0.5 * (x2 - x1) * t
        F = sl.expm(T_RATE * (x - LENGTH)) @ np.array([0, 0, 0, 0, 1.0, 0])
        U += 0.5 * (x2 - x1) * w * 0.5 * F @ flexibility(x) @ F
    return U


def graded_case():
    C1 = SolidMaterial.isotropic(1.0, 0.0, 1.0).stiffness()

    def solved(x):
        m = strip_mesh(x)
        S = np.array([(GRADE / LENGTH) * C1 if m.material_ids[e] == 3 else np.zeros((6, 6))
                      for e in range(len(m.elements))])
        return SolidSectionAnalysis(m, stiffness_rates=S).flexibility

    ref = plane_stress_slab_energy()
    return {"reference": ref, "solved": beam_slab_energy(solved) / ref - 1,
            "prismatic": beam_slab_energy(lambda x: SolidSectionAnalysis(strip_mesh(x)).flexibility) / ref - 1}


# ------------------------------------------------------------------- 3: exact properties
def exact_cases():
    mesh = SectionMesh.rectangle(0.04, 0.02, 8, 4, ALU)
    top = np.array([mesh.nodes[c][:, 1].mean() > 0 for c in mesh.elements])
    heated = []
    for a in (0.3, 0.15):
        S = np.array([a * mesh.element_stiffness(e) if top[e] else np.zeros((6, 6)) for e in range(len(top))])
        an = SolidSectionAnalysis(mesh, stiffness_rates=S)
        r = an.hygrothermal(HygrothermalState(delta_temperature=100.0))
        s = np.array([q.stress for q in an.point_stresses(np.zeros(6), hygrothermal=r)])
        heated.append(float(np.abs(s).max() / (70e9 * 23e-6 * 100.0)))
    eta = 0.02
    damped = dataclasses.replace(CARBON, damping=DampingProperties.uniform(eta))
    mesh_at, rates = block(STEER_RATES[0])
    m = mesh_at(0.0)
    an = SolidSectionAnalysis(dataclasses.replace(m, materials={k: damped for k in m.materials}), angle_rates=rates)
    K = an.stiffness
    return {"heated": heated, "grading": [0.3, 0.15],
            "damping": float(np.abs(an.damping_matrix - eta * K).max() / (eta * np.abs(K).max()))}


def solve() -> dict:
    return {"steered": [steered_case(r) for r in STEER_RATES], "graded": graded_case(), "exact": exact_cases()}


def report(r: dict) -> None:
    print("Steered block, mid-span stresses against the 3D body (max error / peak):")
    print("  rate [deg/m]   first order   prismatic   change of the 6x6")
    for c in r["steered"]:
        print(f"  {c['rate']:12.0f}   {c['first']:11.1e}   {c['prismatic']:9.1e}   {c['stiffness change']:.1e}")
    g = r["graded"]
    print(f"\nGraded face strip, slab energy against plane stress: first order {g['solved']:+.1e}, "
          f"prismatic {g['prismatic']:+.1e}")
    e = r["exact"]
    print(f"Uniform heating of a graded section: stresses {e['heated'][0]:.1e} and {e['heated'][1]:.1e} "
          f"of E alpha dT at gradings 0.3 and 0.15 per metre")
    print(f"One loss factor on the steered block: damping - eta K = {e['damping']:.1e} of eta K")


def figures(r: dict) -> None:
    names = ["σ_xx", "σ_yy", "σ_zz", "τ_yz", "τ_xz", "τ_xy"]
    fig, axes = plt.subplots(1, len(r["steered"]), figsize=(9.0, 3.8), sharey=True)
    for ax, c in zip(axes, r["steered"]):
        z = np.array(c["z"]) * 1e3
        body = np.array(c["body"])
        for key, lab, col, mk in (("first line", "first order (dC/dx)", SERIES[0], "o"),
                                  ("prismatic line", "prismatic station", SERIES[1], "s")):
            ax.plot((np.array(c[key]) - body) / c["peak"], z, color=col, marker=mk, ms=3, label=lab)
        ax.axvline(0.0, color=REFERENCE, ls="--", lw=0.8)
        ax.set_xlabel(f"{names[c['component']]} − 3D body, / peak stress")
        ax.set_title(f"plies turning at {c['rate']:.0f} and {-c['rate'] / 2:.0f} deg/m", fontsize=9)
    axes[0].set_ylabel("z at mid-span, mid-width [mm]")
    axes[0].legend(fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "steered_block.png")


def check(r: dict) -> Checks:
    c = Checks("62 steered and graded layups")
    s1, s2 = r["steered"]
    c.true("steered 10 deg/m: first order within 2.5e-3 of the 3D body", s1["first"] < 2.5e-3,
           ref="3D body along the span", value=s1["first"])
    c.true("steered 10 deg/m: first order at least 5 times closer than the prismatic station",
           s1["first"] < 0.2 * s1["prismatic"], ref="3D body along the span", value=s1["first"] / s1["prismatic"])
    c.true("steered: the error left grows faster than the rate (second order)", s2["first"] > 3.0 * s1["first"],
           ref="3D body along the span", value=s2["first"] / s1["first"])
    g = r["graded"]
    c.close("graded face: slab energy against plane stress", g["solved"], 0.0, 3e-6, ref="plane-stress FE", scale=1.0)
    c.true("graded face: the prismatic station misses over 1e-4", abs(g["prismatic"]) > 1e-4, ref="plane-stress FE",
           value=abs(g["prismatic"]))
    e = r["exact"]
    c.true("uniform heating of a graded section: stresses below 1e-4 of E alpha dT", e["heated"][0] < 1e-4,
           ref="free expansion", value=e["heated"][0])
    c.close("uniform heating: stresses second order in the grading", e["heated"][0] / e["heated"][1], 4.0, 0.1,
            ref="free expansion")
    c.close("one loss factor on a steered section: damping = eta K", e["damping"], 0.0, 1e-9,
            ref="correspondence principle", scale=1.0)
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
