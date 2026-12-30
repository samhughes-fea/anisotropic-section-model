"""Taper: the coupling that a tapered section gains, by three models, against closed forms and
plane-stress elasticity.

A tapered beam is not a row of prismatic sections. Its inclined walls and fibres carry part
of the shear force, so the same forces strain it differently (R9). ASM has three models of
that, all station by station from two cuts a short distance apart:

- **Resal**, the rigid section (``SectionTaper.coupling`` and ``shear``, R9.4): the stretch of
  each inclined fibre under the shear strains, with the section's warping that of the prismatic
  one. Exact where the webs carry no bending (R9.5). It was all that ``with_taper`` added
  before contract 3.26.
- **First order** (``section_taper``, ``solid_section_taper`` and ``SectionAnalysis.with_taper``,
  R9 section 3.11): the section solved on its tapered beam, to first order in the taper.
- **Solved** (``SolidSectionAnalysis.between`` or ``taper_rates=``, R9 section 3.5): the
  2D section's warping solved on the tapered beam at the full slope.

This example checks each where an answer is known, and measures where they part:

1. **A thin box of varying depth.** Resal against the closed form (R9.5): the bending-shear
   coupling ``(h'/h) EI``, its square on the shear stiffness, and the webs' shear strain of the
   tapered-beam formula, ``(F_X + (h'/h) M_Y) / GA``. The first order's coupling, of thin walls,
   is 7 % larger, and so is the 2D section's of part 4.
2. **A homogeneous tapered strip** against a plane-stress model of the whole cantilever.
   The solved stations have its strain energy to about 1e-7 and the first order to 3e-5 to 4e-4;
   the prismatic stations and Resal both miss by about 1e-3, and Resal's coupling is twice the true one.
3. **A layered strip** (stiff faces, softer core). The solved stations have its energy to
   2e-7 down to a core of a tenth of the faces' modulus and miss 0.6 % of the taper's effect
   on a core of a hundredth, a second-order remainder (they missed 4 to 6 % before #150 was
   fixed); Resal misses 2 to 77 %, the first order 0.3 to 10 %.
4. **Boxes with different webs.** The solved coupling against Resal: within 1.3 % on boxes
   whose webs are thinner than their caps, 2 to 7 % above on the other aluminium and UD
   boxes, and 19 % above on [0/45/−45] caps with [45/−45/0] webs, whose walls couple extension and shear,
   which Resal's fibre model leaves out. The first order has it to 0.01 %.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import scipy.linalg as sl  # noqa: E402
import scipy.sparse as sp  # noqa: E402
import scipy.sparse.linalg as spla  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh  # noqa: E402
from anisotropic_section_model.solid.taper import solid_section_taper  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.section_analysis import T_RATE, ThinWalledSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled.taper import SectionTaper, section_taper  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

BOX_B, BOX_H = 0.3, 0.15            # box: width, depth on the mid-line [m]
T = 2e-3                            # wall thickness [m]
DX = 1e-3                           # distance between the two cuts [m]
#: frame B: strains (gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z), forces (F_X, F_Y, N, M_X, M_Y, M_Z)
G_X, K_Y = 0, 4
#: the strip: depth H0 at the clamp, length LENGTH, the slab whose energy is compared
H0, LENGTH, SLAB = 1.0, 6.0, (1.5, 4.5)
STRIP_TAPERS = (0.0625, 0.125, 0.25)  # depth lost over the length, over H0
FACE = 0.1                          # layered strip: each face's share of the depth
CORES = (1.0, 0.5, 0.1, 0.01)       # layered strip: core modulus over the faces'
LAYER_TAPER = 0.125


# ----------------------------------------------------------------------------- 1: thin box
def box(h, b=BOX_B):
    """Box in the engine's (y, z): width b along y, depth h along z; walls 1 the caps, 2 the webs."""
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    return MidlineGeometry(pts, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 2),
                                 MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 2)])


def thin_box_results(lib):
    al = lib.get("Al-6061-T6")
    E = al.elastic.E1
    lam = WallLaminate.from_laminate(Laminate.from_angles(al, [0], T))
    lams = {1: lam, 2: lam}
    b, h = BOX_B, BOX_H
    sa = SectionAnalysis.from_thin_walled(ThinWalledSectionAnalysis(box(h), lams))
    K0 = sa.stiffness
    EI_mid = E * (2 * b * T * (h / 2) ** 2 + 2 * T * h**3 / 12)   # on the mid-line, as (R9.4) integrates
    out = {"E": E, "EI_YY mid-line": EI_mid, "K0": K0.tolist(), "cases": []}
    forces = np.array([1e3, 0, 0, 0, 5e3, 0])
    for hp in (-0.005, -0.02, -0.05):
        whole = section_taper(box(h - hp * DX / 2), box(h + hp * DX / 2), lams, DX)
        tp = SectionTaper(whole.coupling, whole.shear)          # the rigid section's share
        st = sa.with_taper(tp)
        dK = st.stiffness - K0
        g = np.linalg.solve(st.stiffness, forces)
        g0 = np.linalg.solve(K0, forces)
        out["cases"].append({
            "h'": hp, "h'/h": hp / h, "first order / Resal": (sa.with_taper(whole).stiffness - K0)[K_Y, G_X] / dK[K_Y, G_X],
            "dK kY gX": dK[K_Y, G_X], "dK gX gX": dK[G_X, G_X],
            "dK others": float(np.abs(np.delete(np.delete(dK, [G_X, K_Y], 0), [G_X, K_Y], 1)).max()),
            "gamma_X": g[G_X], "gamma_X prismatic": g0[G_X],
            "gamma_X closed form": (forces[0] + hp / h * forces[K_Y]) / K0[G_X, G_X]})
    out["forces"] = forces.tolist()
    return out


# ----------------------------------------------------------------------------- 2, 3: strips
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


def plane_stress_slab_energy(h, modulus, nx=48, nz=10):
    """Strain energy in ``SLAB`` of a strip of depth ``h(x)``, unit thickness, clamped at
    ``x = 0`` with a unit parabolic shear load at ``x = LENGTH``: plane stress, nu = 0, Q8.
    ``modulus(eta)`` is E across the depth (eta from -1 to 1, scaling with h); G = E / 2."""
    X, Et = np.linspace(0, LENGTH, 2 * nx + 1), np.linspace(-1, 1, 2 * nz + 1)
    idx = -np.ones((X.size, Et.size), int)
    xy = []
    for i in range(X.size):
        for j in range(Et.size):
            if i % 2 == 0 or j % 2 == 0:
                idx[i, j] = len(xy)
                xy.append((X[i], Et[j] * h(X[i]) / 2))
    xy = np.array(xy)
    els, mods = [], []
    for i in range(0, 2 * nx, 2):
        for j in range(0, 2 * nz, 2):
            els.append([idx[i, j], idx[i + 2, j], idx[i + 2, j + 2], idx[i, j + 2], idx[i + 1, j],
                        idx[i + 2, j + 1], idx[i + 1, j + 2], idx[i, j + 1]])
            mods.append(modulus(0.5 * (Et[j] + Et[j + 2])))
    g, gw = np.polynomial.legendre.leggauss(3)

    def bmat(conn, a, b):
        _, dN = _q8(a, b)
        J = dN.T @ xy[conn]
        d = dN @ np.linalg.inv(J).T
        B = np.zeros((3, 16))
        B[0, 0::2], B[1, 1::2], B[2, 0::2], B[2, 1::2] = d[:, 0], d[:, 1], d[:, 1], d[:, 0]
        return B, np.linalg.det(J)

    rows, cols, vals = [], [], []
    for conn, E in zip(els, mods):
        Dm = np.diag([E, E, E / 2])
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        Ke = np.zeros((16, 16))
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj = bmat(conn, a, b)
                Ke += wa * wb * dj * B.T @ Dm @ B
        r, c = np.meshgrid(dofs, dofs, indexing="ij")
        rows += list(r.ravel())
        cols += list(c.ravel())
        vals += list(Ke.ravel())
    n = 2 * len(xy)
    K = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    f = np.zeros(n)
    hL = h(LENGTH)
    for j in range(0, 2 * nz, 2):
        conn = np.array([idx[2 * nx, j], idx[2 * nx, j + 1], idx[2 * nx, j + 2]])
        for a, wa in zip(g, gw):
            Nl = np.array([0.5 * a * (a - 1), 1 - a * a, 0.5 * a * (a + 1)])
            z = Nl @ xy[conn, 1]
            dz = np.array([a - 0.5, -2 * a, a + 0.5]) @ xy[conn, 1]
            f[2 * conn + 1] += wa * Nl * 1.5 / hL * (1 - (2 * z / hL) ** 2) * dz
    fixed = np.ravel([[2 * idx[0, j], 2 * idx[0, j] + 1] for j in range(Et.size)])
    free = np.setdiff1d(np.arange(n), fixed)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    U = 0.0
    for conn, E in zip(els, mods):
        if not SLAB[0] <= xy[conn, 0].mean() <= SLAB[1]:
            continue
        Dm = np.diag([E, E, E / 2])
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj = bmat(conn, a, b)
                e = B @ u[dofs]
                U += 0.5 * wa * wb * dj * e @ Dm @ e
    return U


def beam_slab_energy(flexibility):
    """``1/2 int F^T S(x) F dx`` over ``SLAB`` for the unit tip shear (engine order)."""
    gx, gw = np.polynomial.legendre.leggauss(12)
    x1, x2 = SLAB
    U = 0.0
    for t, w in zip(gx, gw):
        x = 0.5 * (x1 + x2) + 0.5 * (x2 - x1) * t
        F = sl.expm(T_RATE * (x - LENGTH)) @ np.array([0, 0, 0, 0, 1.0, 0])
        U += 0.5 * (x2 - x1) * w * 0.5 * F @ flexibility(x) @ F
    return U


def strip_mesh(h, core=None):
    """Unit-width strip of depth h along the mesh's z: one material, or faces (E = 1) on a core."""
    if core is None:
        return SectionMesh.rectangle(1.0, h, 2, 12, SolidMaterial.isotropic(1.0, 0.0, 1.0))
    mats = {1: SolidMaterial.isotropic(1.0, 0.0, 1.0), 2: SolidMaterial.isotropic(core, 0.0, 1.0)}
    f = FACE * h
    return structured_mesh([rectangle_patch(-0.5, -h / 2, 1, f, 2, 2, lambda u, v: (1, 0.0)),
                            rectangle_patch(-0.5, -h / 2 + f, 1, h - 2 * f, 2, 8, lambda u, v: (2, 0.0)),
                            rectangle_patch(-0.5, h / 2 - f, 1, f, 2, 2, lambda u, v: (1, 0.0))], mats, "Q8")


def strip_case(taper, core=None):
    def h(x):
        return H0 * (1 - taper * x / LENGTH)

    hp = -taper * H0 / LENGTH

    def rates(m, x):
        V = np.zeros_like(m.nodes)
        V[:, 1] = m.nodes[:, 1] * hp / h(x)
        return V

    def solved(x):
        m = strip_mesh(h(x), core)
        return SolidSectionAnalysis(m, taper_rates=rates(m, x)).flexibility

    def prismatic(x):
        return SolidSectionAnalysis(strip_mesh(h(x), core)).flexibility

    def with_taper(x, rigid):
        tp = solid_section_taper(strip_mesh(h(x - 1e-3), core), strip_mesh(h(x + 1e-3), core), 2e-3)
        if rigid:
            tp = SectionTaper(tp.coupling, tp.shear)
        return np.linalg.inv(SolidSectionAnalysis(strip_mesh(h(x), core)).stiffness + tp._engine_matrix())

    if core is None:
        ref = plane_stress_slab_energy(h, lambda eta: 1.0)
    else:
        ref = plane_stress_slab_energy(h, lambda eta: 1.0 if abs(eta) > 1 - 2 * FACE else core)
    # the coupling at mid-length: solved against the two others
    x = 0.5 * LENGTH
    a, b = strip_mesh(h(x - DX / 2), core), strip_mesh(h(x + DX / 2), core)
    an = SolidSectionAnalysis.between(a, b, DX)
    d = an.stiffness - SolidSectionAnalysis(an.mesh).stiffness
    tp = solid_section_taper(a, b, DX)
    return {"taper": taper, "h'/h at mid-length": hp / h(x), "reference": ref,
            "solved": beam_slab_energy(solved) / ref - 1, "prismatic": beam_slab_energy(prismatic) / ref - 1,
            "Resal": beam_slab_energy(lambda x: with_taper(x, True)) / ref - 1,
            "first order": beam_slab_energy(lambda x: with_taper(x, False)) / ref - 1,
            "coupling solved / Resal": d[1, 4] / tp.coupling[1, 1], "coupling solved / first order": d[1, 4] / tp._engine_matrix()[1, 4]}


def strip_results():
    return {"homogeneous": [strip_case(t) for t in STRIP_TAPERS],
            "layered": [strip_case(LAYER_TAPER, core=c) | {"core": c} for c in CORES]}


# ----------------------------------------------------------------------------- 4: boxes
def box_ratio(lams, b, h, hp):
    a = SectionMesh.from_thin_walled(box(h - hp * DX / 2, b), lams, elements_along=6)
    e = SectionMesh.from_thin_walled(box(h + hp * DX / 2, b), lams, elements_along=6)
    an = SolidSectionAnalysis.between(a, e, DX)
    d = an.stiffness - SolidSectionAnalysis(an.mesh).stiffness
    tp = solid_section_taper(a, e, DX)
    return d[1, 4] / tp.coupling[1, 1], d[1, 4] / tp._engine_matrix()[1, 4]


def box_results(lib):
    al, cf = lib.get("Al-6061-T6"), lib.get("T300/5208")

    def wl(mat, angles, t):
        return WallLaminate.from_laminate(Laminate.from_angles(mat, angles, t))

    cases = [
        ("aluminium, webs 2 mm", {1: wl(al, [0], 2e-3), 2: wl(al, [0], 2e-3)}, BOX_B, BOX_H),
        ("aluminium, walls 0.5 mm", {1: wl(al, [0], 0.5e-3), 2: wl(al, [0], 0.5e-3)}, BOX_B, BOX_H),
        ("aluminium, webs 0.5 mm", {1: wl(al, [0], 2e-3), 2: wl(al, [0], 0.5e-3)}, BOX_B, BOX_H),
        ("aluminium, webs 0.2 mm", {1: wl(al, [0], 2e-3), 2: wl(al, [0], 0.2e-3)}, BOX_B, BOX_H),
        ("aluminium 0.2 x 0.12, 0.5 mm", {1: wl(al, [0], 0.5e-3), 2: wl(al, [0], 0.5e-3)}, 0.2, 0.12),
        ("CFRP UD caps and webs", {1: wl(cf, [0] * 4, 0.5e-3), 2: wl(cf, [0] * 4, 0.5e-3)}, BOX_B, BOX_H),
        ("CFRP UD caps, ±45 webs", {1: wl(cf, [0] * 4, 0.5e-3), 2: wl(cf, [45, -45, -45, 45], 0.5e-3)}, BOX_B, BOX_H),
        ("CFRP [0/45/-45] caps, [45/-45/0] webs", {1: wl(cf, [0, 45, -45], 0.25e-3), 2: wl(cf, [45, -45, 0], 0.375e-3)},
         0.2, 0.12),
    ]
    out = []
    for name, lams, b, h in cases:
        ratios = {f"{hh:g}": box_ratio(lams, b, h, hh * h) for hh in (-0.1, -0.01, -0.001)}
        out.append({"box": name, "b": b, "h": h, "ratio": {k: v[0] for k, v in ratios.items()},
                    "first order": {k: v[1] for k, v in ratios.items()}})
    return out


def solve():
    lib = create_default_library()
    return {"thin box": thin_box_results(lib), "strips": strip_results(), "boxes": box_results(lib)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("42 taper")
    tb = r["thin box"]
    EI = tb["EI_YY mid-line"]
    for cs in tb["cases"]:
        q = cs["h'/h"]
        tag = f"h'/h = {q:.3f}"
        c.close(f"thin box {tag}: dK(kappa_Y, gamma_X) = -(h'/h) EI_YY", cs["dK kY gX"], -q * EI, 1e-9, "R9.5")
        c.close(f"thin box {tag}: dK(gamma_X, gamma_X) = (h'/h)^2 EI_YY", cs["dK gX gX"], q * q * EI, 1e-9, "R9.5")
        c.close(f"thin box {tag}: no other term changes", cs["dK others"], 0.0, 1e-12, "R9.4", scale=EI)
        c.close(f"thin box {tag}: web shear strain (F_X + (h'/h) M_Y) / GA", cs["gamma_X"], cs["gamma_X closed form"],
                5e-3 * abs(q) / 0.33, "Megson, tapered beam")
    for s in r["strips"]["homogeneous"]:
        tag = f"strip, taper {s['taper']:g}"
        c.close(f"{tag}: solved stations, slab energy", s["solved"], 0.0, 1e-6, "plane-stress FE", scale=1.0)
        c.true(f"{tag}: prismatic stations miss it by over 4e-4", abs(s["prismatic"]) > 4e-4, "plane-stress FE",
               s["prismatic"])
        c.true(f"{tag}: Resal misses it by over 4e-4", abs(s["Resal"]) > 4e-4, "plane-stress FE", s["Resal"])
        c.close(f"{tag}: solved coupling is half Resal's", s["coupling solved / Resal"], 0.5, 2e-3, "R9 3.5")
        c.close(f"{tag}: solved coupling is the first order's", s["coupling solved / first order"], 1.0, 2e-3, "R9 3.11")
        c.true(f"{tag}: the first order misses the energy by under a fifth of what Resal does",
               abs(s["first order"]) < 0.2 * abs(s["Resal"]), "plane-stress FE", s["first order"])
    for s in r["strips"]["layered"]:
        tag = f"layered strip, core E {s['core']:g}"
        missed = abs(s["solved"] / s["prismatic"])
        if s["core"] >= 0.1:
            c.close(f"{tag}: solved stations, slab energy", s["solved"], 0.0, 1e-5, "plane-stress FE", scale=1.0)
        else:
            # a soft core: the remainder is second order in the taper (#150 was a first-order gap of 6 %)
            c.true(f"{tag}: solved misses under 1 % of the taper's effect", missed < 1e-2, "plane-stress FE",
                   missed)
    for bx in r["boxes"]:
        q = bx["ratio"]
        c.true(f"box {bx['box']}: solved coupling within 25 % of Resal at h'/h = -0.01", 0.75 < q["-0.01"] < 1.25,
               "R9.5", q["-0.01"])
        c.close(f"box {bx['box']}: solved/Resal the same at h'/h = -0.01 and -0.001 (first order)", q["-0.01"],
                q["-0.001"], 5e-3, "R9 3.5")
        c.close(f"box {bx['box']}: solved coupling is the first order's at h'/h = -0.001", bx["first order"]["-0.001"], 1.0,
                1e-3, "R9 3.11")
    thin = {bx["box"]: bx["ratio"]["-0.001"] for bx in r["boxes"]}
    c.close("box with 0.2 mm webs: solved coupling within 1 % of Resal", thin["aluminium, webs 0.2 mm"], 1.0, 1e-2,
            "R9.5, caps only")
    al = {bx["box"]: bx["ratio"] for bx in r["boxes"]}
    c.close("thin box: the thin walls' first order over Resal is the 2D section's solved one over its own",
            tb["cases"][0]["first order / Resal"], thin["aluminium, webs 2 mm"], 1e-2, "code to code")
    c.close("aluminium box: solved/Resal the same for 2 and 0.5 mm walls",
            al["aluminium, webs 2 mm"]["-0.001"], al["aluminium, walls 0.5 mm"]["-0.001"], 1e-3, "first order")
    return c


# ----------------------------------------------------------------------------- figures, report
def figures(r):
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8), gridspec_kw={"width_ratios": [1, 1, 1.25]})
    hom = r["strips"]["homogeneous"]
    tp = [s["taper"] for s in hom]
    for key, col, mk in (("prismatic", SERIES[0], "o"), ("Resal", SERIES[1], "s"), ("first order", SERIES[3], "D"), ("solved", SERIES[2], "^")):
        ax[0].loglog(tp, [max(abs(s[key]), 1e-9) for s in hom], marker=mk, color=col, label=key)
    ax[0].set_xlabel("taper: depth lost over the length / H0")
    ax[0].set_ylabel("|slab energy / plane-stress FE - 1|")
    ax[0].set_title("Homogeneous tapered strip")
    ax[0].legend(frameon=False)

    lay = r["strips"]["layered"]
    cores = [s["core"] for s in lay]
    for key, col, mk in (("Resal", SERIES[1], "s"), ("first order", SERIES[3], "D"), ("solved", SERIES[2], "^")):
        ax[1].semilogx(cores, [100 * abs(s[key] / s["prismatic"]) for s in lay], marker=mk, color=col, label=key)
    ax[1].axhline(100.0, color=REFERENCE, ls="--", lw=1)
    ax[1].text(0.3, 103, "prismatic stations", color=TEXT_SECONDARY, fontsize=9)
    ax[1].set_xlabel("core modulus / face modulus")
    ax[1].set_ylabel("error, % of the taper's effect")
    ax[1].set_title(f"Layered strip, taper {LAYER_TAPER:g}")
    ax[1].set_ylim(0, 130)
    ax[1].invert_xaxis()
    ax[1].legend(frameon=False, loc="center left")

    boxes = r["boxes"]
    y = np.arange(len(boxes))
    ax[2].barh(y, [bx["ratio"]["-0.01"] for bx in boxes], color=SERIES[0])
    ax[2].axvline(1.0, color=REFERENCE, ls="--", lw=1)
    ax[2].set_yticks(y, [bx["box"] for bx in boxes], fontsize=8)
    ax[2].invert_yaxis()
    ax[2].set_xlim(0.8, 1.05)
    ax[2].set_xlabel("solved coupling / Resal (R9.5), h'/h = 0.01")
    ax[2].set_title("Boxes")
    fig.tight_layout()
    save(fig, __file__, "taper.png")


def report(r):
    tb = r["thin box"]
    print("1. Thin box, Resal against (R9.5)")
    for cs in tb["cases"]:
        rate = cs["h'/h"]
        print(f"   h'/h {rate:+.3f}: dK(kY,gX) {cs['dK kY gX']:.4e} (closed {-rate * tb['EI_YY mid-line']:.4e}),"
              f" gamma_X {cs['gamma_X']:.4e} (closed {cs['gamma_X closed form']:.4e}, prismatic {cs['gamma_X prismatic']:.4e}), first order / Resal {cs['first order / Resal']:.4f}")
    print("2. Homogeneous strip, slab energy error against plane-stress FE")
    for s in r["strips"]["homogeneous"]:
        print(f"   taper {s['taper']:<6g} solved {s['solved']:+.2e}  prismatic {s['prismatic']:+.2e}  Resal {s['Resal']:+.2e}"
              f"  first order {s['first order']:+.2e}"
              f"  coupling solved/Resal {s['coupling solved / Resal']:.4f}, /first order {s['coupling solved / first order']:.4f}")
    print("3. Layered strip")
    for s in r["strips"]["layered"]:
        print(f"   core {s['core']:<5g} solved {s['solved']:+.2e}  prismatic {s['prismatic']:+.2e}  Resal {s['Resal']:+.2e}"
              f"  first order {s['first order']:+.2e}"
              f"  solved misses {100 * abs(s['solved'] / s['prismatic']):.1f} % of the taper's effect")
    print("4. Boxes: solved coupling / Resal at h'/h = -0.1, -0.01, -0.001, and / first order")
    for bx in r["boxes"]:
        print(f"   {bx['box']:<40s} " + "  ".join(f"{q:.4f}" for q in [*bx["ratio"].values(), *bx["first order"].values()]))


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
