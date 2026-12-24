"""Second-order section terms: the trapeze (Wagner) effect, the quartic axial term, GBT
geometric terms and Brazier flattening, against closed forms.

A beam code that follows a blade under large deflection, buckles it, or stiffens it under
a preload needs more from a section than its stiffness: the work its stresses do through
quadratic strains (R11). Each term is an integral over one section, so ASM computes it;
the solves along the span that use it are 1d-fem's. This example checks every term on
sections with a closed form:

1. **The trapeze effect.** An axial force N stiffens the twist by the Wagner term
   ``W = int sigma r^2 dA``, which for a homogeneous section is ``N I_p / A``. The
   torsional stiffness under an axial stress sigma becomes ``G J_t + sigma I_p``: by a
   little for a closed section, by orders of magnitude for an open one, because their
   ``I_p / J_t`` differ by that much (example 12). Checked on a cruciform, an I-beam, a box,
   a tube and a solid rectangle (``geometric_terms``).
2. **The Wagner coefficient of a monosymmetric section.** Under a bending moment the same
   integral is ``-M_Y int X r^2 dA / I_YY`` about the reference axis: the term of lateral-
   torsional buckling. Checked on a T-section, with the stress moments ``S_X`` and ``S_Y``.
3. **The quartic term.** ``axial_points`` is a quadrature of the axial stiffness,
   ``sum k f = int E f dA``, exact up to the fourth powers the moderate-rotation energy
   needs. Checked monomial by monomial on a box and a solid rectangle.
4. **GBT geometric terms.** Under a uniform axial strain the walls carry ``N_xx = E t``
   everywhere, so the geometric matrix of every cross-section mode is ``E / rho`` times
   its in-plane mass, and those of the rigid motions are ``EA`` and ``EA I_p / A``
   (``gbt_geometric_terms``). These are the matrices of local and distortional buckling.
5. **Brazier flattening.** A long tube bent to a uniform curvature kappa ovalises by
   ``zeta = (1 - nu^2) kappa^2 R^4 / t^2`` and its bending stiffness falls by
   ``1.5 zeta`` (Brazier 1927). The section's Brazier terms (``gbt_brazier_terms``), with
   its distortional modes free, give both at small zeta; at larger zeta they part from
   Brazier's series, which keeps higher-order terms.
6. **The same terms on a mode basis.** A mode basis of the tube meshed in 2D
   (``solid_mode_basis(brazier=True)``, the solid-GBT and the spectral kinds) gives
   Brazier's ovalisation and stiffness drop the same way, with every non-rigid field free.
   Its general geometric tensor (``geometric_tensor=True``, the geometric stiffness of
   each unit state of ``[q'; q]``) holds the geometric stiffness per unit section force,
   contracted with the amplitudes of the Saint-Venant states (R17 section 3.9).

Buckling loads, which need a half-wavelength or a span, are 1d-fem's (the GBT signature
curve, linear buckling, the corotational Brazier element).
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
from scipy.optimize import minimize  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model import ThinWalledSection  # noqa: E402
from anisotropic_section_model.section_analysis import SectionAnalysis  # noqa: E402
from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"

T = 2e-3                      # wall thickness [m]
STRIP_B = 0.2                 # cruciform: width of each of its two strips
I_B, I_H = 0.1, 0.2           # I-beam and T-section: flange width, depth
BOX_B, BOX_H = 0.3, 0.15      # box: width (Y), depth (X) on the mid-line
TUBE_R, TUBE_N = 0.1, 48      # tube: mid-line radius, walls
RECT_B, RECT_H = 0.2, 0.05    # solid rectangle
N_MODES = 4                   # cross-section modes carried
#: forces and strains, frame B (axes.FORCES and axes.STRAINS)
N, M_X, M_Y = 2, 3, 4
W_ROW, SX_ROW, SY_ROW = 3, 1, 2


# ----------------------------------------------------------------------------- sections
def segments(a, b, n, lam):
    a, b = np.asarray(a, float), np.asarray(b, float)
    p = [a + (b - a) * k / n for k in range(n + 1)]
    return [(p[k], p[k + 1], lam) for k in range(n)]


def wall_sections(lam):
    """Thin-walled sections in frame B, (X, Y), centroid at the origin. Each with its walls
    as (start, end) for the closed-form line integrals."""
    b, h = BOX_B, BOX_H
    c = ((-h / 2, -b / 2), (-h / 2, b / 2), (h / 2, b / 2), (h / 2, -b / 2))
    th = np.linspace(0.0, 2 * np.pi, TUBE_N + 1)
    ring = np.c_[TUBE_R * np.cos(th), TUBE_R * np.sin(th)]
    xt = -(I_H * (-I_H / 2)) / (I_B + I_H)        # T: flange at X = xt, web down to xt - I_H; centroid at 0
    walls = {
        "cruciform": [((0.0, -STRIP_B / 2), (0.0, 0.0)), ((0.0, 0.0), (0.0, STRIP_B / 2)),
                      ((-STRIP_B / 2, 0.0), (0.0, 0.0)), ((0.0, 0.0), (STRIP_B / 2, 0.0))],
        "I-beam": [((I_H / 2, -I_B / 2), (I_H / 2, I_B / 2)), ((-I_H / 2, -I_B / 2), (-I_H / 2, I_B / 2)),
                   ((-I_H / 2, 0.0), (I_H / 2, 0.0))],
        "box": [(c[0], c[1]), (c[1], c[2]), (c[2], c[3]), (c[3], c[0])],
        "tube": [(tuple(ring[k]), tuple(ring[k + 1])) for k in range(TUBE_N)],
        "T-section": [((xt, -I_B / 2), (xt, 0.0)), ((xt, 0.0), (xt, I_B / 2)), ((xt, 0.0), (xt - I_H, 0.0))],
    }
    secs = {}
    for name, ws in walls.items():
        n = 1 if name == "tube" else 16
        secs[name] = ThinWalledSection.from_segments(sum((segments(a, e, n, lam) for a, e in ws), []))
    return secs, walls


def wall_integral(walls, f, t=T, n=4):
    """int f(X, Y) dA over thin walls on their mid-lines (Gauss-Legendre, exact to degree 2n - 1)."""
    x, w = np.polynomial.legendre.leggauss(n)
    total = 0.0
    for a, e in walls:
        a, e = np.asarray(a, float), np.asarray(e, float)
        L = float(np.linalg.norm(e - a))
        for xi, wi in zip(x, w):
            p = a + (e - a) * (xi + 1) / 2
            total += wi * L / 2 * t * f(p[0], p[1])
    return total


def thick_integral(walls, f, t=T):
    """int f dA over thin walls with their thickness: each wall a strip of width t about its
    mid-line (3-point Gauss through the thickness, exact for the cubics and quartics here)."""
    xg, wg = np.polynomial.legendre.leggauss(3)
    total = 0.0
    for a, e in walls:
        a, e = np.asarray(a, float), np.asarray(e, float)
        d = (e - a) / np.linalg.norm(e - a)
        nrm = np.array([-d[1], d[0]])
        for xi, wi in zip(xg, wg):
            off = xi * t / 2 * nrm
            total += wi / 2 * wall_integral([(a + off, e + off)], f, t=t)
    return total


# ----------------------------------------------------------------------------- 1, 2: Wagner
def wagner_results(lib):
    al = lib.get("Al-6061-T6")
    E, G = al.elastic.E1, al.elastic.G12
    lam = Laminate.from_angles(al, [0], T)
    secs, walls = wall_sections(lam)
    out = {"E": E, "G": G, "sections": {}}
    for name, sec in secs.items():
        sa = SectionAnalysis.from_thin_walled(sec.analysis)
        g = sa.geometric_terms
        A = wall_integral(walls[name], lambda X, Y: 1.0)
        Ip = wall_integral(walls[name], lambda X, Y: X * X + Y * Y)
        Iyy = wall_integral(walls[name], lambda X, Y: X * X)
        Ixx = wall_integral(walls[name], lambda X, Y: Y * Y)
        out["sections"][name] = {
            "engine": "thin-walled", "W per N": g[W_ROW, N], "I_p / A": Ip / A,
            "GJ": sec.GJ, "I_p": Ip,
            "W per M_Y": g[W_ROW, M_Y],
            "W per M_Y exact": -thick_integral(walls[name], lambda X, Y: X * (X * X + Y * Y))
            / thick_integral(walls[name], lambda X, Y: X * X),
            "W per M_Y mid-line": -wall_integral(walls[name], lambda X, Y: X * (X * X + Y * Y)) / Iyy,
            "W per M_X": g[W_ROW, M_X], "W per M_X exact": wall_integral(walls[name], lambda X, Y: Y * (X * X + Y * Y)) / Ixx,
            "S_X per M_Y": g[SX_ROW, M_Y], "S_Y per M_X": g[SY_ROW, M_X], "N per N": g[0, N],
            "centroid": list(sec.centroid)}
    # a solid rectangle: W / N = (b^2 + h^2) / 12
    mat = {1: SolidMaterial.from_material_card(al)}
    b, h = RECT_B, RECT_H
    mesh = structured_mesh([rectangle_patch(-b / 2, -h / 2, b, h, 32, 8, lambda u, v: (1, 0.0))], mat, "Q8")
    solid = SolidSectionAnalysis(mesh)
    sa = SectionAnalysis.from_solid(solid)
    out["sections"]["solid rectangle"] = {"engine": "solid", "W per N": sa.geometric_terms[W_ROW, N],
                                          "I_p / A": (b * b + h * h) / 12, "GJ": sa.stiffness[5, 5],
                                          "I_p": b * h * (b * b + h * h) / 12}
    return out


# ----------------------------------------------------------------------------- 3: quartic
MONOMIALS = [(p, q) for d in range(5) for p in range(d + 1) for q in [d - p]]


def quartic_results(lib):
    al = lib.get("Al-6061-T6")
    E = al.elastic.E1
    lam = Laminate.from_angles(al, [0], T)
    secs, walls = wall_sections(lam)
    out = {}
    box = SectionAnalysis.from_thin_walled(secs["box"].analysis).axial_points
    # the thin-walled points sit on the walls' mid-lines: the reference is the mid-line integral
    out["box"] = {f"{p}{q}": [float(np.sum(box[:, 2] * box[:, 0] ** p * box[:, 1] ** q)),
                              E * wall_integral(walls["box"], lambda X, Y, p=p, q=q: X**p * Y**q)] for p, q in MONOMIALS}
    out["box thickness"] = {"EI_YY mid-line": E * wall_integral(walls["box"], lambda X, Y: X * X),
                            "EI_YY with t": E * thick_integral(walls["box"], lambda X, Y: X * X)}
    out["scale"] = {"box": E * T * 2 * (BOX_B + BOX_H), "box L": BOX_B,
                    "solid rectangle": E * RECT_B * RECT_H, "solid rectangle L": RECT_B}
    mat = {1: SolidMaterial.from_material_card(al)}
    b, h = RECT_B, RECT_H
    mesh = structured_mesh([rectangle_patch(-b / 2, -h / 2, b, h, 16, 4, lambda u, v: (1, 0.0))], mat, "Q8")
    pts = SectionAnalysis.from_solid(SolidSectionAnalysis(mesh)).axial_points

    def rect(p, q):
        # the mesh's (x, y) = (Y, X): X spans h, Y spans b
        ix = 0.0 if p % 2 else 2 * (h / 2) ** (p + 1) / (p + 1)
        iy = 0.0 if q % 2 else 2 * (b / 2) ** (q + 1) / (q + 1)
        return E * ix * iy

    out["solid rectangle"] = {f"{p}{q}": [float(np.sum(pts[:, 2] * pts[:, 0] ** p * pts[:, 1] ** q)), rect(p, q)]
                              for p, q in MONOMIALS}
    return out


# ----------------------------------------------------------------------------- 4: GBT geometric
def gbt_results(lib):
    al = lib.get("Al-6061-T6")
    E, rho = al.elastic.E1, al.density
    lam = Laminate.from_angles(al, [0], T)
    secs, walls = wall_sections(lam)
    sa = SectionAnalysis.from_thin_walled(secs["box"].analysis, gbt_modes=N_MODES)
    X, _ = sa.gbt_geometric_terms(N_MODES)
    K, Mg = sa.gbt_matrices(N_MODES)
    E_strain = np.zeros(K.shape[0])
    E_strain[N] = 1.0                                   # unit axial strain
    Xe = np.einsum("ije,e->ij", X, E_strain)
    # the mass rows of q = [u_X, u_Y, theta_Z, a(M)]
    iq = np.r_[0, 1, 5, 6 + sa.gbt_sv_modes + np.arange(N_MODES)]
    Mq = Mg[np.ix_(iq, iq)]
    a_mass = np.diag(Mq)[3:]
    A = wall_integral(walls["box"], lambda X_, Y_: 1.0)
    Ip = wall_integral(walls["box"], lambda X_, Y_: X_ * X_ + Y_ * Y_)
    return {"rigid": np.diag(Xe)[:3].tolist(), "rigid exact": [E * A, E * A, E * Ip],
            "modes": np.diag(Xe)[3:].tolist(), "modes exact": (E / rho * a_mass).tolist(),
            "against (E / rho) M": float(np.max(np.abs(Xe - E / rho * Mq))), "EA": E * A,
            "off diagonal": float(np.max(np.abs(Xe - np.diag(np.diag(Xe))))),
            "geometric_terms W per N": float(sa.geometric_terms[W_ROW, N]), "I_p / A": Ip / A}


# ----------------------------------------------------------------------------- 5: Brazier
def brazier_results(lib):
    al = lib.get("Al-6061-T6")
    E, nu = al.elastic.E1, al.elastic.v12
    lam = Laminate.from_angles(al, [0], T)
    secs, _ = wall_sections(lam)
    sa = SectionAnalysis.from_thin_walled(secs["tube"].analysis, gbt_modes=N_MODES)
    K, _ = sa.gbt_matrices(N_MODES)
    Tb, Qb = sa.gbt_brazier_terms(N_MODES)
    n = K.shape[0]
    ia = np.arange(n - N_MODES, n)            # a(M): the mode amplitudes, last in the GBT strains

    def energy(a, kap):
        e = np.zeros(n)
        e[M_Y] = kap                           # uniform curvature kappa_Y, no mode gradient along the span
        e[ia] = a
        k = np.array([0.0, kap])               # (kappa_X, kappa_Y)
        return (0.5 * e @ K @ e + a @ np.einsum("kce,c,e->k", Tb, k, e)
                + 0.5 * np.einsum("klcd,k,l,c,d->", Qb, a, a, k, k))

    R, t = TUBE_R, T
    k_ref = t / (R * R * math.sqrt(1 - nu * nu))     # zeta = (kappa / k_ref)^2
    rows, a0 = [], np.zeros(N_MODES)
    for s in np.linspace(0.02, 0.6, 30):
        kap = s * k_ref
        res = minimize(lambda a: energy(a, kap), a0, method="BFGS", options={"gtol": 1e-14})
        a0 = res.x
        # moment from the envelope theorem: dU/dkappa at the minimising amplitudes
        h = 1e-7 * kap
        moment = (energy(res.x, kap + h) - energy(res.x, kap - h)) / (2 * h)
        rows.append({"kappa": kap, "zeta brazier": s * s, "a": res.x.tolist(),
                     "ovalisation": float(np.hypot(res.x[0], res.x[1]) / R), "moment": moment})
    return {"EI": float(K[M_Y, M_Y]), "rows": rows, "nu": nu, "E": E, "k_ref": k_ref,
            "brazier moment": 2 * math.sqrt(2) / 9 * math.pi * E * R * t * t / math.sqrt(1 - nu * nu)}


# ----------------------------------------------------------------------------- 6: mode basis
def solid_tube(lib):
    from anisotropic_section_model.solid import SectionMesh
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate

    al = lib.get("Al-6061-T6")
    th = np.linspace(0.0, 2 * np.pi, TUBE_N + 1)[:-1]
    pts = {k + 1: (TUBE_R * math.cos(a), TUBE_R * math.sin(a)) for k, a in enumerate(th)}
    walls = [MidlineWall(k + 1, k + 1, (k + 1) % TUBE_N + 1, 1) for k in range(TUBE_N)]
    lam = WallLaminate(Laminate.from_angles(al, [0], T).plies)
    return al, SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}))


def mode_basis_results(lib):
    from anisotropic_section_model.solid import section_dynamics as dyn
    from anisotropic_section_model.solid.mode_basis import solid_mode_basis

    al, an = solid_tube(lib)
    E, nu = al.elastic.E1, al.elastic.v12
    R, t = TUBE_R, T
    k_ref = t / (R * R * math.sqrt(1 - nu * nu))
    nodes = an.mesh.nodes
    y, z = nodes[:, 0], nodes[:, 1]
    r, ang = np.hypot(y, z), np.arctan2(z, y)
    harm = np.column_stack([np.ones_like(ang), np.cos(2 * ang), np.sin(2 * ang)])
    out = {}
    for kind, n_modes in (("solid_gbt", 4), ("spectral", 8)):
        mb = solid_mode_basis(an, kind, n_modes, brazier=True)
        n, K = mb.n, mb.stiffness
        Tb, Qb = mb.brazier
        P = np.zeros((2 * n, n - 6))
        P[np.arange(n + 6, 2 * n), np.arange(n - 6)] = 1.0
        e0 = np.zeros(2 * n)
        e0[4] = 1.0                                  # engine kappa_y = theta_y'
        T0 = Tb[:, 0, :]

        def amplitudes(kap):
            H = P.T @ K @ P + kap * (T0 @ P + (T0 @ P).T) + kap * kap * Qb[:, :, 0, 0]
            return -np.linalg.solve(H, kap * P.T @ K @ e0 + kap * kap * T0 @ e0)

        def energy(a, kap):
            e = kap * e0 + P @ a
            return 0.5 * e @ K @ e + mb.brazier_energy([kap, 0.0], a, e)

        def moment(kap):
            a = amplitudes(kap)
            h = 1e-6 * kap
            return (energy(a, kap + h) - energy(a, kap - h)) / (2 * h), a

        EI = moment(1e-3 * k_ref)[0] / (1e-3 * k_ref)
        rows = []
        for s in np.linspace(0.02, 0.6, 30):
            M, a = moment(s * k_ref)
            d = mb.fields[:, 6:] @ a
            c, *_ = np.linalg.lstsq(harm, (d[1::3] * y + d[2::3] * z) / r, rcond=None)
            rows.append({"kappa": s * k_ref, "zeta brazier": s * s, "ovalisation": math.hypot(c[1], c[2]) / R,
                         "moment": M})
        out[kind] = {"n": n, "EI": EI, "rows": rows}
    # the general geometric tensor against the geometric stiffness per unit force (beam basis)
    mb = solid_mode_basis(an, "beam", geometric=True, geometric_tensor=True)
    sol = an._solution
    S = np.array([np.real(p.C @ an._phi(p, sol["P0"], sol["W0"], sol["W1"])) for p in an._points])
    A = dyn.mode_stresses(an, mb.fields)
    m = A.shape[0]
    Esv, *_ = np.linalg.lstsq(A.reshape(6 * m, -1), S.reshape(6 * m, 6), rcond=None)
    G = np.einsum("if,iab->fab", Esv, mb.geometric_tensor)
    out["tensor error"] = float(np.abs(G - mb.geometric).max() / np.abs(mb.geometric).max())
    return out


def solve():
    lib = create_default_library()
    return {"wagner": wagner_results(lib), "quartic": quartic_results(lib), "gbt": gbt_results(lib),
            "brazier": brazier_results(lib), "mode basis": mode_basis_results(lib)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("43 second-order terms")
    for name, v in r["wagner"]["sections"].items():
        c.close(f"{name}: W per N = I_p / A", v["W per N"], v["I_p / A"], 1e-3 if name == "tube" else 1e-9,
                "N I_p / A, homogeneous section")
    t = r["wagner"]["sections"]["T-section"]
    c.close("T-section: W per M_Y = -int X r^2 dA / I_YY, walls with their thickness", t["W per M_Y"],
            t["W per M_Y exact"], 1e-4, "Wagner coefficient, monosymmetric section")
    c.close("T-section: W per M_X = 0 (symmetric about X)", t["W per M_X"], 0.0, 1e-9, "symmetry",
            scale=abs(t["W per M_Y exact"]))
    for name in ("I-beam", "box", "T-section"):
        v = r["wagner"]["sections"][name]
        c.close(f"{name}: N per N", v["N per N"], 1.0, 1e-12, "the axial force")
        c.close(f"{name}: S_X = int sigma X per M_Y = -1", v["S_X per M_Y"], -1.0, 1e-9, "moment equilibrium")
        c.close(f"{name}: S_Y = int sigma Y per M_X = +1", v["S_Y per M_X"], 1.0, 1e-9, "moment equilibrium")
        c.close(f"{name}: W per M_Y = 0 (doubly symmetric)" if name != "T-section" else "T-section: centroid X",
                v["W per M_Y"] if name != "T-section" else v["centroid"][0], 0.0, 1e-9,
                "symmetry" if name != "T-section" else "centroid at the origin", scale=I_H)
    q4 = r["quartic"]
    for name in ("box", "solid rectangle"):
        for key, (val, ref) in q4[name].items():
            p, q = int(key[0]), int(key[1])
            # relative to E A L^(p + q), so the zero odd moments are measured on the same scale
            c.close(f"{name}: sum k X^{p} Y^{q} = int E X^{p} Y^{q} dA" + (" (mid-line)" if name == "box" else ""),
                    val, ref, 1e-9, "quadrature exact to degree 4", scale=q4["scale"][name] * q4["scale"][name + " L"] ** (p + q))
    g = r["gbt"]
    for i, lab in enumerate(("u_X", "u_Y", "theta_Z")):
        c.close(f"box, unit strain: geometric term of {lab}", g["rigid"][i], g["rigid exact"][i], 1e-9,
                "EA, EA, E I_p")
    for k, (v, ref) in enumerate(zip(g["modes"], g["modes exact"])):
        c.close(f"box, unit strain: geometric term of mode {k + 1} = (E / rho) x its mass", v, ref, 1e-9,
                "N_xx = E t on every wall")
    # the mass also holds each wall's own rotary inertia rho t^3 / 12, which the mid-line stresses leave out
    c.close("box, unit strain: whole geometric matrix = (E / rho) x in-plane mass", g["against (E / rho) M"], 0.0, 1e-6,
            "uniform stress", scale=g["EA"])
    c.close("box: GBT theta_Z row = EA x geometric_terms W per N", g["rigid"][2] / g["rigid"][0],
            g["geometric_terms W per N"], 1e-9, "(R11.2) repeats (R11.1)")
    b = r["brazier"]
    small = [x for x in b["rows"] if x["zeta brazier"] <= 0.012]
    for x in small:
        c.close(f"tube, zeta {x['zeta brazier']:.4f}: ovalisation against Brazier", x["ovalisation"], x["zeta brazier"],
                0.02, "Brazier 1927")
    for x in [x for x in b["rows"] if 0.002 <= x["zeta brazier"] <= 0.02]:
        drop = 1 - x["moment"] / (b["EI"] * x["kappa"])
        c.close(f"tube, zeta {x['zeta brazier']:.4f}: stiffness drop against 1.5 zeta", drop, 1.5 * x["zeta brazier"],
                0.03, "Brazier 1927, first order")
    mb = r["mode basis"]
    for kind in ("solid_gbt", "spectral"):
        v = mb[kind]
        for x in [x for x in v["rows"] if 0.002 <= x["zeta brazier"] <= 0.012]:
            c.close(f"mode basis ({kind}), zeta {x['zeta brazier']:.4f}: ovalisation against Brazier",
                    x["ovalisation"], x["zeta brazier"], 0.02, "Brazier 1927")
            drop = 1 - x["moment"] / (v["EI"] * x["kappa"])
            c.close(f"mode basis ({kind}), zeta {x['zeta brazier']:.4f}: stiffness drop against 1.5 zeta", drop,
                    1.5 * x["zeta brazier"], 0.03, "Brazier 1927, first order")
    c.close("mode basis: geometric tensor holds the geometric stiffness per unit force", mb["tensor error"], 0.0,
            1e-8, "R17 section 3.9", scale=1.0)
    return c


# ----------------------------------------------------------------------------- figures
def figures(r):
    w = r["wagner"]
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.2))
    ax = axs[0]
    sigma = np.linspace(0.0, 100e6, 101)
    order = sorted(w["sections"], key=lambda k: w["sections"][k]["I_p"] / w["sections"][k]["GJ"], reverse=True)
    for name, col in zip(order, SERIES):
        v = w["sections"][name]
        ax.semilogy(sigma / 1e6, 1 + sigma * v["I_p"] / v["GJ"], color=col, lw=2, label=name)
    closed = [n for n in order if w["sections"][n]["I_p"] * w["G"] / w["sections"][n]["GJ"] < 10]
    gain = {n: 100e6 * w["sections"][n]["I_p"] / w["sections"][n]["GJ"] for n in closed}
    ax.annotate(f"{', '.join(closed)}: +{min(gain.values()) * 100:.1f} % to +{max(gain.values()) * 100:.1f} % at 100 MPa",
                xy=(100, 1.02), xytext=(35, 1.5), fontsize=8, color=TEXT_SECONDARY,
                arrowprops={"arrowstyle": "-", "color": TEXT_SECONDARY, "lw": 0.8})
    ax.set_xlabel("axial tensile stress σ [MPa]")
    ax.set_ylabel("torsional stiffness (G J_t + σ I_p) / G J_t")
    ax.set_title("Trapeze effect: tension stiffens open sections most", loc="left")
    ax.legend(frameon=False, fontsize=8)
    ax = axs[1]
    b = r["brazier"]
    zeta = np.array([x["zeta brazier"] for x in b["rows"]])
    oval = np.array([x["ovalisation"] for x in b["rows"]])
    stiff = np.array([x["moment"] / (b["EI"] * x["kappa"]) for x in b["rows"]])
    ax.plot(zeta, oval / zeta, "o-", color=SERIES[0], ms=4, label="ovalisation / Brazier's ζ (section terms)")
    ax.plot(zeta, stiff, "s-", color=SERIES[1], ms=4, label="M / (EI κ) (section terms)")
    ax.plot(zeta, 1 - 1.5 * zeta, ls="--", color=REFERENCE, lw=1, label="Brazier: 1 − 1.5 ζ")
    ax.axhline(1.0, ls=":", color=REFERENCE, lw=1, label="Brazier: ovalisation = ζ")
    if "mode basis" in r:
        v = r["mode basis"]["spectral"]
        zm = np.array([x["zeta brazier"] for x in v["rows"]])
        ax.plot(zm, [x["ovalisation"] / x["zeta brazier"] for x in v["rows"]], "^", mfc="none", color=SERIES[2],
                ms=5, label="ovalisation / ζ (spectral mode basis, 2D tube)")
        ax.plot(zm, [x["moment"] / (v["EI"] * x["kappa"]) for x in v["rows"]], "v", mfc="none", color=SERIES[3],
                ms=5, label="M / (EI κ) (spectral mode basis, 2D tube)")
    ax.set_xlabel("ζ = (1 − ν²) κ² R⁴ / t²")
    ax.set_title("Brazier flattening of a long tube", loc="left")
    ax.legend(frameon=False, fontsize=8)
    fig.suptitle("Second-order section terms match their closed forms: Wagner's N I_p / A and Brazier's 1.5 ζ",
                 x=0.0, ha="left", fontsize=11, fontweight="bold")
    fig.text(0.0, -0.04, f"Aluminium 6061-T6, walls {T * 1e3:g} mm. Left: cruciform {STRIP_B:g} m, I-beam {I_B:g} x {I_H:g} m, "
             f"box {BOX_B:g} x {BOX_H:g} m, tube R = {TUBE_R:g} m, solid rectangle {RECT_B:g} x {RECT_H:g} m. Right: the "
             f"tube as {TUBE_N} walls with {N_MODES} cross-section modes, and meshed in 2D with a spectral mode basis, "
             f"uniform curvature.",
             fontsize=7.5, color=TEXT_SECONDARY)
    fig.tight_layout()
    save(fig, __file__, "second_order_terms.png")


def report(r):
    print("Trapeze effect, W / N against I_p / A:")
    for name, v in r["wagner"]["sections"].items():
        print(f"  {name:16s} W/N {v['W per N']:.6e} m^2, I_p/A {v['I_p / A']:.6e} m^2, I_p / J_t "
              f"{v['I_p'] * r['wagner']['G'] / v['GJ']:.3g}")
    t = r["wagner"]["sections"]["T-section"]
    print(f"T-section W per M_Y {t['W per M_Y']:.6f} m, closed form {t['W per M_Y exact']:.6f} m")
    g = r["gbt"]
    print("Box, unit strain, mode geometric terms / ((E/rho) x mass): "
          + ", ".join(f"{v / ref:.9f}" for v, ref in zip(g["modes"], g["modes exact"])))
    b = r["brazier"]
    for x in b["rows"][::5]:
        print(f"Brazier zeta {x['zeta brazier']:.4f}: ovalisation / zeta {x['ovalisation'] / x['zeta brazier']:.4f}, "
              f"M / EI kappa {x['moment'] / (b['EI'] * x['kappa']):.4f} (Brazier first order {1 - 1.5 * x['zeta brazier']:.4f})")
    mb = r["mode basis"]
    for kind in ("solid_gbt", "spectral"):
        v = mb[kind]
        for x in v["rows"][::5]:
            print(f"Mode basis {kind} ({v['n']} fields) zeta {x['zeta brazier']:.4f}: ovalisation / zeta "
                  f"{x['ovalisation'] / x['zeta brazier']:.4f}, M / EI kappa {x['moment'] / (v['EI'] * x['kappa']):.4f}")
    print(f"Geometric tensor against the per-force geometric stiffness: {mb['tensor error']:.2e}")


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
