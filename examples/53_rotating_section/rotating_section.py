"""A rotating blade section: centrifugal prestress and spin softening on the mode basis.

A blade spinning at ``Omega`` about a rotor axis is analysed in the frame that turns with
it. Linearised about its steady state, three section terms join the stiffness and mass
(R17): the geometric stiffness ``K_sigma`` of the prestress (per unit section force,
``ModeBasis.geometric``, and of the centrifugal load's own stresses,
``ModeBasis.load_geometric``), and the spin softening ``K_soft`` from the mass split by
direction (``ModeBasis.mass_blocks``, ``spin_softening``). This example checks them on a
flat carbon strip:

1. **Shaft about its own axis.** The in-plane centrifugal prestress and the spin softening
   leave a rigid rotation about the spin axis free of energy: the symmetry holds on the
   section to round-off.
2. **Propeller moment.** Spun about an axis normal to the strip's span and chord, the strip
   twists back to the plane of rotation with the stiffness
   ``Omega^2 (int rho y^2 - int rho z^2)`` per unit length, exactly.
3. **Southwell coefficients.** A 12 m cantilever made of the mode basis (two-node elements
   on ``[q', q]``, as a beam code would build it) has its flap and lag frequencies raised
   by the centrifugal tension as ``omega^2 = omega_0^2 + K Omega^2`` (``K`` the slope at
   ``Omega = 0``, ``phi^T K_rot phi / phi^T M phi``). The flap ``K`` matches an
   Euler-Bernoulli rotating beam on the same section's 6 x 6 within 0.03 % (1.1936 against
   1.1933). The lag ``K`` is the flap one less 1 (spin softening); it is 0.0017 lower than
   Euler-Bernoulli's for the first mode, from the strip's shear and the spin softening of
   its rotary inertia in the plane of rotation, which an Euler-Bernoulli beam lacks.
   Coriolis coupling is left out here (part 3 of B1).

The beam solve along the span is the example's own (a beam code's job, 1d-fem); ASM gives
only the section terms at one station.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
import scipy.linalg as sla  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidMaterial, SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.solid.mode_basis import solid_mode_basis  # noqa: E402

DATA = HERE / "data" / "results.json"
CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
CHORD, THICK, LENGTH, N_EL = 0.2, 0.02, 12.0, 120
AXIS = np.array([0.0, 0.0, 1.0])               # rotor axis along z: flap is z, lag (in the plane of rotation) is y


def strip():
    return SolidSectionAnalysis(SectionMesh.rectangle(CHORD, THICK, 12, 3, CARBON, theta=0.0))


def section_checks(an):
    mp = an.mass_properties
    loads = {"spin_x": SectionLoad.centrifugal(an.mesh, 1.0, (1.0, 0.0, 0.0)),
             "spin_z": SectionLoad.centrifugal(an.mesh, 1.0, AXIS)}
    mb = solid_mode_basis(an, "beam", prestress_loads=loads)
    n = mb.n
    K = mb.load_geometric["spin_x"].copy()
    K[n:, n:] += mb.spin_softening(1.0, (1.0, 0.0, 0.0))
    e = np.zeros(2 * n)
    e[n + 3] = 1.0
    shaft = float(np.abs(K[n:] @ e).max() / np.abs(K).max())
    prop = float(mb.load_geometric["spin_z"][n + 3, n + 3] + mb.spin_softening(1.0, AXIS)[3, 3])
    return {"shaft_residual": shaft, "propeller": prop, "propeller_exact": mp["I_zz"] - mp["I_yy"]}


def beam_matrices(an):
    """Stiffness, mass and the rotating terms of the cantilever built from the beam basis:
    two-node elements, one-point quadrature on ``[q', q]`` (no shear locking), two points on
    the mass and the spin softening; the root clamped. Centrifugal tension
    ``N(x) = m Omega^2 (L^2 - x^2) / 2`` (rotor axis through the root)."""
    radius = {f"r{r:g}": SectionLoad.centrifugal(an.mesh, 1.0, AXIS, radius=r) for r in (0.0, 1.0)}
    mb = solid_mode_basis(an, "beam", geometric=True, prestress_loads=radius)
    n = mb.n
    m = an.mass_properties["m"]
    K0, M0 = mb.stiffness, mb.mass
    G_N = mb.geometric[0]                                      # per unit axial force (engine N)
    LG0, LG1 = mb.load_geometric["r0"], mb.load_geometric["r1"]  # the load's stresses, linear in the radius
    S = mb.spin_softening(1.0, AXIS)
    xs = np.linspace(0.0, LENGTH, N_EL + 1)
    nd = n * (N_EL + 1)
    K, M, Kg = (np.zeros((nd, nd)) for _ in range(3))
    g = 0.5 / np.sqrt(3.0)
    for e in range(N_EL):
        h = xs[e + 1] - xs[e]
        xm = 0.5 * (xs[e] + xs[e + 1])
        I = np.eye(n)
        Bm = np.block([[-I / h, I / h], [0.5 * I, 0.5 * I]])
        Ng = m * (LENGTH ** 2 - xm ** 2) / 2.0
        idx = np.r_[e * n:(e + 2) * n]
        K[np.ix_(idx, idx)] += h * Bm.T @ K0 @ Bm
        Kg[np.ix_(idx, idx)] += h * Bm.T @ (Ng * G_N + LG0 + xm * (LG1 - LG0)) @ Bm
        for s in (0.5 - g, 0.5 + g):
            N = np.hstack([(1 - s) * I, s * I])
            M[np.ix_(idx, idx)] += 0.5 * h * N.T @ M0 @ N
            Kg[np.ix_(idx, idx)] += 0.5 * h * N.T @ S @ N
    free = np.arange(n, nd)                       # clamp: every field held at the root
    return K[np.ix_(free, free)], M[np.ix_(free, free)], Kg[np.ix_(free, free)], n


def classify(vecs, n):
    """Flap (``w``), lag (``v``) or other (twist, extension) for each mode, by the largest
    of its plane-section motions along the span (the twist at the strip's edge)."""
    out = []
    for v in vecs.T:
        q = v.reshape(-1, n)
        size = [np.linalg.norm(q[:, 2]), np.linalg.norm(q[:, 1]), 0.5 * CHORD * np.linalg.norm(q[:, 3]),
                np.linalg.norm(q[:, 0])]
        out.append(("flap", "lag", "other", "other")[int(np.argmax(size))])
    return out


def _southwell(K, M, Kg, count):
    """``omega_0^2`` of the still beam and the Southwell coefficient ``d omega^2 / d Omega^2
    = phi^T Kg phi / phi^T M phi`` of each mode (``Kg`` per ``Omega^2``)."""
    w2, V = sla.eigh(K, M, subset_by_index=[0, count - 1])
    return w2, np.einsum("ij,ik,kj->j", V, Kg, V) / np.einsum("ij,ik,kj->j", V, M, V), V


def mode_basis_beam(an):
    K, M, Kg, n = beam_matrices(an)
    w2, k, V = _southwell(K, M, Kg, 20)
    kinds = classify(V, n)
    return {kind: {"omega0_sq": [float(x) for x, kk in zip(w2, kinds) if kk == kind][:2],
                   "southwell": [float(x) for x, kk in zip(k, kinds) if kk == kind][:2]} for kind in ("flap", "lag")}


def euler_bernoulli(EI, m, spin_softening):
    """Hermite rotating cantilever on ``EI``, ``m``: ``N(x) w'^2`` and, in the plane of
    rotation, ``-m Omega^2 v^2``; ``omega_0^2`` and the Southwell coefficients of the first two."""
    ne = 200
    xs = np.linspace(0.0, LENGTH, ne + 1)
    nd = 2 * (ne + 1)
    K, M, Kg = (np.zeros((nd, nd)) for _ in range(3))
    gp, gw = np.polynomial.legendre.leggauss(4)
    for e in range(ne):
        h = xs[e + 1] - xs[e]
        idx = np.r_[2 * e:2 * e + 4]
        for s, w in zip(gp, gw):
            t = 0.5 * (s + 1)
            x = xs[e] + t * h
            H = np.array([1 - 3 * t ** 2 + 2 * t ** 3, h * (t - 2 * t ** 2 + t ** 3), 3 * t ** 2 - 2 * t ** 3, h * (t ** 3 - t ** 2)])
            dH = np.array([-6 * t + 6 * t ** 2, h * (1 - 4 * t + 3 * t ** 2), 6 * t - 6 * t ** 2, h * (3 * t ** 2 - 2 * t)]) / h
            d2H = np.array([-6 + 12 * t, h * (-4 + 6 * t), 6 - 12 * t, h * (6 * t - 2)]) / h ** 2
            wt = 0.5 * h * w
            K[np.ix_(idx, idx)] += wt * EI * np.outer(d2H, d2H)
            M[np.ix_(idx, idx)] += wt * m * np.outer(H, H)
            Kg[np.ix_(idx, idx)] += wt * (m * (LENGTH ** 2 - x ** 2) / 2.0 * np.outer(dH, dH)
                                          - (m * np.outer(H, H) if spin_softening else 0.0))
    free = np.arange(2, nd)
    K, M, Kg = (A[np.ix_(free, free)] for A in (K, M, Kg))
    w2, k, _ = _southwell(K, M, Kg, 2)
    return {"omega0_sq": [float(x) for x in w2], "southwell": [float(x) for x in k]}


def solve():
    an = strip()
    out = {"section": section_checks(an), "mode_basis": mode_basis_beam(an)}
    C = an.classical_stiffness                       # engine [eps, kappa_y, kappa_z, phi]
    m = an.mass_properties["m"]
    EI_flap = 1.0 / np.linalg.inv(C)[1, 1]           # kappa_y bends w (flap)
    EI_lag = 1.0 / np.linalg.inv(C)[2, 2]
    out["euler_bernoulli"] = {"flap": euler_bernoulli(EI_flap, m, False), "lag": euler_bernoulli(EI_lag, m, True)}
    return out


def coefficients(r):
    return {k: (r["mode_basis"][k]["southwell"], r["euler_bernoulli"][k]["southwell"]) for k in ("flap", "lag")}


def report(r):
    s = r["section"]
    print(f"shaft about its axis: rotation residual {s['shaft_residual']:.1e} of the largest term")
    print(f"propeller moment: {s['propeller']:.6e} against Omega^2 (int rho y^2 - int rho z^2) = {s['propeller_exact']:.6e}")
    for k, (mbk, ebk) in coefficients(r).items():
        print(f"{k}: Southwell K, mode basis {mbk[0]:.4f}, {mbk[1]:.4f}; Euler-Bernoulli {ebk[0]:.4f}, {ebk[1]:.4f}")


def check(r) -> Checks:
    c = Checks("53 rotating section")
    s = r["section"]
    c.true(f"shaft spinning about its axis: its rotation stays free ({s['shaft_residual']:.1e})",
           s["shaft_residual"] < 1e-8, "rotational symmetry")
    c.close("propeller moment per Omega^2 [kg m]", s["propeller"], s["propeller_exact"], 1e-7,
            "int rho y^2 - int rho z^2")
    co = coefficients(r)
    for i in range(2):
        c.close(f"flap mode {i + 1}: Southwell coefficient", co["flap"][0][i], co["flap"][1][i], 1e-3,
                "Euler-Bernoulli rotating beam, same 6 x 6")
    # the lag coefficient is the flap one less 1: its error is read on the flap one's scale
    for i in range(2):
        c.close(f"lag mode {i + 1}: Southwell coefficient (error on the flap scale)", co["lag"][0][i], co["lag"][1][i],
                5e-3, "Euler-Bernoulli rotating beam, same 6 x 6", scale=abs(co["flap"][1][i]))
        c.close(f"mode {i + 1}: lag coefficient = flap - 1", co["lag"][0][i], co["flap"][0][i] - 1.0, 5e-3,
                "spin softening of a uniform beam", scale=abs(co["flap"][0][i]))
    return c


def figures(r):
    co = coefficients(r)
    fig, ax = plt.subplots(figsize=(6, 4))
    om = np.linspace(0.0, 3.0, 31)
    for j, k in enumerate(("flap", "lag")):
        w0 = r["mode_basis"][k]["omega0_sq"][0]
        ax.plot(om, np.sqrt(w0 + co[k][0][0] * om ** 2) / (2 * np.pi), color=SERIES[j], label=f"{k} 1, mode basis")
        ax.plot(om, np.sqrt(r["euler_bernoulli"][k]["omega0_sq"][0] + co[k][1][0] * om ** 2) / (2 * np.pi),
                color=REFERENCE, ls="--", lw=1)
    ax.set_xlabel("rotor speed Omega [rad/s]")
    ax.set_ylabel("frequency [Hz] (dashed: Euler-Bernoulli)")
    ax.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    save(fig, __file__, "rotating_section.png")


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
