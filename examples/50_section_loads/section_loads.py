"""Lateral loads and body forces on a 2D section: Giavotto's load-dependent solutions.

The central solutions behind a 6 × 6 carry section forces that are constant along the
beam. A beam loaded along its length (skin pressure, self-weight, centrifugal force) also
has stresses and strains these cannot hold: the transverse stress a pressure puts through a
wall, the Poisson strain it causes along the beam, a tube's extension under internal
pressure. ``solid.SectionLoads`` solves them on the section mesh, and ``SectionLoad`` builds
the loads (``pressure``, ``body_force``, ``gravity``, ``centrifugal``):

1. **Lamé's tube** under internal pressure, ends open: stresses and the axial strain
   −2νA/E.
2. **Timoshenko and Goodier's beam** under a uniform load on one edge (a thin strip, plane
   stress): the σ_x correction and σ_y at the section with no moment or shear, and the
   axial strain and curvature they leave in the beam.
3. **A thick cylinder spinning about its own axis**, ends free: stresses and the axial
   strain −νρΩ²(a² + b²)/2E.
4. **A carbon [45/−45]s box** with suction on its upper skin, its own weight and the
   centrifugal load of a station 50 m from a rotor axis: the beam strain offsets each load
   leaves, beam equilibrium F′ = −r, and mesh convergence.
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
from anisotropic_section_model.solid import (SectionLoad, SectionLoads, SectionMesh, SolidMaterial,  # noqa: E402
                                             SolidSectionAnalysis)
from anisotropic_section_model.solid.structured import arc_patch, structured_mesh  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402
from laminate_constitutive_model import Laminate, create_default_library  # noqa: E402

DATA = HERE / "data" / "results.json"


def _tube(a, b, material, n_around, n_through):
    return structured_mesh([arc_patch((0.0, 0.0), a, b, 0.0, 2 * np.pi, n_around, n_through,
                                      lambda u, v: (1, 0.0))], {1: material})


def _polar(sxx, srr, stt, y, z):
    r = np.hypot(y, z)
    c, s = y / r, z / r
    return np.array([sxx, srr * c * c + stt * s * s, srr * s * s + stt * c * c, (srr - stt) * c * s, 0.0, 0.0])


def lame():
    a, b, E, nu, p = 0.08, 0.1, 70e9, 0.3, 1e6
    A, B = p * a * a / (b * b - a * a), p * a * a * b * b / (b * b - a * a)
    out = {"expected eps": -2 * nu * A / E, "meshes": []}
    for n_around, n_through in ((32, 2), (64, 4), (128, 8)):
        mesh = _tube(a, b, SolidMaterial.isotropic(E, nu), n_around, n_through)
        r = SectionLoads(SolidSectionAnalysis(mesh)).response(
            SectionLoad.pressure(mesh, p, where=lambda y, z: np.hypot(y, z) < 0.5 * (a + b)))
        err = max(np.abs(s - _polar(0.0, A - B / (y * y + z * z), A + B / (y * y + z * z), y, z)).max()
                  for _, y, z, s in r.stresses)
        hoop = [(float(np.hypot(y, z)), float(_polar(0, 0, 1, y, z)[1:4] @ np.array([s[1], s[2], 2 * s[3]])))
                for _, y, z, s in r.stresses] if n_around == 64 else []
        out["meshes"].append({"mesh": [n_around, n_through], "eps": float(r.strain_offset[0]),
                              "stress error / p": float(err / p), "hoop": hoop})
    out["hoop closed form"] = [[float(rr), float(A + B / rr ** 2)] for rr in np.linspace(a, b, 50)]
    return out


def timoshenko_goodier():
    E, nu, q, c, t = 200e9, 0.3, 1e6, 0.1, 0.002
    I = 2 * c ** 3 / 3

    def sx(y):
        return q / (2 * I) * (2 / 3 * y ** 3 - 2 / 5 * c * c * y)

    def sy(y):
        return -q / (2 * I) * (y ** 3 / 3 - c * c * y + 2 / 3 * c ** 3)

    yy = np.linspace(-c, c, 20001)
    eps = (sx(yy) - nu * sy(yy)) / E
    mesh = SectionMesh.rectangle(2 * c, t, 40, 1, SolidMaterial.isotropic(E, nu))
    r = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.pressure(mesh, q, where=lambda y, z: y < -0.99 * c))
    pts = sorted((float(y), float(s[0]), float(s[1])) for _, y, _, s in r.stresses)
    return {"points": pts, "closed form": [[float(y), float(sx(y)), float(sy(y))] for y in np.linspace(-c, c, 81)],
            "sx error / q": float(max(abs(b - sx(y)) for y, b, _ in pts) / q),
            "sy error / q": float(max(abs(v - sy(y)) for y, _, v in pts) / q),
            "eps": float(r.strain_offset[0]), "expected eps": float(np.trapezoid(eps, yy) / (2 * c)),
            "kappa_z": float(r.strain_offset[2]), "expected kappa_z": float(-np.trapezoid(eps * yy, yy) / I),
            "nu q / 2E": nu * q / (2 * E)}


def spinning():
    a, b, E, nu, rho, w = 0.05, 0.1, 70e9, 0.3, 2700.0, 300.0
    k = rho * w * w / (8 * (1 - nu))
    eps = -nu * rho * w * w * (a * a + b * b) / (2 * E)
    mesh = _tube(a, b, SolidMaterial.isotropic(E, nu, rho), 64, 8)
    r = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.centrifugal(mesh, w, axis=(1.0, 0.0, 0.0)))
    err, peak = 0.0, k * ((3 - 2 * nu) * (2 * b * b + a * a) - (1 + 2 * nu) * a * a)
    for _, y, z, s in r.stresses:
        r2 = y * y + z * z
        srr = k * (3 - 2 * nu) * (a * a + b * b - a * a * b * b / r2 - r2)
        stt = k * ((3 - 2 * nu) * (a * a + b * b + a * a * b * b / r2) - (1 + 2 * nu) * r2)
        err = max(err, float(np.abs(s - _polar(nu * (srr + stt) + E * eps, srr, stt, y, z)).max()))
    return {"eps": float(r.strain_offset[0]), "expected eps": eps, "stress error / peak": err / peak}


def box_mesh(along):
    pts = {1: (-0.2, -0.1), 2: (0.2, -0.1), 3: (0.2, 0.1), 4: (-0.2, 0.1)}
    geom = MidlineGeometry(pts, [MidlineWall(i, i, i % 4 + 1, 1) for i in range(1, 5)])
    cf = WallLaminate.from_laminate(Laminate.from_angles(create_default_library().get("T300/5208"),
                                                         [45, -45, -45, 45], 0.5e-3))
    return SectionMesh.from_thin_walled(geom, {1: cf}, elements_along=along, rows_per_ply=1)


def box():
    out = {}
    for along in (8, 16, 32):
        mesh = box_mesh(along)
        an = SolidSectionAnalysis(mesh)
        sl = SectionLoads(an)
        loads = {"suction 2 kPa on the upper skin": SectionLoad.pressure(mesh, -2e3, where=lambda y, z: z > 0.1),
                 "self-weight (edgewise)": SectionLoad.gravity(mesh, (0.0, -9.81, 0.0)),
                 "centrifugal, 50 m, 0.8 rad/s": SectionLoad.centrifugal(mesh, 0.8, axis=(0.0, 0.0, 1.0),
                                                                         radius=50.0)}
        res = {}
        for name, ld in loads.items():
            r = sl.response(ld)
            Fc = np.abs(r.resultant).max()
            res[name] = {"resultant": r.resultant.tolist(), "strain offset": r.strain_offset.tolist(),
                         "equilibrium": float(np.abs(r.force_rate + r.resultant).max() / Fc),
                         "beam strain per metre of load gradient": (an.flexibility @ r.resultant).tolist()}
            if along == 16 and name.startswith("suction"):
                d = r.displacement
                res[name]["shape"] = {"nodes": mesh.nodes.tolist(), "u": d[:, 1:].tolist()}
        out[str(along)] = res
    return out


def solve():
    return {"lame": lame(), "timoshenko goodier": timoshenko_goodier(), "spinning": spinning(), "box": box()}


def check(r) -> Checks:
    c = Checks("50 Lateral loads and body forces on the section")
    L, T, S, B = r["lame"], r["timoshenko goodier"], r["spinning"], r["box"]
    c.close("Lamé tube: axial strain of the open tube, −2νA/E", L["meshes"][1]["eps"], L["expected eps"], 1e-6,
            "Lamé")
    c.close("Lamé tube: stresses, 64 × 4 Q8", L["meshes"][1]["stress error / p"], 0.0, 1e-2, "Lamé", scale=1.0)
    c.true("Lamé tube: the stress error falls with the mesh",
           L["meshes"][2]["stress error / p"] < 0.5 * L["meshes"][0]["stress error / p"])
    c.close("Timoshenko–Goodier: σ_x at the section with no force", T["sx error / q"], 0.0, 1e-3,
            "Timoshenko & Goodier §22", scale=1.0)
    c.close("Timoshenko–Goodier: σ_y", T["sy error / q"], 0.0, 1e-3, "Timoshenko & Goodier §22", scale=1.0)
    c.close("Timoshenko–Goodier: axial strain offset ν q / 2E", T["eps"], T["nu q / 2E"], 1e-6, "closed form")
    c.close("Timoshenko–Goodier: curvature offset", T["kappa_z"], T["expected kappa_z"], 1e-5,
            "Timoshenko & Goodier §22")
    c.close("spinning cylinder: axial strain, −νρΩ²(a² + b²)/2E", S["eps"], S["expected eps"], 1e-6,
            "plane strain + free ends")
    c.close("spinning cylinder: stresses", S["stress error / peak"], 0.0, 5e-3, "plane strain + free ends",
            scale=1.0)
    for name in B["32"]:
        c.close(f"box, {name}: F′ = −r", B["32"][name]["equilibrium"], 0.0, 1e-7, "beam equilibrium", scale=1.0)
        o16, o32 = np.array(B["16"][name]["strain offset"]), np.array(B["32"][name]["strain offset"])
        c.close(f"box, {name}: strain offsets, 16 against 32 elements per wall",
                float(np.abs(o16 - o32).max() / np.abs(o32).max()), 0.0, 5e-2, "mesh convergence", scale=1.0)
    return c


def figures(r):
    fig, axs = plt.subplots(1, 3, figsize=(13, 4))
    T = r["timoshenko goodier"]
    cf = np.array(T["closed form"])
    pts = np.array(T["points"])
    axs[0].plot(cf[:, 1] / 1e6, cf[:, 0], "--", color=REFERENCE, lw=1, label="Timoshenko–Goodier")
    axs[0].plot(cf[:, 2] / 1e6, cf[:, 0], "--", color=REFERENCE, lw=1)
    axs[0].plot(pts[::14, 1] / 1e6, pts[::14, 0], "o", ms=3, color=SERIES[0], label="σ_x, SectionLoads")
    axs[0].plot(pts[::14, 2] / 1e6, pts[::14, 0], "s", ms=3, color=SERIES[1], label="σ_y, SectionLoads")
    axs[0].set_xlabel("stress [MPa] (q = 1 MPa)")
    axs[0].set_ylabel("y [m]")
    axs[0].set_title("Strip under a uniform edge load", fontsize=10)
    axs[0].legend(frameon=False, fontsize=7)
    L = r["lame"]
    h = np.array(L["meshes"][1]["hoop"])
    cfh = np.array(L["hoop closed form"])
    axs[1].plot(cfh[:, 0] * 1e3, cfh[:, 1] / 1e6, "--", color=REFERENCE, lw=1, label="Lamé")
    axs[1].plot(h[::7, 0] * 1e3, h[::7, 1] / 1e6, "o", ms=3, color=SERIES[0], label="SectionLoads")
    axs[1].set_xlabel("r [mm]")
    axs[1].set_ylabel("hoop stress [MPa] (p = 1 MPa)")
    axs[1].set_title("Tube under internal pressure", fontsize=10)
    axs[1].legend(frameon=False, fontsize=7)
    sh = r["box"]["16"]["suction 2 kPa on the upper skin"]["shape"]
    X, U = np.array(sh["nodes"]), np.array(sh["u"])
    s = 0.05 / np.abs(U).max()
    axs[2].plot(X[:, 0], X[:, 1], ".", ms=1, color=SERIES[7 % len(SERIES)], alpha=0.3)
    axs[2].plot(X[:, 0] + s * U[:, 0], X[:, 1] + s * U[:, 1], ".", ms=1.5, color=SERIES[0])
    axs[2].set_aspect("equal")
    axs[2].set_title("Carbon box, suction on the upper skin (magnified)", fontsize=10)
    axs[2].set_xlabel("y [m]")
    axs[2].set_ylabel("z [m]")
    fig.tight_layout()
    save(fig, __file__, "section_loads.png")


def report(r):
    for m in r["lame"]["meshes"]:
        print(f"Lamé {m['mesh']}: eps {m['eps']:.6e} (closed form {r['lame']['expected eps']:.6e}), "
              f"stress error {100 * m['stress error / p']:.3f} % of p")
    T = r["timoshenko goodier"]
    print(f"Timoshenko-Goodier: sx {T['sx error / q']:.1e} q, sy {T['sy error / q']:.1e} q, eps {T['eps']:.6e} "
          f"({T['nu q / 2E']:.6e}), kappa_z {T['kappa_z']:.6e} ({T['expected kappa_z']:.6e})")
    S = r["spinning"]
    print(f"spinning: eps {S['eps']:.6e} ({S['expected eps']:.6e}), stress error {100 * S['stress error / peak']:.2f} %")
    for along, res in r["box"].items():
        for name, v in res.items():
            print(f"box {along} {name}: r {np.round(v['resultant'], 3)}, offset {np.array(v['strain offset'])}")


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
