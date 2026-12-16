"""Thermal and moisture loads on thin-walled sections, against closed forms and a shell model.

A temperature or moisture change from the stress-free state makes every ply want to expand
by its free strain (laminate-constitutive-model's ``HygrothermalEngine``). A beam sees two
things (R14):

- the **free beam strains** ``psi_T``: how the free beam stretches, bends, shears and twists,
  and the thermal section forces ``F_T = K psi_T``, so the beam law is
  ``F = K (psi - psi_T)``;
- the **residual stresses**: wall forces that add up to zero section forces, such as cure
  stresses between plies, or the stresses of a hot wall held by cool ones. A beam never
  sees them, but the ply check must.

``ThinWalledSection.hygrothermal(load)`` gives both. This example checks it:

1. **Closed forms.** A homogeneous box under a uniform change and under a field linear over
   the section: the elementary free strains and no stress at all. One hot wall against
   elementary beam theory. Timoshenko's (1925) bimetal strip. A helical (CUS) box's free
   twist ``P gamma / (2 A)``. Cure stresses in a cross-ply box against classical laminate
   theory (a wall free in its plane).
2. **A shell model** (shell-fem, Quad8 FSDT) of a 0.4 x 0.2 m carbon box, 6 m long and
   clamped at the root, under a uniform cure-like cooling, a hot top cap, and a hot, wet top
   cap: the free strains at mid-span, and the residual axial wall force round the section.
3. **A long end zone.** A CAS box (antisymmetric angle-ply webs) under a uniform change: the
   webs' thermal twisting moments would twist the webs and not the caps, and the clamp holds
   the section square, so the section distorts near the root. The beam's twist is a small
   average of two larger and opposite wall rotations, and the distortion takes metres to die
   away: at mid-span of a 3 m box the beam strains are not reached, at 20 m they are within
   a few per cent.
4. **The section meshed in 2D** (``SolidSectionAnalysis.hygrothermal``, the plies resolved
   through the thickness): Timoshenko's bimetal strip again; the cross-ply and helical boxes
   of part 1 meshed ply by ply against the thin-walled solution; and a [0/90]s strip cooled
   from cure, whose free edges carry interlaminar stresses the walls cannot: classical
   laminate theory away from the edges, and the interface shear from the centre to the edge
   equal to the top ply's transverse force.
5. **General free strains** (laminate-constitutive-model's ``ThroughThicknessProfile`` and
   ``PlyProfile``): a thick cross-ply wall cured with the parabolic through-thickness
   temperature of an exotherm and a transverse chemical shrinkage (an eigenstrain that is
   not hygrothermal). A flat strip of it against classical laminate theory, ply by ply; a
   box of it, meshed through the plies, against its thin walls; and a homogeneous
   anisotropic section whose expansion has a shear term, which is compatible and so free
   of stress.
6. **End zones from the spectrum** (``solid.hygrothermal.HygrothermalEndZone``, the decaying
   part of a thermal load): the decaying modes of the section that restore a free or a
   clamped end. With the whole spectrum of a small bimetal strip both ends are met to
   round-off. On part 3's CAS box, meshed in 2D, the clamped root and the free tip, each
   from the 24 slowest modes, give the caps' and webs' rotation rates of the 3 to 20 m
   shell boxes: the section's slowest distortion mode, decaying over 1.5 m with a 10 m
   wavelength, is the long end zone.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402

from _shared import composite_box as box  # noqa: E402
from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from anisotropic_section_model.solid.mesh import SectionMesh  # noqa: E402
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis  # noqa: E402
from anisotropic_section_model.thin_walled import (  # noqa: E402
    MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply  # noqa: E402
from anisotropic_section_model.thin_walled.stress_recovery import SaintVenantRecovery  # noqa: E402
from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone  # noqa: E402
from anisotropic_section_model.solid.material import SolidMaterial  # noqa: E402
from anisotropic_section_model.solid.spectrum import SectionSpectrum  # noqa: E402
from laminate_constitutive_model import (  # noqa: E402
    HygrothermalEngine, HygrothermalProperties, HygrothermalState, PlyProfile, ThroughThicknessProfile,
    create_default_library)

DATA = HERE / "data" / "results.json"

E, NU, ALPHA, T = 70e9, 0.3, 23e-6, 4e-3   # aluminium box walls
WIDTH, DEPTH = 0.4, 0.2                    # mid-line box, y across, z up (engine frame)
CURE = -150.0                              # service minus stress-free temperature [K]
SHELL_LENGTH, SHELL_SPAN = 6.0, 48
CAS_LENGTHS = ((3.0, 24), (6.0, 48), (12.0, 96), (20.0, 120))  # (length [m], span elements)
THETA = 30.0
SHELL_NAMES = {"cap_bottom": "bottom", "web_te": "right", "cap_top": "top", "web_le": "left"}


def _box(per_side=4, laminate_of=lambda side: 1):
    corners = [(-WIDTH / 2, -DEPTH / 2), (WIDTH / 2, -DEPTH / 2), (WIDTH / 2, DEPTH / 2), (-WIDTH / 2, DEPTH / 2)]
    pts, walls, k = {}, [], 1
    for i in range(4):
        a, b = np.array(corners[i]), np.array(corners[(i + 1) % 4])
        for j in range(per_side):
            pts[k] = tuple(a + (b - a) * j / per_side)
            k += 1
    n = len(pts)
    for i in range(1, n + 1):
        walls.append(MidlineWall(i, i, i % n + 1, laminate_of((i - 1) // per_side)))
    return MidlineGeometry(pts, walls)


def _iso_card(E_, nu, alpha):
    G = E_ / (2 * (1 + nu))
    return card_from_constants(E_, E_, G, nu, G, G, hygrothermal=HygrothermalProperties(alpha, alpha))


def _max_residual(r, geo):
    return max(float(np.abs(r.residual_wall_forces_at(w.wall_id, s)).max())
               for w in geo.walls for s in np.linspace(0.0, geo.length(w), 4))


# ----------------------------------------------------------------------------- 1: closed forms
def closed_forms():
    out = {}
    geo = _box()
    an = ThinWalledSectionAnalysis(geo, {1: WallLaminate.isotropic(E, NU, T, alpha=ALPHA)})
    scale = E * T * ALPHA * 100.0
    r = an.hygrothermal(HygrothermalState(delta_temperature=100.0))
    out["uniform"] = {"eps": r.free_strains[0], "eps closed form": ALPHA * 100.0,
                      "N_T": r.forces[0], "EA alpha dT": an.stiffness[0, 0] * ALPHA * 100.0,
                      "residual": _max_residual(r, geo) / scale}
    field = LinearSectionField(10.0, (300.0, -500.0))
    r = an.hygrothermal(field)
    out["linear"] = {"kappa_y": r.free_strains[1], "kappa_y closed form": -500.0 * ALPHA,
                     "kappa_z": r.free_strains[2], "kappa_z closed form": -300.0 * ALPHA,
                     "residual": _max_residual(r, geo) / scale}
    # one hot wall: F_T = int E alpha dT (1, z, -y) dA over the top wall (hoop free: E)
    top = [w.wall_id for w in geo.walls if np.allclose([geo.points[w.start][1], geo.points[w.end][1]], DEPTH / 2)]
    r = an.hygrothermal({wid: HygrothermalState(delta_temperature=60.0) for wid in top})
    out["hot wall"] = {"N_T": r.forces[0], "M_T": r.forces[1],
                       "N_T closed form": E * ALPHA * 60.0 * WIDTH * T,
                       "M_T closed form": E * ALPHA * 60.0 * WIDTH * T * DEPTH / 2}
    # Timoshenko's bimetal strip: steel under aluminium
    t1, t2, dT = 1e-3, 1.5e-3, 100.0
    lam = {1: WallLaminate([make_ply(_iso_card(200e9, 0.3, 12e-6), t1), make_ply(_iso_card(70e9, 0.3, 23e-6), t2)])}
    strip = MidlineGeometry({1: (-0.02, 0.0), 2: (0.0, 0.0), 3: (0.02, 0.0)},
                            [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)])
    sa = ThinWalledSectionAnalysis(strip, lam)
    r = sa.hygrothermal(HygrothermalState(delta_temperature=dT))
    m, n, h = t1 / t2, 200e9 / 70e9, t1 + t2
    kappa = 6 * (23e-6 - 12e-6) * dT * (1 + m) ** 2 / (h * (3 * (1 + m) ** 2 + (1 + m * n) * (m ** 2 + 1 / (m * n))))
    plies = SaintVenantRecovery(sa).at(1, 0.01, np.zeros(6), hygrothermal=r).plies
    eps0 = r.free_strains[0]
    out["bimetal"] = {"kappa": r.free_strains[1], "Timoshenko": kappa,
                      "n": [p.n for p in plies], "sigma": [p.stress_wall[0] for p in plies],
                      "sigma closed form": [(200e9 if p.ply == 0 else 70e9) / 0.7 *
                                            (eps0 + kappa * p.n - (12e-6 if p.ply == 0 else 23e-6) * dT) for p in plies]}
    # helical box: every wall one carbon ply at THETA, cured and dried
    lib = create_default_library()
    card = lib.get("T300/5208")
    out["helical"] = []
    for angle in (THETA, -20.0):
        lam = {1: WallLaminate([make_ply(card, 2e-3, angle)])}
        state = HygrothermalState(delta_temperature=-100.0, delta_moisture=0.005)
        r = ThinWalledSectionAnalysis(geo, lam).hygrothermal(state)
        N_T, _ = HygrothermalEngine().resultants(lam[1].laminate, state)
        e = np.linalg.solve(lam[1].A(), N_T)
        out["helical"].append({"angle": angle, "eps": r.free_strains[0], "eps CLT": e[0], "twist": r.free_strains[5],
                               "twist closed form": e[2] * 2 * (WIDTH + DEPTH) / (2 * WIDTH * DEPTH)})
    # cure stresses in a cross-ply carbon box: each wall is free in its plane (hoop free), so
    # its plies carry the free CLT plate's residual stresses
    lam = WallLaminate([make_ply(card, 0.25e-3, a) for a in (0, 90, 90, 0)])
    an = ThinWalledSectionAnalysis(geo, {1: lam})
    state = HygrothermalState(delta_temperature=CURE)
    r = an.hygrothermal(state)
    plies = SaintVenantRecovery(an).at(2, 0.05, np.zeros(6), hygrothermal=r).plies
    N_T, _ = HygrothermalEngine().resultants(lam.laminate, state)
    e = np.linalg.solve(lam.A(), N_T)
    clt = []
    for p in plies:
        ply = lam.lcm_plies[p.ply]
        free = HygrothermalEngine().global_free_strain(ply, state, p.n, lam.offset)
        s = np.asarray(ply.Q_bar) @ (e - free)
        c, sn = np.cos(np.radians(ply.angle)), np.sin(np.radians(ply.angle))
        clt.append([c * c * s[0] + sn * sn * s[1] + 2 * c * sn * s[2], sn * sn * s[0] + c * c * s[1] - 2 * c * sn * s[2]])
    out["cure"] = {"n": [p.n for p in plies], "ply": [p.ply for p in plies],
                   "sigma_11": [p.stress_ply[0] for p in plies], "sigma_22": [p.stress_ply[1] for p in plies],
                   "CLT": clt, "free strains": r.free_strains.tolist(), "eps CLT": e[0]}
    return out


# ----------------------------------------------------------------------------- 2, 3: shell
def _shell_case(lib, layup, states, length=SHELL_LENGTH, n_span=SHELL_SPAN):
    from shell_fem import BoundaryConditions, LoadCase, ResultsExtractor, StructuralGlobalSolver

    B = box.SPAR
    sec = box.thin(lib, layup, b=B)
    r = sec.hygrothermal(states).response
    an = sec.analysis
    b = box.shell(lib, layup, length, n_width=8, n_depth=4, n_span=n_span, b=B)
    mesh = b.mesh
    case = LoadCase("hygrothermal")
    for shell_name, name in SHELL_NAMES.items():
        if name in states:
            case.set_hygrothermal(states[name], b.element_sets[shell_name])
    sol = StructuralGlobalSolver().solve(mesh, BoundaryConditions().clamp(b.node_sets["root"]), case)
    xyz = {n: np.asarray(mesh.node_coordinates(n)) for n in mesh.node_ids}
    w_, h_ = B.width - B.wall, B.depth - B.wall

    def kinematics(z):
        """Plane fit of u_z (stretch and slopes) and two rotations about z: the caps' and the webs'."""
        nodes = [n for n, p in xyz.items() if abs(p[2] - z) < 1e-9]
        P = np.array([xyz[n] for n in nodes])
        d = np.array([sol.node_displacement(n)[:3] for n in nodes])
        a, bx, cy = np.linalg.lstsq(np.column_stack([np.ones(len(P)), P[:, 0], P[:, 1]]), d[:, 2], rcond=None)[0]

        def at(x, y):
            return d[int(np.argmin((P[:, 0] - x) ** 2 + (P[:, 1] - y) ** 2))]
        caps = -(at(0.0, h_ / 2)[0] - at(0.0, -h_ / 2)[0]) / h_
        webs = (at(w_ / 2, 0.0)[1] - at(-w_ / 2, 0.0)[1]) / w_
        return np.array([a, bx, cy, caps, webs])

    zs = np.asarray(b.span_positions)
    z1, z2 = zs[int(0.45 * (len(zs) - 1))], zs[int(0.7 * (len(zs) - 1))]
    g = (kinematics(z2) - kinematics(z1)) / (z2 - z1)
    # mesh (x, y, z) = engine (y, z, x), the same handedness: rotations about z are the engine's twist
    shell = {"eps": g[0], "kappa_y": g[2], "kappa_z": -g[1], "twist": 0.5 * (g[3] + g[4]),
             "caps rotation rate": g[3], "webs rotation rate": g[4]}
    thin = {"eps": r.free_strains[0], "kappa_y": r.free_strains[1], "kappa_z": r.free_strains[2],
            "twist": r.free_strains[5]}
    # residual axial wall force round the section at mid-span (Gauss points of the shell)
    gp = ResultsExtractor(sol, case).gauss_points()
    zc = 0.5 * (z1 + z2)
    dz = length / n_span
    sel = np.where(np.abs(gp.xyz[:, 2] - zc) < 0.5 * dz)[0]
    sel = sel[np.abs(gp.xyz[sel, 2] - gp.xyz[sel, 2].min()) < 1e-9]  # one row of Gauss points
    geo = an.section
    rows = []
    for i in sel:
        p = gp.xyz[i, :2]
        for w in geo.walls:
            a, _ = geo.endpoints(w)
            t = geo.tangent(w)
            s = float((p - a) @ t)
            if -1e-9 <= s <= geo.length(w) + 1e-9 and np.linalg.norm(p - a - s * t) < 1e-6:
                perimeter = _perimeter_position(geo, w, s)
                rows.append([perimeter, float(gp.N[i][0]), float(r.residual_wall_forces_at(w.wall_id, s)[0])])
                break
    rows.sort()
    lam = an.laminates[geo.walls[0].laminate_id]
    hot = next(iter(states.values()))
    from anisotropic_section_model.thin_walled.hygrothermal import wall_free_resultants
    return {"thin": thin, "shell": shell, "residual": rows, "measured between": [float(z1), float(z2)],
            "free force scale": float(np.abs(wall_free_resultants(lam, hot)[:3]).max())}


def _perimeter_position(geo, wall, s):
    """Distance round the box from its bottom-left corner, counter-clockwise."""
    total = 0.0
    for w in geo.walls:
        if w.wall_id == wall.wall_id:
            return total + s
        total += geo.length(w)
    raise KeyError(wall.wall_id)


def shell_results():
    lib = create_default_library()
    cool = HygrothermalState(delta_temperature=-100.0)
    hot = HygrothermalState(delta_temperature=60.0)
    hot_wet = HygrothermalState(delta_temperature=60.0, delta_moisture=0.005)
    cross = {w: [0, 90, 90, 0] for w in box.WALLS}
    cases = {
        "CUS box, cooled 100 K": (box.cus(THETA, 4), {w: cool for w in box.WALLS}),
        "cross-ply box, top cap 60 K hot": (cross, {"top": hot}),
        "CUS box, top cap 60 K hot and wet": (box.cus(THETA, 4), {"top": hot_wet}),
    }
    out = {name: _shell_case(lib, layup, states) for name, (layup, states) in cases.items()}
    cas = []
    for length, n_span in CAS_LENGTHS:
        c = _shell_case(lib, box.cas(THETA, 4), {w: cool for w in box.WALLS}, length, n_span)
        c.pop("residual")
        cas.append({"length": length, **c})
    return {"cases": out, "CAS": cas}


# ----------------------------------------------------------------------------- 4: solid section
def _strip_mesh(lam, half_width, along, rows):
    geo = MidlineGeometry({1: (-half_width, 0.0), 2: (half_width, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=along, rows_per_ply=rows))


def solid_results():
    out = {}
    t1, t2, dT = 1e-3, 1.5e-3, 100.0
    lam = WallLaminate([make_ply(_iso_card(200e9, 0.3, 12e-6), t1), make_ply(_iso_card(70e9, 0.3, 23e-6), t2)])
    r = _strip_mesh(lam, 0.02, 20, 2).hygrothermal(HygrothermalState(delta_temperature=dT))
    out["bimetal kappa"] = r.free_strains[1]
    lib = create_default_library()
    card = lib.get("T300/5208")
    geo = _box(per_side=1)
    boxes = {"cross-ply box, cure": ([0, 90, 90, 0], 0.25e-3, HygrothermalState(delta_temperature=CURE)),
             f"helical box {THETA:g} deg, cured and wet": ([THETA] * 4, 0.5e-3,
                                                          HygrothermalState(delta_temperature=-100.0, delta_moisture=0.005))}
    out["boxes"] = {}
    for name, (angles, tp, state) in boxes.items():
        lam = WallLaminate([make_ply(card, tp, a) for a in angles])
        thin = ThinWalledSectionAnalysis(geo, {1: lam}).hygrothermal(state)
        an = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=16))
        sol = an.hygrothermal(state)
        F = sum(p.weight * p.Z.T @ q.stress for p, q in zip(an._points, an.point_stresses(hygrothermal=sol)))
        out["boxes"][name] = {"thin": thin.free_strains.tolist(), "solid": sol.free_strains.tolist(),
                              "residual forces": F.tolist(), "force scale": abs(sol.forces[0])}
    # [0/90]s strip cooled from cure: free-edge interlaminar stresses
    tp, b = 0.25e-3, 0.01
    lam = WallLaminate([make_ply(card, tp, a) for a in (0, 90, 90, 0)])
    state = HygrothermalState(delta_temperature=CURE)
    N_T, _ = HygrothermalEngine().resultants(lam.laminate, state)
    e = np.linalg.solve(lam.A(), N_T)
    ply = lam.lcm_plies[0]
    s_clt = np.asarray(ply.Q_bar) @ (e - HygrothermalEngine().global_free_strain(ply, state, 0.0, lam.offset))
    out["edge"] = {"CLT sigma_xx": s_clt[0], "CLT sigma_yy": s_clt[1], "ply thickness": tp, "half width": b,
                   "meshes": []}
    g, _ = np.polynomial.legendre.leggauss(6)
    for along, rows in ((40, 2), (80, 4)):
        an = _strip_mesh(lam, b, along, rows)
        sol = an.hygrothermal(state)
        centre = [q for q in an.point_stresses(hygrothermal=sol) if abs(q.y) < b / along and q.z > tp]
        top = sorted((x for x in an.interface_stresses(hygrothermal=sol, xi=tuple(g)) if abs(x[3] - tp) < 1e-9),
                     key=lambda x: x[2])
        y = np.array([x[2] for x in top])
        st = np.array([x[4] for x in top])
        half = y > 0
        out["edge"]["meshes"].append({
            "elements along": along, "rows per ply": rows,
            "centre sigma_xx": float(np.mean([q.stress[0] for q in centre])),
            "centre sigma_yy": float(np.mean([q.stress[1] for q in centre])),
            "int tau_yz centre to edge": float(np.trapezoid(st[half, 1], y[half])),
            "int sigma_zz across": float(np.trapezoid(st[:, 0], y)),
            "y": y.tolist(), "sigma_zz": st[:, 0].tolist(), "tau_yz": st[:, 1].tolist()})
    return out


EXOTHERM = 40.0       # peak temperature rise at the middle of the wall at gelation [K]
SHRINK = -2.0e-3      # transverse chemical shrinkage of a ply, eps*_22 = eps*_33 [-]


def _exotherm_profile(lam):
    """Cure from the gel state: ``dT(n) = CURE - EXOTHERM (1 - (2 n / h)^2)`` across the wall
    (the middle gelled hotter, so it cools further), written ply by ply in LCM's ``zeta``,
    with the chemical shrinkage as each ply's eigenstrain."""
    z = lam.interfaces
    h, mid = float(z[-1] - z[0]), 0.5 * float(z[-1] + z[0])
    temps = []
    for zb, zt in zip(z[:-1], z[1:]):
        m, a = 0.5 * (zb + zt) - mid, 0.5 * (zt - zb)       # n - mid = m + a zeta
        k = 4.0 / h**2
        temps.append([CURE - EXOTHERM * (1.0 - k * m * m), EXOTHERM * k * 2.0 * m * a, EXOTHERM * k * a * a])
    eig = [[0.0, SHRINK, SHRINK, 0.0, 0.0, 0.0]] * len(temps)
    return ThroughThicknessProfile.per_ply(temperature=temps, eigenstrain=eig)


def general_results():
    out = {}
    card = create_default_library().get("T300/5208")
    lam = WallLaminate([make_ply(card, 0.5e-3, a) for a in (0, 90, 0, 90, 90, 0, 90, 0)])
    prof = _exotherm_profile(lam)
    # a linear state and the same state written ply by ply
    state = HygrothermalState(delta_temperature=CURE, temperature_gradient=1e4)
    thin = ThinWalledSectionAnalysis(_box(per_side=1), {1: lam})
    a, b = thin.hygrothermal(state), thin.hygrothermal(ThroughThicknessProfile.from_state(state, lam.laminate))
    out["profile = state"] = {"state": a.free_strains.tolist(), "profile": b.free_strains.tolist()}
    # a free strip: classical laminate theory ply by ply
    geo = MidlineGeometry({1: (-0.05, 0.0), 2: (0.05, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    strip = ThinWalledSectionAnalysis(geo, {1: lam})
    r = strip.hygrothermal(prof)
    p = SaintVenantRecovery(strip).at(1, 0.05, np.zeros(6), points_per_ply=5, hygrothermal=r)
    eng = HygrothermalEngine()
    e = np.linalg.solve(lam.ABD(), eng.resultant_vector(lam.laminate, prof))
    rows = []
    for q in p.plies:
        f = eng.free_strain_in_ply(lam.laminate, q.ply, prof, q.n)
        clt = np.asarray(lam.laminate.plies[q.ply].Q_bar) @ (e[:3] + q.n * e[3:] - f)
        rows.append([q.ply, q.n, *q.stress_wall, *clt])
    out["strip"] = {"rows": rows, "strains": p.strains.tolist(), "CLT strains": e.tolist()}
    # a box of the wall, meshed through the plies
    geo = _box(per_side=1)
    thin = ThinWalledSectionAnalysis(geo, {1: lam}).hygrothermal(prof)
    an = SolidSectionAnalysis(SectionMesh.from_thin_walled(geo, {1: lam}, elements_along=16, rows_per_ply=2))
    sol = an.hygrothermal(prof)
    F = sum(pt.weight * pt.Z.T @ q.stress for pt, q in zip(an._points, an.point_stresses(hygrothermal=sol)))
    out["box"] = {"thin": thin.free_strains.tolist(), "solid": sol.free_strains.tolist(),
                  "residual forces": F.tolist(), "force scale": abs(sol.forces[0])}
    # homogeneous anisotropic section, expansion with a shear term, plus a uniform eigenstrain
    ht = HygrothermalProperties.from_vectors([1e-6, 3e-5, 3e-5, 0.0, 0.0, 4e-6])
    mat = SolidMaterial.from_elastic(card.elastic, card.density, ht)
    mesh = SectionMesh.rectangle(0.08, 0.04, 8, 4, mat)
    mesh.theta = [30.0] * len(mesh.elements)
    an = SolidSectionAnalysis(mesh)
    point = PlyProfile(temperature=CURE, eigenstrain=[0.0, SHRINK, SHRINK, 0.0, 0.0, 0.0])
    sol = an.hygrothermal(point)
    eps = mat.free_strain_in_section(CURE, 0.0, 30.0, 0.0, [0.0, SHRINK, SHRINK, 0.0, 0.0, 0.0])
    stress = max(np.abs(q.stress).max() for q in an.point_stresses(hygrothermal=sol))
    out["anisotropic"] = {"free strains": sol.free_strains.tolist(),
                          "expected": [eps[0], 0.0, 0.0, eps[5], eps[4], 0.0],
                          "max stress": stress, "stress scale": float(np.abs(an.stiffness).max() * np.abs(eps).max()
                                                                      / (0.08 * 0.04))}
    return out


END_MODES = 24       # slowest decaying modes in each end zone of the CAS box


def _all_decaying(an):
    """Every decaying pair of a small section (a dense solve of the shift-inverted pencil with
    the central space projected out, as ``SectionSpectrum`` iterates on it)."""
    import scipy.linalg as sl

    spec = SectionSpectrum(an, n_modes=2)
    n, L, sigma = spec.n, spec.length, 1e-3
    apply, P = spec._solve_pencil(sigma), spec._projector
    nu, Z = sl.eig(np.column_stack([P(apply(P(e))) for e in np.eye(2 * n)]))
    ok = np.abs(nu) > 1e-8 * np.abs(nu).max()
    lam = (sigma + 1.0 / nu[ok]) / L
    Z = Z[:n, ok]
    return [(lam[i], an.T @ Z[:, i]) for i in np.where(lam.real < 0)[0]], n


def end_zone_results(shell):
    out = {}
    # the whole spectrum of a small bimetal strip: both end conditions exactly
    lam = WallLaminate([make_ply(_iso_card(200e9, 0.3, 12e-6), 1e-3), make_ply(_iso_card(70e9, 0.3, 23e-6), 1.5e-3)])
    an = _strip_mesh(lam, 0.01, 6, 1)
    modes, n = _all_decaying(an)
    hot = HygrothermalState(delta_temperature=100.0)
    out["bimetal"] = {"free dofs": n, "modes": len(modes),
                      "free residual": HygrothermalEndZone(an, hot, end="free", modes=modes).traction_residual,
                      "clamped residual": HygrothermalEndZone(an, hot, end="clamped", modes=modes).displacement_residual}
    # part 3's CAS box meshed in 2D: clamped root, free tip
    lib = create_default_library()
    sec = box.thin(lib, box.cas(THETA, 4), b=box.SPAR).analysis
    mesh = SectionMesh.from_thin_walled(sec.section, sec.laminates, elements_along=8)
    an = SolidSectionAnalysis(mesh)
    cool = HygrothermalState(delta_temperature=-100.0)
    root = HygrothermalEndZone(an, cool, n_modes=END_MODES, end="clamped", side="start")
    tip = HygrothermalEndZone(an, cool, n_modes=END_MODES, end="free", side="end")
    slow = root.lams[np.argmin(np.abs(root.lams.real))]
    B = box.SPAR
    w, h = B.width - B.wall, B.depth - B.wall
    nodes = mesh.nodes
    near = [int(np.argmin((nodes[:, 0] - y) ** 2 + (nodes[:, 1] - z) ** 2))
            for y, z in ((0.0, h / 2), (0.0, -h / 2), (w / 2, 0.0), (-w / 2, 0.0))]

    def rotations(g):
        top, bot, right, left = near
        return np.array([-(g[3 * top + 1] - g[3 * bot + 1]) / h, (g[3 * right + 2] - g[3 * left + 2]) / w])

    twist = float(root.response.free_strains[5])
    rows = []
    for c in shell["CAS"]:
        length = c["length"]
        z1, z2 = c["measured between"]

        def g(x):
            return root.decaying_displacement(x) + tip.decaying_displacement(x - length)

        caps, webs = (rotations(g(z2)) - rotations(g(z1))) / (z2 - z1) + twist
        rows.append({"length": length, "caps": float(caps), "webs": float(webs),
                     "shell caps": c["shell"]["caps rotation rate"], "shell webs": c["shell"]["webs rotation rate"]})
    out["CAS"] = {"rows": rows, "slowest lambda": [slow.real, abs(slow.imag)], "free twist": twist,
                  "clamped residual": root.displacement_residual, "free residual": tip.traction_residual}
    return out


def solve():
    shell = shell_results()
    return {"closed forms": closed_forms(), "shell": shell, "solid": solid_results(),
            "general": general_results(), "end zones": end_zone_results(shell)}


# ----------------------------------------------------------------------------- checks
def check(r) -> Checks:
    c = Checks("47 thermal and moisture")
    cf = r["closed forms"]
    u = cf["uniform"]
    c.close("uniform 100 K, homogeneous box: eps = alpha dT", u["eps"], u["eps closed form"], 1e-12, "closed form")
    c.close("uniform 100 K: N_T = EA alpha dT", u["N_T"], u["EA alpha dT"], 1e-12, "closed form")
    c.close("uniform 100 K: no residual wall force", u["residual"], 0.0, 1e-9, "closed form", scale=1.0)
    li = cf["linear"]
    c.close("field linear over the section: kappa_y = alpha dT/dz", li["kappa_y"], li["kappa_y closed form"], 1e-10, "closed form")
    c.close("field linear over the section: kappa_z = -alpha dT/dy", li["kappa_z"], li["kappa_z closed form"], 1e-10, "closed form")
    c.close("field linear over the section: no residual wall force", li["residual"], 0.0, 1e-9, "closed form", scale=1.0)
    hw = cf["hot wall"]
    c.close("one hot wall: N_T = E alpha dT A_wall", hw["N_T"], hw["N_T closed form"], 1e-10, "beam theory")
    c.close("one hot wall: M_T = E alpha dT A_wall z_wall", hw["M_T"], hw["M_T closed form"], 1e-10, "beam theory")
    bm = cf["bimetal"]
    c.close("bimetal strip curvature", bm["kappa"], bm["Timoshenko"], 1e-9, "Timoshenko 1925")
    peak = max(abs(v) for v in bm["sigma closed form"])
    for k, (s, ref) in enumerate(zip(bm["sigma"], bm["sigma closed form"])):
        c.close(f"bimetal strip stress, point {k}", s, ref, 1e-6, "plate bimetal, E/(1-nu)", scale=peak)
    for h in cf["helical"]:
        c.close(f"helical box {h['angle']:g} deg: eps = CLT", h["eps"], h["eps CLT"], 2e-3, "CLT")
        c.close(f"helical box {h['angle']:g} deg: twist = P gamma / 2A", h["twist"], h["twist closed form"], 2e-3, "closed form")
    cu = cf["cure"]
    c.close("cure: box stretch = free CLT plate", cu["free strains"][0], cu["eps CLT"], 1e-9, "CLT")
    peak = max(max(abs(a), abs(b)) for a, b in cu["CLT"])
    for k, (s1, s2, ref) in enumerate(zip(cu["sigma_11"], cu["sigma_22"], cu["CLT"])):
        if k % 3 == 1:
            c.close(f"cure: ply {cu['ply'][k]} sigma_11 = CLT", s1, ref[0], 1e-8, "CLT", scale=peak)
            c.close(f"cure: ply {cu['ply'][k]} sigma_22 = CLT", s2, ref[1], 1e-8, "CLT", scale=peak)
    for name, s in r["shell"]["cases"].items():
        th, sh = s["thin"], s["shell"]
        c.close(f"{name}: eps", th["eps"], sh["eps"], 1e-3, "shell")
        big = max(abs(th[k]) for k in ("kappa_y", "kappa_z", "twist"))
        for k in ("kappa_y", "kappa_z", "twist"):
            if abs(th[k]) > 1e-3 * big:
                c.close(f"{name}: {k}", th[k], sh[k], 1e-3, "shell")
        res = np.array(s["residual"])
        if "hot" in name:
            c.close(f"{name}: residual N_xx round the section (largest difference over largest value)",
                    float(np.abs(res[:, 1] - res[:, 2]).max()), 0.0, 0.03, "shell", scale=float(np.abs(res[:, 1]).max()))
        else:
            c.close(f"{name}: residual N_xx small in both (over the free resultant)",
                    float(np.abs(res[:, 1:]).max()), 0.0, 0.03, "shell", scale=s["free force scale"])
    cas = r["shell"]["CAS"]
    spread = [abs(x["shell"]["caps rotation rate"] - x["shell"]["webs rotation rate"]) for x in cas]
    twist = abs(cas[0]["thin"]["twist"])
    c.true("CAS, cooled 100 K: at 3 m the caps and webs rotate apart by over 10 x the beam twist",
           spread[0] > 10 * twist, "shell", value=spread[0] / twist)
    c.true("CAS: the distortion dies away as the box gets longer", all(a > b for a, b in zip(spread, spread[1:])),
           "shell")
    last = cas[-1]
    for q in ("eps", "kappa_y", "twist"):
        c.close(f"CAS, cooled 100 K, {last['length']:g} m: {q}", last["thin"][q], last["shell"][q], 0.05, "shell")
    so = r["solid"]
    c.close("solid: bimetal strip curvature", so["bimetal kappa"], cf["bimetal"]["Timoshenko"], 1e-9, "Timoshenko 1925")
    for name, bx in so["boxes"].items():
        tol = 1e-4 if "cross" in name else 2e-2
        c.close(f"solid {name}: eps = thin-walled", bx["solid"][0], bx["thin"][0], tol, "thin-walled section")
        if abs(bx["thin"][5]) > 1e-9:
            c.close(f"solid {name}: twist = thin-walled", bx["solid"][5], bx["thin"][5], tol, "thin-walled section")
        c.close(f"solid {name}: residual state carries no axial force or moment",
                float(np.abs(bx["residual forces"][:3]).max()), 0.0, 1e-8, "equilibrium", scale=bx["force scale"])
    ed = so["edge"]
    fine = ed["meshes"][-1]
    c.close("solid [0/90]s strip, cure: sigma_yy of the 0 ply at the centre = CLT", fine["centre sigma_yy"],
            ed["CLT sigma_yy"], 1e-3, "CLT")
    force = abs(ed["CLT sigma_yy"]) * ed["ply thickness"]
    c.close("solid [0/90]s strip: interface shear, centre to edge = top ply's transverse force",
            abs(fine["int tau_yz centre to edge"]), force, 5e-2, "equilibrium")
    c.close("solid [0/90]s strip: interface sigma_zz has no resultant across the width",
            fine["int sigma_zz across"], 0.0, 5e-3, "equilibrium",
            scale=float(np.abs(fine["sigma_zz"]).max()) * ed["half width"])
    ge = r["general"]
    ps = ge["profile = state"]
    c.close("profile written from a linear state: the state's free strains", ps["profile"][0], ps["state"][0],
            1e-12, "same load")
    st = ge["strip"]
    c.close("exotherm cure + shrinkage, free strip: mid-surface strains = CLT",
            float(np.abs(np.subtract(st["strains"], st["CLT strains"])).max()), 0.0, 1e-9, "CLT",
            scale=float(np.abs(st["CLT strains"]).max()))
    rows = np.array(st["rows"])
    peak = float(np.abs(rows[:, 5:]).max())
    c.close("exotherm cure + shrinkage, free strip: every ply stress = CLT (largest difference)",
            float(np.abs(rows[:, 2:5] - rows[:, 5:]).max()), 0.0, 1e-9, "CLT", scale=peak)
    bx = ge["box"]
    c.close("exotherm cure + shrinkage, box meshed through the plies: eps = thin-walled", bx["solid"][0],
            bx["thin"][0], 2e-4, "thin-walled section")
    c.close("exotherm cure + shrinkage, box: residual state carries no axial force or moment",
            float(np.abs(bx["residual forces"][:3]).max()), 0.0, 1e-8, "equilibrium", scale=bx["force scale"])
    an = ge["anisotropic"]
    c.close("anisotropic section, shear expansion + eigenstrain: psi_T = the uniform strain's beam part",
            float(np.abs(np.subtract(an["free strains"], an["expected"])).max()), 0.0, 1e-10, "closed form",
            scale=float(np.abs(an["expected"]).max()))
    c.close("anisotropic section, shear expansion + eigenstrain: no stress", an["max stress"], 0.0, 1e-8,
            "closed form", scale=an["stress scale"])
    ez = r["end zones"]
    bm = ez["bimetal"]
    c.true(f"bimetal strip: the whole spectrum is n - 6 decaying modes ({bm['modes']} of {bm['free dofs']} unknowns)",
           bm["modes"] == bm["free dofs"] - 6, "spectrum")
    c.close("bimetal strip, whole spectrum: a free end is traction free", bm["free residual"], 0.0, 1e-8,
            "exact end condition", scale=1.0)
    c.close("bimetal strip, whole spectrum: a clamped end holds every node", bm["clamped residual"], 0.0, 1e-8,
            "exact end condition", scale=1.0)
    for row in ez["CAS"]["rows"]:
        spread = row["caps"] - row["webs"]
        ref = row["shell caps"] - row["shell webs"]
        tol = 0.1 if row["length"] < 10 else 0.05
        c.close(f"CAS box, {row['length']:g} m, cooled 100 K: caps minus webs rotation rate at mid-span, "
                "from the end zones", spread, ref, tol, "shell")
    return c


# ----------------------------------------------------------------------------- figures
def figures(r):
    fig, axs = plt.subplots(3, 2, figsize=(13.0, 13.0))
    ax = axs.ravel()
    s = r["shell"]["cases"]["cross-ply box, top cap 60 K hot"]
    res = np.array(s["residual"])
    ax[0].plot(res[:, 0], res[:, 2] / 1e3, color=SERIES[0], label="thin-walled section")
    ax[0].plot(res[:, 0], res[:, 1] / 1e3, "o", ms=4, color=REFERENCE, mfc="none", label="shell, mid-span")
    for x in np.cumsum([WIDTH, DEPTH, WIDTH])[:3]:
        ax[0].axvline(x, color=TEXT_SECONDARY, lw=0.6, ls=":")
    ax[0].set_xlabel("distance round the box from the bottom-left corner [m]")
    ax[0].set_ylabel("residual axial wall force N_xx [kN/m]")
    ax[0].set_title("Hot top cap (60 K), cross-ply carbon box")
    top = ax[0].get_ylim()[1]
    for x, name in zip((0.5 * WIDTH, WIDTH + 0.5 * DEPTH, 1.5 * WIDTH + DEPTH, 2 * WIDTH + 1.5 * DEPTH),
                       ("bottom cap", "right web", "top cap (hot)", "left web")):
        ax[0].text(x, 0.9 * top, name, ha="center", color=TEXT_SECONDARY, fontsize=8)
    ax[0].legend(loc="center left")

    cu = r["closed forms"]["cure"]
    n = np.array(cu["n"]) * 1e3
    ax[1].plot(np.array(cu["sigma_22"]) / 1e6, n, color=SERIES[1], label="sigma_22, thin-walled section")
    ax[1].plot(np.array(cu["sigma_11"]) / 1e6, n, color=SERIES[0], label="sigma_11, thin-walled section")
    clt = np.array(cu["CLT"]) / 1e6
    ax[1].plot(clt[:, 1], n, "o", ms=4, color=REFERENCE, mfc="none", label="free CLT plate")
    ax[1].plot(clt[:, 0], n, "o", ms=4, color=REFERENCE, mfc="none")
    ax[1].axvline(0.0, color=TEXT_SECONDARY, lw=0.6)
    ax[1].set_xlabel("ply stress [MPa]")
    ax[1].set_ylabel("height through the wall [mm]")
    ax[1].set_title(f"Cure stresses, [0/90]s carbon walls, {CURE:g} K")
    ax[1].legend(fontsize=8)

    labels, thin, shell = [], [], []
    for k, case in r["shell"]["cases"].items():
        for q in ("eps", "kappa_y", "twist"):
            th, sh = case["thin"][q], case["shell"][q]
            if abs(th) > 1e-9:
                labels.append(f"{k}: {q}")
                thin.append(th)
                shell.append(sh)
    x = np.arange(len(labels))[::-1]
    ax[2].barh(x, 100 * (np.array(thin) / np.array(shell) - 1.0), color=SERIES[0])
    ax[2].axvline(0.0, color=REFERENCE, lw=0.8)
    ax[2].set_yticks(x)
    ax[2].set_yticklabels(labels, fontsize=8)
    ax[2].set_xlabel("thin-walled over shell - 1 [%]")
    ax[2].set_title("Free beam strains against the shell, 6 m box")

    cas = r["shell"]["CAS"]
    L = [x["length"] for x in cas]
    thin_twist = cas[0]["thin"]["twist"]
    ax[3].plot(L, [x["shell"]["caps rotation rate"] / thin_twist for x in cas], "s-", color=SERIES[0],
               label="caps' rotation rate, shell")
    ax[3].plot(L, [x["shell"]["webs rotation rate"] / thin_twist for x in cas], "^-", color=SERIES[1],
               label="webs' rotation rate, shell")
    ax[3].plot(L, [x["shell"]["twist"] / thin_twist for x in cas], "o-", color=SERIES[2], label="twist (their mean), shell")
    ax[3].axhline(1.0, color=REFERENCE, ls="--", lw=1.0, label="thin-walled section")
    ax[3].set_xlabel("box length [m] (measured between 45 % and 70 % of it)")
    ax[3].set_ylabel("rate over the thin-walled twist rate")
    ax[3].set_title("CAS box cooled 100 K: the clamp's end zone")
    ax[3].legend(fontsize=8)

    ed = r["solid"]["edge"]
    b = ed["half width"]
    for k, m in enumerate(ed["meshes"]):
        y = (b - np.abs(np.array(m["y"]))) / ed["ply thickness"]
        mask = np.array(m["y"]) > 0
        lab = f"{m['elements along']} x {m['rows per ply']} per ply"
        ax[4].plot(y[mask], np.array(m["sigma_zz"])[mask] / 1e6, color=SERIES[0], alpha=0.5 + 0.5 * k,
                   label=f"sigma_zz, {lab}")
        ax[4].plot(y[mask], np.array(m["tau_yz"])[mask] / 1e6, color=SERIES[1], alpha=0.5 + 0.5 * k,
                   label=f"tau_yz, {lab}")
    ax[4].axhline(0.0, color=TEXT_SECONDARY, lw=0.6)
    ax[4].set_xscale("log")
    ax[4].set_xlabel("distance from the free edge / ply thickness")
    ax[4].set_ylabel("stress on the 0/90 interface [MPa]")
    ax[4].set_title(f"[0/90]s strip, {CURE:g} K: free-edge stresses (2D section)")
    ax[4].legend(fontsize=8)

    labels, rel = [], []
    for name, bx in r["solid"]["boxes"].items():
        for k, q in ((0, "eps"), (5, "twist")):
            if abs(bx["thin"][k]) > 1e-9:
                labels.append(f"{name}: {q}")
                rel.append(100 * (bx["solid"][k] / bx["thin"][k] - 1.0))
    x = np.arange(len(labels))[::-1]
    ax[5].barh(x, rel, color=SERIES[0])
    ax[5].axvline(0.0, color=REFERENCE, lw=0.8)
    ax[5].set_yticks(x)
    ax[5].set_yticklabels(labels, fontsize=8)
    ax[5].set_xlabel("2D section over thin-walled section - 1 [%]")
    ax[5].set_title("Boxes meshed ply by ply against the thin-walled section")
    fig.tight_layout()
    save(fig, __file__, "thermal_and_moisture.png")


def report(r):
    cf = r["closed forms"]
    print("1. Closed forms")
    print(f"   bimetal strip curvature {cf['bimetal']['kappa']:.8g} 1/m (Timoshenko {cf['bimetal']['Timoshenko']:.8g})")
    for h in cf["helical"]:
        print(f"   helical box {h['angle']:g} deg: twist {h['twist']:.6g} rad/m (closed form {h['twist closed form']:.6g})")
    cu = cf["cure"]
    print(f"   cure {CURE:g} K, [0/90]s: sigma_22 in the 0 plies {cu['sigma_22'][1] / 1e6:.2f} MPa, "
          f"in the 90 plies {cu['sigma_22'][4] / 1e6:.2f} MPa")
    print("2-3. Shell (6 m box, free strains between 45 % and 70 % of the span)")
    for name, s in list(r["shell"]["cases"].items()) + [(f"CAS box, cooled 100 K, {x['length']:g} m", x)
                                                        for x in r["shell"]["CAS"]]:
        th, sh = s["thin"], s["shell"]
        print(f"   {name}")
        for q in ("eps", "kappa_y", "kappa_z", "twist"):
            print(f"      {q:8s} thin {th[q]: .6e}  shell {sh[q]: .6e}")
        print(f"      caps / webs rotation rate {sh['caps rotation rate']: .3e} / {sh['webs rotation rate']: .3e}")
    so = r["solid"]
    print("4. Section meshed in 2D")
    print(f"   bimetal strip curvature {so['bimetal kappa']:.8g} 1/m")
    for name, bx in so["boxes"].items():
        print(f"   {name}: eps {bx['solid'][0]:.6e} (thin {bx['thin'][0]:.6e}), twist {bx['solid'][5]:.6e} "
              f"(thin {bx['thin'][5]:.6e})")
    ed = so["edge"]
    for m in ed["meshes"]:
        print(f"   [0/90]s strip {m['elements along']} x {m['rows per ply']}: centre sigma_xx {m['centre sigma_xx'] / 1e6:.2f} "
              f"(CLT {ed['CLT sigma_xx'] / 1e6:.2f}) MPa, sigma_yy {m['centre sigma_yy'] / 1e6:.2f} "
              f"(CLT {ed['CLT sigma_yy'] / 1e6:.2f}) MPa; peak interface sigma_zz {np.abs(m['sigma_zz']).max() / 1e6:.1f} MPa")
    ge = r["general"]
    print("5. General free strains (exotherm cure + chemical shrinkage, 8 plies of 0.5 mm)")
    rows = np.array(ge["strip"]["rows"])
    for k in (0, 2):
        sel = rows[rows[:, 0] == k]
        print(f"   free strip, ply {k}: sigma_ss {sel[0, 3] / 1e6:.2f} to {sel[-1, 3] / 1e6:.2f} MPa "
              f"(CLT {sel[0, 6] / 1e6:.2f} to {sel[-1, 6] / 1e6:.2f})")
    bx = ge["box"]
    print(f"   box: eps {bx['solid'][0]:.6e} (thin {bx['thin'][0]:.6e})")
    print(f"   anisotropic section: psi_T {np.round(ge['anisotropic']['free strains'], 9).tolist()}")
    ez = r["end zones"]
    cas = ez["CAS"]
    re, im = cas["slowest lambda"]
    print(f"6. End zones: CAS box slowest mode lambda = {re:.4f} +- {im:.4f}i 1/m (decay {-1 / re:.2f} m, "
          f"wavelength {2 * np.pi / im:.1f} m); left at the clamp {cas['clamped residual']:.2f}, "
          f"at the tip {cas['free residual']:.2f}; free twist {cas['free twist']:.3e} rad/m")
    for row in cas["rows"]:
        print(f"   {row['length']:4.0f} m: caps {row['caps']: .3e} webs {row['webs']: .3e} | shell caps "
              f"{row['shell caps']: .3e} webs {row['shell webs']: .3e}")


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
        r = json.loads(DATA.read_text())
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
