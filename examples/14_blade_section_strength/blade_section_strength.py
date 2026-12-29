"""Strength check of blade sections: section forces, then ply stresses, then failure exposures.

The three-cell NACA 0024 blade of examples 02 and 05 (1 m chord, 3 m long: glass skins,
carbon spar caps, two glass shear webs) is checked along its span for two tip load cases,
a flapwise and an edgewise one, each with a torque:

1. **Section forces.** A cantilever is statically determinate, so the six section forces at
   every cut follow from statics alone (``cut_forces``). Forces from a beam solve, and the
   envelope over load cases along a beam, are 1d-fem's (its ``ply_strength.txt``).
2. **Ply stresses.** ``SectionStrength.from_thin_walled`` recovers the ply stresses of every
   ply of every wall at each station from the coupled Saint-Venant solution of the section
   (with the interlaminar stresses from 3D equilibrium).
3. **Failure exposures.** Maximum stress, Tsai-Wu, Hashin and Puck at every point
   (``ply_failure``), the critical ply and where it is, and the envelope over the two cases.

Each step is checked against a shell model of the same blade (the geometry kernel's curved
8-node shell mesh, FSDT, skins on their mid-surface, spar caps stacked on the skin, a tip rib
through the shear centre): the ply stresses point by point at
mid-span, the largest exposure at every element row along the span, and the critical part,
ply and criterion. Then the same section meshed in 2D (``SectionStrength.from_solid``)
gives the same critical exposure away from the wall junctions.

4. **Interlaminar stresses at ply interfaces.** ``SolidSectionAnalysis.interface_stresses``
   takes each ply's stresses to the interface from its two rows nearest it. On a layered
   strip under a shear force it gives the closed form ``V Q / (D b)`` of a layered beam to
   round-off with nu = 0; with nu = 0.3 its mean across the width still does, and the free
   edges carry up to 30 % more. On the blade's spar cap it matches the thin-walled
   section's interlaminar stresses (from 3D equilibrium) at every interface through the cap
   and skin.

Figures: the exposure along the span for both cases and their envelope; the ply stresses
against the shell at mid-span; the exposure over the root section with its critical point;
the interlaminar shear on the layered strip and through the blade's spar cap.

Run with ``--reuse`` to redraw the figures and re-run the checks from ``data/results.json``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402

from _shared.binding import by_label  # noqa: E402
from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SEQUENTIAL, SERIES, TEXT_SECONDARY, plt, save  # noqa: E402
from _shared.frames import add_load, section_xy, yx  # noqa: E402
from _shared.torsion import add_rib  # noqa: E402

DATA = HERE / "data" / "results.json"
CHORD, LENGTH, N_SPAN = 1.0, 3.0, 16
H = 0.06  # element size round the section [m]
#: tip loads [F_X, F_Y, N, M_X, M_Y, M_Z] in B (X to the suction side, Y to the trailing edge)
#: through the tip rib at the shear centre: a flapwise and an edgewise case, each with a torque
CASES = {
    "flapwise": [30.0e3, 3.0e3, 0.0, 0.0, 0.0, -4.0e3],
    "edgewise": [-6.0e3, -40.0e3, 0.0, 0.0, 0.0, 3.0e3],
}
MID = 1.5            # station of the point-by-point comparison
VALID = (0.5, 2.6)   # rows away from the clamp and the tip rib, where Saint-Venant holds
JUNCTION = 0.05      # [m] 'away from the junctions': about five cap-and-skin stack thicknesses
SKIN_ANGLES = (0, 45, -45, -45, 45, 0)  # plies 2 and 3 are one -45 double ply


def blade_model(lib):
    """The kernel's curved shell mesh of the blade (8-node quads on the mid-surfaces) as a shell-fem model.

    The spar caps are stacked on the skin, offset inward, as the kernel builds them. The
    tip is left open: the tip rib is added per load case.
    """
    from implicit_geometry_kernel import Airfoil, BladeGeometry, Station
    from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
    from laminate_constitutive_model import FSDTModel
    from shell_fem import BladeBuilder

    lams = laminates(lib)
    skin, web, cap = lams["skin"], lams["web"], lams["cap"]
    airfoil = Airfoil.naca4("0024")
    stations = [Station(0.0, CHORD, airfoil, pitch_axis=0.3), Station(LENGTH, CHORD, airfoil, pitch_axis=0.3)]
    geo = BladeGeometry(stations, "2D-F-LC-0R", skin.thickness, spar_cap_thickness=cap.thickness,
                        shear_web_thickness=web.thickness, web_positions=(0.18, 0.48), pitch_axis=0.3, trailing_edge="pinch")
    mesh = quadratic_shell_mesh(shell_mesh(geo, h=H, zs=list(np.linspace(0.0, LENGTH, N_SPAN + 1))), geo)
    builder = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",))
    return builder.build(by_label(mesh, lams), FSDTModel())


def laminates(lib):
    """Glass skins and webs, carbon spar caps (stacked on the skin by the kernel)."""
    from laminate_constitutive_model import Laminate

    glass, carbon = lib.get("E-glass/epoxy"), lib.get("T300/5208")
    return {"skin": Laminate.from_angles(glass, list(SKIN_ANGLES), 0.5e-3),
            "web": Laminate.from_angles(glass, [45, -45, -45, 45], 0.5e-3),
            "cap": Laminate.from_angles(carbon, [0] * 16, 0.5e-3)}


#: the kernel's wall names, grouped into the parts the checks and figures report
PARTS = {"spar_cap": "spar_cap", "shear_web_0": "web_fwd", "shear_web_1": "web_aft",
         ":leading_edge": "le_panel", ":trailing_edge": "te_panel"}


def part(name):
    for key, label in PARTS.items():
        if name.startswith(key) or name.endswith(key):
            return label
    return name


def cut_forces(z, tip, centre):
    """Section forces ``[F_X, F_Y, N, M_X, M_Y, M_Z]`` about the section origin at the cut ``z``
    of the cantilever, for the tip load ``tip`` applied at the point ``centre`` (X, Y): statics
    alone (B is right-handed)."""
    Fx, Fy, N, Mx, My, Mz = tip
    xs, ys = centre
    a = LENGTH - z
    return np.array([Fx, Fy, N, Mx - Fy * a + ys * N, My + Fx * a - xs * N, Mz + xs * Fy - ys * Fx])


# ============================================================================ the whole pipeline
def solve(lib):
    from anisotropic_section_model import ThinWalledSection
    from anisotropic_section_model.ply_failure import CRITERIA, exposures, material_strength
    from anisotropic_section_model.section_strength import SectionStrength
    from anisotropic_section_model.solid import SolidSectionAnalysis
    from anisotropic_section_model.solid.mesh import SectionMesh
    from shell_fem import BoundaryConditions, ExactStressRecoverer, LoadCase, StructuralGlobalSolver

    def _strength(s):
        # the card's strengths with this package's S13 = S12 and default criterion settings
        return material_strength(Xt=s.Xt, Xc=s.Xc, Yt=s.Yt, Yc=s.Yc, S12=s.S12, S23=s.S23, Zt=s.Zt, Zc=s.Zc)

    blade = blade_model(lib)
    # touching="omit": as in the shell model, whose skins join only at the trailing edge itself
    sec = ThinWalledSection.from_blade_mesh(blade, z=MID, touching="omit")  # prismatic: one section for every station
    check = SectionStrength.from_thin_walled(sec, points_per_wall=3, points_per_ply=3)
    dz = LENGTH / N_SPAN
    rows = (np.arange(N_SPAN) + 0.5) * dz          # shell element rows: compare at their middles
    stations = np.concatenate([[0.0], rows, [LENGTH]])

    # the shell's sampling points (element centres, the middle of every ply) and the same
    # points of the section check: an element's mid-side node is a section point
    mesh0 = blade.mesh
    row_elements = {j: [] for j in range(N_SPAN)}
    for e in mesh0.shell_elements:
        zc = float(np.mean([mesh0.node_coordinates(n)[2] for n in e.node_ids]))
        row_elements[int(np.clip(np.floor(zc / dz), 0, N_SPAN - 1))].append(e)
    def points_of(e):
        """(ply, height, index of the same point in the section check) at an element's centre.

        The kernel's curved mid-side nodes follow the surface at each station, so an element
        centre lies within 0.02 mm of its section point: points match to 0.1 mm (they are
        10 mm apart).
        """
        xy = section_xy(e.global_coordinates(0.0, 0.0))
        d = np.linalg.norm(check.position - xy, axis=1)
        out_ = []
        for k, (zb, zt) in enumerate(e.laminate.ply_bounds()):
            j = np.where((d < 1e-4) & (check.ply == k) & np.isclose(check.n, 0.5 * (zb + zt)))[0]
            if j.size:
                out_.append((k, 0.5 * (zb + zt), int(j[0])))
        return out_

    sampled = {j: [(e, points_of(e)) for e in row_elements[j]] for j in range(N_SPAN)}
    strengths = {}
    rec = ExactStressRecoverer()
    out = {"stations": stations.tolist(), "rows": rows.tolist(), "cases": {}, "points": {}}
    for name, tip in CASES.items():
        forces = np.array([cut_forces(z, tip, sec.shear_centre) for z in stations])
        sections = [check.evaluate(f) for f in forces]
        largest = np.array([float(s_.exposure().max()) for s_ in sections])

        mesh = blade.mesh.copy()
        bcs = BoundaryConditions().clamp(blade.nodes("root"))
        ref = add_rib(mesh, bcs, LENGTH, sec.shear_centre)
        case = LoadCase(name)
        for dof in (0, 1, 5):
            add_load(case, ref, dof, tip[dof])
        sol = StructuralGlobalSolver().solve(mesh, bcs, case)

        shell_rows = []
        for j in range(N_SPAN):
            stress, st, idx_asm = [], [], []
            for e, pts in sampled[j]:
                u = sol.element_displacements(e.element_id)
                for k, n, i_asm in pts:
                    stress.append(rec.recover(e, u, n, 0.0, 0.0).material_stress_3d())
                    card = e.laminate.plies[k].material
                    st.append(strengths.setdefault(card.name, _strength(card.strength)))
                    idx_asm.append(i_asm)
            stress, idx_asm = np.array(stress), np.array(idx_asm)
            ex = {c: np.zeros(len(stress)) for c in CRITERIA + ("exposure",)}
            for s_ in {id(v): v for v in st}.values():
                idx = np.array([i for i, v in enumerate(st) if v is s_])
                e_ = exposures(stress[idx], s_)
                for c in ex:
                    ex[c][idx] = e_[c]
            shell_rows.append((stress, ex, idx_asm))

        cmp = {"shell": {c: [] for c in CRITERIA + ("exposure",)}, "asm": {c: [] for c in CRITERIA + ("exposure",)},
               "asm_all": largest.tolist(), "shell_critical": [], "asm_critical": []}
        for j, (stress, ex, m) in enumerate(shell_rows):
            r = sections[j + 1]  # station j + 1 is the middle of row j
            for c in cmp["shell"]:
                cmp["shell"][c].append(float(ex[c].max()))
                cmp["asm"][c].append(float(r.exposure(c)[m].max()))
            i_s, i_a = int(np.argmax(ex["exposure"])), int(np.argmax(r.exposure()[m]))
            gov_s = max(CRITERIA, key=lambda c: ex[c][i_s])
            gov_a = max(CRITERIA, key=lambda c: r.exposure(c)[m][i_a])
            cmp["shell_critical"].append({"part": part(check.names[m[i_s]]), "ply": int(check.ply[m[i_s]]),
                                          "criterion": gov_s})
            cmp["asm_critical"].append({"part": part(check.names[m[i_a]]), "ply": int(check.ply[m[i_a]]),
                                        "criterion": gov_a})
        jm = int(np.argmin(np.abs(rows - MID)))
        stress_mid, _, m = shell_rows[jm]
        cmp["mid"] = {"z": float(rows[jm]), "part": [part(check.names[i]) for i in m], "shell": stress_mid.tolist(),
                      "asm": sections[jm + 1].stress[m].tolist()}
        cmp["forces"] = forces.tolist()
        jc = int(np.argmax(largest))
        cmp["summary"] = {"critical": {"z": float(stations[jc]), **sections[jc].critical().as_dict()}}
        root = sections[0]
        cmp["root"] = {"exposure": root.exposure().tolist(), "position": check.position.tolist(),
                       "critical": root.critical().as_dict()}
        by_name = [s_.by_name() for s_ in sections]
        cmp["by_part"] = {k: [float(b.get(k, np.nan)) for b in by_name] for k in dict.fromkeys(k for b in by_name for k in b)}
        out["cases"][name] = cmp

    # the same section meshed in 2D: critical exposure at mid-span, everywhere and away from
    # the wall junctions: the webs' feet, and the sharp trailing edge, where one skin stands on the
    # other (the solid section has the joints' stress concentrations, the thin walls do not)
    a = sec.analysis
    smesh = SectionMesh.from_thin_walled(a.section, a.laminates, elements_along=2)
    solid = SectionStrength.from_solid(SolidSectionAnalysis(smesh), SectionStrength.ply_strengths(sec))
    junctions = np.array([p for p in range(len(sec.points))
                          if sum(int(sec.start[k] == p) + int(sec.end[k] == p) for k in range(len(sec.walls))) > 2
                          or p == int(np.argmax(sec.points[:, 1]))])
    jp = sec.points[junctions]

    def away(c):
        d = np.min(np.linalg.norm(c.position[:, None, :] - jp[None, :, :], axis=2), axis=1)
        return d > JUNCTION

    out["solid"] = {}
    for name in CASES:
        F = np.array(out["cases"][name]["forces"])[int(np.argmin(np.abs(stations - MID)))]
        t, s_ = check.evaluate(F), solid.evaluate(F)
        out["solid"][name] = {
            "thin": t.critical().as_dict(), "solid": s_.critical().as_dict(),
            "thin_away": t.critical(where=away(check)).as_dict(), "solid_away": s_.critical(where=away(solid)).as_dict(),
        }
    mid = int(np.argmin(np.abs(stations - MID)))
    out["interlaminar"] = {"strip": {f"{nu:g}": strip_interlaminar(nu) for nu in (0.0, 0.3)},
                           "blade": blade_interlaminar(sec, SectionStrength.from_thin_walled(
                               sec, points_per_wall=9, points_per_ply=3),
                               {n: np.array(out["cases"][n]["forces"])[mid] for n in CASES})}
    out["section"] = {"points": sec.points.tolist(), "start": list(map(int, sec.start)), "end": list(map(int, sec.end)),
                      "shear_centre": list(sec.shear_centre), "n_points": check.n_points, "matched": int(sum(len(p) for _, p in sampled[0])),
                      "solid_points": solid.n_points}
    return out


# ============================================================================ interlaminar stresses
#: layered strip: (modulus over 70 GPa, thickness [m]) from the bottom; width [m]; shear force [N]
STRIP_LAYERS = [(1.0, 2e-3), (0.05, 10e-3), (0.5, 1e-3), (1.0, 3e-3)]
STRIP_B, STRIP_V = 0.05, 1.0e3
CAP_Y, CAP_HALF = 0.03, 0.02   # the pressure-side cap's middle and the band compared [m]


def strip_interlaminar(nu):
    """Interface shear of a layered strip under V_X (depth along X) against V Q / (D b)."""
    from anisotropic_section_model import axes
    from anisotropic_section_model.solid import SolidMaterial, SolidSectionAnalysis
    from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh

    h = sum(t for _, t in STRIP_LAYERS)
    mats = {i + 1: SolidMaterial.isotropic(e * 70e9, nu, 1.0) for i, (e, _) in enumerate(STRIP_LAYERS)}
    patches, z0 = [], -h / 2
    for i, (_, t) in enumerate(STRIP_LAYERS):
        patches.append(rectangle_patch(-STRIP_B / 2, z0, STRIP_B, t, 8, 2, lambda u, v, i=i: (i + 1, 0.0)))
        z0 += t
    an = SolidSectionAnalysis(structured_mesh(patches, mats, "Q8"))
    zs = np.concatenate([[-h / 2], -h / 2 + np.cumsum([t for _, t in STRIP_LAYERS])])
    Es = [e * 70e9 for e, _ in STRIP_LAYERS]
    zc = sum(E * (zs[i + 1] ** 2 - zs[i] ** 2) / 2 for i, E in enumerate(Es)) / sum(
        E * (zs[i + 1] - zs[i]) for i, E in enumerate(Es))
    D = sum(E * ((zs[i + 1] - zc) ** 3 - (zs[i] - zc) ** 3) / 3 for i, E in enumerate(Es))

    def closed(z):
        Q = sum(E * ((zs[i + 1] - zc) ** 2 - (max(zs[i], z) - zc) ** 2) / 2
                for i, E in enumerate(Es) if zs[i + 1] > z)
        return STRIP_V * Q / (D * STRIP_B)

    F = axes.to_engine(np.array([STRIP_V, 0, 0, 0, 0, 0]))   # V_X in B is the engine's V_z
    g = np.sqrt(3 / 5)
    w = np.array([5, 8, 5]) / 18                             # Gauss weights over each element's width
    out = []
    for zi in zs[1:-1]:
        vals, ys, peel = [], [], []
        for e, f, y, z, s in an.interface_stresses(forces=F, xi=(-g, 0.0, g)):
            if abs(z - zi) < 1e-9:
                vals.append(s[2])
                ys.append(y)
                peel.append(abs(s[0]))
        vals = np.array(vals)[np.argsort(ys)]
        mean = float(np.dot(np.tile(w, len(vals) // 3), vals) / (len(vals) // 3))
        out.append({"X": float(zi), "closed form": closed(zi), "mean": mean, "centre": float(vals[len(vals) // 2]),
                    "max": float(vals.max()), "min": float(vals.min()), "peel": float(max(peel))})
    return out


def blade_interlaminar(sec, check, forces):
    """Interlaminar shear at every ply interface through the pressure-side spar cap and skin, at
    the cap's middle: the 2D-meshed section (two rows per ply) against the thin-walled one."""
    from anisotropic_section_model import axes
    from anisotropic_section_model.solid import SolidSectionAnalysis
    from anisotropic_section_model.solid.mesh import SectionMesh

    a = sec.analysis
    mesh = SectionMesh.from_thin_walled(a.section, a.laminates, elements_along=2, rows_per_ply=2)
    an = SolidSectionAnalysis(mesh)
    out = {}
    for name, F in forces.items():
        res = check.evaluate(F)
        solid = {}
        for e, f in an.ply_interfaces():
            le, ke = mesh.plies[e]
            lf, kf = mesh.plies[f]
            if le != lf:
                continue
            y, z, s = an.interface_stress(e, f, 0.0, forces=axes.to_engine(F))
            if z < 0 and abs(y - CAP_Y) < CAP_HALF:      # pressure side: X < 0
                solid.setdefault(min(ke, kf), []).append(float(np.hypot(s[1], s[2])))
        rows = []
        for k, v in sorted(solid.items()):
            sel = [i for i in range(check.n_points) if check.names[i].startswith("spar_cap_pressure")
                   and int(check.ply[i]) == k and abs(check.position[i][1] - CAP_Y) < CAP_HALF]
            top = max(check.n[i] for i in sel)
            thin = [float(np.hypot(*res.stress[i, 3:5])) for i in sel if check.n[i] == top]
            rows.append({"below": k, "solid": float(np.mean(v)), "thin": float(np.mean(thin)),
                         "n": float(top)})
        out[name] = rows
    return out


# ============================================================================ report and checks
def report(r):
    print(f"section check: {r['section']['n_points']} ply points ({r['section']['matched']} matched to the shell), "
          f"solid {r['section']['solid_points']}")
    for name, c in r["cases"].items():
        crit = c["summary"]["critical"]
        print(f"\n{name}: critical z = {crit['z']:.3f} m, {crit['name']} ply {crit['ply']}, {crit['criterion']} "
              f"{crit['mode']}, exposure {crit['exposure']:.3f} (RF {crit['reserve_factor']:.2f})")
        print("   z [m]   shell   ASM    (largest exposure of the row, same points)")
        for z, fs, fa in zip(r["rows"], c["shell"]["exposure"], c["asm"]["exposure"]):
            print(f"  {z:6.3f}  {fs:6.3f}  {fa:6.3f}")
    for name, s in r["solid"].items():
        print(f"\n{name} at z = {MID}: critical exposure thin-walled {s['thin']['exposure']:.3f}, "
              f"solid {s['solid']['exposure']:.3f}; away from junctions {s['thin_away']['exposure']:.3f} / "
              f"{s['solid_away']['exposure']:.3f}")


def check(r):
    c = Checks("14 blade section strength")
    rows = np.array(r["rows"])
    valid = (rows > VALID[0]) & (rows < VALID[1])
    for name, tip in CASES.items():
        cs = r["cases"][name]
        # the saved forces are the statics of the cantilever
        z = np.array(r["stations"])
        F = np.array(cs["forces"])
        expected = np.array([cut_forces(zz, tip, r["section"]["shear_centre"]) for zz in z])
        c.close(f"{name}: section forces from statics", float(np.abs(F - expected).max()), 0.0, 1e-6,
                ref="statics", scale=float(np.abs(expected).max()))
        # ply stresses point by point at mid-span
        sh, a = np.array(cs["mid"]["shell"]), np.array(cs["mid"]["asm"])
        parts = np.array(cs["mid"]["part"])
        for comp, label in ((0, "sigma_11"), (1, "sigma_22"), (5, "tau_12")):
            for p in ("spar_cap", "le_panel", "te_panel", "web_fwd", "web_aft"):
                if comp == 1 and p == "spar_cap":
                    continue  # the 0-degree caps carry almost no transverse stress (under 0.1 % of sigma_11)
                sel = parts == p
                scale = np.abs(sh[sel, comp]).max()
                err = np.sqrt(np.mean((sh[sel, comp] - a[sel, comp]) ** 2)) / scale
                c.close(f"{name}: {label} in {p}, RMS / max", err, 0.0, 0.05, ref="shell", scale=1.0)
        # exposures at every cut, away from the clamp and the tip rib
        for crit in ("max_stress", "tsai_wu", "hashin", "puck"):
            es, ea = np.array(cs["shell"][crit])[valid], np.array(cs["asm"][crit])[valid]
            c.close(f"{name}: worst {crit} exposure error along the span", np.max(np.abs(ea / es - 1.0)), 0.0, 0.05,
                    ref="shell", scale=1.0)
        # the critical point, row by row
        pairs = [(s, a) for s, a, v in zip(cs["shell_critical"], cs["asm_critical"], valid) if v]
        same = [s["part"] == a["part"] and s["criterion"] == a["criterion"] for s, a in pairs]
        c.true(f"{name}: same critical part and criterion as the shell at every valid row", all(same), ref="shell",
               value=float(np.mean(same)))
        # the skins' two middle plies are both -45: near the tip the shell and the check pick
        # one or the other of the pair, with exposures 0.1 % apart
        # the two plies of a double ply (adjacent, same angle) count as one: their exposures
        # differ only by the bending gradient across 0.5 mm
        def same_ply(s, a):
            if s["ply"] == a["ply"]:
                return True
            lo, hi = sorted((s["ply"], a["ply"]))
            return (s["part"] in ("le_panel", "te_panel") and hi == lo + 1 and hi < len(SKIN_ANGLES)
                    and SKIN_ANGLES[lo] == SKIN_ANGLES[hi])
        ply = [same_ply(s, a) for s, a in pairs]
        c.true(f"{name}: same critical ply (or double ply) at three quarters of the valid rows or more",
               np.mean(ply) >= 0.75,
               ref="shell", value=float(np.mean(ply)))
        # the root governs a cantilever
        c.true(f"{name}: critical cut is the root", r["cases"][name]["summary"]["critical"]["z"] == 0.0)
        s = r["solid"][name]
        # 5 %: where a web meets a spar cap its strip overlaps the 11 mm cap-and-skin stack, which
        # stiffens the solid section in bending a little
        c.close(f"{name}: solid section, critical exposure away from the junctions", s["solid_away"]["exposure"],
                s["thin_away"]["exposure"], 0.05, ref="thin-walled")
        c.true(f"{name}: solid section, same governing criterion", s["solid_away"]["criterion"] == s["thin_away"]["criterion"],
               ref="thin-walled")
    env = np.maximum(r["cases"]["flapwise"]["asm_all"], r["cases"]["edgewise"]["asm_all"])
    c.true("both cases give an exposure at every cut", bool(np.all(env > 0)))
    il = r["interlaminar"]
    for row in il["strip"]["0"]:
        c.close(f"layered strip, nu = 0, X = {1e3 * row['X']:.0f} mm: interface shear = V Q / (D b) across the width",
                row["max"], row["closed form"], 1e-9, ref="layered beam")
        c.close(f"layered strip, nu = 0, X = {1e3 * row['X']:.0f} mm: no peel stress", row["peel"], 0.0, 1e-9,
                ref="layered beam", scale=row["closed form"])
    for row in il["strip"]["0.3"]:
        c.close(f"layered strip, nu = 0.3, X = {1e3 * row['X']:.0f} mm: mean interface shear = V Q / (D b)",
                row["mean"], row["closed form"], 1e-9, ref="equilibrium")
        c.true(f"layered strip, nu = 0.3, X = {1e3 * row['X']:.0f} mm: the free edges carry more than the centre",
               row["max"] > 1.1 * row["centre"], ref="Saint-Venant flexure", value=row["max"] / row["centre"])
    for name, rows in il["blade"].items():
        peak = max(x["thin"] for x in rows)
        for x in rows:
            if x["thin"] > 0.2 * peak:
                c.close(f"{name}: spar cap interface above ply {x['below']}, 2D-meshed against thin-walled", x["solid"],
                        x["thin"], 0.1, ref="thin-walled (3D equilibrium)")
    return c


# ============================================================================ figures
def figure_span(r):
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6), constrained_layout=True)
    z = np.array(r["stations"])
    rows = np.array(r["rows"])
    env = np.zeros_like(z)
    for i, (name, cs) in enumerate(r["cases"].items()):
        f = np.array(cs["asm_all"])
        env = np.maximum(env, f)
        ax[0].plot(z, f, color=SERIES[i], label=f"{name}, section check")
        ax[0].plot(rows, cs["shell"]["exposure"], "o", color=SERIES[i], mfc="none", ms=5, label=f"{name}, shell")
    ax[0].plot(z, env, color=REFERENCE, ls="--", lw=1.2, label="larger of the two cases")
    ax[0].axvspan(0.0, VALID[0], color="#f0efec", zorder=0)
    ax[0].axvspan(VALID[1], LENGTH, color="#f0efec", zorder=0)
    ax[0].set(xlabel="z [m]", ylabel="largest exposure in the section", title="Largest exposure at each cut")
    ax[0].legend(fontsize=7.5)
    cs = r["cases"]["flapwise"]
    for i, crit in enumerate(("max_stress", "tsai_wu", "hashin", "puck")):
        ax[1].plot(rows, cs["asm"][crit], color=SERIES[i], label=crit.replace("_", " "))
        ax[1].plot(rows, cs["shell"][crit], "o", color=SERIES[i], mfc="none", ms=4)
    ax[1].set(xlabel="z [m]", ylabel="largest exposure", title="Flapwise case by criterion (markers: shell)")
    ax[1].legend(fontsize=7.5)
    for a in ax:
        a.set_xlim(0, LENGTH)
    save(fig, __file__, "exposure_at_each_cut.png")


def figure_stresses(r):
    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4), constrained_layout=True)
    cs = r["cases"]["flapwise"]
    sh, a = np.array(cs["mid"]["shell"]) / 1e6, np.array(cs["mid"]["asm"]) / 1e6
    parts = np.array(cs["mid"]["part"])
    colours = {"spar_cap": SERIES[0], "le_panel": SERIES[1], "te_panel": SERIES[2], "web_fwd": SERIES[3],
               "web_aft": SERIES[4]}
    for k, (comp, label) in enumerate(((0, "σ₁₁"), (1, "σ₂₂"), (5, "τ₁₂"))):
        for p, col in colours.items():
            sel = parts == p
            ax[k].plot(sh[sel, comp], a[sel, comp], "o", ms=3, color=col, label=p.replace("_", " ") if k == 0 else None)
        lim = np.abs(np.concatenate([sh[:, comp], a[:, comp]])).max() * 1.05
        ax[k].plot([-lim, lim], [-lim, lim], color=REFERENCE, ls="--", lw=1)
        ax[k].set(xlabel=f"shell {label} [MPa]", ylabel=f"section check {label} [MPa]", title=label)
    ax[0].legend(fontsize=7)
    fig.suptitle(f"Ply stresses at z = {cs['mid']['z']:.2f} m, flapwise case, every ply of every element",
                 fontsize=9.5, color=TEXT_SECONDARY)
    save(fig, __file__, "ply_stresses_vs_shell.png")


def figure_root(r):
    fig, ax = plt.subplots(2, 1, figsize=(7.6, 5.4), constrained_layout=True)
    P = np.array(r["section"]["points"])
    for a, (name, cs) in zip(ax, r["cases"].items()):
        for s, e in zip(r["section"]["start"], r["section"]["end"]):
            a.plot(*yx(P[[s, e]]), color="#c9c8c3", lw=0.8, zorder=1)
        pos = np.array(cs["root"]["position"])
        f = np.array(cs["root"]["exposure"])
        # the largest exposure through the thickness at each point of the section
        key = np.round(pos, 9)
        uniq, inv = np.unique(key, axis=0, return_inverse=True)
        fmax = np.full(len(uniq), -np.inf)
        np.maximum.at(fmax, inv.ravel(), f)
        sc = a.scatter(*yx(uniq), c=fmax, s=10, cmap=SEQUENTIAL, zorder=2)
        crit = cs["root"]["critical"]
        a.plot(*yx(crit["position"]), marker="*", ms=14, color=SERIES[1], mec="white", zorder=3)
        a.annotate(f"{crit['name']}, ply {crit['ply']}, {crit['criterion']} {crit['mode']}\nexposure {crit['exposure']:.2f}",
                   yx(crit["position"]), xytext=(12, 10), textcoords="offset points", fontsize=7.5, color=TEXT_SECONDARY)
        a.set_aspect("equal")
        a.set(title=f"{name}: exposure over the root section", xlabel="Y [m]", ylabel="X [m]")
        fig.colorbar(sc, ax=a, shrink=0.8, label="exposure")
    save(fig, __file__, "root_section_exposure.png")


def figure_interlaminar(r):
    il = r["interlaminar"]
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.6), constrained_layout=True)
    for k, (nu, rows) in enumerate(il["strip"].items()):
        X = [1e3 * x["X"] for x in rows]
        ax[0].plot([x["mean"] / 1e6 for x in rows], X, "o" if k == 0 else "s", color=SERIES[k], ms=6,
                   label=f"ASM, nu = {nu}, mean across the width")
        if k == 1:
            for x, xx in zip(rows, X):
                ax[0].plot([x["min"] / 1e6, x["max"] / 1e6], [xx, xx], color=SERIES[k], lw=2, alpha=0.5)
    ax[0].plot([x["closed form"] / 1e6 for x in il["strip"]["0"]], [1e3 * x["X"] for x in il["strip"]["0"]], "x",
               color=REFERENCE, ms=9, label="V Q / (D b)")
    ax[0].set_xlabel("interface shear [MPa] (bar: range across the width)")
    ax[0].set_ylabel("interface height X [mm]")
    ax[0].set_title("Layered strip under a shear force", fontsize=10)
    ax[0].legend(frameon=False, fontsize=8)
    for k, (name, rows) in enumerate(il["blade"].items()):
        n = [1e3 * x["n"] for x in rows]
        ax[1].plot([x["thin"] / 1e3 for x in rows], n, "-", color=SERIES[k], label=f"{name}, thin-walled")
        ax[1].plot([x["solid"] / 1e3 for x in rows], n, "o", color=SERIES[k], label=f"{name}, 2D-meshed")
    ax[1].set_xlabel("interlaminar shear [kPa]")
    ax[1].set_ylabel("interface, from the wall mid-line [mm]")
    ax[1].set_title("Pressure-side spar cap and skin, mid-span", fontsize=10)
    ax[1].legend(frameon=False, fontsize=8)
    save(fig, __file__, "interlaminar.png")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--reuse", action="store_true", help="redraw from data/results.json")
    args = parser.parse_args()
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text())
    else:
        from laminate_constitutive_model import create_default_library

        r = solve(create_default_library())
        DATA.parent.mkdir(exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1))
    report(r)
    figure_interlaminar(r)
    figure_span(r)
    figure_stresses(r)
    figure_root(r)
    check(r).report()


if __name__ == "__main__":
    main()
