"""PreComp at a flatback trailing edge, against the same section with each material counted once.

PreComp (Bir 2006, run through WISDEM by :mod:`anisotropic_section_model.external.precomp`)
lays every lamina inward from the outer surface at its full thickness and runs a flatback's
trailing-edge web over the full face height. Near the face the web, the upper skin and the
lower skin can then occupy the same space, and PreComp counts it two or three times. This
benchmark measures that on a made-up flatback: a symmetric wedge-shaped nose, flat parallel
sides to a flat face, a thin skin with a thick reinforcement over the aft fifth of the chord
and a web on the face. The face height is swept from twice the two reinforced stacks down to a
third of them.

The reference is ``solid.SolidSectionAnalysis`` of the same section meshed here with each
piece of material once: the skins are mitred at the corners, each side keeps its own half of
a face too thin for both stacks, and the web takes only the area the skins leave. The mesh is
built directly, not by ``SectionMesh.from_thin_walled``.

PreComp's result is predicted from that section in closed form (:func:`predicted_precomp`):

1. ``face``: the web over the skin ends, and the two skin stacks over each other, at the face;
2. ``corners``: the two bands of a mitred corner over each other at the nose and shoulders;
3. ``web place``: WISDEM 4.3.0 puts a web lamina's centre half its depth *aft* of the web's
   position (``y0 = yseg - tbar / 2`` in ``precomp.properties``), here outside the face;
4. ``axis``: PreComp's ``EI_flap`` and ``EI_edge`` are about the centroid of the surfaces
   alone, webs left out, not about its tension centre.

Run::

    python benchmarks/precomp_flatback/run.py            # compare with the recorded numbers
    python benchmarks/precomp_flatback/run.py --precomp  # rerun PreComp and record it

``--precomp`` needs WISDEM (``pip install wisdem``). The PreComp numbers are recorded in
``precomp_reference.json`` with their provenance, and ``RESULTS.md`` is rewritten.
"""

from __future__ import annotations

import datetime
import hashlib
import json
import sys
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "precomp_reference.json"
QUANTITIES = ("EA", "EI_flap", "EI_edge")

CHORD = 1.0                  # m
NOSE_ANGLE = 30.0            # deg, the nose's half angle: short, so its corners count little
X_REINFORCED = 0.8           # the reinforced sector starts here
PITCH_AXIS = 0.3             # chord fraction aft of the leading edge


def _iso(E: float) -> Dict[str, float]:
    return {"E1": E, "E2": E, "G12": E / 2.6, "nu12": 0.3, "rho": 1900.0}


MATERIALS = {
    # one Poisson's ratio for every isotropic material, so the solid's EA and EI are the
    # area integrals of E exactly
    "skin": _iso(20e9), "cap": _iso(100e9),
    "glass": {"E1": 39e9, "E2": 8.6e9, "G12": 3.8e9, "nu12": 0.28, "rho": 1900.0},
    "carbon": {"E1": 135e9, "E2": 9e9, "G12": 5e9, "nu12": 0.3, "rho": 1580.0},
}

# laminae (material, thickness, angle), listed from the outer surface inward; the web's from
# the leading-edge side to the face
LAYUPS = {
    "isotropic": {"skin": [("skin", 3e-3, 0.0)], "reinforcement": [("cap", 27e-3, 0.0)],
                  "web": [("skin", 10e-3, 0.0)]},
    "composite": {"skin": [("glass", 1.5e-3, 45.0), ("glass", 1.5e-3, -45.0)],
                  "reinforcement": [("carbon", 27e-3, 0.0)],
                  "web": [("glass", 5e-3, 45.0), ("glass", 5e-3, -45.0)]},
}
STACK = 30e-3                # the reinforced skin stack, skin + reinforcement

CASES: Dict[str, Tuple[str, float]] = {          # name: (layup, face height)
    "face_120mm": ("isotropic", 0.120),
    "face_80mm": ("isotropic", 0.080),
    "face_60mm": ("isotropic", 0.060),
    "face_45mm": ("isotropic", 0.045),
    "face_30mm": ("isotropic", 0.030),
    "face_20mm": ("isotropic", 0.020),
    "composite_30mm": ("composite", 0.030),
}

# PreComp integrates straight segments exactly: round-off
PRECOMP_TOLERANCE = 1e-9
# the area integrals are exact for one Poisson's ratio; the nose's Q8 are not parallelograms
SOLID_TOLERANCE = 1e-6
# +-45 and 0 degree plies also strain each other across the wall, which an area integral of
# each ply's own modulus leaves out (about 2e-3 here, on every mesh)
COMPOSITE_TOLERANCE = 5e-3


def modulus(material: str, angle: float) -> float:
    """A ply's axial modulus with its own hoop stress free, ``Q11 - Q12^2 / Q22`` in the wall
    axes, as PreComp takes it (``E1`` for an isotropic material)."""
    m = MATERIALS[material]
    d = 1.0 - m["nu12"] ** 2 * m["E2"] / m["E1"]
    q11, q22, q12, q66 = m["E1"] / d, m["E2"] / d, m["nu12"] * m["E2"] / d, m["G12"]
    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    qb11 = q11 * c**4 + 2 * (q12 + 2 * q66) * s * s * c * c + q22 * s**4
    qb22 = q11 * s**4 + 2 * (q12 + 2 * q66) * s * s * c * c + q22 * c**4
    qb12 = (q11 + q22 - 4 * q66) * s * s * c * c + q12 * (s**4 + c**4)
    return float(qb11 - qb12**2 / qb22)


def nose_length(h: float) -> float:
    """Where the nose meets the flat sides of a section of face height ``h``."""
    return h / 2 / np.tan(np.radians(NOSE_ANGLE))


def laminae(layup: str, sector: str) -> List[Tuple[str, float, float]]:
    """A surface sector's laminae from the outer surface inward."""
    lay = LAYUPS[layup]
    return lay["skin"] + (lay["reinforcement"] if sector == "reinforced" else [])


# ----------------------------------------------------------------------------- PreComp
def precomp_section(case: str):
    """The case as a :class:`PrecompSection`, its web on the face."""
    from anisotropic_section_model.external.precomp import (PrecompLamina, PrecompMaterial, PrecompSection,
                                                            PrecompSurface, PrecompWeb, aerofoil_nodes)

    layup, h = CASES[case]
    names = list(MATERIALS)
    H = h / 2 / CHORD
    upper = np.array([(0.0, 0.0), (nose_length(h) / CHORD, H), (X_REINFORCED, H), (1.0, H)])
    x, y = aerofoil_nodes(upper, upper * [1.0, -1.0])

    def stack(lams):
        return [PrecompLamina(names.index(m), t, a) for m, t, a in lams]

    surface = PrecompSurface([0.0, X_REINFORCED, 1.0],
                             [stack(laminae(layup, "skin")), stack(laminae(layup, "reinforced"))])
    return PrecompSection(chord=CHORD, le_loc=PITCH_AXIS, xnode=x, ynode=y,
                          materials=[PrecompMaterial(**MATERIALS[n]) for n in names],
                          upper=surface, lower=surface, webs=[PrecompWeb(1.0, stack(LAYUPS[layup]["web"]))])


# ----------------------------------------------------------------------------- the section, once
Block = Tuple[str, float, float, list, str]      # material, ply angle, wall angle, corners, kind


def upper_blocks(case: str) -> List[Block]:
    """The upper half of the section with each material once, as quadrilaterals (corners
    anticlockwise, x from the leading edge and z from the chord line)."""
    layup, h = CASES[case]
    H = h / 2
    phi = np.radians(NOSE_ANGLE)
    xn, xr, c = nose_length(h), X_REINFORCED * CHORD, CHORD
    on_chord = lambda d: d / np.sin(phi)                  # noqa: E731  the nose's inner line meets z = 0
    shoulder = lambda d: xn + d * np.tan(phi / 2)         # noqa: E731  the shoulder's mitre
    out: List[Block] = []
    d = 0.0
    for m, t, a in laminae(layup, "skin"):
        d1 = d + t
        out.append((m, a, np.degrees(phi),
                    [(on_chord(d), 0.0), (on_chord(d1), 0.0), (shoulder(d1), H - d1), (shoulder(d), H - d)], "nose"))
        out.append((m, a, 0.0, [(shoulder(d1), H - d1), (xr, H - d1), (xr, H - d), (shoulder(d), H - d)], "flat"))
        d = d1
    web = LAYUPS[layup]["web"]
    x_web = np.concatenate([[c - sum(t for _, t, _ in web)], [t for _, t, _ in web]]).cumsum()
    d = 0.0
    for m, t, a in laminae(layup, "reinforced"):
        d1 = min(d + t, H)
        if d1 > d + 1e-12:
            cuts = [xr, *x_web]
            for k, (xa, xb) in enumerate(zip(cuts, cuts[1:])):
                out.append((m, a, 0.0, [(xa, H - d1), (xb, H - d1), (xb, H - d), (xa, H - d)],
                            "reinforced" if k == 0 else "corner"))
        d = d1
    if H > d + 1e-12:
        for (m, _, a), xa, xb in zip(web, x_web, x_web[1:]):
            out.append((m, a, 90.0, [(xa, 0.0), (xb, 0.0), (xb, H - d), (xa, H - d)], "web"))
    return out


def blocks(case: str) -> List[Block]:
    """The whole section: the upper half and its mirror image."""
    up = upper_blocks(case)
    mirrored = []
    for m, a, al, P, kind in up:
        Q = [(x, -z) for x, z in P]
        mirrored.append((m, a, -al if al != 90.0 else al, [Q[1], Q[0], Q[3], Q[2]], kind))
    return up + mirrored


DIVISIONS = {"nose": (10, 1), "flat": (16, 1), "reinforced": (8, 2), "corner": (2, 2), "web": (2, 8)}


def solid_mesh(case: str, refine: int = 1):
    """The once-counted section as a :class:`SectionMesh` of ``Q8``, ``y`` from the pitch axis."""
    from anisotropic_section_model.solid.material import SolidMaterial
    from anisotropic_section_model.solid.mesh import SectionMesh
    from anisotropic_section_model.thin_walled.laminate import card_from_constants

    names = list(MATERIALS)
    mats = {i + 1: SolidMaterial.from_ply(card_from_constants(G13=m["G12"], G23=m["G12"], name=n, **m))
            for i, (n, m) in enumerate(MATERIALS.items())}
    ids: Dict[Tuple[float, float], int] = {}
    nodes, elements, mid, theta, alpha = [], [], [], [], []

    def node(p):
        key = (round(float(p[0]), 9), round(float(p[1]), 9))
        if key not in ids:
            ids[key] = len(nodes)
            nodes.append((p[0] - PITCH_AXIS * CHORD, p[1]))
        return ids[key]

    local = [(0, 0), (2, 0), (2, 2), (0, 2), (1, 0), (2, 1), (1, 2), (0, 1)]
    for m, a, al, P, kind in blocks(case):
        P = np.array(P)
        nu, nv = (refine * n for n in DIVISIONS[kind])

        def at(u, v):
            return (1 - u) * (1 - v) * P[0] + u * (1 - v) * P[1] + u * v * P[2] + (1 - u) * v * P[3]

        for i in range(nu):
            for j in range(nv):
                elements.append([node(at((2 * i + p) / (2 * nu), (2 * j + q) / (2 * nv))) for p, q in local])
                mid.append(names.index(m) + 1)
                theta.append(a)
                alpha.append(al)
    return SectionMesh(np.array(nodes), elements, ["Q8"] * len(elements), mid, theta, alpha, mats)


def solid(case: str, refine: int = 1) -> Dict[str, float]:
    """The solid section's EA, EI and tension centre (aft of the pitch axis)."""
    from anisotropic_section_model.solid.compare import named_stiffness
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    n = named_stiffness(SolidSectionAnalysis(solid_mesh(case, refine)))
    return {**{q: float(n[q]) for q in QUANTITIES}, "y_tc": float(n["tension_centre_y"])}


# ----------------------------------------------------------------------------- area integrals
def moments(polygon) -> np.ndarray:
    """``(A, S_y, S_z, I_yy, I_zz)`` of a simple polygon, whichever way its corners run."""
    P = np.asarray(polygon, float)
    y, z = P[:, 0] - PITCH_AXIS * CHORD, P[:, 1]
    y1, z1 = np.roll(y, -1), np.roll(z, -1)
    c = y * z1 - y1 * z
    m = np.array([c.sum() / 2, ((y + y1) * c).sum() / 6, ((z + z1) * c).sum() / 6,
                  ((y * y + y * y1 + y1 * y1) * c).sum() / 12, ((z * z + z * z1 + z1 * z1) * c).sum() / 12])
    return m if m[0] >= 0 else -m


def rectangle(xa: float, xb: float, za: float, zb: float) -> np.ndarray:
    return moments([(xa, za), (xb, za), (xb, zb), (xa, zb)])


def mirrored_pair(m: np.ndarray) -> np.ndarray:
    """A piece and its mirror image in the chord line."""
    return m * np.array([2.0, 2.0, 0.0, 2.0, 2.0])


def properties(total: np.ndarray, axis_y: float) -> Dict[str, float]:
    """EA and the EI of a symmetric section about ``(axis_y, 0)``, with its tension centre."""
    EA, ESy, _, EIyy, EIzz = total
    return {"EA": float(EA), "EI_flap": float(EIzz), "EI_edge": float(EIyy - 2 * axis_y * ESy + EA * axis_y**2),
            "y_tc": float(ESy / EA)}


def once_integrals(case: str) -> np.ndarray:
    """``int E (1, y, z, y^2, z^2) dA`` over the section counted once."""
    return sum(modulus(m, a) * moments(P) for m, a, _, P, _ in blocks(case))


def once(case: str) -> Dict[str, float]:
    total = once_integrals(case)
    return properties(total, total[1] / total[0])


def face_double_count(case: str) -> np.ndarray:
    """The integrals of the material PreComp counts again at the face: each skin stack past the
    chord line, and the web over the skins' ends."""
    layup, h = CASES[case]
    H = h / 2
    xr, c = X_REINFORCED * CHORD, CHORD
    out = np.zeros(5)
    d = 0.0
    for m, t, a in laminae(layup, "reinforced"):
        if d + t > H:                                     # this side's plies beyond the chord line
            out += modulus(m, a) * mirrored_pair(rectangle(xr, c, H - (d + t), min(H - d, 0.0)))
        d += t
    z_skin = max(H - d, 0.0)                              # the skins reach down to here
    x = c - sum(t for _, t, _ in LAYUPS[layup]["web"])
    for m, t, a in LAYUPS[layup]["web"]:
        out += modulus(m, a) * mirrored_pair(rectangle(x, x + t, z_skin, H))
        x += t
    return out


def corner_double_count(case: str) -> np.ndarray:
    """The integrals of what two bands cut square at a corner share: at the nose's tip each
    band reaches past the chord line, at a shoulder past the mitre."""
    layup, h = CASES[case]
    H = h / 2
    xn = nose_length(h)
    phi = np.radians(NOSE_ANGLE)
    normal = np.array([np.sin(phi), -np.cos(phi)])        # the upper nose's inward normal
    tip, shoulder = np.zeros(2), np.array([xn, H])
    out = np.zeros(5)

    def triangles(d):
        if d == 0.0:
            return np.zeros(5)
        mitre = (xn + d * np.tan(phi / 2), H - d)
        return (moments([tip, tip + d * normal, (d / np.sin(phi), 0.0)])
                + moments([shoulder, shoulder + d * normal, mitre])
                + moments([shoulder, shoulder + [0.0, -d], mitre]))

    d = 0.0
    for m, t, a in laminae(layup, "skin"):
        out += modulus(m, a) * mirrored_pair(triangles(d + t) - triangles(d))
        d += t
    return out


def web_place(case: str) -> Tuple[np.ndarray, np.ndarray]:
    """The web's integrals where it is (inside the face) and where WISDEM puts it."""
    layup, h = CASES[case]
    web = LAYUPS[layup]["web"]
    inside, placed = np.zeros(5), np.zeros(5)
    x, depth = CHORD - sum(t for _, t, _ in web), 0.0
    for m, t, a in web:
        inside += modulus(m, a) * rectangle(x, x + t, -h / 2, h / 2)
        centre = CHORD + (depth + t / 2) / 2              # WISDEM: y0 = yseg - tbar / 2
        placed += modulus(m, a) * rectangle(centre - t / 2, centre + t / 2, -h / 2, h / 2)
        x += t
        depth += t
    return inside, placed


def predicted_precomp(case: str) -> Dict[str, float]:
    """PreComp's EA, EI and tension centre from the once-counted section and the four effects."""
    inside, placed = web_place(case)
    total = once_integrals(case) + face_double_count(case) + corner_double_count(case) + placed - inside
    surfaces = total - placed
    return properties(total, surfaces[1] / surfaces[0])


def edge_breakdown(case: str) -> Dict[str, float]:
    """What each effect adds to PreComp's ``EI_edge``, over the once-counted value."""
    inside, placed = web_place(case)
    total = once_integrals(case)
    ref = once(case)["EI_edge"]
    out, before = {}, ref
    for name, part in (("face", face_double_count(case)), ("corners", corner_double_count(case)),
                       ("web place", placed - inside)):
        total = total + part
        now = properties(total, total[1] / total[0])["EI_edge"]
        out[name] = (now - before) / ref
        before = now
    surfaces = total - placed
    out["axis"] = (properties(total, surfaces[1] / surfaces[0])["EI_edge"] - before) / ref
    return out


# ----------------------------------------------------------------------------- record, compare
def input_sha256(case: str) -> str:
    """SHA-256 of the case's PreComp inputs, as JSON with reals at 9 significant digits."""
    def canon(v):
        if isinstance(v, float):
            return float(f"{v:.9g}")
        if isinstance(v, np.ndarray):
            return [canon(float(a)) for a in v]
        if isinstance(v, (list, tuple)):
            return [canon(a) for a in v]
        if isinstance(v, dict):
            return {k: canon(a) for k, a in v.items()}
        return v
    return hashlib.sha256(json.dumps(canon(asdict(precomp_section(case))), sort_keys=True).encode()).hexdigest()


def record_precomp() -> None:
    """Run PreComp on every case and write ``precomp_reference.json``."""
    from anisotropic_section_model.external.precomp import run_precomp

    out: Dict = {}
    version = None
    for case in CASES:
        r = run_precomp(precomp_section(case))
        version = r.program_version
        out[case] = {q: getattr(r, q) for q in (*QUANTITIES, "y_tc")}
    out["_provenance"] = {
        "program": "PreComp", "version": version,
        "recorded": datetime.date.today().isoformat(),
        "command": "python benchmarks/precomp_flatback/run.py --precomp",
        "adapter": "anisotropic_section_model.external.precomp.run_precomp",
        "input_sha256": {case: input_sha256(case) for case in CASES},
    }
    REFERENCE.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8")


def compare_case(case: str, ref: Dict) -> Dict:
    p, q, s, o = ref[case], predicted_precomp(case), solid(case), once(case)
    return {"height": CASES[case][1],
            "precomp": p, "predicted": q, "solid": s, "once": o,
            "precomp_difference": {k: p[k] / q[k] - 1.0 for k in QUANTITIES},
            "solid_difference": {k: s[k] / o[k] - 1.0 for k in QUANTITIES},
            "precomp_over_solid": {k: p[k] / s[k] - 1.0 for k in QUANTITIES},
            "breakdown": edge_breakdown(case)}


def compare() -> Dict:
    ref = json.loads(REFERENCE.read_text(encoding="utf-8"))
    return {"cases": {case: compare_case(case, ref) for case in CASES}, "provenance": ref["_provenance"]}


def report(out: Dict) -> str:
    prov = out["provenance"]
    source = (f"PreComp from {prov['version']}, recorded {prov['recorded']} (`{prov['command']}`). "
              "Generated by `run.py`; see `README.md`.")
    what = ("PreComp over the once-counted solid section, minus 1. `h / 2t` is the face height over the two "
            "reinforced stacks (2 x 30 mm).")
    lines = ["# PreComp at a flatback trailing edge", "", source, "", what, "",
             "| Case | h [mm] | h / 2t | EA | EI_flap | EI_edge |", "|---|---|---|---|---|---|"]
    for case, r in out["cases"].items():
        d = r["precomp_over_solid"]
        lines.append(f"| `{case}` | {1e3 * r['height']:.0f} | {r['height'] / 2 / STACK:.2f} | "
                     + " | ".join(f"{d[q]:+.1%}" for q in QUANTITIES) + " |")
    names = list(next(iter(out["cases"].values()))["breakdown"])
    lines += ["", "`EI_edge`: what each effect adds, over the once-counted value.", "",
              "| Case | " + " | ".join(names) + " |", "|---|" + "---|" * len(names)]
    for case, r in out["cases"].items():
        lines.append(f"| `{case}` | " + " | ".join(f"{r['breakdown'][n]:+.2%}" for n in names) + " |")
    agreement = ("Agreement: PreComp against its closed-form prediction, and the solid section against the area "
                 "integrals (largest of EA, EI_flap and EI_edge).")
    lines += ["", agreement, "", "| Case | PreComp | solid |", "|---|---|---|"]
    for case, r in out["cases"].items():
        worst = [max(abs(v) for v in r[k].values()) for k in ("precomp_difference", "solid_difference")]
        lines.append(f"| `{case}` | {worst[0]:.1e} | {worst[1]:.1e} |")
    return "\n".join(lines) + "\n"


def main(argv=None) -> Dict:
    argv = sys.argv[1:] if argv is None else argv
    if "--precomp" in argv:
        record_precomp()
    out = compare()
    (HERE / "RESULTS.md").write_text(report(out), encoding="utf-8")
    return out


if __name__ == "__main__":
    print(report(main()))
