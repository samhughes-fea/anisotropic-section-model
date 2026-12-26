"""ASM's thin-walled section against OpenSG's shell-wall section, on the same walls.

    python benchmarks/opensg_same_walls/run.py            # compare with the recorded numbers
    python benchmarks/opensg_same_walls/run.py --opensg   # rerun OpenSG (OPENSG_PYTHON) and record it

Both codes model a section by the mid-lines of its walls and each wall's laminate. OpenSG's walls
are Reissner-Mindlin shells that bend and shear in the section plane; ASM's thin-walled section
has Kirchhoff walls that bend and stretch in the section plane too (``hoop="deformable"``). They are independent
formulations of one mechanical model, so they should agree far better with each other than either
does with a 2D mesh of the walls, which adds the corners and the thickness. All three are
compared: ``ThinWalledSectionAnalysis``, OpenSG's ``msg: shell`` and ``SolidSectionAnalysis`` on
the same walls meshed through their plies.

ASM's shear-deformable walls (``solid.WallMesh``, opt-in) are OpenSG's model: walls whose normals
turn on their own, with the transverse shear stiffness of the laminate. They are compared with all
three, and the torsional stiffness about the shear centre (``1 / F[T, T]``) is tabulated apart,
because the term ``K[T, T]`` about the origin hides it on an open section.

Compared: the 6 x 6, and along the walls the axial strain, the shear strain and the surface shear
strain of the wall's twist (``t/2`` times ``2 k12``) under each section force, as root mean squares
over the contour more than ``EDGE`` wall thicknesses from a corner or a free end. OpenSG's
shear-deformable walls have edge layers there (about as wide as the wall is thick, wider in a
sandwich, where some of the layer is still in the comparison); a Kirchhoff wall has none. A shear
force's strains are compared after taking off the forces OpenSG's recovery adds to
it (``benchmarks/opensg_same_mesh/recovery.py`` explains this excess).

The sections are synthetic (``cases``). ``opensg_walls_reference.json`` holds only OpenSG's
numbers, with their provenance and the SHA-256 of every input.
"""

from __future__ import annotations

import argparse
import datetime
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, List, Tuple

import numpy as np

from anisotropic_section_model.external import opensg as osg
from anisotropic_section_model.solid import SectionMesh, SolidSectionAnalysis, WallMesh
from anisotropic_section_model.thin_walled import (
    MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate)
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

HERE = Path(__file__).resolve().parent
REFERENCE = HERE / "opensg_walls_reference.json"
WORK = HERE / "_work"
LABELS = ("EA", "EI_y", "EI_z", "GA_y", "GA_z", "GJ")
FORCES = ("N", "M_y", "M_z", "V_y", "V_z", "T")
CLASSICAL, SHEAR = list(osg.CLASSICAL_STRAINS), [3, 4]
MAX_POINTS = 96
EDGE = 2.0                  # wall strains are compared this many thicknesses from the wall ends
WALL_ELEMENTS = 3           # elements along each shear-deformable wall (one on the tube's 64)

ALU = card_from_constants(70e9, 70e9, 70e9 / 2.6, 0.3, 70e9 / 2.6, 70e9 / 2.6, 2700.0)
CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
FOAM = card_from_constants(80e6, 80e6, 80e6 / 2.6, 0.3, 80e6 / 2.6, 80e6 / 2.6, 100.0)
T = 4e-3                    # wall thickness of the homogeneous walls [m]
Case = Tuple[MidlineGeometry, Dict[int, WallLaminate]]


def _lam(*plies) -> WallLaminate:
    return WallLaminate([make_ply(m, t, a) for m, t, a in plies])


def _loop(points, laminate_ids, closed: bool = True) -> MidlineGeometry:
    n = len(points)
    return MidlineGeometry({i + 1: p for i, p in enumerate(points)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, laminate_ids[i % len(laminate_ids)])
                            for i in range(n if closed else n - 1)])


BOX = [(-0.2, -0.1), (0.2, -0.1), (0.2, 0.1), (-0.2, 0.1)]
CHANNEL = [(0.1, -0.1), (0.0, -0.1), (0.0, 0.1), (0.1, 0.1)]


def _two_cell() -> MidlineGeometry:
    p = {1: (-0.2, -0.1), 2: (0.05, -0.1), 3: (0.2, -0.1), 4: (0.2, 0.1), 5: (0.05, 0.1), 6: (-0.2, 0.1)}
    pairs = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (6, 1), (2, 5)]
    return MidlineGeometry(p, [MidlineWall(i + 1, a, b, 1) for i, (a, b) in enumerate(pairs)])


def _tube() -> MidlineGeometry:
    a = np.linspace(0.0, 2.0 * np.pi, 65)[:-1]
    return _loop([(0.2 * np.cos(v), 0.2 * np.sin(v)) for v in a], [1])


#: name -> (builder, description, elements along each wall for OpenSG and for the 2D mesh)
CASES: Dict[str, Tuple[Callable[[], Case], str, int, int]] = {
    "tube": (lambda: (_tube(), {1: _lam((ALU, T, 0))}), "aluminium tube, 64 walls", 2, 4),
    "box": (lambda: (_loop(BOX, [1]), {1: _lam((ALU, T, 0))}), "aluminium box", 24, 40),
    "two_cell": (lambda: (_two_cell(), {1: _lam((ALU, T, 0))}), "aluminium two-cell box", 24, 40),
    "channel": (lambda: (_loop(CHANNEL, [1], False), {1: _lam((ALU, T, 0))}), "aluminium channel, open", 24, 40),
    "box_cus": (lambda: (_loop(BOX, [1]), {1: _lam((CARBON, T, 20))}), "carbon box, 20 deg all round", 24, 40),
    "box_cas": (lambda: (_loop(BOX, [1, 2, 3, 2]), {
        1: _lam((CARBON, T, -20)), 3: _lam((CARBON, T, 20)),
        2: _lam((CARBON, T / 4, 20), (CARBON, T / 2, -20), (CARBON, T / 4, 20))}),
        "carbon box, top 20 and bottom -20 deg", 24, 40),
    "box_unsymmetric": (lambda: (_loop(BOX, [1]), {1: _lam((CARBON, T / 2, 0), (CARBON, T / 2, 90))}),
                        "carbon box, unsymmetric 0/90 walls", 24, 40),
    "channel_angle_ply": (lambda: (_loop(CHANNEL, [1], False), {
        1: _lam(*[(CARBON, T / 4, a) for a in (30, -30, -30, 30)])}), "carbon channel, 30/-30/-30/30", 24, 40),
    "box_sandwich": (lambda: (_loop(BOX, [1]), {1: _lam((CARBON, 1e-3, 45), (FOAM, 20e-3, 0), (CARBON, 1e-3, 45))}),
                     "carbon faces on 20 mm foam", 24, 40),
}


# ------------------------------------------------------------------ OpenSG side
def loads(K: np.ndarray) -> np.ndarray:
    """One section force at a time, sized to strain the section by about 1e-3."""
    return np.diag([float(f"{v:.3g}") for v in 1e-3 * np.diag(K)])


def write_input(name: str, folder: Path) -> Path:
    build, _, along, _ = CASES[name]
    geo, lam = build()
    K = ThinWalledSectionAnalysis(geo, lam).stiffness
    return osg.write_opensg_walls(geo, lam, folder / f"{name}.yaml", elements_along=along, loads=list(loads(K)))


def carried_forces(case: Dict) -> np.ndarray:
    """Section forces (engine order) of OpenSG's wall resultants ``N11, N12, M11, M12, Q13``."""
    N, w, (y, z) = case["resultant"], case["weight"], case["points"].T
    t, n = case["frame"][:, 1, 1:], case["frame"][:, 2, 1:]
    axial, shear = N[:, 0], N[:, 2, None] * t + N[:, 6, None] * n
    return np.array([w @ axial, w @ (axial * z + N[:, 3] * n[:, 1]), -w @ (axial * y + N[:, 3] * n[:, 0]),
                     w @ shear[:, 0], w @ shear[:, 1],
                     w @ (shear[:, 1] * y - shear[:, 0] * z) - w @ N[:, 5]])


def _round(x) -> list:
    return [[float(f"{v:.12g}") for v in row] for row in np.atleast_2d(x)]


def record_case(name: str) -> Dict:
    path = write_input(name, WORK)
    r = osg.run_opensg(path)
    n = len(r["cases"][0]["element"])
    pts = sorted({int(round(v)) for v in np.linspace(0, n - 1, min(n, MAX_POINTS))})
    print(f"  {name}: done", flush=True)
    return dict(version=r["version"], const_law=_round(r["const_law"]), input_sha256=osg.input_sha256(path),
                weight=_round(r["cases"][0]["weight"][pts])[0],
                element=[int(r["cases"][0]["element"][p]) for p in pts], points=_round(r["cases"][0]["points"][pts]),
                strain=[_round(c["strain"][pts][:, [0, 2, 5]]) for c in r["cases"]],
                carried=_round([carried_forces(c) for c in r["cases"]]))


def record() -> Dict:
    with ThreadPoolExecutor(3) as pool:
        rows = list(pool.map(record_case, CASES))
    data: Dict = dict(zip(CASES, rows))
    data["_provenance"] = dict(
        program="OpenSG", version=rows[0]["version"], recorded=datetime.date.today().isoformat(),
        command="python benchmarks/opensg_same_walls/run.py --opensg",
        adapter="anisotropic_section_model.external.opensg (write_opensg_walls, driver run_opensg.py)",
        orders="const_law [e11 2e12 2e13 k1 k2 k3]; strain [e11, 2e12, 2k12] in wall axes per section force "
               "[N, M_y, M_z, V_y, V_z, T]")
    REFERENCE.write_text(json.dumps(data) + "\n")
    return data


# ------------------------------------------------------------------ comparison
def relative(K, R) -> List[float]:
    return (np.diag(K) / np.diag(R) - 1.0).tolist()


def coupling(K, R) -> float:
    """The largest off-diagonal difference, scaled by the diagonal terms it couples."""
    d = np.sqrt(np.outer(np.diag(R), np.diag(R)))
    E = np.abs(np.asarray(K) - R) / d
    np.fill_diagonal(E, 0.0)
    return float(E.max())


def without_excess(ref: Dict, load: np.ndarray) -> np.ndarray:
    S, extra = np.asarray(ref["strain"]), np.asarray(ref["carried"]) - np.diag(load)
    out = S.copy()
    for j in SHEAR:
        for i in CLASSICAL:
            out[j] -= extra[j, i] / load[i] * S[i]
    return out


def torsion(K) -> float:
    """Torsional stiffness about the shear centre: torque per twist rate with no other section force."""
    return float(1.0 / np.linalg.inv(K)[5, 5])


def compare_case(name: str, ref: Dict, solid: bool = True) -> Dict:
    build, note, along, mesh_along = CASES[name]
    geo, lam = build()
    an = ThinWalledSectionAnalysis(geo, lam)
    R = osg.to_engine(ref["const_law"])
    load = np.diag(loads(an.stiffness))
    S = without_excess(ref, load)
    where = []
    for e, p in zip(ref["element"], ref["points"]):
        w = geo.walls[e // along]
        where.append((w.wall_id, float(np.dot(np.asarray(p) - geo.endpoints(w)[0], geo.tangent(w)))))
    A = np.array([[an.wall_strains_at(w, s, f)[[0, 1, 3]] for w, s in where] for f in np.diag(load)])
    half = {w.wall_id: 0.5 * lam[w.laminate_id].thickness for w in geo.walls}
    inner = np.ones(len(where), dtype=bool)
    if name != "tube":      # its 64 walls join almost straight: no edge layers
        inner = np.array([min(s, geo.length(geo.walls[w - 1]) - s) > 2.0 * EDGE * half[w] for w, s in where])
    scale = (np.array([[1.0, 1.0, half[w]] for w, _ in where])
             * np.sqrt(np.asarray(ref["weight"]) * inner)[:, None])
    out = dict(note=note, thin_opensg=relative(an.stiffness, R), thin_opensg_coupling=coupling(an.stiffness, R),
               strain=[float(np.linalg.norm((a - b) * scale) / np.linalg.norm(b * scale)) for a, b in zip(A, S)])
    Kw = SolidSectionAnalysis(WallMesh.from_thin_walled(
        geo, lam, elements_along=1 if name == "tube" else WALL_ELEMENTS)).stiffness
    out.update(walls_opensg=relative(Kw, R), walls_opensg_coupling=coupling(Kw, R),
               torsion=dict(thin=torsion(an.stiffness) / torsion(R) - 1.0, walls=torsion(Kw) / torsion(R) - 1.0))
    if solid:
        M = SectionMesh.from_thin_walled(geo, lam, elements_along=mesh_along, rows_per_ply=2)
        K2 = SolidSectionAnalysis(M).stiffness
        out.update(thin_solid=relative(an.stiffness, K2), thin_solid_coupling=coupling(an.stiffness, K2),
                   opensg_solid=relative(R, K2), opensg_solid_coupling=coupling(R, K2),
                   walls_solid=relative(Kw, K2), walls_solid_coupling=coupling(Kw, K2))
        out["torsion"].update(solid=torsion(K2) / torsion(R) - 1.0)
    return out


def write_results(rows: Dict, ref: Dict) -> None:
    prov = ref["_provenance"]
    lines = ["# Results: ASM's thin-walled section against OpenSG's shell walls", "",
             f"OpenSG {prov['version']}, recorded {prov['recorded']} (`{prov['command']}`). Written by `run.py`.", "",
             ("Relative differences of the diagonal terms; `couplings` is the largest off-diagonal difference over "
              "the square root of the diagonal terms it couples. The solid section has its walls meshed through "
              "their plies.")]
    for key, title in (("thin_opensg", "ASM thin-walled against OpenSG shell walls"),
                       ("thin_solid", "ASM thin-walled against ASM solid"),
                       ("opensg_solid", "OpenSG shell walls against ASM solid"),
                       ("walls_opensg", "ASM shear-deformable walls against OpenSG shell walls"),
                       ("walls_solid", "ASM shear-deformable walls against ASM solid")):
        lines += ["", f"## {title}", "", "| section | " + " | ".join(LABELS) + " | couplings |",
                  "| --- |" + " --- |" * 7]
        for name, r in rows.items():
            lines.append(f"| `{name}` ({r['note']}) | " + " | ".join(f"{100 * v:+.3f} %" for v in r[key])
                         + f" | {100 * r[key + '_coupling']:.3f} % |")
    lines += ["", "## Torsional stiffness about the shear centre, against OpenSG shell walls", "",
              ("Torque per twist rate with no other section force. On an open section the walls twist as "
               "plates. Shear-deformable walls then lose twisting moment at free ends, as a solid strip does, "
               "and at corners too, which a solid corner does not."), "",
              "| section | ASM thin-walled | ASM shear-deformable walls | ASM solid |", "| --- | --- | --- | --- |"]
    for name, r in rows.items():
        t = r["torsion"]
        lines.append(f"| `{name}` | {100 * t['thin']:+.2f} % | {100 * t['walls']:+.2f} % | {100 * t['solid']:+.2f} % |")
    lines += ["", "## Wall strains, ASM thin-walled against OpenSG", "",
              ("Axial strain, shear strain and surface shear strain of the wall's twist under each section force: root "
               f"mean square difference over the contour more than {EDGE:g} thicknesses from the wall ends, relative "
               "to that of the strains."), "",
              "| section | " + " | ".join(f"`{f}`" for f in FORCES) + " |", "| --- |" + " --- |" * 6]
    for name, r in rows.items():
        lines.append(f"| `{name}` | " + " | ".join(f"{100 * v:.2f} %" for v in r["strain"]) + " |")
    (HERE / "RESULTS.md").write_text("\n".join(lines) + "\n")


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--opensg", action="store_true", help="rerun OpenSG and record its numbers")
    args = p.parse_args(argv)
    ref = record() if args.opensg else json.loads(REFERENCE.read_text())
    rows = {name: compare_case(name, ref[name]) for name in CASES}
    write_results(rows, ref)
    (HERE / "results.json").write_text(json.dumps(rows, indent=1) + "\n")


if __name__ == "__main__":
    main()
