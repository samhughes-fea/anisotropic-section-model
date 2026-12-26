"""Two boxes under pressure: sharp corners and curved corners.

A pressure bends the flat walls of a box, and the corners carry the bending from one wall to
the next. A laminate that turns a corner changes the corner's angle when it strains, because it
strains along the wall and through it by different amounts. A thin-walled section whose
corners are rigid points leaves that out, and with it most of the twist a pressure gives a box
with off-axis plies. This example takes a 0.4 m x 0.2 m box with 4 mm walls and 1 bar inside,
once with sharp corners and once with corners of 30 mm radius, in five layups, and compares:

1. shear-deformable walls with rigid corners (``WallMesh.from_thin_walled``),
2. the same walls with ``corners="straining"`` (R2 section 3.13),
3. the 2D solid section of the same walls, with small elements at the corners.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import numpy as np  # noqa: E402
from laminate_constitutive_model import create_default_library  # noqa: E402

from _shared.checks import Checks  # noqa: E402
from _shared.plotting import REFERENCE, SERIES, plt, save  # noqa: E402
from anisotropic_section_model.solid import SectionLoad, SectionMesh, SolidSectionAnalysis, WallMesh  # noqa: E402
from anisotropic_section_model.solid.section_loads import SectionLoads  # noqa: E402
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate  # noqa: E402
from anisotropic_section_model.thin_walled.laminate import make_ply  # noqa: E402

DATA = HERE / "data" / "results.json"
CARBON = create_default_library().get("T300/5208")
WIDTH, DEPTH, THICKNESS, RADIUS, PRESSURE = 0.4, 0.2, 4e-3, 0.03, 1e5
LAYUPS = {"[20/−20]s": (20, -20, -20, 20), "[45/−45]s": (45, -45, -45, 45), "[0/45/−45/90]s": (0, 45, -45, 90, 90, -45, 45, 0),
          "one 20° ply": (20, 20, 20, 20), "[30/−10]": (30, 30, -10, -10)}
CORNERS = [(-WIDTH / 2, -DEPTH / 2), (WIDTH / 2, -DEPTH / 2), (WIDTH / 2, DEPTH / 2), (-WIDTH / 2, DEPTH / 2)]


def sharp(steps=()):
    """The mid-line of the sharp box, with points at the distances ``steps`` from each corner."""
    out = []
    for p, q in zip(np.array(CORNERS), np.roll(CORNERS, -1, axis=0)):
        t = (q - p) / np.linalg.norm(q - p)
        out += [p, *(p + s * t for s in steps), *(q - s * t for s in steps[::-1])]
    return np.array(out)


def curved(r=RADIUS, n=12, flat=6):
    """The mid-line with corners of radius ``r``, each in ``n`` straight steps."""
    arcs = []
    for i, (y, z) in enumerate(CORNERS):
        a = np.pi + 0.5 * np.pi * (i + np.arange(n + 1) / n)
        arcs.append(np.array([y - np.sign(y) * r, z - np.sign(z) * r]) + r * np.column_stack([np.cos(a), np.sin(a)]))
    out = []
    for arc, following in zip(arcs, arcs[1:] + arcs[:1]):
        out += [*arc, *(arc[-1] + (following[0] - arc[-1]) * k / flat for k in range(1, flat))]
    return np.array(out)


def geometry(points):
    n = len(points)
    return MidlineGeometry({i + 1: tuple(p) for i, p in enumerate(points)},
                           [MidlineWall(i + 1, i + 1, (i + 1) % n + 1, 1) for i in range(n)])


def inner_face(points):
    """Whether a point is on the inside of the closed mid-line ``points``."""
    d = np.roll(points, -1, axis=0) - points

    def inside(y, z):
        q = np.array([y, z]) - points
        u = np.clip((q * d).sum(axis=1) / (d * d).sum(axis=1), 0.0, 1.0)
        v = q - u[:, None] * d
        k = int(np.argmin((v * v).sum(axis=1)))
        return bool(d[k, 0] * v[k, 1] - d[k, 1] * v[k, 0] > 1e-9)

    return inside


def response(mesh, points) -> dict:
    """The box's strain along the beam and twist rate at 1 bar, and its torsional stiffness."""
    an = SolidSectionAnalysis(mesh)
    psi = SectionLoads(an).response(SectionLoad.pressure(mesh, PRESSURE, where=inner_face(points))).strain_offset
    return {"strain": float(psi[0]), "twist": float(psi[5]), "GJ": float(1.0 / np.linalg.inv(an.stiffness)[5, 5])}


def solve() -> dict:
    out: dict = {}
    for name, angles in LAYUPS.items():
        laminates = {1: WallLaminate([make_ply(CARBON, THICKNESS / len(angles), a) for a in angles])}
        out[name] = {}
        for box, line, fine, along, rows in (("sharp", sharp(), sharp((3 * THICKNESS, 8 * THICKNESS)), 2, 12),
                                             ("curved", curved(), curved(), 1, 3)):
            walls = geometry(line)
            out[name][box] = {
                "rigid": response(WallMesh.from_thin_walled(walls, laminates, elements_along=along), line),
                "straining": response(WallMesh.from_thin_walled(walls, laminates, elements_along=along,
                                                                corners="straining"), line),
                "solid": response(SectionMesh.from_thin_walled(geometry(fine), laminates, elements_along=rows), line)}
    return out


def report(r: dict) -> None:
    print(f"{'layup':16s}{'corners':9s}{'twist rate [1e-6 rad/m]':^34s}{'strain along the beam [1e-6]':^34s}")
    print(f"{'':25s}" + 2 * f"{'rigid':>10s}{'straining':>12s}{'solid':>10s}  ")
    for name, boxes in r.items():
        for box, v in boxes.items():
            row = "".join(f"{v['rigid'][k] * 1e6:10.1f}{v['straining'][k] * 1e6:12.1f}{v['solid'][k] * 1e6:10.1f}  "
                          for k in ("twist", "strain"))
            print(f"{name:16s}{box:9s}{row}")


def figures(r: dict) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 5.2), gridspec_kw={"width_ratios": [1.0, 2.2]})
    x = np.arange(len(r))
    for (shape, ax), box, line in zip(axes, ("sharp", "curved"), (sharp(), curved())):
        loop = np.vstack([line, line[:1]]) * 1e3
        shape.plot(loop[:, 0], loop[:, 1], color=REFERENCE, lw=2.0)
        shape.set_aspect("equal")
        shape.set_title("sharp corners" if box == "sharp" else "corners of 30 mm radius", fontsize=9)
        shape.set_xlabel("y [mm]")
        shape.set_ylabel("z [mm]")
        for k, (key, label, colour) in enumerate((("rigid", "walls, rigid corners", SERIES[1]),
                                                  ("straining", "walls, straining corners", SERIES[0]))):
            ratio = [boxes[box][key]["twist"] / boxes[box]["solid"]["twist"] for boxes in r.values()]
            ax.bar(x + (k - 0.5) * 0.36, ratio, 0.34, color=colour, label=label)
        ax.axhline(1.0, color=REFERENCE, ls="--", lw=1.0, label="2D solid section")
        ax.set_xticks(x, list(r), fontsize=8)
        ax.set_ylabel("twist / solid's twist")
    handles, labels = axes[0, 1].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.legend(handles, labels, loc="upper right", ncols=3, fontsize=8)
    save(fig, __file__, "corner_boxes.png")


def check(r: dict) -> Checks:
    c = Checks("64 corner boxes")
    for name, boxes in r.items():
        for box, tol in (("sharp", 0.12), ("curved", 0.05 if name == "[30/−10]" else 0.02)):
            v = boxes[box]
            c.close(f"{name}, {box} corners: twist, straining corners", v["straining"]["twist"], v["solid"]["twist"],
                    tol, ref="2D solid section")
    worst = max(abs(b[k]["straining"]["strain"] - b[k]["solid"]["strain"]) for b in r.values() for k in b)
    c.true("strain along the beam within 5e-6 of the solid's, all boxes", worst < 5e-6, ref="2D solid section", value=worst)
    lost = [r[n]["sharp"]["rigid"]["twist"] / r[n]["sharp"]["solid"]["twist"] for n in list(r)[:3]]
    c.true("rigid sharp corners lose over 90 % of the symmetric angle-ply boxes' twist", max(lost) < 0.1,
           ref="2D solid section", value=max(lost))
    gj = max(abs(b[k]["straining"]["GJ"] / b[k]["solid"]["GJ"] - 1.0) for b in r.values() for k in b)
    c.true("torsional stiffness within 1 % either way", gj < 0.01, ref="2D solid section", value=gj)
    return c


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--reuse", action="store_true", help="read data/results.json instead of solving")
    args = ap.parse_args(argv)
    if args.reuse and DATA.exists():
        r = json.loads(DATA.read_text(encoding="utf-8"))
    else:
        r = solve()
        DATA.parent.mkdir(parents=True, exist_ok=True)
        DATA.write_text(json.dumps(r, indent=1, ensure_ascii=False), encoding="utf-8")
    report(r)
    figures(r)
    c = check(r)
    c.report()
    return 1 if c.failed else 0


if __name__ == "__main__":
    sys.exit(main())
