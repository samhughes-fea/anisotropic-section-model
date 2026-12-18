"""The IEA 15 MW published blade as PreComp sections, rebuilt as shell models.

``iea15/derived/sections/precomp/precomp_sections.json`` in the private blade data
(see ``private_data.py``) holds six stations of the published blade layup as PreComp sees them: the airfoil, sector
boundaries on each surface, the laminae of each sector and the webs. These helpers
turn a station into a shell model on the geometry kernel's mesh, the PreComp sectors as
kernel sub-partitions. Example 03 uses them; the data and the builder are those of
shell-fem's examples 24 and 25.
"""

from __future__ import annotations

import json

import numpy as np

from implicit_geometry_kernel import BladeGeometry
from implicit_geometry_kernel.mesh import quadratic_shell_mesh, shell_mesh
from implicit_geometry_kernel.mesh.shell.fields import assign_sub_partitions
from implicit_geometry_kernel.structure import SubPartition
from shell_fem import (
    Airfoil,
    BladeBuilder,
    FSDTModel,
    Laminate,
    Ply,
    Station,
)
from laminate_constitutive_model.laminate_materials import MaterialCard
from laminate_constitutive_model.laminate_materials_3d import ElasticProperties3D, StrengthProperties3D

from .kernel_blade import mould_line_assignments
from .private_data import private_data_file

DATA_FILE = private_data_file("iea15/derived/sections/precomp/precomp_sections.json")
DATA = json.loads(DATA_FILE.read_text())
TE_CLOSE = 0.01  # trailing-edge gaps below this fraction of the chord are closed


def material_cards(materials):
    """PreComp materials are 2D orthotropic (E1, E2, G12, nu12); the shell also needs
    transverse shear moduli, taken as transversely isotropic with nu23 = 0.3."""
    big = 1.0e12  # strengths are not used here
    return {name: MaterialCard(name,
                               ElasticProperties3D.transversely_isotropic(m["E1"], m["E2"], m["nu12"], m["G12"], 0.3),
                               StrengthProperties3D(big, big, big, big, big), density=m["rho"])
            for name, m in materials.items()}


CARDS = material_cards(DATA["materials"])


def laminate(laminae):
    """PreComp lists laminae from the outer surface inward; a Laminate runs from the
    bottom face (inside the section, for an outward normal) to the top face."""
    return Laminate([Ply(CARDS[m], t, angle) for m, t, angle in reversed(laminae) if t > 0.0])


def airfoil(st):
    """The PreComp profile as an Airfoil.

    PreComp closes a thin blunt trailing edge by letting one surface step almost
    vertically onto the other over its last point. Here that last point is removed,
    so the gap stays open (the geometry kernel closes it at the skin mid-surfaces). A gap
    under 1% of the chord is closed to a sharp trailing edge instead.
    """
    p = st["profile"]
    x = np.array(p["x"])
    yu, yl = np.array(p["y_upper"]), np.array(p["y_lower"])
    xu = xl = x
    jump = lambda y: abs(y[-1] - y[-2]) > 5.0 * abs(y[-2] - y[-3])  # noqa: E731 - a closing step, not the surface
    if jump(yu):
        xu, yu = x[:-1], yu[:-1]
    elif jump(yl):
        xl, yl = x[:-1], yl[:-1]
    # A gap under 1% of the chord is closed: a web that short would be a sliver of an element,
    # hundreds of times longer (along the span) than it is high, and it adds almost no stiffness.
    if abs(yu[-1] - yl[-1]) < TE_CLOSE:
        n = min(len(yu), len(yl))  # end both surfaces at the same point
        xu = xl = x[:n]
        yu, yl = yu[:n], yl[:n]
        half_gap = 0.5 * (yu[-1] - yl[-1])
        ramp = np.clip((xu - 0.9) / (xu[-1] - 0.9), 0.0, 1.0)  # pinch over the last 10% of the chord
        yu, yl = yu - half_gap * ramp, yl + half_gap * ramp
    pts = np.vstack([np.column_stack([xu[::-1], yu[::-1]]), np.column_stack([xl[1:], yl[1:]])])
    return Airfoil(pts, f"IEA 15 MW r = {st['r']:.1f} m")


MERGE_CHORD = 0.003  # sector boundaries closer than this (in chords) to a partition end are dropped: a
# sliver between them, much narrower than the skin is thick, adds nothing and turns inside out when
# CalculiX expands the mid-surface shells into bricks


def _chord_fraction(points, te, le):
    d = te - le
    return (points - le) @ d / (d @ d)


def _sector_bands(geo, st):
    """The PreComp sectors as kernel sub-partitions: one band per sector piece on each skin partition.

    A band's window is in the partition's normalised arc length; its edges become mesh lines
    (the partition mesher), so no element straddles two sectors. Band names carry the
    surface and the sector index: ``"<partition>|upper|<k>|<n>"``.
    """
    runs = list(geo.section_at(0.0).shell_graph().loop)
    te = 0.5 * (np.asarray(runs[0].points)[-1, :2] + np.asarray(runs[-1].points)[0, :2])
    every = np.vstack([np.asarray(r.points)[:, :2] for r in runs])
    le = every[np.argmax(np.linalg.norm(every - te, axis=1))]
    bands = []
    for r in runs:
        side = "upper" if "suction" in r.name else "lower"
        p = np.asarray(r.points)[:, :2]
        arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))])
        t = arc / arc[-1]
        xc = _chord_fraction(p, te, le)
        order = np.argsort(xc)
        loc = np.asarray(st[side]["loc"], float)
        cuts = [0.0, 1.0] + [float(np.interp(v, xc[order], t[order])) for v in loc
                             if xc.min() + MERGE_CHORD < v < xc.max() - MERGE_CHORD]
        cuts = sorted(cuts)
        for n, (a, b) in enumerate(zip(cuts[:-1], cuts[1:])):
            middle = np.array([np.interp(0.5 * (a + b), t, p[:, 0]), np.interp(0.5 * (a + b), t, p[:, 1])])
            k = int(np.clip(np.searchsorted(loc, _chord_fraction(middle, te, le)) - 1, 0, len(loc) - 2))
            bands.append(SubPartition(f"{r.name}|{side}|{k}|{n}", r.name, (a, b), thickness=1.0e-3,
                                      kind="sector"))
    return bands


def _straighten_slivers(mesh, assignments):
    nodes = mesh.nodes  # corner nodes, then one mid-side node per edge (kernel decision 0021)
    n_lin = len(mesh.linear.nodes)
    for i, conn in enumerate(mesh.elements):
        if mesh.surface[i] != "skin" or len(conn) != 8:
            continue
        corners = nodes[list(conn[:4])]
        width = min(np.linalg.norm(corners - np.roll(corners, -1, axis=0), axis=1))
        if width < sum(p.thickness for p in assignments[i].plies):
            for k, m in enumerate(conn[4:]):
                assert m >= n_lin
                nodes[m] = 0.5 * (corners[k] + corners[(k + 1) % 4])


def build_segment(st, length, n_span, h_perimeter, element="quad8_curved", tip_chord=None, twist=(0.0, 0.0),
                  straighten_slivers=False):
    """A shell segment with the section of station ``st``, on the geometry kernel's mesh.

    The segment runs ``length`` along z with the station's airfoil and layup; the chord
    tapers linearly to ``tip_chord`` (prismatic by default) and the twist goes from
    ``twist[0]`` to ``twist[1]`` degrees. The geometry kernel lofts it (two webs at the
    station's web positions, or none) and meshes the skin and web mid-surfaces with its
    partition mesher, with a mesh line on every PreComp sector boundary (sub-partitions).
    ``h_perimeter`` is the element size as a fraction of the section perimeter;
    ``element`` is ``"quad8_curved"`` (the kernel's curved 8-node mesh) or ``"quad4"``.
    ``straighten_slivers`` puts the mid-side nodes of curved skin elements narrower than
    their laminate is thick on their edges' chords: the kernel folds the skins together
    at a pinched trailing edge, and CalculiX, which expands each shell into a brick
    its laminate thick, turns such a curved sliver inside out.

    Every skin element gets its sector's laminae, laid from the outer mould line inward
    (``kernel_blade.mould_line_assignments``); webs get theirs, centred. The tip is open.
    The kernel closes a blunt trailing edge at the skin mid-surfaces, so the PreComp
    trailing-edge web is not modelled. Element sets ``sector<k>_ss`` / ``sector<k>_ps``
    and node sets ``web0`` / ``web1`` name the sectors and webs as PreComp numbers them.
    """
    if element not in ("quad8_curved", "quad4"):
        raise ValueError(f"element must be 'quad8_curved' or 'quad4', got {element!r}")
    chord, pa, af = st["chord"], st["pitch_axis"], airfoil(st)
    webs = [(x, lam) for x, lam in zip(st["webs"]["loc"], st["webs"]["laminae"]) if x < 0.999]
    skins = [laminate(lam) for side in ("upper", "lower") for lam in st[side]["laminae"]]
    t_skin = float(np.median([lam.thickness for lam in skins if lam.thickness > 0.0]))
    stations = [Station(0.0, chord, af, twist=twist[0], pitch_axis=pa),
                Station(length, chord if tip_chord is None else tip_chord, af, twist=twist[1], pitch_axis=pa)]
    if webs:
        web_lams = [laminate(lam) for _, lam in webs]
        geo = BladeGeometry(stations, "2D-F-LC-0R", t_skin, 0.0, [w.thickness for w in web_lams],
                            web_positions=tuple(x for x, _ in webs), pitch_axis=pa, trailing_edge="pinch")
    else:
        web_lams = []
        geo = BladeGeometry(stations, "0A-LC-0R", t_skin, pitch_axis=pa, trailing_edge="pinch")

    xs = np.linspace(0.0, 1.0, 2001)
    perimeter = sum(np.sum(np.hypot(np.diff(xs), np.diff(af.surface(side, xs)))) for side in ("upper", "lower"))
    bands = _sector_bands(geo, st)
    zs = list(np.linspace(0.0, length, n_span + 1))
    linear = shell_mesh(geo, h=h_perimeter * perimeter * chord, zs=zs, method="partition", sub_partitions=bands)
    band = assign_sub_partitions(linear, geo, bands).band
    mesh = quadratic_shell_mesh(linear, geo) if element == "quad8_curved" else linear

    def wall(i):
        if mesh.surface[i] == "web":
            return web_lams[int(mesh.partition[i].rsplit("_", 1)[1])]
        if mesh.surface[i] == "skin":
            _, side, k, _ = band[i].split("|")
            return laminate(st[side]["laminae"][int(k)])
        return skins[0]  # the tip closure, left out below

    assignments = mould_line_assignments(mesh, wall)
    if straighten_slivers and element == "quad8_curved":
        _straighten_slivers(mesh, assignments)
    blade = BladeBuilder.from_shell_mesh(mesh, geo, exclude=("tip_closure",)).build_pcomp(assignments, FSDTModel())
    for i, ids in enumerate(blade.source_elements):
        if ids and mesh.surface[i] == "skin":
            _, side, k, _ = band[i].split("|")
            blade.element_sets.setdefault(f"sector{k}_{'ss' if side == 'upper' else 'ps'}", []).extend(ids)
    for k in range(len(webs)):
        blade.node_sets[f"web{k}"] = blade.node_sets[f"shear_web_{k}"]
    return blade


__all__ = ["DATA", "CARDS", "material_cards", "laminate", "airfoil", "build_segment"]
