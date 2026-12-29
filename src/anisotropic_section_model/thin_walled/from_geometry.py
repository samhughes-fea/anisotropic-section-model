# anisotropic_section_model/thin_walled/from_geometry.py
"""Thin-walled sections cut from an implicit-geometry-kernel blade.

``implicit_geometry_kernel.BladeGeometry.section_at(z)`` returns a ``SectionCut``: the
wall midlines of a blade section with their thickness, kind (skin, cap, web) and region
label (``"skin_suction_surface:bay_0"``, ``"spar_cap_pressure_surface"``,
``"shear_web_1"``). ``thin_walled_from_cut`` turns it into a ``MidlineGeometry`` and
its laminates, using the cut's mid-surface graph (``SectionCut.mid_surface()``):

- each straight midline segment becomes one wall;
- a spar cap is merged with the skin it is bonded to, so along the bond the wall is
  the cap and skin stacked on their combined mid-surface (cap plies inside, skin plies
  outside), as a cap laid on a skin is in a shell model. The wall stays on the skin
  mid-surface, where the geometry puts it, and the stacked laminate has an ``offset``
  of half the cap thickness inward, so its wall law carries the eccentricity;
- walls take their laminate by their full label, or from a callable ``laminates(wall)``
  (the shape a layup-binding layer such as plybook hands over). Binding
  layers to laminates by region or kind is the layup tool's job, not this package's.

Axes. The blade frame of the geometry has z along the span, x along the chord and y
through the thickness. The beam axis is the span, so the section coordinates are
``(y_s, z_s) = (x, y)`` of the blade frame, a cyclic relabelling that keeps the axes
right-handed. By default they are measured from the cut's pitch-axis point
(``origin="pitch_axis"``: the station offset, prebend and sweep, is taken off), which
is where a blade beam's reference axis runs; ``origin="blade"`` keeps blade-frame
coordinates.

Laminate normals. The thin-walled walls stack their plies along ``e_n = x cross e_s``.
The mid-surface segments are oriented so that this normal points out of the section on
skins and caps and towards the trailing edge on webs. So laminates list their plies
from the inside of the section out (skins, caps) and from the leading-edge face to the
trailing-edge face (webs).

Thicknesses. The geometry's skin and cap thicknesses place the walls (skins grow
inward from the outer mould line, caps sit inside the skin), so each skin and cap
laminate must match its wall within ``thickness_tol``. Webs end on the skin midlines
whatever their thickness, so a web laminate may differ.

The geometry kernel is an optional dependency (Python 3.11 or later):
``pip install "implicit-geometry-kernel @ git+https://github.com/samhughes-fea/implicit-geometry-kernel"``.
Only the cut object is used here, so this module imports nothing from it.

Layer extents. Where a layup tool places plies as the kernel's layer extents,
the kernel section jet's ``layer_assignment(extents)`` (``blade.probe(field, s)``) gives
each mid-surface segment of ``jet.cut`` its own
layer keys and thicknesses; ``segment_laminates`` (and
``ThinWalledSection.from_layered_cut``) then take one laminate per segment from a
``laminate_for(keys, thicknesses, z)`` callable, as a ply book gives it. The fibre
angles the kernel reports for layers with a fibre rule are passed on as ``angles=``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Callable, Dict, Mapping, Optional, Tuple, Union

import math

import numpy as np

from anisotropic_section_model.thin_walled.laminate import WallLaminate
from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineGeometry, MidlineWall

__all__ = ["GeometrySection", "thin_walled_from_cut", "laminate_lookup", "segment_laminates"]

LaminateMap = Union[Mapping[str, Union[WallLaminate, int]], Callable[[Any], Union[WallLaminate, int]]]


@dataclass(frozen=True)
class GeometrySection:
    """A thin-walled section built from a ``SectionCut``.

    Attributes
    ----------
    section : MidlineGeometry
        Walls numbered from 1 in the order of the cut's mid-surface segments.
    laminates : dict int -> WallLaminate
        One id per distinct wall stack (a skin laminate, a cap-on-skin stack, ...).
    wall_names : dict int -> str
        The geometry label each wall is named after (a cap label along a bond).
    wall_layers : dict int -> tuple of str
        The geometry labels stacked in each wall, inside first.
    stack_names : dict int -> str
        Laminate id to its stack, such as ``"spar_cap_suction_surface+skin_suction_surface:bay_1"``.
    origin : (float, float)
        Blade-frame (x, y) point the section coordinates are measured from.
    z : float
        Span position of the cut.
    """

    section: MidlineGeometry
    laminates: Dict[int, WallLaminate]
    wall_names: Dict[int, str]
    wall_layers: Dict[int, Tuple[str, ...]]
    stack_names: Dict[int, str]
    origin: Tuple[float, float]
    z: float
    #: laminate id to the surface its walls keep in place when a ply thickens, for
    #: ``LayupParameter(fixed_surface=)``: ``"top"`` on skins and caps (their outer face, on the
    #: outer mould line), ``"mid-plane"`` on webs and in the trailing-edge bond
    fixed_surfaces: Dict[int, str] = field(default_factory=dict)

    def analysis(self, hoop: str = "deformable", n_sub: int = 1):
        """``ThinWalledSectionAnalysis`` of the section (``hoop`` as there: a deformable section by default)."""
        from anisotropic_section_model.thin_walled.section_analysis import ThinWalledSectionAnalysis

        return ThinWalledSectionAnalysis(self.section, self.laminates, hoop=hoop, n_sub=n_sub)


def laminate_lookup(wall, laminates: LaminateMap, library: Optional[Mapping[int, WallLaminate]] = None) -> WallLaminate:
    """The laminate of a ``SectionWall``: ``laminates(wall)`` for a callable, else
    ``laminates[wall.label]``.

    ``laminates`` gives a ``WallLaminate`` or a laminate id in ``library`` (as
    ``region_laminate.txt`` maps keys to ``laminate.txt`` ids). A map must hold every wall's
    full label; to bind by region or kind, pass a callable (plybook's binds walls to laminates).
    """
    key, lam = wall_entry(wall, laminates)
    return _resolve(lam, key, library)


def wall_entry(wall, laminates) -> Tuple[str, Any]:
    """``(key, entry)``: what ``laminates`` gives for a ``SectionWall`` (any laminate type),
    by the rules of ``laminate_lookup``."""
    if callable(laminates):
        return wall.label, laminates(wall)
    if wall.label in laminates:
        return wall.label, laminates[wall.label]
    raise KeyError(f"no laminate for wall '{wall.label}': key the laminates by full wall label, or pass a "
                   "callable laminates(wall)")


def _resolve(lam: Any, key: str, library: Optional[Mapping[int, WallLaminate]]) -> WallLaminate:
    if isinstance(lam, WallLaminate):
        return lam
    if library is None or int(lam) not in library:
        raise KeyError(f"region '{key}' names laminate {lam}, which is not defined")
    return library[int(lam)]


def fixed_surface_of(wall) -> str:
    """The surface a ``SectionWall`` keeps in place when its laminate thickens
    (``LayupParameter.fixed_surface``): its mid-plane for a web, its outer face for a skin or cap."""
    return "mid-plane" if wall.kind == "web" else "top"


def segment_laminates(cut, layers, laminate_for, thickness_tol: Optional[float] = 0.01):
    """One laminate per segment of ``cut.mid_surface()``, from the segment's own layer keys.

    ``layers`` is the kernel section jet's ``layer_assignment(extents)`` for this cut
    (``cut = jet.cut``, ``jet = implicit_geometry_kernel.blade.probe(field, s)``): per mid-surface segment, the layer keys and
    thicknesses of the extents that reach it, innermost first. A segment no extent
    reaches keeps its wall labels and wall thicknesses (a capped skin: cap, then skin).
    ``laminate_for(keys, thicknesses, z)`` is called once per distinct set of
    arguments, with ``z`` the cut's, and returns the segment's whole stack, bottom
    (inside, or leading-edge face on webs) ply first, as a laminate-constitutive-model
    ``Laminate`` (a ply book such as plybook's ``PlyBook.laminate`` fits; this package
    never imports one) or a ``WallLaminate``.

    Where the report carries fibre angles (``layers.layer_angles``, from layer extents
    with a fibre rule), a segment with a layer that has one is asked for as
    ``laminate_for(keys, thicknesses, z, angles=angles)``: one angle per layer in
    radians about the segment's normal from the beam axis projected onto the wall, NaN
    for a layer without a rule, which keeps the angle ``laminate_for`` gives it. Every
    other segment is asked for as before, so a ``laminate_for`` without ``angles`` keeps
    working where no rule is used.

    The segment lies on its outermost wall's mid-surface, where the geometry puts it.
    On skins and caps the stack keeps its outer face on the outer mould line, so its
    offset is the returned laminate's less half the thickness it adds inside that
    wall; webs stay centred. Each stack must be the sum of its layer thicknesses
    within ``thickness_tol`` (a fraction; ``None`` skips the check).

    Returns ``(keys, laminate)`` per segment, the laminate an LCM ``Laminate`` with
    that offset.
    """
    from laminate_constitutive_model import Laminate

    segments = cut.mid_surface().segments
    if len(layers.layers) != len(segments):
        raise ValueError(f"the layer assignment has {len(layers.layers)} segments but the cut has {len(segments)}; "
                         "make it from this cut")
    z = float(getattr(cut, "z", getattr(layers, "z", 0.0)))
    layer_angles = tuple(getattr(layers, "layer_angles", ()) or ())
    if layer_angles and len(layer_angles) != len(segments):
        raise ValueError(f"the layer assignment has angles for {len(layer_angles)} segments but the cut has "
                         f"{len(segments)}; make it from this cut")
    calls: Dict[Tuple, Any] = {}
    placed: Dict[Tuple, Any] = {}
    out = []
    for k, seg in enumerate(segments):
        walls = [cut.wall(label) for label in seg.layers]
        keys = tuple(layers.layers[k])
        angles: Optional[Tuple[float, ...]] = None
        if keys:
            if layer_angles:
                angles = tuple(float(a) for a in layer_angles[k])
                if len(angles) != len(keys):
                    raise ValueError(f"segment {k} has {len(keys)} layers but {len(angles)} fibre angles")
                if all(math.isnan(a) for a in angles):
                    angles = None  # no layer here has a rule
            thicknesses = tuple(float(t) for t in layers.layer_thicknesses[k])
        else:
            keys = tuple(seg.layers)
            thicknesses = tuple(float(w.thickness) for w in walls)
        # NaN is not equal to itself, so a layer without a rule is None in the key
        rules = None if angles is None else tuple(None if math.isnan(a) else a for a in angles)
        call = (keys, thicknesses, z, rules)
        if call not in calls:
            if angles is None:
                lam = laminate_for(keys, thicknesses, z)
            else:
                lam = laminate_for(keys, thicknesses, z, angles=angles)
            if isinstance(lam, WallLaminate):
                lam = lam.laminate
            if not isinstance(lam, Laminate):
                raise TypeError(f"laminate_for returned {type(lam).__name__}, not a Laminate, for {keys}")
            total = sum(thicknesses)
            if thickness_tol is not None and abs(lam.thickness - total) > thickness_tol * total:
                raise ValueError(f"layers {', '.join(map(repr, keys))} are {total * 1e3:.4g} mm thick at z = {z:g} "
                                 f"in the geometry but their laminate is {lam.thickness * 1e3:.4g} mm")
            calls[call] = lam
        lam = calls[call]
        outer = walls[-1]
        shift = 0.0 if outer.kind == "web" else 0.5 * (lam.thickness - float(outer.thickness))
        if shift:
            key = (id(lam), round(shift, 15))
            if key not in placed:
                placed[key] = Laminate(list(lam.plies), lam.name, offset=lam.offset - shift)
            lam = placed[key]
        out.append((keys, lam))
    return out


def thin_walled_from_cut(
    cut,
    laminates: LaminateMap,
    library: Optional[Mapping[int, WallLaminate]] = None,
    thickness_tol: float = 0.01,
    origin: str = "pitch_axis",
    section_id: int = 0,
    trailing_edge_bond: Optional[str] = None,
    bond_laminate: Any = None,
) -> GeometrySection:
    """``GeometrySection`` of an implicit-geometry-kernel ``SectionCut``.

    Parameters
    ----------
    cut : SectionCut
        ``BladeGeometry.section_at(z)``.
    laminates : mapping or callable
        Full wall label to a ``WallLaminate`` (or to an id in ``library``), or a callable
        ``laminates(wall)``.
    library : mapping int -> WallLaminate, optional
        Laminates by id, for maps that name ids.
    thickness_tol : float
        Allowed relative difference between a skin or cap laminate and its wall.
    origin : {"pitch_axis", "blade"}
        Measure section coordinates from the pitch-axis point or the blade-frame origin.
    section_id : int
    trailing_edge_bond : {"pressed", "omit"}, optional
        A medial trailing edge's bond (``cut.shell_graph()``): walls whose laminate is
        both skin stacks pressed into the bond's thickness, with the skins ahead of it
        pressed into their available depth (``"pressed"``, the default;
        ``thin_walled.trailing_edge_bond``), or left out with full skin stacks (``"omit"``).
    bond_laminate : Laminate, WallLaminate or callable, optional
        Your own laminate for the bond's walls, in place of the two pressed stacks: plies
        from the pressure side's face to the suction side's, scaled to the bond's thickness
        on each wall, or a callable ``bond_laminate(thickness)`` that gives each wall's
        (``thin_walled.trailing_edge_bond.own_bond_laminate``). The skins ahead of the bond
        stay pressed.

    Raises
    ------
    KeyError
        A wall with no laminate (the message names the wall).
    ValueError
        A skin or cap laminate thicker or thinner than its wall.
    """
    if origin not in ("pitch_axis", "blade"):
        raise ValueError(f"origin must be 'pitch_axis' or 'blade', got {origin!r}")
    from anisotropic_section_model.thin_walled.trailing_edge_bond import bond_rule, medial_trailing_edge

    rule = bond_rule(trailing_edge_bond, bond_laminate)
    mid = cut.mid_surface()
    chosen: Dict[str, WallLaminate] = {}

    def laminate_for(label: str) -> WallLaminate:
        if label not in chosen:
            wall = cut.wall(label)
            lam = laminate_lookup(wall, laminates, library)
            if wall.kind != "web" and abs(lam.thickness - wall.thickness) > thickness_tol * wall.thickness:
                raise ValueError(
                    f"wall '{wall.label}' is {wall.thickness * 1e3:.4g} mm thick in the geometry but its laminate "
                    f"is {lam.thickness * 1e3:.4g} mm (thickness_tol {thickness_tol:g})"
                )
            chosen[label] = lam
        return chosen[label]

    o = np.zeros(2) if origin == "blade" else np.asarray(cut.offset, float)
    points = {k + 1: tuple(p - o) for k, p in enumerate(np.asarray(mid.points, float))}
    stack_id: Dict[Tuple[str, ...], int] = {}
    lams: Dict[int, WallLaminate] = {}
    stack_names: Dict[int, str] = {}
    surfaces: Dict[int, str] = {}
    walls, names, layers = [], {}, {}
    used: set[int] = set()
    for k, seg in enumerate(mid.segments, start=1):
        if seg.layers not in stack_id:
            parts = [laminate_for(label) for label in seg.layers]
            # the wall is on the outer layer's (the skin's) mid-surface: the stack's
            # mid-plane lies half the inner layers' thickness inside it (-e_n)
            lam = parts[0] if len(parts) == 1 else WallLaminate(
                [ply for part in parts for ply in part.plies], shear_correction=parts[-1].shear_correction,
                offset=parts[-1].offset - 0.5 * sum(part.thickness for part in parts[:-1]))
            lid = len(stack_id) + 1
            stack_id[seg.layers] = lid
            lams[lid] = lam
            stack_names[lid] = "+".join(seg.layers)
            surfaces[lid] = fixed_surface_of(cut.wall(seg.layers[-1]))
        walls.append(MidlineWall(k, seg.start + 1, seg.end + 1, stack_id[seg.layers]))
        names[k] = seg.name
        layers[k] = tuple(seg.layers)
        used.update((seg.start + 1, seg.end + 1))
    seg_lam = [lams[w.laminate_id] for w in walls]
    te = medial_trailing_edge(cut, mid.points, mid.segments, lambda k: seg_lam[k], rule, bond_laminate,
                              thickness_tol)
    P = te.points
    for k, lam in te.pressed.items():
        lid = len(lams) + 1
        lams[lid] = WallLaminate(lam.plies, shear_correction=seg_lam[k].shear_correction, offset=lam.offset)
        stack_names[lid] = stack_names[walls[k].laminate_id] + " pressed"
        surfaces[lid] = surfaces[walls[k].laminate_id]
        walls[k] = MidlineWall(walls[k].wall_id, walls[k].start, walls[k].end, lid)
    for b in te.bond:
        lid = len(lams) + 1
        lams[lid] = (WallLaminate(b.laminate.plies) if b.shear_correction is None
                     else WallLaminate(b.laminate.plies, shear_correction=b.shear_correction))
        stack_names[lid] = b.name
        surfaces[lid] = "mid-plane"
        k = len(walls) + 1
        walls.append(MidlineWall(k, b.start + 1, b.end + 1, lid))
        names[k] = b.name
        layers[k] = (b.name,)
        used.update((b.start + 1, b.end + 1))
    points.update({k + 1: tuple(p - o) for k, p in enumerate(P[len(points):], start=len(points))})
    points = {pid: p for pid, p in points.items() if pid in used}
    touching = None if te.touching is None else te.touching.renumbered(lambda p: p + 1, lambda k: k + 1)
    section = MidlineGeometry(points, walls, lams.keys(), section_id=section_id, touching=touching)
    return GeometrySection(section, lams, names, layers, stack_names, (float(o[0]), float(o[1])), float(cut.z),
                           surfaces)
