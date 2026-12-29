# anisotropic_section_model/solid/wall_mesh.py
"""Shear-deformable thin walls as a section mesh.

A wall is its reference line and, at every point of it, a straight normal (the *director*) of
fixed length that turns on its own: a Reissner-Mindlin wall. The displacement at height
``zeta`` along the normal is

    g(s, zeta) = u(s) + zeta b(s),     b = beta_x e_x + beta_s e_s,

so each wall node stands for two rows of a nodal field, ``u`` at the node's position and ``b``
at its director. With ``N_j(s)`` the shape functions along the wall those rows interpolate with
``N_j`` and ``zeta N_j``, the same two functions carry the geometry, ``r = N_j r_j + zeta N_j n_j``,
and the walls are one more discretisation of ``SolidSectionAnalysis``: its operators, its
solve and what is built on them apply unchanged. Second derivatives along the beam, which
Kirchhoff walls need, never appear.

Each ply of each wall element is an element of the mesh, integrated through its own thickness.
Its stiffness is the ply's 3D one with ``sigma_nn = 0``, its transverse shear part scaled so
that the laminate has the transverse shear stiffness of laminate-constitutive-model's
``FSDTModel("equilibrium")`` (parabolic shear in one ply, the core's shear in a sandwich).

At a section point walls share one displacement and one rotation, so corners stay rigid unless
they are given a law of their own (``corners="straining"``, ``solid.wall_corner``). Two walls
that turn by less than ``SMOOTH`` there are one smooth wall drawn straight: they share one
director, on the line that halves the turn, and its height above each wall is still ``zeta``. The
rotation about a wall's own normal strains nothing in a single wall: a point where every wall
runs in one line, or that ends a wall, has no such unknown.

See Also
--------
solid.wall_shape, solid.wall_joints, solid.wall_thickening : the parts ``WallMesh`` is built on
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.13
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_from_card
from anisotropic_section_model.solid.wall_line import WallLine
from anisotropic_section_model.solid.wall_shape import Array, _End, _line, _through, _tilts
from anisotropic_section_model.solid.wall_thickening import WallThickening
from anisotropic_section_model.thin_walled.laminate import material_lookup, ply_angle_rad

__all__ = ["WallMesh"]

#: two walls that turn by less than this (degrees) where they meet stand for one smooth wall
SMOOTH = 30.0
#: the least share of a wall's length that must be left on its shorter face between tilted directors
_SHORTEST = 0.2
#: how many thicknesses from a joint with a law a wall is cut once more
_NEAR = 2.5
#: a wall is named when it is more compliant in shear than laminate theory by more than this part (R2 section 6)
_SOFT_WEB = 0.05


def _smooth_pairs(section, laminates: Sequence[Tuple[Any, Any]], lines: Sequence[WallLine]) -> List[Tuple[_End, _End]]:
    """The wall ends that meet as one smooth wall: they share a director there.

    At a point of several walls the pair with the smallest turn is taken first. A wall whose
    shorter face would keep less than ``_SHORTEST`` of its length (thicker than the curve's
    radius allows, or very short beside a turn) keeps its own normal at both ends, and so do the
    walls it meets there. ``laminates`` are those at each wall's two ends.
    """
    at: Dict[int, List[_End]] = {}
    for i, w in enumerate(section.walls):
        at.setdefault(w.start, []).append((i, 0))
        at.setdefault(w.end, []).append((i, 1))
    pairs: List[Tuple[_End, _End]] = []
    for ends in at.values():
        turns = []
        for m, a in enumerate(ends):
            for b in ends[m + 1:]:
                ta, tb = _through(a, b, lines)
                turn = float(np.arctan2(ta[0] * tb[1] - ta[1] * tb[0], ta @ tb))
                if abs(turn) < np.radians(SMOOTH):
                    turns.append((abs(turn), a, b))
        taken = set()
        for _, a, b in sorted(turns):
            if a not in taken and b not in taken:
                taken |= {a, b}
                pairs.append((a, b))
    while True:
        tilts = _tilts(pairs, lines)
        folded = {i for i, _ in tilts if _folds([side(lam.interfaces[k] for lam in laminates[i]) for k, side in ((0, min), (-1, max))], lines[i],
                                                tilts.get((i, 0), 0.0), tilts.get((i, 1), 0.0))}
        if not folded:
            return pairs
        pairs = [(a, b) for a, b in pairs if a[0] not in folded and b[0] not in folded]


def _folds(z: Sequence[float], line: WallLine, first: float, last: float) -> bool:
    """Whether a face of a wall is left shorter than ``_SHORTEST`` of the wall by directors with
    these tilts at its ends."""
    turn = 0.0
    if line.curve is not None:
        at = [line.tangent(u) for u in np.linspace(0.0, 1.0, 17)]
        turn = sum(float(np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b)) for a, b in zip(at, at[1:]))
    spread = last - first - turn
    return min(float(z[0]) * spread, float(z[-1]) * spread) < (_SHORTEST - 1.0) * line.length


def _cut_near(cuts: Array, length: float, thick: Tuple[float, float]) -> Array:
    """The places ``cuts`` (0 to 1) where a part of a wall of ``length`` is cut into elements, with another ``_NEAR`` of
    the thickness ``thick`` of the joint at either end or so from it, where the element there is twice as long or longer. The
    normals of a wall turn along the beam next to a joint, which a long element spreads over all its length."""
    # in steps of a quarter power of two, so that a section that changes a little keeps its cuts where they are
    first, last = (2.0 ** (0.25 * round(4.0 * np.log2(_NEAR * t / length))) if t else 0.0 for t in thick)
    out = list(cuts)
    if first and out[1] >= 2.0 * first:
        out.insert(1, first)
    if last and 1.0 - out[-2] >= 2.0 * last:
        out.insert(-1, 1.0 - last)
    return np.array(out)


def _warn_of_locking_walls(section, smooth: Sequence[Tuple[_End, _End]], count: Mapping[int, int]) -> None:
    """Warn of the walls that are one quadratic element between two corners (SM-031).

    Such a wall has to bend with its curvature changing sign when the section changes shape
    (a box that racks). Without transverse shear that takes a deflection of third order, which
    one quadratic element does not have, so the wall locks: it bends only by shearing through
    its thickness. A wall that carries on smoothly into another at either end is two elements
    on one line and does not lock, and neither does a wall with a free end.
    """
    carried = {end[0] for pair in smooth for end in pair}
    found = [w.wall_id for i, w in enumerate(section.walls)
             if i not in carried and count[w.start] > 1 and count[w.end] > 1]
    if found:
        shown = ", ".join(map(str, found[:8])) + (f" and {len(found) - 8} more" if len(found) > 8 else "")
        warnings.warn(f"walls {shown} are one quadratic element between two corners, which cannot bend with a "
                      "curvature that changes sign except by shearing through the wall: the section is far too "
                      "stiff when it changes shape (distortion, and the decay lengths of SectionSpectrum). Use "
                      "order >= 3 or elements_along >= 2 (SM-031)", UserWarning, stacklevel=3)


def _warn_of_webs_beside_their_line(mesh, section, smooth: Sequence[Tuple[_End, _End]], lines: Sequence[WallLine],
                                    count: Mapping[int, int], faces: bool) -> None:
    """Name the walls whose shear flow acts far beside the line they are joined at, as that of a sandwich web with its face on one side
    of the core does (D6 SM-040). Its twisting moment drops to zero where it meets another wall (R2 (R2.37)), so it is too soft in shear."""
    chain = list(range(len(lines)))                           # walls that carry on in one another are one
    for (i, _), (j, _) in smooth:
        a, b = chain[i], chain[j]
        chain = [a if c == b else c for c in chain]
    carried = {end for pair in smooth for end in pair}
    plies: Dict[int, List[int]] = {}
    for e, conn in enumerate(mesh.elements):
        number = mesh.spans[int(conn[0]) // 2][0]
        if number not in plies or mesh.stations[e] == mesh.stations[plies[number][0]]:
            plies.setdefault(number, []).append(e)
    soft = {}
    for c in sorted(set(chain)):
        walls = [i for i, d in enumerate(chain) if d == c]
        met = [count[_point(section, (i, k))] for i in walls for k in (0, 1) if (i, k) not in carried]
        held = sum(n > 1 for n in met)
        turned = faces and max(met, default=0) == 2           # such walls meet where their mid-planes do, others at their lines
        length = sum(lines[i].length for i in walls)
        for i in walls:
            ABD, shear = np.zeros((6, 6)), 0.0
            heights = [mesh._faces(e, 0.0) for e in plies[i]]
            line = 0.5 * (min(h[0] for h in heights) + max(h[1] for h in heights)) if turned else 0.0
            for e, (lo, hi) in zip(plies[i], heights):
                lo, hi, C = lo - line, hi - line, mesh._wall_stiffness(e)
                powers = np.array([[hi - lo, (hi ** 2 - lo ** 2) / 2], [(hi ** 2 - lo ** 2) / 2, (hi ** 3 - lo ** 3) / 3]])
                ABD += np.kron(powers, C[np.ix_([0, 1, 5], [0, 1, 5])])
                shear += (hi - lo) * C[4, 4]
            F = np.linalg.inv(ABD)
            a, b, d = F[2, 2], F[2, 5], F[5, 5]
            x = 0.5 * length * np.sqrt(shear * d)
            more = 0.5 * held * b * b / (a * d - b * b) * np.tanh(x) / x
            if more > _SOFT_WEB:
                soft[section.walls[i].wall_id] = round(100.0 * more / (1.0 + more))
    if soft:
        named = ", ".join(f"{w} (about {part} %)" for w, part in soft.items())
        warnings.warn(f"section {mesh.section_id}: these walls lose part of their shear stiffness, because their plies carry shear beside the "
                      "line they are joined at, as a sandwich web with its face on one side of the core does, or a wall drawn at one of its "
                      f"faces: {named}. The section's shear stiffness is off, mostly too low. Use a 2D mesh or thin walls (D6 SM-040)", UserWarning, stacklevel=3)


def _point(section, end: _End) -> int:
    w = section.walls[end[0]]
    return int((w.start, w.end)[end[1]])


def _ends_at_faces(section, laminates: Sequence[Tuple[Any, Any]], lines: Sequence[WallLine]):
    """``thin_walled.junctions.wall_ends``; with curved walls or walls whose laminate changes,
    point by point on the walls' tangents there with their laminates at the point."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, wall_ends

    if all(line.curve is None for line in lines) and all(a is b for a, b in laminates):
        return wall_ends(section, {w.laminate_id: lam for w, (lam, _) in zip(section.walls, laminates)})
    out: Dict[int, List[Any]] = {w.wall_id: [None, None] for w in section.walls}
    for pid, place in section.points.items():
        points: Dict[int, Any] = {0: tuple(place)}
        walls: List[Any] = []
        sides: List[Tuple[int, int]] = []
        here: Dict[int, Any] = {}
        for w, line, both in zip(section.walls, lines, laminates):
            for side in (0, 1):
                if (w.start, w.end)[side] == pid:
                    k = len(walls) + 1
                    away = (1.0 - 2.0 * side) * line.length * line.tangent(float(side))
                    points[k] = tuple(np.asarray(place, dtype=np.float64) + away)
                    here[k] = both[side]
                    walls.append(MidlineWall(k, *((k, 0) if side else (0, k)), k))
                    sides.append((w.wall_id, side))
        if len(walls) < 2:
            continue
        ids = {k + 1: wall_id for k, (wall_id, _) in enumerate(sides)}
        local = wall_ends(MidlineGeometry(points, walls), here)
        for k, (wall_id, side) in enumerate(sides):
            end = local[k + 1][side]
            out[wall_id][side] = end if end.host is None else end._replace(host=ids[end.host])
    return out


def _wall_cuts(section, laminates: Sequence[Tuple[Any, Any]], lines: Sequence[WallLine], smooth: Sequence[Tuple[_End, _End]],
               straining: bool) -> Tuple[Dict[int, List[Tuple[float, int]]], Dict[int, Array], Dict[int, Tuple[Tuple[float, float], float]]]:
    """Where each wall's own part starts, ends and carries another wall (``junctions="faces"``).

    Returns ``{wall id: [(fraction of the wall, joint), ...]}`` in order along the wall,
    ``{joint: its place}`` and the feet's ``WallMesh.grips``. A joint is a section point, the point
    where two mid-planes meet, or, under a wall that leans, the foot of the normal through its end
    (numbered on from the points). ``smooth`` walls carry on through their section point.
    With ``straining`` corners, whose laws read the walls' strains at the joint, a foot within the
    host's thickness of the section point stands at it: the part of the host in between would be
    too short to have strains of its own.
    """
    ends = _ends_at_faces(section, laminates, lines)
    walls = {w.wall_id: (w, line) for w, line in zip(section.walls, lines)}
    laminates_of = {w.wall_id: both for w, both in zip(section.walls, laminates)}
    places = {int(p): np.asarray(x, dtype=np.float64) for p, x in section.points.items()}
    cuts: Dict[int, List[Tuple[float, int]]] = {i: [] for i in walls}
    feet: Dict[Tuple[int, float], int] = {}
    grips: Dict[int, Tuple[Tuple[float, float], float]] = {}
    carries_on = {end for pair in smooth for end in pair}
    for number, (i, (w, line)) in enumerate(walls.items()):
        for side, (pid, end) in enumerate(zip((w.start, w.end), ends[i])):
            joint = int(pid)
            if end is None or (number, side) in carries_on or (end.host is None and end.rise == 0.0):
                cuts[i].append((float(side), joint))          # walls that carry on meet at the section point
                continue
            clear = float(end.clear)
            if end.host is None:
                sign = 1.0 if side == 0 else -1.0
                at = float(side)
                places[joint] = (np.asarray(section.points[pid], dtype=np.float64) + sign * clear * line.tangent(at)
                                 + end.rise * line.normal(at))
            else:
                host, under = walls[end.host]
                foot = 0.0 if host.start == pid else 1.0
                near = np.ptp(laminates_of[end.host][int(foot)].interfaces) if straining else 1e-9 * line.length
                if abs(end.lean) > near:
                    foot += (1.0 - 2.0 * foot) * float(end.lean) / under.length
                    key = (end.host, round(foot, 9))
                    if key not in feet:
                        feet[key] = joint = max(places) + 1
                        places[joint] = under.at(foot)
                        cuts[end.host].append((foot, joint))
                    joint = feet[key]
                n_y, n_z = under.normal(foot)
                grips[joint] = ((float(n_y), float(n_z)), max(float(end.grip), grips.get(joint, ((0.0, 0.0), 0.0))[1]))
            cuts[i].append((side + (1.0 - 2.0 * side) * clear / line.length, joint))
    return {i: sorted(c) for i, c in cuts.items()}, places, grips


def _end_laminates(section, laminates: Mapping[int, Any], ramps: Mapping[int, Any]) -> List[Tuple[Any, Any]]:
    """The laminates at the two ends of each wall."""
    unknown = sorted(set(ramps) - {w.wall_id for w in section.walls})
    if unknown:
        raise ValueError(f"ramps given for walls {unknown} that the section does not have")
    out = []
    for w in section.walls:
        lam = laminates[w.laminate_id]
        far = ramps.get(w.wall_id, lam)
        if [(p.material, ply_angle_rad(p)) for p in lam.lcm_plies] != [(p.material, ply_angle_rad(p)) for p in far.lcm_plies]:
            raise ValueError(f"wall {w.wall_id}: the laminate at the end of a ramp needs the plies of laminate "
                             f"{w.laminate_id}, in the same order and at the same angles; only thicknesses and the offset may differ")
        out.append((lam, far))
    return out


def _between_laminates(a, b, u: float):
    """The laminate a fraction ``u`` of the way from ``a`` to ``b``."""
    from anisotropic_section_model.thin_walled import WallLaminate

    plies = [type(p)(p.material, (1.0 - u) * p.thickness + u * q.thickness, p.angle, name=p.name) for p, q in zip(a.lcm_plies, b.lcm_plies)]
    return WallLaminate(plies, a.shear_correction, (1.0 - u) * a.offset + u * b.offset)


def _material(ply, materials: Optional[Mapping[object, SolidMaterial]]) -> AnySolidMaterial:
    given = material_lookup(materials, ply.material)
    return material_from_card(ply.material) if given is None else given


@dataclass
class WallMesh(WallThickening):
    """Shear-deformable walls for ``SolidSectionAnalysis`` (build with ``from_thin_walled``).

    Rows ``2 j`` and ``2 j + 1`` of ``nodes`` are wall node ``j``: its position and its
    director: the unit wall normal ``n = x cross s``, or ``n`` tilted along the wall where it runs
    smoothly on into the next wall (``SMOOTH``). The part of a director along ``n`` is always 1.
    An element is one ply over one wall element; its natural coordinates run along the wall
    (``xi``) and up through the ply (``eta``).

    Attributes
    ----------
    heights : list of (float, float)
        The ply's lower and upper face above the reference line at the middle of the element, per element.
    slopes : list of (float, float)
        How much higher they are at the element's end than at its middle, where the laminate changes
        along the wall (``ramps``). Empty if none does.
    joints : ndarray of int
        Per wall node, the section point it stands at when walls meet there, or -1.
    shear_scale : dict
        ``{laminate_id: (2, 2)}``: the factor on the plies' transverse shear strains, from the first station
        that has the laminate.
    corner_laws : dict
        ``{section point: CornerLaw}``: the corners whose angle changes as the walls strain
        (``solid.wall_corner``). The others are rigid.
    joint_laws : dict
        ``{section point: JointLaw}``: the same for joints of three or more walls.

    Notes
    -----
    So far it gives the 6 x 6, mass, restrained warping, stresses, thermal response, loads
    along the beam, static spectrum and mode bases of straight, curved, twisted and tapered
    sections. Other outputs raise
    ``NotImplementedError``. The ply stresses in the wall's plane are those of laminate theory.
    The transverse shears have the right resultant but not the right shape through the wall,
    and ``strain`` leaves out the thickness change.
    """

    # ------------------------------------------------------------------ builder
    @classmethod
    def from_thin_walled(cls, section, laminates: Mapping[int, Any],  # type: ignore[override]
                         elements_along: int = 1, order: int = 4, materials: Optional[Mapping[object, SolidMaterial]] = None,
                         corners: str = "rigid", junctions: str = "points",
                         curves: Optional[Mapping[int, npt.ArrayLike]] = None,
                         ramps: Optional[Mapping[int, Any]] = None) -> "WallMesh":
        """The walls of a ``thin_walled.MidlineGeometry`` with ``WallLaminate`` s, each wall
        ``elements_along`` elements of the given ``order``. Ply materials become
        ``SolidMaterial.from_ply`` unless ``materials`` maps a ply's material to one.

        A wall that is one quadratic element between two corners (``order=2``,
        ``elements_along=1``, no smooth neighbour) locks when the section changes shape, and a
        ``UserWarning`` names such walls: use ``order >= 3``, the default's 4 included, or two or
        more elements per wall (R2 section 3.12).

        ``curves`` gives the walls that are curved: ``{wall id: points}``, one or more points
        ``(y, z)`` on the wall's reference line between its section points, in order from
        its start. The wall follows the cubic spline through them, with elements as curved (R2 section 3.14).

        ``ramps`` gives the walls whose thickness changes along them: ``{wall id: WallLaminate at
        the wall's end}``, with the plies of the wall's own laminate, which stands at its start, in other
        thicknesses. Each ply's faces run straight from one to the other (R2 section 3.18).

        Two walls that turn by less than 30 degrees where they meet are one smooth wall.
        ``corners="rigid"`` keeps the angle between the others.
        ``corners="straining"`` lets a corner of two walls change it as the plies strain along
        and through the walls (R2 section 3.13): each different corner is solved once as a small
        2D section. That section has the corner
        ``SectionMesh.from_thin_walled`` gives walls drawn this way: mitred if one wall ends and
        the other starts there with the same ply thicknesses, else one standing on the other.
        A point where three walls meet, two of them nearly in line, takes its law from a small
        2D section too (R2 section 3.17). Other joints stay rigid, and a ``UserWarning`` names them. A wall's
        last element before such a corner or joint is cut in two, 2.5 thicknesses from it, where it is twice as long
        or longer. Smooth walls bend by the same
        effect where they are curved (R2 section 3.14).

        ``junctions="points"`` runs every wall to its section points. ``"faces"`` ends a wall
        at the face of the wall it stands on, and two walls at a corner where their mid-planes
        meet (``thin_walled.junctions``, R2 section 3.11). A wall's end then hangs from the normal of
        the wall it stands on, which shears, so the foot slips as far as that wall lets it."""
        if junctions not in ("points", "faces"):
            raise ValueError(f"junctions must be 'points' or 'faces', got {junctions!r}")
        if corners not in ("rigid", "straining"):
            raise ValueError(f"corners must be 'rigid' or 'straining', got {corners!r}")
        if elements_along < 1 or order < 2:
            raise ValueError("elements_along must be at least 1 and order at least 2")
        missing = sorted({w.laminate_id for w in section.walls} - set(laminates))
        if missing:
            raise ValueError(f"no laminate given for laminate ids {missing}")
        line, _ = _line(order)
        count: Dict[int, int] = {}
        for w in section.walls:
            for pid in (w.start, w.end):
                count[pid] = count.get(pid, 0) + 1
        curves = dict(curves or {})
        unknown = sorted(set(curves) - {w.wall_id for w in section.walls})
        if unknown:
            raise ValueError(f"curves given for walls {unknown} that the section does not have")
        lines = [WallLine(section.points[w.start], section.points[w.end], curves.get(w.wall_id)) for w in section.walls]
        ends = _end_laminates(section, laminates, ramps or {})
        smooth = _smooth_pairs(section, ends, lines)
        if order == 2 and elements_along == 1:
            _warn_of_locking_walls(section, smooth, count)
        cuts, places, grips = _wall_cuts(section, ends, lines, smooth, corners == "straining") if junctions == "faces" else ({}, {}, {})
        runs_on = {end for pair in smooth for end in pair}
        thick: Dict[int, float] = {}                          # the thickest wall at each joint
        for w, pair in zip(section.walls, ends):
            for pid, lam in zip((w.start, w.end), pair):
                if count[pid] > 1:
                    thick[pid] = max(thick.get(pid, 0.0), float(np.ptp(lam.interfaces)))
        nodes: List[Array] = []
        joints: List[int] = []
        offsets: List[Array] = []
        spans: List[Tuple[int, float]] = []
        out: Dict[str, List[Any]] = {k: [] for k in ("elements", "ids", "theta", "alpha", "plies", "heights", "stations", "curved", "slopes")}
        ids: Dict[object, int] = {}
        mats: Dict[int, Any] = {}
        station = 0
        for number, (wall, w, (lam, far)) in enumerate(zip(lines, section.walls, ends)):
            # the wall's own part, cut where another wall stands on it: (fraction, joint) of each cut
            at = cuts.get(w.wall_id, [(0.0, w.start), (1.0, w.end)])
            shares = [np.linspace(0.0, 1.0, elements_along + 1)] * (len(at) - 1)
            if corners == "straining":
                sharp = [thick.get(p, 0.0) if 0 < i < len(at) - 1 or (number, int(i > 0)) not in runs_on else 0.0 for i, (_, p) in enumerate(at)]
                shares = [_cut_near(x, (b[0] - a[0]) * wall.length, ends) for x, a, b, ends in zip(shares, at, at[1:], zip(sharp, sharp[1:]))]
            # each part has its own nodes, so that the wall can bend sharply under a foot
            starts: List[int] = []                            # the first node of each element
            for piece, j in ((piece, j) for piece, x in enumerate(shares) for j in range((len(x) - 1) * order + 1)):
                within, k = divmod(j, order)
                cut, last = shares[piece], (len(shares[piece]) - 1) * order
                part = cut[within] + 0.5 * (1.0 + line[k]) * (cut[within + 1] - cut[within]) if j < last else 1.0
                if k == 0 and j < last:
                    starts.append(len(joints))
                u = at[piece][0] + part * (at[piece + 1][0] - at[piece][0])
                nodes += [wall.at(u), wall.normal(u)]
                spans.append((number, float(u)))
                end = at[piece + 1][1] if j == last else at[piece][1] if j == 0 else -1
                joints.append(end if end >= 0 and count.get(end, 2) > 1 else -1)
                away = nodes[-2] - places[end] if joints[-1] in places else np.zeros(2)
                offsets.append(away if np.linalg.norm(away) > 1e-12 * wall.length else np.zeros(2))
            for start in starts:
                u, v = (spans[start + k][1] for k in (0, order))
                z = lam.interfaces if far is lam else _between_laminates(lam, far, 0.5 * (u + v)).interfaces
                rise = np.zeros_like(z) if far is lam else 0.5 * (v - u) * (far.interfaces - lam.interfaces)
                t = nodes[2 * (start + order)] - nodes[2 * start]
                conn = 2 * (start + np.repeat(np.arange(order + 1), 2)) + np.tile([0, 1], order + 1)
                for k, ply in enumerate(lam.lcm_plies):
                    if ply.material not in ids:
                        ids[ply.material] = len(ids) + 1
                        mats[ids[ply.material]] = _material(ply, materials)
                    out["elements"].append(conn)
                    out["ids"].append(ids[ply.material])
                    out["theta"].append(float(np.degrees(ply_angle_rad(ply))))
                    out["alpha"].append(float(np.degrees(np.arctan2(t[1], t[0]))))
                    out["plies"].append((int(w.laminate_id), k))
                    out["heights"].append((float(z[k]), float(z[k + 1])))
                    out["slopes"].append((float(rise[k]), float(rise[k + 1])))
                    out["stations"].append(station)
                    out["curved"].append(wall.curve is not None)
                station += 1
        mesh = cls(np.array(nodes), out["elements"], ["wall"] * len(out["elements"]), out["ids"], out["theta"],
                   out["alpha"], mats, section_id=getattr(section, "section_id", None), plies=out["plies"],
                   stations=out["stations"], heights=out["heights"], slopes=out["slopes"] if ramps else [],
                   joints=np.array(joints, dtype=np.int64), spans=spans,
                   walls=[(int(w.start), int(w.end), int(w.laminate_id)) for w in section.walls],
                   offsets=np.array(offsets), grips=grips, curved=out["curved"], thickens=corners == "straining",
                   ends=ends)
        if mesh.n_parts() > 1:
            raise ValueError(f"section {mesh.section_id}: its walls are not joined into one piece")
        mesh._find_shear_scales()
        if corners == "straining":
            mesh._find_joint_laws()
            mesh._corner_laws({_point(section, a) for a, _ in smooth})
        if corners == "rigid":                                # else the joints pass the moment on, or say that they do not
            _warn_of_webs_beside_their_line(mesh, section, smooth, lines, count, junctions == "faces")
        mesh.made_from = (section, dict(laminates), {"elements_along": elements_along, "order": order, "materials": materials,
                                                     "junctions": junctions, "corners": corners, "curves": curves, "ramps": ramps})
        mesh.smooth = [pair for pair in smooth if _point(section, pair[0]) not in mesh.joint_laws]
        mesh._tilt(_tilts(mesh.smooth, lines))
        return mesh

    def with_ply_change(self, param, step: float) -> "WallMesh":
        """The mesh with the ply angle or tilt [degrees] or thickness [m] ``param`` (``LayupParameter``,
        ``TiltParameter``) changed by ``step``, built anew from the walls it was made from: its faces, corners and wall
        ends follow. A thickness holds the laminate's offset, or the face that its ``fixed_surface`` names."""
        if self.made_from is None or self.plies is None:
            raise ValueError(f"section {self.section_id}: a layup derivative needs a mesh from WallMesh.from_thin_walled")
        section, laminates, options = self.made_from
        shift = [step if t == (param.laminate_id, param.ply) else 0.0 for t in self.plies]
        theta, tilt, out = self.theta, self.tilt, self
        if param.kind == "tilt":
            tilt = [self.tilt_of(e) + s for e, s in enumerate(shift)]
        else:
            def changed(lam):
                return lam.with_ply_change(param.ply, param.kind, step, param.fixed_surface)

            walls = {w.wall_id for w in section.walls if w.laminate_id == param.laminate_id}
            ramps = {w: changed(far) if w in walls else far for w, far in (options["ramps"] or {}).items()}
            out = type(self).from_thin_walled(section, {**laminates, param.laminate_id: changed(laminates[param.laminate_id])},
                                              **{**options, "ramps": ramps or None})
            if param.kind == "angle":
                theta = [t + s for t, s in zip(self.theta, shift)]
        # what was set on the mesh after it was made: tilts, turned plies, other materials
        return out._with(theta=theta, tilt=tilt, materials=self.materials, material_ids=self.material_ids)
