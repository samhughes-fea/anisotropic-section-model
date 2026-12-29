# anisotropic_section_model/thin_walled/matched_walls.py
"""The same walls on neighbouring cuts of a blade.

A GBT section that changes shape along the beam (``thin_walled.gbt_taper``, R5 section 3.12)
compares each wall with itself at stations before and after its own, so the sections need the
same points and walls. Cuts of a blade do not have them: each has its own segments, a cap edge
moves past a segment, a web starts. ``matched_sections`` keeps the middle cut's walls and reads
every other cut on them.

**Outline.** The outline is the walk along the outer face of the walls, in the direction the
walls run (their normal points out). The other walls are webs, each a chain between two points
of the outline.

**Pairing.** A point of the middle outline is paired with the point at the same fraction of
arc between two marks. The marks are the web feet, paired by the web's name, and the sharp
corners (a turn over ``CORNER`` degrees), each paired with the nearest corner or, on a rounded
outline, the nearest point; and the points where the layers of the skin change (a cap's edge),
paired where the same change happens once on both, close by. A corner or edge that would break
the order round the outline is no mark. Any smooth pairing gives the same section: sliding a
wall's points along the wall is part of the wall's own motion.

**Laminates.** The middle section keeps its laminates wall by wall. Another cut gives each wall
the laminate it has at the wall's middle. A web that a cut lacks is drawn between the paired
feet with the middle's laminate, and one the middle lacks is left out, so a web ends where the
sections' own walls say so and not within an element.
"""

from __future__ import annotations

from typing import Dict, List, NamedTuple, Optional, Sequence, Tuple

import numpy as np

from anisotropic_section_model.thin_walled.from_geometry import GeometrySection
from anisotropic_section_model.thin_walled.skin_contact import TouchingSkins
from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineGeometry, MidlineWall

#: a turn of the outline sharper than this (degrees) is a corner
CORNER = 30.0
#: a corner is paired with another cut's corner within this fraction of the outline, else with the nearest point
CORNER_REACH = 0.1
#: an edge of the layers is paired when it moves less than this fraction of the outline; one that jumps is another edge
EDGE_REACH = 0.02
#: a corner or layer edge is left out where a piece beside it would shrink to less than this of its share
SHRINK = 0.1


class _Chain(NamedTuple):
    """Walls end to end: their points (n + 1, 2), arc length at each, and wall ids (n,)."""

    points: np.ndarray
    arc: np.ndarray
    walls: List[int]

    def at(self, s) -> np.ndarray:
        s = np.asarray(s, dtype=float)
        return np.stack([np.interp(s, self.arc, self.points[:, c]) for c in (0, 1)], axis=-1)

    def wall_at(self, s: float) -> int:
        return self.walls[int(np.clip(np.searchsorted(self.arc, s, side="right") - 1, 0, len(self.walls) - 1))]


def _chain(section: MidlineGeometry, nodes: Sequence[int], walls: Sequence[int]) -> _Chain:
    p = np.array([section.points[n] for n in nodes], dtype=float)
    return _Chain(p, np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))], list(walls))


class _Outline(NamedTuple):
    skin: _Chain                             # closed: the last point is the first
    webs: Dict[str, _Chain]                  # by name, from its first foot to its second
    feet: Dict[str, Tuple[float, float]]     # arc length of each web's feet on the outline
    edges: Dict[Tuple[Tuple[str, ...], Tuple[str, ...]], float]  # layers before and after -> arc length


def _outline(g: GeometrySection) -> _Outline:
    """The outline and the webs of ``g`` (module notes)."""
    section = g.section
    at: Dict[int, List[Tuple[int, int]]] = {}
    for w in section.walls:
        at.setdefault(w.start, []).append((w.end, w.wall_id))
        at.setdefault(w.end, []).append((w.start, w.wall_id))
    P = {n: np.asarray(section.points[n], dtype=float) for n in at}
    loose = sorted(n for n, to in at.items() if len(to) < 2)
    if loose:
        raise ValueError(f"section at z = {g.z:g}: points {loose} end a wall that joins no other; the walls of "
                         "neighbouring cuts are matched on closed outlines")

    def angle(a: int, b: int) -> float:
        d = P[b] - P[a]
        return float(np.arctan2(d[1], d[0]))

    # walk the outer face anticlockwise from the lowest point: always the first wall anticlockwise of the way back
    first = min(P, key=lambda n: (P[n][1], P[n][0]))
    nodes, back = [first], -0.5 * np.pi
    ids: List[int] = []
    while True:
        here = nodes[-1]
        came = ids[-1] if ids else None
        nxt, wid = min((q for q in at[here] if q[1] != came),
                       key=lambda q: (angle(here, q[0]) - back) % (2.0 * np.pi) or 2.0 * np.pi)
        nodes.append(nxt)
        ids.append(wid)
        if nxt == first:
            break
        if len(ids) > len(section.walls):
            raise ValueError(f"section at z = {g.z:g}: its walls have no single closed outline")
        back = angle(nxt, here)
    by_id = {w.wall_id: w for w in section.walls}
    along = {by_id[i].start == n for i, n in zip(ids, nodes)}
    if len(along) != 1:
        raise ValueError(f"section at z = {g.z:g}: the walls of its outline do not all run the same way round")
    if not along.pop():
        nodes, ids = nodes[::-1], ids[::-1]
    skin = _chain(section, nodes, ids)

    where = {n: float(s) for n, s in zip(nodes, skin.arc[:-1])}
    left = {w.start: w for w in section.walls if w.wall_id not in set(ids)}
    if len(left) != len(section.walls) - len(ids):
        raise ValueError(f"section at z = {g.z:g}: two webs leave from one point")
    ends = {w.end for w in left.values()}
    webs, feet = {}, {}
    n_webs = 0
    for start in [n for n in left if n in where or n not in ends]:
        chain, names = [start], []
        while chain[-1] in left and (len(chain) == 1 or chain[-1] not in where):
            w = left[chain[-1]]
            chain.append(w.end)
            names.append(w.wall_id)
        name = g.wall_names[names[0]]
        n_webs += len(names)
        if start not in where or chain[-1] not in where:
            raise ValueError(f"section at z = {g.z:g}: web '{name}' does not run from outline to outline")
        if name in webs:
            raise ValueError(f"section at z = {g.z:g}: two webs are named '{name}'")
        webs[name] = _chain(section, chain, names)
        feet[name] = (where[start], where[chain[-1]])
    if n_webs != len(left):
        raise ValueError(f"section at z = {g.z:g}: its webs meet away from the outline")
    edges: Dict[Tuple[Tuple[str, ...], Tuple[str, ...]], float] = {}
    twice = set()
    for k, wall in enumerate(skin.walls):
        change = (g.wall_layers[skin.walls[k - 1]], g.wall_layers[wall])
        if change[0] != change[1]:
            if change in edges:
                twice.add(change)
            edges[change] = float(skin.arc[k])
    return _Outline(skin, webs, feet, {c: s for c, s in edges.items() if c not in twice})


def _corners(skin: _Chain) -> np.ndarray:
    """Arc length of the outline's corners."""
    d = np.diff(skin.points, axis=0)
    turn = np.arctan2(d[:, 1], d[:, 0])
    turn = (turn - np.roll(turn, 1) + np.pi) % (2.0 * np.pi) - np.pi
    return skin.arc[:-1][np.abs(turn) > np.radians(CORNER)]


def _nearest(skin: _Chain, p: np.ndarray) -> float:
    """Arc length of the outline's point nearest ``p``."""
    a, d = skin.points[:-1], np.diff(skin.points, axis=0)
    t = np.clip(((p - a) * d).sum(axis=1) / (d * d).sum(axis=1), 0.0, 1.0)
    k = int(np.argmin(np.linalg.norm(a + t[:, None] * d - p, axis=1)))
    return float(skin.arc[k] + t[k] * (skin.arc[k + 1] - skin.arc[k]))


def _in_order(marks: Sequence[Tuple[float, float]], length: float, reach: float, least: float = 0.0) -> bool:
    """Whether the pairs ``(middle, other)`` come in one order round both outlines (``length`` and ``reach``
    long).

    Two pairs alone come in one order whichever way they are read, so no piece between neighbouring pairs may
    differ by half an outline; and none may shrink below ``least`` times its share of the outline."""
    if len(marks) < 2:
        return True
    a, b = np.array(sorted(marks)).T
    da = np.diff(np.r_[a, a[0] + length]) / length
    db = np.mod(np.diff(np.r_[b, b[0]]), reach) / reach
    return bool(np.all(da > 0.0) and np.all(db > least * da) and np.all(np.abs(db - da) < 0.5)
                and abs(db.sum() - 1.0) < 1e-6)


def _pair(mid: _Outline, other: _Outline, s: np.ndarray) -> np.ndarray:
    """Arc lengths on ``other``'s outline paired with ``s`` on the middle one's (module notes)."""
    length, reach = float(mid.skin.arc[-1]), float(other.skin.arc[-1])
    marks = [(a, b) for name in mid.feet if name in other.feet for a, b in zip(mid.feet[name], other.feet[name])]
    if not _in_order(marks, length, reach):
        raise ValueError("the web feet of two neighbouring cuts do not come in the same order round the outline: "
                         "take shorter steps between the cuts")
    corners = _corners(other.skin)
    near = []
    for c in _corners(mid.skin):
        p = mid.skin.at(c)
        gap = np.linalg.norm(other.skin.at(corners) - p, axis=1) if corners.size else np.array([np.inf])
        k = int(np.argmin(gap))
        near.append((float(gap[k]), float(c),
                     float(corners[k]) if gap[k] < CORNER_REACH * length else _nearest(other.skin, p)))
    pairs = [(c, d) for _, c, d in sorted(near)]
    for change, c in mid.edges.items():
        if change in other.edges:
            d = other.edges[change]
            moved = (d - _nearest(other.skin, mid.skin.at(c)) + 0.5 * reach) % reach - 0.5 * reach
            if abs(moved) < EDGE_REACH * reach:
                pairs.append((c, d))
    for pair in pairs:
        if pair not in marks and _in_order([*marks, pair], length, reach, SHRINK):
            marks.append(pair)
    if not marks:
        marks.append((0.0, _nearest(other.skin, mid.skin.at(0.0))))
    marks = sorted(marks)
    a = np.array([m[0] for m in marks])
    b = np.array([m[1] for m in marks])
    b = b[0] + np.mod(b - b[0], reach)            # once round the other outline from the first mark
    t = np.mod(np.asarray(s, dtype=float) - a[0], length)
    return np.mod(np.interp(t, np.r_[a - a[0], length], np.r_[b, b[0] + reach]), reach)


def _breaks(chain: _Chain, laminate_of: Dict[int, int], marks: Sequence[float], size: Optional[float]) -> np.ndarray:
    """Arc lengths of the wall ends: the chain's own, or walls near ``size`` long that end at every
    mark and change of laminate."""
    if size is None:
        return chain.arc
    ids = [laminate_of[w] for w in chain.walls]
    changes = [chain.arc[k] for k in range(1, len(ids)) if ids[k] != ids[k - 1]]
    ends = np.unique(np.array([chain.arc[0], chain.arc[-1], *marks, *changes], dtype=float))
    parts = [np.linspace(a, b, max(1, int(round((b - a) / size))) + 1)[1:] for a, b in zip(ends, ends[1:])]
    return np.concatenate([ends[:1], *parts])


def matched_sections(sections: Sequence[GeometrySection], n_around: Optional[int] = None) -> List[GeometrySection]:
    """The cuts ``sections`` along the beam, all on the walls of the middle one.

    Parameters
    ----------
    sections : list
        An odd number of neighbouring cuts (each a ``GeometrySection``) in order along the beam,
        closed outlines with or without webs (``thin_walled_from_cut``), in the same fixed axes.
    n_around : int, optional
        Draw the middle outline again with about this many straight walls, ending at every web
        foot, corner and change of laminate. By default it keeps the cut's own walls, which can
        be hundreds; a GBT section's cost grows with their square.

    Returns
    -------
    list
        One ``GeometrySection`` per cut, in the same order, with equal point and wall numbers.
        Their ``section`` and ``laminates`` make the analyses ``SectionAnalysis.from_thin_walled(gbt_neighbours=)`` takes.

    Raises
    ------
    ValueError
        An outline that is not closed, webs that meet away from it, or web feet that change places
        between two cuts.
    """
    if len(sections) % 2 != 1:
        raise ValueError(f"give an odd number of cuts, the middle one's walls are kept; got {len(sections)}")
    if n_around is not None and n_around < 3:
        raise ValueError(f"n_around must be at least 3, got {n_around}")
    middle = sections[len(sections) // 2]
    mid = _outline(middle)
    size = None if n_around is None else float(mid.skin.arc[-1]) / n_around
    laminate_of = {w.wall_id: w.laminate_id for w in middle.section.walls}
    feet = sorted({s for pair in mid.feet.values() for s in pair})
    ends = _breaks(mid.skin, laminate_of, [*feet, *_corners(mid.skin)], size)
    web_ends = {name: _breaks(c, laminate_of, (), size) for name, c in mid.webs.items()}
    foot_node = {s: int(np.argmin(np.abs(ends[:-1] - s))) + 1 for s in feet}
    return [_on_walls(g, middle, mid, ends, web_ends, foot_node) for g in sections]


def _on_walls(g: GeometrySection, middle: GeometrySection, mid: _Outline, ends: np.ndarray,
              web_ends: Dict[str, np.ndarray], foot_node: Dict[float, int]) -> GeometrySection:
    """Cut ``g`` read on the walls that end at ``ends`` and ``web_ends`` of the middle cut."""
    same = g is middle
    own = mid if same else _outline(g)
    n = len(ends) - 1
    centres = 0.5 * (ends[:-1] + ends[1:])
    s, sc = (ends[:-1], centres) if same else (_pair(mid, own, ends[:-1]), _pair(mid, own, centres))
    points: Dict[int, Tuple[float, float]] = {k + 1: (float(p[0]), float(p[1])) for k, p in enumerate(own.skin.at(s))}
    source = {w.wall_id: (g, w.laminate_id, w.wall_id) for w in g.section.walls}
    borrowed = {w.wall_id: (middle, w.laminate_id, w.wall_id) for w in middle.section.walls}
    rows = [(k + 1, (k + 1) % n + 1, source[own.skin.wall_at(float(sc[k]))]) for k in range(n)]
    for name, cuts in web_ends.items():
        web, table = (own.webs[name], source) if name in own.webs else (mid.webs[name], borrowed)
        a, b = (foot_node[f] for f in mid.feet[name])
        t = (cuts - cuts[0]) / (cuts[-1] - cuts[0])
        if name in own.webs:
            p = web.at(t * web.arc[-1])
        else:
            p = np.array(points[a]) + t[:, None] * (np.array(points[b]) - np.array(points[a]))
        nodes = [a, *range(len(points) + 1, len(points) + len(t) - 1), b]
        points.update({k: (float(q[0]), float(q[1])) for k, q in zip(nodes[1:-1], p[1:-1])})
        for k in range(len(t) - 1):
            rows.append((nodes[k], nodes[k + 1], table[web.wall_at(0.5 * float(t[k] + t[k + 1]) * float(web.arc[-1]))]))
    number: Dict[Tuple[int, int], int] = {}
    walls, laminates, stacks, names, layers = [], {}, {}, {}, {}
    for k, (start, end, (cut, lid, wid)) in enumerate(rows, start=1):
        key = (id(cut), lid)
        if key not in number:
            number[key] = len(number) + 1
            laminates[number[key]] = cut.laminates[lid]
            stacks[number[key]] = cut.stack_names.get(lid, "")
        walls.append(MidlineWall(k, start, end, number[key]))
        names[k], layers[k] = cut.wall_names[wid], cut.wall_layers[wid]
    touching = g.section.touching
    if touching is not None:
        # the same edges, at the points nearest to them, and each wall's spare from the wall it is read from
        at = np.array([points[p] for p in sorted(points)])
        near = {e: sorted(points)[int(np.argmin(np.linalg.norm(at - g.section.points[e], axis=1)))] for e in touching.points()}
        spare = {k: touching.spare[wid] for k, (_, _, (cut, _, wid)) in enumerate(rows, start=1) if cut is g and wid in touching.spare}
        bond = tuple(k for k, (_, _, (_, _, wid)) in enumerate(rows, start=1) if wid in touching.bond)
        edges = TouchingSkins(touching.edges).renumbered(near.__getitem__, int).edges
        touching = TouchingSkins(edges, spare, bond)
    section = MidlineGeometry(points, walls, laminates.keys(), section_id=g.section.section_id, touching=touching)
    return GeometrySection(section, laminates, names, layers, stacks, g.origin, g.z)
