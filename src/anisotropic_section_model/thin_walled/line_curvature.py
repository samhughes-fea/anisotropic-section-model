"""The curvature of the curve that a section's straight walls are drawn on.

A curve drawn in straight pieces turns only at the points between them. Two walls that carry on through a joint
(``junctions.CARRY_ON``) are neighbours on one curve: on an arc of radius ``R`` two chords ``a`` and ``b`` turn by
``(a + b) / 2R`` where they meet, however long each is, so each end gives a wall ``turn / (a + b)`` of its curvature
``1 / R``. How finely the walls are drawn does not count: pieces in line are one wall, and a wall far shorter than one
beside it (a sliver that a cut left behind) is part of the point between them.

Between a curve drawn in long pieces and a true corner there is no sharp border. The part of a turn that counts as
curve falls from all of it at ``CARRY_ON`` to nothing at ``CORNER``, so that no result jumps as a section changes shape."""

from __future__ import annotations

from typing import Any, Dict, List, Tuple

import numpy as np

#: turn [rad] below which two walls are pieces of one straight wall
IN_LINE = 1e-6
#: length of a wall, or of several side by side, per length of the longer wall beside it, below which it is a point
SLIVER = 1e-3
#: turn [degree] from which two walls meet at a corner of the section, and neither is a piece of a curve
CORNER = 45.0

_End = Tuple[int, int]                   # (wall, 0 at its start or 1 at its end)


def line_curvature(section: Any) -> Dict[int, float]:
    """``{wall id: 1 / R}`` [1/m], positive where the line turns left on the way along the wall; 0 between corners."""
    from anisotropic_section_model.thin_walled.junctions import CARRY_ON, _joint_kind

    length = {w.wall_id: float(section.length(w)) for w in section.walls}
    parts: Dict[int, List[Tuple[int, float]]] = {i: [(i, 1.0)] for i in length}      # walls of a piece, and their sense in it
    link = _links(section, _joint_kind)

    def tie(a: _End, b: _End, turn: float) -> None:
        link[a], link[b] = (b, turn), (a, -turn)

    def merge() -> None:
        for p in list(parts):
            for e in (0, 1):
                while p in parts and (p, e) in link and abs(link[(p, e)][1]) < IN_LINE and link[(p, e)][0][0] != p:
                    q, eq = link.pop((p, e))[0]
                    del link[(q, eq)]
                    sense = 1.0 if e != eq else -1.0
                    parts[p] += [(i, s * sense) for i, s in parts.pop(q)]
                    length[p] += length.pop(q)
                    if (q, 1 - eq) in link:
                        far, turn = link.pop((q, 1 - eq))
                        tie((p, e), far, turn)

    def curved(turn: float) -> float:
        """The part of a turn that is a curve's."""
        return turn * min(1.0, max(0.0, (CORNER - abs(float(np.degrees(turn)))) / (CORNER - CARRY_ON)))

    merge()
    slivers: List[Tuple[int, float, int]] = []
    sunk: Dict[_End, float] = {}                                                     # length lost to the point at an end
    found = True
    while found:
        found = False
        for q in sorted(parts, key=lambda i: length[i]):
            if (q, 0) not in link or (q, 1) not in link:
                continue
            (a, first), (b, second) = link[(q, 0)], link[(q, 1)]
            gone = length[q] + sunk.get((q, 0), 0.0) + sunk.get((q, 1), 0.0)
            if len({a[0], b[0], q}) == 3 and gone < SLIVER * max(length[a[0]], length[b[0]]):
                del link[(q, 0)], link[(q, 1)]
                tie(a, b, second - first)
                sunk[a] = sunk[b] = gone
                host, sense = (a[0], 1.0 if a[1] == 1 else -1.0) if length[a[0]] > length[b[0]] else (
                    b[0], 1.0 if b[1] == 0 else -1.0)
                slivers += [(i, s * sense, host) for i, s in parts.pop(q)]
                found = True
    merge()

    out: Dict[int, float] = {}
    for p, walls in parts.items():
        ends = [(1.0 if e else -1.0) * curved(link[(p, e)][1]) / (length[p] + length[link[(p, e)][0][0]]) for e in (0, 1) if (p, e) in link]
        out.update({i: s * sum(ends) for i, s in walls})
    for i, s, host in reversed(slivers):
        out[i] = s * out[host]
    return out


def _links(section: Any, joint_kind: Any) -> Dict[_End, Tuple[_End, float]]:
    """``{end: (the end it carries on in, turn [rad] to the left on the way there)}``."""
    at: Dict[int, List[Tuple[Any, int]]] = {}
    for w in section.walls:
        at.setdefault(w.start, []).append((w, 0))
        at.setdefault(w.end, []).append((w, 1))
    link: Dict[_End, Tuple[_End, float]] = {}
    for ends in at.values():
        out = np.array([(1.0 - 2.0 * e) * section.tangent(w) for w, e in ends])
        kind = joint_kind(out)
        if kind is None:
            continue
        i, j = kind.pair
        turn = float(np.arctan2(out[j][0] * out[i][1] - out[j][1] * out[i][0], -(out[i] @ out[j])))
        if abs(turn) >= np.radians(CORNER):
            continue
        a, b = ((ends[k][0].wall_id, ends[k][1]) for k in (i, j))
        link[a], link[b] = (b, turn), (a, -turn)
    return link
