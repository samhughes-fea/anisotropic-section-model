# anisotropic_section_model/solid/drawn_pieces.py
"""Walls drawn in short pieces, for ``SectionMesh.from_thin_walled``.

How finely a wall is drawn does not change its material. A web that stands on another wall's face
(``mesh._wall_feet``) stops short of its section point by the depth of that face, and the wall under it needs a
line of nodes at each of the web's rows. Either may reach past the piece of wall drawn at the joint. Pieces of one
laminate that run on through mitred points, each within ``CARRY_ON`` of the one before, are one wall
here: it is the whole wall that needs the room, and the points between its pieces slide along it, so that every
piece keeps a strip of its own. On a curved wall the end piece turns as its points slide, so what its foot takes is worked out
again and the points are slid again until it fits.

A slide is a choice of mesh, not of the section: along a straight wall it moves no material. The nodes'
velocities with a ply thickness hold the slid points where they are.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, List, Mapping, Tuple

import numpy as np

__all__: List[str] = []

#: two pieces within this angle [degrees] of a straight line are one wall
CARRY_ON = 30.0
#: the least part of a wall's length that must stay between the lines of its feet
ROOM = 0.2
#: the least part of a slid piece that its foot must leave. Less, and the points are slid again by what the foot takes there
LEAST = 0.01
_COS = float(np.cos(np.radians(CARRY_ON)))


def wall_runs(section, corners: Mapping[int, Tuple[int, int]]) -> List[List[Any]]:
    """The section's walls, each as the pieces it is drawn in, in order. ``corners``: ``{point: (wall
    ending, wall starting)}`` of the mitred points, where alone a wall can run on."""
    walls = {w.wall_id: w for w in section.walls}

    def along(w) -> np.ndarray:
        a, b = (np.asarray(p, dtype=float) for p in section.endpoints(w))
        return (b - a) / np.linalg.norm(b - a)

    after = {i: j for i, j in corners.values()
             if walls[i].laminate_id == walls[j].laminate_id and float(along(walls[i]) @ along(walls[j])) >= _COS}
    before = {j: i for i, j in after.items()}
    runs, seen = [], set()
    for w in section.walls:
        if w.wall_id in seen:
            continue
        first = w.wall_id
        while first in before and before[first] != w.wall_id:
            first = before[first]
        run = [first]
        while run[-1] in after and after[run[-1]] != first:
            run.append(after[run[-1]])
        seen.update(run)
        runs.append([walls[i] for i in run])
    return runs


def _folds(points: np.ndarray, rows: np.ndarray, first: np.ndarray, last: np.ndarray) -> bool:
    """Whether a run of pieces between ``points``, mitred at each other, has a piece that keeps less than ``ROOM`` of its
    length on some row: a thick stack inside a tight turn. ``first`` and ``last``: how far its ends' strips stop short, row by row."""
    d = np.diff(points, axis=0)
    length = np.linalg.norm(d, axis=1)
    d /= length[:, None]
    half = np.zeros(len(points))                 # tan(half the turn), positive to the left, at every point between pieces
    half[1:-1] = (d[:-1, 0] * d[1:, 1] - d[:-1, 1] * d[1:, 0]) / (1.0 + np.sum(d[:-1] * d[1:], axis=1))
    keeps = length[:, None] - np.outer(half[:-1] + half[1:], rows)
    keeps[0] -= first
    keeps[-1] -= last
    own = length.copy()
    own[0] -= max(float(first.max()), 0.0)
    own[-1] -= max(float(last.max()), 0.0)
    return bool(np.any(keeps < ROOM * own[:, None]))


def slid_section(section, runs: List[List[Any]], strips: Callable[[Any], Tuple[np.ndarray, np.ndarray, np.ndarray]]):
    """``(section, crowded)``: the section with the points between a wall's pieces moved along it where a piece
    has no room for the feet at the wall's ends, and the section points whose foot the whole wall has no room for.

    ``strips(wall)``: where the wall's own strip starts and stops on every row, as distances from the wall's
    start, with the feet at its ends; and the rows' offsets from the wall's line."""
    points: Dict[int, Any] = dict(section.points)
    crowded = set()
    for run in runs:
        x = np.concatenate([[0.0], np.cumsum([float(np.linalg.norm(np.subtract(*section.endpoints(w)))) for w in run])])
        (starts, _, rows), stops = strips(run[0]), strips(run[-1])[1] + x[-2]
        first, last = max(float(starts.max()), 0.0), min(float(stops.min()), float(x[-1]))
        #: which feet to give up: both of a wall drawn in one piece, and otherwise the one that reaches further
        ends = [run[0].start, run[-1].end] if len(run) == 1 else [run[0].start if first >= x[-1] - last else run[-1].end]
        if np.min(stops - starts) < ROOM * x[-1]:
            crowded.update(ends)
            continue
        if len(run) == 1:
            continue
        n, share = len(run), []
        for cut, piece, left in ((first, x[1], x), (x[-1] - last, x[-1] - x[-2], x[-1] - x[::-1])):
            tight = piece - cut < ROOM * piece
            share.append(int(np.argmax(left >= min(2.0 * cut, left[-1]))) if tight else 0)
        if not any(share):
            continue
        d = np.array([np.subtract(*section.endpoints(w)[::-1]) for w in run], dtype=float)
        d /= np.linalg.norm(d, axis=1)[:, None]
        bent = [np.any(d[:share[0]] @ d[0] < _COS), np.any(d[n - share[1]:] @ d[-1] < _COS)]
        if any(bent):                            # no one direction to stop in
            crowded.update(pid for pid, b in zip((run[0].start, run[-1].end), bent) if b)
            continue
        new = x.copy()
        if sum(share) >= n:
            if last - first < ROOM * x[-1]:
                crowded.update(ends)
                continue
            new[1:-1] = np.linspace(first, last, n + 1)[1:-1]
        else:
            new[1:share[0]] = np.linspace(first, x[share[0]], share[0] + 1)[1:-1] if share[0] else []
            if share[1]:
                new[n - share[1] + 1:n] = np.linspace(x[n - share[1]], last, share[1] + 1)[1:-1]
        at = np.array([section.points[w.start] for w in run] + [section.points[run[-1].end]], dtype=float)
        moved = np.array([p if s == was else [np.interp(s, x, at[:, 0]), np.interp(s, x, at[:, 1])]
                          for p, s, was in zip(at, new, x)])
        if _folds(moved, rows, starts, x[-1] - stops):
            crowded.update(ends)
            continue
        for w, p, s, was in zip(run[1:], moved[1:], new[1:], x[1:]):
            if s != was:
                points[w.start] = p
    if crowded or all(points[pid] is p for pid, p in section.points.items()):
        return section, crowded                  # the caller tries again without the crowded feet
    return type(section)(points, section.walls, section_id=section.section_id, touching=section.touching), crowded


def short_of_room(section, runs: List[List[Any]], cuts: Mapping[int, Tuple[np.ndarray, np.ndarray]], rows: Mapping[int, np.ndarray]) -> set:
    """The section points whose foot takes all of the piece it is on, on a section whose points were slid: that piece may
    have turned, and its foot with it. ``cuts``: how far each wall stops short of its two ends on every row; ``rows``: the
    rows' offsets from its line."""
    out = set()
    for run in runs:
        ids = [run[0].start, *(w.end for w in run)]
        d = np.diff(np.array([section.points[pid] for pid in ids], dtype=float), axis=0)
        length = np.linalg.norm(d, axis=1)
        d /= length[:, None]
        half = (d[:-1, 0] * d[1:, 1] - d[:-1, 1] * d[1:, 0]) / (1.0 + np.sum(d[:-1] * d[1:], axis=1))      # as in ``_folds``
        first, last = cuts[run[0].wall_id][0], cuts[run[-1].wall_id][1]
        for k, cut, other in ((0, first, last), (-1, last, first)):
            taken = cut + (other if len(run) == 1 else half[k] * rows[run[0].wall_id])
            if np.any(cut) and np.min(length[k] - taken) < LEAST * min(length[k], float(np.median(length))):
                out.add(ids[k])
    return out
