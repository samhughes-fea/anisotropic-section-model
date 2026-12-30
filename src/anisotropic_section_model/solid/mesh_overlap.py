"""Material that a section mesh holds twice, because two walls' strips lie inside each other.

``SectionMesh.from_thin_walled`` meshes each wall on its own. Its joints keep the strips out of
each other where they can, but nothing in them sees walls that come closer than their thickness
elsewhere, such as two thick skins behind a sharp edge. A mesh with such an overlap solves, and
its stiffness and mass are too high, so the area is measured here (D6 SM-049).
"""
from __future__ import annotations

import warnings
from typing import Dict, Mapping, Sequence, Tuple

import numpy as np

#: overlaps thinner than this share of the smaller element's size are round-off of touching faces
_TOUCH = 1e-7


def _axes(quads: np.ndarray) -> np.ndarray:
    """The unit normals ``(n, 4, 2)`` of the edges of ``quads`` ``(n, 4, 2)``."""
    d = np.roll(quads, -1, axis=1) - quads
    length = np.linalg.norm(d, axis=2, keepdims=True)
    return np.stack([d[..., 1], -d[..., 0]], axis=2) / np.where(length > 0.0, length, 1.0)


def _apart(a: np.ndarray, b: np.ndarray, tolerance: np.ndarray) -> np.ndarray:
    """Whether an edge of ``a`` parts the convex quadrilaterals ``a[k]`` and ``b[k]``."""
    normal = _axes(a)
    pa, pb = (np.einsum("kei,kci->kec", normal, q) for q in (a, b))
    gap = np.maximum(pb.min(axis=2) - pa.max(axis=2), pa.min(axis=2) - pb.max(axis=2))
    return gap.max(axis=1) > -tolerance


def _common_area(a: np.ndarray, b: np.ndarray) -> float:
    """The area that two convex polygons, both counter-clockwise, have in common."""
    out = [p for p in a]
    for p, q in zip(b, np.roll(b, -1, axis=0)):
        d = q - p
        side = [float(d[0] * (x[1] - p[1]) - d[1] * (x[0] - p[0])) for x in out]
        kept = []
        for k, (x, s) in enumerate(zip(out, side)):
            y, r = out[(k + 1) % len(out)], side[(k + 1) % len(out)]
            if s >= 0.0:
                kept.append(x)
            if (s > 0.0 > r) or (s < 0.0 < r):
                kept.append(x + s / (s - r) * (y - x))
        out = kept
        if len(out) < 3:
            return 0.0
    y, z = np.array(out).T
    return float(0.5 * np.sum(y * np.roll(z, -1) - z * np.roll(y, -1)))


def _areas(quads: np.ndarray) -> np.ndarray:
    y, z = quads[..., 0], quads[..., 1]
    return 0.5 * np.sum(y * np.roll(z, -1, axis=1) - z * np.roll(y, -1, axis=1), axis=1)


def corner_quads(nodes: np.ndarray, elements: Sequence[np.ndarray], ids: Sequence[int]) -> np.ndarray:
    """The corners ``(n, 4, 2)`` of the four-sided elements ``ids``."""
    return nodes[np.array([elements[e][:4] for e in ids])]


def turned_strips(nodes, elements, strips: Mapping[int, Sequence[int]]) -> list:
    """The walls with an element that is turned inside out."""
    return [w for w, ids in strips.items() if len(ids) and _areas(corner_quads(nodes, elements, ids)).min() <= 0.0]


def _bands(quads: np.ndarray, rows: int) -> np.ndarray:
    """The strip ``quads`` (column by column, ``rows`` to each) with every straight row as one quadrilateral."""
    grid = quads.reshape(-1, rows, 4, 2)
    # corners 0 and 3 of an element lie on the edge towards the wall's start, 1 and 2 on the other
    whole = np.stack([grid[0, :, 0], grid[-1, :, 1], grid[-1, :, 2], grid[0, :, 3]], axis=1)
    corners = grid.transpose(1, 0, 2, 3).reshape(rows, -1, 1, 2)        # of each row, against its band's two long edges
    long = np.stack([whole[:, [0, 1]], whole[:, [3, 2]]], axis=1)[:, None]
    along = long[..., 1, :] - long[..., 0, :]
    d = corners - long[..., 0, :]
    off = np.abs(along[..., 0] * d[..., 1] - along[..., 1] * d[..., 0]) / np.linalg.norm(along, axis=-1)
    thick = np.sqrt(_areas(quads).min())
    straight = bool(np.all(off.min(axis=2) <= 1e-9 * thick)) and bool(np.all(_areas(whole) > 0.0))
    return whole if straight else quads


def strip_overlaps(nodes, elements, strips: Mapping[int, Sequence[int]], rows: Mapping[int, int]
                   ) -> Tuple[Dict[Tuple[int, int], float], float]:
    """``({(wall, wall): area they have in common}, area of all the walls)``; ``rows`` is how many rows each strip has."""
    quads = {w: _bands(corner_quads(nodes, elements, ids), rows[w]) for w, ids in strips.items() if len(ids)}
    total = float(sum(_areas(q).sum() for q in quads.values()))
    walls = list(quads)
    low, high = (np.array([f(f(quads[w], axis=0), axis=0) for w in walls]) for f in (np.min, np.max))
    out: Dict[Tuple[int, int], float] = {}
    for i, wall in enumerate(walls):
        close = np.all((low[i + 1:] < high[i]) & (high[i + 1:] > low[i]), axis=1)
        a = quads[wall]
        a0, a1 = a.min(axis=1), a.max(axis=1)
        for j in range(i + 1, len(walls)):
            if not close[j - i - 1]:
                continue
            mine = np.flatnonzero(np.all((a0 < high[j]) & (a1 > low[j]), axis=1))
            b = quads[walls[j]]
            b0, b1 = b.min(axis=1), b.max(axis=1)
            other = np.flatnonzero(np.all((b0 < high[i]) & (b1 > low[i]), axis=1))
            meet = np.all((a0[mine][:, None] < b1[other][None]) & (a1[mine][:, None] > b0[other][None]), axis=2)
            p, q = np.nonzero(meet)
            if not len(p):
                continue
            pa, pb = a[mine[p]], b[other[q]]
            size = np.sqrt(np.minimum(_areas(pa), _areas(pb)))
            inside = ~(_apart(pa, pb, _TOUCH * size) | _apart(pb, pa, _TOUCH * size))
            area = sum(_common_area(x, y) for x, y in zip(pa[inside], pb[inside]))
            if area > 0.0:
                out[(wall, walls[j])] = area
    return out, total


#: share of the section's area that walls which do not meet may have in common before a mesh warns, and before it is refused
WARN_SHARE, STOP_SHARE = 1e-3, 1e-2


def check_strips(section, nodes, elements, strips: Mapping[int, Sequence[int]], rows: Mapping[int, int], junctions: str,
                 accept: bool = False) -> None:
    """Stop at a wall that is turned inside out, and warn of walls that lie inside each other away from their joints.

    Walls that meet at a point are left to the joints' own rules and warning. A section with
    ``STOP_SHARE`` of its area twice or more is refused, unless ``accept``.
    """
    turned = turned_strips(nodes, elements, strips)
    if turned:
        raise ValueError(f"the walls {_shown(turned)} are cut back past their own other end, so their elements are inverted or degenerate: they are "
                         "too short for the walls' thickness at a joint near them. Draw longer walls there"
                         + (', or use junctions="auto", which mitres corners' if junctions == "butt" else ""))
    ends = {w.wall_id: {w.start, w.end} for w in section.walls}
    common, total = strip_overlaps(nodes, elements, strips, rows)
    common = {(a, b): area for (a, b), area in common.items() if not ends[a] & ends[b]}
    share = sum(common.values()) / total
    if share < WARN_SHARE:
        return
    worst = [f"{a} and {b}" for a, b in sorted(common, key=lambda pair: -common[pair])]
    said = f"walls lie inside each other away from their joints ({_shown(worst, 4)}): {100 * share:.2g} % of the section's area is there twice"
    advice = ("The walls are closer together than they are thick: move their lines or their laminates' offsets apart, or give one wall the "
              "plies of both where they touch" + ('. Behind a sharp edge junctions="auto" keeps the skins apart, by mitring the edge' if junctions == "butt" else ""))
    if share >= STOP_SHARE and not accept:
        raise ValueError(f"{said}. {advice}. accept_overlap=True builds the mesh all the same (D6 SM-049)")
    warnings.warn(f"{said}. Its mass and axial stiffness are too high by about that share, and other stiffnesses can be off by more. "
                  f"{advice} (D6 SM-049)", UserWarning, stacklevel=3)


def _shown(names: Sequence, most: int = 8) -> str:
    return ", ".join(map(str, names[:most])) + (f" and {len(names) - most} more" if len(names) > most else "")
