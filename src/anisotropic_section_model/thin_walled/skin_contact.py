# anisotropic_section_model/thin_walled/skin_contact.py
"""Where the two skins of a trailing edge touch: the shear flow that crosses between them.

Ahead of the trailing-edge vertex the skins come so close that their inner faces meet, before
their reference lines do. From there aft they are one piece of material, and shear flow passes
from one to the other through their thickness. Thin walls joined only at the vertex have to
carry it round by the vertex instead, which makes the section too soft in torsion and flapwise
shear and puts its shear centre too far forward (bug TW-011).

``skin_contacts`` finds the part of the skins that touch, and ``SkinContact`` says which parts
of two walls face each other there. The section analysis joins them by a shear strain and
nothing else: a line across, from one reference line to the other, that shears by::

    gamma = (w_b - w_a) / l + t . (gamma_xy, gamma_xz) + h phi + t . du/dx

(``w`` the walls' warping, ``l`` and ``t`` the line's length and direction, ``h`` its arm about
the origin, ``u`` the walls' mean movement in the section plane), which is a wall's own membrane
shear strain. Its stiffness ``k`` per area is what lets the flow cross as fast as it does in a
solid skin. A strip of thickness ``T`` whose one face is free up to a point and held from there on
passes its shear flow over as if the strip ended ``(2 ln 2 / pi) T sqrt(G_xs / G_xn)`` past that point
(the plane problem's exact solution). A thin wall on a shear foundation ``k`` passes it over in
``sqrt(G_xs T / k)``. The two are equal for ``1 / k = (2 ln 2 / pi)^2 T / G_xn``, summed over the
plies and over both skins, which act in series. Nothing is fitted. It carries no axial force, no
bending and no mass, which are the walls' already. The derivation is in
``docs/r/R1_thin_wall.md`` section 3.10.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, Any, Callable, ClassVar, Dict, List, Mapping, Sequence, Tuple, Union

import numpy as np

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.thin_walled.laminate import WallLaminate
    from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineGeometry, MidlineWall

__all__ = ["SkinContact", "TouchingSkins", "blunt_edges", "sharp_edges", "skin_contacts"]

# a trailing edge whose skins may touch: the point where they meet, or the two corners of a blunt one
Edge = Union[int, Tuple[int, int]]

#: two walls that leave their common point at less than this angle [degrees] are the two sides of
#: a trailing edge; wider, and the point is a corner of the outline
SHARPEST = 60.0
#: a point where the outline turns by more than this [degrees] is a corner, such as a blunt edge's two
CORNER = 45.0
#: how much further shear flow runs, in thicknesses, before it has crossed from a skin to the one it
#: touches: ``2 ln 2 / pi``, of a strip that slides on one half of its face and is held on the other
CROSSING = 2.0 * float(np.log(2.0)) / float(np.pi)


@dataclass(frozen=True)
class TouchingSkins:
    """The trailing edges of a section whose two skins may touch ahead of them.

    Attributes
    ----------
    edges : tuple of int or (int, int)
        Per edge its section point (id), where two walls, and no others but a bond's, close to a sharp edge.
        For a blunt edge, its two corners, between which the base's walls run.
    spare : dict int -> float
        Wall id to how much further its material would reach into the section [m] than its laminate
        does: what a skin pressed into the room it has was thinned by. The skins touch where the
        stacks as they were laid would meet. Walls not named reach as far as their laminate.
    bond : tuple of int
        Ids of the walls that run on from an edge (a trailing-edge bond), which are no skins.
    """

    edges: Tuple[Edge, ...]
    spare: Mapping[int, float] = field(default_factory=dict)
    bond: Tuple[int, ...] = ()

    #: the flow leaves a skin as if the skin ended this far past where the two start to touch, in units of
    #: ``T sqrt(G_xs / G_xn)`` (R1 (R1.19))
    crossing: ClassVar[float] = CROSSING

    @classmethod
    def at_edges(cls, points: Mapping[int, Any], walls: Sequence["MidlineWall"]) -> "TouchingSkins":
        """The edges found among ``walls``: points where two walls, and no others, close to a sharp edge, and the
        corners of blunt ones (``sharp_edges``, ``blunt_edges``)."""
        return cls((*sharp_edges(points, walls), *blunt_edges(points, walls)))

    def renumbered(self, point: Callable[[int], int], wall: Callable[[int], int]) -> "TouchingSkins":
        """The same edges with other point and wall ids."""
        edges = tuple((point(p[0]), point(p[1])) if isinstance(p, tuple) else point(p) for p in self.edges)
        return TouchingSkins(edges, {wall(k): v for k, v in self.spare.items()},
                             tuple(wall(k) for k in self.bond))

    def points(self) -> Tuple[int, ...]:
        """The ids of the section points that ``edges`` names."""
        return tuple(p for e in self.edges for p in (e if isinstance(e, tuple) else (e,)))

    def contacts(self, section: "MidlineGeometry", laminates: Mapping[int, "WallLaminate"]) -> List["SkinContact"]:
        """Where the walls of ``section`` with ``laminates`` touch."""
        walls = [w for w in section.walls if w.wall_id not in self.bond]
        found: List[SkinContact] = []
        for edge in self.edges:
            new = skin_contacts(section.points, walls, edge,
                                   lambda w, top: self.spare.get(w.wall_id, 0.0) + float(
                                       laminates[w.laminate_id].interfaces[-1] if top else -laminates[w.laminate_id].interfaces[0]),
                                   lambda w: laminates[w.laminate_id])
            known = {frozenset((c.wall_a, c.wall_b)) for c in found}     # skins that touch from one edge to the other
            found += [c for c in new if frozenset((c.wall_a, c.wall_b)) not in known]
        return found

    def share(self, section: "MidlineGeometry", laminates: Mapping[int, "WallLaminate"]) -> Dict[Edge, float]:
        """The edges whose skins touch, with how long they touch, on both sides together, over the length of all
        the walls. Without lines across, thin walls are too soft in torsion by half to three quarters of that, and
        in flapwise shear by up to one and a half times it (one-cell sections of skins alone)."""
        around = sum(section.length(w) for w in section.walls)
        out = {}
        for edge in self.edges:
            found = TouchingSkins((edge,), self.spare, self.bond).contacts(section, laminates)
            if found:
                out[edge] = sum(abs(v - u) * section.length(section.wall(k)) for c in found
                                for k, (u, v) in ((c.wall_a, c.along_a), (c.wall_b, c.along_b))) / around
        return out


@dataclass(frozen=True)
class SkinContact:
    """Parts of two walls that face each other and touch.

    Attributes
    ----------
    wall_a, wall_b : int
        The two walls' ids.
    along_a, along_b : (float, float)
        Where the part starts and ends on each wall, as fractions of its length from its start.
        The points at the same fraction of the two parts are opposite each other.
    shear : float
        Shear stress across per slip between the two reference lines [N/m^3].
    """

    wall_a: int
    wall_b: int
    along_a: Tuple[float, float]
    along_b: Tuple[float, float]
    shear: float


class _Skin:
    """One skin as a path that leaves the trailing-edge vertex, up to its first joint or free end."""

    def __init__(self, points: Mapping[int, Any], first: "MidlineWall", vertex: int, at: Mapping[int, List["MidlineWall"]],
                 other: int) -> None:
        self.walls: List["MidlineWall"] = []    # in order from the vertex
        self.forward: List[bool] = []           # whether each runs away from it
        here, k = vertex, first
        while True:
            self.walls.append(k)
            self.forward.append(k.start == here)
            here = k.end if k.start == here else k.start
            onward = [j for j in at[here] if j is not k]
            if len(onward) != 1 or here in (vertex, other):
                break
            k = onward[0]
        P = [points[vertex]]
        for k, forward in zip(self.walls, self.forward):
            P.append(points[k.end if forward else k.start])
        self.points = np.array(P)
        self.arc = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(self.points, axis=0), axis=1))])
        if here in (vertex, other):             # right round a section without webs: this skin is half of it
            n = max(1, int(np.searchsorted(self.arc, (0.5 + 1e-9) * self.arc[-1], side="right")) - 1)
            self.walls, self.forward = self.walls[:n], self.forward[:n]
            self.points, self.arc = self.points[:n + 1], self.arc[:n + 1]

    def at(self, s: float) -> np.ndarray:
        return np.array([np.interp(s, self.arc, self.points[:, i]) for i in (0, 1)])

    def index(self, s: float) -> int:
        return int(np.clip(np.searchsorted(self.arc, s, side="right") - 1, 0, len(self.walls) - 1))

    def fraction(self, i: int, s: float) -> float:
        f = float(np.clip((s - self.arc[i]) / (self.arc[i + 1] - self.arc[i]), 0.0, 1.0))
        return f if self.forward[i] else 1.0 - f

    def nearest(self, p: np.ndarray) -> float:
        a, d = self.points[:-1], np.diff(self.points, axis=0)
        t = np.clip(np.einsum("ij,ij->i", p - a, d) / np.einsum("ij,ij->i", d, d), 0.0, 1.0)
        i = int(np.argmin(np.linalg.norm(a + t[:, None] * d - p, axis=1)))
        return float(self.arc[i] + t[i] * (self.arc[i + 1] - self.arc[i]))


def _give(laminate: Any) -> float:
    """``CROSSING^2 sum t / G_xn`` [m^3/N]: the slip of one skin per shear stress across (module docstring)."""
    give = 0.0
    for p in getattr(laminate, "lcm_plies", None) or laminate.plies:
        give += CROSSING**2 * float(p.thickness) / float(p.Q_bar_s[1, 1])     # LCM's order is [sn, xn]
    return give


def _is_sharp(points: Mapping[int, Any], vertex: int, walls: Sequence["MidlineWall"]) -> bool:
    """Whether the walls that meet at ``vertex`` are two and close to a sharp edge."""
    if len(walls) != 2:
        return False
    u, v = (np.asarray(points[w.end if w.start == vertex else w.start]) - np.asarray(points[vertex]) for w in walls)
    return bool(u @ v >= np.cos(np.radians(SHARPEST)) * np.linalg.norm(u) * np.linalg.norm(v))


def _joined(walls: Sequence["MidlineWall"]) -> Dict[int, List["MidlineWall"]]:
    at: Dict[int, List["MidlineWall"]] = {}
    for w in walls:
        at.setdefault(w.start, []).append(w)
        at.setdefault(w.end, []).append(w)
    return at


def sharp_edges(points: Mapping[int, Any], walls: Sequence["MidlineWall"]) -> Tuple[int, ...]:
    """The points where two of ``walls``, and no others, close to a sharp edge: a trailing edge's
    vertex, with its bond left out of ``walls``."""
    return tuple(p for p, there in _joined(walls).items() if _is_sharp(points, p, there))


def _angle(u: np.ndarray, v: np.ndarray) -> float:
    """The angle between two directions [degrees]."""
    return float(np.degrees(np.arctan2(abs(u[0] * v[1] - u[1] * v[0]), u @ v)))


def blunt_edges(points: Mapping[int, Any], walls: Sequence["MidlineWall"]) -> Tuple[Tuple[int, int], ...]:
    """The two corners of each blunt edge: a base that turns a corner at both ends into two skins which close
    towards it, and is shorter than either. Whether the skins touch is for the laminates to say."""
    at = _joined(walls)
    X = {p: np.asarray(points[p], float) for p in at}

    def away(p: int, w: "MidlineWall") -> np.ndarray:
        return X[w.end if w.start == p else w.start] - X[p]

    corners = {p for p, there in at.items() if len(there) == 2 and _angle(away(p, there[0]), -away(p, there[1])) > CORNER}

    def run(p: int, w: "MidlineWall") -> Tuple[int, "MidlineWall", float]:
        """From the corner ``p`` along ``w`` to the next corner, joint or free end: the point, the last wall, the length."""
        here, length = p, 0.0
        while True:
            length += float(np.linalg.norm(away(here, w)))
            here = w.end if w.start == here else w.start
            if here in corners or len(at[here]) != 2:
                return here, w, length
            w = next(k for k in at[here] if k is not w)

    out = []
    for p in sorted(corners):
        for base in at[p]:
            q, last, length = run(p, base)
            if q not in corners or q <= p:
                continue
            skins = [next(k for k in at[c] if k is not w) for c, w in ((p, base), (q, last))]
            u, v = away(p, skins[0]), away(q, skins[1])
            u, v = u / np.linalg.norm(u), v / np.linalg.norm(v)
            if (_angle(u, v) < SHARPEST and (v - u) @ (X[q] - X[p]) > -1e-9 * length
                    and length < min(run(p, skins[0])[2], run(q, skins[1])[2])):
                out.append((p, q))
    return tuple(out)


def _skins_of(points: Mapping[int, Any], walls: Sequence["MidlineWall"], edge: Edge) -> Any:
    """The two skins that leave ``edge``, or ``None`` where it is no edge of two skins."""
    at = _joined(walls)
    if not isinstance(edge, tuple):
        if not _is_sharp(points, edge, at.get(edge, [])):
            return None
        return tuple(_Skin(points, w, edge, at, edge) for w in at[edge])
    if edge not in blunt_edges(points, walls) and edge[::-1] not in blunt_edges(points, walls):
        return None
    p, q = edge
    return _Skin(points, _leaves(points, at, p, q), p, at, q), _Skin(points, _leaves(points, at, q, p), q, at, p)


def _leaves(points: Mapping[int, Any], at: Mapping[int, List["MidlineWall"]], p: int, q: int) -> "MidlineWall":
    """The wall of the skin at the corner ``p`` of a blunt edge, not of the base that runs to the corner ``q``."""
    def base(w: "MidlineWall") -> float:
        here, length = p, 0.0
        while True:
            length += float(np.linalg.norm(np.asarray(points[w.end]) - np.asarray(points[w.start])))
            here = w.end if w.start == here else w.start
            if here == q or here == p or len(at[here]) != 2:
                return length if here == q else np.inf
            w = next(k for k in at[here] if k is not w)

    first, second = at[p]
    return second if base(first) < base(second) else first


def skin_contacts(points: Mapping[int, Any], walls: Sequence["MidlineWall"], edge: Edge,
                  depth: Callable[["MidlineWall", bool], float], laminate: Callable[["MidlineWall"], Any]) -> List[SkinContact]:
    """The parts of the two walls that meet at ``edge``, and of those that carry them on, that touch.

    Parameters
    ----------
    points : mapping int -> (2,)
        Section points by id.
    walls : sequence of MidlineWall
        Without a bond that runs on from the edge.
    edge : int or (int, int)
        The sharp edge's point, or the two corners of a blunt one (``blunt_edges``).
    depth : callable
        ``depth(wall, top)``: how far the wall's material reaches from its reference line to the inside
        of the section [m], which is the side its normal points to if ``top``.
    laminate : callable
        ``laminate(wall)``: its laminate, for the stiffness across.

    Returns
    -------
    list of SkinContact
        In order from the edge; empty where ``edge`` is none (one corner of a blunt trailing edge,
        a free end) or the skins do not touch there. Each skin counts up to its first joint
        with a third wall.
    """
    skins = _skins_of(points, walls, edge)
    if skins is None:
        return []
    a, b = skins
    way, over = a.points[1] - a.points[0], b.points[1] - a.points[0]
    turn = bool(way[0] * over[1] - way[1] * over[0] > 0.0)      # whether ``b`` lies to the left of ``a``
    reach = _reach(a, b, lambda skin, i: depth(skin.walls[i], skin.forward[i] == (turn if skin is a else not turn)))
    if reach is None:
        return []
    Sa, Sb = reach
    cuts = np.unique(np.concatenate([[0.0, 1.0], a.arc[a.arc < Sa] / Sa, b.arc[b.arc < Sb] / Sb]))
    cuts = cuts[np.r_[True, np.diff(cuts) > 1e-9]]
    cuts[-1] = 1.0
    found = []
    for u, v in zip(cuts[:-1], cuts[1:]):
        i, j = a.index(0.5 * (u + v) * Sa), b.index(0.5 * (u + v) * Sb)
        ka, kb = a.walls[i], b.walls[j]
        found.append(SkinContact(ka.wall_id, kb.wall_id, (a.fraction(i, u * Sa), a.fraction(i, v * Sa)),
                                 (b.fraction(j, u * Sb), b.fraction(j, v * Sb)),
                                 1.0 / (_give(laminate(ka)) + _give(laminate(kb)))))
    return found


def _opposite(a: _Skin, b: _Skin, s: float) -> float:
    """The place on ``b`` across from ``s`` on ``a``: the line between them makes the same angle with both."""
    t = b.nearest(a.at(s))
    for _ in range(3):
        # half-way between the foot of the normal of ``b`` through the point and that of ``a``
        t = 0.5 * (b.nearest(a.at(s)) + t + (s - a.nearest(b.at(t))))
    return t


def _reach(a: _Skin, b: _Skin, depth: Callable[[_Skin, int], float]) -> Any:
    """How far from the vertex the skins touch, along each, or ``None`` if they do not."""
    def gap(s: float) -> Tuple[float, float]:
        t = _opposite(a, b, s)
        i, j = a.index(s), b.index(t)
        d = b.at(t) - a.at(s)
        distance = float(np.linalg.norm(d))
        run = (a.points[i + 1] - a.points[i]) / (a.arc[i + 1] - a.arc[i])
        lean = np.sqrt(max(1.0 - (float(d @ run) / distance) ** 2, 0.25)) if distance > 0.0 else 1.0   # to the skins' normals
        return distance / lean - depth(a, i) - depth(b, j), t

    if gap(0.0)[0] > 0.0:                       # a base too high for the skins to touch
        return None
    last = 0.0
    for s in a.arc[1:]:
        if gap(s)[0] > 0.0:
            break
        last = float(s)
    else:
        s = last
    lo, hi = last, float(s)
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if gap(mid)[0] > 0.0 else (mid, hi)
    t = gap(lo)[1] if lo > 0.0 else 0.0
    shortest = 1e-6 * float(np.max(np.ptp(np.vstack([a.points, b.points]), axis=0)))
    return (lo, t) if lo > shortest and t > shortest else None
