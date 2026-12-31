# anisotropic_section_model/thin_walled/junctions.py
"""Where a wall's own material ends at the joints of a thin-walled section.

The mid-lines meet at the section points, and stay there. The material of a wall does not reach
that far: the last part of a web lies inside the wall it stands on. The section analysis lets
each wall count only the material that is really there. ``wall_ends`` gives, for the two ends
of every wall, how far from the section point its own material starts (``clear``) and how
stiffly the material in between carries the wall's shear flow (``shear``). The derivation is in
``docs/r/R2_coupled_thin_walled.md`` section 3.11.

Which wall owns a joint
-----------------------
- Two walls that run on through the joint (within ``CARRY_ON`` of a straight line) own it, and
  every other wall there stands on their face. Where one is thicker, the web is at its edge (a
  cap's) and runs on beside it to the nearer of their two faces.
- Two walls that turn a corner each end where their mid-planes meet, and that point is their
  joint (``rise``); two that carry on end at the bisector. With the reference lines on the
  mid-planes both are at the section point.
- Three or more walls with no two that carry on are left at the section point.

``clear`` is negative where the material starts beyond the section point (a reference line off
the laminate).

The buried part
---------------
Between the section point and its face the wall moves with the material around it. In plate
theory a wall's cross lines stay straight, so the foot moves rigidly with the wall it stands on,
less the transverse shear of that wall. The web's shear flow ``q`` enters at the face, at the
height ``a`` above the plane where the wall's in-plane shear stiffness is centred, and so loads
it with a line moment ``q a``. A plate with twisting stiffness ``D`` and transverse shear
stiffness ``S`` turns by ``q a / (2 sqrt(S D))`` under the line, over a decay length
``sqrt(D / S)``, and the foot slips by ``a`` times that::

    slip = q a^2 / (2 sqrt(S D))    (a line; less over a foot as wide as the web)

``S`` is the stiffness of the stack against the parabola-like shear stress that balances its own
in-plane shear stresses, so a soft core counts as what it is. Nothing here is fitted.

A joint with less than ``ROOM`` of a wall's length left between its ends, or walls closer
than about 17 degrees that do not carry on, is left at the section point.

A wall drawn in pieces
----------------------
How finely a wall is drawn does not change its material. Pieces of one laminate that run on the same way, each within
``CARRY_ON`` of the one before, are one wall (``_runs``): it is the whole wall that needs room, and
its end may lie beyond the first piece. ``trimmed_walls`` then slides the points between the pieces along
the wall, so that every piece has material of its own; the ids stay. A wall that turns by more than
``CARRY_ON`` over the pieces that a cut reaches has no one direction there, and its joint is left as it is. Where walls that
curve meet in a corner, their mid-planes meet beyond the first pieces: the cut is found on the pieces that are there, and
the corner's point moves to where the lines of those pieces cross, so that each wall keeps its direction. The foot of a web that leans
is found along the pieces of the wall under it the same way (``WallEnd.near``).

Public API
----------
CARRY_ON, Joints, Trimmed, WallEnd, shared_joints, trimmed_walls, wall_ends, webs_on_foam.
"""

from __future__ import annotations

import warnings
from typing import Any, Dict, FrozenSet, Iterable, List, Mapping, NamedTuple, Optional, Sequence, Set, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.thin_walled.laminate import WallLaminate

__all__ = ["CARRY_ON", "Joints", "Trimmed", "WallEnd", "shared_joints", "trimmed_walls", "wall_ends", "webs_on_foam"]

Array = npt.NDArray[Any]

#: two walls within this angle [degrees] of a straight line run on through a joint
CARRY_ON = 30.0
#: sine of the smallest angle at which a wall is taken to end on another
MIN_SINE = 0.3
#: the least part of a wall's length that its ends leave
ROOM = 0.2
#: a web is named where its feet take more than this part of its shear stiffness (``webs_on_foam``)
_LOST = 0.3
#: a ply is foam if another of the wall's is this many times stiffer in shear through the thickness; a ply that is stiffer
#: than the foam by as much spreads a web's shear flow along the wall
_SPREADS = 10.0
_COS = float(np.cos(np.radians(CARRY_ON)))
_GAUSS = np.polynomial.legendre.leggauss(4)
#: the pieces of a wall in order, each with the section point it starts from: ``((wall id, point), ...)``
_Run = Tuple[Tuple[int, int], ...]
_SWAP = np.array([[0.0, 1.0], [1.0, 0.0]])


class WallEnd(NamedTuple):
    """One end of a wall. ``clear``: distance [m] along the wall from the section point to its own
    material. ``shear``: shear flow per slip [N/m^2] of the buried part, ``None`` if rigid.
    ``rise``: at a corner, the height [m] of the walls' joint above this wall's reference line,
    along its normal: the joint is where the mid-planes meet, and the wall's end hangs from it
    along its own normal, as every point of a Kirchhoff wall does. ``corner``: whether the end is at a corner; ``rise`` is 0
    there for a wall whose mid-plane is on its line. ``host`` and ``lean``: a wall that
    ends on a face stands a distance ``lean`` [m] along wall ``host`` from the section point, where
    the normal of ``host`` through its foot meets the reference line; 0 for a wall square to the face.
    ``near``: the section point that ``lean`` is measured from where ``host`` is a piece further along the wall
    under the foot; ``None``: the joint itself.
    ``grip``: line moment per turn [N] by which the foot's width stiffens the host against turning
    under it, over a foot on a line, for walls that shear themselves (``solid.wall_mesh``)."""

    clear: Any = 0.0
    shear: Any = None
    rise: Any = 0.0
    host: Any = None
    lean: Any = 0.0
    grip: Any = 0.0
    near: Any = None
    corner: bool = False


class _Stack:
    """A laminate's heights and shear stiffnesses, possibly with an imaginary step in them."""

    def __init__(self, z: Array, Q: Array, G: Array) -> None:
        self.z = z
        dz = np.diff(z)
        A = np.sum(Q * dz)
        self.mid = 0.5 * (z[0] + z[-1])
        self.thickness = z[-1] - z[0]
        #: the plane where the in-plane shear stiffness is centred
        self.centre = e = np.sum(Q * np.diff(z**2)) / (2.0 * A)
        self.twist = np.sum(Q * np.diff((z - e) ** 3)) / 3.0
        # the shear stress tau_xn that balances the ply stresses Q (n - e), and its energy
        g, energy = 0.0, 0.0
        for q, s, a, b in zip(Q, G, z[:-1], z[1:]):
            n = a + 0.5 * (b - a) * (1.0 + _GAUSS[0])
            tau = g + 0.5 * q * ((n - e) ** 2 - (a - e) ** 2)
            energy = energy + 0.5 * (b - a) * np.sum(_GAUSS[1] * tau**2) / s
            g = g + 0.5 * q * ((b - e) ** 2 - (a - e) ** 2)
        self.shear = self.twist**2 / energy


def _heights(lam: WallLaminate) -> Tuple[Array, Array, Array]:
    """Interfaces, in-plane shear stiffness and transverse shear stiffness (``xn``) of the plies."""
    return (lam.interfaces, np.array([p.Q_bar[2, 2] for p in lam.lcm_plies], dtype=np.float64),
            np.array([(_SWAP @ p.Q_bar_s @ _SWAP)[0, 0] for p in lam.lcm_plies], dtype=np.float64))


def _stack(lam: WallLaminate) -> _Stack:
    return _Stack(*_heights(lam))


def _foot_turn(stacks: List[_Stack], width: Any) -> Tuple[Any, Any]:
    """Line moment per turn of the plates that run under a foot, one on each side or one for both,
    and the mean turn under a foot ``width`` wide against that under a line."""
    sides = stacks if len(stacks) == 2 else 2 * stacks
    k = sum(np.sqrt(s.shear * s.twist) for s in sides)
    under = stacks[0]
    b = width / np.sqrt(under.twist / under.shear)
    # mean turn over the width, against that of a line
    spread = 2.0 * (b - 1.0 + np.exp(-b)) / b**2 if abs(b) > 1e-3 else 1.0 - b / 3.0
    return k, spread


class _Kind(NamedTuple):
    """What a joint is: the pair of walls most in line, whether it carries on through the joint, and
    ``{wall: the one of the pair it leans over}``, all by the walls' places in the joint's list."""

    pair: Tuple[int, int]
    carry: bool
    hosts: Dict[int, int]


def _joint_kind(out: Array) -> Optional[_Kind]:
    m = len(out)
    if m < 2:
        return None
    _, a, b = min((float(out[i] @ out[j]), i, j) for i in range(m) for j in range(i + 1, m))
    hosts = {k: a if float(out[k] @ out[a]) >= float(out[k] @ out[b]) else b for k in range(m) if k not in (a, b)}
    return _Kind((a, b), float(out[a] @ out[b]) <= -_COS, hosts)


def _joint(out: Array, normal: Array, stacks: List[_Stack], kind: Optional[_Kind] = None) -> List[WallEnd]:
    """The ends at one section point of the walls that leave it along ``out`` (m, 2), with the
    normals ``normal`` (m, 2) their stacks are heights along. ``kind`` is taken from the walls'
    directions when not given."""
    m = len(out)
    ends = [WallEnd() for _ in range(m)]
    kind = _joint_kind(out) if kind is None else kind
    if kind is None:
        return ends
    a, b = kind.pair
    if kind.carry:
        # the two meet on the bisector: each mid-plane, a height h to the side the other turns to, loses h tan(turn / 2)
        half = out[a] + out[b]
        for i, j in ((a, b), (b, a)):
            h = stacks[i].mid * (normal[i] @ half) / (1.0 - out[a] @ out[b])
            ends[i] = WallEnd(float(h))
        hi, hj = stacks[a].thickness.real, stacks[b].thickness.real
        same = abs(hi - hj) <= 1e-3 * max(hi, hj)

        def depth(k: int, i: int) -> float:
            """How deep wall ``k`` ends in from the section point if it ends at the face of wall ``i``."""
            sine = float(out[k] @ normal[i])
            face = stacks[i].z[-1] if sine > 0.0 else stacks[i].z[0]
            return float(face.real) / sine if abs(sine) >= MIN_SINE else float("inf")

        for k in range(m):
            if k in (a, b):
                continue
            clear, arm = 0.0, 0.0
            on = [a, b] if same else [min((a, b), key=lambda i: depth(k, i))]
            for i in on:
                sine = float(out[k] @ normal[i])
                if abs(sine) < MIN_SINE:
                    break
                face = stacks[i].z[-1] if sine > 0.0 else stacks[i].z[0]
                clear = clear + face / sine / len(on)
                arm = arm + (face - stacks[i].centre) * np.sign(sine) / len(on)
            else:
                width = stacks[k].thickness / abs(float(out[k] @ normal[on[0]]))
                turn, spread = _foot_turn([stacks[i] for i in on], width)
                host = kind.hosts[k]
                ends[k] = WallEnd(float(clear), float(turn / (arm**2 * spread)),
                                  0.0, host, float(clear) * float(out[k] @ out[host]),
                                  float(turn * (1.0 / spread - 1.0)))
        return ends
    if m > 2 or abs(float(out[a][0] * out[b][1] - out[a][1] * out[b][0])) < MIN_SINE:
        return ends
    # a corner: the mid-planes n_i . p = mid_i meet at p; each wall ends there
    p = np.linalg.solve(np.array([normal[a], normal[b]]), np.array([stacks[a].mid, stacks[b].mid]))
    return [WallEnd(float(out[i] @ p), None, float(stacks[i].mid), corner=True) for i in (0, 1)]


class _Walls:
    """The walls of a section as the rules here read them, each at either end: which way it leaves
    its section point, its normal, its stack and its length. ``lines`` (``solid.wall_line.WallLine``, one per
    wall) give curved walls, and ``far`` the laminates at the walls' ends where those change along the wall."""

    def __init__(self, section, laminates: Mapping[int, WallLaminate], lines: Optional[Sequence[Any]] = None,
                 far: Optional[Mapping[int, WallLaminate]] = None) -> None:
        self.section, self.laminates, self.lines, self.far = section, laminates, lines, far
        self.walls = {w.wall_id: w for w in section.walls}
        self._lines = {} if lines is None else {
            w.wall_id: line for w, line in zip(section.walls, lines) if line.curve is not None}
        self._far = {i: lam for i, lam in (far or {}).items() if lam is not laminates[self.walls[i].laminate_id]}
        self._stacks = {lid: _stack(laminates[lid]) for lid in {w.laminate_id for w in section.walls}}
        self._far_stacks = {i: _stack(lam) for i, lam in self._far.items()}
        self.at: Dict[int, List[Any]] = {}
        for w in section.walls:
            self.at.setdefault(w.start, []).append(w)
            self.at.setdefault(w.end, []).append(w)

    def out(self, w, pid: int) -> Array:
        """The unit vector along wall ``w`` away from its section point ``pid``."""
        side = 0 if w.start == pid else 1
        t = self._lines[w.wall_id].tangent(float(side)) if w.wall_id in self._lines else self.section.tangent(w)
        return np.asarray(t * (1.0 - 2.0 * side))

    def normal(self, w, pid: int) -> Array:
        if w.wall_id in self._lines:
            return np.asarray(self._lines[w.wall_id].normal(0.0 if w.start == pid else 1.0))
        return np.asarray(self.section.normal(w))

    def stack(self, w, pid: int) -> _Stack:
        return self._far_stacks[w.wall_id] if pid == w.end and w.wall_id in self._far else self._stacks[w.laminate_id]

    def laminate(self, w, pid: int) -> WallLaminate:
        return self._far[w.wall_id] if pid == w.end and w.wall_id in self._far else self.laminates[w.laminate_id]

    def length(self, wall_id: int) -> float:
        return float(self._lines[wall_id].length if wall_id in self._lines else self.section.length(self.walls[wall_id]))

    def plain(self, w) -> bool:
        """Whether the wall is straight and of one laminate all along."""
        return w.wall_id not in self._lines and w.wall_id not in self._far

    def kind(self, pid: int) -> Optional[_Kind]:
        return _joint_kind(np.array([self.out(w, pid) for w in self.at[pid]]))

    def next(self, wall_id: int, pid: int) -> Optional[Any]:
        """The one other wall at the section point ``pid`` where wall ``wall_id`` arrives, if just two meet there."""
        walls = self.at[pid]
        return next(w for w in walls if w.wall_id != wall_id) if len(walls) == 2 else None


def _runs(walls: _Walls) -> List[_Run]:
    """The walls: chains of pieces of one laminate that carry on two by two, each piece with its
    start. A piece drawn the other way round has its stack the other way round too, and is another wall. A
    wall drawn in one piece is a run of one."""
    runs: List[_Run] = []
    done: Set[int] = set()
    for w in walls.section.walls:
        if w.wall_id in done:
            continue
        run = [(w.wall_id, w.start)]
        done.add(w.wall_id)
        for back in (False, True):              # on from the wall's end, then back from its start
            here, pid = w, w.start if back else w.end
            while walls.plain(here):
                other = walls.next(here.wall_id, pid)
                if other is None or other.wall_id in done or other.laminate_id != w.laminate_id or not walls.plain(other):
                    break
                if pid != (other.end if back else other.start) \
                        or float(walls.out(other, pid) @ walls.out(here, pid)) > -_COS:
                    break
                far = other.start if back else other.end
                run = [(other.wall_id, far), *run] if back else [*run, (other.wall_id, pid)]
                done.add(other.wall_id)
                here, pid = other, far
        runs.append(tuple(run))
    return runs


def _run_ends(walls: _Walls, run: _Run) -> Tuple[Tuple[int, int, int], Tuple[int, int, int]]:
    """``(section point, wall id, side)`` at the two ends of a run."""
    (a, start), (b, _) = run[0], run[-1]
    return (start, a, 0), (walls.walls[b].end, b, 1)


class _Left(NamedTuple):
    """Section points left as they are for lack of room: ``joints`` altogether, ``turns`` only in that the two
    walls that carry on there run to the point and not to the bisector; a web there still ends at their face."""

    joints: FrozenSet[int] = frozenset()
    turns: FrozenSet[int] = frozenset()


def _on(walls: _Walls, section) -> _Walls:
    """The walls on ``section``, the same with its points moved."""
    if section is walls.section:
        return walls
    return _Walls(section, walls.laminates, walls.lines, walls.far)


def _ends(walls: _Walls, left: _Left = _Left(), kinds: Optional[Mapping[int, Optional[_Kind]]] = None
          ) -> Dict[int, Tuple[WallEnd, WallEnd]]:
    found: Dict[Tuple[int, int], WallEnd] = {}
    for pid, here in walls.at.items():
        if pid in left.joints:
            continue
        out = np.array([walls.out(w, pid) for w in here])
        nrm = np.array([walls.normal(w, pid) for w in here])
        kind = None if kinds is None else kinds[pid]
        for w, end in zip(here, _joint(out, nrm, [walls.stack(w, pid) for w in here], kind)):
            if end.host is not None:
                end = end._replace(host=here[end.host].wall_id)
            elif pid in left.turns and not end.corner:
                end = WallEnd()
            found[(w.wall_id, pid)] = end
    return {i: (found.get((i, w.start), WallEnd()), found.get((i, w.end), WallEnd())) for i, w in walls.walls.items()}


def _cut(end: WallEnd) -> float:
    return max(float(end.clear), 0.0)


class _Reach:
    """Along a run from its corner: how far the wall's own material starts, on which piece that is, and the piece's line."""

    def __init__(self, walls: _Walls, run: _Run, side: int) -> None:
        self.wall_id = run[-side][0]
        self.point = _run_ends(walls, run)[side][0]
        self._pieces = run[::-1] if side else run
        self._walls, self._side = walls, side
        self.k, self.start = 0, 0.0              # the piece, and the distance along the run at which it begins

    @property
    def _far(self) -> Any:
        w = self._walls.walls[self._pieces[self.k][0]]
        return self._walls.section.points[w.start if self._side else w.end]

    @property
    def length(self) -> float:
        return self._walls.length(self._pieces[self.k][0])

    @property
    def out(self) -> Array:
        i, pid = self._pieces[self.k]
        w = self._walls.walls[i]
        return self._walls.out(w, w.end if self._side else pid)

    @property
    def at(self) -> Array:
        return np.asarray(self._far - self.length * self.out)

    @property
    def normal(self) -> Array:
        i, pid = self._pieces[self.k]
        return self._walls.normal(self._walls.walls[i], pid)

    @property
    def mid(self) -> float:
        w = self._walls.walls[self.wall_id]
        return float(self._walls.stack(w, self.point).mid)

    def on(self) -> bool:
        """On to the next piece, if there is one."""
        if self.k + 1 == len(self._pieces):
            return False
        self.start += self.length
        self.k += 1
        return True


def _meeting(a: _Reach, b: _Reach) -> Optional[Tuple[float, float]]:
    """How far along two runs that turn a corner their own material starts: where the mid-planes of the pieces that
    are there meet, not those of the pieces next to the corner. ``None`` where the pieces come to lie closer in
    direction than ``MIN_SINE``, or the runs end first."""
    while True:
        if abs(float(a.out[0] * b.out[1] - a.out[1] * b.out[0])) < MIN_SINE:
            return None
        p = np.linalg.solve(np.array([a.normal, b.normal]), np.array([a.normal @ a.at + a.mid, b.normal @ b.at + b.mid]))
        depth = [float(r.out @ (p - r.at)) for r in (a, b)]
        past = [r for r, d in zip((a, b), depth) if d >= r.length]
        if not past:
            return a.start + max(depth[0], 0.0), b.start + max(depth[1], 0.0)
        if not all([r.on() for r in past]):
            return None


def _reaches(walls: _Walls, runs: Sequence[_Run], ends: Dict[int, Tuple[WallEnd, WallEnd]]
             ) -> Tuple[Dict[int, Tuple[WallEnd, WallEnd]], Dict[int, Tuple[_Reach, _Reach]], FrozenSet[int]]:
    """``ends`` with ``clear`` at a corner the distance along the drawn run, where a cut goes beyond the first piece of a
    wall; for each corner of walls in pieces the ones on which the two walls' material starts; and the corners where
    the two walls do not meet so."""
    tips: Dict[int, List[Tuple[_Run, int]]] = {}
    for run in runs:
        for side, (pid, i, _) in enumerate(_run_ends(walls, run)):
            if ends[i][side].corner:
                tips.setdefault(pid, []).append((run, side))
    out, corners, lost = dict(ends), {}, set()
    for pid, pair in tips.items():
        if len(pair) != 2 or all(len(run) == 1 for run, _ in pair):
            continue
        a, b = (_Reach(walls, run, side) for run, side in pair)
        found = _meeting(a, b)
        if found is None:
            lost.add(pid)
            continue
        corners[pid] = (a, b)
        for r, (_, side), clear in zip((a, b), pair, found):
            if a.k == b.k == 0:
                continue
            both = list(out[r.wall_id])
            both[side] = both[side]._replace(clear=clear)
            out[r.wall_id] = (both[0], both[1])
    return out, corners, frozenset(lost)


def _run_cuts(walls: _Walls, run: _Run, ends) -> Tuple[Array, float, float]:
    """Distances along a run of its pieces' ends, and where its own material starts and stops."""
    x = np.concatenate([[0.0], np.cumsum([walls.length(i) for i, _ in run])])
    (_, a, i), (_, b, j) = _run_ends(walls, run)
    return x, _cut(ends[a][i]), float(x[-1]) - _cut(ends[b][j])


def _shared(walls: _Walls, run: _Run, ends) -> Tuple[int, int]:
    """How many of a run's first and last pieces have to share the material that is left there, because the wall's
    end lies beyond the first piece or leaves a sliver of it. The pieces that share reach to twice the depth of the
    cut, so they come out at least half as long as they were drawn."""
    if len(run) == 1:
        return 0, 0
    x, first, last = _run_cuts(walls, run, ends)
    own = np.diff(np.concatenate([[first], x[1:-1], [last]]))
    drawn = np.diff(x)
    share = []
    for cut, (mine, beside), piece, left in ((first, own[:2], drawn[0], x),
                                             (x[-1] - last, own[:-3:-1], drawn[-1], x[-1] - x[::-1])):
        crowded = mine <= 0.0 or (cut > 0.0 and mine < ROOM * min(piece, max(beside, 0.0)))
        share.append(int(np.argmax(left >= min(2.0 * cut, left[-1]))) if crowded else 0)
    return share[0], share[1]


def _bent(walls: _Walls, run: _Run, share: Tuple[int, int]) -> Tuple[bool, bool]:
    """Whether the pieces that share at either end of a run turn by more than ``CARRY_ON`` from the end one."""
    along = [walls.out(walls.walls[i], pid) for i, pid in run]
    m, n = share
    return (any(float(along[0] @ t) < _COS for t in along[:m]),
            any(float(along[-1] @ t) < _COS for t in along[len(run) - n:]))


def _crowded(walls: _Walls, runs: Sequence[_Run], kinds: Optional[Mapping[int, Optional[_Kind]]] = None,
             left: _Left = _Left()) -> _Left:
    """Section points whose joint is left as it is: a wall there would keep too little length. ``left`` are
    the ones known to be. The wall is the whole run of pieces; where two pieces only turn into each other, on the
    bisector, each piece needs the room itself."""
    while True:
        ends, corners, lost = _reaches(walls, runs, _ends(walls, left, kinds))
        joints, turns = set(left.joints) | lost, set(left.turns)

        def leave(tips: Iterable[Tuple[int, WallEnd]]) -> None:
            for pid, e in tips:
                if e.clear > 0.0:                # on a bisector, or at a face or a corner
                    (turns if e.host is None and not e.corner else joints).add(pid)

        for run in runs:
            tips = [(pid, ends[i][side]) for pid, i, side in _run_ends(walls, run)]
            length = sum(walls.length(i) for i, _ in run)
            if length - sum(_cut(e) for _, e in tips) < ROOM * length:
                leave(tips)
            if len(run) == 1:
                continue
            leave(tip for tip, bent in zip(tips, _bent(walls, run, _shared(walls, run, ends))) if bent)
            for i, _ in run:
                w = walls.walls[i]
                bends = [(pid, e) for pid, e in zip((w.start, w.end), ends[i]) if e.host is None and not e.corner]
                if walls.length(i) - sum(_cut(e) for _, e in bends) < ROOM * walls.length(i):
                    leave(bends)
        found = _Left(frozenset(joints), frozenset(turns))
        if found == left:                        # and on the walls as they are slid
            slides = _slides(walls, runs, ends)
            slid = _on(walls, _slid(walls, slides, ends, corners))
            own = _ends(slid, left, kinds)
            for run in slides:
                small = [i for i, _ in run if slid.length(i) - sum(map(_cut, own[i])) < ROOM * walls.length(i)]
                if small:
                    leave((pid, ends[i][side]) for side, (pid, i, _) in enumerate(_run_ends(walls, run)) if slides[run][side])
            found = _Left(frozenset(joints), frozenset(turns))
            if found == left:
                return left
        left = found


def _slides(walls: _Walls, runs: Sequence[_Run], ends) -> Dict[_Run, Tuple[int, int]]:
    """``{run: (m, n)}`` of the runs whose first ``m`` or last ``n`` pieces have to share (``_shared``)."""
    out = {run: _shared(walls, run, ends) for run in runs}
    return {run: share for run, share in out.items() if any(share)}


def _slid(walls: _Walls, slides: Mapping[_Run, Tuple[int, int]], ends, corners: Mapping[int, Tuple[_Reach, _Reach]]):
    """The section with the points between the pieces of ``slides`` moved along their walls: those pieces
    share their wall's own material in the proportions they are drawn in. The point of a corner in ``corners`` moves to
    where the lines of the two pieces that end there now meet, so that both keep the direction of their wall."""
    if not slides:
        return walls.section
    points = dict(walls.section.points)
    for run, (m, n) in slides.items():
        x, first, last = _run_cuts(walls, run, ends)
        N = len(run)
        new = x.copy()
        if m + n >= N:                           # the two ends' pieces meet: all share alike
            new = first + x * (last - first) / x[-1]
        else:
            if m:
                new[:m] = first + x[:m] * (x[m] - first) / x[m]
            if n:
                new[N - n + 1:] = last - (x[-1] - x[N - n + 1:]) * (last - x[N - n]) / (x[-1] - x[N - n])
        at = np.array([walls.section.points[pid] for _, pid in run] + [walls.section.points[_run_ends(walls, run)[1][0]]])
        for (_, pid), s, was in zip(run[1:], new[1:-1], x[1:-1]):
            if s != was:
                points[pid] = np.array([np.interp(s, x, at[:, 0]), np.interp(s, x, at[:, 1])])
    for pid, pair in corners.items():
        far = [points[w.end if w.start == pid else w.start] for w in (walls.walls[r.wall_id] for r in pair)]
        at = np.linalg.solve(np.array([r.normal for r in pair]), np.array([r.normal @ q for r, q in zip(pair, far)]))
        if float(np.linalg.norm(at - points[pid])) > 1e-12 * sum(walls.length(r.wall_id) for r in pair):
            points[pid] = at
    return type(walls.section)(points, walls.section.walls, section_id=walls.section.section_id, touching=walls.section.touching)


def _footed(walls: _Walls, ends: Dict[int, Tuple[WallEnd, WallEnd]]) -> Dict[int, Tuple[WallEnd, WallEnd]]:
    """``ends`` with each foot that lies beyond the wall next to its joint moved to the piece it stands on, along
    the walls that carry on from there. Where they do not reach that far the foot is left as it is."""
    def on_its_piece(end: WallEnd, pid: int) -> WallEnd:
        if end.host is None or not float(end.lean) > walls.length(end.host):
            return end
        host, near, lean = end.host, pid, float(end.lean)
        while lean > walls.length(host):
            w = walls.walls[host]
            far = w.end if w.start == near else w.start
            other = walls.next(host, far)
            if other is None or float(walls.out(w, far) @ walls.out(other, far)) > -_COS:
                return end
            lean -= walls.length(host)
            host, near = other.wall_id, far
        return end._replace(host=host, lean=lean, near=near)

    return {i: (on_its_piece(a, walls.walls[i].start), on_its_piece(b, walls.walls[i].end)) for i, (a, b) in ends.items()}


class Joints(NamedTuple):
    """The joints that neighbouring cuts of one beam share: what each is (which walls carry on, which one
    a web leans over), the section points whose joint is left as it is, the walls drawn in pieces, the
    pieces that share the material left at a wall's end, and the points where only the bend of the walls that
    carry on is left as it is."""

    kinds: Dict[int, Optional[_Kind]]
    skip: FrozenSet[int]
    runs: Optional[Tuple[_Run, ...]] = None
    slides: Optional[Dict[_Run, Tuple[int, int]]] = None
    turns: FrozenSet[int] = frozenset()


def shared_joints(cuts: Sequence[Tuple[Any, Mapping[int, WallLaminate]]], of: int) -> Joints:
    """The joints of ``cuts``, pairs ``(section, laminates)`` with the same points and walls: of the
    kind they are in cut ``of``, and left as they are in all where one cut has no room for them. A
    wall long enough in one cut can be a sliver in the next. Pieces share a wall's own material in all
    where they have to in one."""
    every = [_Walls(section, laminates) for section, laminates in cuts]
    kinds = {pid: every[of].kind(pid) for pid in cuts[of][0].points}
    runs = _runs(every[of])
    left, known = _Left(), None
    while left != known:                # a joint left in one cut lengthens and shortens walls in the others
        known = left
        for walls in every:
            left = _crowded(walls, runs, kinds, left)
    slides: Dict[_Run, Tuple[int, int]] = {}
    for walls in every:
        for run, (m, n) in _slides(walls, runs, _reaches(walls, runs, _ends(walls, left, kinds))[0]).items():
            a, b = slides.get(run, (0, 0))
            slides[run] = (max(a, m), max(b, n))
    return Joints(kinds, left.joints, tuple(runs), slides, left.turns)


class Trimmed(NamedTuple):
    """A section whose walls end at each other's faces (``trimmed_walls``): the ``section`` with every piece of a wall
    on that wall's own material, the walls' ``ends`` ``{wall id: (start, end)}`` on it, and the section points
    ``left`` as they are because a wall there has no room to end short of them."""

    section: Any
    ends: Dict[int, Tuple[WallEnd, WallEnd]]
    left: Tuple[int, ...]

    def warn(self, stacklevel: int = 2) -> None:
        """Warn of the points in ``left``: ending the walls at faces does nothing there."""
        if self.left:
            shown = ", ".join(map(str, self.left[:8])) + (f" and {len(self.left) - 8} more" if len(self.left) > 8 else "")
            warnings.warn(f'junctions="faces" leaves the walls at section points {shown} running to the point, as '
                          f'"points" does: a wall there would keep less than {ROOM:g} of its length, or curves until the two are '
                          "less than 17 degrees apart. Their material inside the other walls is counted twice", UserWarning, stacklevel=stacklevel + 1)


def trimmed_walls(section, laminates: Mapping[int, WallLaminate], joints: Optional[Joints] = None,
                  lines: Optional[Sequence[Any]] = None, far: Optional[Mapping[int, WallLaminate]] = None) -> Trimmed:
    """The walls of a ``MidlineGeometry`` ended at each other's faces.

    Where a wall is drawn in pieces and its end lies beyond the first of them, the points between
    the pieces slide along the wall, so that each piece has material of its own. The points where
    other walls meet or the laminate changes stay, but for a corner of two walls that curve within the depth of the cut
    (``_slid``). Every id stays. A wall left without material raises ``ValueError``. A section that needs none of this is
    returned itself.

    ``joints``: take these, which the section shares with its neighbours along a beam (``shared_joints``, ``gbt_taper``), in
    place of its own. ``lines``: the walls' reference lines (``solid.wall_line.WallLine``) in the order of ``section.walls``, where
    some are curved. ``far``: ``{wall id: its laminate at its end}`` for walls whose laminate changes along them.
    """
    walls = _Walls(section, laminates, lines, far)
    kinds = None if joints is None else joints.kinds
    runs = _runs(walls) if joints is None or joints.runs is None else joints.runs
    left = _crowded(walls, runs) if joints is None else _Left(joints.skip, joints.turns)
    drawn = _ends(walls, left, kinds)
    ends, corners, _ = _reaches(walls, runs, drawn)
    slides = _slides(walls, runs, ends) if joints is None or joints.slides is None else joints.slides
    slid = _slid(walls, slides, ends, corners)
    if slid is not section:
        # a slid piece is straight, so the lines of the curved walls are still theirs
        walls = _on(walls, slid)
        drawn = _ends(walls, left, kinds)
    ends = drawn
    turned = [i for i in walls.walls if walls.length(i) <= sum(float(e.clear) for e in ends[i])]
    if turned:
        raise ValueError(f"walls {turned} have no material of their own: the walls they meet cut them back past their other "
                         "end. Draw them longer, or take junctions=\"points\"")
    # where a web stands on a bend with no room, the web is cut and only the bend itself is left: not worth a warning
    bends = {pid for pid in left.turns if len(walls.at[pid]) == 2}
    return Trimmed(slid, _footed(walls, ends), tuple(sorted(left.joints | bends)))


def wall_ends(section, laminates: Mapping[int, WallLaminate], joints: Optional[Joints] = None
              ) -> Dict[int, Tuple[WallEnd, WallEnd]]:
    """``{wall id: (start, end)}`` of a ``MidlineGeometry`` with its walls' laminates.

    The ends are those on the section of ``trimmed_walls``: where a wall is drawn in short pieces, ``clear`` can be
    longer than the piece at the joint is in ``section``.

    ``joints``: take these, which the section shares with its neighbours along a beam
    (``shared_joints``, ``gbt_taper``), in place of its own."""
    return trimmed_walls(section, laminates, joints).ends


def foot_slip(lam: WallLaminate, above: bool, width: float) -> float:
    """The slip along the beam [m^2/N] per unit shear flow of a web ``width`` wide that stands on the ``above`` (``+n``)
    or the lower face of a wall of ``lam``: what the flow does on its way through soft plies to the stiffness beyond them (R2 (R2.38)).

    Zero for a wall without foam. It is within a quarter of the 2D joint's where a core is most of it."""
    z, Q, G = (np.real(v) for v in _heights(lam))
    h, order = np.diff(z), slice(None, None, -1 if above else 1)
    h, Q, G = h[order], Q[order], G[order]                    # from the web's face on
    if G.min() * _SPREADS > G.max():
        return 0.0
    K = h * Q
    beyond = 1.0 - (np.cumsum(K) - 0.5 * K) / K.sum()         # the share of the flow that goes on past the middle of each ply
    energy = h / G * beyond ** 2
    part = energy / energy.sum()
    share = float(part @ beyond ** 2)
    through, soft = float(energy.sum()) / share, float(part @ G)
    # the plies before the soft ones spread the flow along the wall; the foam alone does so by 0.44 of its thickness on each side
    near = np.cumsum(np.where(Q > _SPREADS * soft, K, 0.0)) - np.where(Q > _SPREADS * soft, K, 0.0)
    before = float(part @ near)
    spread = 2.0 * np.sqrt(before * (1.0 - before / K.sum()) * through)
    return float(energy.sum() / (width + 4.0 / np.pi * np.log(2.0) * through * soft + spread))


def webs_on_foam(section, laminates: Mapping[int, WallLaminate], lines: Optional[Sequence[Any]] = None,
                 far: Optional[Mapping[int, WallLaminate]] = None, warn: bool = False) -> Dict[int, float]:
    """The webs that land on foam with most of the wall's glass beyond it, ``{wall id: part}`` (D6 TW-016).

    The shear flow of such a web crosses the foam under its feet and slips there. ``part`` is how much of the web's shear stiffness
    that takes (R2 (R2.38)); webs that lose less than 30 % are left out. ``ThinWalledSectionAnalysis``, and ``solid.WallMesh`` with rigid
    corners, leave the slip out and are too stiff in torsion and in shear along the web.

    ``section`` is a ``MidlineGeometry`` and ``laminates`` its walls' laminates by id. ``lines`` and ``far`` are the curved
    walls' lines and the laminates at the far ends of walls that change along them, as in ``trimmed_walls``.
    ``warn`` names the webs in a ``UserWarning`` too."""
    walls, found = _Walls(section, laminates, lines, far), {}
    slip: Dict[Tuple[int, int], float] = {}
    for pid, here in walls.at.items():
        if len(here) < 3:
            continue
        kind = walls.kind(pid)
        if kind is None or not kind.carry:
            continue
        for k, web in enumerate(here):
            if k in kind.pair:
                continue
            feet = []
            for host in (here[i] for i in kind.pair):
                sine = float(walls.out(web, pid) @ walls.normal(host, pid))
                if abs(sine) >= MIN_SINE:
                    width = float(np.real(walls.stack(web, pid).thickness)) / abs(sine)
                    feet.append(foot_slip(walls.laminate(host, pid), sine > 0.0, width))
            if feet:
                slip[web.wall_id, pid] = sum(feet) / len(feet)
    for run in _runs(walls):
        ends = _run_ends(walls, run)
        lost = sum(slip.get((wall, pid), 0.0) for pid, wall, _ in ends)
        if not lost:
            continue
        z, Q, _ = _heights(laminates[walls.walls[run[0][0]].laminate_id])
        own = sum(walls.length(i) for i, _ in run) / float(np.real(Q @ np.diff(z)))
        if lost > _LOST * (lost + own):
            found.update({i: lost / (lost + own) for i, _ in run})
    if warn and found:
        named = ", ".join(f"{i} (about {round(100.0 * part)} %)" for i, part in list(found.items())[:8])
        more = f" and {len(found) - 8} more" if len(found) > 8 else ""
        warnings.warn(f"the webs {named}{more} land on foam with most of the wall's stiffness beyond it. Their shear flow has to cross the foam, which "
                      "takes that part of their shear stiffness. The walls here are joined as if it did not, so the section is too stiff in "
                      "shear and in torsion. Use a 2D mesh (SectionMesh.from_thin_walled), or WallMesh with corners='straining' (D6 TW-016)",
                      UserWarning, stacklevel=3)
    return found
