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
  every other wall there stands on their face. Where the two have different stacks, the thicker one is
  taken to lie under the foot.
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

Public API
----------
CARRY_ON, Joints, WallEnd, shared_joints, wall_ends.
"""

from __future__ import annotations

from typing import Any, Dict, FrozenSet, Iterable, List, Mapping, NamedTuple, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.thin_walled.laminate import WallLaminate

__all__ = ["CARRY_ON", "Joints", "WallEnd", "shared_joints", "wall_ends"]

Array = npt.NDArray[Any]

#: two walls within this angle [degrees] of a straight line run on through a joint
CARRY_ON = 30.0
#: sine of the smallest angle at which a wall is taken to end on another
MIN_SINE = 0.3
#: the least part of a wall's length that its ends leave
ROOM = 0.2
_COS = float(np.cos(np.radians(CARRY_ON)))
_GAUSS = np.polynomial.legendre.leggauss(4)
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
    ``grip``: line moment per turn [N] by which the foot's width stiffens the host against turning
    under it, over a foot on a line, for walls that shear themselves (``solid.wall_mesh``)."""

    clear: Any = 0.0
    shear: Any = None
    rise: Any = 0.0
    host: Any = None
    lean: Any = 0.0
    grip: Any = 0.0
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
        under = [b, a] if hj > hi * (1.0 + 1e-3) else [a, b]
        same = abs(hi - hj) <= 1e-3 * max(hi, hj)
        for k in range(m):
            if k in (a, b):
                continue
            clear, arm = 0.0, 0.0
            on = under if same else under[:1]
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


def _ends(section, stacks: Mapping[int, _Stack], skip: Optional[set] = None,
          kinds: Optional[Mapping[int, Optional[_Kind]]] = None) -> Dict[int, Tuple[WallEnd, WallEnd]]:
    at: Dict[int, List[Any]] = {}
    for w in section.walls:
        at.setdefault(w.start, []).append(w)
        at.setdefault(w.end, []).append(w)
    found: Dict[Tuple[int, int], WallEnd] = {}
    for pid, walls in at.items():
        if skip and pid in skip:
            continue
        out = np.array([section.tangent(w) * (1.0 if w.start == pid else -1.0) for w in walls])
        nrm = np.array([section.normal(w) for w in walls])
        kind = None if kinds is None else kinds[pid]
        for w, end in zip(walls, _joint(out, nrm, [stacks[w.laminate_id] for w in walls], kind)):
            found[(w.wall_id, pid)] = end if end.host is None else end._replace(host=walls[end.host].wall_id)
    return {w.wall_id: (found.get((w.wall_id, w.start), WallEnd()), found.get((w.wall_id, w.end), WallEnd()))
            for w in section.walls}


def _crowded(section, stacks, kinds: Optional[Mapping[int, Optional[_Kind]]] = None, skip: Iterable[int] = ()) -> set:
    """Section points whose joint is left as it is: a wall there would keep too little length.
    ``skip`` are the ones known to be."""
    skip = set(skip)
    while True:
        ends = _ends(section, stacks, skip, kinds)
        short = {p for w in section.walls for p, e in zip((w.start, w.end), ends[w.wall_id])
                 if e.clear > 0.0 and section.length(w) - sum(float(max(x.clear, 0.0)) for x in ends[w.wall_id])
                 < ROOM * section.length(w)}
        if short <= skip:
            return skip
        skip |= short


def _stacks(section, laminates: Mapping[int, WallLaminate]) -> Dict[int, _Stack]:
    return {lid: _stack(laminates[lid]) for lid in {w.laminate_id for w in section.walls}}


class Joints(NamedTuple):
    """The joints that neighbouring cuts of one beam share: what each is (which walls carry on, which one
    a web leans over), and the section points whose joint is left as it is."""

    kinds: Dict[int, Optional[_Kind]]
    skip: FrozenSet[int]


def shared_joints(cuts: Sequence[Tuple[Any, Mapping[int, WallLaminate]]], of: int) -> Joints:
    """The joints of ``cuts``, pairs ``(section, laminates)`` with the same points and walls: of the
    kind they are in cut ``of``, and left as they are in all where one cut has no room for them. A
    wall long enough in one cut can be a sliver in the next."""
    section = cuts[of][0]
    kinds: Dict[int, Optional[_Kind]] = {}
    for pid in section.points:
        out = [section.tangent(w) * (1.0 if w.start == pid else -1.0) for w in section.walls if pid in (w.start, w.end)]
        kinds[pid] = _joint_kind(np.array(out))
    skip: set = set()
    known = -1
    while len(skip) > known:            # a joint left in one cut lengthens and shortens walls in the others
        known = len(skip)
        for sec, laminates in cuts:
            skip = _crowded(sec, _stacks(sec, laminates), kinds, skip)
    return Joints(kinds, frozenset(skip))


def wall_ends(section, laminates: Mapping[int, WallLaminate], joints: Optional[Joints] = None
              ) -> Dict[int, Tuple[WallEnd, WallEnd]]:
    """``{wall id: (start, end)}`` of a ``MidlineGeometry`` with its walls' laminates.

    ``joints``: take these, which the section shares with its neighbours along a beam
    (``shared_joints``, ``gbt_taper``), in place of its own."""
    stacks = _stacks(section, laminates)
    if joints is None:
        return _ends(section, stacks, _crowded(section, stacks))
    return _ends(section, stacks, set(joints.skip), joints.kinds)
