# anisotropic_section_model/solid/wall_joints.py
"""How walls that shear meet: corners and joints whose angles change as the plies strain.

The laws themselves come from ``solid.wall_corner``. Here they are matched to the corners and joints
of a section, and put to its nodes as extra integration points (``CornerPoint``).

See Also
--------
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.13
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, replace
from functools import lru_cache
from typing import Any, Dict, List, Optional, Self, Sequence, Tuple, Union

import numpy as np

from anisotropic_section_model.solid.elements import gauss
from anisotropic_section_model.solid.material import GeneralSolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.wall_corner import (FREE, SHALLOW, CellWall, CornerLaw, JointLaw, WallPly,
                                                         _to_wall, corner_law, shares)
from anisotropic_section_model.solid.wall_shape import _IN_LINE, _SHEAR, Array, CornerPoint, WallShape, _condensed, _line

__all__ = ["WallJoints"]

#: legs of the 2D joint that gives a sharp corner's law, or a joint's, in wall thicknesses, and
#: its elements along each part of a leg
_LEG, _LEG_ELEMENTS = 8.0, 8
#: stiffness that holds a corner to its law, times the wall's own over a thickness: that of the
#: turn (divided by the turn's angle) and that of the walls' normals. A corner gives by about
#: ``M / (C t^2)`` itself; a much larger value would lock a mode basis, whose fields meet the
#: law only together
_HOLD_TURN, _HOLD_NORMALS = 5.0, 100.0
#: the motion of a joint that stays where it is along the beam (``_along``)
_STILL = (0.0, 0.0)
#: the compliance a joint has at least, as a part of ``1 / (C t^2)`` of its walls
_LEAST_GIVE = 1e-3
#: a wall is a sandwich where the transverse shear modulus of a ply is below this part of its stiffest ply's
_SOFT_CORE = 0.1
#: how many of a wall's elements from a joint on the joint's law looks at, and how many thicknesses of the thickest
#: wall it looks along them. Longer walls would bring only round-off into the law
_PIECES, _REACH = 3, 15.0
#: Gauss's two points through a ply
_TWO = (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0))


def _joint_mesh(joint: Sequence[CellWall], inward: Sequence[bool], leg: float, laminates) -> Optional[SectionMesh]:
    """The 2D joint of walls ``leg`` long that leave the origin, with the shapes of their ``laminates`` and
    the stiffness of the plies of ``joint``, each wall drawn the way it runs. The elements are smallest
    near the joint; the first cut is far enough out for a wall to stand on another's face. ``None`` where the walls
    do not mesh without ties or lie inside each other: the mesh's own warnings name points and walls of this small section
    that the user does not have, so the caller says it."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall

    cut = 2.0 * max(float(np.abs(lam.interfaces).max()) for lam in laminates)
    ends = [0.0, *(x for x in (cut, 2.4 * cut) if x < 0.7 * leg), leg]
    points: Dict[int, Tuple[float, float]] = {1: (0.0, 0.0)}
    walls: List[Any] = []
    for k, (out, into) in enumerate(zip([w.out for w in joint], inward)):
        ids = [1]
        for x in ends[1:]:
            points[len(points) + 1] = (x * float(np.cos(out)), x * float(np.sin(out)))
            ids.append(len(points))
        for a, b in zip(ids, ids[1:]):
            walls.append(MidlineWall(len(walls) + 1, *((b, a) if into else (a, b)), k + 1))
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="the walls at section points .* are tied there", category=UserWarning)
        warnings.filterwarnings("error", message="walls lie inside each other", category=UserWarning)
        try:
            mesh = SectionMesh.from_thin_walled(MidlineGeometry(points, walls), {k + 1: lam for k, lam in enumerate(laminates)},
                                                elements_along=_LEG_ELEMENTS, accept_overlap=True)
        except UserWarning:
            return None
    if mesh.ties:
        return None
    return replace(mesh, **_ply_materials(mesh, joint, inward))


def _ply_materials(mesh: SectionMesh, joint: Sequence[CellWall], inward: Sequence[bool]) -> Dict[str, Any]:
    """The fields that give the plies of a small ``mesh`` of ``joint`` the stiffness the walls have, in wall axes."""
    of = [[p.reversed() for p in w.plies] if into else w.plies for w, into in zip(joint, inward)]
    first = np.cumsum([0, *(len(plies) for plies in of)])
    assert mesh.plies is not None
    return {"theta": [0.0] * len(mesh.elements),
            "material_ids": [int(first[k - 1]) + ply for k, ply in mesh.plies],  # type: ignore[misc]
            "materials": {int(first[k]) + i: GeneralSolidMaterial(p.stiffness)
                          for k, plies in enumerate(of) for i, p in enumerate(plies)}}


def _law(turn: float, A: Sequence[WallPly], B: Sequence[WallPly], laminates, forward,
         pieces: Sequence[Sequence[float]], order: int, known: Dict[Any, Any]) -> Union[CornerLaw, JointLaw]:
    """The law of a corner of walls ``A`` and ``B``, given as the path runs; ``forward`` says of each whether
    it is drawn that way. ``pieces`` are the walls' elements from there on (``_pieces``)."""
    from anisotropic_section_model.solid.wall_joint_cell import matched_law

    if abs(turn) < SHALLOW:
        return corner_law(turn, A, B)
    leg = _LEG * max(sum(p.high - p.low for p in w) for w in (A, B))
    walls = [CellWall(np.pi, [p.reversed() for p in A]), CellWall(turn, B)]
    inward = (forward[0], not forward[1])
    return matched_law(leg, walls, laminates, inward, pieces, False, order, None, known)


def _joint_stiffness(law: JointLaw, jumps: Array, bend: float) -> Array:
    """The stiffness of a joint on ``(turns, q, h)``: its turns against each other, the shear flows and the
    slips ``h`` that the hoop forces make, both read from the strains of the walls' end elements.

    The joint's complementary energy is ``q . h + 1/2 q . shear_slips q + M . flow q + 1/2 M . compliance M``. Its derivatives
    by the forces are jumps between the walls' ends, and an end element, which has no jump, spreads one over
    its length and reads a force from it, ``jumps`` for a unit one, that is not there. The forces are therefore
    those read less those of the jumps, and what is left after they are eliminated is the
    stiffness (R2 (R2.24b)). It is not positive: a joint may well be stiffer than the walls drawn through it.
    ``bend`` is the scale of the walls' stiffness against bending over a thickness."""
    m = law.flow.shape[0]
    slip = np.kron(np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(m))
    slip[:m, :m] = law.shear_slips
    # with the forces r = v - jumps a and the jumps a = slip r + turn^T M
    size = 1.0 / np.sqrt(np.maximum(np.diag(jumps), 1e-12 * np.diag(jumps).max()))
    scale = np.concatenate([size, 1.0 / size])
    H = np.block([[jumps, np.eye(2 * m)], [np.eye(2 * m), -slip]])
    H = np.linalg.inv(H * np.outer(scale, scale)) * np.outer(scale, scale)
    own, cross, back = H[:2 * m, :2 * m], H[:2 * m, 2 * m:], H[2 * m:, 2 * m:]
    turn = np.hstack([law.flow, np.zeros((m, m))])
    give = law.compliance + turn @ back @ turn.T
    w, V = np.linalg.eigh(0.5 * (give + give.T))
    least = _LEAST_GIVE / bend
    spring = (V / np.where(np.abs(w) < least, np.where(w < 0.0, -least, least), w)) @ V.T
    reads = np.hstack([np.eye(m), -turn @ cross.T])
    out = reads.T @ spring @ reads
    out[m:, m:] -= own
    return np.asarray(0.5 * (out + out.T))


def _along(drift: Tuple[float, float]) -> Array:
    """What takes strains in wall axes to the axes of a joint that moves by ``drift`` along the wall and across it per unit length
    of the beam (6, 6), to first order (R2 (R2.25a))."""
    s, n = drift
    T = np.eye(6)
    T[0, 5], T[1, 5], T[5, 0], T[5, 1], T[4, 3], T[3, 4] = s, -s, -2.0 * s, 2.0 * s, s, -s
    T[0, 4], T[2, 4], T[4, 0], T[4, 2], T[5, 3], T[3, 5] = n, -n, -2.0 * n, 2.0 * n, n, -n
    return T


@lru_cache(maxsize=None)
def _past_jumps(n: int) -> Tuple[Tuple[float, float], ...]:
    """``(xi, weight)`` that read a strain at the end ``xi = 1`` of an element whose strain is a polynomial with ``n``
    coefficients, without the part of it that is a jump at either end spread over the element (R2 (R2.24h)).

    A jump at an end spreads as the polynomial that gives the end's value of any other in an integral with it. So a weight
    that is zero at the ends does not see it. It reads a strain that is uniform, and from ``n = 4`` one that is linear, as it
    is at the end; for ``n = 2`` only the jump at this end is left out, and for ``n = 1`` none."""
    x, w = gauss(n)
    powers = np.vander(x, n, increasing=True)
    rows = [(w @ powers, 1.0), (np.ones(n), 0.0), ((-1.0) ** np.arange(n), 0.0), ((w * x) @ powers, 1.0)][:n]
    c = np.linalg.lstsq(np.array([a for a, _ in rows]), np.array([b for _, b in rows]), rcond=None)[0]
    return tuple((float(a), float(b)) for a, b in zip(x, w * (powers @ c)))


@dataclass
class WallJoints(WallShape):
    """The corners and joints of a ``WallMesh``."""

    def _wall_plies(self, stack: Sequence[int], xi: float = 0.0, above: float = 0.0) -> List[WallPly]:
        """The plies of a wall at ``xi``, with their heights from the line ``above`` its reference line."""
        return [WallPly(self._ply_stiffness(e), *(z - above for z in self._faces(e, xi))) for e in stack]

    def _rise(self, j: int) -> float:
        """Height of the joint of wall node ``j`` above the wall's reference line."""
        return float(-self.offsets[j] @ self.nodes[2 * j + 1]) if self.offsets.size else 0.0

    #: whether no joint is to have more than bonds, so that none misses its law
    _bonds_only = False

    def _corner_laws(self, smooth) -> None:
        """The law of every corner of two walls that turns, except at the points ``smooth``: the path runs
        along the first wall into the corner and along the second out of it."""
        sharp = []
        for point, ends in self._wall_ends().items():
            if len(ends) == 2 and point not in smooth and abs(np.sin(self._turn(ends))) >= _IN_LINE:   # else in line, or folded back
                law = self.corner_laws[point] = self._corner_law(ends)
                if isinstance(law, JointLaw) and not law.solid:
                    sharp.append(point)
        if sharp and not self._bonds_only:
            warnings.warn(f"section {self.section_id}: the corners at the points {sharp} keep their angles in spite of "
                          "corners='straining': they are so sharp that the 2D section of the corner overlaps itself (R2 section 3.13)",
                          UserWarning, stacklevel=3)

    def _corner_law(self, ends) -> Union[CornerLaw, JointLaw]:
        from anisotropic_section_model.thin_walled import WallLaminate

        turn, (la, lb) = round(self._turn(ends), 12), self._laminates_at(ends)
        # walls that end where their mid-planes meet have the law of a corner drawn by those
        (A, xa, up), (B, xb, other) = ((self._wall_plies(stack, xi, self._rise(j)), xi, self._rise(j)) for j, stack, xi in ends)
        pieces = self._pieces(ends) if abs(turn) >= SHALLOW else ()
        key = ("corner", turn, xa, xb, *(tuple(p.key() for p in plies) for plies in (A, B)), pieces)
        if key not in self._known:
            drawn = [WallLaminate(lam.lcm_plies, lam.shear_correction, lam.offset - h) if h else lam
                     for lam, h in ((la, up), (lb, other))]
            self._known[key] = _law(turn, A if xa > 0.0 else [p.reversed() for p in A], B if xb < 0.0 else [p.reversed() for p in B],
                                    drawn, (xa > 0.0, xb < 0.0), pieces, self._own(ends[0][1][0]) // 2 - 1, self._known)
        return self._known[key]

    def _laminates_at(self, ends) -> List[Any]:
        wall_of = self._wall_of()
        return [self.ends[wall_of[j]][int(xi > 0.0)] for j, _, xi in ends]

    def _find_joint_laws(self) -> None:
        """The law of every joint of three walls, each from the joint solved as a small 2D section.
        One whose 2D section does not mesh without ties keeps its angles, and one of more walls stays rigid, each with a warning."""
        rigid, bonded = [], []
        for point, ends in self._wall_ends().items():
            law = self._joint_law(ends) if len(ends) == 3 else None
            if law is not None:
                self.joint_laws[point] = law
                if not law.solid:
                    bonded.append(point)
            elif len(ends) > 2:
                rigid.append(point)
        if rigid:
            warnings.warn(f"section {self.section_id}: the joints of four or more walls at the points {rigid} keep their angles in "
                          "spite of corners='straining', and walls whose plies carry shear beside their line lose shear stiffness there "
                          "(R2 section 3.17, D6 SM-040)", UserWarning, stacklevel=3)
        if bonded and not self._bonds_only:
            warnings.warn(f"section {self.section_id}: the joints of three walls at the points {bonded} keep their angles in spite of "
                          "corners='straining': no small 2D section can be drawn where no two walls run on in one line, where "
                          "two in line have different plies, or where a thick wall leans (R2 section 3.17)", UserWarning, stacklevel=3)

    def _start(self, j: int, out: Array) -> float:
        """How far along its line, going ``out``, the wall of end node ``j`` starts from its joint."""
        v = self.offsets[j] if self.offsets.size else np.zeros(2)
        return round(float(v @ v / (v @ out)), 12) if v.any() else 0.0

    def _joint_law(self, ends) -> Optional[JointLaw]:
        from anisotropic_section_model.solid.wall_joint_cell import matched_law

        angles, inward = self._angles(ends), [xi > 0.0 for _, _, xi in ends]
        plies = [[p.reversed() for p in self._wall_plies(stack, xi)] if xi > 0.0 else self._wall_plies(stack, xi)
                 for _, stack, xi in ends]
        starts = [self._start(j, -np.sign(xi) * self._direction(stack[0], xi)) for j, stack, xi in ends]
        pieces, faces = self._pieces(ends), bool(self.offsets.any())
        key = ("joint", angles, tuple(inward), tuple(starts), *(tuple(p.key() for p in wall) for wall in plies), pieces, faces)
        if key not in self._known:
            walls = [CellWall(a, p, b) for a, p, b in zip(angles, plies, starts)]
            leg = _LEG * max(w.faces[1] - w.faces[0] for w in walls)
            laminates, through = self._laminates_at(ends), self._runs_through(angles)
            self._known[key] = matched_law(leg, walls, laminates, inward, pieces, faces, self._own(ends[0][1][0]) // 2 - 1,
                                           through, self._known)
        return self._known[key]

    @staticmethod
    def _runs_through(angles: Sequence[float]) -> Optional[Tuple[int, int, float]]:
        """The two walls, of those that leave a joint at ``angles``, that run on through it, and the angle they turn by."""
        pairs = [(float(np.angle(np.exp(1j * (angles[j] - angles[i] - np.pi)))), i, j)
                 for i in range(len(angles)) for j in range(i + 1, len(angles))]
        turn, i, j = min(pairs, key=lambda p: abs(p[0]))
        return (i, j, turn) if abs(turn) < SHALLOW else None

    def _pieces(self, ends) -> Tuple[Tuple[float, ...], ...]:
        """The lengths of the elements along each wall of a joint, from the joint on as far as the joint is felt."""
        reach = _REACH * max(self._thickness(stack, xi) for _, stack, xi in ends)
        first = {int(s): stack[0] for s, stack in self._stacks().items()}
        out = []
        for _, stack, xi in ends:
            station, lengths = int(self.stations[stack[0]]), []  # type: ignore[index]
            row = 0 if xi > 0.0 else -2
            while True:
                own = self.elements[first[station]][:self._own(first[station])]
                lengths.append(round(float(np.linalg.norm(self.nodes[own[-2]] - self.nodes[own[0]])), 12))
                station -= int(np.sign(xi))
                far = self.elements[first[station]] if station in first else None
                if len(lengths) == _PIECES or sum(lengths) > reach or far is None or own[row] not in (far[0], far[self._own(first[station]) - 2]):
                    break
            out.append(tuple(lengths))
        return tuple(out)

    def _with(self, **changes) -> Self:
        """This mesh with some fields changed, and what follows from its plies and its walls' directions: the
        shear factors and the laws of its corners and joints."""
        out = replace(self, **changes, _leaning=None)
        out._find_shear_scales()
        ends = out._wall_ends()
        out.corner_laws = {point: out._corner_law(ends[point]) for point in self.corner_laws}
        out.joint_laws = {}
        for point in self.joint_laws:
            law = out._joint_law(ends[point])
            assert law is not None                            # as at this station
            out.joint_laws[point] = law
        return out

    def _refuse_tapered_sandwich_joints(self) -> None:
        """What a taper does at a sharp corner or a joint with a law is wrong where a wall is a sandwich (D6 SM-045)."""
        def soft(stack: Sequence[int]) -> bool:
            shear = [self._ply_stiffness(e)[4, 4] for e in stack]
            return bool(min(shear) < _SOFT_CORE * max(shear))

        ends = self._wall_ends()
        points = [point for point, law in self._held() if isinstance(law, JointLaw) and any(soft(stack) for _, stack, _ in ends[point])]
        if points:
            raise NotImplementedError(f"section {self.section_id}: corners='straining' does not give a tapered section with sandwich walls at "
                                      f"sharp corners or joints, as at the points {points}: what the taper changes comes out wrong "
                                      "there (D6 SM-045). Use corners='rigid' or a 2D mesh, SectionMesh.from_thin_walled")

    def _with_rigid_corners(self) -> "SectionMesh":
        if not (self.corner_laws or self.joint_laws):
            return self
        return replace(self, corner_laws={}, joint_laws={}, thickens=False, _leaning=None)

    def with_tilt(self, tilt: Optional[Sequence[float]]) -> "SectionMesh":
        """The same mesh with the plies' tilts ``tilt`` (degrees, one per element, or ``None``)."""
        return self._with(tilt=None if tilt is None else list(tilt))

    def loss_neighbours(self) -> Optional[Tuple[float, SectionMesh, SectionMesh]]:
        """``(h, plus, minus)``: this mesh with the moduli ``C + h C''`` and ``C - h C''``. A wall's thickness
        and its corners follow the plies' moduli, so the loss is what these change."""
        if not self.has_damping:
            return None
        both = {i: (m.stiffness(), m.loss_stiffness()) for i, m in self.materials.items()}
        h = 1e-3 / max(float(np.abs(Cd).max() / np.abs(C).max()) for C, Cd in both.values())
        plus, minus = (self._with(materials={i: GeneralSolidMaterial(C + s * h * Cd, m.rho) for (i, (C, Cd)), m in
                                             zip(both.items(), self.materials.values())}) for s in (1.0, -1.0))
        return h, plus, minus

    def angle_stiffness_rates(self, rates: Array) -> Array:
        step = 1e-2 / float(np.abs(rates).max())              # degrees
        plus, minus = (self._turned(rates, s * step) for s in (1.0, -1.0))
        return np.array([(plus.element_stiffness(e) - minus.element_stiffness(e)) / (2.0 * step) for e in range(len(self.elements))])

    def _turned(self, rates: Array, step: float, **changes) -> Self:
        """This mesh with its plies' angles and tilts changed by ``step`` times their ``rates`` (n_elements, 2)."""
        return self._with(theta=[t + step * r for t, r in zip(self.theta, rates[:, 0])],
                          tilt=[self.tilt_of(e) + step * r for e, r in enumerate(rates[:, 1])] if rates[:, 1].any() else self.tilt, **changes)

    def _end_strains(self, stack: Sequence[int], xi: float, rates, taper=None,
                     flow: bool = False, drift: Tuple[float, float] = _STILL) -> Tuple[Array, Array, Array]:
        """``(Z, B, N_x)`` rows (3, ...) of a wall's mean strains ``(xx, ss, xs)`` at its end, with
        ``flow`` the forces ``(N_ss, N_xs)`` in place of the last two, all in the axes of a joint that moves by ``drift`` (``_along``).
        With ``taper`` the strains take in the points' drift along the beam (``_taper_point``)."""
        reads = self._end_reads(stack, xi, flow, drift)
        parts = [[H @ op for op in self._ply_strains(e, xi, eta, rates, taper)] for e, eta, H in reads]
        Z, B, Nx = (sum(rows[1:], rows[0]) for rows in zip(*parts))
        return Z, B, Nx

    def _own_shear(self, stack: Sequence[int], e: int) -> Array:
        """What takes the strains of the wall ``stack`` to those of its ply ``e`` (6, 6): its transverse shear strains are those
        of a transverse shear stress that is uniform through the wall, small in the faces of a sandwich."""
        block = np.ix_(_SHEAR, _SHEAR)
        thick = [float(np.ptp(self.heights[k])) for k in stack]
        stress = sum(t * self._wall_stiffness(k)[block] for t, k in zip(thick, stack)) / sum(thick)
        ply = _condensed(WallPly(self._ply_stiffness(e), *self.heights[e]), np.eye(2))[block]
        out = np.eye(6)
        out[block] = np.linalg.solve(ply, stress)
        return out

    def _drift(self, stack: Sequence[int], xi: float, taper: Optional[Array]) -> Tuple[float, float]:
        """How fast a joint moves along and across the wall that ends there, going down a tapered beam. The joint's law holds
        along its own line (R2 (R2.25a))."""
        if taper is None:
            return _STILL
        rows = self.elements[stack[0]][:self._own(stack[0])]
        rate, t = taper[rows[-2] if xi > 0.0 else rows[0]], self._direction(stack[0], xi)
        return float(rate @ t), float(rate @ [-t[1], t[0]])

    def _end_reads(self, stack: Sequence[int], xi: float, flow: bool = False, drift: Tuple[float, float] = _STILL) -> List[Tuple[int, float, Array]]:
        """``(element, eta, H (3, 6))`` at the points through a wall's end whose strains (wall axes) make up
        ``_end_strains``, the sum of ``H`` times them."""
        out, height = [], 0.0
        for e in stack:
            lo, hi = self._faces(e, xi)
            w = 0.5 * (hi - lo)
            C = self._wall_stiffness(e) if flow else np.eye(6)
            read = np.vstack([np.eye(6)[0], C[1], C[5]])
            if drift != _STILL:
                read = read @ _along(drift) @ self._own_shear(stack, e)
            out += [(e, eta, w * read) for eta in _TWO]
            height += 2.0 * w
        scale = np.array([1.0, *(2 * [height if flow else 1.0])])[:, None] / height
        return [(e, eta, scale * H) for e, eta, H in out]

    def _corner_reads(self, stack: Sequence[int], xi: float, take: Array, flow: bool = False, drift: Tuple[float, float] = _STILL
                      ) -> List[Tuple[int, float, float, Array]]:
        """A corner point's ``reads`` at a wall's end, where its strain takes ``take`` (6, 3) times
        ``_end_strains``."""
        return [(e, xi, eta, take @ H @ _to_wall(self._angle(e, xi)))
                for e, eta, H in self._end_reads(stack, xi, flow, drift)]

    def _twist_reads(self, stack: Sequence[int]) -> List[Tuple[int, float, float, Array]]:
        """``(element, xi, eta, row (6,))`` whose rows times the strains there (wall axes) add up to the rate at which
        the part of a wall turns along the beam, ``1/2 (d gamma_xn / ds - kappa_xs)``: what the wall's normals do cancels
        in it."""
        own = self._own(stack[0])
        rows = self.elements[stack[0]][:own]
        length = float(np.linalg.norm(self.nodes[rows[-2]] - self.nodes[rows[0]]))
        out = []
        for x, along in [(-1.0, 0.0), *zip(*gauss(own // 2)), (1.0, 0.0)]:
            points = [(e, eta, 0.5 * (hi - lo), 0.5 * (lo + hi) + 0.5 * eta * (hi - lo)) for e in stack
                      for lo, hi in [self._faces(e, x)] for eta in _TWO]
            total = sum(w for *_, w, _ in points)
            middle = sum(w * z for *_, w, z in points) / total
            second = sum(w * (z - middle) ** 2 for *_, w, z in points)
            for e, eta, w, z in points:
                row = np.zeros(6)
                row[4] = 0.0 if along else 0.5 * x * w / (total * length)
                row[5] = -0.25 * along * w * (z - middle) / second
                out.append((e, float(x), eta, row))
        return out

    def _wall_part(self, stack: Sequence[int]) -> Tuple[Array, Array]:
        """The stiffness of the plies ``stack`` of a part of a wall on its unknowns, and the forces of a unit strain
        along the beam."""
        size = 3 * self.elements[stack[0]].size
        X, K, r = self.nodes[self.elements[stack[0]]], np.zeros((size, size)), np.zeros(size)
        for e in stack:
            C = self._wall_stiffness(e)
            for (at, eta), w in zip(*self.element_quadrature(e)):
                Z, B, _ = self._ply_strains(e, at, eta, None)
                CB = w * abs(float(np.linalg.det(self.element_shape(e, at, eta)[1] @ X))) * C @ B
                K += B.T @ CB
                r -= CB.T @ Z[:, 0]
        return 0.5 * (K + K.T), r

    def _moved(self, rates: Array, step: float, angles: Optional[Array] = None) -> Self:
        """The mesh a distance ``step`` further along a tapered beam, its corners' laws with it, and its plies
        turned by their rates ``angles``."""
        nodes = self.nodes + step * rates
        alpha = [float(np.degrees(np.arctan2(*(nodes[conn[self._own(e) - 2]] - nodes[conn[0]])[::-1])))
                 for e, conn in enumerate(self.elements)]
        if angles is not None:
            return self._turned(angles, step, nodes=nodes, alpha=alpha)
        return self._with(nodes=nodes, alpha=alpha)

    @staticmethod
    def _step(taper: Array, angles: Optional[Array]) -> float:
        """The step along the beam for differences of ``_moved`` sections."""
        return 1e-3 / max(float(np.abs(taper).max()), 0.0 if angles is None else 0.1 * float(np.abs(angles).max()), 1e-300)

    def corner_points(self, rates=None, taper=None, turns=None, angles=None) -> List["CornerPoint"]:
        """The corners as points of the strain energy (``_corners``). On a tapered section with the
        rates of their operators along the beam, from the sections a small step either side, where the
        plies have turned by their rates ``angles``."""
        if taper is not None and self.offsets.any():
            self.require("a tapered section whose walls end at each other's faces")
        if taper is not None:
            self._refuse_tapered_sandwich_joints()
        out = self._corners(rates, taper)
        if taper is None:
            return out + self._feet(rates, len(self.elements) + len(out))
        if not out:
            return out
        step = self._step(taper, angles)
        ahead, behind = (self._moved(taper, s * step, angles)._corners(rates) for s in (1.0, -1.0))
        for p, station, q, r in zip(out, self._corners(rates), ahead, behind):
            p.S = np.zeros((p.dofs.size, p.dofs.size))
            at = 0
            for e in p.stacks:
                block = (turns or {}).get(e)
                n = 3 * self.elements[e].size
                if block is not None:
                    p.S[at:at + n, at:at + n] = block
                at += n
            p.B0 = station.B
            p.B = p.B + p.Nx @ p.S
            Z_x, B_x, N_x, C_x = ((getattr(q, k) - getattr(r, k)) / (2.0 * step) for k in ("Z", "B", "Nx", "C"))
            p.own_rates = (Z_x, B_x + p.B0 @ p.S, N_x + p.Nx @ p.S, 0.0)
            p.C_x = p.C0_x = C_x
        return out

    def _held(self) -> List[Tuple[int, Union[CornerLaw, JointLaw]]]:
        """``(section point, law)`` of every corner and joint that changes its angles, in the order of their
        points of the strain energy."""
        return [*self.corner_laws.items(), *self.joint_laws.items()]

    def _corners(self, rates=None, taper=None) -> List["CornerPoint"]:
        """The corners and joints as points of the strain energy (R2 section 3.13): the turn at the
        corner less what the walls' strains give it, on the corner's own compliance."""
        ends = self._wall_ends()
        out: List[CornerPoint] = []
        for point, law in self._held():
            first = len(self.elements) + len(out)
            if isinstance(law, JointLaw):
                out += self._joint_points(ends[point], law, first, rates, taper)
            else:
                out.append(self._shallow_point(ends[point], law, first, rates, taper))
        return out

    def _shallow_point(self, pair, law: CornerLaw, number: int, rates, taper) -> "CornerPoint":
        """A step of a gradual turn (R2 (R2.23)): the ``ss`` strain is the turn at the corner less what the
        walls' strains give it, the ``xs`` strain the same for the walls' normals, both held to
        zero by a stiffness."""
        conns = [self.elements[stack[0]] for _, stack, _ in pair]
        nodes = np.concatenate(conns)
        Z, B, Nx = np.zeros((6, 6)), np.zeros((6, 3 * nodes.size)), np.zeros((6, 3 * nodes.size))
        bend = shear = 0.0
        reads, normals = [], []
        for k, ((j, stack, xi), G) in enumerate(zip(pair, (law.A, law.B))):
            e0 = stack[0]
            out_of = 1.0 if k else -1.0                       # B less A
            along = -np.sign(xi) * out_of                     # the wall against the path
            size, base = self._own(e0), k * conns[0].size                                  # the wall's own rows
            at = 3 * (base + (size - 1 if xi > 0.0 else 1))                                # the end's director
            ny, nz = self.nodes[2 * j + 1]
            B[1, at + 1:at + 3] += out_of * np.array([-nz, ny])
            self._normal_turn(B[5, 3 * base:3 * (base + size)], (j, stack, xi), out_of, along, law.angle)
            H = 0.5 * G * np.array([1.0, 1.0, along])
            Zs, Bs, Ns = self._end_strains(stack, xi, rates, taper)
            part = slice(3 * base, 3 * (base + conns[k].size))
            for row, h in ((1, H[0]), (5, H[1])):
                Z[row] -= h @ Zs
                B[row, part] -= h @ Bs
                Nx[row, part] -= h @ Ns
            take = np.zeros((6, 3))
            take[1], take[5] = -H[0], -H[1]
            reads.append(self._corner_reads(stack, xi, take))
            normals += [at, at + 1, at + 2]
            t = self._thickness(stack, xi)
            C = self._wall_stiffness(e0)
            bend, shear = max(bend, C[1, 1] * t * t), max(shear, C[5, 5] * t * t)
        stiffness = np.zeros((6, 6))
        stiffness[1, 1] = _HOLD_TURN / abs(law.angle) * bend
        stiffness[5, 5] = _HOLD_NORMALS * shear
        dofs = (3 * nodes[:, None] + np.arange(3)[None, :]).ravel()
        out = CornerPoint(number, dofs, Z, B, Nx, stiffness, np.zeros(nodes.size))
        out.stacks = [stack[0] for _, stack, _ in pair]
        out.reads, out.turns, out.normals, out.holds = reads, [1, 5], normals, True
        return out

    def _joint_points(self, ends, law: JointLaw, first: int, rates, taper) -> List["CornerPoint"]:
        """A sharp corner, or a joint of three or more walls, as points of the strain energy (R2
        (R2.24a)): the turn of each wall against the first less what the strain along the beam and the walls'
        shear flows give it, on the springs of the joint's own compliance; the slip under the walls'
        hoop forces; and the turn of the normals of two walls that run through against each other."""
        conns = [self.elements[stack[0]] for _, stack, _ in ends]
        nodes = np.concatenate(conns)
        base = np.concatenate([[0], np.cumsum([c.size for c in conns])])
        dofs = (3 * nodes[:, None] + np.arange(3)[None, :]).ravel()
        n = len(ends)
        to_flow, bend, shear = np.linalg.pinv(shares(n)), 0.0, 0.0
        turns, flows, hoops = (slice(i * (n - 1), (i + 1) * (n - 1)) for i in range(3))
        Z, B, Nx = np.zeros((6, 6)), np.zeros((6, dofs.size)), np.zeros((6, dofs.size))
        jumps = np.zeros((2 * (n - 1),) * 2)
        reads, normals = [], []
        for k, (j, stack, xi) in enumerate(ends):
            away = -np.sign(xi)                               # the wall going out against the way it is drawn
            side, part = shares(n)[k], slice(3 * base[k], 3 * base[k + 1])
            at = 3 * (base[k] + (self._own(stack[0]) - 1 if xi > 0.0 else 1))
            ny, nz = self.nodes[2 * j + 1]
            B[turns, at + 1:at + 3] += np.outer(side, [-nz, ny])
            axial = law.axial / n
            drift = self._drift(stack, xi, taper)
            if taper is not None:                             # the turn about the joint's own line
                B[turns, at] += side * drift[0]
                to = 3 * (base[k] + (self._own(stack[0]) - 2 if xi > 0.0 else 0))
                Nx[turns, to + 1:to + 3] += drift[1] * np.outer(side, [nz, -ny])
            ops = self._end_strains(stack, xi, rates, taper, True, drift)
            for to, op in zip((Z, B[:, part], Nx[:, part]), ops):
                to[turns] -= np.outer(axial, op[0])
                to[flows] += np.outer(to_flow[:, k] * away, op[2])
                to[hoops] += np.outer(law.slips[:, k], op[1]) + np.outer(law.axial_slips / n, op[0])
            take = np.zeros((6, 3))
            take[turns, 0], take[flows, 2], take[hoops, 1] = -axial, to_flow[:, k] * away, law.slips[:, k]
            take[hoops, 0] = law.axial_slips / n
            own = self._corner_reads(stack, xi, take, True, drift)
            # the rate at which the walls turn along the beam, all alike
            by = np.zeros(6)
            by[turns], by[hoops] = -law.twist / n, law.twist_slips / n
            for e, x, eta, row in self._twist_reads(stack):
                H = np.outer(by, row)
                for to, op in zip((Z, B[:, part], Nx[:, part]), self._ply_strains(e, x, eta, rates, taper)):
                    to += H @ op
                own.append((e, x, eta, H @ _to_wall(self._angle(e, x))))
            reads.append(own)
            normals += [at, at + 1, at + 2]
            # along the joint's own line the walls are those of a straight beam
            still = ops[1] if taper is None else self._end_strains(stack, xi, rates, None, True)[1]
            G = np.vstack([np.outer(to_flow[:, k] * away, still[2]), np.outer(law.slips[:, k], still[1])])
            jumps += G @ np.linalg.pinv(self._wall_part(stack)[0], rcond=1e-11, hermitian=True) @ G.T
            t = self._thickness(stack, xi)
            C = self._wall_stiffness(stack[0])
            bend, shear = max(bend, C[1, 1] * t * t), max(shear, C[5, 5] * t * t)

        def point(Z: Array, B: Array, Nx: Array, stiffness: Array) -> None:
            out.append(CornerPoint(first + len(out), dofs, Z, B, Nx, stiffness, np.zeros(nodes.size)))
            out[-1].stacks = [stack[0] for _, stack, _ in ends]
            out[-1].normals = normals

        out: List[CornerPoint] = []
        size = 3 * (n - 1)
        stiffness = np.zeros((6, 6))
        stiffness[:size, :size] = _joint_stiffness(law, jumps, bend)
        point(Z, B, Nx, stiffness)
        out[0].reads, out[0].turns, out[0].is_law = reads, list(range(n - 1)), True
        if law.through is not None:
            i, j, angle = law.through
            B = np.zeros((6, dofs.size))
            for k, out_of in ((i, -1.0), (j, 1.0)):
                along = -np.sign(ends[k][2]) * out_of
                self._normal_turn(B[5, 3 * base[k]:3 * base[k + 1]], ends[k], out_of, along, angle)
            stiffness = np.zeros((6, 6))
            stiffness[5, 5] = _HOLD_NORMALS * shear
            point(np.zeros((6, 6)), B, np.zeros((6, dofs.size)), stiffness)
            out[-1].turns, out[-1].holds = [5], True
        Z, B, Nx, reads, count = self._bonds(ends, law, base, rates, taper)
        point(Z, B, Nx, np.diag(np.where(np.arange(6) < count, _HOLD_NORMALS * shear, 0.0)))
        out[-1].reads, out[-1].turns, out[-1].normals = reads, list(range(count)), normals
        out[-1].bonds = out[-1].holds = True
        return out

    def _bonds(self, ends, law: JointLaw, base: Array, rates, taper):
        """What keeps the normals of the walls that end at a joint with the walls they are bonded to (R2 (R2.24g)): the
        strains ``(Z, B, N_x)``, the ``reads`` they come from, and how many there are. A normal lies along the walls
        beside it, so its turn along the beam is the slope of the axial displacement there, which the strain
        ``gamma_xs`` of those walls gives."""
        n, through = len(ends), law.through[:2] if law.through else ()
        bound = [k for k in range(n) if k not in through]
        size = 3 * int(base[-1])
        Z, B, Nx = np.zeros((6, 6)), np.zeros((6, size)), np.zeros((6, size))
        reads = []
        along = [self._direction(stack[0], xi) for _, stack, xi in ends]
        for m, (_, stack, xi) in enumerate(ends):
            take = np.zeros((6, 6))                           # of the mean strains in wall axes
            for row, k in enumerate(bound):
                normal = np.array([-along[k][1], along[k][0]])
                beside = through or [i for i in range(n) if i != k]
                share = [1.0 / (float(along[i] @ normal) * len(beside)) for i in beside]
                if m == k:
                    take[row, 4] = 1.0
                    take[row, 5] = sum(f * float(along[i] @ along[k]) for f, i in zip(share, beside))
                elif m in beside:
                    take[row, 5] = -share[list(beside).index(m)]
            own = []
            part = slice(3 * base[m], 3 * base[m + 1])
            for e in stack:
                weight = 0.5 * float(np.ptp(self._faces(e, xi))) / self._thickness(stack, xi)
                # gamma_xn at the end, gamma_xs without the joint's own slip
                at = [(xi, 1.0, 0.0), *((x * float(np.sign(xi)), 0.0, w) for x, w in _past_jumps(self._own(e) // 2 - 1))]
                for eta in _TWO:
                    for x, across, share_xs in at:
                        H = weight * take * [0.0, 0.0, 0.0, 0.0, across, share_xs] @ _along(self._drift(stack, xi, taper))
                        for to, op in zip((Z, B[:, part], Nx[:, part]), self._ply_strains(e, x, eta, rates, taper)):
                            to += H @ op
                        own.append((e, x, eta, H @ _to_wall(self._angle(e, x))))
            reads.append(own)
        return Z, B, Nx, reads, len(bound)

    def _between_points(self, e: int, xi: float, eta: float, values: Array) -> Array:
        """``values`` (n, ...) at the quadrature points of element ``e``, in their order, read at ``xi`` along it and at
        the points' own ``eta``."""
        x = gauss(self._own(e) // 2)[0]
        along = np.array([np.prod([(xi - b) / (a - b) for b in x if b != a]) for a in x])
        return np.asarray(along @ values[int(eta > 0.0):2 * x.size:2])

    def _normal_turn(self, row: Array, end, out_of: float, along: float, angle: float) -> None:
        """Add a wall's part of the turn of the normals along the beam at a corner (R2.23)."""
        j, stack, xi = end
        size = self._own(stack[0])
        powers = np.arange(size // 2)
        slope = (powers * xi ** np.maximum(powers - 1, 0)) @ _line(size // 2 - 1)[1]
        X = self.nodes[self.elements[stack[0]][0:size:2]]
        slope /= float(np.linalg.norm(slope @ X))
        row[3 * (size - 1 if xi > 0.0 else 1)] += out_of * along
        slope = np.tan(0.5 * angle) * along * slope
        row[0:3 * size:6] += slope
        row[3:3 * size:6] += self._rise(j) * slope

    def _feet(self, rates, first: int) -> List["CornerPoint"]:
        """The feet of walls that end on a face, as points of the strain energy numbered on from
        ``first``: under its width a foot keeps the wall it stands on from shearing (``grips``)."""
        from anisotropic_section_model.solid.section_analysis import _curved, _operators

        out: List[CornerPoint] = []
        under: Dict[int, Tuple[int, float]] = {}
        for joint, wall_ends in (self._wall_ends() if self.grips else {}).items():
            if joint in self.grips:
                n = np.array(self.grips[joint][0])
                # the wall whose normal is the foot's, or nearest to it where the foot hangs from a point beside
                off = [round(1.0 - abs(float(n @ self.nodes[2 * j + 1])), 9) for j, _, _ in wall_ends]
                _, stack, at = wall_ends[off.index(min(off))]
                under[joint] = (stack[0], at)
        for joint, (normal, grip) in self.grips.items():
            e, xi = under[joint]
            conn = self.elements[e]
            N, dN = self.element_shape(e, xi, 0.0)
            y, z = N @ self.nodes[conn]
            dN = np.linalg.solve(dN @ self.nodes[conn], dN)
            Z, B, Nx = _operators(y, z, N, dN)
            if rates is not None:
                Z, B, Nx = _curved(y, z, N, dN, Z, B, Nx, rates)[:3]
            across = np.array([normal[1], normal[0]])              # gamma_xn of (gamma_xz, gamma_xy)
            C = np.zeros((6, 6))
            C[4:, 4:] = grip * np.outer(across, across)
            dofs = (3 * conn[:, None] + np.arange(3)[None, :]).ravel()
            out.append(CornerPoint(first + len(out), dofs, Z, B, Nx, C, np.zeros(conn.size)))
            out[-1].stacks, out[-1].reads = [e], [[(e, xi, 0.0, np.eye(6))]]
        return out

    def corner_free_strains(self, free_strains: Array, points: Sequence[Any]) -> Array:
        """The corners' own turn under the plies' free strains, each ply's mean through its
        thickness at the wall's end (R2 (R2.24)), as the free strain of ``corner_points``."""
        ends = self._wall_ends()
        held = self._held()
        size = [1 if isinstance(law, CornerLaw) else 2 + int(law.through is not None)
                for _, law in held]
        out = np.zeros((sum(size) + len(self.grips), 6))
        if not held:
            return out
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)

        def ply(e: int, xi: float, along: float) -> Array:
            """The mean ``FREE`` strains of ply ``e`` at its end, the wall seen the other way if ``along < 0``."""
            at = first[e] + (2 * (self._own(e) // 2 - 1) if xi > 0.0 else 0)
            to_wall = _to_wall(self._angle(e, xi))[FREE]
            return np.asarray(to_wall @ free_strains[at:at + 2].mean(axis=0) * [1.0, 1.0, 1.0, along])

        def forces(stack: Sequence[int], xi: float) -> Array:
            """``(N_ss, N_xs)`` that would hold the free strains of the wall's plies at its end, going out."""
            return sum((self._wall_stiffness(e)[np.ix_([1, 5], FREE)] @ ply(e, xi, 1.0) * float(np.ptp(self._faces(e, xi)))
                        for e in stack), np.zeros(2)) * [1.0, -np.sign(xi)]

        for at, (point, law) in zip(np.cumsum([0, *size]), held):
            if isinstance(law, CornerLaw):
                for k, ((_, stack, xi), own) in enumerate(zip(ends[point], (law.free_A, law.free_B))):
                    for i, e in enumerate(stack):
                        out[at, [1, 5]] += own[:, i] @ ply(e, xi, np.sign(xi) * (-1.0 if k else 1.0))   # along the path
                continue
            n = len(ends[point])
            for k, ((_, stack, xi), own, slip) in enumerate(zip(ends[point], law.free, law.free_slips)):
                hoop, flow = forces(stack, xi)
                for i, e in enumerate(stack):
                    out[at, :n - 1] += own[:, i] @ ply(e, xi, -np.sign(xi))
                    out[at, 2 * n - 2:3 * n - 3] -= slip[:, i] @ ply(e, xi, -np.sign(xi))
                out[at, n - 1:2 * n - 2] += np.linalg.pinv(shares(n))[:, k] * flow
                out[at, 2 * n - 2:3 * n - 3] += law.slips[:, k] * hoop
        return out

    def wall_rates(self, rates: Array) -> Array:
        step = 1e-3 / max(float(np.abs(rates).max()), 1e-300)
        ahead, behind = (self._moved(rates, s * step).alpha for s in (1.0, -1.0))
        turn = np.subtract(ahead, behind)
        return np.asarray((turn - 360.0 * np.round(turn / 360.0)) / (2.0 * step), dtype=np.float64)
