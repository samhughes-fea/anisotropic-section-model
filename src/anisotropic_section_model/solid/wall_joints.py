# anisotropic_section_model/solid/wall_joints.py
"""How walls that shear meet: corners and joints whose angles change as the plies strain.

The laws themselves come from ``solid.wall_corner``. Here they are matched to the corners and joints
of a section, and put to its nodes as extra integration points (``CornerPoint``).

See Also
--------
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.13
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Dict, List, Optional, Self, Sequence, Tuple, Union

import numpy as np

from anisotropic_section_model.solid.material import GeneralSolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.wall_corner import (FREE, SHALLOW, CellWall, CornerLaw, JointLaw, WallPly,
                                                         _to_wall, corner_law, joint_law, shares)
from anisotropic_section_model.solid.wall_shape import _IN_LINE, Array, CornerPoint, WallShape, _condensed, _line
from anisotropic_section_model.thin_walled import TouchingSkins

__all__ = ["WallJoints"]

#: legs of the 2D joint that gives a sharp corner's law, or a joint's, in wall thicknesses, and
#: its elements along each part of a leg
_LEG, _LEG_ELEMENTS = 8.0, 8
#: stiffness that holds a corner to its law, times the wall's own over a thickness: that of the
#: turn (divided by the turn's angle) and that of the walls' normals. A corner gives by about
#: ``M / (C t^2)`` itself; a much larger value would lock a mode basis, whose fields meet the
#: law only together
_HOLD_TURN, _HOLD_NORMALS = 5.0, 100.0
#: the compliance a joint has at least, as a part of ``1 / (C t^2)`` of its walls
_LEAST_GIVE = 1e-3
#: Gauss's two points through a ply
_TWO = (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0))


def _joint_mesh(joint: Sequence[CellWall], inward: Sequence[bool], leg: float, laminates) -> SectionMesh:
    """The 2D joint of walls ``leg`` long that leave the origin, with the shapes of their ``laminates`` and
    the stiffness of the plies of ``joint``, each wall drawn the way it runs. The elements are smallest
    near the joint; the first cut is far enough out for a wall to stand on another's face."""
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
    mesh = SectionMesh.from_thin_walled(MidlineGeometry(points, walls), {k + 1: lam for k, lam in enumerate(laminates)},
                                        elements_along=_LEG_ELEMENTS)
    # the plies' stiffness as the walls have it, in wall axes
    of = [[p.reversed() for p in w.plies] if into else w.plies for w, into in zip(joint, inward)]
    first = np.cumsum([0, *(len(plies) for plies in of)])
    assert mesh.plies is not None
    return replace(mesh, theta=[0.0] * len(mesh.elements),
                   material_ids=[int(first[k - 1]) + ply for k, ply in mesh.plies],  # type: ignore[misc]
                   materials={int(first[k]) + i: GeneralSolidMaterial(p.stiffness)
                              for k, plies in enumerate(of) for i, p in enumerate(plies)})


def _law(turn: float, A: Sequence[WallPly], B: Sequence[WallPly], laminates, forward) -> Union[CornerLaw, JointLaw]:
    """The law of a corner of walls ``A`` and ``B``, given as the path runs; ``forward`` says of each whether
    it is drawn that way."""
    if abs(turn) < SHALLOW:
        return corner_law(turn, A, B)
    leg = _LEG * max(sum(p.high - p.low for p in w) for w in (A, B))
    walls = [CellWall(np.pi, [p.reversed() for p in A]), CellWall(turn, B)]
    return joint_law(_joint_mesh(walls, (forward[0], not forward[1]), leg, laminates), leg, walls)


def _joint_stiffness(flow: Array, give: Array, jumps: Array, bend: float) -> Array:
    """The stiffness of a joint on ``(turns, q, h)``: its turns against each other, the shear flows and the
    slips ``h`` that the hoop forces make, both read from the strains of the walls' end elements.

    The joint's complementary energy is ``q . h + M . flow q + 1/2 M . give M``. Its derivatives by the
    forces are jumps between the walls' ends, and an end element, which has no jump, spreads one over
    its length and reads a force from it, ``jumps`` for a unit one, that is not there. The forces are therefore
    those read less those of the jumps, and what is left after they are eliminated is the
    stiffness (R2 (R2.24b)). It is not positive: a joint may well be stiffer than the walls drawn through it.
    ``bend`` is the scale of the walls' stiffness against bending over a thickness."""
    m = flow.shape[0]
    slip = np.kron(np.array([[0.0, 1.0], [1.0, 0.0]]), np.eye(m))
    # with the forces r = v - jumps a and the jumps a = slip r + turn^T M
    size = 1.0 / np.sqrt(np.maximum(np.diag(jumps), 1e-12 * np.diag(jumps).max()))
    scale = np.concatenate([size, 1.0 / size])
    H = np.block([[jumps, np.eye(2 * m)], [np.eye(2 * m), -slip]])
    H = np.linalg.inv(H * np.outer(scale, scale)) * np.outer(scale, scale)
    own, cross, back = H[:2 * m, :2 * m], H[:2 * m, 2 * m:], H[2 * m:, 2 * m:]
    turn = np.hstack([flow, np.zeros((m, m))])
    give = give + turn @ back @ turn.T
    w, V = np.linalg.eigh(0.5 * (give + give.T))
    least = _LEAST_GIVE / bend
    spring = (V / np.where(np.abs(w) < least, np.where(w < 0.0, -least, least), w)) @ V.T
    reads = np.hstack([np.eye(m), -turn @ cross.T])
    out = reads.T @ spring @ reads
    out[m:, m:] -= own
    return np.asarray(0.5 * (out + out.T))


@dataclass
class WallJoints(WallShape):
    """The corners and joints of a ``WallMesh``."""

    def _wall_plies(self, stack: Sequence[int], xi: float = 0.0, above: float = 0.0) -> List[WallPly]:
        """The plies of a wall at ``xi``, with their heights from the line ``above`` its reference line."""
        return [WallPly(self._ply_stiffness(e), *(z - above for z in self._faces(e, xi))) for e in stack]

    def _rise(self, j: int) -> float:
        """Height of the joint of wall node ``j`` above the wall's reference line."""
        return float(-self.offsets[j] @ self.nodes[2 * j + 1]) if self.offsets.size else 0.0

    def _corner_laws(self, smooth) -> None:
        """The law of every corner of two walls that turns, except at the points ``smooth``: the path runs
        along the first wall into the corner and along the second out of it."""
        for point, ends in self._wall_ends().items():
            if len(ends) == 2 and point not in smooth and abs(np.sin(self._turn(ends))) >= _IN_LINE:   # else in line, or folded back
                self.corner_laws[point] = self._corner_law(ends)

    def _corner_law(self, ends) -> Union[CornerLaw, JointLaw]:
        from anisotropic_section_model.thin_walled import WallLaminate

        turn, (la, lb) = round(self._turn(ends), 9), self._laminates_at(ends)
        # walls that end where their mid-planes meet have the law of a corner drawn by those
        (A, xa, up), (B, xb, other) = ((self._wall_plies(stack, xi, self._rise(j)), xi, self._rise(j)) for j, stack, xi in ends)
        key = ("corner", turn, xa, xb, *(tuple(p.key() for p in plies) for plies in (A, B)))
        if key not in self._known:
            drawn = [WallLaminate(lam.lcm_plies, lam.shear_correction, lam.offset - h) if h else lam
                     for lam, h in ((la, up), (lb, other))]
            self._known[key] = _law(turn, A if xa > 0.0 else [p.reversed() for p in A], B if xb < 0.0 else [p.reversed() for p in B],
                                    drawn, (xa > 0.0, xb < 0.0))
        return self._known[key]

    def _laminates_at(self, ends) -> List[Any]:
        wall_of = self._wall_of()
        return [self.ends[wall_of[j]][int(xi > 0.0)] for j, _, xi in ends]

    def _find_joint_laws(self) -> None:
        """The law of every joint of three walls, each from the joint solved as a small 2D section.
        A joint whose 2D section does not mesh without ties stays rigid."""
        for point, ends in self._wall_ends().items():
            law = self._joint_law(ends) if len(ends) == 3 else None
            if law is not None:
                self.joint_laws[point] = law

    def _start(self, j: int, out: Array) -> float:
        """How far along its line, going ``out``, the wall of end node ``j`` starts from its joint."""
        v = self.offsets[j] if self.offsets.size else np.zeros(2)
        return round(float(v @ v / (v @ out)), 12) if v.any() else 0.0

    def _joint_law(self, ends) -> Optional[JointLaw]:
        angles, inward = self._angles(ends), [xi > 0.0 for _, _, xi in ends]
        plies = [[p.reversed() for p in self._wall_plies(stack, xi)] if xi > 0.0 else self._wall_plies(stack, xi)
                 for _, stack, xi in ends]
        starts = [self._start(j, -np.sign(xi) * self._direction(stack[0], xi)) for j, stack, xi in ends]
        key = ("joint", angles, tuple(inward), tuple(starts), *(tuple(p.key() for p in wall) for wall in plies))
        if key not in self._known:
            walls = [CellWall(a, p, b) for a, p, b in zip(angles, plies, starts)]
            leg = _LEG * max(w.faces[1] - w.faces[0] for w in walls)
            pairs = [(float(np.angle(np.exp(1j * (walls[j].out - walls[i].out - np.pi)))), i, j)
                     for i in range(len(walls)) for j in range(i + 1, len(walls))]
            turn, i, j = min(pairs, key=lambda p: abs(p[0]))
            mesh = _joint_mesh(walls, inward, leg, self._laminates_at(ends))
            self._known[key] = None if mesh.ties else joint_law(mesh, leg, walls, (i, j, turn) if abs(turn) < SHALLOW else None)
        return self._known[key]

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
                     flow: bool = False) -> Tuple[Array, Array, Array]:
        """``(Z, B, N_x)`` rows (3, ...) of a wall's mean strains ``(xx, ss, xs)`` at its end, with
        ``flow`` the forces ``(N_ss, N_xs)`` in place of the last two.
        With ``taper`` the strains take in the points' drift along the beam (``_taper_point``)."""
        reads = self._end_reads(stack, xi, flow)
        parts = [[H @ op for op in self._ply_strains(e, xi, eta, rates, taper)] for e, eta, H in reads]
        Z, B, Nx = (sum(rows[1:], rows[0]) for rows in zip(*parts))
        return Z, B, Nx

    def _end_reads(self, stack: Sequence[int], xi: float, flow: bool = False) -> List[Tuple[int, float, Array]]:
        """``(element, eta, H (3, 6))`` at the points through a wall's end whose strains (wall axes) make up
        ``_end_strains``, the sum of ``H`` times them."""
        out, height = [], 0.0
        for e in stack:
            lo, hi = self._faces(e, xi)
            w = 0.5 * (hi - lo)
            read = np.vstack([np.eye(6)[:1], (self._wall_stiffness(e) if flow else np.eye(6))[[1, 5]]])
            out += [(e, eta, w * read) for eta in _TWO]
            height += 2.0 * w
        scale = np.array([1.0, *(2 * [height if flow else 1.0])])[:, None] / height
        return [(e, eta, scale * H) for e, eta, H in out]

    def _corner_reads(self, stack: Sequence[int], xi: float, take: Array, flow: bool = False
                      ) -> List[Tuple[int, float, float, Array]]:
        """A corner point's ``reads`` at a wall's end, where its strain takes ``take`` (6, 3) times
        ``_end_strains``."""
        return [(e, xi, eta, take @ H @ _to_wall(self._angle(e, xi)))
                for e, eta, H in self._end_reads(stack, xi, flow)]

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

    def _layer(self, stack: Sequence[int], xi: float) -> Array:
        """The turn ``(3,)`` of a wall at its end ``xi``, going out, that the turning of its normals along the
        beam makes near a joint that leaves them free: under a unit strain along the beam, shear flow and
        moment. It falls off within about a thickness, so the elements see a part of it. The joint's
        law has all of it, and that part comes off."""
        wall_of = self._wall_of()
        place = [wall_of[int(conn[0]) // 2] for conn in self.elements]
        stacks = [s for s in self._stacks().values() if place[s[0]] == place[stack[0]]]
        rows = sorted({int(r) for s in stacks for r in self.elements[s[0]][:self._own(s[0])]})
        where = {r: 3 * i for i, r in enumerate(rows)}
        K, load = np.zeros((3 * len(rows),) * 2), np.zeros((3 * len(rows), 3))
        for s in stacks:
            size = self._own(s[0])
            at = np.concatenate([np.arange(where[int(r)], where[int(r)] + 3) for r in self.elements[s[0]][:size]])
            k, r = self._wall_part(s)
            K[np.ix_(at, at)] += k[:3 * size, :3 * size]
            load[at, 0] += r[:3 * size]
        # the loads act on the far end, and back on this one
        for at_end, node, normal, end in ((stacks[0], rows[0], rows[1], -1.0), (stacks[-1], rows[-2], rows[-1], 1.0)):
            d, sign = self.nodes[normal], -xi * end
            middle = 0.5 * (self._faces(at_end[0], end)[0] + self._faces(at_end[-1], end)[1])
            load[[where[node], where[normal]], 1] = sign * np.array([1.0, middle])
            load[where[normal] + 1:where[normal] + 3, 2] = sign * np.array([-d[1], d[0]]) / (d @ d)
        # the same wall with normals that all turn alike
        keep = np.eye(K.shape[0])
        turns = [where[r] for r in rows if r % 2]
        keep[turns, turns[0]] = 1.0
        keep = np.delete(keep, turns[1:], axis=1)
        out = [T @ np.linalg.pinv(T.T @ K @ T, rcond=1e-11, hermitian=True) @ (T.T @ load) for T in (np.eye(K.shape[0]), keep)]
        return np.asarray(0.5 * load[:, 2] @ (out[0] - out[1]))   # half of what both ends make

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
        for touch in self.contacts:
            out.append(self._contact_point(*touch, len(self.elements) + len(out), rates, taper))
        return out

    def _contact_point(self, pair, at, share, number: int, rates, taper) -> "CornerPoint":
        """A line across from one wall's reference line to the other's where the two touch, which only
        shears (R1 (R1.17)). The field along it is linear; what a frame that turns or a point that drifts
        across it sees is the two walls' mean."""
        from anisotropic_section_model.solid.section_analysis import _curved, _operators

        ends, width, give = [], 0.0, 0.0
        for e, xi, part in zip(pair, at, share):
            lo, hi = self._faces(e, xi)
            conn = self.elements[e]
            N, dN = self.element_shape(e, xi, -(lo + hi) / (hi - lo))          # on the reference line
            X = self.nodes[conn]
            ends.append((N @ X, N, np.linalg.solve(dN @ X, dN)))
            width += 0.5 * part * float(np.linalg.norm(self._along(e, xi) @ X[0:self._own(e):2]))
            for ply in self._wall_plies(self._stacks()[int(self.stations[e])], xi):      # type: ignore[index]
                give += TouchingSkins.crossing**2 * (ply.high - ply.low) / float(_condensed(ply, np.eye(2))[4, 4])
        (ra, Na, dNa), (rb, Nb, dNb) = ends
        length = float(np.linalg.norm(rb - ra))
        t = (rb - ra) / length
        y, z = 0.5 * (ra + rb)
        N, dN = 0.5 * np.concatenate([Na, Nb]), 0.5 * np.hstack([dNa, dNb])
        dN += np.outer(t, np.concatenate([-Na, Nb]) / length - t @ dN)
        (Z, B, Nx), sg = _operators(y, z, N, dN), 1.0
        if rates is not None:
            Z, B, Nx, sg = _curved(y, z, N, dN, Z, B, Nx, rates)[:4]
        nodes = np.concatenate([self.elements[e] for e in pair])
        if taper is not None:
            drift = (N @ taper[nodes]) @ dN / sg
            B = B.copy()
            B[0, 0::3] -= drift
            B[5, 1::3] -= drift
            B[4, 2::3] -= drift
        C = np.zeros((6, 6))
        C[4:, 4:] = width * sg * length**2 / give * np.outer(t[::-1], t[::-1])   # on (gamma_xz, gamma_xy)
        dofs = (3 * nodes[:, None] + np.arange(3)[None, :]).ravel()
        out = CornerPoint(number, dofs, Z, B, Nx, C, np.zeros(nodes.size))
        out.stacks, out.y, out.z = list(pair), float(y), float(z)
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
        out.reads, out.turns, out.normals = reads, [1, 5], normals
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
        flow, give = law.flow.copy(), law.compliance.copy()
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
            near = self._layer(stack, xi)
            axial = law.axial / n - side * near[0]
            flow -= near[1] * np.outer(side, side)
            give -= near[2] * np.outer(side, side)
            ops = self._end_strains(stack, xi, rates, taper, True)
            for to, op in zip((Z, B[:, part], Nx[:, part]), ops):
                to[turns] -= np.outer(axial, op[0])
                to[flows] += np.outer(to_flow[:, k] * away, op[2])
                to[hoops] += np.outer(law.slips[:, k], op[1])
            take = np.zeros((6, 3))
            take[turns, 0], take[flows, 2], take[hoops, 1] = -axial, to_flow[:, k] * away, law.slips[:, k]
            reads.append(self._corner_reads(stack, xi, take, True))
            normals += [at, at + 1, at + 2]
            G = np.vstack([np.outer(to_flow[:, k] * away, ops[1][2]), np.outer(law.slips[:, k], ops[1][1])])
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
        stiffness[:size, :size] = _joint_stiffness(flow, give, jumps, bend)
        point(Z, B, Nx, stiffness)
        out[0].reads, out[0].turns = reads, list(range(n - 1))
        if law.through is not None:
            i, j, angle = law.through
            B = np.zeros((6, dofs.size))
            for k, out_of in ((i, -1.0), (j, 1.0)):
                along = -np.sign(ends[k][2]) * out_of
                self._normal_turn(B[5, 3 * base[k]:3 * base[k + 1]], ends[k], out_of, along, angle)
            stiffness = np.zeros((6, 6))
            stiffness[5, 5] = _HOLD_NORMALS * shear
            point(np.zeros((6, 6)), B, np.zeros((6, dofs.size)), stiffness)
            out[-1].turns = [5]
        return out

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
                under[joint] = next((stack[0], xi) for j, stack, xi in wall_ends
                                    if abs(n @ self.nodes[2 * j + 1]) > 1.0 - 1e-9)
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
        size = [1 if isinstance(law, CornerLaw) else 1 + int(law.through is not None) for _, law in held]
        out = np.zeros((sum(size) + len(self.contacts) + len(self.grips), 6))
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
            for k, ((_, stack, xi), own) in enumerate(zip(ends[point], law.free)):
                hoop, flow = forces(stack, xi)
                for i, e in enumerate(stack):
                    out[at, :n - 1] += own[:, i] @ ply(e, xi, -np.sign(xi))
                out[at, n - 1:2 * n - 2] += np.linalg.pinv(shares(n))[:, k] * flow
                out[at, 2 * n - 2:3 * n - 3] += law.slips[:, k] * hoop
        return out

    def wall_rates(self, rates: Array) -> Array:
        step = 1e-3 / max(float(np.abs(rates).max()), 1e-300)
        ahead, behind = (self._moved(rates, s * step).alpha for s in (1.0, -1.0))
        turn = np.subtract(ahead, behind)
        return np.asarray((turn - 360.0 * np.round(turn / 360.0)) / (2.0 * step), dtype=np.float64)
