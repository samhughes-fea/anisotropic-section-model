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
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.13
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from functools import lru_cache
from itertools import product
from typing import Any, Callable, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
from laminate_constitutive_model.laminate_kinematics import FSDTModel
from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_axes, material_from_card
from anisotropic_section_model.solid.mesh import OutlineEdge, SectionMesh
from anisotropic_section_model.solid.node_map import NodeMap
from anisotropic_section_model.solid.wall_corner import (FREE, SHALLOW, CellWall, CornerLaw, JointLaw, WallPly, corner_law,
                                                       joint_law, shares)
from anisotropic_section_model.solid.wall_line import WallLine
from anisotropic_section_model.thin_walled.laminate import material_lookup, ply_angle_rad

__all__ = ["WallMesh"]

Array = npt.NDArray[np.float64]

#: walls whose directions differ by less than this sine run on in one line: the rotation about
#: their common normal, which only the turn between them holds, is left out
_IN_LINE = 1e-4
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
#: two walls that turn by less than this (degrees) where they meet stand for one smooth wall
SMOOTH = 30.0
#: the least share of a wall's length that must be left on its shorter face between tilted directors
_SHORTEST = 0.2
#: Gauss's two points through a ply
_TWO = (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0))
#: transverse shears in wall axes, ``(tau_sn, tau_xn)``, in the order of ``VOIGT``
_SHEAR = [3, 4]


@lru_cache(maxsize=None)
def _line(order: int) -> Tuple[Array, Array]:
    """Nodes on ``[-1, 1]`` (denser at the ends) and the monomial coefficients (power, node) of
    their Lagrange polynomials."""
    x = np.cos(np.pi * np.arange(order, -1, -1) / order)
    return x, np.linalg.inv(np.vander(x, order + 1, increasing=True))


def _sqrt(A: Array) -> Array:
    w, V = np.linalg.eigh(A)
    return np.asarray((V * np.sqrt(w)) @ V.T)


def _joint_mesh(outs: Sequence[float], inward: Sequence[bool], leg: float, laminates, materials) -> SectionMesh:
    """The 2D joint of walls ``leg`` long that leave the origin in the directions ``outs`` with their
    ``laminates``, each wall drawn the way it runs. The elements are smallest near the joint; the
    first cut is far enough out for a wall to stand on another's face."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall

    cut = 2.0 * max(float(np.abs(lam.interfaces).max()) for lam in laminates)
    ends = [0.0, *(x for x in (cut, 2.4 * cut) if x < 0.7 * leg), leg]
    points: Dict[int, Tuple[float, float]] = {1: (0.0, 0.0)}
    walls: List[Any] = []
    for k, (out, into) in enumerate(zip(outs, inward)):
        ids = [1]
        for x in ends[1:]:
            points[len(points) + 1] = (x * float(np.cos(out)), x * float(np.sin(out)))
            ids.append(len(points))
        for a, b in zip(ids, ids[1:]):
            walls.append(MidlineWall(len(walls) + 1, *((b, a) if into else (a, b)), k + 1))
    return SectionMesh.from_thin_walled(MidlineGeometry(points, walls), {k + 1: lam for k, lam in enumerate(laminates)},
                                        elements_along=_LEG_ELEMENTS, materials=materials)


def _law(A: Sequence[WallPly], B: Sequence[WallPly], shallow: bool, laminates, forward,
         materials) -> Callable[[float], Union[CornerLaw, JointLaw]]:
    """The law of a corner of walls ``A`` and ``B`` as a function of its angle."""
    @lru_cache(maxsize=None)
    def law(turn: float) -> Union[CornerLaw, JointLaw]:
        if shallow:
            return corner_law(turn, A, B)
        leg = _LEG * max(sum(p.high - p.low for p in w) for w in (A, B))
        walls = [CellWall(np.pi, [p.reversed() for p in A]), CellWall(turn, B)]
        return joint_law(_joint_mesh((np.pi, turn), (forward[0], not forward[1]), leg, laminates, materials), leg, walls)

    return law


class CornerPoint:
    """A corner in the solver's sums over points: strain operators and stiffness like those of
    a quadrature point, with no mass, no material and no stress to report."""

    def __init__(self, element: int, dofs: npt.NDArray[np.int64], Z: Array, B: Array, Nx: Array, C: Array, N: Array) -> None:
        self.element, self.dofs, self.Z, self.B, self.Nx, self.C, self.N = element, dofs, Z, B, Nx, C, N
        self.weight = 1.0
        self.stacks: List[int] = []                           # the elements whose unknowns ``dofs`` are, in order
        self.Cd: Optional[Array] = None
        # as a point of a tapered section (``_Point``): the law moves with the section
        self.k, self.Tb, self.rate, self.C0, self.B0 = None, None, None, C, B
        self.S: Optional[Array] = None
        self.own_rates: Optional[Tuple[Array, Array, Array, float]] = None
        self.C_x: Optional[Array] = None
        self.C0_x: Optional[Array] = None


#: an end of a wall: (the wall's place in the section's list, 0 at its start or 1 at its end)
_End = Tuple[int, int]


def _smooth_pairs(section, laminates: Mapping[int, Any], lines: Sequence[WallLine]) -> List[Tuple[_End, _End]]:
    """The wall ends that meet as one smooth wall: they share a director there.

    At a point of several walls the pair with the smallest turn is taken first. A wall whose
    shorter face would keep less than ``_SHORTEST`` of its length (thicker than the curve's
    radius allows, or very short beside a turn) keeps its own normal at both ends, and so do the
    walls it meets there.
    """
    walls = list(section.walls)
    at: Dict[int, List[_End]] = {}
    for i, w in enumerate(walls):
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
        folded = {i for i, _ in tilts if _folds(laminates[walls[i].laminate_id].interfaces, lines[i],
                                                tilts.get((i, 0), 0.0), tilts.get((i, 1), 0.0))}
        if not folded:
            return pairs
        pairs = [(a, b) for a, b in pairs if a[0] not in folded and b[0] not in folded]


def _through(a: _End, b: _End, lines: Sequence[WallLine]) -> Tuple[Array, Array]:
    """The directions of travel through the point where two walls meet: in along ``a``, out along ``b``."""
    return ((1.0 if a[1] else -1.0) * lines[a[0]].tangent(float(a[1])),
            (-1.0 if b[1] else 1.0) * lines[b[0]].tangent(float(b[1])))


def _tilts(pairs: Sequence[Tuple[_End, _End]], lines: Sequence[WallLine]) -> Dict[_End, float]:
    """The tilt of the director ``n + tilt t`` at the ends of ``pairs``: on the line that halves
    the turn, so both walls have the same one (up to sign) and its part along either normal is 1."""
    out: Dict[_End, float] = {}
    for a, b in pairs:
        into, away = _through(a, b, lines)
        along = into + away
        for i, end in (a, b):
            t = lines[i].tangent(float(end))
            out[i, end] = float(t[1] * along[0] - t[0] * along[1]) / float(t @ along)
    return out


def _folds(z: Sequence[float], line: WallLine, first: float, last: float) -> bool:
    """Whether a face of a wall is left shorter than ``_SHORTEST`` of the wall by directors with
    these tilts at its ends."""
    turn = 0.0
    if line.curve is not None:
        at = [line.tangent(u) for u in np.linspace(0.0, 1.0, 17)]
        turn = sum(float(np.arctan2(a[0] * b[1] - a[1] * b[0], a @ b)) for a, b in zip(at, at[1:]))
    spread = last - first - turn
    return min(float(z[0]) * spread, float(z[-1]) * spread) < (_SHORTEST - 1.0) * line.length


@dataclass
class WallMesh(SectionMesh):
    """Shear-deformable walls for ``SolidSectionAnalysis`` (build with ``from_thin_walled``).

    Rows ``2 j`` and ``2 j + 1`` of ``nodes`` are wall node ``j``: its position and its
    director: the unit wall normal ``n = x cross s``, or ``n`` tilted along the wall where it runs
    smoothly on into the next wall (``SMOOTH``). The part of a director along ``n`` is always 1.
    An element is one ply over one wall element; its natural coordinates run along the wall
    (``xi``) and up through the ply (``eta``).

    Attributes
    ----------
    heights : list of (float, float)
        The ply's lower and upper face above the reference line, per element.
    joints : ndarray of int
        Per wall node, the section point it stands at when walls meet there, or -1.
    shear_scale : dict
        ``{laminate_id: (2, 2)}``: the factor on the plies' transverse shear strains.
    corner_laws : dict
        ``{section point: CornerLaw}``: the corners whose angle changes as the walls strain
        (``solid.wall_corner``). The others are rigid.
    joint_laws : dict
        ``{section point: JointLaw}``: the same for joints of three or more walls.

    Notes
    -----
    So far it gives the 6 x 6, mass, restrained warping, stresses, thermal response, loads
    along the beam, static spectrum and mode bases of straight, curved and twisted sections, and
    the 6 x 6 and stresses of tapered ones. Other outputs raise
    ``NotImplementedError``. The ply stresses in the wall's plane are those of laminate theory.
    The transverse shears have the right resultant but not the right shape through the wall,
    and ``strain`` leaves out the thickness change.
    """

    heights: List[Tuple[float, float]] = field(default_factory=list)
    joints: npt.NDArray[np.int64] = field(default_factory=lambda: np.zeros(0, dtype=np.int64))
    shear_scale: Dict[int, Array] = field(default_factory=dict)
    corner_laws: Dict[int, Union[CornerLaw, JointLaw]] = field(default_factory=dict)
    joint_laws: Dict[int, JointLaw] = field(default_factory=dict)
    #: per wall node: the wall's two section points, how far along the wall the node is (0 to 1)
    #: and the wall's laminate id
    spans: List[Tuple[int, int, float, int]] = field(default_factory=list)
    #: per element, how many of its rows are its own (a position and a normal per wall node);
    #: the rest are the normals of the other walls at its joints, which take no part in its
    #: shape functions (``taper_turns`` needs them)
    own: List[int] = field(default_factory=list)
    #: per wall node, where it stands from its joint: zero unless the wall ends short of it
    offsets: Array = field(default_factory=lambda: np.zeros((0, 2)))
    #: ``{joint: ((n_y, n_z), grip)}``: where a wall's foot stiffens the wall under it, whose
    #: normal is ``n``, against transverse shear (``thin_walled.junctions.WallEnd.grip``)
    grips: Dict[int, Tuple[Tuple[float, float], float]] = field(default_factory=dict)
    #: per element, whether its reference line is curved: ``alpha`` is then its chord's direction
    curved: List[bool] = field(default_factory=list)
    #: whether the walls' thickness follows their strains where they are curved (``corners="straining"``)
    thickens: bool = False
    #: the wall ends that share a director (``_smooth_pairs``)
    smooth: List[Tuple[_End, _End]] = field(default_factory=list)
    _law_of: Dict[int, Callable[[float], Union[CornerLaw, JointLaw]]] = field(default_factory=dict, repr=False)
    _joint_law_of: Dict[int, Callable[[Tuple[float, ...]], Optional[JointLaw]]] = field(default_factory=dict, repr=False)

    # ------------------------------------------------------------------ builder
    @classmethod
    def from_thin_walled(cls, section, laminates: Mapping[int, Any], elements_along: int = 1,
                         order: int = 4, materials: Optional[Mapping[object, SolidMaterial]] = None,
                         junctions: str = "points", corners: str = "rigid") -> "WallMesh":
        """The walls of a ``thin_walled.MidlineGeometry`` with ``WallLaminate`` s, each wall
        ``elements_along`` elements of the given ``order``. Ply materials become
        ``SolidMaterial.from_ply`` unless ``materials`` maps a ply's material to one.

        Two walls that turn by less than 30 degrees where they meet are one smooth wall.
        ``corners="rigid"`` keeps the angle between the others.
        ``corners="straining"`` lets a corner of two walls change it as the plies strain along
        and through the walls (R2 section 3.13): each different corner is solved once as a small
        2D section. That section has the corner
        ``SectionMesh.from_thin_walled`` gives walls drawn this way: mitred if one wall ends and
        the other starts there with the same ply thicknesses, else one standing on the other.
        A point where three walls meet, two of them nearly in line, takes its law from a small
        2D section too (R2 section 3.16). Other joints stay rigid. Smooth walls bend by the same
        effect where they are curved (R2 section 3.17).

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
        lines = [WallLine(section.points[w.start], section.points[w.end]) for w in section.walls]
        smooth = _smooth_pairs(section, laminates, lines)
        cuts, places, grips = _wall_cuts(section, laminates, lines, smooth, corners == "straining") if junctions == "faces" else ({}, {}, {})
        nodes: List[Array] = []
        joints: List[int] = []
        offsets: List[Array] = []
        spans: List[Tuple[int, int, float, int]] = []
        out: Dict[str, List[Any]] = {k: [] for k in ("elements", "ids", "theta", "alpha", "plies", "heights", "stations", "curved")}
        ids: Dict[object, int] = {}
        mats: Dict[int, Any] = {}
        station = 0
        for wall, w in zip(lines, section.walls):
            lam = laminates[w.laminate_id]
            # the wall's own part, cut where another wall stands on it: (fraction, joint) of each cut
            at = cuts.get(w.wall_id, [(0.0, w.start), (1.0, w.end)])
            n_elements = elements_along * (len(at) - 1)
            first, last = len(joints), elements_along * order
            # each part has its own nodes, so that the wall can bend sharply under a foot
            for piece, j in product(range(len(at) - 1), range(last + 1)):
                within, k = divmod(j, order)
                part = (within + 0.5 * (1.0 + line[k])) / elements_along if j < last else 1.0
                u = at[piece][0] + part * (at[piece + 1][0] - at[piece][0])
                nodes += [wall.at(u), wall.normal(u)]
                spans.append((int(w.start), int(w.end), float(u), int(w.laminate_id)))
                end = at[piece + 1][1] if j == last else at[piece][1] if j == 0 else -1
                joints.append(end if end >= 0 and count.get(end, 2) > 1 else -1)
                away = nodes[-2] - places[end] if joints[-1] in places else np.zeros(2)
                offsets.append(away if np.linalg.norm(away) > 1e-12 * wall.length else np.zeros(2))
            z = lam.interfaces
            for e in range(n_elements):
                start = first + e * order + e // elements_along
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
                    out["stations"].append(station)
                    out["curved"].append(wall.curve is not None)
                station += 1
        mesh = cls(np.array(nodes), out["elements"], ["wall"] * len(out["elements"]), out["ids"], out["theta"],
                   out["alpha"], mats, section_id=getattr(section, "section_id", None), plies=out["plies"],
                   stations=out["stations"], heights=out["heights"], joints=np.array(joints, dtype=np.int64), spans=spans,
                   offsets=np.array(offsets), grips=grips, curved=out["curved"], thickens=corners == "straining",
                   shear_scale={int(i): _shear_scale(laminates[i], materials)
                                for i in sorted({w.laminate_id for w in section.walls})})
        if mesh.n_parts() > 1:
            raise ValueError(f"section {mesh.section_id}: its walls are not joined into one piece")
        if corners == "straining":
            mesh._corner_laws(laminates, materials, {_point(section, a) for a, _ in smooth})
            mesh._find_joint_laws(laminates, materials)
        mesh.smooth = [pair for pair in smooth if _point(section, pair[0]) not in mesh.joint_laws]
        mesh._tilt(_tilts(mesh.smooth, lines))
        mesh._add_joint_rows()
        return mesh

    def _wall_of(self) -> List[int]:
        """Per wall node, the place of its wall in the section's list."""
        return [int(i) for i in np.cumsum([1 if j == 0 or self.spans[j][2] < self.spans[j - 1][2] else 0
                                           for j in range(len(self.spans))]) - 1]

    def _tilt(self, tilts: Mapping[_End, float]) -> None:
        """Turn the directors, so far the walls' normals, along the walls by ``tilts`` at their ends."""
        for j, (i, (_, _, u, _)) in enumerate(zip(self._wall_of(), self.spans)):
            ny, nz = self.nodes[2 * j + 1]
            self.nodes[2 * j + 1] += ((1.0 - u) * tilts.get((i, 0), 0.0) + u * tilts.get((i, 1), 0.0)) * np.array([nz, -ny])

    # ------------------------------------------------------------------ corners
    def _wall_ends(self) -> Dict[int, List[Tuple[int, List[int], float]]]:
        """Per section point where walls meet, ``(wall node, elements through the wall, xi)`` of
        each wall end there, in the walls' order."""
        assert self.stations is not None
        stacks: Dict[int, List[int]] = {}
        for e, station in enumerate(self.stations):
            assert station is not None
            stacks.setdefault(int(station), []).append(e)
        out: Dict[int, List[Tuple[int, List[int], float]]] = {}
        for stack in stacks.values():
            for row, xi in ((0, -1.0), (-2, 1.0)):
                j = int(self.elements[stack[0]][:self._own(stack[0])][row]) // 2
                if self.joints[j] >= 0:
                    out.setdefault(int(self.joints[j]), []).append((j, stack, xi))
        return out

    def _direction(self, e: int, xi: float) -> Array:
        """The unit vector along the wall of element ``e``."""
        a = np.radians(self._angle(e, xi))
        return np.array([np.cos(a), np.sin(a)])

    def _angle(self, e: int, xi: float) -> float:
        """The direction [degrees] of the wall of element ``e``: ``alpha``, or on a curved wall its
        tangent's at ``xi``."""
        if not self.curved or not self.curved[e]:
            return self.alpha[e]
        t = self._along(e, xi) @ self.nodes[self.elements[e][0:self._own(e):2]]
        return float(np.degrees(np.arctan2(t[1], t[0])))

    def _along(self, e: int, xi: float) -> Array:
        """The derivatives by ``xi`` of the shape functions of an element's wall nodes."""
        order = self._own(e) // 2 - 1
        k = np.arange(order + 1)
        return np.asarray((k * xi ** np.maximum(k - 1, 0)) @ _line(order)[1])

    def _place(self, e: int, N: Array) -> Tuple[float, float]:
        """``(xi, zeta)`` of the point of element ``e`` with shape functions ``N``."""
        own = self._own(e)
        return float(N[0:own:2] @ _line(own // 2 - 1)[0]), float(N[1:own:2].sum())

    def alpha_at(self, e: int, N: Array) -> float:
        return self._angle(e, self._place(e, N)[0]) if self.curved and self.curved[e] else self.alpha[e]

    def _wall_plies(self, stack: Sequence[int], above: float = 0.0) -> List[WallPly]:
        """The plies of a wall, with their heights from the line ``above`` its reference line."""
        return [WallPly(np.asarray(self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], 0.0)),
                        *(z - above for z in self.heights[e])) for e in stack]

    def _rise(self, j: int) -> float:
        """Height of the joint of wall node ``j`` above the wall's reference line."""
        return float(-self.offsets[j] @ self.nodes[2 * j + 1]) if self.offsets.size else 0.0

    def _corner_laws(self, laminates: Mapping[int, Any], materials, smooth) -> None:
        """The law of every corner of two walls that turns: the path runs along the first wall
        into the corner and along the second out of it."""
        from anisotropic_section_model.thin_walled import WallLaminate

        assert self.plies is not None
        known: Dict[Tuple[Any, ...], Callable[[float], Union[CornerLaw, JointLaw]]] = {}
        for point, ends in self._wall_ends().items():
            if len(ends) != 2 or point in smooth:
                continue
            (ja, sa, xa), (jb, sb, xb) = ends
            turn = self._turn(ends)
            if abs(np.sin(turn)) < _IN_LINE:
                continue                                      # in one line, or folded back on itself
            la, lb = self.plies[sa[0]][0], self.plies[sb[0]][0]  # type: ignore[index]
            # walls that end where their mid-planes meet have the law of a corner drawn by those
            up = self._rise(ja), self._rise(jb)
            key = (la, xa, lb, xb, round(turn, 9), up)
            if key not in known:
                A, B = self._wall_plies(sa, up[0]), self._wall_plies(sb, up[1])
                A = A if xa > 0.0 else [p.reversed() for p in A]
                B = B if xb < 0.0 else [p.reversed() for p in B]
                drawn = [WallLaminate(lam.lcm_plies, lam.shear_correction, lam.offset - h) if h else lam
                         for lam, h in ((laminates[la], up[0]), (laminates[lb], up[1]))]
                known[key] = _law(A, B, abs(turn) < SHALLOW, drawn, (xa > 0.0, xb < 0.0), materials)
            self._law_of[point] = known[key]
            self.corner_laws[point] = known[key](turn)

    def _out(self, stack: Sequence[int], xi: float) -> float:
        """The angle [rad] at which a wall leaves the joint at its end ``xi``."""
        d = -np.sign(xi) * self._direction(stack[0], xi)
        return float(np.arctan2(d[1], d[0]))

    def _angles(self, ends) -> Tuple[float, ...]:
        """The directions of a joint's walls against the first one's."""
        first = self._out(*ends[0][1:])
        return tuple(round(float(np.angle(np.exp(1j * (self._out(stack, xi) - first)))), 9) for _, stack, xi in ends)

    def _find_joint_laws(self, laminates: Mapping[int, Any], materials) -> None:
        """The law of every joint of three walls, each from the joint solved as a small 2D section.
        A joint whose 2D section does not mesh without ties stays rigid."""
        assert self.plies is not None
        known: Dict[Tuple[Any, ...], Callable[[Tuple[float, ...]], Optional[JointLaw]]] = {}
        for point, ends in self._wall_ends().items():
            if len(ends) != 3:
                continue
            ids = tuple(self.plies[stack[0]][0] for _, stack, _ in ends)  # type: ignore[index]
            inward = tuple(xi > 0.0 for _, _, xi in ends)
            starts = tuple(self._start(j, -np.sign(xi) * self._direction(stack[0], xi)) for j, stack, xi in ends)
            key = (ids, inward, starts)
            if key not in known:
                plies = [[p.reversed() for p in self._wall_plies(stack)] if xi > 0.0 else self._wall_plies(stack)
                         for _, stack, xi in ends]
                known[key] = self._joint_law(plies, inward, starts, [laminates[i] for i in ids], materials)
            law = known[key](self._angles(ends))
            if law is not None:
                self._joint_law_of[point] = known[key]
                self.joint_laws[point] = law

    def _start(self, j: int, out: Array) -> float:
        """How far along its line, going ``out``, the wall of end node ``j`` starts from its joint."""
        v = self.offsets[j] if self.offsets.size else np.zeros(2)
        return round(float(v @ v / (v @ out)), 12) if v.any() else 0.0

    @staticmethod
    def _joint_law(plies, inward, starts, laminates, materials) -> Callable[[Tuple[float, ...]], Optional[JointLaw]]:
        @lru_cache(maxsize=None)
        def law(angles: Tuple[float, ...]) -> Optional[JointLaw]:
            walls = [CellWall(a, p, b) for a, p, b in zip(angles, plies, starts)]
            leg = _LEG * max(w.faces[1] - w.faces[0] for w in walls)
            pairs = [(float(np.angle(np.exp(1j * (walls[j].out - walls[i].out - np.pi)))), i, j)
                     for i in range(len(walls)) for j in range(i + 1, len(walls))]
            turn, i, j = min(pairs, key=lambda p: abs(p[0]))
            mesh = _joint_mesh(angles, inward, leg, laminates, materials)
            if mesh.ties:
                return None
            return joint_law(mesh, leg, walls, (i, j, turn) if abs(turn) < SHALLOW else None)

        return law

    def _end_strains(self, stack: Sequence[int], xi: float, rates, taper=None,
                     flow: bool = False) -> Tuple[Array, Array, Array]:
        """``(Z, B, N_x)`` rows (3, ...) of a wall's mean strains ``(xx, ss, xs)`` at its end, with
        ``flow`` the forces ``(N_ss, N_xs)`` in place of the last two.
        With ``taper`` the strains take in the points' drift along the beam (``_taper_point``)."""
        total, height = [np.zeros((3, 6)), np.zeros(0), np.zeros(0)], 0.0
        for e in stack:
            lo, hi = self.heights[e]
            w = 0.5 * (hi - lo)
            read = (self._wall_stiffness(e) if flow else np.eye(6))[[1, 5]]
            for eta in _TWO:
                ops = self._ply_strains(e, xi, eta, rates, taper)
                rows = [w * np.vstack([op[:1], read @ op]) for op in ops]
                total = [row if not t.size else t + row for t, row in zip(total, rows)]
                height += w
        scale = np.array([1.0, *(2 * [height if flow else 1.0])])[:, None] / height
        return total[0] * scale, total[1] * scale, total[2] * scale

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
        middle = 0.5 * (self.heights[stack[0]][0] + self.heights[stack[-1]][1])
        # the loads act on the far end, and back on this one
        for node, normal, sign in ((rows[0], rows[1], xi), (rows[-2], rows[-1], -xi)):
            d = self.nodes[normal]
            load[[where[node], where[normal]], 1] = sign * np.array([1.0, middle])
            load[where[normal] + 1:where[normal] + 3, 2] = sign * np.array([-d[1], d[0]]) / (d @ d)
        # the same wall with normals that all turn alike
        keep = np.eye(K.shape[0])
        turns = [where[r] for r in rows if r % 2]
        keep[turns, turns[0]] = 1.0
        keep = np.delete(keep, turns[1:], axis=1)
        out = [T @ np.linalg.pinv(T.T @ K @ T, rcond=1e-11, hermitian=True) @ (T.T @ load) for T in (np.eye(K.shape[0]), keep)]
        return np.asarray(0.5 * load[:, 2] @ (out[0] - out[1]))   # half of what both ends make

    def _ply_strains(self, e: int, xi: float, eta: float, rates, taper=None) -> Tuple[Array, Array, Array]:
        """``(Z, B, N_x)`` of the strains (6, ...) at a point of a ply, in wall axes."""
        from anisotropic_section_model.solid.section_analysis import _curved, _operators

        to_wall = bond_matrix_3d(material_axes(0.0, self._angle(e, xi), 0.0)).T
        X = self.nodes[self.elements[e]]
        N, dN = self.element_shape(e, xi, eta)
        y, z = N @ X
        dN = np.linalg.solve(dN @ X, dN)
        (Z, B, Nx), sg = _operators(y, z, N, dN), 1.0
        if rates is not None:
            Z, B, Nx, sg = _curved(y, z, N, dN, Z, B, Nx, rates)[:4]
        if taper is not None:
            drift = (N @ taper[self.elements[e]]) @ dN / sg
            B = B.copy()
            B[0, 0::3] -= drift
            B[5, 1::3] -= drift
            B[4, 2::3] -= drift
        return to_wall @ Z, to_wall @ B, to_wall @ Nx

    def _moved(self, rates: Array, step: float) -> "WallMesh":
        """The mesh a distance ``step`` further along a tapered beam, its corners' laws with it."""
        nodes = self.nodes + step * rates
        alpha = [float(np.degrees(np.arctan2(*(nodes[conn[self._own(e) - 2]] - nodes[conn[0]])[::-1])))
                 for e, conn in enumerate(self.elements)]
        out = replace(self, nodes=nodes, alpha=alpha, corner_laws=dict(self.corner_laws), joint_laws=dict(self.joint_laws))
        for point, law_of in self._law_of.items():
            out.corner_laws[point] = law_of(out._turn(out._wall_ends()[point]))
        for point, joint_law_of in self._joint_law_of.items():
            joint = joint_law_of(out._angles(out._wall_ends()[point]))
            assert joint is not None                          # as at this station
            out.joint_laws[point] = joint
        return out

    def _turn(self, ends) -> float:
        (_, sa, xa), (_, sb, xb) = ends
        into, away = self._direction(sa[0], xa) * np.sign(xa), -self._direction(sb[0], xb) * np.sign(xb)
        return float(np.arctan2(into[0] * away[1] - into[1] * away[0], into @ away))

    def corner_points(self, rates=None, taper=None, turns=None) -> List["CornerPoint"]:
        """The corners as points of the strain energy (``_corners``). On a tapered section with the
        rates of their operators along the beam, from the sections a small step either side."""
        if taper is not None and self.offsets.any():
            self.require("a tapered section whose walls end at each other's faces")
        out = self._corners(rates, taper)
        if taper is None:
            return out + self._feet(rates, len(self.elements) + len(out))
        if not out:
            return out
        step = 1e-3 / max(float(np.abs(taper).max()), 1e-300)
        for p, station, q, r in zip(out, self._corners(rates), self._moved(taper, step)._corners(rates),
                                    self._moved(taper, -step)._corners(rates)):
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
            t = self.heights[stack[-1]][1] - self.heights[stack[0]][0]
            C = self._wall_stiffness(e0)
            bend, shear = max(bend, C[1, 1] * t * t), max(shear, C[5, 5] * t * t)
        stiffness = np.zeros((6, 6))
        stiffness[1, 1] = _HOLD_TURN / abs(law.angle) * bend
        stiffness[5, 5] = _HOLD_NORMALS * shear
        dofs = (3 * nodes[:, None] + np.arange(3)[None, :]).ravel()
        out = CornerPoint(number, dofs, Z, B, Nx, stiffness, np.zeros(nodes.size))
        out.stacks = [stack[0] for _, stack, _ in pair]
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
        axial, flow, give = law.axial.copy(), law.flow.copy(), law.compliance.copy()
        to_flow, bend, shear = np.linalg.pinv(shares(n)), 0.0, 0.0
        turns, flows, hoops = (slice(i * (n - 1), (i + 1) * (n - 1)) for i in range(3))
        Z, B, Nx = np.zeros((6, 6)), np.zeros((6, dofs.size)), np.zeros((6, dofs.size))
        jumps = np.zeros((2 * (n - 1),) * 2)
        for k, (j, stack, xi) in enumerate(ends):
            away = -np.sign(xi)                               # the wall going out against the way it is drawn
            side, part = shares(n)[k], slice(3 * base[k], 3 * base[k + 1])
            at = 3 * (base[k] + (self._own(stack[0]) - 1 if xi > 0.0 else 1))
            ny, nz = self.nodes[2 * j + 1]
            B[turns, at + 1:at + 3] += np.outer(side, [-nz, ny])
            near = self._layer(stack, xi)
            axial -= side * near[0]
            flow -= near[1] * np.outer(side, side)
            give -= near[2] * np.outer(side, side)
            ops = self._end_strains(stack, xi, rates, taper, True)
            for to, op in zip((Z, B[:, part], Nx[:, part]), ops):
                to[turns] -= np.outer(axial / n, op[0])
                to[flows] += np.outer(to_flow[:, k] * away, op[2])
                to[hoops] += np.outer(law.slips[:, k], op[1])
            G = np.vstack([np.outer(to_flow[:, k] * away, ops[1][2]), np.outer(law.slips[:, k], ops[1][1])])
            jumps += G @ np.linalg.pinv(self._wall_part(stack)[0], rcond=1e-11, hermitian=True) @ G.T
            t = self.heights[stack[-1]][1] - self.heights[stack[0]][0]
            C = self._wall_stiffness(stack[0])
            bend, shear = max(bend, C[1, 1] * t * t), max(shear, C[5, 5] * t * t)

        def point(Z: Array, B: Array, Nx: Array, stiffness: Array) -> None:
            out.append(CornerPoint(first + len(out), dofs, Z, B, Nx, stiffness, np.zeros(nodes.size)))
            out[-1].stacks = [stack[0] for _, stack, _ in ends]

        out: List[CornerPoint] = []
        size = 3 * (n - 1)
        stiffness = np.zeros((6, 6))
        stiffness[:size, :size] = _joint_stiffness(flow, give, jumps, bend)
        point(Z, B, Nx, stiffness)
        if law.through is not None:
            i, j, angle = law.through
            B = np.zeros((6, dofs.size))
            for k, out_of in ((i, -1.0), (j, 1.0)):
                along = -np.sign(ends[k][2]) * out_of
                self._normal_turn(B[5, 3 * base[k]:3 * base[k + 1]], ends[k], out_of, along, angle)
            stiffness = np.zeros((6, 6))
            stiffness[5, 5] = _HOLD_NORMALS * shear
            point(np.zeros((6, 6)), B, np.zeros((6, dofs.size)), stiffness)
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
        return out

    def corner_free_strains(self, free_strains: Array, points: Sequence[Any]) -> Array:
        """The corners' own turn under the plies' free strains, each ply's mean through its
        thickness at the wall's end (R2 (R2.24)), as the free strain of ``corner_points``."""
        ends = self._wall_ends()
        held = self._held()
        size = [1 if isinstance(law, CornerLaw) else 1 + int(law.through is not None) for _, law in held]
        out = np.zeros((sum(size) + len(self.grips), 6))
        if not held:
            return out
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)

        def ply(e: int, xi: float, along: float) -> Array:
            """The mean ``FREE`` strains of ply ``e`` at its end, the wall seen the other way if ``along < 0``."""
            at = first[e] + (2 * (self._own(e) // 2 - 1) if xi > 0.0 else 0)
            to_wall = bond_matrix_3d(material_axes(0.0, self._angle(e, xi), 0.0)).T[FREE]
            return np.asarray(to_wall @ free_strains[at:at + 2].mean(axis=0) * [1.0, 1.0, 1.0, along])

        def forces(stack: Sequence[int], xi: float) -> Array:
            """``(N_ss, N_xs)`` that would hold the free strains of the wall's plies at its end, going out."""
            return sum((self._wall_stiffness(e)[np.ix_([1, 5], FREE)] @ ply(e, xi, 1.0) * float(np.ptp(self.heights[e]))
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

    # ------------------------------------------------------------------ elements
    def _own(self, e: int) -> int:
        return self.own[e] if self.own else int(self.elements[e].size)

    def _add_joint_rows(self) -> None:
        """Give each element the normals of the other walls at its joints (``own``)."""
        at: Dict[int, List[int]] = {}
        for j, joint in enumerate(self.joints):
            if joint >= 0 and not self._free(int(joint)):
                at.setdefault(int(joint), []).append(j)
        self.own = [int(conn.size) for conn in self.elements]
        for e, conn in enumerate(self.elements):
            mine = [int(r) // 2 for r in conn[0::2]]
            more = [2 * j + 1 for m in mine for j in at.get(int(self.joints[m]), []) if j not in mine]
            if more:
                self.elements[e] = np.concatenate([conn, np.array(sorted(set(more)), dtype=conn.dtype)])

    def element_nodes(self, e: int) -> int:
        """Rows an element must have: a position and a director for each of at least 3 wall nodes."""
        n = self._own(e)
        return int(self.elements[e].size) if n % 2 == 0 and n >= 6 else -1

    def element_shape(self, e: int, xi: float, eta: float) -> Tuple[Array, Array]:
        """``N`` (n,) and its natural derivatives (2, n): ``N_j`` for the positions and
        ``zeta N_j`` for the directors."""
        order = self._own(e) // 2 - 1
        _, V = _line(order)
        k = np.arange(order + 1)
        N = xi ** k @ V
        dN = (k * xi ** np.maximum(k - 1, 0)) @ V
        lo, hi = self.heights[e]
        zeta, half = 0.5 * (lo + hi) + 0.5 * eta * (hi - lo), 0.5 * (hi - lo)
        # xi runs along s and eta along n
        own, rows = 2 * order + 2, int(self.elements[e].size)
        out, grad = np.zeros(rows), np.zeros((2, rows))
        out[0:own:2], out[1:own:2] = N, zeta * N
        grad[0, 0:own:2], grad[0, 1:own:2], grad[1, 1:own:2] = dN, zeta * dN, half * N
        return out, grad

    def element_quadrature(self, e: int) -> Tuple[Array, Array]:
        """Gauss points: ``order + 1`` along the wall, two through the ply (exact on a
        straight section)."""
        x, wx = np.polynomial.legendre.leggauss(self._own(e) // 2)
        z, wz = np.polynomial.legendre.leggauss(2)
        return np.array([(a, b) for a in x for b in z]), np.array([p * q for p in wx for q in wz])

    def _wall_stiffness(self, e: int) -> Array:
        """The ply's stiffness in wall axes ``(x, s, n)``: ``sigma_nn = 0`` and the transverse
        shear part scaled to the laminate's."""
        mat = self.materials[self.material_ids[e]]
        plies = self.plies
        assert plies is not None and plies[e] is not None
        return _condensed(mat.stiffness_in_section(self.theta[e], 0.0), self.shear_scale[plies[e][0]])  # type: ignore

    def element_stiffness(self, e: int, alpha: Optional[float] = None) -> Array:
        """Stiffness (6, 6) of the ply in section axes, as a wall carries it (class notes); on a
        curved wall where it runs in the direction ``alpha``."""
        T = bond_matrix_3d(material_axes(0.0, self.alpha[e] if alpha is None else alpha, 0.0))
        C = T @ self._wall_stiffness(e) @ T.T
        return np.asarray(0.5 * (C + C.T))

    def axial_modulus(self, e: int) -> float:
        """Axial modulus with ``sigma_ss = sigma_nn = 0`` and the shear strains held."""
        C = self._wall_stiffness(e)
        return float(C[0, 0] - C[0, 1] ** 2 / C[1, 1])

    # ------------------------------------------------------------------ what the solver reads
    def _free(self, joint: int) -> bool:
        """Whether the walls at a joint may turn against each other."""
        return joint in self.corner_laws or joint in self.joint_laws

    def _hangs_from(self, i: int, members: Sequence[int]) -> int:
        """Which of the wall nodes at a joint carries the end of its member ``i``: the node of the
        wall it stands on, or itself at a corner of two walls."""
        v = self.offsets[members[i]]
        on = [k for k, j in enumerate(members) if not self.offsets[j].any()]
        return max(on, key=lambda k: abs(float(v @ self.nodes[2 * members[k] + 1]))) if on else i

    def node_map(self) -> NodeMap:
        """Unknowns ``(u_x, u_y, u_z, omega_x)`` and the turn of the normal along the beam:
        ``beta_x`` at a wall node, ``(omega_y, omega_z)`` at a joint of walls that do not share
        one director."""
        groups: Dict[object, List[int]] = {}
        for j, joint in enumerate(self.joints):
            groups.setdefault(("node", j) if joint < 0 else ("joint", int(joint)), []).append(j)
        rows: List[int] = []
        cols: List[int] = []
        vals: List[float] = []
        left: Tuple[List[int], List[int], List[float]] = ([], [], [])
        axial: List[int] = []
        in_plane: List[int] = []
        first = 0
        for members in groups.values():
            normals = self.nodes[2 * np.array(members) + 1]
            own = self._free(int(self.joints[members[0]]))               # each wall turns on its own
            units = normals / np.linalg.norm(normals, axis=1)[:, None]
            ref = units[0]
            in_line = bool(np.all(np.abs(ref[0] * units[:, 1] - ref[1] * units[:, 0]) < _IN_LINE))
            many = len(members)
            size = 3 + 2 * many if own else 5 if in_line else 6
            block = np.zeros((6 * len(members), size))
            for i, (ny, nz) in enumerate(normals):
                block[6 * i:6 * i + 3, :3] = np.eye(3)
                vy, vz = self.offsets[members[i]] if self.offsets.size else (0.0, 0.0)
                if vy or vz:                                  # hung from the joint: u + turn x offset
                    if own:
                        k = self._hangs_from(i, members)
                        block[6 * i + 1:6 * i + 3, 3 + k] = -vz, vy
                        block[6 * i, 3 + many + k] = vy * units[k, 0] + vz * units[k, 1]
                    else:
                        block[6 * i + 1:6 * i + 3, 3] = -vz, vy
                        block[6 * i, 4:] = [vy * ref[0] + vz * ref[1]] if in_line else [vz, -vy]
                if own:
                    block[6 * i + 4, 3 + i], block[6 * i + 5, 3 + i] = -nz, ny
                    block[6 * i + 3, 3 + many + i] = np.hypot(ny, nz)
                    continue
                block[6 * i + 4, 3], block[6 * i + 5, 3] = -nz, ny                    # omega_x (x cross n)
                block[6 * i + 3, 4:] = [np.sign(ref @ (ny, nz)) * np.hypot(ny, nz)] if in_line else [nz, -ny]
            full = np.concatenate([np.arange(6 * j, 6 * j + 6) for j in members])
            for target, M, r, c in ((None, block, full, first + np.arange(size)),
                                    (left, np.linalg.pinv(block), first + np.arange(size), full)):
                at, to = np.nonzero(np.abs(M) > 1e-15)
                R, C, V = (rows, cols, vals) if target is None else target
                R.extend(r[at])
                C.extend(c[to])
                V.extend(M[at, to])
            turns = many if own else 1
            axial += [first, *range(first + 3 + turns, first + size)]
            in_plane += [first + 1, first + 2, *range(first + 3, first + 3 + turns)]
            first += size
        nf = 3 * self.nodes.shape[0]
        return NodeMap(sp.csr_matrix((vals, (rows, cols)), shape=(nf, first)), np.array(axial, dtype=np.int64),
                       np.array(in_plane, dtype=np.int64),
                       left=sp.csr_matrix((left[2], (left[0], left[1])), shape=(first, nf)))

    @property
    def translation(self) -> Array:
        return np.tile([1.0, 0.0], self.nodes.shape[0] // 2)

    @property
    def size(self) -> float:
        """The larger extent of the walls' reference lines [m]."""
        return float(np.ptp(self.nodes[0::2], axis=0).max())

    def _links(self) -> Iterator[Tuple[int, int]]:
        seen: Dict[int, int] = {}
        for j, joint in enumerate(self.joints):
            if joint >= 0:
                yield 2 * j, 2 * seen.setdefault(int(joint), j)

    def element_loss_stiffness(self, e: int) -> Array:
        return np.zeros((6, 6))                              # damping_matrix refuses (``require``)

    def taper_rates(self, point_rates: Mapping[int, Sequence[float]],
                    thickness_rates: Optional[Mapping[int, float]] = None) -> Array:
        """Rates along the beam of the mesh's rows, for ``SolidSectionAnalysis(taper_rates=)``.

        Parameters
        ----------
        point_rates : {point id: (dy/dx, dz/dx)}
            How each section point moves along the beam. The walls stay straight between them.
        thickness_rates : {laminate id: rate}, optional
            ``(dh/dx) / h`` of each laminate, every ply thickening in proportion and the
            reference line staying where it is in the laminate. Zero if left out.

        Returns
        -------
        ndarray (n_rows, 2)
            A position's rate, and for a normal its turning with the wall plus its relative
            lengthening (the normal carries the wall's thickness).
        """
        if not self.spans:
            raise ValueError("this mesh does not know its section points: build it with from_thin_walled")
        if self.offsets.any():
            self.require("a tapered section whose walls end at each other's faces")
        if any(self.curved):
            raise NotImplementedError("section points do not say how a curved wall changes along the beam: give "
                                      "SolidSectionAnalysis the rate of every row of the mesh as taper_rates")
        missing = sorted({p for a, b, _, _ in self.spans for p in (a, b)} - set(point_rates))
        if missing:
            raise ValueError(f"no rate given for section points {missing}")
        thickness_rates = thickness_rates or {}
        out = np.zeros_like(self.nodes)
        tilt_rates = self._tilt_rates(point_rates)
        for j, (i, (a, b, u, laminate)) in enumerate(zip(self._wall_of(), self.spans)):
            va, vb = (np.asarray(point_rates[p], dtype=np.float64) for p in (a, b))
            first, last = self._ends(j)
            t = self.nodes[2 * last] - self.nodes[2 * first]
            t = t / np.linalg.norm(t)
            n = np.array([-t[1], t[0]])
            director = self.nodes[2 * j + 1]
            length = float(np.linalg.norm(self.nodes[2 * last] - self.nodes[2 * first]))
            turn = float((vb - va) @ n) / length                 # the wall's rate of turning
            out[2 * j] = (1.0 - u) * va + u * vb
            tilt_rate = (1.0 - u) * tilt_rates.get((i, 0), 0.0) + u * tilt_rates.get((i, 1), 0.0)
            out[2 * j + 1] = (turn * np.array([-director[1], director[0]]) + tilt_rate * t
                              + float(thickness_rates.get(laminate, 0.0)) * director)
        return out

    def _tilt_rates(self, point_rates: Mapping[int, Sequence[float]]) -> Dict[_End, float]:
        """The rate of the directors' tilts as the section points move."""
        if not self.smooth:
            return {}
        ends = [j for j, span in enumerate(self.spans) if span[2] in (0.0, 1.0)]
        rates = {p: np.asarray(v, dtype=np.float64) for p, v in point_rates.items()}
        step = 1e-4 * self.size / max(max(float(np.abs(v).max()) for v in rates.values()), 1e-300)
        ahead, behind = (_tilts(self.smooth, [
            WallLine(self.nodes[2 * a] + s * step * rates[self.spans[a][0]], self.nodes[2 * b] + s * step * rates[self.spans[b][1]])
            for a, b in zip(ends[0::2], ends[1::2])]) for s in (1.0, -1.0))
        return {end: (ahead[end] - behind[end]) / (2.0 * step) for end in ahead}

    def _ends(self, j: int) -> Tuple[int, int]:
        """The first and last wall node of the wall that wall node ``j`` is on."""
        first = j
        while self.spans[first][2] != 0.0:
            first -= 1
        last = j
        while self.spans[last][2] != 1.0:
            last += 1
        return first, last

    def taper_turns(self, rates: Array) -> Dict[int, Array]:
        """What the turning of the walls along a tapered beam adds to each element's strains.

        The unknowns make the normals' turns as ``b = omega x n``, and ``n`` changes along the
        beam with the rows' ``rates``: the nodal field is ``T(x) q`` and its rate has the part
        ``T' q = S (T q)``, ``S = T' L`` with ``L`` the left inverse of ``T``. Returns
        ``{element: S}`` on the element's own unknowns, (3n, 3n); it couples a normal to the
        normals of the other walls at the same joint, which is why elements carry those rows.
        """
        step = 1e-3 / max(float(np.abs(rates).max()), 1e-300)
        ahead, behind = (replace(self, nodes=self.nodes + s * step * rates).node_map().T for s in (1.0, -1.0))
        S = sp.csr_matrix((ahead - behind) / (2.0 * step) @ self.node_map().left)
        out: Dict[int, Array] = {}
        for e, conn in enumerate(self.elements):
            dofs = (3 * conn[:, None] + np.arange(3)[None, :]).ravel()
            block = S[dofs][:, dofs].toarray()
            if np.abs(block).max() > 0.0:
                out[e] = block
        return out

    def free_stretch(self, free_strains: Array, points: Sequence[Any]):
        """The walls' free thickening: ``g = w(zeta) d`` with ``dw/dzeta`` the free strain along
        the normal, zero on the reference line, and ``d`` the director. The walls' unknowns keep
        the director's length, so this field is added as known. It strains the wall on a curved or
        twisted beam, and round the contour where the director turns along the wall (R2 section
        3.12)."""
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)
        # the free normal strain of each ply at each Gauss station along its wall element
        normal: Dict[int, Array] = {}
        for e in first:
            values = []
            for k in range(first[e], first[e] + self._own(e) // 2 * 2):
                T = bond_matrix_3d(material_axes(0.0, self.alpha_at(e, points[k].N), 0.0)).T
                values.append(self._thickness_law(e) @ T @ free_strains[k])
            normal[e] = np.array(values).reshape(-1, 2).mean(axis=1)
        stacks = self._stacks()
        assert self.stations is not None
        g = np.zeros((len(points), 3))
        grad = np.zeros((len(points), 2, 3))
        known: Dict[Tuple[int, float], Array] = {}
        for e, start in first.items():
            stack = stacks[int(self.stations[e])]  # type: ignore[arg-type]
            for k in range(start, start + self._own(e) // 2 * 2):
                i = (k - start) // 2
                xi, zeta = self._place(e, points[k].N)
                key = (stack[0], i)
                if key not in known:
                    own = np.repeat([normal[ply][i] for ply in stack], 2)
                    known[key] = np.linalg.solve(self._feedback(stack, xi, points[k].k), own) if self._bent(e) else own
                w = float(self._heights_moved(stack, zeta) @ known[key])
                d, round_, across = self._stretching(e, xi, points[k].N)
                g[k, 1:] = w * d
                grad[k, :, 1:] = w * round_ + self._here(stack, e, zeta) @ known[key] * across
        return g, grad

    def _stacks(self) -> Dict[int, List[int]]:
        """The elements through the wall at each station, from its lower face up."""
        assert self.stations is not None
        out: Dict[int, List[int]] = {}
        for e, station in enumerate(self.stations):
            assert station is not None
            out.setdefault(int(station), []).append(e)
        return out

    def _bent(self, e: int) -> bool:
        """Whether the thickening of element ``e`` follows its strains: where the director turns along it."""
        d = self.nodes[self.elements[e][1:self._own(e):2]]
        return self.thickens and bool(np.abs(d - d[0]).max() > 1e-9)

    def _thickness_law(self, e: int) -> Array:
        """``a`` (6,) such that the normal strain is ``a . eps_T`` in a ply whose own free strain
        is ``eps_T`` (wall axes), and ``eps_nn = -a . eps`` with ``sigma_nn = 0`` for the rest of
        ``eps``. Where the thickening does not follow the strains, only its own part."""
        a = np.zeros(6)
        a[2] = 1.0
        if self._bent(e):
            C = np.asarray(self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], 0.0))
            a = C[2] / C[2, 2]
        return a

    def _stretching(self, e: int, xi: float, N: Array) -> Tuple[Array, Array, Array]:
        """The director, and the gradients (2, 2) by ``(y, z)`` of the field ``w d`` per unit ``w``
        (round the contour) and per unit ``dw/dzeta``."""
        own = self._own(e)
        X = self.nodes[self.elements[e][:own]]
        along, zeta = self._along(e, xi), float(N[1:own:2].sum())
        d, d_xi = N[0:own:2] @ X[1::2], along @ X[1::2]
        J = np.linalg.inv(np.array([along @ X[0::2] + zeta * d_xi, d]))
        return d, np.outer(J[:, 0], d_xi), np.outer(J[:, 1], d)

    def thicken(self, points: Sequence[Any], rates=None, taper=None, turns=None) -> None:
        """Add to the points' operators what the walls' thickness does where they are curved: a
        layer at height ``zeta`` moves out by ``w = int eps_nn``, which stretches it round the
        contour (R2 section 3.17)."""
        if not self.thickens:
            return
        bent = {e for e in {p.element for p in points} if self._bent(e)}
        if not bent:
            return
        at = [p for p in points if p.element in bent]
        added = self._thickening(at, rates, taper)
        if taper is None:
            for p, (Z, B, Nx) in zip(at, added):
                p.Z, p.B, p.Nx = p.Z + Z, p.B + B, p.Nx + Nx
                p.B0 = p.B
            return
        from anisotropic_section_model.solid.section_analysis import _taper_rates

        step = 1e-3 / max(float(np.abs(taper).max()), 1e-300)
        station = self._thickening(at, rates)
        ahead, behind = (self._moved(taper, s * step)._thickening(at, rates) for s in (1.0, -1.0))
        for p, (Z, B, Nx), (_, B0, _), q, r in zip(at, added, station, ahead, behind):
            Z_x, B_x, N_x, w_x = _taper_rates(p)
            dZ, dB, dN = ((a - b) / (2.0 * step) for a, b in zip(q, r))
            if p.S is not None:
                B, dB, dN = B + Nx @ p.S, dB + B0 @ p.S, dN + Nx @ p.S
            p.own_rates = (Z_x + dZ, B_x + dB, N_x + dN, w_x)
            p.Z, p.B, p.B0, p.Nx = p.Z + Z, p.B + B, p.B0 + B0, p.Nx + Nx

    def _thickening(self, points: Sequence[Any], rates, taper=None) -> List[Tuple[Array, Array, Array]]:
        """``(Z, B, N_x)`` of ``thicken`` at each point, in section axes."""
        stacks = self._stacks()
        known: Dict[Tuple[int, float], Array] = {}
        out = []
        assert self.stations is not None
        for p in points:
            e = p.element
            xi, zeta = self._place(e, p.N)
            stack = stacks[int(self.stations[e])]
            key = (stack[0], round(xi, 12))
            if key not in known:
                known[key] = self._normal_strains(stack, xi, rates, taper)
            round_, across = self._moving_strains(e, xi, p.N, rates)
            row = np.outer(round_, self._heights_moved(stack, zeta) @ known[key]) + np.outer(across, self._here(stack, e, zeta) @ known[key])
            n = p.dofs.size
            out.append((row[:, :6], row[:, 6:6 + n], row[:, 6 + n:]))
        return out

    def _normal_strains(self, stack: Sequence[int], xi: float, rates, taper) -> Array:
        """``eps_nn`` at the two Gauss points through each ply of a wall at ``xi``, as rows on
        ``(psi, g, g')``: what the strains of the unknowns give, and in turn what the
        layer's own moving out adds to them (``_feedback``)."""
        rows = []
        for ply in stack:
            law = -self._thickness_law(ply)
            rows += [law @ np.hstack(self._ply_strains(ply, xi, eta, rates, taper)) for eta in _TWO]
        return np.linalg.solve(self._feedback(stack, xi, rates), np.array(rows))

    def _feedback(self, stack: Sequence[int], xi: float, rates) -> Array:
        """``I`` less what the moving out of the layers adds to ``eps_nn`` at the plies' Gauss points."""
        back: List[Array] = []
        size = 2 * len(stack)
        for ply in stack:
            law = -self._thickness_law(ply)
            to_wall = bond_matrix_3d(material_axes(0.0, self._angle(ply, xi), 0.0)).T
            for eta in _TWO:
                N = self.element_shape(ply, xi, eta)[0]
                round_, across = (float(law @ to_wall @ e) for e in self._moving_strains(ply, xi, N, rates))
                # ``across`` has the unit normal strain that is being sought
                back.append(round_ * self._heights_moved(stack, self._place(ply, N)[1])
                            + (across + 1.0) * np.eye(size)[len(back)])
        return np.eye(len(back)) - np.array(back)

    def _heights_moved(self, stack: Sequence[int], zeta: float) -> Array:
        """``w(zeta) = int eps_nn`` from the reference line, as a row on ``eps_nn`` at the plies'
        Gauss points."""
        out = []
        for ply in stack:
            (lo, hi), (a, b) = self.heights[ply], _between(self.heights[ply], zeta)
            x = np.sqrt(3.0) * (a + b - lo - hi) / (hi - lo)  # the middle of the part, in the ply
            out += [0.5 * (b - a) * (1.0 - x), 0.5 * (b - a) * (1.0 + x)]
        return np.array(out)

    def _here(self, stack: Sequence[int], e: int, zeta: float) -> Array:
        """``eps_nn`` at height ``zeta`` in ply ``e``, as a row on its values at the plies' Gauss points."""
        lo, hi = self.heights[e]
        x, k, row = np.sqrt(3.0) * (2.0 * zeta - lo - hi) / (hi - lo), 2 * stack.index(e), np.zeros(2 * len(stack))
        row[k:k + 2] = 0.5 * (1.0 - x), 0.5 * (1.0 + x)
        return row

    def _moving_strains(self, e: int, xi: float, N: Array, rates) -> Tuple[Array, Array]:
        """The strains (6,), in section axes, at a point of element ``e`` whose layer moves out: per unit
        of ``w`` and per unit of ``dw/dzeta``."""
        from anisotropic_section_model.solid.section_analysis import field_strain

        y, z = N @ self.nodes[self.elements[e]]
        d, round_, across = self._stretching(e, xi, N)
        zero = np.zeros((2, 1))
        return (field_strain(y, z, np.array([0.0, *d]), np.hstack([zero, round_]), rates),
                field_strain(y, z, np.zeros(3), np.hstack([zero, across]), rates))

    def outline(self) -> List[OutlineEdge]:
        """Both faces of every wall element, and the end faces of walls that end free, each
        counter-clockwise round the wall. Faces run the length of the reference line: at a
        corner they overlap inside it and leave a gap outside."""
        assert self.stations is not None
        stacks: Dict[int, List[int]] = {}
        for e, station in enumerate(self.stations):
            assert station is not None
            stacks.setdefault(int(station), []).append(e)
        ends: Dict[int, int] = {}
        for stack in stacks.values():
            for j in self.elements[stack[0]][:self._own(stack[0])][[0, -2]] // 2:
                ends[int(j)] = ends.get(int(j), 0) + 1
        out: List[OutlineEdge] = []

        def edge(e: int, at: List[Tuple[float, float, float]], along: int, sign: float) -> None:
            shapes = [(w, *self.element_shape(e, xi, eta)) for w, xi, eta in at]
            middle = self.element_shape(e, *((0.0, at[0][2]) if along == 0 else (at[0][1], 0.0)))[0]
            conn = self.elements[e]
            out.append((conn, middle @ self.nodes[conn], [(w, N, sign * dN[along]) for w, N, dN in shapes]))

        x, wx = np.polynomial.legendre.leggauss(self._own(0) // 2)
        for stack in stacks.values():
            low = min(stack, key=lambda e: self.heights[e][0])
            top = max(stack, key=lambda e: self.heights[e][1])
            edge(low, [(w, a, -1.0) for a, w in zip(x, wx)], 0, 1.0)
            edge(top, [(w, a, 1.0) for a, w in zip(x, wx)], 0, -1.0)
            for row, xi in ((0, -1.0), (-2, 1.0)):
                j = int(self.elements[low][:self._own(low)][row]) // 2
                if self.joints[j] < 0 and ends[j] == 1:
                    for e in stack:
                        edge(e, [(w, xi, b) for b, w in zip(x, wx)], 1, xi)
        return out

    def require(self, what: str) -> None:
        raise NotImplementedError(f"{what} is not available for shear-deformable walls (WallMesh) yet; mesh the walls "
                                  "with SectionMesh.from_thin_walled")


def _point(section, end: _End) -> int:
    w = section.walls[end[0]]
    return int((w.start, w.end)[end[1]])


def _ends_at_faces(section, laminates, lines: Sequence[WallLine]):
    """``thin_walled.junctions.wall_ends``; with curved walls, point by point on the walls' tangents there."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall
    from anisotropic_section_model.thin_walled.junctions import wall_ends

    if all(line.curve is None for line in lines):
        return wall_ends(section, laminates)
    out: Dict[int, List[Any]] = {w.wall_id: [None, None] for w in section.walls}
    for pid, place in section.points.items():
        points: Dict[int, Any] = {0: tuple(place)}
        walls: List[Any] = []
        sides: List[Tuple[int, int]] = []
        for w, line in zip(section.walls, lines):
            for side in (0, 1):
                if (w.start, w.end)[side] == pid:
                    k = len(walls) + 1
                    away = (1.0 - 2.0 * side) * line.length * line.tangent(float(side))
                    points[k] = tuple(np.asarray(place, dtype=np.float64) + away)
                    walls.append(MidlineWall(k, *((k, 0) if side else (0, k)), w.laminate_id))
                    sides.append((w.wall_id, side))
        if len(walls) < 2:
            continue
        ids = {k + 1: wall_id for k, (wall_id, _) in enumerate(sides)}
        local = wall_ends(MidlineGeometry(points, walls), laminates)
        for k, (wall_id, side) in enumerate(sides):
            end = local[k + 1][side]
            out[wall_id][side] = end if end.host is None else end._replace(host=ids[end.host])
    return out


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


def _wall_cuts(section, laminates, lines: Sequence[WallLine], smooth: Sequence[Tuple[_End, _End]],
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
                near = np.ptp(laminates[host.laminate_id].interfaces) if straining else 1e-9 * line.length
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


def _between(heights: Tuple[float, float], zeta: float) -> Tuple[float, float]:
    """The part of a ply between the reference line and height ``zeta``, as limits of an integral
    from 0 to ``zeta``."""
    lo, hi = heights
    return (min(max(lo, 0.0), zeta), min(hi, zeta)) if zeta > 0.0 and hi > 0.0 else (
        (max(min(hi, 0.0), zeta), max(lo, zeta)) if zeta < 0.0 and lo < 0.0 else (0.0, 0.0))


def _condensed(C: Array, scale: Array) -> Array:
    """``C`` in wall axes with ``sigma_nn = 0`` and its transverse shear strains scaled."""
    C = C - np.outer(C[:, 2], C[2]) / C[2, 2]
    C[2], C[:, 2] = 0.0, 0.0
    Q = np.eye(6)
    Q[np.ix_(_SHEAR, _SHEAR)] = scale
    return np.asarray(Q.T @ C @ Q)


def _material(ply, materials: Optional[Mapping[object, SolidMaterial]]) -> AnySolidMaterial:
    given = material_lookup(materials, ply.material)
    return material_from_card(ply.material) if given is None else given


def _shear_scale(lam, materials: Optional[Mapping[object, SolidMaterial]]) -> Array:
    """``G`` with ``sum_k t_k G^T C_k G = H``, the laminate's transverse shear stiffness:
    ``G = P^-1/2 (P^1/2 H P^1/2)^1/2 P^-1/2`` with ``P`` the plain sum (5/6 in one ply gives
    ``G = sqrt(5/6)``)."""
    P = np.zeros((2, 2))
    for ply in lam.lcm_plies:
        C = _condensed(_material(ply, materials).stiffness_in_section(float(np.degrees(ply_angle_rad(ply))), 0.0), np.eye(2))
        P += ply.thickness * C[np.ix_(_SHEAR, _SHEAR)]
    H = np.asarray(FSDTModel("equilibrium").transverse_shear_matrix(lam.laminate), dtype=np.float64)
    r = _sqrt(P)
    ri = np.linalg.inv(r)
    return ri @ _sqrt(r @ H @ r) @ ri
