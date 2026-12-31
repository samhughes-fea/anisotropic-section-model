# anisotropic_section_model/solid/wall_shape.py
"""The lines, directors and plies of walls that shear (the base of ``solid.wall_mesh.WallMesh``).

Where a wall runs, how its rows of nodes move with it, and the strains and the stiffness of
one ply at a point of it. How walls meet is in ``solid.wall_joints``, how they thicken as they
strain in ``solid.wall_thickening``.

See Also
--------
docs/r/R2_coupled_thin_walled.md, section 3.12
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from functools import lru_cache
from typing import Any, Callable, Dict, Iterator, List, Mapping, Optional, Self, Sequence, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
from laminate_constitutive_model import AnisotropicProperties3D, FSDTModel, Laminate, MaterialCard, Ply

from anisotropic_section_model.solid.elements import gauss
from anisotropic_section_model.solid.mesh import OutlineEdge, SectionMesh
from anisotropic_section_model.solid.node_map import NodeMap
from anisotropic_section_model.solid.wall_corner import _PLANE, CornerLaw, JointLaw, WallPly, _to_wall
from anisotropic_section_model.solid.wall_line import WallLine

__all__ = ["WallShape"]

Array = npt.NDArray[np.float64]

#: walls whose directions differ by less than this sine run on in one line: the rotation about
#: their common normal, which only the turn between them holds, is left out
_IN_LINE = 1e-4
#: transverse shears in wall axes, ``(tau_sn, tau_xn)``, in the order of ``VOIGT``
_SHEAR = [3, 4]
#: where a stiffness in ``VOIGT`` order couples the transverse shears with the other strains
_COUPLES = np.isin(np.arange(6), _SHEAR)[:, None] != np.isin(np.arange(6), _SHEAR)[None, :]


@lru_cache(maxsize=None)
def _line(order: int) -> Tuple[Array, Array]:
    """Nodes on ``[-1, 1]`` (denser at the ends) and the monomial coefficients (power, node) of
    their Lagrange polynomials."""
    x = np.cos(np.pi * np.arange(order, -1, -1) / order)
    return x, np.linalg.inv(np.vander(x, order + 1, increasing=True))


def _sqrt(A: Array) -> Array:
    w, V = np.linalg.eigh(A)
    return np.asarray((V * np.sqrt(w)) @ V.T)


class CornerPoint:
    """A corner in the solver's sums over points: strain operators and stiffness like those of
    a quadrature point, with no mass, no material and no stress to report."""

    def __init__(self, element: int, dofs: npt.NDArray[np.int64], Z: Array, B: Array, Nx: Array, C: Array, N: Array) -> None:
        self.element, self.dofs, self.Z, self.B, self.Nx, self.C, self.N = element, dofs, Z, B, Nx, C, N
        self.weight = 1.0
        self.y, self.z, self.dN = 0.0, 0.0, np.zeros((2, 0))  # of a point of a ply (``WallMesh.ply_point``)
        self.stacks: List[int] = []                           # the elements whose unknowns ``dofs`` are, in order
        #: the strains it reads from the walls, by wall end: ``(element, xi, eta, H (6, 6))``, its own strain
        #: being the sum of ``H`` times the ply's (section axes), besides the turns in the rows ``turns``
        self.reads: List[List[Tuple[int, float, float, Array]]] = []
        self.turns: List[int] = []
        self.normals: List[int] = []                          # the places in ``dofs`` of the ends' directors
        self.bonds = False                                    # whether it holds the walls' whole strains (``_bonds``)
        #: whether it is the law of a joint, with an energy of its own, or a stiffness that holds a strain near zero (``_shallow_point``)
        self.is_law = self.holds = False
        self.Cd: Optional[Array] = None
        # as a point of a tapered section (``_Point``): the law moves with the section
        self.k, self.Tb, self.rate, self.C0, self.B0 = None, None, None, C, B
        self.S: Optional[Array] = None
        self.plain: Optional[Tuple[Array, Array]] = None
        self.own_rates: Optional[Tuple[Array, Array, Array, float]] = None
        #: ``B0`` and ``own_rates`` where the plies have the taper's tilt, as in ``C`` (``_station_operators``)
        self.tilted: Optional[Tuple[Array, Tuple[Array, Array, Array, float]]] = None
        self.C_x: Optional[Array] = None
        self.C0_x: Optional[Array] = None


#: an end of a wall: (the wall's place in the section's list, 0 at its start or 1 at its end)
_End = Tuple[int, int]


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


def _condensed(ply: WallPly, scale: Array) -> Array:
    """The stiffness of ``ply`` in wall axes with no stress on the wall's plane from the strains in it, and its
    transverse shear strains scaled. Where a ply's fibres are tilted those strains shear it, which the
    plies do each on its own: the walls' normals do not follow (R2 section 3.19)."""
    out = np.zeros((6, 6))
    out[np.ix_(_PLANE, _PLANE)] = ply.plane[0]
    C = ply.stiffness
    G = C[np.ix_(_SHEAR, _SHEAR)] - np.outer(C[_SHEAR, 2], C[2, _SHEAR]) / C[2, 2]
    out[np.ix_(_SHEAR, _SHEAR)] = scale.T @ G @ scale
    return out


def _shear_scale(plies: Sequence[WallPly]) -> Array:
    """``G`` with ``sum_k t_k G^T C_k G = H``, the laminate's transverse shear stiffness:
    ``G = P^-1/2 (P^1/2 H P^1/2)^1/2 P^-1/2`` with ``P`` the plain sum (5/6 in one ply gives
    ``G = sqrt(5/6)``). Where a ply couples transverse shear with the strains in its plane, ``G`` is that
    of the plies without the coupling."""
    P = np.sum([(p.high - p.low) * _condensed(p, np.eye(2))[np.ix_(_SHEAR, _SHEAR)] for p in plies], axis=0)
    laminate = Laminate([Ply(MaterialCard(f"ply {k}", AnisotropicProperties3D(np.where(_COUPLES, 0.0, p.stiffness)), None), p.high - p.low)
                         for k, p in enumerate(plies)])
    H = np.asarray(FSDTModel("equilibrium").transverse_shear_matrix(laminate), dtype=np.float64)
    r = _sqrt(P)
    ri = np.linalg.inv(r)
    return ri @ _sqrt(r @ H @ r) @ ri


@dataclass
class WallShape(SectionMesh):
    """The geometry and the plies of a ``WallMesh``, whose docstring has the fields."""

    heights: List[Tuple[float, float]] = field(default_factory=list)
    joints: npt.NDArray[np.int64] = field(default_factory=lambda: np.zeros(0, dtype=np.int64))
    shear_scale: Dict[int, Array] = field(default_factory=dict)
    corner_laws: Dict[int, Union[CornerLaw, JointLaw]] = field(default_factory=dict)
    #: the place of each wall node's wall in the section's list, and how far along the wall the
    #: node is (0 to 1)
    spans: List[Tuple[int, float]] = field(default_factory=list)
    #: whether each element's reference line is curved (``alpha`` is then its chord's direction)
    curved: List[bool] = field(default_factory=list)
    #: whether the walls' thickness follows their strains where they are curved (``corners="straining"``)
    thickens: bool = False
    #: each wall of the section: its two section points and its laminate id
    walls: List[Tuple[int, int, int]] = field(default_factory=list)
    #: in the mesh of a tapered section's analysis (``taper_turns``), how many rows of each element
    #: are its own (a position and a normal per wall node): the rest are the normals of the other
    #: walls at its joints, which take no part in its shape functions. Empty: all are its own
    own: List[int] = field(default_factory=list)
    #: the wall ends that share a director (``_smooth_pairs``)
    smooth: List[Tuple[_End, _End]] = field(default_factory=list)
    #: not used any more; the constructor's arguments keep their places
    _law_of: Dict[int, Callable[[float], Union[CornerLaw, JointLaw]]] = field(default_factory=dict, repr=False)
    #: where each wall node stands from its joint (zero unless the wall ends short of it)
    offsets: Array = field(default_factory=lambda: np.zeros((0, 2)))
    #: ``{joint: ((n_y, n_z), grip)}``, where a wall's foot stiffens the wall under it, whose
    #: normal is ``n``, against transverse shear (``thin_walled.junctions.WallEnd.grip``)
    grips: Dict[int, Tuple[Tuple[float, float], float]] = field(default_factory=dict)
    joint_laws: Dict[int, JointLaw] = field(default_factory=dict)
    #: not used any more, as ``_law_of``
    _joint_law_of: Dict[int, Callable[[Tuple[float, ...]], Optional[JointLaw]]] = field(default_factory=dict, repr=False)
    slopes: List[Tuple[float, float]] = field(default_factory=list)
    #: per station, the factor on its plies' transverse shear strains
    _station_scale: Dict[int, Array] = field(default_factory=dict, repr=False)
    #: the laminates at the two ends of each wall of the section
    ends: List[Tuple[Any, Any]] = field(default_factory=list, repr=False)
    _leaning: Optional[Dict[int, bool]] = field(default=None, repr=False)
    #: the laws found so far, by what they depend on; shared with the meshes made from this one
    _known: Dict[Tuple[Any, ...], Any] = field(default_factory=dict, repr=False)
    #: what ``from_thin_walled`` made it from: ``(section, laminates, its other arguments)``
    made_from: Optional[Tuple[Any, Dict[int, Any], Dict[str, Any]]] = field(default=None, repr=False)

    def _wall_of(self) -> List[int]:
        """Per wall node, the place of its wall in the section's list."""
        return [i for i, _ in self.spans]

    def _tilt(self, tilts: Mapping[_End, float]) -> None:
        """Turn the directors, so far the walls' normals, along the walls by ``tilts`` at their ends."""
        for j, (i, u) in enumerate(self.spans):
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

    def ply_coordinate(self, e: int, y: float, z: float) -> float:
        """Where between the faces of its ply, from -1 to 1, the point ``(y, z)`` of element ``e`` is."""
        X, at = self.nodes[self.elements[e][:self._own(e)]], np.array([y, z])
        coefficients = _line(self._own(e) // 2 - 1)[1]
        chord, height = X[-2] - X[0], 0.0
        xi = float(np.clip(2.0 * (at - X[0]) @ chord / (chord @ chord) - 1.0, -1.0, 1.0))
        for _ in range(20):                               # Newton: point = line(xi) + height d(xi)
            N, along = xi ** np.arange(coefficients.shape[0]) @ coefficients, self._along(e, xi)
            d = N @ X[1::2]
            step = np.linalg.solve(np.column_stack([along @ X[0::2] + height * (along @ X[1::2]), d]),
                                   at - N @ X[0::2] - height * d)
            xi, height = xi + float(step[0]), height + float(step[1])
            if np.abs(step).max() < 1e-13:
                break
        lo, hi = self._faces(e, xi)
        return (2.0 * height - lo - hi) / (hi - lo)

    def alpha_at(self, e: int, N: Array) -> float:
        return self._angle(e, self._place(e, N)[0]) if self.curved and self.curved[e] else self.alpha[e]

    def _faces(self, e: int, xi: float) -> Tuple[float, float]:
        """The heights of a ply's faces at ``xi`` along its element."""
        lo, hi = self.heights[e]
        if not self.slopes:
            return lo, hi
        a, b = self.slopes[e]
        return lo + xi * a, hi + xi * b

    def _thickness(self, stack: Sequence[int], xi: float) -> float:
        return self._faces(stack[-1], xi)[1] - self._faces(stack[0], xi)[0]

    def _out(self, stack: Sequence[int], xi: float) -> float:
        """The angle [rad] at which a wall leaves the joint at its end ``xi``."""
        d = -np.sign(xi) * self._direction(stack[0], xi)
        return float(np.arctan2(d[1], d[0]))

    def _angles(self, ends) -> Tuple[float, ...]:
        """The directions of a joint's walls against the first one's."""
        first = self._out(*ends[0][1:])
        return tuple(round(float(np.angle(np.exp(1j * (self._out(stack, xi) - first)))), 12) for _, stack, xi in ends)

    def _centre(self, e: int) -> Array:
        own = self.elements[e][:self._own(e)]
        N = self.element_shape(e, 0.0, 0.0)[0][:own.size]
        return np.asarray(N @ self.nodes[own])

    def _ply_strains(self, e: int, xi: float, eta: float, rates, taper=None) -> Tuple[Array, Array, Array]:
        """``(Z, B, N_x)`` of the strains (6, ...) at a point of a ply, in wall axes."""
        to_wall = _to_wall(self._angle(e, xi))
        p = self.ply_point(e, xi, eta, rates, taper)
        return to_wall @ p.Z, to_wall @ p.B, to_wall @ p.Nx

    def ply_point(self, e: int, xi: float, eta: float, rates=None, taper=None) -> "CornerPoint":
        """A point of a ply at ``(xi, eta)`` with its strain operators, section axes, and no stiffness."""
        from anisotropic_section_model.solid.section_analysis import _curved, _operators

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
        dofs = (3 * self.elements[e][:, None] + np.arange(3)[None, :]).ravel()
        out = CornerPoint(e, dofs, Z, B, Nx, np.zeros((6, 6)), N)
        out.y, out.z, out.dN = float(y), float(z), dN
        return out

    def _turn(self, ends) -> float:
        (_, sa, xa), (_, sb, xb) = ends
        into, away = self._direction(sa[0], xa) * np.sign(xa), -self._direction(sb[0], xb) * np.sign(xb)
        return float(np.arctan2(into[0] * away[1] - into[1] * away[0], into @ away))

    def normal_rows(self) -> npt.NDArray[np.int64]:
        """The rows of ``nodes`` that hold the walls' normals."""
        return np.arange(1, len(self.nodes), 2)

    # ------------------------------------------------------------------ elements
    def _own(self, e: int) -> int:
        return self.own[e] if self.own else int(self.elements[e].size)

    def _for_taper(self) -> Self:
        """This mesh with the normals of the other walls at its joints in each element (``own``)."""
        if self.own:
            return self
        at: Dict[int, List[int]] = {}
        for j, joint in enumerate(self.joints):
            if joint >= 0 and not self._free(int(joint)):
                at.setdefault(int(joint), []).append(j)
        elements: List[npt.NDArray[np.int64]] = []
        for conn in self.elements:
            mine = [int(r) // 2 for r in conn[0::2]]
            more = [2 * j + 1 for m in mine for j in at.get(int(self.joints[m]), []) if j not in mine]
            elements.append(np.concatenate([conn, np.array(sorted(set(more)), dtype=conn.dtype)]) if more else conn)
        return replace(self, elements=elements, own=[int(conn.size) for conn in self.elements])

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
        lo, hi = self._faces(e, xi)
        zeta, half = 0.5 * (lo + hi) + 0.5 * eta * (hi - lo), 0.5 * (hi - lo)
        # xi runs along s and eta along n
        own, rows = 2 * order + 2, int(self.elements[e].size)
        out, grad = np.zeros(rows), np.zeros((2, rows))
        out[0:own:2], out[1:own:2] = N, zeta * N
        grad[0, 0:own:2], grad[0, 1:own:2], grad[1, 1:own:2] = dN, zeta * dN, half * N
        if self.slopes:
            a, b = self.slopes[e]
            grad[0, 1:own:2] += (0.5 * (a + b) + 0.5 * eta * (b - a)) * N
        return out, grad

    def element_quadrature(self, e: int) -> Tuple[Array, Array]:
        """Gauss points: ``order + 1`` along the wall, two through the ply (exact on a
        straight section)."""
        x, wx = gauss(self._own(e) // 2)
        z, wz = gauss(2)
        return np.array([(a, b) for a in x for b in z]), np.array([p * q for p in wx for q in wz])

    def _ply_stiffness(self, e: int) -> Array:
        """The ply's 3D stiffness in wall axes."""
        return np.asarray(self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], 0.0, self.tilt_of(e)))

    def _find_shear_scales(self) -> None:
        assert self.plies is not None
        self.shear_scale, self._station_scale = {}, {}
        for station, stack in self._stacks().items():
            plies = [WallPly(self._ply_stiffness(e), *self.heights[e]) for e in stack]
            key = ("shear", *(p.key() for p in plies))
            if key not in self._known:
                self._known[key] = _shear_scale(plies)
            self._station_scale[station] = self._known[key]
            self.shear_scale.setdefault(self.plies[stack[0]][0], self._known[key])  # type: ignore[index]

    def _wall_stiffness(self, e: int) -> Array:
        """The ply's stiffness in wall axes ``(x, s, n)``: ``sigma_nn = 0`` and the transverse
        shear part scaled to the laminate's."""
        assert self.stations is not None
        return _condensed(WallPly(self._ply_stiffness(e), *self.heights[e]), self._station_scale[int(self.stations[e])])  # type: ignore[arg-type]

    def element_stiffness(self, e: int, alpha: Optional[float] = None) -> Array:
        """Stiffness (6, 6) of the ply in section axes, as a wall carries it (class notes); on a
        curved wall where it runs in the direction ``alpha``."""
        T = _to_wall(self.alpha[e] if alpha is None else alpha).T
        C = self._ply_stiffness(e) if self._leans(e) else self._wall_stiffness(e)
        if self._leans(e):                                    # its strains are its own (``thicken``)
            C = C - np.outer(C[:, 2], C[2]) / C[2, 2]
        C = T @ C @ T.T
        return np.asarray(0.5 * (C + C.T))

    def axial_modulus(self, e: int) -> float:
        """Axial modulus with ``sigma_ss = sigma_nn = 0`` and the shear strains held."""
        C = self._wall_stiffness(e)
        return float(C[0, 0] - C[0, 1] ** 2 / C[1, 1])

    # ------------------------------------------------------------------ what the solver reads
    def _free(self, joint: int) -> bool:
        """Whether the walls at a joint may turn against each other."""
        return joint in self.corner_laws or joint in self.joint_laws

    def _hangs_from(self, i: int, members: Sequence[int]) -> List[int]:
        """Which of the wall nodes at a joint carry the end of its member ``i``, alike: those of the
        wall it stands on, on both sides of its foot, or itself at a corner of two walls."""
        v = self.offsets[members[i]]
        along = {k: abs(float(v @ self.nodes[2 * j + 1])) for k, j in enumerate(members) if not self.offsets[j].any()}
        return [k for k, x in along.items() if x > (1.0 - 1e-6) * max(along.values())] or [i]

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
                        on = self._hangs_from(i, members)
                        for k in on:
                            block[6 * i + 1:6 * i + 3, 3 + k] = -vz / len(on), vy / len(on)
                            block[6 * i, 3 + many + k] = (vy * units[k, 0] + vz * units[k, 1]) / len(on)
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
        missing = sorted({p for a, b, _ in self.walls for p in (a, b)} - set(point_rates))
        if missing:
            raise ValueError(f"no rate given for section points {missing}")
        thickness_rates = thickness_rates or {}
        out = np.zeros_like(self.nodes)
        tilt_rates = self._tilt_rates(point_rates)
        for j, (i, u) in enumerate(self.spans):
            a, b, laminate = self.walls[i]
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
        ends = [j for j, (_, u) in enumerate(self.spans) if u in (0.0, 1.0)]
        rates = {p: np.asarray(v, dtype=np.float64) for p, v in point_rates.items()}
        step = 1e-4 * self.size / max(max(float(np.abs(v).max()) for v in rates.values()), 1e-300)
        ahead, behind = (_tilts(self.smooth, [
            WallLine(self.nodes[2 * a] + s * step * rates[start], self.nodes[2 * b] + s * step * rates[end])
            for a, b, (start, end, _) in zip(ends[0::2], ends[1::2], self.walls)]) for s in (1.0, -1.0))
        return {end: (ahead[end] - behind[end]) / (2.0 * step) for end in ahead}

    def _ends(self, j: int) -> Tuple[int, int]:
        """The first and last wall node of the wall that wall node ``j`` is on."""
        first = j
        while self.spans[first][1] != 0.0:
            first -= 1
        last = j
        while self.spans[last][1] != 1.0:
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
        S = self.map_rate(rates)
        out: Dict[int, Array] = {}
        for e, conn in enumerate(self.elements):
            dofs = (3 * conn[:, None] + np.arange(3)[None, :]).ravel()
            block = S[dofs][:, dofs].toarray()
            if np.abs(block).max() > 0.0:
                out[e] = block
        return out

    def map_rate(self, rates: Array) -> sp.csr_matrix:
        """``S = T' L`` for the whole section (``taper_turns``)."""
        step = 1e-3 / max(float(np.abs(rates).max()), 1e-300)
        ahead, behind = (replace(self, nodes=self.nodes + s * step * rates).node_map().T for s in (1.0, -1.0))
        return sp.csr_matrix((ahead - behind) / (2.0 * step) @ self.node_map().left)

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

    def hung(self) -> List[Tuple[int, List[int], Array]]:
        """The walls that end on a face: ``(row of the wall's end, rows of the normals it hangs from, offset)``."""
        if not self.offsets.size:
            return []
        groups: Dict[int, List[int]] = {}
        for j, joint in enumerate(self.joints):
            if joint >= 0:
                groups.setdefault(int(joint), []).append(j)
        return [(2 * j, [2 * members[k] + 1 for k in (self._hangs_from(i, members) if self._free(joint) else [i])],
                 self.offsets[j])
                for joint, members in groups.items() for i, j in enumerate(members) if self.offsets[j].any()]

    def _leans(self, e: int) -> bool:
        """Whether a ply at the station of element ``e`` shears under the strains in the wall's plane."""
        assert self.stations is not None
        if self._leaning is None:
            self._leaning = {station: any(np.abs(C[_COUPLES]).max() > 1e-9 * np.abs(C).max()
                                          for C in (self._ply_stiffness(k) for k in stack))
                             for station, stack in self._stacks().items()}
        return self._leaning[int(self.stations[e])]  # type: ignore[arg-type]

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

        x, wx = gauss(self._own(0) // 2)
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
