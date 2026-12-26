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
they are given a law of their own (``corners="straining"``, ``solid.wall_corner``). The
rotation about a wall's own normal strains nothing in a single wall: a point where every wall
runs in one line, or that ends a wall, has no such unknown.

See Also
--------
docs/r/R2_coupled_thin_walled.md, sections 3.12 and 3.13
"""

from __future__ import annotations

from dataclasses import dataclass, field
from functools import lru_cache
from typing import Any, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
from laminate_constitutive_model.laminate_kinematics import FSDTModel
from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_axes, material_from_card
from anisotropic_section_model.solid.mesh import OutlineEdge, SectionMesh
from anisotropic_section_model.solid.node_map import NodeMap
from anisotropic_section_model.solid.wall_corner import FREE, SHALLOW, CornerLaw, WallPly, corner_law, sharp_corner
from anisotropic_section_model.thin_walled.laminate import material_lookup, ply_angle_rad

__all__ = ["WallMesh"]

Array = npt.NDArray[np.float64]

#: walls whose directions differ by less than this sine run on in one line: the rotation about
#: their common normal, which only the turn between them holds, is left out
_IN_LINE = 1e-4
#: legs of the 2D corner that gives a sharp corner's law, in wall thicknesses, and its elements
#: along each
_LEG, _LEG_ELEMENTS = 8.0, 32
#: stiffness that holds a corner to its law, times the wall's own over a thickness: that of the
#: turn (divided by the turn's angle) and that of the walls' normals. A corner gives by about
#: ``M / (C t^2)`` itself; a much larger value would lock a mode basis, whose fields meet the
#: law only together
_HOLD_TURN, _HOLD_NORMALS = 5.0, 100.0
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


def _corner_mesh(turn: float, leg: float, laminates, forward, materials) -> SectionMesh:
    """The 2D corner of two walls with their laminates, each wall drawn the way it runs."""
    from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall

    points = {1: (-leg, 0.0), 2: (0.0, 0.0), 3: (leg * float(np.cos(turn)), leg * float(np.sin(turn)))}
    first, second = ((1, 2) if forward[0] else (2, 1)), ((2, 3) if forward[1] else (3, 2))
    geometry = MidlineGeometry(points, [MidlineWall(1, *first, 1), MidlineWall(2, *second, 2)])
    return SectionMesh.from_thin_walled(geometry, {1: laminates[0], 2: laminates[1]}, elements_along=_LEG_ELEMENTS,
                                        materials=materials)


class CornerPoint:
    """A corner in the solver's sums over points: strain operators and stiffness like those of
    a quadrature point, with no mass, no material and no stress to report."""

    def __init__(self, element: int, dofs: npt.NDArray[np.int64], Z: Array, B: Array, Nx: Array, C: Array, N: Array) -> None:
        self.element, self.dofs, self.Z, self.B, self.Nx, self.C, self.N = element, dofs, Z, B, Nx, C, N
        self.weight = 1.0
        self.Cd: Optional[Array] = None


@dataclass
class WallMesh(SectionMesh):
    """Shear-deformable walls for ``SolidSectionAnalysis`` (build with ``from_thin_walled``).

    Rows ``2 j`` and ``2 j + 1`` of ``nodes`` are wall node ``j``: its position and its
    director, the unit wall normal ``n = x cross s``. An element is one ply over one wall
    element; its natural coordinates run along the wall (``xi``) and up through the ply
    (``eta``).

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

    Notes
    -----
    So far it gives the 6 x 6, mass, restrained warping, stresses, thermal response, loads
    along the beam, static spectrum and mode bases of straight, curved and twisted sections. Other outputs raise
    ``NotImplementedError``. The ply stresses in the wall's plane are those of laminate theory.
    The transverse shears have the right resultant but not the right shape through the wall,
    and ``strain`` leaves out the thickness change.
    """

    heights: List[Tuple[float, float]] = field(default_factory=list)
    joints: npt.NDArray[np.int64] = field(default_factory=lambda: np.zeros(0, dtype=np.int64))
    shear_scale: Dict[int, Array] = field(default_factory=dict)
    corner_laws: Dict[int, CornerLaw] = field(default_factory=dict)

    # ------------------------------------------------------------------ builder
    @classmethod
    def from_thin_walled(cls, section, laminates: Mapping[int, Any], elements_along: int = 1,
                         order: int = 4, materials: Optional[Mapping[object, SolidMaterial]] = None,
                         corners: str = "rigid") -> "WallMesh":
        """The walls of a ``thin_walled.MidlineGeometry`` with ``WallLaminate`` s, each wall
        ``elements_along`` elements of the given ``order``. Ply materials become
        ``SolidMaterial.from_ply`` unless ``materials`` maps a ply's material to one.

        ``corners="rigid"`` keeps the angle between the walls at every section point.
        ``corners="straining"`` lets a corner of two walls change it as the plies strain along
        and through the walls (R2 section 3.13): where the walls turn by less than 30 degrees
        by the law of a gradual turn, else by that of a mitred corner, for which each
        different corner is solved once as a small 2D section. Points where three or more
        walls meet stay rigid."""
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
        nodes: List[Array] = []
        joints: List[int] = []
        out: Dict[str, List[Any]] = {k: [] for k in ("elements", "ids", "theta", "alpha", "plies", "heights", "stations")}
        ids: Dict[object, int] = {}
        mats: Dict[int, Any] = {}
        station = 0
        for w in section.walls:
            a, b = (np.asarray(p, dtype=np.float64) for p in section.endpoints(w))
            n = np.asarray(section.normal(w), dtype=np.float64)
            t = np.asarray(section.tangent(w), dtype=np.float64)
            lam = laminates[w.laminate_id]
            first, last = len(joints), elements_along * order
            for j in range(last + 1):
                e, k = divmod(j, order)
                u = 1.0 if j == last else (e + 0.5 * (1.0 + line[k])) / elements_along
                nodes += [a + u * (b - a), n]
                end = {0: w.start, last: w.end}.get(j)
                joints.append(end if end is not None and count[end] > 1 else -1)
            z = lam.interfaces
            for e in range(elements_along):
                conn = 2 * (first + e * order + np.repeat(np.arange(order + 1), 2)) + np.tile([0, 1], order + 1)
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
                station += 1
        mesh = cls(np.array(nodes), out["elements"], ["wall"] * len(out["elements"]), out["ids"], out["theta"],
                   out["alpha"], mats, section_id=getattr(section, "section_id", None), plies=out["plies"],
                   stations=out["stations"], heights=out["heights"], joints=np.array(joints, dtype=np.int64),
                   shear_scale={int(i): _shear_scale(laminates[i], materials)
                                for i in sorted({w.laminate_id for w in section.walls})})
        if mesh.n_parts() > 1:
            raise ValueError(f"section {mesh.section_id}: its walls are not joined into one piece")
        if corners == "straining":
            mesh.corner_laws = mesh._corner_laws(laminates, materials)
        return mesh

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
                j = int(self.elements[stack[0]][row]) // 2
                if self.joints[j] >= 0:
                    out.setdefault(int(self.joints[j]), []).append((j, stack, xi))
        return out

    def _direction(self, e: int) -> Array:
        """The unit vector along the wall of element ``e``."""
        a = np.radians(self.alpha[e])
        return np.array([np.cos(a), np.sin(a)])

    def _wall_plies(self, stack: Sequence[int]) -> List[WallPly]:
        return [WallPly(np.asarray(self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], 0.0)),
                        *self.heights[e]) for e in stack]

    def _corner_laws(self, laminates: Mapping[int, Any], materials) -> Dict[int, CornerLaw]:
        """The law of every corner of two walls that turns: the path runs along the first wall
        into the corner and along the second out of it."""
        assert self.plies is not None
        out: Dict[int, CornerLaw] = {}
        known: Dict[Tuple[Any, ...], CornerLaw] = {}
        for point, ends in self._wall_ends().items():
            if len(ends) != 2:
                continue
            (_, sa, xa), (_, sb, xb) = ends
            into, away = self._direction(sa[0]) * np.sign(xa), -self._direction(sb[0]) * np.sign(xb)
            turn = float(np.arctan2(into[0] * away[1] - into[1] * away[0], into @ away))
            if abs(np.sin(turn)) < _IN_LINE:
                continue                                      # in one line, or folded back on itself
            la, lb = self.plies[sa[0]][0], self.plies[sb[0]][0]  # type: ignore[index]
            key = (la, xa, lb, xb, round(turn, 9))
            if key not in known:
                A = self._wall_plies(sa) if xa > 0.0 else [p.reversed() for p in self._wall_plies(sa)]
                B = self._wall_plies(sb) if xb < 0.0 else [p.reversed() for p in self._wall_plies(sb)]
                if abs(turn) < SHALLOW:
                    known[key] = corner_law(turn, A, B)
                else:
                    t = max(sum(p.high - p.low for p in w) for w in (A, B))
                    known[key] = sharp_corner(_corner_mesh(turn, _LEG * t, (laminates[la], laminates[lb]),
                                                           (xa > 0.0, xb < 0.0), materials), turn, _LEG * t, A, B)
            out[point] = known[key]
        return out

    def _end_strains(self, stack: Sequence[int], xi: float, rates) -> Tuple[Array, Array, Array]:
        """``(Z, B, N_x)`` rows (3, ...) of a wall's mean strains ``(xx, ss, xs)`` at its end."""
        from anisotropic_section_model.solid.section_analysis import _curved, _operators

        total, height = [np.zeros((3, 6)), np.zeros(0), np.zeros(0)], 0.0
        for e in stack:
            lo, hi = self.heights[e]
            w = 0.5 * (hi - lo)
            to_wall = bond_matrix_3d(material_axes(0.0, self.alpha[e], 0.0)).T[[0, 1, 5]]
            X = self.nodes[self.elements[e]]
            for eta in (-1.0 / np.sqrt(3.0), 1.0 / np.sqrt(3.0)):
                N, dN = self.element_shape(e, xi, eta)
                y, z = N @ X
                dN = np.linalg.solve(dN @ X, dN)
                Z, B, Nx = _operators(y, z, N, dN)
                if rates is not None:
                    Z, B, Nx = _curved(y, z, N, dN, Z, B, Nx, rates)[:3]
                total = [w * to_wall @ op if not t.size else t + w * to_wall @ op for t, op in zip(total, (Z, B, Nx))]
                height += w
        return total[0] / height, total[1] / height, total[2] / height

    def corner_points(self, rates=None) -> List["CornerPoint"]:
        """The corners as points of the strain energy (R2 (R2.23)): the ``ss`` strain of each is
        the turn at the corner less what the walls' strains give it, the ``xs`` strain the
        same for the walls' normals, both held to zero by a stiffness."""
        ends = self._wall_ends()
        out = []
        for count, (point, law) in enumerate(self.corner_laws.items()):
            pair = ends[point]
            size = self.elements[pair[0][1][0]].size
            nodes = np.concatenate([self.elements[stack[0]] for _, stack, _ in pair])
            Z, B, Nx = np.zeros((6, 6)), np.zeros((6, 3 * nodes.size)), np.zeros((6, 3 * nodes.size))
            bend = shear = 0.0
            for k, ((j, stack, xi), G) in enumerate(zip(pair, (law.A, law.B))):
                e0 = stack[0]
                out_of = 1.0 if k else -1.0                   # B less A
                along = -np.sign(xi) * out_of                 # the wall against the path
                at = 3 * (k * size + (size - 1 if xi > 0.0 else 1))                       # the end's director
                ny, nz = self.nodes[2 * j + 1]
                B[1, at + 1:at + 3] += out_of * np.array([-nz, ny])
                if law.normals:
                    order = size // 2 - 1
                    powers = np.arange(order + 1)
                    slope = (powers * xi ** np.maximum(powers - 1, 0)) @ _line(order)[1]
                    X = self.nodes[self.elements[e0][0::2]]
                    slope *= 2.0 / float(np.linalg.norm(X[-1] - X[0]))
                    B[5, at] += out_of * along
                    B[5, 3 * k * size:3 * (k + 1) * size:6] += np.tan(0.5 * law.angle) * along * slope
                H = 0.5 * G * np.array([1.0, 1.0, along])
                Zs, Bs, Ns = self._end_strains(stack, xi, rates)
                part = slice(3 * k * size, 3 * (k + 1) * size)
                for row, h in ((1, H[0]), (5, H[1])):
                    Z[row] -= h @ Zs
                    B[row, part] -= h @ Bs
                    Nx[row, part] -= h @ Ns
                t = self.heights[stack[-1]][1] - self.heights[stack[0]][0]
                C = self._wall_stiffness(e0)
                bend, shear = max(bend, C[1, 1] * t * t), max(shear, C[5, 5] * t * t)
            stiffness = np.zeros((6, 6))
            stiffness[1, 1] = _HOLD_TURN / abs(law.angle) * bend
            stiffness[5, 5] = _HOLD_NORMALS * shear if law.normals else 0.0
            dofs = (3 * nodes[:, None] + np.arange(3)[None, :]).ravel()
            out.append(CornerPoint(len(self.elements) + count, dofs, Z, B, Nx, stiffness, np.zeros(nodes.size)))
        return out

    def corner_free_strains(self, free_strains: Array, points: Sequence[Any]) -> Array:
        """The corners' own turn under the plies' free strains, each ply's mean through its
        thickness at the wall's end (R2 (R2.24)), as the free strain of ``corner_points``."""
        out = np.zeros((len(self.corner_laws), 6))
        if not self.corner_laws:
            return out
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)
        ends = self._wall_ends()
        for row, (point, law) in zip(out, self.corner_laws.items()):
            for k, ((_, stack, xi), own) in enumerate(zip(ends[point], (law.free_A, law.free_B))):
                along = np.sign(xi) * (-1.0 if k else 1.0)    # the wall against the path
                for i, e in enumerate(stack):
                    at = first[e] + (2 * (self.elements[e].size // 2 - 1) if xi > 0.0 else 0)
                    to_wall = bond_matrix_3d(material_axes(0.0, self.alpha[e], 0.0)).T[FREE]
                    strain = to_wall @ free_strains[at:at + 2].mean(axis=0)
                    row[[1, 5]] += own[:, i] @ (strain * [1.0, 1.0, 1.0, along])
        return out

    # ------------------------------------------------------------------ elements
    def element_nodes(self, e: int) -> int:
        """Rows an element must have: a position and a director for each of at least 3 wall nodes."""
        n = int(self.elements[e].size)
        return n if n % 2 == 0 and n >= 6 else -1

    def element_shape(self, e: int, xi: float, eta: float) -> Tuple[Array, Array]:
        """``N`` (n,) and its natural derivatives (2, n): ``N_j`` for the positions and
        ``zeta N_j`` for the directors."""
        order = self.elements[e].size // 2 - 1
        _, V = _line(order)
        k = np.arange(order + 1)
        N = xi ** k @ V
        dN = (k * xi ** np.maximum(k - 1, 0)) @ V
        lo, hi = self.heights[e]
        zeta, half = 0.5 * (lo + hi) + 0.5 * eta * (hi - lo), 0.5 * (hi - lo)
        # xi runs along s and eta along n
        out, grad = np.zeros(2 * order + 2), np.zeros((2, 2 * order + 2))
        out[0::2], out[1::2] = N, zeta * N
        grad[0, 0::2], grad[0, 1::2], grad[1, 1::2] = dN, zeta * dN, half * N
        return out, grad

    def element_quadrature(self, e: int) -> Tuple[Array, Array]:
        """Gauss points: ``order + 1`` along the wall, two through the ply (exact on a
        straight section)."""
        x, wx = np.polynomial.legendre.leggauss(self.elements[e].size // 2)
        z, wz = np.polynomial.legendre.leggauss(2)
        return np.array([(a, b) for a in x for b in z]), np.array([p * q for p in wx for q in wz])

    def _wall_stiffness(self, e: int) -> Array:
        """The ply's stiffness in wall axes ``(x, s, n)``: ``sigma_nn = 0`` and the transverse
        shear part scaled to the laminate's."""
        mat = self.materials[self.material_ids[e]]
        plies = self.plies
        assert plies is not None and plies[e] is not None
        return _condensed(mat.stiffness_in_section(self.theta[e], 0.0), self.shear_scale[plies[e][0]])  # type: ignore

    def element_stiffness(self, e: int) -> Array:
        """Stiffness (6, 6) of the ply in section axes, as a wall carries it (class notes)."""
        T = bond_matrix_3d(material_axes(0.0, self.alpha[e], 0.0))
        C = T @ self._wall_stiffness(e) @ T.T
        return np.asarray(0.5 * (C + C.T))

    def axial_modulus(self, e: int) -> float:
        """Axial modulus with ``sigma_ss = sigma_nn = 0`` and the shear strains held."""
        C = self._wall_stiffness(e)
        return float(C[0, 0] - C[0, 1] ** 2 / C[1, 1])

    # ------------------------------------------------------------------ what the solver reads
    def node_map(self) -> NodeMap:
        """Unknowns ``(u_x, u_y, u_z, omega_x)`` and the turn of the normal along the beam:
        ``beta_x`` at a wall node, ``(omega_y, omega_z)`` at a joint of walls that do not run
        in one line."""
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
            normals = normals / np.linalg.norm(normals, axis=1)[:, None]
            ref = normals[0]
            in_line = bool(np.all(np.abs(ref[0] * normals[:, 1] - ref[1] * normals[:, 0]) < _IN_LINE))
            own = int(self.joints[members[0]]) in self.corner_laws       # each wall turns on its own
            size = 7 if own else 5 if in_line else 6
            block = np.zeros((6 * len(members), size))
            for i, (ny, nz) in enumerate(normals):
                block[6 * i:6 * i + 3, :3] = np.eye(3)
                if own:
                    block[6 * i + 4, 3 + i], block[6 * i + 5, 3 + i] = -nz, ny
                    block[6 * i + 3, 5 + i] = 1.0
                    continue
                block[6 * i + 4, 3], block[6 * i + 5, 3] = -nz, ny                    # omega_x (x cross n)
                block[6 * i + 3, 4:] = [np.sign(ref @ (ny, nz))] if in_line else [nz, -ny]
            full = np.concatenate([np.arange(6 * j, 6 * j + 6) for j in members])
            for target, M, r, c in ((None, block, full, first + np.arange(size)),
                                    (left, np.linalg.pinv(block), first + np.arange(size), full)):
                at, to = np.nonzero(np.abs(M) > 1e-15)
                R, C, V = (rows, cols, vals) if target is None else target
                R.extend(r[at])
                C.extend(c[to])
                V.extend(M[at, to])
            turns = 2 if own else 1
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

    def free_stretch(self, free_strains: Array, points: Sequence[Any]):
        """The walls' free thickening: ``g = w(zeta) n`` with ``dw/dzeta`` the free strain along
        the normal, zero on the reference line. The walls' unknowns keep the normal's length, so
        this field is added as known; on a curved or twisted beam it strains the wall (R2
        section 3.12)."""
        normal = np.array([[-np.sin(a), np.cos(a)] for a in np.radians(self.alpha)])
        first: Dict[int, int] = {}
        for k, p in enumerate(points):
            first.setdefault(p.element, k)
        along = {e: self.elements[e].size // 2 for e in first}
        # the free normal strain of each ply at each Gauss station along its wall element
        e_n = {e: np.array([[normal[e] @ _in_plane(free_strains[first[e] + 2 * i + j]) @ normal[e] for j in (0, 1)]
                            for i in range(along[e])]).mean(axis=1) for e in first}
        stacks: Dict[int, List[int]] = {}
        assert self.stations is not None
        for e in first:
            station = self.stations[e]
            assert station is not None
            stacks.setdefault(int(station), []).append(e)
        g = np.zeros((len(points), 3))
        grad = np.zeros((len(points), 2, 3))
        for stack in stacks.values():
            for e in stack:
                n, origin = normal[e], self.nodes[self.elements[e][0]]
                for i in range(along[e]):
                    for j in (0, 1):
                        k = first[e] + 2 * i + j
                        zeta = float((np.array([points[k].y, points[k].z]) - origin) @ n)
                        w = 0.0
                        for other in stack:                  # the plies between the reference line and the point
                            lo, hi = self.heights[other]
                            a, b = (max(lo, 0.0), min(hi, zeta)) if zeta > 0.0 else (max(lo, zeta), min(hi, 0.0))
                            if b > a:
                                w += (1.0 if zeta > 0.0 else -1.0) * (b - a) * e_n[other][i]
                        g[k, 1:] = w * n
                        grad[k, :, 1:] = e_n[e][i] * np.outer(n, n)
        return g, grad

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
            for j in self.elements[stack[0]][[0, -2]] // 2:
                ends[int(j)] = ends.get(int(j), 0) + 1
        out: List[OutlineEdge] = []

        def edge(e: int, at: List[Tuple[float, float, float]], along: int, sign: float) -> None:
            shapes = [(w, *self.element_shape(e, xi, eta)) for w, xi, eta in at]
            middle = self.element_shape(e, *((0.0, at[0][2]) if along == 0 else (at[0][1], 0.0)))[0]
            conn = self.elements[e]
            out.append((conn, middle @ self.nodes[conn], [(w, N, sign * dN[along]) for w, N, dN in shapes]))

        x, wx = np.polynomial.legendre.leggauss(self.elements[0].size // 2)
        for stack in stacks.values():
            low = min(stack, key=lambda e: self.heights[e][0])
            top = max(stack, key=lambda e: self.heights[e][1])
            edge(low, [(w, a, -1.0) for a, w in zip(x, wx)], 0, 1.0)
            edge(top, [(w, a, 1.0) for a, w in zip(x, wx)], 0, -1.0)
            for row, xi in ((0, -1.0), (-2, 1.0)):
                j = int(self.elements[low][row]) // 2
                if self.joints[j] < 0 and ends[j] == 1:
                    for e in stack:
                        edge(e, [(w, xi, b) for b, w in zip(x, wx)], 1, xi)
        return out

    def require(self, what: str) -> None:
        raise NotImplementedError(f"{what} is not available for shear-deformable walls (WallMesh) yet; mesh the walls "
                                  "with SectionMesh.from_thin_walled")


def _in_plane(strain: Array) -> Array:
    """The section-plane part (2, 2) of a strain in Voigt order ``VOIGT`` (engineering shear)."""
    return np.array([[strain[1], 0.5 * strain[3]], [0.5 * strain[3], strain[2]]])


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
