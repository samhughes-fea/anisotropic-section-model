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

At a section point walls share one displacement and one rotation, so corners stay rigid. The
rotation about a wall's own normal strains nothing in a single wall: a point where every wall
runs in one line, or that ends a wall, has no such unknown.

See Also
--------
docs/r/R2_coupled_thin_walled.md, section 3.12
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
from anisotropic_section_model.thin_walled.laminate import material_lookup, ply_angle_rad

__all__ = ["WallMesh"]

Array = npt.NDArray[np.float64]

#: walls whose directions differ by less than this sine run on in one line: the rotation about
#: their common normal, which only the turn between them holds, is left out
_IN_LINE = 1e-4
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
    # ------------------------------------------------------------------ builder
    @classmethod
    def from_thin_walled(cls, section, laminates: Mapping[int, Any], elements_along: int = 1,  # type: ignore[override]
                         order: int = 4, materials: Optional[Mapping[object, SolidMaterial]] = None) -> "WallMesh":
        """The walls of a ``thin_walled.MidlineGeometry`` with ``WallLaminate`` s, each wall
        ``elements_along`` elements of the given ``order``. Ply materials become
        ``SolidMaterial.from_ply`` unless ``materials`` maps a ply's material to one."""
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
        return mesh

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
            size = 5 if in_line else 6
            block = np.zeros((6 * len(members), size))
            for i, (ny, nz) in enumerate(normals):
                block[6 * i:6 * i + 3, :3] = np.eye(3)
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
            axial += [first, *range(first + 4, first + size)]
            in_plane += [first + 1, first + 2, first + 3]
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

    def ply_faces(self, elements, normal: Array) -> Tuple[float, float]:
        line = float(self.nodes[self.elements[elements[0]][0]] @ normal)
        return line + min(self.heights[e][0] for e in elements), line + max(self.heights[e][1] for e in elements)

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
