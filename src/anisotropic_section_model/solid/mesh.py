# anisotropic_section_model/solid/mesh.py
"""2D finite-element meshes of beam cross-sections, with a material and orientation per element.

A ``SectionMesh`` holds nodes ``(y, z)``, quadratic elements (``T6`` or ``Q8``, see
``elements.py``) and, per element, a material id, a ply angle ``theta`` and a wall angle
``alpha`` (``material.py``: the fibre is at ``theta`` from the beam axis toward the wall
direction, which is at ``alpha`` from ``y`` toward ``z``), and optionally a tilt ``tilt``
that turns the ply's plane out of the wall plane about the wall direction (zero unless
given; ``SectionMesh.with_helical_fibres`` sets it for the fibres of a twisted beam). The
section solver integrates over it with ``quadrature_points``.

Builders
--------
- ``SectionMesh.rectangle``: a solid rectangle.
- ``SectionMesh.from_thin_walled``: every wall of a thin-walled section as a strip of
  ``Q8`` elements, each ply its own row of elements through the thickness, so the same
  section can be analysed both ways. Each strip is its wall's mid-line length long, so
  where walls meet their strips overlap and the junction counts twice, exactly as in the
  mid-line model.
- ``SectionMesh.from_gmsh``: a Gmsh ``.msh`` file (format 4.1 ASCII, ``T6`` = type 9,
  ``Q8`` = type 16), with physical surfaces mapped to ``(material, theta, alpha)``.
- ``section_mesh_2d.txt`` in a job (``parse_section_mesh_2d``).

Public API
----------
SectionMesh, QuadraturePoint, parse_section_mesh_2d, read_gmsh.
"""

from __future__ import annotations

import re
import warnings
from dataclasses import dataclass, field, replace
from typing import Any, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid.drawn_pieces import short_of_room, slid_section, wall_runs
from anisotropic_section_model.solid.elements import n_nodes, quadrature, shape
from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_from_card
from anisotropic_section_model.solid.mesh_overlap import check_strips
from anisotropic_section_model.solid.node_map import NodeMap, nodal_map
from anisotropic_section_model.thin_walled.laminate import OFFSET_RATE, interface_derivative, material_lookup


#: an edge of the outline: ``(nodes, mid-point, [(weight, N, dN), ...])`` with ``N`` the shape
#: functions of ``nodes`` and ``dN`` their derivatives counter-clockwise round the material
OutlineEdge = Tuple[npt.NDArray[np.int64], npt.NDArray[np.float64],
                    List[Tuple[float, npt.NDArray[np.float64], npt.NDArray[np.float64]]]]


@dataclass(frozen=True)
class QuadraturePoint:
    element: int
    y: float
    z: float
    weight: float                       # includes the Jacobian determinant
    N: np.ndarray                       # (n,) shape functions
    dN: np.ndarray                      # (2, n) derivatives in (y, z)
    nodes: np.ndarray                   # (n,) node indices


#: natural coordinates of the corners of each kind of element
_CORNERS = {"T6": ((0.0, 0.0), (1.0, 0.0), (0.0, 1.0)), "Q8": ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)),
            "Q4": ((-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0))}


@dataclass
class SectionMesh:
    nodes: npt.NDArray[np.float64]                       # (n_nodes, 2)
    elements: List[npt.NDArray[np.int64]]                # node indices per element
    kinds: List[str]                                      # "T6", "Q8" or "Q4" per element
    material_ids: List[int]
    theta: List[float]                                    # ply angle per element, degrees
    alpha: List[float]                                    # wall angle per element, degrees
    materials: Dict[int, AnySolidMaterial] = field(default_factory=dict)
    section_id: Optional[int] = None
    #: Tied nodes: ``{node: [(master node, weight), ...]}``, the node's displacement being the
    #: weighted sum of its masters' (a wall end joined to another wall's strip).
    ties: Dict[int, List[Tuple[int, float]]] = field(default_factory=dict)
    #: The ply of each element, ``(laminate_id, ply)`` with ``ply`` 0-based bottom first, or
    #: ``None`` (an element of no laminate ply); ``None`` for an untagged mesh. Ply-angle
    #: sensitivities (``solid.layup_sensitivity``) turn the elements of a ply together.
    plies: Optional[List[Optional[Tuple[int, int]]]] = None
    #: How the nodes move with each ply's thickness: ``{(laminate_id, ply): (n_nodes, 2)}``,
    #: ``d nodes / d t`` (``SectionMesh.from_thin_walled`` fills it; ply-thickness sensitivities
    #: need it). The wall mid-lines stay put, and each stack keeps the surface that
    #: ``fixed_surfaces`` names, its mid-plane by default, as in ``thin_walled.layup_sensitivity``.
    velocities: Optional[Dict[Tuple[int, int], npt.NDArray[np.float64]]] = None
    #: How each tied node was tied, in order: ``(node, master element, xi, eta)``, the node
    #: lying at ``(xi, eta)`` of the element (``_junction_ties``). Thickness sensitivities
    #: differentiate the tie weights through it.
    tie_points: Optional[List[Tuple[int, int, float, float]]] = None
    #: The wall station of each element: elements with the same id make one column across
    #: the whole wall laminate (``SectionMesh.from_thin_walled`` fills it), or ``None``. The
    #: 2D GBT modes (``solid.cross_section_modes``) release the hoop membrane force of their
    #: warping over each station, as the thin-walled modes do (``N_ss = 0``).
    stations: Optional[List[Optional[int]]] = None
    #: The tilt of each element's ply plane out of the wall plane, degrees: the 0-degree
    #: direction turns from ``x`` toward the wall normal ``n`` (``solid.material``), as a
    #: fibre laid on a helical skin or a ramp is. ``None`` is no tilt anywhere.
    tilt: Optional[List[float]] = None
    #: ``{laminate_id: "mid-plane", "top" or "bottom"}``: the surface each laminate keeps in place in
    #: ``velocities`` (``SectionMesh.from_thin_walled(fixed_surfaces=)``), or ``None`` where the
    #: mesh does not say (the geometry kernel's meshes follow its own convention).
    fixed_surfaces: Optional[Dict[int, str]] = field(default=None, kw_only=True)

    def __post_init__(self) -> None:
        self.nodes = np.asarray(self.nodes, dtype=np.float64).reshape(-1, 2)
        self.elements = [np.asarray(e, dtype=np.int64) for e in self.elements]
        n = len(self.elements)
        for name in ("kinds", "material_ids", "theta", "alpha"):
            if len(getattr(self, name)) != n:
                raise ValueError(f"SectionMesh.{name} needs one entry per element")
        if self.plies is not None:
            if len(self.plies) != n:
                raise ValueError("SectionMesh.plies needs one entry per element")
            self.plies = [None if t is None else (int(t[0]), int(t[1])) for t in self.plies]
        if self.tilt is not None:
            if len(self.tilt) != n:
                raise ValueError("SectionMesh.tilt needs one entry per element")
            self.tilt = [float(t) for t in self.tilt]
            if any(not -90.0 < t < 90.0 for t in self.tilt):
                raise ValueError("SectionMesh.tilt must lie strictly between -90 and 90 degrees")
        if self.stations is not None:
            if len(self.stations) != n:
                raise ValueError("SectionMesh.stations needs one entry per element")
            self.stations = [None if t is None else int(t) for t in self.stations]
        for e, (conn, kind) in enumerate(zip(self.elements, self.kinds)):
            if conn.size != self.element_nodes(e):
                raise ValueError(f"element {e}: {kind} needs {self.element_nodes(e)} nodes, got {conn.size}")
            if conn.min() < 0 or conn.max() >= self.nodes.shape[0]:
                raise ValueError(f"element {e} refers to a node that does not exist")
        missing = set(self.material_ids) - set(self.materials)
        if missing:
            raise ValueError(f"SectionMesh: no material for ids {sorted(missing)}")
        self._check_jacobians()
        self._check_corners()

    # ------------------------------------------------------------------ integration
    def _check_jacobians(self) -> None:
        for e, conn in enumerate(self.elements):
            X = self.nodes[conn]
            for p in self.element_quadrature(e)[0]:
                _, dN = self.element_shape(e, *p)
                if np.linalg.det(dN @ X) <= 0.0:
                    raise ValueError(f"element {e} is inverted or degenerate (order its corners counter-clockwise)")

    def _check_corners(self) -> None:
        """Warn of elements that are in order at every integration point and turned inside out at a corner (D6 SM-055)."""
        bad: List[int] = []
        for kind, points in _CORNERS.items():
            ids = np.array([e for e, k in enumerate(self.kinds) if k == kind], dtype=int)
            if len(ids):
                X = self.nodes[np.array([self.elements[e] for e in ids])]
                det = np.array([np.linalg.det(shape(kind, *p)[1] @ X) for p in points])
                bad += ids[det.min(axis=0) < -1e-6 * np.abs(det).max(axis=0)].tolist()      # (a corner of 180 degrees is no fault)
        if bad:
            shown = ", ".join(map(str, sorted(bad)[:8])) + (f" and {len(bad) - 8} more" if len(bad) > 8 else "")
            warnings.warn(f"elements {shown} are turned inside out at a corner. The stiffness hardly feels it, but stresses in and next to them "
                          "can be off: change the number of elements there, or draw the walls differently (D6 SM-055)", UserWarning, stacklevel=4)

    def element_nodes(self, e: int) -> int:
        """Nodes that element ``e`` must have."""
        return n_nodes(self.kinds[e])

    def element_shape(self, e: int, xi: float, eta: float):
        """Shape functions (n,) of element ``e`` and their natural derivatives (2, n)."""
        return shape(self.kinds[e], xi, eta)

    def element_quadrature(self, e: int):
        """Natural coordinates and weights of element ``e``'s quadrature points."""
        return quadrature(self.kinds[e])

    def quadrature_points(self) -> Iterator[QuadraturePoint]:
        for e, conn in enumerate(self.elements):
            X = self.nodes[conn]
            pts, wts = self.element_quadrature(e)
            for p, w in zip(pts, wts):
                N, dNn = self.element_shape(e, *p)
                J = dNn @ X
                y, z = N @ X
                yield QuadraturePoint(e, float(y), float(z), float(w * np.linalg.det(J)), N,
                                      np.linalg.solve(J, dNn), conn)

    # ------------------------------------------------------------------ what the solver reads
    # ``SolidSectionAnalysis`` and what is built on it know the section only through the
    # quadrature points, the element stiffnesses and the members below.
    def node_map(self) -> NodeMap:
        """The section's unknowns and the nodal field they make: three per free node, a tied
        node following its masters (``ties``)."""
        used = np.zeros(self.nodes.shape[0], dtype=bool)
        for conn in self.elements:
            used[conn] = True
        for row in self.ties.values():
            for m, _ in row:
                if m in self.ties:
                    raise ValueError(f"tied node {m} is itself a master of another tie")
                used[m] = True
        return nodal_map(used, self.ties)

    @property
    def translation(self) -> npt.NDArray[np.float64]:
        """The nodal values (n_nodes,) that interpolate to a field equal to one."""
        return np.ones(self.nodes.shape[0])

    @property
    def size(self) -> float:
        """The larger extent of the section [m]."""
        return float(np.ptp(self.nodes, axis=0).max())

    def size_rate(self, velocities: npt.NDArray[np.float64]) -> float:
        """The rate of ``size`` when the nodes move at ``velocities`` (n_nodes, 2)."""
        j = int(np.argmax(np.ptp(self.nodes, axis=0)))
        x = self.nodes[:, j]
        return float(velocities[int(np.argmax(x)), j] - velocities[int(np.argmin(x)), j])

    def n_parts(self) -> int:
        """Connected parts of the mesh, elements joined by shared nodes and by ties."""
        parent = list(range(self.nodes.shape[0]))

        def root(i: int) -> int:
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i

        def join(a: int, b: int) -> None:
            ra, rb = root(int(a)), root(int(b))
            if ra != rb:
                parent[ra] = rb

        used: set[int] = set()
        for conn in self.elements:
            used.update(int(v) for v in conn)
            for v in conn[1:]:
                join(conn[0], v)
        for a, b in self._links():
            join(a, b)
        return len({root(i) for i in used})

    def _links(self) -> Iterator[Tuple[int, int]]:
        """Pairs of nodes that move together without sharing an element."""
        for node, row in self.ties.items():
            for m, _ in row:
                yield node, m

    def free_stretch(self, free_strains: npt.NDArray[np.float64], points: Sequence[Any]):
        """A displacement field the free strains make that the section's unknowns cannot
        (None for a 2D mesh, whose unknowns can make any): ``(g, grad)`` at each of ``points``,
        the field (n, 3) and its gradients along ``y`` and ``z`` (n, 2, 3)."""
        return None

    def normal_rows(self) -> npt.NDArray[np.int64]:
        """The rows of ``nodes`` that hold a wall's normal in place of a point (``WallMesh``): none."""
        return np.zeros(0, dtype=np.int64)

    def _between_points(self, e: int, xi: float, eta: float, values: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """``values`` at the points of element ``e`` read at ``xi`` (``WallMesh``, whose bonds need them)."""
        raise NotImplementedError

    def with_thickening(self, points: Sequence[Any], stresses: npt.NDArray[np.float64], rates=None) -> npt.NDArray[np.float64]:
        """The forces ``stresses`` on the strains at ``points`` with those of the strains that depend on
        them (``WallMesh``): the same."""
        return stresses

    def hung(self) -> List[Tuple[int, List[int], npt.NDArray[np.float64]]]:
        """The walls that end on a face (``WallMesh``): none."""
        return []

    def _with(self, **changes: Any) -> "SectionMesh":
        """This mesh with some fields changed, and what follows from them (``WallMesh``: its corners' laws)."""
        return replace(self, **changes)

    def _with_rigid_corners(self) -> "SectionMesh":
        """This mesh, or for a ``WallMesh`` whose corners change their angles the same walls with corners that do not."""
        return self

    def corner_points(self, rates: Optional[Tuple[float, float, float]] = None,
                      taper: Optional[npt.NDArray[np.float64]] = None,
                      turns: Optional[Dict[int, npt.NDArray[np.float64]]] = None,
                      angles: Optional[npt.NDArray[np.float64]] = None) -> List[Any]:
        """Further points of the strain energy, after the quadrature points in the solver's sums
        (none for a 2D mesh; ``WallMesh``: corners whose angle changes as the walls strain)."""
        return []

    def corner_free_strains(self, free_strains: npt.NDArray[np.float64],
                            points: Sequence[Any]) -> npt.NDArray[np.float64]:
        """The free strains (n, 6) of ``corner_points`` under ``free_strains`` at ``points``."""
        return np.zeros((0, 6))

    def outline(self) -> Optional[List[OutlineEdge]]:
        """The edges a pressure acts on, for a mesh whose elements' own edges are not its
        surface (None for a 2D mesh: ``section_loads.boundary_edges``)."""
        return None

    def _for_taper(self) -> "SectionMesh":
        """The mesh that the analysis of a tapered section takes: this one, but for walls (``WallMesh``)."""
        return self

    def taper_turns(self, rates: npt.NDArray[np.float64]) -> Dict[int, npt.NDArray[np.float64]]:
        """``{element: S}`` (3n, 3n): the part ``S g`` of the rate along a tapered beam of an
        element's nodal field ``g`` that comes from the unknowns' map changing along the beam
        (``node_map().T``). None for a 2D mesh, whose map does not change."""
        return {}

    def wall_rates(self, rates: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """How fast each element's wall angle turns [degrees/m] when the nodes move at ``rates``
        (n_nodes, 2) along the beam: the turn of the line that lies along ``alpha`` at the element's middle.
        For ``SolidSectionAnalysis(wall_rates=)``."""
        out, area = np.zeros(len(self.elements)), np.zeros(len(self.elements))
        V = np.asarray(rates, dtype=np.float64)
        for q in self.quadrature_points():
            a = np.radians(self.alpha[q.element])
            along, normal = np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)])
            out[q.element] += q.weight * float(normal @ V[q.nodes].T @ q.dN.T @ along)
            area[q.element] += q.weight
        return np.asarray(np.degrees(out / area), dtype=np.float64)

    def map_rate(self, rates: npt.NDArray[np.float64]):
        """``S`` (n_full, n_full), sparse: the same rate ``S g`` for the whole nodal field, or None
        for a 2D mesh."""
        return None

    def require(self, what: str) -> None:
        """Raise ``NotImplementedError`` when this kind of mesh does not give ``what`` (a 2D
        mesh gives everything)."""

    def density(self, e: int) -> float:
        """Mass density of element ``e``."""
        return self.materials[self.material_ids[e]].rho

    def axial_modulus(self, e: int) -> float:
        """Axial modulus of element ``e``: ``C_xx`` with the in-plane stresses ``sigma_yy,
        sigma_zz, tau_yz`` free and the shear strains ``gamma_xz, gamma_xy`` held, as the axial
        ``K_xx`` of the thin-walled wall law (``N_ss`` free, ``gamma_xs`` held)."""
        C = self.element_stiffness(e)
        ip = [1, 2, 3]
        return float(C[0, 0] - C[0, ip] @ np.linalg.solve(C[np.ix_(ip, ip)], C[ip, 0]))

    def tilt_of(self, e: int) -> float:
        """The tilt of element ``e`` (degrees, 0 when the mesh has none)."""
        return 0.0 if self.tilt is None else self.tilt[e]

    def element_axes(self, e: int) -> npt.NDArray[np.float64]:
        """Material axes of element ``e``: columns ``e1, e2, e3`` in section axes."""
        from anisotropic_section_model.solid.material import material_axes

        return material_axes(self.theta[e], self.alpha[e], self.tilt_of(e))

    def alpha_at(self, e: int, N: npt.NDArray[np.float64]) -> float:
        """The wall direction ``alpha`` at the point of element ``e`` with shape functions ``N``;
        it varies only on curved walls (``solid.WallMesh``)."""
        return self.alpha[e]

    def free_shear(self, free_strains: npt.NDArray[np.float64], points: Sequence[Any]) -> npt.NDArray[np.float64]:
        """The free strains (n, 6) at the solver's points with their transverse shears as the mesh's strains
        have them (``solid.WallMesh`` with tilted fibres); the same for a 2D mesh."""
        return free_strains

    def thicken(self, points, rates=None, taper=None, turns=None, angles=None) -> None:
        """A hook for walls: complete the solver's points (``solid.WallMesh``). Nothing to do here."""

    def element_stiffness(self, e: int, alpha: Optional[float] = None) -> npt.NDArray[np.float64]:
        """3D stiffness ``C`` (6, 6) of element ``e`` in section axes."""
        if self.tilt is None:
            return self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], self.alpha[e])
        return self.materials[self.material_ids[e]].stiffness_in_section(self.theta[e], self.alpha[e],
                                                                         self.tilt[e])

    def with_tilt(self, tilt: Optional[Sequence[float]]) -> "SectionMesh":
        """The same mesh with the element tilts ``tilt`` (degrees, one per element, or ``None``)."""
        from dataclasses import replace

        return replace(self, tilt=None if tilt is None else list(tilt))

    def helical_tilt(self, initial_curvature: Sequence[float]) -> List[float]:
        """Tilt (degrees) of fibres laid on the helical skin of a twisted beam, per element.

        ``initial_curvature`` is ``(k_X, k_Y, k_Z)`` in frame B, as
        ``SolidSectionAnalysis`` takes it; only the pretwist ``k_Z`` tilts a fibre, the
        section frame turning about the mesh origin at ``k1 = -k_Z`` about the mesh's ``x``
        (engine frame, ``solid.section_analysis``). A material point at ``r = (y, z)``
        sweeps the helix ``x + k1 (x cross r)``. In a wall at angle ``alpha`` (direction
        ``s``, normal ``n = x cross s``) that is ``x + k1 r_s n - k1 r_n s`` with
        ``r_s = r . s`` and ``r_n = r . n``: the skin the wall sweeps contains ``s`` and
        ``x + k1 r_s n``, so a ply laid on it is tilted by ``atan(k1 r_s)`` out of the wall
        plane (R12 §6). Taken at each element's centroid (the mean of its nodes) and added
        to the element's own tilt. A wall through the twist axis (a flat strip, a blade's
        chord line) tilts most; a wall on a circle about it (a tube) not at all. Exact fibre
        angles from the geometry kernel (its fibre-angle item, KG6) will replace this.
        """
        k = np.asarray(initial_curvature, dtype=np.float64).reshape(3)
        k1 = -float(k[2])
        out = []
        for e in range(len(self.elements)):
            y, z = self._centre(e)
            al = np.deg2rad(self.alpha[e])
            r_s = y * np.cos(al) + z * np.sin(al)
            out.append(self.tilt_of(e) + float(np.degrees(np.arctan(k1 * r_s))))
        return out

    def _centre(self, e: int) -> npt.NDArray[np.float64]:
        return np.asarray(self.nodes[self.elements[e]].mean(axis=0))

    def with_helical_fibres(self, initial_curvature: Sequence[float]) -> "SectionMesh":
        """The same mesh with its fibres laid on the helical skin of the twisted beam
        (``helical_tilt``). Solve it with the same ``initial_curvature``."""
        return self.with_tilt(self.helical_tilt(initial_curvature))

    def element_loss_stiffness(self, e: int) -> npt.NDArray[np.float64]:
        """Loss stiffness ``C''`` (6, 6) of element ``e`` in section axes (zeros when undamped)."""
        if self.tilt is None:
            return self.materials[self.material_ids[e]].loss_stiffness_in_section(self.theta[e], self.alpha[e])
        return self.materials[self.material_ids[e]].loss_stiffness_in_section(self.theta[e], self.alpha[e],
                                                                              self.tilt[e])

    def loss_neighbours(self) -> Optional[Tuple[float, "SectionMesh", "SectionMesh"]]:
        """``(h, plus, minus)``: this mesh with the moduli ``C + h C''`` and ``C - h C''``, for a mesh whose
        strains depend on the moduli (``solid.WallMesh``); None for a 2D mesh, which takes ``C''`` point
        by point."""
        return None

    def angle_stiffness_rates(self, rates: npt.NDArray[np.float64]) -> Optional[npt.NDArray[np.float64]]:
        """The rate (n_elements, 6, 6) of the elements' stiffness when their angles and tilts have the
        ``rates`` (n_elements, 2); None where it is the material's own (a 2D mesh)."""
        return None

    @property
    def has_damping(self) -> bool:
        """True when a material of the mesh carries loss factors."""
        return any(getattr(m, "damping", None) is not None for m in self.materials.values())

    def properties(self) -> Dict[str, float]:
        """Area and second moments about the origin: ``A``, ``S_y = int z``, ``S_z = int y``,
        ``I_yy = int z^2``, ``I_zz = int y^2``, ``I_yz = int y z``."""
        out = dict(A=0.0, S_y=0.0, S_z=0.0, I_yy=0.0, I_zz=0.0, I_yz=0.0)
        for q in self.quadrature_points():
            w = q.weight
            out["A"] += w
            out["S_y"] += w * q.z
            out["S_z"] += w * q.y
            out["I_yy"] += w * q.z * q.z
            out["I_zz"] += w * q.y * q.y
            out["I_yz"] += w * q.y * q.z
        return out

    # ------------------------------------------------------------------ builders
    @classmethod
    def rectangle(cls, b: float, h: float, n_y: int, n_z: int, material: SolidMaterial,
                  centre: Tuple[float, float] = (0.0, 0.0), theta: float = 0.0, alpha: float = 0.0) -> "SectionMesh":
        """A ``b`` (along ``y``) by ``h`` (along ``z``) rectangle of ``n_y x n_z`` ``Q8`` elements."""
        y0, z0 = centre[0] - 0.5 * b, centre[1] - 0.5 * h
        nodes, elements = _structured_q8(lambda u, v: (y0 + u * b, z0 + v * h), n_y, n_z)
        n = len(elements)
        return cls(nodes, elements, ["Q8"] * n, [1] * n, [theta] * n, [alpha] * n, {1: material})

    @classmethod
    def from_thin_walled(cls, section, laminates: Mapping[int, Any], elements_along: int = 8,
                         rows_per_ply: int = 1, materials: Optional[Mapping[object, SolidMaterial]] = None,
                         junctions: str = "auto", fixed_surfaces: Optional[Mapping[int, str]] = None) -> "SectionMesh":
        """Mesh the walls of a ``thin_walled.MidlineGeometry`` with ``WallLaminate`` s.

        Each wall is a strip from its start point to its end point, its plies stacked from
        ``n = -h/2`` to ``n = +h/2`` about the mid-line (shifted by the laminate's ``offset``,
        as a spar cap stacked on a skin is), each ply ``rows_per_ply`` elements
        thick and ``elements_along`` long. Ply materials become ``SolidMaterial.from_ply``
        unless ``materials`` maps a ply's material card to one.

        ``junctions`` says how walls meet at a section point:

        - ``"auto"`` (default): mitre every point that allows it, and stand the other walls on
          the face of the wall they meet. At a point where exactly two walls meet, one ending
          and the next starting there, with the same ply thicknesses in the same order, both
          strips end on the line that bisects the corner, and each ply row shares its nodes
          with the same row of the other wall. Two laminates at different
          offsets are mitred on the line through the points where their rows meet, if the walls
          turn by more than about 17 degrees. At a T-junction, or a corner of two walls with
          different plies, one wall (the web; at a corner the later one listed) stops at the
          other's face, and that face has a node at each of the web's (``_wall_feet``). The mesh
          then conforms, with no overlap. Only a wall that ends against a thicker one under a
          web, two walls in line with different plies, and joints of four or more walls or
          of walls too short for this are tied (as ``"tie"`` does, but with the thicker of two
          walls as the master whichever is listed first). Where walls that overlap are tied, a
          ``UserWarning`` names the points. A wall drawn in short pieces has the room of the
          whole wall: the points between its pieces slide along it where a foot needs that.
        - ``"butt"``: as ``"auto"``, but the walls of a corner are never mitred: the first one
          listed runs on and the other stands on it. Only turns below about 17 degrees are
          mitred.
        - ``"mitre"``: as ``"auto"``, and refuses a section with any junction it cannot mitre.
        - ``"tie"``: strips end on their mid-line points, and later walls' end edges are tied
          into the earlier walls' strips (``ties``): each tied node moves with the master
          strip at its own position. The strips overlap by half a thickness, and where part
          of an end edge lies outside the master strip (at a corner), that part is pinned to
          the strip's end. Both stiffen the joint, and on walls with a high in-plane Poisson's
          ratio the error in the shear stiffness does not fall with the wall thickness
          (D6 SM-022).

        Walls that come closer together than they are thick away from their joints, such as thick skins
        behind a sharp edge, lie inside each other in the mesh. Where 0.1 % of the section's area or
        more is there twice, a ``UserWarning`` names the walls and gives the share, and ``"butt"``
        refuses the section from 1 % on: its walls run into each other where mitred ones do not.

        How the plies turn a corner is part of the section, not of the mesh. In a mitred corner
        the plies turn with the wall, as in a wound or wrapped box, so the angle between the
        walls changes by ``(eps_nn - eps_ss) sin(turn)`` when the walls strain by ``eps_ss`` along
        and ``eps_nn`` through them, whatever their thickness. Walls with a high in-plane
        Poisson's ratio (+-45 degree plies) strain very differently in the two directions, and
        on a section of several cells this moves the shear stiffness by more than 10 %. A
        butted corner has almost none of it, and nor do the thin-walled section's walls.

        ``fixed_surfaces`` (laminate id to ``"mid-plane"``, ``"top"`` or ``"bottom"``) is the
        surface each laminate keeps in place in ``velocities``, for ply-thickness derivatives:
        its mid-plane where it is not named. ``ThinWalledSection.fixed_surfaces`` and
        ``GeometrySection.fixed_surfaces`` give it for a section cut from a blade.
        """
        if junctions not in ("auto", "butt", "mitre", "tie"):
            raise ValueError(f"junctions must be 'auto', 'butt', 'mitre' or 'tie', not {junctions!r}")
        held = {int(lid): "mid-plane" for lid in {w.laminate_id for w in section.walls}}
        for lid, surface in (fixed_surfaces or {}).items():
            if surface not in OFFSET_RATE:
                raise ValueError(f"fixed_surfaces: laminate {lid} must keep one of {tuple(OFFSET_RATE)}, not {surface!r}")
            if int(lid) in held:
                held[int(lid)] = str(surface)
        corners = _mitre_points(section, laminates)
        joined = [pid for pid in section.points
                  if sum(pid in (w.start, w.end) for w in section.walls) > 1]
        if junctions == "mitre" and set(joined) - set(corners):
            raise ValueError(f"junctions='mitre': points {sorted(set(joined) - set(corners))} cannot be "
                             "mitred (they need exactly two walls, one ending and one starting there, "
                             "with the same ply thicknesses, and a turn of 17 degrees or more if their offsets differ)")
        if junctions == "tie":
            corners = {}
        if junctions == "butt":
            corners = {pid: (i, j) for pid, (i, j) in corners.items() if _sine(section, i, j) < _MIN_SINE}
        feet: Dict[int, _Foot] = {}
        if junctions in ("auto", "butt"):
            # walls drawn in short pieces: their points slide along them to make room for the feet
            section, feet, overlap = _wall_feet(section, laminates, corners, rows_per_ply)
            if overlap:
                shown = ", ".join(map(str, overlap[:8])) + (f" and {len(overlap) - 8} more" if len(overlap) > 8 else "")
                warnings.warn(f"the walls at section points {shown} run to the point and are tied there: no wall can stand "
                              "on another's face for lack of room, or no two of them carry on. Their material inside "
                              "each other is counted twice", UserWarning, stacklevel=2)
        normal_of = {w.wall_id: _wall_normal(section, w) for w in section.walls}
        laminate_of = {w.wall_id: w.laminate_id for w in section.walls}
        stepped = {pid for pid, (i, j) in corners.items() if _offsets_differ(laminates[laminate_of[i]], laminates[laminate_of[j]])}
        extend = _butt_extensions(section, laminates, corners) if junctions in ("auto", "butt") else {}
        # walls on a mitred turn that the stack is too thick for: each fills its share of the turn
        butted = dict(extend)
        extend = {(wid, pid): e for (wid, pid), e in extend.items() if pid not in feet}
        extend_rate = {key: e for key, e in _butt_extension_rates(section, laminates, corners).items()
                       if key[:2] in extend}
        level = {pid: ij for pid, ij in corners.items() if pid not in stepped}
        fills = _settled_fills(section, laminates, level, butted, set(joined) - set(corners) - set(feet), {
            w.wall_id: (_rows(_interfaces(laminates[w.laminate_id]), rows_per_ply),
                        elements_along + sum(f.columns(w.wall_id) for f in map(feet.get, (w.start, w.end)) if f is not None))
            for w in section.walls})
        used_laminates = sorted({w.laminate_id for w in section.walls})
        thickness_keys = [(int(lid), k) for lid in used_laminates for k in range(len(laminates[lid].plies))]
        velocity: Dict[Tuple[int, int], List[np.ndarray]] = {key: [] for key in thickness_keys}
        all_nodes: List[np.ndarray] = []
        elements: List[np.ndarray] = []
        strips: Dict[int, List[int]] = {}                   # wall id -> its element indices
        edges: Dict[Tuple[int, int], List[int]] = {}        # (wall id, section point) -> edge nodes
        kinds, mids, thetas, alphas = [], [], [], []
        plies: List[Optional[Tuple[int, int]]] = []
        stations: List[Optional[int]] = []
        mat_ids: Dict[int, int] = {}
        mats: Dict[int, AnySolidMaterial] = {}
        offset = 0
        station0 = 0                                         # first station id of the wall
        for w in section.walls:
            a, b = (np.asarray(p, dtype=float) for p in section.endpoints(w))
            t = (b - a) / np.linalg.norm(b - a)
            n_vec = np.array([-t[1], t[0]])                 # x cross s, in (y, z)
            alpha = float(np.degrees(np.arctan2(t[1], t[0])))
            lam = laminates[w.laminate_id]
            rows = _rows(_interfaces(lam), rows_per_ply)
            ply_of_row = np.repeat(np.arange(len(lam.plies)), rows_per_ply)

            # normals of the walls before and after, where the corner is mitred
            n0 = normal_of[corners[w.start][0]] if w.start in corners else None
            n1 = normal_of[corners[w.end][1]] if w.end in corners else None

            # the nodes are affine in the row offsets and the butt extensions: ``place`` with
            # ``origin=False`` and their derivatives gives the nodes' velocities
            def place(rows, ext0, ext1, rows_of, origin=True):
                def other(pid, k):
                    return rows_of(laminate_of[corners[pid][k]])

                def at(u, v):
                    # v in [0, 1] runs over the rows; map piecewise linearly onto the ply bounds
                    r = np.interp(v * (len(rows) - 1), np.arange(len(rows)), rows)
                    # a mitred end sits at offset r from both walls' mid-lines (the bisector)
                    pa = r * (n_vec if n0 is None else (n_vec + n0) / (1.0 + n_vec @ n0)) - ext0 * t
                    pb = r * (n_vec if n1 is None else (n_vec + n1) / (1.0 + n_vec @ n1)) + ext1 * t
                    # with two offsets, where this row's line meets that of the same row of the other wall
                    if n0 is not None and w.start in stepped:
                        pa = pa + _step(n_vec, n0, np.interp(v * (len(rows) - 1), np.arange(len(rows)), other(w.start, 0)) - r)
                    if n1 is not None and w.end in stepped:
                        pb = pb + _step(n_vec, n1, np.interp(v * (len(rows) - 1), np.arange(len(rows)), other(w.end, 1)) - r)
                    if origin:
                        pa, pb = pa + a, pb + b
                    p = pa + u * (pb - pa)
                    return p[0], p[1]
                return at

            e0, e1 = extend.get((w.wall_id, w.start), 0.0), extend.get((w.wall_id, w.end), 0.0)
            fill = fills.get(w.wall_id)
            f0, f1 = feet.get(w.start), feet.get(w.end)
            columns = elements_along + sum(f.columns(w.wall_id) for f in (f0, f1) if f is not None)
            if fill is not None:
                columns = fill.columns.get(w.wall_id, columns)

            def strip(rows, e0, e1, rows_of, origin=True):
                """The ``(u, v)`` map of the strip; ``rows_of`` gives the row offsets of any laminate."""
                at = place(rows, e0, e1, rows_of, origin)
                if f0 is None and f1 is None:
                    return at
                return _footed(at, rows, elements_along,
                               None if f0 is None else f0.lines(w.wall_id, rows_of, origin),
                               None if f1 is None else f1.lines(w.wall_id, rows_of, origin))

            def rows_of(lid):
                return _rows(_interfaces(laminates[lid]), rows_per_ply)

            nodes, elems = _structured_q8(strip(rows, e0, e1, rows_of) if fill is None
                                          else fill.place(w.wall_id, rows), columns, len(rows) - 1)
            if fill is not None:
                nodes = fill.straighten(nodes, elems, rows)
            for key in thickness_keys:
                lid, k = key

                def drows_of(other, lid=lid, k=k):
                    n = len(laminates[other].plies)
                    return _rows(interface_derivative(n, k, held[lid]) if other == lid else np.zeros(n + 1), rows_per_ply)

                drows = drows_of(w.laminate_id)
                d0, d1 = extend_rate.get((w.wall_id, w.start, lid), 0.0), extend_rate.get((w.wall_id, w.end, lid), 0.0)
                if not (np.any(drows) or d0 or d1 or any(lid in f.laminates for f in (f0, f1) if f is not None)
                        or any(lid == laminate_of[i] for pid in stepped & {w.start, w.end} for i in corners[pid])):
                    velocity[key].append(np.zeros_like(nodes))
                    continue
                rate = strip(drows, d0, d1, drows_of, origin=False) if fill is None \
                    else fill.rate(w.wall_id, rows, drows)
                moves = _structured_q8(rate, columns, len(rows) - 1)[0]
                velocity[key].append(moves if fill is None else fill.straighten(moves, elems, rows))
            gv = 2 * (len(rows) - 1) + 1
            n_edge = gv                                      # nodes on the u = 0 (and u = 1) edge
            edges[(w.wall_id, w.start)] = list(range(offset, offset + n_edge))
            edges[(w.wall_id, w.end)] = list(range(offset + nodes.shape[0] - n_edge, offset + nodes.shape[0]))
            strips[w.wall_id] = list(range(len(elements), len(elements) + len(elems)))
            for e, conn in enumerate(elems):
                row = e % (len(rows) - 1)
                ply = lam.lcm_plies[ply_of_row[row]]
                mkey = id(ply.material)
                if mkey not in mat_ids:
                    mid = len(mat_ids) + 1
                    mat_ids[mkey] = mid
                    mats[mid] = material_lookup(materials, ply.material) or material_from_card(ply.material)
                elements.append(conn + offset)
                kinds.append("Q8")
                mids.append(mat_ids[mkey])
                thetas.append(float(ply.angle))
                alphas.append(alpha)
                plies.append((int(w.laminate_id), int(ply_of_row[row])))
                stations.append(station0 + e // (len(rows) - 1))
            all_nodes.append(nodes)
            offset += nodes.shape[0]
            station0 += columns
        nodes = np.vstack(all_nodes)
        # nodes of different walls that coincide only for these ply thicknesses (a thickness
        # change moves them apart: a butt joint's master edge node on the other wall's outer
        # corner, a T-junction's mid-line nodes) stay two nodes, and the later wall's node is
        # tied into the master strip, as it is in the mesh rebuilt with that thickness changed;
        # so the derivative and the rebuilt section see the same mesh (#155). Mitred corners
        # share their nodes by construction.
        rates = np.hstack([np.vstack(velocity[key]) for key in thickness_keys]) if thickness_keys \
            else np.zeros((nodes.shape[0], 0))
        mitred = {n for (wid, pid), v in edges.items()
                  if pid in corners or (pid in feet and feet[pid].butted is None) for n in v}
        nodes, elements, rank = _merge_nodes(nodes, elements, return_map=True, rates=rates, shared=mitred)
        edges = {k: [int(rank[n]) for n in v] for k, v in edges.items()}
        apart = [pid for pid, (i, j) in sorted(corners.items()) if set(edges[(i, pid)]) != set(edges[(j, pid)])]
        if apart:                                            # nothing else would join the walls: the section would be open there
            raise ValueError(f"internal: the walls at section points {apart} are mitred and share no edge (D6 SM-048)")
        check_strips(section, nodes, elements, strips, {w.wall_id: rows_per_ply * len(laminates[w.laminate_id].plies) for w in section.walls},
                     junctions)
        tie_points: List[Tuple[int, int, float, float]] = []
        order = {pid: f.tied for pid, f in feet.items()}
        if junctions != "tie":
            order.update(_thicker_first(section, laminates, set(corners) | set(feet)))
        ties = _junction_ties(section, nodes, elements, strips, edges, skip=set(corners), record=tie_points,
                              order=order)
        velocities = {key: _merged_velocity(np.vstack(v), rank, nodes.shape[0]) for key, v in velocity.items()}
        return cls(nodes, elements, kinds, mids, thetas, alphas, mats, getattr(section, "section_id", None), ties,
                   plies, velocities, tie_points, stations, fixed_surfaces=held)

    @classmethod
    def from_kernel(cls, mesh, laminates=None, section_id: Optional[int] = None, **options) -> "SectionMesh":
        """The geometry kernel's own solid section mesh
        (``implicit_geometry_kernel.mesh.section_solid_mesh``), bound to laminates.

        Build the kernel mesh with ``order=2`` and
        ``split=solid.from_kernel.kernel_layer_split(cut, laminates)``, so each ply is a
        sub-layer. ``laminates`` (with ``library=``) binds by layer key, the wall's label;
        For a mesh whose layers end inside a wall (the kernel's ``extents``),
        ``laminate_for=`` takes its place, a callable that gives the laminate of each stack
        of layers, with ``split=solid.from_kernel.kernel_stack_split(mesh, laminate_for)``.
        ``fill=`` is the material of the cores; ``origin=`` the point the coordinates are
        measured from; ``materials=`` 3D materials for ply materials. See
        ``solid.from_kernel.kernel_mesh_fields`` for each and for what is refused. The mesh
        carries ``plies`` and the extra attributes ``labels`` (each element's layer key),
        ``regions`` (its kernel region) and ``laminates``, and ``stations`` (the columns of
        elements across each wall) and ``velocities`` (``d nodes / d t`` of every ply, with the
        kernel's convention: a skin or cap keeps its outer mould line, a web its mid-line;
        see ``solid.from_kernel.kernel_thickness_velocities``)."""
        from anisotropic_section_model.solid.from_kernel import kernel_mesh_fields

        f = kernel_mesh_fields(mesh, laminates, **options)
        out = cls(f["nodes"], f["elements"], f["kinds"], f["material_ids"], f["theta"], f["alpha"], f["materials"],
                  section_id, plies=f["plies"], velocities=f["velocities"], tie_points=[], stations=f["stations"])
        # extra attributes of geometry meshes only, not SectionMesh fields
        out.labels = f["labels"]  # type: ignore[attr-defined]
        out.regions = f["regions"]  # type: ignore[attr-defined]
        out.laminates = f["laminates"]  # type: ignore[attr-defined]
        return out

    @classmethod
    def from_gmsh(cls, path: str, groups: Mapping[object, Tuple[int, float, float]],
                  materials: Mapping[int, SolidMaterial]) -> "SectionMesh":
        """Read a Gmsh ``.msh`` (4.1 ASCII). ``groups`` maps each physical surface (its tag or
        name) to ``(material_id, theta, alpha)``; its ``T6`` (type 9) and ``Q8`` (type 16)
        elements are kept. The mesh's ``(x, y)`` coordinates are the section's ``(y, z)``."""
        nodes, elems = read_gmsh(path)
        conn, kinds, mids, th, al = [], [], [], [], []
        for (tag, name, kind, c) in elems:
            key = name if name in groups else tag
            if key not in groups:
                continue
            m, t, a = groups[key]
            conn.append(c)
            kinds.append(kind)
            mids.append(int(m))
            th.append(float(t))
            al.append(float(a))
        if not conn:
            raise ValueError(f"{path}: no T6 or Q8 elements in the physical groups {list(groups)}")
        return cls(nodes, conn, kinds, mids, th, al, dict(materials))


# ---------------------------------------------------------------------- helpers
def _middle(start: "SectionMesh", end: "SectionMesh") -> "SectionMesh":
    """The mesh at the mean of two meshes' nodes (same topology)."""
    if start.nodes.shape != end.nodes.shape or len(start.elements) != len(end.elements) or any(
            not np.array_equal(a, b) for a, b in zip(start.elements, end.elements)):
        raise ValueError("the two meshes must have the same nodes and elements")
    return SectionMesh(0.5 * (start.nodes + end.nodes), start.elements, start.kinds, start.material_ids,
                       start.theta, start.alpha, start.materials, start.section_id, start.ties, start.plies,
                       stations=start.stations, tilt=start.tilt)


def _structured_q8(at, n_u: int, n_v: int) -> Tuple[np.ndarray, List[np.ndarray]]:
    """A ``n_u x n_v`` grid of ``Q8`` on the map ``(u, v) in [0, 1]^2 -> (y, z)``."""
    gu, gv = 2 * n_u + 1, 2 * n_v + 1
    index = -np.ones((gu, gv), dtype=np.int64)
    pts: List[Tuple[float, float]] = []
    for i in range(gu):
        for j in range(gv):
            if i % 2 == 1 and j % 2 == 1:
                continue                                    # element centre: not a Q8 node
            index[i, j] = len(pts)
            pts.append(at(i / (gu - 1), j / (gv - 1)))
    elems = []
    for i in range(n_u):
        for j in range(n_v):
            I, J = 2 * i, 2 * j
            elems.append(np.array([index[I, J], index[I + 2, J], index[I + 2, J + 2], index[I, J + 2],
                                   index[I + 1, J], index[I + 2, J + 1], index[I + 1, J + 2], index[I, J + 1]]))
    return np.array(pts, dtype=np.float64), elems


def _straight_sides(values: np.ndarray, elements: Sequence[np.ndarray]) -> np.ndarray:
    """``values`` at the nodes of ``Q8`` elements, with the mean of the two corners at every node between them."""
    out = values.copy()
    corners = np.array(elements)[:, :4]
    out[np.array(elements)[:, 4:]] = 0.5 * (values[corners] + values[np.roll(corners, -1, axis=1)])
    return out


def _folded(nodes: np.ndarray, elements: Sequence[np.ndarray], corners: bool = True) -> bool:
    """Whether one of these ``Q8`` elements is turned inside out at an integration point, where ``SectionMesh``
    refuses it, or, with ``corners``, at a corner, where it warns (D6 SM-055)."""
    X = nodes[np.array(elements)]
    points = [*quadrature("Q8")[0], *(_CORNERS["Q8"] if corners else ())]
    return any(bool(np.any(np.linalg.det(shape("Q8", *p)[1] @ X) <= 0.0)) for p in points)


def _wall_normal(section, w) -> np.ndarray:
    a, b = (np.asarray(p, dtype=float) for p in section.endpoints(w))
    t = (b - a) / np.linalg.norm(b - a)
    return np.array([-t[1], t[0]])


def _mitre_points(section, laminates) -> Dict[int, Tuple[int, int]]:
    """Section points that can be mitred: ``{point: (wall ending there, wall starting there)}``
    for points joining exactly two walls, one ending and one starting there (so their
    normals are on the same side), with the same ply thicknesses and a corner no sharper
    than about 37 degrees. Laminates with different offsets also need a turn of 17 degrees or more."""
    out = {}
    for pid in section.points:
        ending = [w for w in section.walls if w.end == pid]
        starting = [w for w in section.walls if w.start == pid]
        if len(ending) != 1 or len(starting) != 1 or ending[0] is starting[0]:
            continue
        w0, w1 = ending[0], starting[0]
        t0 = np.array([p.thickness for p in laminates[w0.laminate_id].plies])
        t1 = np.array([p.thickness for p in laminates[w1.laminate_id].plies])
        if t0.shape != t1.shape or not np.allclose(t0, t1, rtol=1e-12, atol=0.0):
            continue
        if 1.0 + _wall_normal(section, w0) @ _wall_normal(section, w1) < 0.2:
            continue
        if _offsets_differ(laminates[w0.laminate_id], laminates[w1.laminate_id]) and _sine(section, w0.wall_id, w1.wall_id) < _MIN_SINE:
            continue                                         # nearly in line: the rows of the two walls hardly meet
        out[pid] = (w0.wall_id, w1.wall_id)
    return out


def _offsets_differ(a, b) -> bool:
    """Whether two laminates with the same ply thicknesses sit at different heights over their walls' lines."""
    return abs(float(getattr(a, "offset", 0.0)) - float(getattr(b, "offset", 0.0))) > 1e-12 * float(a.thickness)


def _step(n: np.ndarray, other: np.ndarray, d: float) -> np.ndarray:
    """How far a mitred end moves along its wall (normal ``n``) where the other wall's row (normal ``other``)
    sits ``d`` higher over its line than this wall's."""
    c = float(n @ other)
    return d * (other - c * n) / (1.0 - c * c)


def _trim_local_loops(Q: np.ndarray, T: np.ndarray) -> Tuple[np.ndarray, List[Tuple[int, int]]]:
    """The offset polyline ``Q`` with the edges that run backwards collapsed, and the
    vertices each collapse removed.

    ``Q`` is an offset of a mid-line polyline whose edge ``k`` runs along ``T[k]``, its
    vertices on the bisectors of the mid-line's corners. Where the offset is deeper than
    the mid-line's radius of turn, an edge comes out reversed (its bisectors have crossed)
    and the polyline loops back on itself. The edge that runs farthest backwards is
    collapsed: its two neighbours are joined where their lines meet, as they meet once the
    edge between them has shrunk to nothing, and this is repeated until no edge runs
    backwards. A crossing of two parts of the polyline with no backward edge between them
    (two sides of a section closing on each other) is not a local loop and is left alone.
    Returns the trimmed points and, for each group of collapses, the first and last index
    of the vertices of ``Q`` it removed. An end vertex of ``Q`` is never removed: a
    collapse that would need it raises ``ValueError``.
    """
    pts = [np.asarray(q, dtype=float) for q in Q]
    vid: List[Optional[int]] = list(range(len(pts)))        # vertex of Q, or None for a joined point
    edge = list(range(len(pts) - 1))                         # the mid-line edge each edge follows
    removed: set = set()
    while True:
        run = [float((pts[e + 1] - pts[e]) @ T[edge[e]]) for e in range(len(pts) - 1)]
        e = int(np.argmin(run))
        if run[e] > 0.0:
            break
        if e == 0 or e == len(pts) - 2:
            raise ValueError("the offset folds at the end of the run")
        p, r = pts[e - 1], T[edge[e - 1]]
        q, s = pts[e + 1], T[edge[e + 1]]
        den = float(r[0] * s[1] - r[1] * s[0])
        if abs(den) <= 1e-12:
            raise ValueError("the offset closes a turn of 180 degrees on itself")
        d = q - p
        x = p + (float(d[0] * s[1] - d[1] * s[0]) / den) * r
        removed.update(v for v in vid[e:e + 2] if v is not None)
        pts = pts[:e] + [x] + pts[e + 2:]
        vid = vid[:e] + [None] + vid[e + 2:]
        edge = edge[:e] + [edge[e + 1]] + edge[e + 2:]
    cuts: List[Tuple[int, int]] = []
    for v in sorted(removed):
        if cuts and v == cuts[-1][1] + 1:
            cuts[-1] = (cuts[-1][0], v)
        else:
            cuts.append((v, v))
    return np.array(pts), cuts


class _TurnFill:
    """The walls of a mitred run that cross where the stack is thicker than the run's turn.

    The faces and ply interfaces of a stack on a run of mitred walls are offset curves of
    the mid-line, and each wall's strip ends on the bisector of its corner. Where the stack
    reaches deeper than the mid-line's radius of turn, neighbouring bisectors cross inside
    the stack and the offset curve loops back on itself: the strips fold over each other
    (#187). Here every row of the stack follows its offset curve with the loops cut off
    (``_trim_local_loops``), and the section points between the last bisectors that do not
    cross, ``first`` and ``last``, are spread along each trimmed row in proportion to their
    arc length on the mid-line. The two end columns are the usual mitred ones, so the
    strips around the turn are unchanged and still share their nodes with it.

    A trimmed row has a kink where its loop was cut off, and a kink inside an element's side
    puts that side's middle node off the line between its corners. Far enough off, and the
    element is inverted at a corner though its four corners are in order (D6 SM-052).
    ``settle`` then gives the whole turn straight-sided elements.
    """

    def __init__(self, points: np.ndarray, mitres: np.ndarray, tangents: np.ndarray, walls: Sequence[int]):
        self.points = points                                 # section points first .. last
        self.mitres = mitres                                 # their bisector per unit offset
        self.tangents = tangents                             # direction of each wall between them
        length = np.linalg.norm(np.diff(points, axis=0), axis=1)
        self.s = np.concatenate([[0.0], np.cumsum(length)]) / length.sum()
        self.walls = {wid: k for k, wid in enumerate(walls)}
        self._rows: Dict[float, Tuple[np.ndarray, np.ndarray]] = {}
        self._trimmed: Dict[float, bool] = {}                # whether a loop was cut off that row
        #: whether the turn's elements have straight sides (``settle``): 0 not, 1 all but those on a face that is not trimmed, 2 all
        self.straight = 0
        #: ``{(wall id, 0 at its start or 1 at its end): the numbers of its rows that lie on rows of the next wall}``
        #: where the plies change (``settle``)
        self.shared: Dict[Tuple[int, int], List[int]] = {}
        #: ``{wall id: its number of columns}`` where that is not the usual one (``settle``)
        self.columns: Dict[int, int] = {}

    def settle(self, strips: Sequence[Tuple[int, np.ndarray, int]], corners: bool = True) -> bool:
        """Take straight sides, on a face without a kink last, if an element of the turn is inverted without them; ``strips``: each wall's id, rows and columns.

        Where the plies change from one wall to the next, the line between them is bent alike for both: between two
        rows that both have it is one parabola (one straight line, with straight sides), which the elements of either side follow exactly.
        If that line crosses the next one of a short wall, all the lines between the turn's walls are bent so.
        If an element is still inverted, its wall takes the nearest number of columns with which none is.
        Returns whether no element is inverted then: at an integration point or, with ``corners``, at a corner.
        """
        def folded(wid, rows, columns):
            nodes, elements = _structured_q8(self.place(wid, rows), columns, len(rows) - 1)
            return _folded(self.straighten(nodes, elements, rows), elements, corners)

        def settled():
            for self.straight in (0, 1, 2):
                if not any(folded(*strip) for strip in strips):
                    return True
            return False

        rows_of = {wid: rows for wid, rows, _ in strips}
        names = list(self.walls)
        joints = list(zip(names, names[1:]))
        self.shared = {}
        for one, two in joints:
            a, b = rows_of[one], rows_of[two]
            i, j = _same_rows([a, b])
            if len(i) > 1 and not len(i) == len(a) == len(b):
                self.shared[(one, 1)], self.shared[(two, 0)] = i, j
        if settled():
            return True
        if self.shared:
            same = dict(zip(names, _same_rows([rows_of[wid] for wid in names])))
            if len(same[names[0]]) > 1:
                self.shared = {key: same[key[0]] for one, two in joints for key in ((one, 1), (two, 0))}
                if settled():
                    return True
        for self.straight in (0, 1, 2):
            self.columns = {}
            for wid, rows, columns in strips:
                nearest = sorted((abs(c - columns), -c) for c in range(1, 2 * columns + 1))
                self.columns[wid] = next((-c for _, c in nearest if not folded(wid, rows, -c)), 0)
            if all(self.columns.values()):
                return True
        self.columns = {}
        return False

    def straighten(self, values: np.ndarray, elements: Sequence[np.ndarray], rows: np.ndarray) -> np.ndarray:
        """``values`` at the nodes of a wall's strip with the turn's ``straight`` sides.

        A face without a kink keeps its shape as long as that will do: chords would cut material off a bent face."""
        if not self.straight:
            return values
        out = _straight_sides(values, elements)
        if self.straight == 1:
            n = len(rows) - 1
            for r, first, side in ((rows[0], 0, 4), (rows[-1], n - 1, 6)):
                self._row(float(r))
                if not self._trimmed[float(r)]:
                    own = np.array(elements)[first::n, side]
                    out[own] = values[own]
        return out

    def _row(self, r: float) -> Tuple[np.ndarray, np.ndarray]:
        if r not in self._rows:
            pts, cuts = _trim_local_loops(self.points + r * self.mitres, self.tangents)
            seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
            keep = np.r_[True, seg > 0.0]                    # a cut point can fall on a vertex
            pts, seg = pts[keep], seg[keep[1:]]
            if len(pts) < 2:
                raise ValueError("internal: a trimmed row of a turn has no length")
            self._trimmed[r] = bool(cuts)
            self._rows[r] = (pts, np.concatenate([[0.0], np.cumsum(seg)]) / seg.sum())
        return self._rows[r]

    def at(self, r: float, f: float) -> np.ndarray:
        """The point at fraction ``f`` of the arc length of the trimmed row at offset ``r``."""
        pts, frac = self._row(float(r))
        k = int(np.clip(np.searchsorted(frac, f, side="right") - 1, 0, len(pts) - 2))
        g = (f - frac[k]) / (frac[k + 1] - frac[k])
        return (1.0 - g) * pts[k] + g * pts[k + 1]

    def _bend(self, rows: np.ndarray, shared: Sequence[int], j: float, r: float, f: float) -> np.ndarray:
        """From the point at offset ``r`` (row coordinate ``j``) of the line at fraction ``f`` to that line's
        parabola, or chord, between the ``shared`` rows on either side."""
        i = int(np.clip(np.searchsorted(shared, j, side="right") - 1, 0, len(shared) - 2))
        if not shared[i] <= j <= shared[i + 1]:
            return np.zeros(2)
        lo, hi = rows[shared[i]], rows[shared[i + 1]]
        g = (r - lo) / (hi - lo)
        first, middle, last = (self.at(x, f) for x in (lo, 0.5 * (lo + hi), hi))
        line = (1.0 - g) * first + g * last
        if not self.straight:
            line = line + 4.0 * g * (1.0 - g) * (middle - 0.5 * (first + last))
        return line - self.at(r, f)

    def place(self, wall_id: int, rows: np.ndarray):
        """The ``(u, v)`` map of a wall's strip, as ``from_thin_walled``'s ``place`` gives it."""
        k = self.walls[wall_id]

        def at(u, v):
            r = np.interp(v * (len(rows) - 1), np.arange(len(rows)), rows)
            p = self.at(r, self.s[k] + u * (self.s[k + 1] - self.s[k]))
            for end, share in ((0, 1.0 - u), (1, u)):
                if share > 0.0 and (wall_id, end) in self.shared:
                    p = p + share * self._bend(rows, self.shared[(wall_id, end)], v * (len(rows) - 1), r, self.s[k + end])
            return p[0], p[1]
        return at

    def rate(self, wall_id: int, rows: np.ndarray, drows: np.ndarray):
        """How the strip's nodes move per unit change of the row offsets ``drows``: the
        central difference of ``place`` (the trimmed rows are not affine in the offsets)."""
        eps = 1e-5 * max(float(np.ptp(rows)), 1e-300)
        plus, minus = self.place(wall_id, rows + eps * drows), self.place(wall_id, rows - eps * drows)

        def at(u, v):
            a, b = np.array(plus(u, v)), np.array(minus(u, v))
            d = (a - b) / (2.0 * eps)
            return d[0], d[1]
        return at


def _same_rows(stacks: Sequence[np.ndarray]) -> List[List[int]]:
    """The numbers, in each of the ``stacks`` of row offsets, of the rows that all of them have. Rows are one to 1 % of the
    thickness, so that a small change of a ply thickness keeps the mesh."""
    first = stacks[0]
    gaps = [np.abs(first[:, None] - rows[None]) for rows in stacks]
    same = [i for i in range(len(first)) if all(g[i].min() <= 0.01 * np.ptp(first) and g[:, g[i].argmin()].argmin() == i for g in gaps)]
    return [[int(g[i].argmin()) for i in same] for g in gaps]


def _settled_fills(section, laminates, corners, extend, steps, strips: Mapping[int, Tuple[np.ndarray, int]]) -> Dict[int, "_TurnFill"]:
    """``_turn_fills``, each turn settled (``_TurnFill.settle``); ``strips``: ``{wall id: (its rows, its columns)}``.

    A turn that has an element inverted at a corner takes in one or two more walls at either end, so that its rows
    have more room to go round; if that does not help either, only the integration points count (D6 SM-055).
    """
    wider: Dict[int, int] = {}
    for more in (1, 2, 0):
        try:
            fills = _turn_fills(section, laminates, corners, extend, steps, wider)
        except ValueError:
            if not wider:
                raise
            wider = {}                                       # (the wider turn cannot be filled)
            break
        turns = {id(f): f for f in fills.values()}.values()
        bad = [f for f in turns if not f.settle([(wid, *strips[wid]) for wid in f.walls])]
        if not bad:
            return fills
        wider = {**wider, **{wid: more for f in bad for wid in f.walls}}
    fills = _turn_fills(section, laminates, corners, extend, steps, wider)
    for f in {id(f): f for f in fills.values()}.values():
        own = [(wid, *strips[wid]) for wid in f.walls]
        if not f.settle(own):
            f.settle(own, corners=False)                     # (what is still inverted then is refused by ``SectionMesh``)
    return fills


def _turn_fills(section, laminates, corners, extend, steps=frozenset(), wider: Mapping[int, int] = {}) -> Dict[int, "_TurnFill"]:
    """``{wall id: _TurnFill}`` for the walls of mitred runs whose stacks fold at a turn.

    Where a fold reaches the end of its run at one of ``steps`` (points of two walls in line whose
    plies differ, tied there), the turn is filled across the step: the rows are offset curves of the
    mid-line whatever the laminate, so both walls' ends lie on one line across the turn and are tied on it.
    """
    if not corners:
        return {}
    try:
        return _fills_of_runs(section, laminates, corners, extend, wider=wider)
    except ValueError:
        joined = {**corners, **_in_line(section, steps)}
        if len(joined) == len(corners):
            raise
        return _fills_of_runs(section, laminates, joined, extend, set(joined) - set(corners), wider)


def _in_line(section, steps) -> Dict[int, Tuple[int, int]]:
    """``{point: (wall ending there, wall starting there)}`` of the ``steps`` that two walls run through in one direction."""
    out = {}
    for pid in steps:
        ending = [w for w in section.walls if w.end == pid]
        starting = [w for w in section.walls if w.start == pid]
        if len(ending) == len(starting) == 1 and ending[0] is not starting[0] \
                and _wall_normal(section, ending[0]) @ _wall_normal(section, starting[0]) > np.sqrt(1.0 - _MIN_SINE ** 2) \
                and sum(pid in (w.start, w.end) for w in section.walls) == 2:
            out[pid] = (ending[0].wall_id, starting[0].wall_id)
    return out


def _fills_of_runs(section, laminates, corners, extend, steps=frozenset(), wider: Mapping[int, int] = {}) -> Dict[int, "_TurnFill"]:
    """The fills of the runs that ``corners`` join; at ``steps`` the plies may change inside a turn. ``wider`` says
    by how many walls at either end the turn over a wall is widened, as far as the run has them."""
    walls = {w.wall_id: w for w in section.walls}
    after = {w0: w1 for w0, w1 in corners.values()}
    before = {w1: w0 for w0, w1 in corners.values()}
    seen: set = set()
    out: Dict[int, _TurnFill] = {}
    for wid in after:
        if wid in seen:
            continue
        # the run through this wall, from its first wall (or round a closed run once)
        first = wid
        while first in before and before[first] != wid:
            first = before[first]
        closed = first in before
        run = [first]
        while run[-1] in after and after[run[-1]] != first:
            run.append(after[run[-1]])
        seen.update(run)
        bounds = []
        for i in run:
            lam = laminates[walls[i].laminate_id]
            off = float(getattr(lam, "offset", 0.0))
            bounds += [-0.5 * lam.thickness + off, 0.5 * lam.thickness + off]
        if closed:
            # open a closed run at the corner farthest from any wall that runs backwards on
            # the deepest offsets, so no fold reaches the opening
            P = np.array([section.endpoints(walls[i])[0] for i in run], dtype=float)
            T = np.roll(P, -1, axis=0) - P
            T /= np.linalg.norm(T, axis=1)[:, None]
            N = np.column_stack([-T[:, 1], T[:, 0]])
            B = (np.roll(N, 1, axis=0) + N) / (1.0 + np.einsum("ij,ij->i", np.roll(N, 1, axis=0), N))[:, None]
            back = [k for r in (min(bounds), max(bounds))
                    for k in np.flatnonzero(np.einsum("ij,ij->i", np.roll(P + r * B, -1, axis=0) - (P + r * B), T) <= 0.0)]
            if not back:
                continue
            n = len(run)                                     # corner k: between walls k - 1 and k
            gap = [min(min((k - j - 1) % n, (j - k) % n) for j in back) for k in range(n)]
            k0 = int(np.argmax(gap))
            run = run[k0:] + run[:k0]
        ws = [walls[i] for i in run]
        P = np.array([section.endpoints(ws[0])[0]] + [section.endpoints(w)[1] for w in ws], dtype=float)
        T = np.diff(P, axis=0)
        T /= np.linalg.norm(T, axis=1)[:, None]
        N = np.column_stack([-T[:, 1], T[:, 0]])
        B = np.empty_like(P)
        B[0], B[-1] = N[0], N[-1]
        for k in range(1, len(P) - 1):
            B[k] = (N[k - 1] + N[k]) / (1.0 + N[k - 1] @ N[k])
        if closed:
            B[0] = B[-1] = (N[-1] + N[0]) / (1.0 + N[-1] @ N[0])
        # the run's end points as the strips place them: a butt-jointed end runs past its point
        ends = P.copy()
        if not closed:
            ends[0] -= extend.get((ws[0].wall_id, ws[0].start), 0.0) * T[0]
            ends[-1] += extend.get((ws[-1].wall_id, ws[-1].end), 0.0) * T[-1]
        windows: List[List[int]] = []
        spans = [bounds[2 * k:2 * k + 2] for k in range(len(run))]
        if closed:
            spans = spans[k0:] + spans[:k0]
        for r in sorted(set(bounds)) if steps else (min(bounds), max(bounds)):
            try:
                cuts = _trim_local_loops(ends + r * B, T)[1]
            except ValueError as exc:
                raise ValueError(f"walls {[w.wall_id for w in ws]}: the stack is thicker than the turn of the "
                                 f"mid-line and the turn cannot be filled: {exc}") from None
            # (with steps, a loop counts where a wall in it is as thick as this row is deep)
            windows += [[i - 1, j + 1] for i, j in cuts
                        if not steps or any(lo <= r <= hi for lo, hi in spans[max(i - 1, 0):j + 1])]
        if not windows:
            continue
        for w in windows if steps else ():                   # a turn ends at a mitred corner, whose end line its neighbour shares
            while w[0] > 0 and ws[w[0]].start in steps:
                w[0] -= 1
            while w[1] < len(ws) and ws[w[1]].start in steps:
                w[1] += 1
        windows.sort()
        merged = [windows[0]]
        for a, b in windows[1:]:
            if a < merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], b)
            else:
                merged.append([a, b])

        def stack_of(k, ws=ws):
            lam = laminates[ws[k].laminate_id]
            return tuple(p.thickness for p in lam.plies), float(getattr(lam, "offset", 0.0))

        if wider:
            least, most = (0, len(ws)) if closed else (1, len(ws) - 1)
            grown: List[List[int]] = []
            for a, b in merged:
                more = max((wider.get(ws[k].wall_id, 0) for k in range(max(a, 0), min(b, len(ws)))), default=0)
                for _ in range(more):
                    a -= a > least and stack_of(a - 1) == stack_of(a)
                    b += b < most and stack_of(b) == stack_of(b - 1)
                if grown and a < grown[-1][1]:
                    grown[-1][1] = max(b, grown[-1][1])
                else:
                    grown.append([a, b])
            merged = grown
        for a, b in merged:
            names = [ws[k].wall_id for k in range(max(a, 0), min(b, len(ws)))]
            if not closed and (a < 1 or b > len(ws) - 1):
                raise ValueError(f"walls {names}: the stack is thicker than the turn of the mid-line and the fold "
                                 "reaches the end of the mitred run, so it cannot be filled; split the walls "
                                 "differently or mesh the section with junctions='tie'")
            stacks = [stack_of(k) for k in range(a, b)]
            if any(stacks[k] != stacks[k + 1] and ws[a + k].end not in steps for k in range(b - a - 1)):
                raise ValueError(f"walls {names}: the stack is thicker than the turn of the mid-line, and the "
                                 "walls' laminate offsets differ, so the turn cannot be filled")
            fill = _TurnFill(P[a:b + 1], B[a:b + 1], T[a:b], [ws[k].wall_id for k in range(a, b)])
            for k in range(a, b):
                out[ws[k].wall_id] = fill
    return out


def _butt_extensions(section, laminates, corners) -> Dict[Tuple[int, int], float]:
    """For a corner of two walls that is not mitred, how far the first wall listed (the
    master of the tie) runs past the corner point: half the other wall's thickness across
    it, so the other wall's tied end edge lies inside the master strip (a butt joint)
    instead of being partly pinned to its end. ``{(wall id, point): length}``."""
    out = {}
    for pid in section.points:
        if pid in corners:
            continue
        walls = [w for w in section.walls if pid in (w.start, w.end)]
        if len(walls) != 2:
            continue
        master, other = walls
        n0, n1 = _wall_normal(section, master), _wall_normal(section, other)
        s = abs(float(n0[0] * n1[1] - n0[1] * n1[0]))
        if s < 0.3:                                          # nearly collinear: nothing to cover
            continue
        out[(master.wall_id, pid)] = 0.5 * laminates[other.laminate_id].thickness / s
    return out


#: sine of the smallest angle at which one wall can stand on another
_MIN_SINE = 0.3


def _sine(section, wall_i: int, wall_j: int) -> float:
    """The sine of the angle between two walls (by id)."""
    n0, n1 = (_wall_normal(section, w) for i in (wall_i, wall_j) for w in section.walls if w.wall_id == i)
    return abs(float(n0[0] * n1[1] - n0[1] * n1[0]))


class _Foot:
    """A wall (the web) that ends on the face of the wall or walls it stands on.

    The webs of ``_wall_feet``. The web stops at the face it meets, and the walls under it have
    a line of nodes across them at every one of the web's rows, so the web's end nodes are
    nodes of that face: conforming, with no overlap. The walls under it are either two walls
    that carry on through the joint with the same plies (``through`` of two, meeting under
    the web) or one wall that runs on to the web's far side (``through`` of one). In that
    case a third wall (``butted``) may end against the first one's end, tied to it there.

    All lines run along the web, and all positions are linear in the row offsets, so the same
    code with the offsets' derivatives gives the nodes' velocities.
    """

    def __init__(self, section, laminates, pid, web, through, butted, rows_of):
        self.point = np.asarray(section.points[pid], dtype=float)
        self.web, self.through, self.butted = web, through, butted
        self.laminates = {int(w.laminate_id) for w in [web, *through] + ([butted] if butted else [])}
        #: walls whose end edges are tied at the point, the master first
        self.tied = [] if butted is None else [through[0].wall_id, butted.wall_id]
        self.frame = {}                                      # wall id -> (along, normal, +1 if it starts here)
        for w in [web, *through] + ([butted] if butted else []):
            n = _wall_normal(section, w)
            self.frame[w.wall_id] = np.array([n[1], -n[0]]), n, 1.0 if w.start == pid else -1.0
        tw, nw, sw = self.frame[web.wall_id]
        rows = rows_of(web.laminate_id)
        # the walls' end line follows one of the web's rows: the one nearest its mid-line where
        # two walls meet under it, the one on the far side where one wall carries it
        t0, _, s0 = self.frame[through[0].wall_id]
        far = -s0 * float(t0 @ nw)                           # the web's normal, seen from the wall's end
        # (rows as near as each other to 1 % of the thickness: the first, so that a small change of
        # a ply thickness keeps the mesh)
        near = np.flatnonzero(np.abs(rows) <= np.min(np.abs(rows)) + 0.01 * float(np.ptp(rows)))
        self.row = int(near[0]) if len(through) == 2 else (len(rows) - 1 if far > 0 else 0)
        #: the web's rows that stand on each wall, outwards from the end line
        self.on: Dict[int, List[int]] = {}
        for w in through:
            t, _, s = self.frame[w.wall_id]
            up = s * float(t @ nw) > 0.0
            self.on[w.wall_id] = list(range(self.row + 1, len(rows)) if up else range(self.row - 1, -1, -1))
        #: which face of each wall the web stands on: its last or its first row
        self.face = {w.wall_id: -1 if sw * float(tw @ self.frame[w.wall_id][1]) > 0.0 else 0 for w in through}

    def columns(self, wall_id: int) -> int:
        """How many columns of elements lie under the web in this wall."""
        return len(self.on.get(wall_id, []))

    def _line(self, r, r_web, walls, origin):
        """The point of the end line at offset ``r`` of ``walls`` (their mean, where two meet)."""
        tw, nw, _ = self.frame[self.web.wall_id]
        lam = np.mean([(r - r_web * float(nw @ self.frame[w.wall_id][1])) / float(tw @ self.frame[w.wall_id][1])
                       for w in walls])
        return (self.point if origin else 0.0) + r_web * nw + lam * tw

    def lines(self, wall_id: int, rows_of, origin: bool = True):
        """The lines across the wall at this end, from its end inwards: functions of the row
        coordinate ``j`` (a row's number, halves between rows) that give a point."""
        nw = self.frame[self.web.wall_id][1]
        web = rows_of(self.web.laminate_id)
        r_web = web[self.row]
        if wall_id != self.web.wall_id:
            w = next(x for x in [*self.through, self.butted] if x is not None and x.wall_id == wall_id)
            own = rows_of(w.laminate_id)
            t = self.frame[wall_id][0]
            walls = [w] if w is self.butted else self.through

            def line(m):
                return lambda j: self._line(np.interp(j, np.arange(len(own)), own), r_web, walls, origin) + m * t
            return [line(0.0)] + [line((web[i] - r_web) / float(t @ nw)) for i in self.on.get(wall_id, [])]

        def end(j):
            r = np.interp(j, np.arange(len(web)), web)
            side = next((w for w in self.through if self.on[w.wall_id]
                         and (j - self.row) * (self.on[w.wall_id][-1] - self.row) > 0.0), self.through[0])
            t = self.frame[side.wall_id][0]
            face = rows_of(side.laminate_id)[self.face[side.wall_id]]
            return self._line(face, r_web, self.through, origin) + (r - r_web) / float(t @ nw) * t
        return [end]


def _footed(at, rows: np.ndarray, elements_along: int, first, last):
    """The ``(u, v)`` map of a strip whose ends are set by feet: the lines of ``first`` and of
    ``last`` (``_Foot.lines``, or ``None`` for an end of ``at``) bound a column each, and
    ``elements_along`` columns fill the length between them."""
    n = len(rows) - 1
    head = first or [lambda j: np.array(at(0.0, j / n))]
    tail = (last or [lambda j: np.array(at(1.0, j / n))])[::-1]
    lines = head + tail
    at_line = np.concatenate([np.arange(len(head)), len(head) - 1 + elements_along + np.arange(len(tail))])

    def footed(u, v):
        c = u * at_line[-1]
        k = int(np.clip(np.searchsorted(at_line, c, side="right") - 1, 0, len(lines) - 2))
        g = (c - at_line[k]) / (at_line[k + 1] - at_line[k])
        p = (1.0 - g) * lines[k](v * n) + g * lines[k + 1](v * n)
        return p[0], p[1]
    return footed


#: how often the points of a bent wall are slid again before a foot whose wall still has no room is left to the ties
_TURNS = 10


def _wall_feet(section, laminates, corners, rows_per_ply: int) -> Tuple[Any, Dict[int, _Foot], List[int]]:
    """``(section, feet, tied)``. ``feet`` is ``{section point: _Foot}`` of the joints meshed with a wall standing on another's face:

    - three walls, two of them within 30 degrees of a straight line: the third is the web. The two
      meet under it if they could be mitred (``_mitre_points``); otherwise the thicker one
      runs under the web and the other ends against it;
    - two walls at a corner that cannot be mitred: the first wall listed runs on, the other
      stands on it.

    A web less than about 17 degrees off the wall it meets, and a joint whose walls are too short
    for it, are left to the ties, and so is a joint of three or more walls with no two that carry on: ``tied``. A wall
    drawn in short pieces counts whole, and ``section`` has the points between its pieces where the feet leave
    room for them (``drawn_pieces``).
    """
    def rows_of(lid):
        return _rows(_interfaces(laminates[lid]), rows_per_ply)

    def stack(w):
        lam = laminates[w.laminate_id]
        return [p.thickness for p in lam.plies] + [float(getattr(lam, "offset", 0.0))]

    feet: Dict[int, _Foot] = {}
    tied: List[int] = []
    stands: Dict[int, Tuple[Any, List[Any], Any]] = {}      # the walls of each foot
    for pid in section.points:
        if pid in corners:
            continue
        walls = [w for w in section.walls if pid in (w.start, w.end)]
        out = {}                                             # each wall's direction away from the point
        for w in walls:
            n = _wall_normal(section, w)
            out[w.wall_id] = np.array([n[1], -n[0]]) * (1.0 if w.start == pid else -1.0)
        butted = None
        if len(walls) == 2:
            through, web = walls[:1], walls[1]
        elif len(walls) == 3:
            pairs = [(float(out[a.wall_id] @ out[b.wall_id]), i) for i, (a, b) in
                     enumerate([(walls[0], walls[1]), (walls[0], walls[2]), (walls[1], walls[2])])]
            straight, i = min(pairs)
            if straight > -np.cos(np.radians(30.0)):
                tied.append(pid)
                continue
            through, web = [w for k, w in enumerate(walls) if k != 2 - i], walls[2 - i]
            a, b = stack(through[0]), stack(through[1])
            if (through[0].end == pid) == (through[1].end == pid) or len(a) != len(b) \
                    or not np.allclose(a, b, rtol=1e-12, atol=1e-15):
                h0, h1 = (float(laminates[w.laminate_id].thickness) for w in through)
                if h1 > h0 * (1.0 + 1e-3):
                    through.reverse()
                through, butted = through[:1], through[1]
        else:
            if len(walls) > 3:
                tied.append(pid)
            continue
        if min(_sine(section, web.wall_id, w.wall_id) for w in walls if w is not web) < _MIN_SINE:
            if len(walls) == 3 or float(out[web.wall_id] @ out[through[0].wall_id]) > 0.0:
                tied.append(pid)                             # (two walls in line do not overlap)
            continue
        stands[pid] = (web, through, butted)
        feet[pid] = _Foot(section, laminates, pid, web, through, butted, rows_of)

    runs = wall_runs(section, corners)

    def cuts(sec, on: Mapping[int, _Foot], w) -> Tuple[np.ndarray, np.ndarray]:
        """How far the wall's strip stops short of its start and of its end on every row, with the feet ``on`` them."""
        a, b = (np.asarray(p, dtype=float) for p in sec.endpoints(w))
        t = (b - a) / np.linalg.norm(b - a)
        rows = range(len(rows_of(w.laminate_id)))
        out = [np.zeros(len(rows)) if pid not in on else
               np.array([(on[pid].lines(w.wall_id, rows_of)[-1](j) - p) @ (sign * t) for j in rows])
               for pid, p, sign in ((w.start, a, 1.0), (w.end, b, -1.0))]
        return out[0], out[1]

    turns = 0
    deep = {w.wall_id: cuts(section, feet, w) for w in section.walls}
    while True:
        def strips(w) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
            """Where the wall's strip starts and stops on every row, along it from its start, and the rows."""
            first, last = deep[w.wall_id]
            return first, float(np.linalg.norm(np.subtract(*section.endpoints(w)))) - last, rows_of(w.laminate_id)

        slid, crowded = slid_section(section, runs, strips)
        left = crowded & set(feet)
        if not left:
            if slid is section:
                return section, feet, sorted(tied)
            # a piece between slid points of a bent wall has turned a little, and its feet with it
            moved = {pid: _Foot(slid, laminates, pid, *stands[pid], rows_of) for pid in feet}
            now = {w.wall_id: cuts(slid, moved, w) for w in section.walls}
            left = short_of_room(slid, runs, now, {w: rows_of(section.wall(w).laminate_id) for w in now}) & set(feet)
            if not left:
                return slid, moved, sorted(tied)
            if turns < _TURNS:                   # slide them again, by what the feet take now
                turns += 1
                deep = {k: (np.maximum(a, now[k][0]), np.maximum(b, now[k][1])) for k, (a, b) in deep.items()}
                continue
        for pid in left:                         # a foot left to the ties gives the walls beside it their length back
            del feet[pid]
            tied.append(pid)
        turns = 0
        deep = {w.wall_id: cuts(section, feet, w) for w in section.walls}


def _interfaces(lam) -> np.ndarray:
    """Ply interfaces of a stack from the wall's mid-line: a laminate offset moves it along the normal."""
    h = lam.thickness
    return np.concatenate([[-0.5 * h], -0.5 * h + np.cumsum([p.thickness for p in lam.plies])]) \
        + float(getattr(lam, "offset", 0.0))


def _rows(bounds: np.ndarray, rows_per_ply: int) -> np.ndarray:
    """Offsets of the element rows through a stack with ply interfaces at ``bounds`` (linear in them)."""
    rows: List[float] = []
    for k in range(len(bounds) - 1):
        rows += list(np.linspace(bounds[k], bounds[k + 1], rows_per_ply + 1)[:-1])
    rows.append(bounds[-1])
    return np.array(rows)


def _butt_extension_rates(section, laminates, corners) -> Dict[Tuple[int, int, int], float]:
    """``d extension / d t`` for any ply of laminate ``lid``: ``{(wall id, point, lid): rate}``
    (``_butt_extensions`` is half the other wall's thickness over the sine of the corner)."""
    out = {}
    for (wid, pid), _ in _butt_extensions(section, laminates, corners).items():
        walls = [w for w in section.walls if pid in (w.start, w.end)]
        master, other = walls
        n0, n1 = _wall_normal(section, master), _wall_normal(section, other)
        s = abs(float(n0[0] * n1[1] - n0[1] * n1[0]))
        out[(wid, pid, int(other.laminate_id))] = 0.5 / s
    return out


def _merged_velocity(v: np.ndarray, rank: np.ndarray, n: int) -> np.ndarray:
    """Velocities of the merged nodes: the mean of the strips' nodes merged into each.

    Strips share a node only where their own velocities agree, except at a mitred corner of
    two laminates with the same ply thicknesses, which a thickness change of one of them
    moves apart: the shared node moves with their mean, the mesh stays conforming, and the
    derivative is that of the discrete section with that motion, the same in the limit of a
    fine mesh (only the motion of the boundaries and ply interfaces matters there).
    """
    out = np.zeros((n, 2))
    count = np.zeros(n)
    np.add.at(out, rank, v)
    np.add.at(count, rank, 1.0)
    return out / count[:, None]


def _thicker_first(section, laminates, skip) -> Dict[int, List[int]]:
    """``{section point: [thicker wall, thinner wall]}`` of the points where two walls in line with
    different thicknesses are tied. The thinner wall's end edge lies on the thicker one's, so every
    tied node is on its master. The other way round the part of the thicker wall's end face
    beyond the thinner wall would be pinned to that wall's corner (SM-023)."""
    out: Dict[int, List[int]] = {}
    for pid in section.points:
        if pid in skip:
            continue
        walls = [w for w in section.walls if pid in (w.start, w.end)]
        if len(walls) != 2:
            continue
        h0, h1 = (float(laminates[w.laminate_id].thickness) for w in walls)
        if h1 > h0 * (1.0 + 1e-3):
            out[pid] = [walls[1].wall_id, walls[0].wall_id]
    return out


def _junction_ties(section, nodes, elements, strips, edges,
                   skip=frozenset(), record=None, order: Optional[Mapping[int, List[int]]] = None) -> Dict[int, List[Tuple[int, float]]]:
    """Tie each wall's end edge into the strips of the walls listed before it at that point.

    At a section point the first wall listed is the master. Every later wall's end-edge
    node that is not already a node of an earlier wall's strip there becomes the
    interpolation of the earlier strip's element nearest to it (the point clamped into the
    element). Ties onto tied nodes are resolved, also where the master is tied only later
    (at the other end of a wall shorter than its stack), so masters are always free nodes.
    ``order`` names the walls to tie at some points, the master first (``_Foot.tied``).
    """
    ties: Dict[int, List[Tuple[int, float]]] = {}
    masters: set = set()
    for pid in section.points:
        if pid in skip:
            continue
        walls = [w.wall_id for w in section.walls if pid in (w.start, w.end)]
        if order is not None and pid in order:
            walls = order[pid]
        for k, wid in enumerate(walls[1:], start=1):
            earlier = [e for v in walls[:k] for e in strips[v]]
            earlier_nodes = {int(n) for e in earlier for n in elements[e]}
            for n in edges[(wid, pid)]:
                if n in earlier_nodes or n in ties:
                    continue
                best = None
                for e in earlier:
                    xi, eta, d = _closest_natural(nodes[elements[e]], nodes[n])
                    if best is None or d < best[0]:
                        best = (d, e, xi, eta)
                assert best is not None  # earlier is never empty here
                _, e, xi, eta = best
                if record is not None:
                    record.append((int(n), int(e), float(xi), float(eta)))
                N, _ = shape("Q8", xi, eta)
                row: Dict[int, float] = {}
                for m, c in zip(elements[e], N):
                    for mm, cc in ties.get(int(m), [(int(m), 1.0)]):
                        row[mm] = row.get(mm, 0.0) + c * cc
                free = _free_of({m: c for m, c in row.items() if abs(c) > 1e-14}, int(n))
                ties[int(n)] = list(free.items())
                late = [k for k, held in ties.items() if k != n and any(m == n for m, _ in held)] if n in masters else []
                masters.update(free)
                for other in late:                           # rows that took ``n`` as a master while it was free
                    through = dict(ties[other])
                    c = through.pop(int(n))
                    for m, cc in free.items():
                        through[m] = through.get(m, 0.0) + c * cc
                    ties[other] = list(_free_of(through, other).items())
    return ties


def _free_of(row: Dict[int, float], n: int) -> Dict[int, float]:
    """The tie ``row`` of node ``n``, solved for ``n`` where the row has ``n`` itself among its masters."""
    if n not in row:
        return row
    rest = 1.0 - row[n]
    if rest < 1e-9:
        raise ValueError(f"internal: node {n} is tied to itself")
    return {m: c / rest for m, c in row.items() if m != n}


def _closest_natural(X: np.ndarray, p: np.ndarray) -> Tuple[float, float, float]:
    """Natural coordinates in ``[-1, 1]^2`` of the point of a ``Q8`` closest to ``p``, and the distance."""
    xi = np.zeros(2)
    for _ in range(30):
        N, dN = shape("Q8", *xi)
        r = N @ X - p
        J = dN @ X                                          # rows: d(y, z)/dxi, d(y, z)/deta
        step = np.linalg.lstsq(J.T, -r, rcond=None)[0]
        xi = np.clip(xi + step, -1.0, 1.0)
        if np.linalg.norm(step) < 1e-13:
            break
    N, _ = shape("Q8", *xi)
    return float(xi[0]), float(xi[1]), float(np.linalg.norm(N @ X - p))


def _merge_nodes(nodes: np.ndarray, elements: List[np.ndarray], tol: float = 1e-10, return_map: bool = False,
                 rates: Optional[np.ndarray] = None, shared=frozenset()):
    """Merge coincident nodes (walls that meet at a section point).

    With ``rates`` (a row per node: its velocities for every ply thickness), two coincident
    nodes merge only if they move together, or if both are in ``shared`` (mitred corners)."""
    from scipy.spatial import cKDTree

    scale = max(float(np.ptp(nodes, axis=0).max()), 1e-300)
    # nodes closer than tol * scale are one node (by distance, not by rounding to a grid,
    # which splits a pair that straddles a grid line)
    parent = np.arange(nodes.shape[0])

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, j in sorted(cKDTree(nodes).query_pairs(tol * scale)):
        if rates is not None and not (i in shared and j in shared) \
                and np.abs(rates[i] - rates[j]).max(initial=0.0) > 1e-9:
            continue
        ri, rj = root(i), root(j)
        if ri != rj:
            parent[max(ri, rj)] = min(ri, rj)
    group = np.array([root(i) for i in range(nodes.shape[0])])
    first, inverse = np.unique(group, return_inverse=True)   # each group's first node, in order
    inverse = np.asarray(inverse).reshape(-1)
    rank = np.arange(first.size)
    new_nodes = nodes[first]
    if return_map:
        return new_nodes, [rank[inverse[e]] for e in elements], rank[inverse]
    return new_nodes, [rank[inverse[e]] for e in elements]


def read_gmsh(path: str):
    """Nodes ``(n, 2)`` and ``[(physical tag, physical name, kind, connectivity)]`` of a
    Gmsh 4.1 ASCII mesh's ``T6`` and ``Q8`` elements on physical surfaces."""
    with open(path, encoding="utf-8") as fh:
        text = fh.read()

    def block(name):
        m = re.search(rf"\${name}\n(.*?)\n\$End{name}", text, flags=re.S)
        return m.group(1).split("\n") if m else []

    fmt = block("MeshFormat")
    if not fmt or not fmt[0].split()[0].startswith("4") or fmt[0].split()[1] != "0":
        raise ValueError(f"{path}: only Gmsh format 4.x ASCII is read")
    names: Dict[Optional[int], str] = {}
    for ln in block("PhysicalNames")[1:]:
        dim, tag, name = ln.split(maxsplit=2)
        if int(dim) == 2:
            names[int(tag)] = name.strip().strip('"')
    # entities: surface tag -> physical tags
    ent = block("Entities")
    surf_phys: Dict[int, List[int]] = {}
    if ent:
        n_pts, n_cur, n_sur, _ = map(int, ent[0].split())
        for ln in ent[1 + n_pts + n_cur: 1 + n_pts + n_cur + n_sur]:
            v = ln.split()
            tag = int(v[0])
            n_phys = int(v[7])
            surf_phys[tag] = [int(x) for x in v[8:8 + n_phys]]
    nb = block("Nodes")
    _, n_nodes_total, _, _ = map(int, nb[0].split())
    coords: Dict[int, Tuple[float, float]] = {}
    i = 1
    while i < len(nb) and nb[i].strip():
        _, _, param, n = map(int, nb[i].split())
        tags = [int(nb[i + 1 + k]) for k in range(n)]
        for k, t in enumerate(tags):
            x, y, *_ = map(float, nb[i + 1 + n + k].split())
            coords[t] = (x, y)
        i += 1 + 2 * n
    tag_list = sorted(coords)
    index = {t: k for k, t in enumerate(tag_list)}
    nodes = np.array([coords[t] for t in tag_list])
    eb = block("Elements")
    out = []
    kinds = {9: "T6", 16: "Q8"}
    i = 1
    while i < len(eb) and eb[i].strip():
        dim, ent_tag, etype, n = map(int, eb[i].split())
        rows = eb[i + 1:i + 1 + n]
        i += 1 + n
        if dim != 2 or etype not in kinds:
            continue
        for phys in surf_phys.get(ent_tag, [None]):
            for r in rows:
                v = [int(x) for x in r.split()]
                out.append((phys, names.get(phys), kinds[etype], np.array([index[t] for t in v[1:]])))
    return nodes, out


def parse_section_mesh_2d(path: str, materials: Mapping[int, SolidMaterial]) -> Dict[int, SectionMesh]:
    """Read ``section_mesh_2d.txt``: ``{section_id: SectionMesh}``.

    Format::

        [Section_Node]
        [section_id] [node_id] [y] [z]
        [Section_Element]
        [section_id] [element_id] [type] [nodes...] [material_id] [theta] [alpha]

    ``type`` is ``T6`` or ``Q8`` with its 6 or 8 node ids (Gmsh order). An optional
    ``[Section_Tie]`` block, ``[section_id] [node_id] [master_id] [coefficient]`` with one row
    per master, ties a node to a combination of free nodes (``SectionMesh.ties``, as made by
    ``SectionMesh.from_thin_walled`` at wall junctions). An optional
    ``[Solid_Material]`` block, ``[material_id] [E1] [E2] [E3] [G12] [G13] [G23] [nu12]
    [nu13] [nu23] [rho]``, adds or overrides materials (others come from ``laminate.txt``).
    An optional ``[Section_Element_Ply]`` block, ``[section_id] [element_id] [laminate_id]
    [ply]`` (``ply`` from 1 at the bottom, as in ``laminate.txt``), tags elements with the
    laminate ply they belong to (``SectionMesh.plies``, for ply-angle sensitivities).

    Two optional blocks carry what ply-thickness sensitivities need (contract 2.1):
    ``[Section_Node_Velocity]``, ``[section_id] [node_id] [laminate_id] [ply] [dy] [dz]``, how
    a node moves per unit thickness of that ply (``SectionMesh.velocities``; nodes and plies
    without a row do not move), and ``[Section_Tie_Point]``, ``[section_id] [node_id]
    [element_id] [xi] [eta]``, where each tied node sits in the element it was tied to, in
    tying order (``SectionMesh.tie_points``). A section with a velocity row gets
    ``velocities``; one with a tie-point row gets ``tie_points``.

    An optional ``[Section_Element_Station]`` block, ``[section_id] [element_id] [station]``,
    gives each element's wall station (``SectionMesh.stations``: the elements of one column
    across the wall laminate share a station); elements without a row have none.
    """
    nodes: Dict[int, Dict[int, Tuple[float, float]]] = {}
    elems: Dict[int, List[Tuple[str, List[int], int, float, float]]] = {}
    tie_rows: Dict[int, Dict[int, List[Tuple[int, float]]]] = {}
    ply_rows: Dict[int, Dict[int, Tuple[int, int]]] = {}
    elem_ids: Dict[int, List[int]] = {}
    vel_rows: Dict[int, Dict[Tuple[int, int], List[Tuple[int, float, float]]]] = {}
    tp_rows: Dict[int, List[Tuple[int, int, float, float]]] = {}
    st_rows: Dict[int, Dict[int, int]] = {}
    mats = dict(materials)
    section = None
    with open(path, encoding="utf-8") as fh:
        for raw in fh:
            line = raw.split("#")[0].strip()
            if not line:
                continue
            low = line.lower()
            if low in ("[section_node]", "[section_element]", "[solid_material]", "[section_tie]",
                       "[section_element_ply]", "[section_node_velocity]", "[section_tie_point]",
                       "[section_element_station]"):
                section = low
                continue
            if line.startswith("["):
                continue                                    # column header
            v = line.split()
            if section == "[section_node]":
                nodes.setdefault(int(v[0]), {})[int(v[1])] = (float(v[2]), float(v[3]))
            elif section == "[section_element]":
                kind = v[2].upper()
                n = n_nodes(kind)
                if len(v) != 3 + n + 3:
                    raise ValueError(f"{path}: {kind} row needs {n} node ids and material, theta, alpha: {line!r}")
                elem_ids.setdefault(int(v[0]), []).append(int(v[1]))
                elems.setdefault(int(v[0]), []).append(
                    (kind, [int(x) for x in v[3:3 + n]], int(v[3 + n]), float(v[4 + n]), float(v[5 + n])))
            elif section == "[section_tie]":
                tie_rows.setdefault(int(v[0]), {}).setdefault(int(v[1]), []).append((int(v[2]), float(v[3])))
            elif section == "[section_element_ply]":
                if int(v[3]) < 1:
                    raise ValueError(f"{path}: plies count from 1: {line!r}")
                ply_rows.setdefault(int(v[0]), {})[int(v[1])] = (int(v[2]), int(v[3]) - 1)
            elif section == "[section_node_velocity]":
                if int(v[3]) < 1:
                    raise ValueError(f"{path}: plies count from 1: {line!r}")
                vel_rows.setdefault(int(v[0]), {}).setdefault((int(v[2]), int(v[3]) - 1), []).append(
                    (int(v[1]), float(v[4]), float(v[5])))
            elif section == "[section_element_station]":
                st_rows.setdefault(int(v[0]), {})[int(v[1])] = int(v[2])
            elif section == "[section_tie_point]":
                tp_rows.setdefault(int(v[0]), []).append((int(v[1]), int(v[2]), float(v[3]), float(v[4])))
            elif section == "[solid_material]":
                f = [float(x) for x in v[1:]]
                mats[int(v[0])] = SolidMaterial(f[0], f[1], f[2], f[3], f[4], f[5], f[6], f[7], f[8],
                                                rho=f[9] if len(f) > 9 else 0.0)
    out = {}
    for sid, rows in elems.items():
        if sid not in nodes:
            raise ValueError(f"{path}: section {sid} has elements but no nodes")
        ids = sorted(nodes[sid])
        index = {nid: k for k, nid in enumerate(ids)}
        try:
            conn = [np.array([index[n] for n in r[1]]) for r in rows]
        except KeyError as exc:
            raise ValueError(f"{path}: section {sid} element refers to unknown node {exc}") from None
        try:
            ties = {index[n]: [(index[m], c) for m, c in row] for n, row in tie_rows.get(sid, {}).items()}
        except KeyError as exc:
            raise ValueError(f"{path}: section {sid} tie refers to unknown node {exc}") from None
        plies = None
        if sid in ply_rows:
            unknown = sorted(set(ply_rows[sid]) - set(elem_ids[sid]))
            if unknown:
                raise ValueError(f"{path}: section {sid} [Section_Element_Ply] names unknown elements {unknown}")
            plies = [ply_rows[sid].get(e) for e in elem_ids[sid]]
        velocities = None
        if sid in vel_rows:
            velocities = {}
            for key, rows_v in vel_rows[sid].items():
                V = np.zeros((len(ids), 2))
                for n, dy, dz in rows_v:
                    if n not in index:
                        raise ValueError(f"{path}: section {sid} [Section_Node_Velocity] names unknown node {n}")
                    V[index[n]] = (dy, dz)
                velocities[key] = V
        tie_points = None
        if sid in tp_rows:
            e_index = {e: k for k, e in enumerate(elem_ids[sid])}
            try:
                tie_points = [(index[n], e_index[e], xi, eta) for n, e, xi, eta in tp_rows[sid]]
            except KeyError as exc:
                raise ValueError(f"{path}: section {sid} [Section_Tie_Point] names unknown node or element "
                                 f"{exc}") from None
        stations = None
        if sid in st_rows:
            unknown = sorted(set(st_rows[sid]) - set(elem_ids[sid]))
            if unknown:
                raise ValueError(f"{path}: section {sid} [Section_Element_Station] names unknown elements {unknown}")
            stations = [st_rows[sid].get(e) for e in elem_ids[sid]]
        out[sid] = SectionMesh(np.array([nodes[sid][n] for n in ids]), conn, [r[0] for r in rows],
                               [r[2] for r in rows], [r[3] for r in rows], [r[4] for r in rows],
                               {m: mats[m] for m in {r[2] for r in rows} if m in mats}, sid, ties=ties,
                               plies=plies, velocities=velocities, tie_points=tie_points, stations=stations)
    return out


__all__: Sequence[str] = ["SectionMesh", "QuadraturePoint", "parse_section_mesh_2d", "read_gmsh"]
