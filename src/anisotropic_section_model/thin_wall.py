"""Thin-walled section theory for blade cross-sections: Saint-Venant torsion and warping.

A blade or spar cross-section is a network of thin laminate walls: skins, spar caps, shear webs and a trailing-edge
web. ``ThinWalledSection`` describes it as straight walls between section points (curved skins are split into short
walls) and gives the section properties of classical thin-walled beam theory, for open, closed and multi-cell
sections:

- axial and bending stiffness about the modulus-weighted centroid
- Saint-Venant torsion: the shear flow in every wall per unit twist rate (Bredt-Batho
  for any number of cells, solved as one network problem) and GJ, including the plate
  twisting stiffness of each wall
- the warping function omega(s) of Saint-Venant torsion (the sectorial coordinate on
  open branches, corrected by the shear flows in closed cells, as in Benscoter's
  theory), the shear centre (the pole that makes omega orthogonal to bending) and the
  warping constant EΓ
- the warping shear stiffness S = Ip - J that measures how far a closed section is from
  the Vlasov limit of no shear deformation in warping

These feed ``RestrainedTorsionBeam`` (non-uniform torsion with a bimoment) and
``GeneralizedBeam`` (GBT, which adds the cross-section's own distortion).

Axes: the public frame is the geometry kernel's B (``axes``): Z along the beam, X flapwise towards the suction side, Y
towards the trailing edge. ``points``, the centres, the reference points and every vector and matrix are in B; the
solver itself works in the kernel's Cartesian (swapped) order, (x, y) = (Y, X), in which cuts and shell meshes are
built, and the class converts at its edges. A wall runs from ``start`` to ``end``; its contour coordinate s points
that way and its laminate normal is ``s x Z`` in B (the kernel's ``z x s`` in the swapped order: the same direction).
Ply angles are measured from the beam axis about that normal, so a wall cut from a shell model with the beam axis as
the material axis keeps its plies. A wall lies on its laminate's reference surface: a laminate with an ``offset`` has
its mid-plane that far along the wall normal, and its ABD is taken about the wall (the reference surface), so the
eccentricity is in the wall law. The classical closed-form values (``classical``) place each wall's membrane stiffness
at its mid-plane instead.

Wall stiffness: membrane resultants act with no hoop stress (N_ss = 0) and no curvature of the wall itself, which
gives the effective axial stiffness Et = 1 / (A^-1)_11 and membrane shear stiffness Gt = 1 / (A^-1)_66 used here
(``wall_bending="free"`` lets the wall bend too: 1 / a11, 1 / a66 with a the inverse ABD), and the plate stiffnesses
D11 = 1 / d11 (secondary warping) and D66 = 1 / d66 (wall twisting). These classical values are kept in
``section.classical``.

One engine: the headline properties (``EA``, ``EI_*``, ``GJ``, the centroid and shear centre, ``EGamma``) and the
stiffness matrices come from the coupled ``thin_walled.ThinWalledSectionAnalysis`` of the same walls
(``section.analysis``, 1d-fem's Giavotto analysis on Kirchhoff walls), which keeps every coupling between extension,
shear, bending and twist of unbalanced walls and lets the section move in its own plane
(``wall_bending="deformable"``, the default). So do the torsional warping ``omega``, the Benscoter warping shear
stiffness ``S_warping`` (with ``Ip`` = ``S_warping`` + the membrane part of ``GJ``) and the warping couplings of
``vlasov_stiffness``. ``GJ_free`` is the torsional stiffness with every other section force zero, which an unbalanced
wall makes lower than ``GJ``. The Saint-Venant ``shear_flow`` stays classical: ``GeneralizedBeam`` uses it to make its
distortional modes free of work with a torque, while its own energy takes the full wall stiffness.
"""

from __future__ import annotations

import warnings

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

from laminate_constitutive_model import Laminate, integrate_abd

from . import axes
from .axes import FROM_ENGINE, from_swapped, point_from_swapped, point_to_swapped
from .axes import mass_matrix as _mass_matrix


@dataclass(frozen=True)
class Wall:
    """A straight wall between section points ``start`` and ``end`` (indices) with a laminate."""

    start: int
    end: int
    laminate: Laminate
    name: str = ""


def condensed_wall_stiffness(laminate: Laminate) -> np.ndarray:
    """5 x 5 wall stiffness with no hoop stress (N_ss = 0).

    Order [eps_zz, gamma_zs, kappa_zz, kappa_ss, kappa_zs] against
    [N_zz, N_zs, M_zz, M_ss, M_zs], about the laminate mid-plane, with x of the
    laminate along the beam axis and y along the contour.
    """
    K = integrate_abd(Laminate(laminate.plies, laminate.name))
    keep = [0, 2, 3, 4, 5]
    return K[np.ix_(keep, keep)] - np.outer(K[keep, 1], K[1, keep]) / K[1, 1]



def __getattr__(name: str):
    # BEAMDYN_FROM_ONEDFEM: the positions of the public strains in the engine's, before
    # ``axes`` (0.4.0) named them; deprecated in 0.9.0, goes in 1.0
    if name == "BEAMDYN_FROM_ONEDFEM":
        import warnings

        warnings.warn("thin_wall.BEAMDYN_FROM_ONEDFEM is axes.FROM_ENGINE (or use axes.from_engine); "
                      "it goes in 1.0", DeprecationWarning, stacklevel=2)
        return list(FROM_ENGINE)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _line_integral(fi, fj, gi, gj, b):
    """Integral of the product of two functions linear along a wall of length b."""
    return b / 6.0 * (2.0 * fi * gi + fi * gj + fj * gi + 2.0 * fj * gj)


class ThinWalledSection:
    """A thin-walled cross-section: section points and the laminate walls joining them.

    Parameters
    ----------
    points:
        (n, 2) wall-midline coordinates (X, Y) in B (``axes``).
    walls:
        ``Wall`` objects, or (start, end, laminate[, name]) tuples.
    wall_bending:
        What the section does in its own plane, the coupled analysis' ``hoop`` option.
        ``"deformable"`` (the default): its walls move in the section plane as a frame, so
        how far each wall bends round follows from its neighbours. The other two keep the
        section rigid in its plane, as textbook shear flow does. ``"restrained"``: the walls
        stretch and shear with no curvature of their own, so Et = 1 / (A^-1)_11 and Gt = 1 / (A^-1)_66. ``"free"``: each
        wall also bends freely, Et = 1 / a11, Gt = 1 / a66 from the full ABD inverse,
        which is too soft for an unsymmetric wall (a sandwich panel with one thick
        face, a cap on one side of a core), whose GJ it reads low. The two are the same for symmetric walls. The classical values
        (``classical``) of a deformable section are those of ``"restrained"``.
    touching:
        A ``thin_walled.skin_contact.TouchingSkins``, points and walls by index: the sharp edges
        ahead of which two skins may touch, so that shear flow crosses from one to the other. The
        constructors that read a cut give its trailing edge's. The classical values leave it out.

    Notes
    -----
    The same walls in the engine frame are ``geometry`` (a ``thin_walled.MidlineGeometry``,
    laminates by id), and their coupled analysis is ``analysis`` (a
    ``thin_walled.ThinWalledSectionAnalysis``); this is the one section class to build
    from laminates, and those two are its engine underneath.

    Torsion: ``GJ`` [N m^2] is the torsional stiffness (Saint-Venant shear flows plus the
    walls' own twisting stiffness), about the shear centre. ``Ip`` is not the polar second
    moment of area: it is Benscoter's polar *stiffness* ``sum G t b r_n^2`` [N m^2] of the
    walls about the shear centre (``r_n`` the wall's distance from it), the torsional
    stiffness of a section whose warping is fully restrained in shear, so
    ``S_warping = Ip - J_membrane`` and ``benscoter_mu = S_warping / Ip``. The geometric
    constants ``J_t`` and ``I_p`` [m^4] of an isotropic section are
    ``SectionAnalysis.from_isotropic``'s inputs; the rotary inertia of a laminated section
    is ``mass_matrix()[5, 5]`` [kg m].
    """

    #: Where the section came from, set by :meth:`from_section_jet` (the jet's provenance), else ``None``.
    provenance: Any = None

    #: The surface each of the cut's walls keeps in place (``fixed_surfaces``), set by the
    #: constructors that read a cut; walls past its end (a trailing-edge bond) keep their mid-plane.
    _wall_surfaces: Tuple[str, ...] = ()

    # set by the from_* constructors only
    mesh_nodes: List[int]  # mesh node id of each section point
    z: float  # span position of the cut

    def __init__(self, points, walls: Sequence, wall_bending: str = "deformable", touching: Any = None):
        # the solver works in the swapped order (the kernel's Cartesian x, y); the
        # public points, centres, vectors and matrices are in B (``axes``)
        self._points = point_to_swapped(np.asarray(points, dtype=float).reshape(-1, 2))
        ws = []
        for w in walls:
            ws.append(w if isinstance(w, Wall) else Wall(int(w[0]), int(w[1]), w[2], w[3] if len(w) > 3 else ""))
        if not ws:
            raise ValueError("a section needs at least one wall")
        for w in ws:
            if not (0 <= w.start < len(self._points) and 0 <= w.end < len(self._points)) or w.start == w.end:
                raise ValueError(f"wall {w} needs two different section points")
        self.walls: Tuple[Wall, ...] = tuple(ws)
        n = len(self._points)
        used = sorted({w.start for w in ws} | {w.end for w in ws})
        if len(used) != n:
            raise ValueError("every section point must belong to a wall")
        # connectivity check (a single connected network)
        parent = list(range(n))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for w in ws:
            parent[find(w.start)] = find(w.end)
        if len({find(i) for i in range(n)}) != 1:
            raise ValueError("the walls must form one connected section")
        self.n_cells = len(ws) - n + 1  # independent closed loops (cycle rank)

        P = self._points
        self.start = np.array([w.start for w in ws])
        self.end = np.array([w.end for w in ws])
        d = P[self.end] - P[self.start]
        self.length = np.linalg.norm(d, axis=1)
        if np.any(self.length <= 0.0):
            raise ValueError("walls need a positive length")
        self._tangent = d / self.length[:, None]
        self._normal = np.column_stack([-self._tangent[:, 1], self._tangent[:, 0]])  # z x s
        self.stiffness = np.array([condensed_wall_stiffness(w.laminate) for w in ws])  # (n_walls, 5, 5)
        if wall_bending not in ("deformable", "restrained", "free"):
            raise ValueError("wall_bending must be 'deformable', 'restrained' or 'free'")
        self.wall_bending = wall_bending
        compliances, membrane = [], []
        for w in ws:
            abd = integrate_abd(Laminate(w.laminate.plies))
            compliances.append(np.linalg.inv(abd))
            membrane.append(np.linalg.inv(abd[:3, :3]))
        F = np.array(compliances)
        Fm = F if wall_bending == "free" else np.array(membrane)
        self.Et = 1.0 / Fm[:, 0, 0]
        self.Gt = 1.0 / Fm[:, 2, 2]
        self.D11 = 1.0 / F[:, 3, 3]
        self.D66 = 1.0 / F[:, 5, 5]
        self.thickness = np.array([w.laminate.thickness for w in ws])
        self.areal_density = np.array([sum(p.thickness * p.material.density for p in w.laminate.plies) for w in ws])
        self.eccentricity = np.array([float(getattr(w.laminate, "offset", 0.0)) for w in ws])
        self._solve()
        self._couple(touching)

    # ------------------------------------------------------------ construction
    @classmethod
    def from_segments(cls, segments: Sequence, tol: float = 1e-9, **options) -> "ThinWalledSection":
        """Build from (p0, p1, laminate[, name]) segments, merging coincident end points."""
        pts: List[np.ndarray] = []
        walls = []

        def index(p):
            p = np.asarray(p, dtype=float)
            for k, q in enumerate(pts):
                if np.linalg.norm(p - q) <= tol:
                    return k
            pts.append(p)
            return len(pts) - 1

        for seg in segments:
            i, j = index(seg[0]), index(seg[1])
            walls.append(Wall(i, j, seg[2], seg[3] if len(seg) > 3 else ""))
        return cls(np.array(pts), walls, **options)

    @classmethod
    def from_blade_mesh(cls, blade, z: Optional[float] = None, tol: float = 1e-9, **options) -> "ThinWalledSection":
        """The section of a ``BladeMesh`` (or any shell ``FEAMesh`` along z) at mesh section ``z``.

        Every shell element edge that lies on the section plane becomes one wall per
        element edge segment (two for quadratic elements), on the mesh nodes (the
        elements' reference surface) and oriented so that its laminate normal is the
        element normal. A laminate offset stays with the laminate, as the wall's
        eccentricity. Wall names are the kernel's region names for a model of the
        geometry kernel's shell mesh (``BladeBuilder.from_shell_mesh``:
        ``spar_cap_suction_surface``, ``shear_web_0``, ``skin_pressure_surface:leading_edge``,
        ...), otherwise the element set names of ``BladeMesh`` (``spar_cap_ss``,
        ``web_fwd``, ...) when available. Elements
        lying in the section plane (ribs, a tip closure) are not walls and are skipped.
        """
        mesh = getattr(blade, "mesh", blade)
        if z is None:
            zs = np.asarray(getattr(blade, "span_positions", []), dtype=float)
            if zs.size == 0:
                raise ValueError("give z for a plain mesh")
            z = float(zs[int(np.argmin(np.abs(zs - 0.5 * (zs[0] + zs[-1]))))])
        names: Dict[int, str] = {}
        kernel = getattr(blade, "shell_mesh", None)
        source = getattr(blade, "source_elements", None)
        if kernel is not None and source and hasattr(kernel, "name"):
            # a model of the geometry kernel's shell mesh: its region names
            for i, ids in enumerate(source):
                for e in ids:
                    names[e] = str(kernel.name[i])
        else:
            sets = getattr(blade, "element_sets", {})
            generic = {"all", "skin", "webs"}
            for name, ids in sets.items():
                if name in generic:
                    continue
                for e in ids:
                    # the most specific set name wins (region_ss over region)
                    if e not in names or len(name) > len(names[e]):
                        names[e] = name
        scale = max(1.0, abs(z))
        raw = []  # (node_a, node_b, laminate, name, normal)
        on_plane = set()
        for e in mesh.shell_elements:
            ids = list(e.node_ids)
            X = np.array([mesh.node_coordinates(n) for n in ids])
            on = np.abs(X[:, 2] - z) <= tol * scale
            if on.sum() < 2 or on.all():
                # an element lying in the section plane is a rib or tip closure, not a wall
                continue
            frame = np.asarray(e.frame)
            if abs(frame[0, 2]) < 0.99:
                raise ValueError(f"element {e.element_id}: its material axis is not the beam axis (z)")
            n3 = frame[2]
            nc = 4 if len(ids) in (4, 8) else 3
            for k in range(nc):
                a, b = k, (k + 1) % nc
                if not (on[a] and on[b]):
                    continue
                chain = [ids[a]]
                if len(ids) == 2 * nc:
                    chain.append(ids[nc + k])
                chain.append(ids[b])
                for p, q in zip(chain[:-1], chain[1:]):
                    raw.append((p, q, e.laminate, names.get(e.element_id, ""), n3))
                on_plane.update(chain)
        if not raw:
            raise ValueError(f"no shell element edges lie on the section z = {z}")
        order = sorted(on_plane)
        index = {n: i for i, n in enumerate(order)}
        P = np.array([mesh.node_coordinates(n)[:2] for n in order])
        walls = []
        seen = set()
        for p, q, lam, name, n3 in raw:
            key = (min(p, q), max(p, q))
            if key in seen:
                continue
            seen.add(key)
            i, j = index[p], index[q]
            t = P[j] - P[i]
            if t[0] * n3[1] - t[1] * n3[0] < 0.0:  # (z x t) . n3 < 0: run the wall the other way
                i, j = j, i
            walls.append(Wall(i, j, lam, name))
        section = cls(point_from_swapped(P), walls, **options)
        section.mesh_nodes = order  # mesh node id of each section point
        section.z = float(z)
        return section

    @classmethod
    def from_geometry(cls, cut, laminates, thickness_tol: float = 0.01, trailing_edge_bond: Optional[str] = None,
                      bond_laminate: Any = None, **options) -> "ThinWalledSection":
        """The section of an ``implicit_geometry_kernel.SectionCut`` (``BladeGeometry.section_at(z)``).

        Walls follow the cut's wall midlines, one wall per midline segment, and take
        their laminate from ``laminates``, by full label (``"skin_suction_surface:bay_0"``)
        or from a callable ``laminates(wall)``
        (``thin_walled.from_geometry.laminate_lookup``). A spar cap is merged with the skin it
        is bonded to: along the bond the wall is the skin and cap stacked (cap
        plies inside, skin plies outside), named after the cap, as a cap laid on a skin
        is in a shell model. The wall stays on the skin mid-surface and the stacked
        laminate has an offset of half the cap thickness inward. Laminates list their plies
        from the inside of the section out: skin and cap normals point out of the
        section, web normals towards the trailing edge.

        The cut's skin and cap thicknesses place the walls, so each skin and cap
        laminate must be within ``thickness_tol`` of them (webs end on the skin
        midlines whatever their thickness, so a web laminate may differ).

        A medial trailing edge (the geometry kernel's default from 0.9.15) adds the
        cut's trailing-edge bond as walls from the ring's trailing-edge vertex aft, named
        ``"trailing_edge_bond"``, whose laminate is both skin stacks pressed into the
        bond's thickness (``trailing_edge_bond="pressed"``, the default;
        ``thin_walled.trailing_edge_bond``). Ahead of the bond, where the two skins'
        stacks would overlap, each skin wall's stack is pressed into its available depth
        the same way, so the trailing edge's material is counted once.
        ``trailing_edge_bond="omit"`` keeps the walls as before this rule: no bond, full
        stacks.

        ``bond_laminate`` is your own laminate for the bond, an adhesive joint for example,
        in place of the two pressed stacks. Its plies are listed from the pressure side's
        face to the suction side's, with angles from the beam axis toward the trailing edge.
        A ``Laminate`` is scaled to the bond's thickness on each wall; a callable
        ``bond_laminate(thickness)`` gives each wall's, within ``thickness_tol`` of it
        (``thin_walled.trailing_edge_bond.own_bond_laminate``). A cut with no bond warns
        that it is not used.
        """
        from anisotropic_section_model.thin_walled.from_geometry import fixed_surface_of
        from anisotropic_section_model.thin_walled.trailing_edge_bond import bond_rule, medial_trailing_edge

        rule = bond_rule(trailing_edge_bond, bond_laminate)
        mid = cut.mid_surface()
        chosen: Dict[str, Laminate] = {}

        def laminate_for(label):
            if label in chosen:
                return chosen[label]
            from anisotropic_section_model.thin_walled.from_geometry import wall_entry

            wall = cut.wall(label)
            _, lam = wall_entry(wall, laminates)
            if wall.kind != "web" and abs(lam.thickness - wall.thickness) > thickness_tol * wall.thickness:
                raise ValueError(f"wall '{wall.label}' is {wall.thickness * 1e3:.4g} mm thick in the geometry but its "
                                 f"laminate is {lam.thickness * 1e3:.4g} mm")
            chosen[label] = lam
            return lam

        stacks: Dict[Tuple[str, ...], Laminate] = {}
        walls = []
        for seg in mid.segments:
            lam = stacks.get(seg.layers)
            if lam is None:
                parts = [laminate_for(label) for label in seg.layers]
                lam = parts[0] if len(parts) == 1 else Laminate(
                    [ply for part in parts for ply in part.plies], "+".join(part.name for part in parts),
                    offset=parts[-1].offset - 0.5 * sum(part.thickness for part in parts[:-1]))
                stacks[seg.layers] = lam
            walls.append(Wall(seg.start, seg.end, lam, seg.name))
        # the kernel's Cartesian order, with the trailing-edge bond's points after the mid-surface's;
        # trailing-edge skins pressed into their depth (thin_walled.trailing_edge_bond)
        te = medial_trailing_edge(cut, mid.points, mid.segments, lambda k: walls[k].laminate, rule, bond_laminate,
                                  thickness_tol)
        P = te.points
        walls = [Wall(w.start, w.end, te.pressed.get(k, w.laminate), w.name) for k, w in enumerate(walls)]
        walls += [Wall(b.start, b.end, b.laminate, b.name) for b in te.bond]
        section = cls(point_from_swapped(P), walls, touching=te.touching, **options)
        section.z = float(getattr(cut, "z", 0.0))
        section._wall_surfaces = tuple(fixed_surface_of(cut.wall(seg.layers[-1])) for seg in mid.segments)
        return section

    @classmethod
    def from_section_jet(cls, jet, laminates, thickness_tol: float = 0.01, **options) -> "ThinWalledSection":
        """The section of a geometry-kernel section jet (``implicit_geometry_kernel.blade.probe``).

        A jet is the section of the kernel's blade field at an arc length ``s``
        (kernel decision 0041): its ``mid_surface()`` and ``wall(label)`` read as a cut's
        do, with every vertex on the field, so walls and laminates bind as in
        :meth:`from_geometry`. The jet is read by duck typing; this package does not
        import the kernel. ``section.z`` is the jet's span position and
        ``section.provenance`` its provenance (source, gap bound to the kernel's
        builder, stations).

        Only a jet on the constant-``z`` plane (``probe(field, s, plane="z")``, the default) is
        a section in frame B. A jet on the plane normal to the reference axis
        (``plane="normal"``) has its points in that plane's own basis, measured from the axis
        point, and is refused: on a prebent or swept blade its section is not frame B's.
        """
        version = tuple(getattr(jet, "version", (0, 0)))
        if version[:1] != (0,) or version < (0, 1):
            raise ValueError(f"section jet version {version} is not supported (need 0.x, x >= 1)")
        plane = getattr(jet, "plane", "z")
        if plane != "z":
            raise ValueError(f"a section jet on the {plane!r} plane is not a section in frame B (its points are "
                             "in the plane's own basis); probe the field with plane='z'")
        section = cls.from_geometry(jet, laminates, thickness_tol=thickness_tol, **options)
        section.provenance = getattr(jet, "provenance", None)
        return section

    @classmethod
    def from_layered_cut(cls, cut, layers, laminate_for, thickness_tol: Optional[float] = 0.01,
                         trailing_edge_bond: Optional[str] = None, bond_laminate: Any = None,
                         **options) -> "ThinWalledSection":
        """The section of a ``SectionCut`` with one laminate per wall segment from its own layers.

        ``layers`` is the kernel section jet's ``layer_assignment(extents)`` for ``cut = jet.cut``
        (``jet = implicit_geometry_kernel.blade.probe(field, s)``);
        ``laminate_for(keys, thicknesses, z)`` gives each segment's whole stack, bottom
        ply first (``thin_walled.from_geometry.segment_laminates``, which places it:
        skins and caps keep their outer face on the outer mould line, webs stay
        centred, and passes the fibre angles of ``layers.layer_angles`` on as
        ``angles=``). Walls follow the cut's midline segments, named as in
        :meth:`from_geometry`. A trailing-edge bond is added as there
        (``trailing_edge_bond``): the stacks it presses are the two segments' that meet it, or
        it has your own laminate (``bond_laminate``).
        """
        from anisotropic_section_model.thin_walled.from_geometry import fixed_surface_of, segment_laminates
        from anisotropic_section_model.thin_walled.trailing_edge_bond import bond_rule, medial_trailing_edge

        rule = bond_rule(trailing_edge_bond, bond_laminate)
        mid = cut.mid_surface()
        stacks = segment_laminates(cut, layers, laminate_for, thickness_tol)
        walls = [Wall(seg.start, seg.end, lam, seg.name) for seg, (_keys, lam) in zip(mid.segments, stacks)]
        te = medial_trailing_edge(cut, mid.points, mid.segments, lambda k: walls[k].laminate, rule, bond_laminate,
                                  thickness_tol)
        P = te.points
        walls = [Wall(w.start, w.end, te.pressed.get(k, w.laminate), w.name) for k, w in enumerate(walls)]
        walls += [Wall(b.start, b.end, b.laminate, b.name) for b in te.bond]
        section = cls(point_from_swapped(P), walls, touching=te.touching, **options)
        section.z = float(getattr(cut, "z", 0.0))
        section._wall_surfaces = tuple(fixed_surface_of(cut.wall(seg.layers[-1])) for seg in mid.segments)
        return section

    @property
    def fixed_surfaces(self) -> Dict[int, str]:
        """Laminate id (of ``analysis.laminates``) to the surface its walls keep in place when a
        ply thickens: what ``LayupParameter(..., "thickness", fixed_surface=)`` needs for the
        derivative of this section built again with the thicker ply.

        A section cut from a blade (:meth:`from_geometry`, :meth:`from_section_jet`,
        :meth:`from_layered_cut`) keeps the outer face of its skins and caps on the outer mould
        line (``"top"``) and centres its webs (``"mid-plane"``); any other section keeps every
        laminate's own offset (``"mid-plane"``).
        """
        out: Dict[int, str] = {}
        for k, w in enumerate(self.geometry.walls):
            surface = self._wall_surfaces[k] if k < len(self._wall_surfaces) else "mid-plane"
            if out.setdefault(w.laminate_id, surface) != surface:
                raise ValueError(f"laminate {w.laminate_id} is on walls that keep different surfaces in place (a skin "
                                 "or cap and a web): give them laminates of their own")
        return out

    # ------------------------------------------------------------ analysis
    def _integrals(self, fi, fj, gi=None, gj=None, weight=None):
        w = np.ones(len(self.walls)) if weight is None else weight
        if gi is None:
            return float(np.sum(w * 0.5 * (fi + fj) * self.length))
        return float(np.sum(w * _line_integral(fi, fj, gi, gj, self.length)))

    def _solve(self) -> None:
        P, i, j, b = self._points, self.start, self.end, self.length
        x, y = P[:, 0], P[:, 1]
        Et, Gt = self.Et, self.Gt
        self.EA = float(np.sum(Et * b))
        # each wall's membrane stiffness acts at its mid-plane: the wall moved by its
        # laminate's eccentricity along the wall normal
        ex, ey = self.eccentricity * self._normal[:, 0], self.eccentricity * self._normal[:, 1]
        xi, xj, yi, yj = x[i] + ex, x[j] + ex, y[i] + ey, y[j] + ey
        xc = self._integrals(xi, xj, weight=Et) / self.EA
        yc = self._integrals(yi, yj, weight=Et) / self.EA
        self._centroid = (xc, yc)
        Xi, Xj, Yi, Yj = xi - xc, xj - xc, yi - yc, yj - yc
        self._EI_xx = self._integrals(Yi, Yj, Yi, Yj, Et)  # about the x axis: integral Et y^2
        self._EI_yy = self._integrals(Xi, Xj, Xi, Xj, Et)
        self._EI_xy = self._integrals(Xi, Xj, Yi, Yj, Et)
        self.mass_per_length = float(np.sum(self.areal_density * b))

        # Saint-Venant warping about the origin: minimise sum Gt b (r_n - d omega/ds)^2
        r0 = x[i] * self._tangent[:, 1] - y[i] * self._tangent[:, 0]
        n = len(P)
        c = Gt / b
        L = np.zeros((n, n))
        g = np.zeros(n)
        for k in range(len(b)):
            a, e = i[k], j[k]
            L[a, a] += c[k]
            L[e, e] += c[k]
            L[a, e] -= c[k]
            L[e, a] -= c[k]
            g[e] += Gt[k] * r0[k]
            g[a] -= Gt[k] * r0[k]
        L[0, :] = 0.0
        L[0, 0] = 1.0
        g[0] = 0.0
        omega0 = np.linalg.solve(L, g)
        q = Gt * (r0 - (omega0[j] - omega0[i]) / b)
        q[np.abs(q) < 1e-12 * max(np.max(np.abs(Gt * r0)), 1e-300)] = 0.0
        self._shear_flow = q  # per unit twist rate (N/m per rad/m); independent of the pole
        self.J_membrane = float(np.sum(q**2 * b / Gt))
        self.GJ_walls = float(np.sum(4.0 * self.D66 * b))
        self.GJ = self.J_membrane + self.GJ_walls

        # shear centre: the pole that makes omega orthogonal to x and y
        # omega_P = omega_0 - xP y + yP x + const
        Iwx = self._integrals(omega0[i], omega0[j], Xi, Xj, Et)
        Iwy = self._integrals(omega0[i], omega0[j], Yi, Yj, Et)
        A = np.array([[-self._EI_xy, self._EI_yy], [-self._EI_xx, self._EI_xy]])
        xs, ys = np.linalg.solve(A, [-Iwx, -Iwy])
        self._shear_centre = (float(xs), float(ys))
        omega = omega0 - xs * y + ys * x
        omega -= self._integrals(omega[i], omega[j], weight=Et) / self.EA
        self._omega = omega
        self.EGamma_primary = self._integrals(omega[i], omega[j], omega[i], omega[j], Et)
        rt_i = (x[i] - xs) * self._tangent[:, 0] + (y[i] - ys) * self._tangent[:, 1]
        rt_j = rt_i + b
        self.EGamma_secondary = self._integrals(rt_i, rt_j, rt_i, rt_j, self.D11)
        self.EGamma = self.EGamma_primary + self.EGamma_secondary
        self._r_n = (x[i] - xs) * self._tangent[:, 1] - (y[i] - ys) * self._tangent[:, 0]  # about the shear centre
        self.Ip = float(np.sum(Gt * b * self._r_n**2))
        self.S_warping = max(self.Ip - self.J_membrane, 0.0)

    def _couple(self, touching: Any = None) -> None:
        """Replace the headline properties with the coupled section analysis.

        ``_solve`` gives the classical thin-wall values (kept in ``classical``); the
        coupled analysis (``analysis``, a ``thin_walled.ThinWalledSectionAnalysis``)
        solves the warping of the whole section with every wall coupling, and is the
        one engine behind ``EA``, ``EI_*``, ``GJ``, the centres, ``EGamma`` and the
        stiffness matrices. The two agree for balanced, symmetric walls.
        """
        from anisotropic_section_model.thin_walled import WallLaminate
        from anisotropic_section_model.thin_walled import ThinWalledSectionAnalysis
        from anisotropic_section_model.thin_walled import MidlineGeometry
        from anisotropic_section_model.thin_walled import MidlineWall

        self._classical = {
            "EA": self.EA, "EI_xx": self._EI_xx, "EI_yy": self._EI_yy, "EI_xy": self._EI_xy, "GJ": self.GJ,
            "EGamma": self.EGamma, "centroid": self._centroid, "shear_centre": self._shear_centre,
        }
        ids: Dict[int, int] = {}
        laminates = {}
        geometry_walls = []
        for k, w in enumerate(self.walls):
            lid = ids.setdefault(id(w.laminate), len(ids))
            if lid not in laminates:
                laminates[lid] = WallLaminate.from_laminate(w.laminate)
            geometry_walls.append(MidlineWall(k, int(w.start), int(w.end), lid))
        geometry = MidlineGeometry({k: (float(p[0]), float(p[1])) for k, p in enumerate(self._points)}, geometry_walls,
                                   touching=touching)
        self.geometry = geometry
        self.analysis = ThinWalledSectionAnalysis(geometry, laminates, hoop=self.wall_bending)
        a = self.analysis
        self._centroid = a.tension_centre
        self._shear_centre = a.shear_centre
        Kc = self._timoshenko_swapped(self._centroid)
        self.EA = float(Kc[2, 2])
        self._EI_xx = float(Kc[3, 3])
        self._EI_yy = float(Kc[4, 4])
        self._EI_xy = float(-Kc[3, 4])
        self.GJ = float(self._timoshenko_swapped(self._shear_centre)[5, 5])
        self.EGamma = a.warping_constant
        # warping: the coupled torsional warping and Benscoter warping shear stiffness.
        # The analysis' warping is +omega per unit twist rate (u = ... + omega theta'),
        # Benscoter's here is w = -omega phi, hence the sign.
        self._classical.update({"omega": self._omega, "Ip": self.Ip, "S_warping": self.S_warping,
                               "J_membrane": self.J_membrane})
        pw = a.point_warping()
        self._omega = -np.array([pw[k] for k in range(len(self._points))])
        K8 = a.benscoter_stiffness
        self.S_warping = max(float(K8[6, 6]), 0.0)
        self.J_membrane = max(self.GJ - self.GJ_walls, 0.0)
        self.Ip = self.S_warping + self.J_membrane
        self._warping_coupling = K8[7, :6].copy()  # psi' against the six strains, about the origin

    # ------------------------------------------------------------ derived values
    @property
    def benscoter_mu(self) -> float:
        """Benscoter's warping shear parameter mu = 1 - J / Ip, from 0 (no warping) to 1 (Vlasov)."""
        return float(self.S_warping / self.Ip) if self.Ip > 0 else 1.0

    @property
    def decay_length(self) -> float:
        """The length 1 / k over which restrained warping dies out, k^2 = mu GJ / EΓ (Benscoter)."""
        k2 = self.GJ * self.S_warping / (self.EGamma * (self.GJ + self.S_warping)) if self.S_warping > 0 else \
            self.GJ / self.EGamma
        return float(1.0 / np.sqrt(k2))

    @property
    def GJ_free(self) -> float:
        """Torsional stiffness with every other section force zero, 1 / F[5, 5] of the 6 x 6 compliance.

        ``GJ`` is ``K[5, 5]`` about the shear centre, the torque per unit twist rate when
        the other five beam strains are held at zero. A beam loaded by a torque alone is
        free to stretch, bend and shear, and an unbalanced wall couples those to the
        twist (extension-twist in a circumferentially uniform box, bend-twist in a
        circumferentially asymmetric one), so it twists by T / GJ_free. The two are the
        same when the twist is uncoupled.
        """
        F = np.linalg.inv(self.timoshenko_stiffness(self.shear_centre))
        return float(1.0 / F[5, 5])

    def warping_stress_resultant(self, bimoment: float) -> np.ndarray:
        """N_zz at each section point for a bimoment (warping normal stress resultant, N/m).

        The value at a point uses the Et of the walls meeting there (averaged); see
        ``wall_warping_resultant`` for per-wall values.
        """
        Et_node = np.zeros(len(self._points))
        cnt = np.zeros(len(self._points))
        for k in range(len(self.walls)):
            for p in (self.start[k], self.end[k]):
                Et_node[p] += self.Et[k]
                cnt[p] += 1
        return bimoment * Et_node / cnt * self.omega / self.EGamma

    def wall_warping_resultant(self, bimoment: float) -> Tuple[np.ndarray, np.ndarray]:
        """N_zz at the start and end of every wall for a bimoment."""
        f = bimoment / self.EGamma * self.Et
        omega = self.omega
        return f * omega[self.start], f * omega[self.end]

    # ------------------------------------------------------------ beam stiffness matrices
    def _axial_bending_stiffness(self, reference) -> np.ndarray:
        """3 x 3 stiffness of [N, Mx, My] against [eps, kappa_x, kappa_y] about ``reference``.

        Plane sections: eps_zz = eps + kappa_x y - kappa_y x (coordinates from the reference).
        """
        P, i, j = self._points, self.start, self.end
        xr, yr = reference
        f = [np.ones(len(P)), P[:, 1] - yr, -(P[:, 0] - xr)]
        K = np.zeros((3, 3))
        for a in range(3):
            for b in range(3):
                K[a, b] = self._integrals(f[a][i], f[a][j], f[b][i], f[b][j], self.Et)
        return K

    def shear_flow_basis(self, reference=(0.0, 0.0)) -> Dict[str, np.ndarray]:
        """Shear flows of transverse shear, as values at three Gauss points on every wall.

        Returns ``open_X``, ``open_Y`` (n_walls, 3): a shear flow in equilibrium with the
        axial stress gradient of a unit shear force F_X or F_Y (B, bending varying along
        Z, plane sections, about ``reference`` (X, Y)), with no flow out of free edges;
        ``loops`` (n_cells, n_walls): the closed-cell flows that can be added to it
        (constant along each wall, positive along the wall direction); and the Gauss
        data ``s`` (n_walls, 3) and ``w`` (n_walls, 3) for integrating along the walls.
        """
        b = self._shear_flow_basis_swapped(point_to_swapped(reference))
        return {"open_X": b["open_y"], "open_Y": b["open_x"], "loops": b["loops"], "s": b["s"], "w": b["w"]}

    def _shear_flow_basis_swapped(self, reference=(0.0, 0.0)) -> Dict[str, np.ndarray]:
        """Shear flows of transverse shear, as values at three Gauss points on every wall.

        Returns ``open_x``, ``open_y`` (n_walls, 3): a shear flow in equilibrium with the
        axial stress gradient of a unit shear force Fx or Fy (bending varying along z,
        plane sections, about ``reference``), with no flow out of free edges; ``loops``
        (n_cells, n_walls): the closed-cell flows that can be added to it (constant along
        each wall, positive along the wall direction); and the Gauss data ``s`` (n_walls,
        3) and ``w`` (n_walls, 3) for integrating along the walls.
        """
        P, i, j, b = self._points, self.start, self.end, self.length
        n_pts, n_w = len(P), len(b)
        Kab = self._axial_bending_stiffness(reference)
        Cab = np.linalg.inv(Kab)
        xr, yr = reference
        X, Y = P[:, 0] - xr, P[:, 1] - yr
        gp, gw = np.polynomial.legendre.leggauss(3)
        s = 0.5 * (gp[None, :] + 1.0) * b[:, None]
        w = 0.5 * gw[None, :] * b[:, None]
        A = np.zeros((n_pts, n_w))  # flow balance: in at the wall end, out at its start
        A[j, np.arange(n_w)] += 1.0
        A[i, np.arange(n_w)] -= 1.0
        out = {"s": s, "w": w}
        # d/dz of [N, Mx, My] for unit shear: Mx' = Fy, My' = -Fx
        for key, dM in (("open_x", np.array([0.0, 0.0, -1.0])), ("open_y", np.array([0.0, 1.0, 0.0]))):
            de = Cab @ dM
            f_node_i = de[0] + de[1] * Y[i] - de[2] * X[i]
            f_node_j = de[0] + de[1] * Y[j] - de[2] * X[j]
            fi, fj = self.Et * f_node_i, self.Et * f_node_j  # dN_zz/dz at the wall ends
            G = 0.5 * b * (fi + fj)  # integral of dN_zz/dz along each wall
            rhs = np.zeros(n_pts)
            np.add.at(rhs, j, G)
            q0 = np.linalg.lstsq(A, rhs, rcond=None)[0]
            out[key] = q0[:, None] - (fi[:, None] * s + (fj - fi)[:, None] * s**2 / (2.0 * b[:, None]))
        # closed-cell flows: the null space of the balance matrix
        _, sv, Vt = np.linalg.svd(A)
        rank = int(np.sum(sv > 1e-10 * sv[0]))
        out["loops"] = Vt[rank:]
        return out

    def shear_torsion_compliance(self, reference=(0.0, 0.0)) -> np.ndarray:
        """3 x 3 compliance of [F_X, F_Y, M_Z] to [gamma_X, gamma_Y, kappa_Z] about
        ``reference`` (X, Y), in B; see ``_shear_torsion_compliance_swapped``."""
        T = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, -1.0]])
        return T @ self._shear_torsion_compliance_swapped(point_to_swapped(reference)) @ T.T

    def _shear_torsion_compliance_swapped(self, reference=(0.0, 0.0)) -> np.ndarray:
        """3 x 3 compliance of [Fx, Fy, Mz] to [gamma_x, gamma_y, kappa_z] about ``reference``.

        Minimum complementary energy of the wall shear flows (sum of the integral of
        q^2 / Gt) plus the walls' own twisting (Mz carried by the plate twisting
        stiffness GJ_walls), with the closed-cell flows free and the torque in
        equilibrium. The section warps freely (Saint-Venant torsion, Timoshenko shear).
        """
        basis = self._shear_flow_basis_swapped(reference)
        w = basis["w"]
        loops = basis["loops"]
        n_c = loops.shape[0]
        xr, yr = reference
        P, i = self._points, self.start
        r_n = (P[i, 0] - xr) * self._tangent[:, 1] - (P[i, 1] - yr) * self._tangent[:, 0]
        # columns of q (n_walls, 3 Gauss points): Fx, Fy, Mz (no flow), loops
        cols = [basis["open_x"], basis["open_y"], np.zeros_like(w)] + [np.repeat(l[:, None], 3, axis=1) for l in loops]
        Q = np.stack([c.ravel() for c in cols], axis=1)
        Fq = (w / self.Gt[:, None]).ravel()
        H = Q.T @ (Fq[:, None] * Q)
        # torque carried by the walls' twisting: T_w = Mz - torque of the shear flows
        torque = np.array([float(np.sum(c * w * r_n[:, None])) for c in cols])
        tw = -torque
        tw[2] = 1.0
        H += np.outer(tw, tw) / self.GJ_walls
        if n_c:
            Hff, Hfc, Hcc = H[:3, :3], H[:3, 3:], H[3:, 3:]
            return Hff - Hfc @ np.linalg.solve(Hcc, Hfc.T)
        return H

    def timoshenko_stiffness(self, reference=(0.0, 0.0)) -> np.ndarray:
        """6 x 6 Timoshenko stiffness about ``reference`` (X, Y), fully coupled, in B.

        Order (as BeamDyn and the windIO files, ``axes.FORCES`` against ``axes.STRAINS``):
        [F_X, F_Y, N, M_X, M_Y, M_Z] against [gamma_X, gamma_Y, eps, kappa_X, kappa_Y,
        kappa_Z], with gamma_X = u_X' - theta_Y and gamma_Y = u_Y' + theta_X. From the
        coupled section analysis (``analysis``, in the engine frame: ``axes.from_engine``).
        Every coupling between extension, bending, shear and torsion from unbalanced
        walls is included.
        """
        return axes.stiffness_about(self.analysis.stiffness, reference)

    def _timoshenko_swapped(self, reference=(0.0, 0.0)) -> np.ndarray:
        """``timoshenko_stiffness`` in the swapped order, about a swapped-order point."""
        return from_swapped(self.timoshenko_stiffness(point_from_swapped(reference)))

    def classical_timoshenko_stiffness(self, reference=(0.0, 0.0)) -> np.ndarray:
        """Classical thin-wall 6 x 6 stiffness about ``reference`` (X, Y), in B, kept as a
        check on ``timoshenko_stiffness`` (same order).

        Thin-wall theory: the axial and bending block comes from plane sections with each
        wall's Et, the shear and torsion block from the shear flows
        (``shear_torsion_compliance``). Couplings between the two blocks from unbalanced
        walls are not included (``beam_section_properties`` measures them on the shell
        model).
        """
        ref = point_to_swapped(reference)
        K = np.zeros((6, 6))
        K[2:5, 2:5] = self._axial_bending_stiffness(ref)
        st = np.linalg.inv(self._shear_torsion_compliance_swapped(ref))
        idx = [0, 1, 5]
        K[np.ix_(idx, idx)] = 0.5 * (st + st.T)
        return from_swapped(K)

    def vlasov_stiffness(self, reference=(0.0, 0.0)) -> np.ndarray:
        """7 x 7 Timoshenko-Vlasov stiffness about ``reference`` (X, Y), in B:
        ``timoshenko_stiffness`` plus the warping DOF.

        The seventh strain is the warping amplitude's gradient, kappa_Z' in Vlasov's
        theory (or phi' in Benscoter's), and its force is the bimoment. The warping
        function is taken about the shear centre and orthogonal to extension and bending,
        so in thin-wall theory the bimoment is uncoupled from the other forces and
        K[6, 6] = EΓ. ``S_warping`` is the extra shear stiffness Benscoter's theory needs
        for a closed section.
        """
        from anisotropic_section_model.thin_walled.section_analysis import translation_matrix

        ref = point_to_swapped(reference)
        K = np.zeros((7, 7))
        K[:6, :6] = self._timoshenko_swapped(ref)
        # couplings of the warping gradient with the six strains (zero for balanced walls).
        # The analysis' warping amplitude psi is the twist rate here (its warping
        # omega_analysis psi is -omega phi with omega = -omega_analysis)
        P = translation_matrix(float(ref[0]), float(ref[1]))
        c = (np.linalg.inv(P).T @ self._warping_coupling)[list(FROM_ENGINE)]
        K[6, :6] = c
        K[:6, 6] = c
        K[6, 6] = self.EGamma
        return from_swapped(K)

    def mass_matrix(self, reference=(0.0, 0.0)) -> np.ndarray:
        """6 x 6 sectional mass matrix about ``reference`` (X, Y), in B.

        Same order and form as BeamDyn's: [u_X, u_Y, u_Z, theta_X, theta_Y, theta_Z],

            [[m, 0, 0, 0, 0, -m Yc], [0, m, 0, 0, 0, m Xc], [0, 0, m, m Yc, -m Xc, 0],
             [0, 0, m Yc, i_XX, -i_XY, 0], [0, 0, -m Xc, -i_XY, i_YY, 0],
             [-m Yc, m Xc, 0, 0, 0, i_XX + i_YY]]

        with (Xc, Yc) the mass centre from ``reference``, i_XX = ∫ρ (Y - Y_r)²,
        i_YY = ∫ρ (X - X_r)² and i_XY = ∫ρ (X - X_r)(Y - Y_r) per unit length. From the
        coupled analysis' ``mass_properties``: ply densities through each wall's
        thickness, laminate offsets included.
        """
        return _mass_matrix(self.analysis.mass_properties, reference)

    # ------------------------------------------------------------ public geometry in B
    @property
    def points(self) -> np.ndarray:
        """(n, 2) wall-midline points (X, Y) in B."""
        return point_from_swapped(self._points)

    @property
    def tangent(self) -> np.ndarray:
        """(n_walls, 2) unit wall directions (X, Y) in B, from start to end."""
        return point_from_swapped(self._tangent)

    @property
    def normal(self) -> np.ndarray:
        """Unit wall normals (X, Y) in B, shape (n_walls, 2), the laminate normal ``tangent x Z``
        (out of a section whose walls run anticlockwise seen from the tip in B)."""
        return point_from_swapped(self._normal)

    @property
    def centroid(self) -> Tuple[float, float]:
        """Tension centre (X, Y) in B, where an axial force bends nothing."""
        return (float(self._centroid[1]), float(self._centroid[0]))

    @property
    def shear_centre(self) -> Tuple[float, float]:
        """Shear centre (X, Y) in B, where a transverse force twists nothing."""
        return (float(self._shear_centre[1]), float(self._shear_centre[0]))

    @property
    def EI_XX(self) -> float:
        """Edgewise bending stiffness ∫E Y² about the tension centre [N m²] (kernel I_XX)."""
        return float(self._EI_yy)

    @property
    def EI_YY(self) -> float:
        """Flapwise bending stiffness ∫E X² about the tension centre [N m²] (kernel I_YY)."""
        return float(self._EI_xx)

    @property
    def EI_XY(self) -> float:
        """Product ∫E X Y about the tension centre [N m²]."""
        return float(self._EI_xy)

    @property
    def omega(self) -> np.ndarray:
        """Warping function at each section point, per unit twist rate kappa_Z (B) [m²]."""
        return -self._omega

    @property
    def shear_flow(self) -> np.ndarray:
        """Saint-Venant shear flow in each wall per unit twist rate kappa_Z (B) [N/m per rad/m],
        positive along the wall direction."""
        return -self._shear_flow

    @property
    def r_n(self) -> np.ndarray:
        """Signed distance of each wall from the shear centre, ``(r x tangent) . Z`` in B [m]."""
        return -self._r_n

    @property
    def classical(self) -> Dict[str, Any]:
        """The classical thin-wall values that the coupled analysis replaced, in B."""
        c = self._classical
        return {"EA": c["EA"], "EI_XX": c["EI_yy"], "EI_YY": c["EI_xx"], "EI_XY": c["EI_xy"], "GJ": c["GJ"],
                "EGamma": c["EGamma"], "centroid": (c["centroid"][1], c["centroid"][0]),
                "shear_centre": (c["shear_centre"][1], c["shear_centre"][0]), "omega": -np.asarray(c["omega"]),
                "Ip": c["Ip"], "S_warping": c["S_warping"], "J_membrane": c["J_membrane"]}

    @property
    def EI_xx(self) -> float:
        """Deprecated swapped-order name of ``EI_YY`` (flapwise, ∫E X²)."""
        _renamed("EI_xx", "EI_YY")
        return float(self._EI_xx)

    @property
    def EI_yy(self) -> float:
        """Deprecated swapped-order name of ``EI_XX`` (edgewise, ∫E Y²)."""
        _renamed("EI_yy", "EI_XX")
        return float(self._EI_yy)

    @property
    def EI_xy(self) -> float:
        """Deprecated name of ``EI_XY``."""
        _renamed("EI_xy", "EI_XY")
        return float(self._EI_xy)

    def contour(self) -> List[Tuple[np.ndarray, np.ndarray]]:
        """(start, end) point pairs (X, Y) of the walls, for plotting."""
        P = self.points
        return [(P[a], P[b]) for a, b in zip(self.start, self.end)]

    def classical_summary(self) -> Dict[str, float]:
        """The classical thin-wall values that the coupled analysis replaced (B)."""
        c = self.classical
        return {"EA": c["EA"], "EI_XX": c["EI_XX"], "EI_YY": c["EI_YY"], "GJ": c["GJ"], "EGamma": c["EGamma"],
                "shear_centre_X": c["shear_centre"][0], "shear_centre_Y": c["shear_centre"][1]}

    def summary(self) -> Dict[str, float]:
        """Headline values (B names: ``EI_XX`` edgewise, ``EI_YY`` flapwise, the shear
        centre's ``X`` and ``Y``)."""
        return {
            "EA": self.EA, "EI_XX": self.EI_XX, "EI_YY": self.EI_YY, "GJ": self.GJ,
            "GJ_walls": self.GJ_walls, "EGamma": self.EGamma, "EGamma_secondary": self.EGamma_secondary,
            "Ip": self.Ip, "S_warping": self.S_warping, "mu": self.benscoter_mu,
            "shear_centre_X": self.shear_centre[0], "shear_centre_Y": self.shear_centre[1],
            "decay_length": self.decay_length, "cells": self.n_cells,
        }

    def hygrothermal(self, load, reference=(0.0, 0.0)):
        """Free beam strains and thermal section forces under a temperature and moisture change.

        Parameters
        ----------
        load : laminate_constitutive_model.HygrothermalState, mapping, anisotropic_section_model.thin_walled.hygrothermal.LinearSectionField or callable
            The change from the stress-free state (so a cure residual is
            ``T_service - T_stress_free``): laminate-constitutive-model's
            ``HygrothermalState`` for every wall; a mapping from wall index or wall
            ``name`` to a state (walls not named have none); a
            ``thin_walled.hygrothermal.LinearSectionField`` with gradients ``(d/dX, d/dY)``
            in B; or ``load(wall_index, (X, Y))``. Each state is uniform or linear through
            the wall, about its laminate mid-plane, along the wall normal ``s x Z``. The
            plies' expansion coefficients are their cards' ``hygrothermal``.
        reference : (X, Y), optional
            Reference point of the strains and forces. Default the origin.

        Returns
        -------
        thin_walled.hygrothermal.HygrothermalBeamLoad
            ``free_strains`` (B, ``axes.STRAINS``) and ``forces = timoshenko_stiffness(reference)
            @ free_strains``, so ``F = K (psi - free_strains)``; its ``response`` gives the
            residual wall and ply stresses (``thin_walled.stress_recovery.SaintVenantRecovery``).
        """
        from anisotropic_section_model.thin_walled.hygrothermal import beam_load, load_to_engine

        names: Dict[str, List[int]] = {}
        for k, w in enumerate(self.walls):
            if w.name:
                names.setdefault(w.name, []).append(k)
        return beam_load(self.analysis.hygrothermal(load_to_engine(load, names)), reference)

    def slopes_to(self, end: "ThinWalledSection", distance: float):
        """How far each point moves sideways per metre from this section to ``end``, ``distance`` further along ``Z``.

        ``{point: (dX/dZ, dY/dZ)}`` in B, for ``SectionStrength.from_thin_walled(slopes=)`` on a tapered beam. ``end``
        has the same points, walls and fixed axes. Two sections either side of the one that is checked give its slopes best.
        Warns where the laminates differ, which the slopes leave out: ``taper_to`` takes them along.
        """
        from anisotropic_section_model.thin_walled import TaperedWalls

        return TaperedWalls._slopes_in_b(self.analysis, end.analysis, distance)

    def taper_to(self, end: "ThinWalledSection", distance: float):
        """``{"slopes": ..., "ply_slopes": ...}``: ``slopes_to`` and how the laminates get thinner or thicker
        (``thin_walled.ply_slopes``), for ``SectionStrength.from_thin_walled(section, **inboard.taper_to(outboard, distance))``."""
        from anisotropic_section_model.thin_walled import TaperedWalls

        return TaperedWalls._taper_in_b(self.analysis, end.analysis, distance)

    def pressure(self, pressures, reference=(0.0, 0.0), fill=None):
        """The section under fluid pressure on its walls: hoop strains, beam strains and the load's resultant.

        Parameters
        ----------
        pressures : float or mapping
            A number is a pressure [Pa] round the outside of the section, pushing inward. A mapping gives the
            pressure on each wall by its index or its ``Wall.name``, positive along the wall's ``normal`` and net
            of both its sides, as a number or as a function of the position ``(X, Y)`` in B.
        reference : (X, Y), optional
            Of the resultant and the beam strains. Default the origin.
        fill : anisotropic_section_model.solid.SolidMaterial or mapping, optional
            Foam in every closed cell, or ``{(X, Y): material}`` with a point inside each filled one. Default: hollow.

        Returns
        -------
        thin_walled.pressure.BeamPressure
            ``resultant`` and ``strain_offset`` in B; its ``response`` gives the walls' strains. Name it in
            ``SectionStrength.from_thin_walled(loads=)`` for ply stresses. Without a closed end's ``end_thrust``.
        """
        if hasattr(pressures, "items"):
            by_wall = {}
            for key, p in pressures.items():
                hits = [k for k, w in enumerate(self.walls) if w.name == key] if isinstance(key, str) else [int(key)]
                if not hits:
                    raise KeyError(f"no wall is named {key!r}")
                for k in hits:
                    if k in by_wall:
                        raise ValueError(f"wall {k} is given two pressures")
                    by_wall[k] = (lambda y, z, p=p: p(z, y)) if callable(p) else p
            pressures = by_wall
        fill = {(y, x): m for (x, y), m in fill.items()} if hasattr(fill, "items") else fill
        return self.analysis.pressure(pressures, fill).beam(reference)

    def __repr__(self) -> str:
        return (f"ThinWalledSection({len(self._points)} points, {len(self.walls)} walls, {self.n_cells} cells, "
                f"GJ={self.GJ:.4g}, EGamma={self.EGamma:.4g})")


def _renamed(old: str, new: str) -> None:
    warnings.warn(f"ThinWalledSection.{old} is the swapped-order name; use {new} (frame B, axes); "
                  f"{old} goes in 1.0", DeprecationWarning, stacklevel=3)

__all__ = ["Wall", "ThinWalledSection", "condensed_wall_stiffness"]
