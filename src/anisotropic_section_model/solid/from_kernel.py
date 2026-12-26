# anisotropic_section_model/solid/from_kernel.py
"""Section meshes read from the geometry kernel's own solid mesh.

The geometry kernel meshes a section's material itself
(``implicit_geometry_kernel.mesh.section_solid_mesh``): layered ``Q8`` and ``T6``
elements on the regions that tile the section, every layer interface a mesh line, each
element tagged with the key of the layer it is in, its sub-layer and its wall
directions. ``SectionMesh.from_kernel`` binds that mesh to laminates; it builds no geometry of
its own. The kernel is read by duck typing,
so this module imports nothing of it.

Two steps, because the kernel places layers in metres and knows no plies:

1. ``kernel_layer_split(cut, laminates)`` gives ``{layer key: ply thicknesses}`` for the
   kernel's ``split`` argument, so each ply of a wall's laminate becomes a sub-layer of
   that wall's layer, with its interfaces on mesh lines.
2. ``SectionMesh.from_kernel(mesh, laminates)`` gives each element the material and
   angle of the ply its sub-layer is.

Conventions, the same as ``solid.from_geometry``: plies are listed from the inside of
the section out on skins and caps and along the web's stacking direction on webs (from
the leading-edge face to the trailing-edge face), which is the kernel's sub-layer
order; ``alpha`` is the angle of the wall direction ``e_s`` in the section plane, with
``x cross e_s`` along the stacking direction; coordinates are ``(y, z) = (x, y)`` of
the kernel's plane less ``origin``.
"""

from __future__ import annotations

import inspect
from types import SimpleNamespace
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np

from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_from_card
from anisotropic_section_model.thin_walled.from_geometry import laminate_lookup
from anisotropic_section_model.thin_walled.laminate import material_lookup

__all__ = ["kernel_layer_split", "kernel_mesh_fields", "kernel_thickness_velocities"]


def _kind_of(key: str) -> str:
    """The wall kind a kernel layer key names (``skin``, ``cap``, ``web`` or the key itself)."""
    head = key.split(":")[0]
    for kind, mark in (("web", "shear_web"), ("cap", "spar_cap"), ("skin", "skin")):
        if head.startswith(mark):
            return kind
    return head


def kernel_layer_split(cut, laminates: Any, library: Optional[Mapping[int, Any]] = None,
                       thickness_tol: float = 0.01) -> Dict[str, List[float]]:
    """``{layer key: ply thicknesses}`` for ``section_solid_mesh(cut, split=...)``.

    Parameters
    ----------
    cut : SectionCut
        The kernel's cut (``BladeGeometry.section_at(z)``); its walls' labels are the
        kernel's layer keys.
    laminates, library :
        Laminate binding, as for ``thin_walled_from_cut``: exact wall labels or a callable
        ``laminates(wall)``, giving a ``WallLaminate`` or an id in ``library``.
    thickness_tol : float
        Allowed relative difference between a laminate and its wall's thickness. The
        kernel splits a layer in the plies' proportions, so a laminate of another
        thickness would be scaled without notice.

    Returns
    -------
    dict
        Each wall's ply thicknesses in the kernel's sub-layer order (the laminate's own:
        inside first on skins and caps, leading-edge face first on webs).

    Raises
    ------
    ValueError
        A laminate's thickness differs from its wall's by more than ``thickness_tol``.
    """
    out: Dict[str, List[float]] = {}
    for wall in cut.walls:
        lam = laminate_lookup(wall, laminates, library)
        if abs(lam.thickness - wall.thickness) > thickness_tol * wall.thickness:
            raise ValueError(f"wall '{wall.label}' is {wall.thickness * 1e3:.4g} mm thick in the geometry but its "
                             f"laminate is {lam.thickness * 1e3:.4g} mm (thickness_tol {thickness_tol:g})")
        out[str(wall.label)] = [float(p.thickness) for p in lam.lcm_plies]
    return out


def _stations(mesh, wall: np.ndarray, region: List[str], region_kind: List[str],
              nodes: np.ndarray) -> Optional[List[Optional[int]]]:
    """The wall station of each element: one id per column of elements across the wall.

    Read from the kernel's node names (``node_ident``), which name a node by its column
    and its depth, never from coordinates: two elements are one station when their corner
    nodes stand on the same columns. ``None`` when the mesh carries no node names.
    """
    ident = getattr(mesh, "node_ident", ())
    if len(ident) != nodes.shape[0]:
        return None
    ids: Dict[Any, int] = {}
    out: List[Optional[int]] = []
    for e, conn in enumerate(mesh.elements):
        if not wall[e]:
            out.append(None)
            continue
        corners = [int(i) for i in conn[: 4 if str(mesh.kinds[e]).startswith("Q") else 3]]
        names = [ident[i] for i in corners]
        key: Any
        if region_kind[e] == "web":
            own = [(i, x) for i, x in zip(corners, names) if x is not None and x[0] == "web"]
            columns = frozenset(x[3] for _, x in own)
            if len(columns) == 1 and len(own) < len(corners):
                # an end element: its other corners are the skin's nodes; the two ends of a
                # web with one column of its own differ by the side the skin is on
                at = np.mean([nodes[i] for i, _ in own], axis=0)
                side = float((nodes[corners].mean(axis=0) - at) @ np.asarray(mesh.tangent[e], float))
                key = ("web", region[e], columns, side > 0.0)
            else:
                key = ("web", region[e], columns)
        else:
            key = ("loop", frozenset(x[1] for x in names if x is not None and x[0] == "loop"))
        out.append(ids.setdefault(key, len(ids)))
    return out


def kernel_thickness_velocities(mesh, laminate_ids: Mapping[str, int], n_sub: Mapping[str, int]
                                ) -> Optional[Dict[Tuple[int, int], np.ndarray]]:
    """``d nodes / d t`` of every ply of every laminate of a kernel mesh
    (``SectionMesh.velocities``), from the kernel's own ``thickness_velocities``.

    The convention is the kernel's: a skin or a cap keeps its outer mould line and a ply
    that thickens pushes the plies inside it inward; a web grows about its mid-line. (A
    mesh from ``section_mesh_from_cut`` keeps the wall's mid-line instead, so the two
    meshes' thickness derivatives differ.) A laminate bound to several layer keys moves
    with all of them: its plies' velocities are the sums over those keys.

    Parameters
    ----------
    mesh : SectionSolidMesh
        The kernel's mesh.
    laminate_ids : mapping
        ``{layer key: laminate_id}``.
    n_sub : mapping
        ``{layer key: number of sub-layers}`` (the laminate's plies).

    Returns
    -------
    dict or None
        ``{(laminate_id, ply): (N, 2) array}``; ``None`` when the mesh has no
        ``thickness_velocities`` or no node records, or when a layer has several plies
        and the kernel is older than the one that gives velocities per sub-layer (0.9.16).
    """
    fn = getattr(mesh, "thickness_velocities", None)
    if fn is None or len(getattr(mesh, "node_run", ())) != len(mesh.nodes):
        return None
    per_sub = "sublayer" in inspect.signature(fn).parameters
    if not per_sub and any(n > 1 for n in n_sub.values()):
        return None
    out: Dict[Tuple[int, int], np.ndarray] = {}
    for key in sorted(laminate_ids):
        for j in range(n_sub[key]):
            V = np.asarray(fn(key, sublayer=j) if per_sub else fn(key), float)[:, :2]
            at = (int(laminate_ids[key]), j)
            out[at] = out[at] + V if at in out else V
    return out


def kernel_mesh_fields(
    mesh,
    laminates: Any,
    library: Optional[Mapping[int, Any]] = None,
    materials: Optional[Mapping[object, SolidMaterial]] = None,
    fill: Optional[Any] = None,
    origin: Sequence[float] = (0.0, 0.0),
) -> Dict[str, Any]:
    """The fields of a ``SectionMesh`` on the geometry kernel's solid section mesh
    (``SectionMesh.from_kernel`` builds the mesh from them).

    Parameters
    ----------
    mesh : SectionSolidMesh
        The kernel's mesh (``section_solid_mesh(cut, order=2, split=kernel_layer_split(cut,
        laminates))``). Read by its attributes ``nodes``, ``elements``, ``kinds``,
        ``region``, ``region_kind``, ``layer``, ``sublayer`` and ``tangent``.
    laminates, library :
        Laminate binding by layer key (the wall's label): a mapping, or a callable given an
        object with the key as ``label`` and its ``kind``; a ``WallLaminate`` or an id in
        ``library``.
    materials : mapping MaterialCard -> SolidMaterial, optional
        3D materials for ply materials (default ``SolidMaterial.from_ply``).
    fill : SolidMaterial, mapping or callable, optional
        The material of the fill regions (sandwich cores): one material for all, a mapping
        by region name or by region kind, or a callable of the region name. Needed when
        the mesh has fill elements; mesh with ``regions="walls"`` to leave cells hollow.
    origin : (float, float)
        The point of the kernel's plane the section's coordinates are measured from
        (``cut.offset`` for the pitch-axis point).

    Returns
    -------
    dict
        ``nodes``, ``elements``, ``kinds``, ``material_ids``, ``theta``, ``alpha``,
        ``materials``, ``plies`` (each wall element's ``(laminate_id, ply)``; ``None`` on a fill
        element), ``labels`` (each element's layer key, or its
        region on a fill element), ``regions`` (each element's kernel region) and
        ``laminates`` (``{laminate_id: WallLaminate}``) and ``stations`` (each wall element's
        column across the wall, from the kernel's node names; ``None`` on a fill element).
        ``velocities`` (``{(laminate_id, ply): d nodes / d t}``, see
        ``kernel_thickness_velocities``) is ``None`` when the kernel mesh cannot give them.

    Raises
    ------
    ValueError
        A linear triangle (ASM has no ``T3``: mesh with ``order=2``), a layer whose
        sub-layers do not match its laminate's plies (the mesh was not built with
        ``kernel_layer_split``), or a fill element with no ``fill`` material.
    KeyError
        A layer with no laminate.
    """
    nodes = np.asarray(mesh.nodes, float)[:, :2] - np.asarray(origin, float)
    n_el = len(mesh.elements)
    kinds = [str(k) for k in mesh.kinds]
    if "T3" in kinds:
        raise ValueError("SectionMesh.from_kernel: the mesh has linear triangles (T3), which the section "
                         "solver does not have; build the kernel mesh with order=2")
    layer = [str(x) for x in mesh.layer]
    region = [str(x) for x in mesh.region]
    region_kind = [str(x) for x in mesh.region_kind]
    sub = np.asarray(mesh.sublayer, int)
    tangent = np.asarray(mesh.tangent, float)
    wall = np.all(np.isfinite(tangent), axis=1)

    # the sub-layers each layer was split into
    n_sub: Dict[str, int] = {}
    for e in range(n_el):
        if wall[e]:
            n_sub[layer[e]] = max(n_sub.get(layer[e], 0), int(sub[e]) + 1)

    lam_ids: Dict[int, int] = {id(v): int(k) for k, v in (library or {}).items()}
    lam_by_id: Dict[int, Any] = {}
    next_id = max((int(k) for k in (library or {})), default=0) + 1
    lam_of: Dict[str, Any] = {}
    for key in sorted(n_sub):
        lam = laminate_lookup(SimpleNamespace(label=key, kind=_kind_of(key)), laminates, library)
        n_plies = len(lam.lcm_plies)
        if n_sub[key] != n_plies:
            raise ValueError(f"layer '{key}' has {n_sub[key]} sub-layer(s) in the mesh but its laminate has {n_plies} "
                             "plies; build the kernel mesh with split=kernel_layer_split(cut, laminates)")
        if id(lam) not in lam_ids:
            lam_ids[id(lam)] = next_id
            next_id += 1
        lam_by_id[lam_ids[id(lam)]] = lam
        lam_of[key] = lam

    mat_ids: Dict[int, int] = {}
    mats: Dict[int, AnySolidMaterial] = {}

    def material_id(obj: Any, solid: Optional[AnySolidMaterial] = None) -> int:
        if id(obj) not in mat_ids:
            mat_ids[id(obj)] = len(mat_ids) + 1
            mats[mat_ids[id(obj)]] = solid if solid is not None else (
                material_lookup(materials, obj) or material_from_card(obj))
        return mat_ids[id(obj)]

    def fill_material(name: str, kind: str) -> AnySolidMaterial:
        if fill is None:
            raise ValueError(f"the mesh has fill elements (region '{name}') and no fill material was given; pass "
                             "fill=, or build the kernel mesh with regions='walls'")
        if callable(fill):
            return fill(name)
        if isinstance(fill, Mapping):
            for key in (name, kind):
                if key in fill:
                    return fill[key]
            raise KeyError(f"no fill material for region '{name}' (tried '{name}', '{kind}')")
        return fill

    elements, mids, thetas, alphas, labels = [], [], [], [], []
    plies: List[Optional[Tuple[int, int]]] = []
    for e in range(n_el):
        conn = np.asarray(mesh.elements[e], int)
        if wall[e]:
            lam = lam_of[layer[e]]
            ply = lam.lcm_plies[int(sub[e])]
            mids.append(material_id(ply.material))
            thetas.append(float(ply.angle))
            alphas.append(float(np.degrees(np.arctan2(tangent[e, 1], tangent[e, 0]))))
            labels.append(layer[e])
            plies.append((lam_ids[id(lam)], int(sub[e])))
        else:
            solid = fill_material(region[e], region_kind[e])
            mids.append(material_id(solid, solid))
            thetas.append(0.0)
            alphas.append(0.0)
            labels.append(region[e])
            plies.append(None)
        elements.append(conn)

    return {"nodes": nodes, "elements": elements, "stations": _stations(mesh, wall, region, region_kind, nodes),
            "velocities": kernel_thickness_velocities(mesh, {k: lam_ids[id(v)] for k, v in lam_of.items()}, n_sub),
             "kinds": kinds, "material_ids": mids, "theta": thetas,
            "alpha": alphas, "materials": mats, "plies": plies, "labels": labels, "regions": region,
            "laminates": dict(sorted(lam_by_id.items()))}
