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

Where layers end inside a wall (the kernel's ``extents``), a wall has no one laminate.
``laminate_for(keys, thicknesses, z)`` then gives the laminate of each stack of layers the
mesh has, as for ``ThinWalledSection.from_layered_cut``, and takes the place of
``laminates`` in both steps: ``kernel_stack_split(mesh, laminate_for)``, read from the mesh
without a split, and ``SectionMesh.from_kernel(mesh, laminate_for=...)``.

Conventions, the same as ``solid.from_geometry``: plies are listed from the inside of
the section out on skins and caps and along the web's stacking direction on webs (from
the leading-edge face to the trailing-edge face), which is the kernel's sub-layer
order; ``alpha`` is the angle of the wall direction ``e_s`` in the section plane, with
``x cross e_s`` along the stacking direction; coordinates are ``(y, z) = (x, y)`` of
the kernel's plane less ``origin``.
"""

from __future__ import annotations

import inspect
import warnings
from types import SimpleNamespace
from typing import Any, Callable, Dict, List, Mapping, NamedTuple, Optional, Sequence, Tuple

import numpy as np

from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_from_card
from anisotropic_section_model.thin_walled.from_geometry import laminate_lookup
from anisotropic_section_model.thin_walled import WallLaminate, make_ply
from anisotropic_section_model.thin_walled.laminate import material_lookup

__all__ = ["kernel_layer_split", "kernel_mesh_fields", "kernel_stack_split", "kernel_thickness_velocities"]

#: two ply interfaces this close, as a fraction of their layer, are one mesh line
_SAME_LINE = 1e-6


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


class _LayerPlies(NamedTuple):
    """The plies through one layer of one stack, in the kernel's sub-layer order."""

    plies: Tuple[Any, ...]         #: laminate-constitutive-model plies, cut to the layer
    ends: np.ndarray               #: each ply's far end, as a fraction of the layer


def _cut_into_layers(plies: Sequence[Any], thicknesses: Sequence[float], tol: float,
                     cards: Dict[Any, Any]) -> List[_LayerPlies]:
    """The plies of a whole stack shared out to its layers, both innermost first.

    The laminate is taken in proportion to the stack, as the kernel splits a layer. A ply
    interface within ``tol`` of the stack of a layer's face is that face (never past a
    quarter of a layer beside it); a ply that crosses a face otherwise is cut there.
    """
    total = float(sum(thicknesses))
    share = np.asarray(thicknesses, float) / total
    at = np.concatenate([[0.0], np.cumsum([float(p.thickness) for p in plies])])
    at /= at[-1]
    faces = np.concatenate([[0.0], np.cumsum(share)])
    faces[-1] = 1.0
    for i in range(1, len(faces) - 1):
        near = float(at[int(np.argmin(np.abs(at - faces[i])))])
        if abs(near - faces[i]) <= min(max(tol, _SAME_LINE), 0.25 * share[i - 1], 0.25 * share[i]):
            faces[i] = near
    out = []
    for a, b, t in zip(faces[:-1], faces[1:], thicknesses):
        own, ends = [], []
        for p, p0, p1 in zip(plies, at[:-1], at[1:]):
            part = (min(p1, b) - max(p0, a)) / (b - a)
            if part > _SAME_LINE:
                own.append(make_ply(cards.setdefault(p.material, p.material), part * float(t), p.angle))
                ends.append((min(p1, b) - a) / (b - a))
        out.append(_LayerPlies(tuple(own), np.asarray(ends)))
    return out


def _stack_plies(mesh, laminate_for: Callable, thickness_tol: Optional[float]
                 ) -> Tuple[List[List[_LayerPlies]], Dict[str, List[float]]]:
    """The plies of every layer of every stack of ``mesh.wall_stacks``, and the split of each
    layer key that puts every one of their interfaces on a mesh line."""
    stacks = tuple(getattr(mesh, "wall_stacks", ()))
    if not stacks:
        raise ValueError("laminate_for needs the stacks of the kernel mesh's walls; build the mesh with "
                         "section_solid_mesh(cut, extents=...) (an empty list when no layer ends inside a wall)")
    z = float(mesh.z)
    placed = []
    cards: Dict[Any, Any] = {}                 # equal materials are one, whichever stack they came with
    lines: Dict[str, List[float]] = {}
    for stack in stacks:
        keys = tuple(str(k) for k, _ in stack)
        thicknesses = tuple(float(t) for _, t in stack)
        lam = laminate_for(keys, thicknesses, z)
        plies = getattr(lam, "lcm_plies", None) or getattr(lam, "plies", None)
        if not plies:
            raise TypeError(f"laminate_for returned {type(lam).__name__}, not a Laminate, for {keys}")
        total, own = sum(thicknesses), float(sum(p.thickness for p in plies))
        if thickness_tol is not None and abs(own - total) > thickness_tol * total:
            raise ValueError(f"layers {', '.join(map(repr, keys))} are {total * 1e3:.4g} mm thick at z = {z:g} "
                             f"in the geometry but their laminate is {own * 1e3:.4g} mm")
        placed.append(_cut_into_layers(plies, thicknesses, thickness_tol or 0.0, cards))
        for key, layer in zip(keys, placed[-1]):
            lines.setdefault(key, []).extend(float(x) for x in layer.ends[:-1])
    split: Dict[str, List[float]] = {}
    for key, found in lines.items():
        cuts = [0.0]
        for x in sorted(found):
            if x - cuts[-1] > _SAME_LINE:
                cuts.append(x)
        split[key] = [float(v) for v in np.diff([*cuts, 1.0])]
    return placed, split


def _warn_of_fibre_rules(mesh, wall: np.ndarray, layer: Sequence[str]) -> None:
    """Warn when a wall layer of the mesh has a fibre rule (``LayerExtent.fibre``): the mesh
    reports no angles, so its plies have their laminate's instead."""
    ruled = {str(getattr(x, "layer", "") or getattr(x, "name", "")) for x in getattr(mesh, "extents", ())
             if getattr(x, "fibre", None) is not None}
    found = sorted(ruled.intersection(key for key, on in zip(layer, wall) if on))
    if found:
        warnings.warn(f"the fibres of layers {', '.join(map(repr, found))} follow a rule in the geometry, which the "
                      "solid section does not read: their plies have the constant angles of their laminates (SM-030)",
                      UserWarning, stacklevel=4)


def kernel_stack_split(mesh, laminate_for: Callable, thickness_tol: Optional[float] = 0.01
                       ) -> Dict[str, List[float]]:
    """``{layer key: ply shares}`` for ``section_solid_mesh(cut, extents=..., split=...)``,
    when the layers of a wall end part-way along it.

    Parameters
    ----------
    mesh : SectionSolidMesh
        The kernel's mesh of the same cut with the same ``extents`` and element size, and no
        ``split``. Its ``wall_stacks`` say which stacks of layers the walls have.
    laminate_for : callable
        ``laminate_for(keys, thicknesses, z)``: the laminate of a whole stack, from the inside
        out on skins and caps and from the first face on webs, given its layer keys and
        thicknesses in that order. A laminate-constitutive-model ``Laminate`` or a
        ``WallLaminate``; the callable ``ThinWalledSection.from_layered_cut`` takes. Where
        no extent reaches, the keys are the wall's own labels (a capped skin: cap, then skin).
    thickness_tol : float or None
        Allowed relative difference between a laminate and its stack; ``None`` skips the check.
        The laminate is scaled to the stack.

    Returns
    -------
    dict
        Each layer key's sub-layers, as shares of the layer. Where a layer has other plies in
        another stack, its sub-layers carry the interfaces of both.
    """
    return _stack_plies(mesh, laminate_for, thickness_tol)[1]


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
            if not columns:
                # a wedge at a web's end, wholly on the skin's nodes
                key = ("web", region[e], frozenset(x[1] for x in names if x is not None and x[0] == "loop"))
            elif len(columns) == 1 and len(own) < len(corners):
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


class _Bound(NamedTuple):
    """The laminates of a kernel mesh's wall elements."""

    laminates: Dict[int, Any]                 #: ``{laminate_id: WallLaminate}``
    tags: Dict[int, Tuple[int, int]]          #: ``{wall element: (laminate_id, ply)}``
    ids: Optional[Dict[str, int]]             #: ``{layer key: laminate_id}``; None when a key has several


def _bind_keys(layer: List[str], sub: np.ndarray, wall: np.ndarray, n_sub: Dict[str, int], laminates: Any,
               library: Optional[Mapping[int, Any]]) -> _Bound:
    """One laminate for each layer key, the same wherever the layer is."""
    lam_ids: Dict[int, int] = {id(v): int(k) for k, v in (library or {}).items()}
    lam_by_id: Dict[int, Any] = {}
    next_id = max((int(k) for k in (library or {})), default=0) + 1
    ids: Dict[str, int] = {}
    for key in sorted(n_sub):
        lam = laminate_lookup(SimpleNamespace(label=key, kind=_kind_of(key)), laminates, library)
        n_plies = len(lam.lcm_plies)
        if n_sub[key] != n_plies:
            raise ValueError(f"layer '{key}' has {n_sub[key]} sub-layer(s) in the mesh but its laminate has {n_plies} "
                             "plies; build the kernel mesh with split=kernel_layer_split(cut, laminates)")
        if id(lam) not in lam_ids:
            lam_ids[id(lam)] = next_id
            next_id += 1
        ids[key] = lam_ids[id(lam)]
        lam_by_id[ids[key]] = lam
    return _Bound(lam_by_id, {e: (ids[layer[e]], int(sub[e])) for e in range(len(layer)) if wall[e]}, ids)


def _bind_stacks(mesh, wall: np.ndarray, layer: List[str], sub: np.ndarray, n_sub: Dict[str, int],
                 laminate_for: Callable, thickness_tol: Optional[float]) -> _Bound:
    """One laminate for each layer key and each set of plies ``laminate_for`` gives it."""
    placed, split = _stack_plies(mesh, laminate_for, thickness_tol)
    for key in sorted(n_sub):
        if n_sub[key] != len(split[key]):
            raise ValueError(f"layer '{key}' has {n_sub[key]} sub-layer(s) in the mesh but the plies of its stacks need "
                             f"{len(split[key])}; build the kernel mesh with split=kernel_stack_split(mesh, laminate_for)")
    middles = {key: np.cumsum(parts) - 0.5 * np.asarray(parts) for key, parts in split.items()}
    # a layer's plies are the same in two stacks when their materials, angles and shares are
    ids: Dict[Tuple[str, Tuple], int] = {}
    lam_by_id: Dict[int, Any] = {}
    of_layer: List[List[int]] = []
    repeated = False
    for stack, layers in zip(mesh.wall_stacks, placed):
        keys = [str(k) for k, _ in stack]
        repeated = repeated or len(set(keys)) < len(keys)
        of_layer.append([])
        for key, own in zip(keys, layers):
            name = (key, tuple((id(p.material), float(p.angle), round(float(x), 6))
                               for p, x in zip(own.plies, own.ends)))
            if name not in ids:
                ids[name] = len(ids) + 1
                lam_by_id[ids[name]] = WallLaminate(own.plies)
            of_layer[-1].append(ids[name])
    tags: Dict[int, Tuple[int, int]] = {}
    for e in np.flatnonzero(wall):
        s, at = int(mesh.element_stack[e]), int(mesh.stack_position[e])
        keys = [str(k) for k, _ in mesh.wall_stacks[s]]
        if not (0 <= at < len(keys) and keys[at] == layer[e]):
            at = keys.index(layer[e])        # a trailing-edge bond: the position is in the bond's own layers
        ply = int(np.searchsorted(placed[s][at].ends[:-1], middles[layer[e]][int(sub[e])]))
        tags[int(e)] = (of_layer[s][at], ply)
    # the kernel moves a layer in every stack at once, so its plies must be the same in all
    one_each = len({key for key, _ in ids}) == len(ids) and not repeated
    return _Bound(lam_by_id, tags, {key: i for (key, _), i in ids.items()} if one_each else None)


def kernel_mesh_fields(
    mesh,
    laminates: Any = None,
    library: Optional[Mapping[int, Any]] = None,
    materials: Optional[Mapping[object, SolidMaterial]] = None,
    fill: Optional[Any] = None,
    origin: Sequence[float] = (0.0, 0.0),
    laminate_for: Optional[Callable] = None,
    thickness_tol: Optional[float] = 0.01,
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
    laminate_for : callable, optional
        In place of ``laminates``, for a mesh built with ``extents``: the laminate of each
        stack of layers, see ``kernel_stack_split``, whose split the mesh must have. Each
        layer key is then a laminate of its own, with the plies ``laminate_for`` gives it, so
        a ply that runs through several stacks is one ``(laminate_id, ply)``. A layer with
        other plies in another stack has one laminate for each, and the mesh then has no
        ``velocities``.
    thickness_tol : float or None
        With ``laminate_for``: as for ``kernel_stack_split``; use the same value.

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

    Warns
    -----
    UserWarning
        A layer's extent has a fibre rule (``LayerExtent.fibre``). The kernel's solid mesh
        reports no angles, so the layer's plies have the angles of their laminate.
    """
    if (laminates is None) == (laminate_for is None):
        raise TypeError("SectionMesh.from_kernel takes laminates or laminate_for, one of the two")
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

    _warn_of_fibre_rules(mesh, wall, layer)
    if laminate_for is not None:
        bound = _bind_stacks(mesh, wall, layer, sub, n_sub, laminate_for, thickness_tol)
    else:
        bound = _bind_keys(layer, sub, wall, n_sub, laminates, library)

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
            tag = bound.tags[e]
            ply = bound.laminates[tag[0]].lcm_plies[tag[1]]
            mids.append(material_id(ply.material))
            thetas.append(float(ply.angle))
            alphas.append(float(np.degrees(np.arctan2(tangent[e, 1], tangent[e, 0]))))
            labels.append(layer[e])
            plies.append(tag)
        else:
            solid = fill_material(region[e], region_kind[e])
            mids.append(material_id(solid, solid))
            thetas.append(0.0)
            alphas.append(0.0)
            labels.append(region[e])
            plies.append(None)
        elements.append(conn)

    return {"nodes": nodes, "elements": elements, "stations": _stations(mesh, wall, region, region_kind, nodes),
            "velocities": None if bound.ids is None else kernel_thickness_velocities(mesh, bound.ids, n_sub),
            "kinds": kinds, "material_ids": mids, "theta": thetas,
            "alpha": alphas, "materials": mats, "plies": plies, "labels": labels, "regions": region,
            "laminates": dict(sorted(bound.laminates.items()))}
