# anisotropic_section_model/thin_walled/trailing_edge_bond.py
"""The trailing-edge bond wall of a medial trailing edge, and its laminate rule.

From implicit-geometry-kernel 0.9.15 a blade's trailing edge is ``"medial"`` by
default (kernel decision 0030). Where the two skins' stacks meet ahead of the
trailing-edge point, the kernel's shell graph (``cut.shell_graph()``) carries a branch
of kind ``"trailing_edge_bond"``: a wall on the section's mid-line from the ring's
trailing-edge vertex aft to the trailing-edge point (or to where the section is two
plies thin), with the section's thickness ``h`` at each of its points. The cut's
mid-surface (``cut.mid_surface()``) stops at that vertex, so without the bond a
thin-walled section leaves the material behind it out.

The laminate rule (ASM issue 360) is **both skin stacks pressed into h**: the bond's
laminate is the pressure side's stack and the suction side's stack, every ply kept
with its material and angle and its thickness scaled by ``h / (T_s + T_p)``, so the
plies fill the bond in the proportion they have on the skins. These are the layers
the kernel gives the bond in its shell graph and its solid section mesh, whose exact
solid decision 0030 takes as the trailing edge's reference. It is the default; a
caller can leave the bond out (``trailing_edge_bond="omit"``, the behaviour before
this rule).

Orientation. A wall's plies stack along ``e_n = x cross e_s`` (the module docstring of
``thin_walled.from_geometry``). The bond runs aft, so its ``e_n`` points to one side of
the section. The skin whose own outward ``e_n`` points the same way keeps its plies in
order on that face (inside first, outer ply on the face). The other skin's frame is the
bond's turned half a turn about the beam axis (``e_s`` and ``e_n`` both reversed), so
its plies are listed in reverse and each angle changes sign (an angle is measured from
the beam axis toward ``e_s``). Its plies come first, bottom ply on its own face.

The same rule holds ahead of the bond. Between the point where the two stacks meet
and the ring's trailing-edge vertex, each skin's stack would reach past the section's
mid-line into the other's, and a thin-walled wall of full thickness there counts that
material twice. The kernel gives each trailing-edge skin run its available depth (from
the outer mould line to the mid-line, ``ShellRun.available_depth_m``), and a segment
whose depth is less than its stack's thickness ``T`` has its stack pressed into it in
the same way: every ply scaled by ``d / T``, its outer face kept on the outer mould
line (the laminate's offset grows by ``(T - d) / 2``). The two pressed stacks then meet
on the mid-line, and the bond continues it aft, so the section's material is counted
once, as in the kernel's solid regions.

A caller's own bond (``bond_laminate=``) takes the place of the two pressed stacks in the
bond's walls, for an adhesive joint or an insert, for example. Its plies are listed along
the bond's ``e_n``: the pressure side's face first, the suction side's last, each angle
measured from the beam axis toward the trailing edge. The bond's thickness ``h`` changes
along it, so a laminate is scaled to each segment's ``h`` (every ply by the same factor),
and a callable ``bond_laminate(h)`` gives each segment a laminate of its own, which must be
``h`` thick: two plies of fixed thickness with adhesive filling the rest, for example. The
skins ahead of the bond stay pressed into their depth.

Each bond segment, between two of the branch's points, is one wall at the mean of its
two points' thicknesses. The bond lies on the mid-line, so its laminate is centred
(no offset).

The kernel is read by duck typing; this module imports nothing of it.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, replace
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from laminate_constitutive_model import Laminate, Ply

from anisotropic_section_model.thin_walled.skin_contact import Edge, TouchingSkins, blunt_edges, sharp_edges
from anisotropic_section_model.thin_walled.thin_walled_geometry import MidlineWall

__all__ = ["BOND_KIND", "TRAILING_EDGE_BOND_RULES", "BondSegment", "MedialTrailingEdge", "medial_trailing_edge",
           "own_bond_laminate", "pressed_bond_laminate", "pressed_skin_laminate"]

#: kind of the kernel's trailing-edge bond branch on a shell graph
BOND_KIND = "trailing_edge_bond"

#: values of ``trailing_edge_bond=``: press both skin stacks into the bond's thickness,
#: or leave the bond out
TRAILING_EDGE_BOND_RULES = ("pressed", "omit")


@dataclass(frozen=True)
class BondSegment:
    """One wall of a trailing-edge bond.

    Attributes
    ----------
    start, end : int
        Indices of its two points in the section's point list (the mid-surface's
        points, then the bond's own points appended after them).
    laminate : laminate_constitutive_model.Laminate
        Both skin stacks pressed into ``thickness`` (``pressed_bond_laminate``), or the
        caller's own (``own_bond_laminate``).
    thickness : float
        The bond's thickness on this segment [m], the mean of its ends'.
    name : str
        ``"trailing_edge_bond"``, or ``"trailing_edge_bond_<i>"`` for a second bond.
    shear_correction : float, optional
        That of the caller's own ``WallLaminate``; ``None`` for any other laminate.
    """

    start: int
    end: int
    laminate: Laminate
    thickness: float
    name: str
    shear_correction: Optional[float] = None


def _lcm_plies(laminate: Any) -> List[Ply]:
    """The laminate-constitutive-model plies of a ``Laminate`` or a ``WallLaminate``."""
    plies = getattr(laminate, "lcm_plies", None)
    if plies is None:
        plies = laminate.plies
    return list(plies)


def pressed_bond_laminate(top: Any, bottom: Any, thickness: float, name: str = BOND_KIND) -> Laminate:
    """Both skin stacks pressed into a bond of ``thickness``.

    Parameters
    ----------
    top : laminate_constitutive_model.Laminate or WallLaminate
        The skin on the bond's ``+e_n`` face, plies listed inside first (its own
        order: its outward normal is the bond's ``e_n``).
    bottom : laminate_constitutive_model.Laminate or WallLaminate
        The skin on the bond's ``-e_n`` face, plies listed inside first in its own
        frame, which is the bond's turned half a turn about the beam axis.
    thickness : float
        The bond's thickness ``h`` [m].
    name : str

    Returns
    -------
    laminate_constitutive_model.Laminate
        Bottom ply first: ``bottom``'s plies reversed with their angles negated, then
        ``top``'s plies, each ply's thickness times ``h / (T_top + T_bottom)``. Centred.

    Raises
    ------
    ValueError
        A thickness that is not positive, or two empty stacks.
    """
    h = float(thickness)
    if not (np.isfinite(h) and h > 0.0):
        raise ValueError(f"the bond thickness must be positive, got {thickness!r}")
    upper, lower = _lcm_plies(top), _lcm_plies(bottom)
    total = sum(float(p.thickness) for p in upper + lower)
    if total <= 0.0:
        raise ValueError("the two skin stacks of a trailing-edge bond have no thickness")
    scale = h / total
    plies = [Ply(p.material, float(p.thickness) * scale, -float(p.angle)) for p in reversed(lower)]
    plies += [Ply(p.material, float(p.thickness) * scale, float(p.angle)) for p in upper]
    return Laminate(plies, name)


def own_bond_laminate(bond: Union[Any, Callable[[float], Any]], thickness: float, name: str = BOND_KIND,
                      thickness_tol: Optional[float] = 0.01) -> Laminate:
    """A caller's own laminate for a bond wall of ``thickness``.

    Parameters
    ----------
    bond : laminate_constitutive_model.Laminate, WallLaminate or callable
        Plies along the bond's ``e_n``, from the pressure side's face to the suction side's.
        A laminate is scaled to ``thickness``, every ply by the same factor. A callable
        ``bond(thickness)`` gives a laminate of that thickness, which is taken as it is.
    thickness : float
        The bond's thickness ``h`` on this wall [m].
    name : str
    thickness_tol : float or None
        Allowed relative difference between a callable's laminate and ``thickness``;
        ``None`` skips the check.

    Returns
    -------
    laminate_constitutive_model.Laminate
        Centred on the bond's mid-line.

    Raises
    ------
    TypeError
        ``bond``, or what it returns, is not a laminate.
    ValueError
        A thickness that is not positive, a laminate with an offset (the bond fills the
        section, so its laminate is centred) or without thickness, or a callable's laminate
        that is not ``thickness`` thick.
    """
    h = float(thickness)
    if not (np.isfinite(h) and h > 0.0):
        raise ValueError(f"the bond thickness must be positive, got {thickness!r}")
    return Laminate(_own_plies(bond, h, thickness_tol)[0], name)


def _own_plies(bond: Any, h: float, thickness_tol: Optional[float]) -> Tuple[List[Ply], Optional[float]]:
    """The plies of the caller's bond at thickness ``h``, and its shear correction if it has one."""
    given = not hasattr(bond, "plies") and callable(bond)
    lam = bond(h) if given else bond
    if not hasattr(lam, "plies"):
        raise TypeError(f"the trailing-edge bond needs a Laminate, or a callable that returns one, got {type(lam).__name__}")
    if float(getattr(lam, "offset", 0.0)) != 0.0:
        raise ValueError(f"the trailing-edge bond's laminate has an offset of {float(lam.offset):g} m; it fills the "
                         "section's thickness, so it must be centred")
    plies = _lcm_plies(lam)
    total = sum(float(p.thickness) for p in plies)
    if total <= 0.0:
        raise ValueError("the trailing-edge bond's laminate has no thickness")
    if not given:
        plies = [Ply(p.material, float(p.thickness) * h / total, float(p.angle)) for p in plies]
    elif thickness_tol is not None and abs(total - h) > thickness_tol * h:
        raise ValueError(f"the trailing-edge bond is {h * 1e3:.4g} mm thick here but bond_laminate returned "
                         f"{total * 1e3:.4g} mm (thickness_tol {thickness_tol:g})")
    return plies, getattr(lam, "shear_correction", None)


def _normal(direction: np.ndarray) -> np.ndarray:
    """``e_n = x cross e_s`` in the kernel's plane: ``e_s`` turned a quarter turn anticlockwise."""
    return np.array([-direction[1], direction[0]])


def _bond_branches(cut) -> Sequence[Any]:
    graph_of = getattr(cut, "shell_graph", None)
    if graph_of is None:
        return ()
    return [b for b in getattr(graph_of(), "branches", ()) if getattr(b, "kind", None) == BOND_KIND
            and len(b.points) >= 2]


@dataclass(frozen=True)
class MedialTrailingEdge:
    """What a medial trailing edge changes in a thin-walled section (``medial_trailing_edge``).

    Attributes
    ----------
    points : ndarray (m, 2)
        The mid-surface's points, then the bonds' own points after their first.
    pressed : dict int -> laminate_constitutive_model.Laminate
        Mid-surface segment index to its stack pressed into its available depth, for
        the trailing-edge skin segments that have less depth than their stack.
    bond : list of BondSegment
    touching : anisotropic_section_model.thin_walled.skin_contact.TouchingSkins, optional
        The trailing edges, sharp or blunt, whose skins may touch ahead of them, pinched ones too, in the
        indices of ``points`` and of the walls: the mid-surface's segments, then ``bond``.
    """

    points: np.ndarray
    pressed: Dict[int, Laminate]
    bond: List[BondSegment]
    touching: Optional[TouchingSkins] = None


def pressed_skin_laminate(laminate: Any, depth: float) -> Laminate:
    """A skin stack pressed into ``depth``, its outer face kept where it was.

    Every ply is scaled by ``depth / T``; the offset grows by ``(T - depth) / 2``, so the
    outer face (``+e_n``) stays on the outer mould line. A depth of ``T`` or more gives the
    stack back unchanged (as an LCM ``Laminate``).
    """
    plies = _lcm_plies(laminate)
    T = sum(float(p.thickness) for p in plies)
    offset = float(getattr(laminate, "offset", 0.0))
    name = str(getattr(laminate, "name", "") or "")
    d = float(depth)
    if not (np.isfinite(d) and d > 0.0):
        raise ValueError(f"the available depth must be positive, got {depth!r}")
    if d >= T:
        return Laminate(plies, name, offset=offset)
    scale = d / T
    return Laminate([Ply(p.material, float(p.thickness) * scale, float(p.angle)) for p in plies],
                    f"{name} pressed", offset=offset + 0.5 * (T - d))


def _depths_at_points(cut, P: np.ndarray, tol: float) -> np.ndarray:
    """Available depth at each mid-surface point from the shell graph's loop runs (``inf`` where none)."""
    depth = np.full(len(P), np.inf)
    graph_of = getattr(cut, "shell_graph", None)
    if graph_of is None:
        return depth
    for run in getattr(graph_of(), "loop", ()):
        d = np.asarray(getattr(run, "available_depth_m", ()) or (), float)
        if not len(d) or len(d) != len(run.points):
            continue
        for q, dq in zip(np.asarray(run.points, float)[:, :2], d):
            if not np.isfinite(dq):
                continue
            dist = np.linalg.norm(P - q, axis=1)
            k = int(np.argmin(dist))
            if dist[k] <= tol:
                depth[k] = min(depth[k], float(dq))
    return depth


def medial_trailing_edge(cut, points: np.ndarray, segments: Sequence[Any],
                         stack_of: Callable[[int], Any], rule: str = "pressed",
                         bond_laminate: Any = None, thickness_tol: Optional[float] = 0.01) -> MedialTrailingEdge:
    """The trailing-edge changes of ``cut`` under ``rule``: pressed skins and bond walls.

    Parameters
    ----------
    cut : object
        The kernel's SectionCut; its ``shell_graph()`` gives the bonds (branches of kind
        ``"trailing_edge_bond"``) and the skins' available depths. A cut with no shell
        graph, or a pinched trailing edge, has neither.
    points : ndarray (n, 2)
        The mid-surface's points, in the kernel's plane (``cut.mid_surface().points``).
    segments : sequence
        The mid-surface's segments (``start``, ``end``), in the order the walls are made.
    stack_of : callable
        ``stack_of(k)`` is the laminate of segment ``k`` (any laminate with plies),
        inside first, as the wall would have it with no trailing-edge rule.
    rule : {"pressed", "omit"}
    bond_laminate : laminate_constitutive_model.Laminate, WallLaminate or callable, optional
        The caller's own laminate for the bond's walls, in place of the two pressed stacks
        (``own_bond_laminate``).
    thickness_tol : float or None
        For a callable ``bond_laminate``, as in ``own_bond_laminate``.

    Raises
    ------
    ValueError
        An unknown rule, a ``bond_laminate`` with ``rule="omit"``, or a bond that does not
        start on a mid-surface vertex joined by exactly two segments.

    Warns
    -----
    UserWarning
        ``bond_laminate`` is given and the cut has no bond to put it in.
    """
    bond_rule(rule, bond_laminate)
    out = _medial_trailing_edge(cut, points, segments, stack_of, rule, bond_laminate, thickness_tol)
    if rule != "omit":
        walls = [MidlineWall(k, int(seg.start), int(seg.end), 0) for k, seg in enumerate(segments)]
        at = dict(enumerate(out.points))
        edges: Tuple[Edge, ...] = (*sharp_edges(at, walls), *blunt_edges(at, walls))
        if edges:
            bond = tuple(range(len(walls), len(walls) + len(out.bond)))
            out = replace(out, touching=TouchingSkins(edges, _spare(out, stack_of), bond))
    if bond_laminate is not None and not out.bond:
        warnings.warn(f"the section at z = {float(getattr(cut, 'z', float('nan'))):g} has no trailing-edge bond, so "
                      "bond_laminate is not used", UserWarning, stacklevel=3)
    return out


def _spare(te: MedialTrailingEdge, stack_of: Callable[[int], Any]) -> Dict[int, float]:
    """How much thinner each pressed segment's stack is than it was laid (``skin_contact.TouchingSkins``)."""
    def inner(lam: Any) -> float:
        return 0.5 * sum(float(p.thickness) for p in _lcm_plies(lam)) - float(getattr(lam, "offset", 0.0))

    return {k: inner(stack_of(k)) - inner(lam) for k, lam in te.pressed.items()}


def _medial_trailing_edge(cut, points: np.ndarray, segments: Sequence[Any], stack_of: Callable[[int], Any], rule: str,
                          bond_laminate: Any, thickness_tol: Optional[float]) -> MedialTrailingEdge:
    P = np.asarray(points, float)[:, :2]
    if rule == "omit" or getattr(cut, "shell_graph", None) is None:
        return MedialTrailingEdge(P, {}, [])
    scale = max(float(getattr(cut, "chord", 1.0)), float(np.ptp(P, axis=0).max()), 1.0)
    tol = 1e-6 * scale
    bonds = _bond_branches(cut)
    if not bonds and getattr(cut, "_trailing_edge", "medial") != "medial":
        return MedialTrailingEdge(P, {}, [])

    pressed: Dict[int, Laminate] = {}
    depth = _depths_at_points(cut, P, tol)
    for k, seg in enumerate(segments):
        d = 0.5 * (depth[int(seg.start)] + depth[int(seg.end)])
        if not np.isfinite(d):
            continue
        lam = stack_of(k)
        T = sum(float(p.thickness) for p in _lcm_plies(lam))
        if d < T * (1.0 - 1e-9):
            pressed[k] = pressed_skin_laminate(lam, d)

    out_points = [P]
    n = len(P)
    walls: List[BondSegment] = []
    for b_index, bond in enumerate(bonds):
        B = np.asarray(bond.points, float)[:, :2]
        h = np.asarray(getattr(bond, "node_thickness_m", ()) or (), float)
        if len(h) != len(B):
            h = np.full(len(B), float(bond.thickness))
        dist = np.linalg.norm(P - B[0], axis=1)
        vertex = int(np.argmin(dist))
        if dist[vertex] > tol:
            raise ValueError(f"the trailing-edge bond starts {dist[vertex]:.3g} m from the nearest mid-surface vertex; "
                             "it should start on the ring's trailing-edge vertex")
        sides = [k for k, seg in enumerate(segments) if vertex in (int(seg.start), int(seg.end))]
        if len(sides) != 2:
            raise ValueError(f"the trailing-edge vertex is on {len(sides)} mid-surface segments, not 2")
        e_b = B[1] - B[0]
        e_b = e_b / np.linalg.norm(e_b)
        n_b = _normal(e_b)
        faces: Dict[str, Any] = {}
        for k in sides:
            seg = segments[k]
            e_s = P[int(seg.end)] - P[int(seg.start)]
            faces["top" if float(_normal(e_s) @ n_b) > 0.0 else "bottom"] = stack_of(k)
        if set(faces) != {"top", "bottom"}:
            raise ValueError("the two skins at the trailing-edge vertex face the same side of the bond")
        name = BOND_KIND if b_index == 0 else f"{BOND_KIND}_{b_index}"
        ids = [vertex] + list(range(n, n + len(B) - 1))
        out_points.append(B[1:])
        n += len(B) - 1
        for i in range(len(B) - 1):
            t = 0.5 * float(h[i] + h[i + 1])
            if bond_laminate is None:
                walls.append(BondSegment(ids[i], ids[i + 1],
                                         pressed_bond_laminate(faces["top"], faces["bottom"], t, name), t, name))
            else:
                plies, shear_correction = _own_plies(bond_laminate, t, thickness_tol)
                walls.append(BondSegment(ids[i], ids[i + 1], Laminate(plies, name), t, name, shear_correction))
    return MedialTrailingEdge(np.vstack(out_points), pressed, walls)


def bond_rule(rule: Optional[str], bond_laminate: Any = None) -> str:
    """``rule``, checked; ``None`` is the default, ``"pressed"``. A bond left out has no laminate."""
    rule = "pressed" if rule is None else rule
    if rule not in TRAILING_EDGE_BOND_RULES:
        raise ValueError(f"trailing_edge_bond must be one of {TRAILING_EDGE_BOND_RULES}, got {rule!r}")
    if bond_laminate is not None and rule == "omit":
        raise ValueError("bond_laminate is the laminate of the trailing-edge bond, which trailing_edge_bond='omit' "
                         "leaves out: give one of the two")
    return rule
