# anisotropic_section_model/solid/from_geometry.py
"""Conforming 2D section meshes of an implicit-geometry-kernel blade section.

``section_mesh_from_cut`` meshes a ``SectionCut`` (``BladeGeometry.section_at(z)``) with
layered ``Q8`` elements that follow the true wall geometry, one or more element rows
per ply, and no overlaps or ties:

- **Skins** are one closed layered band around the section. The outer face is the
  outer mould line (the skin midline plus half the skin thickness along the outward
  normal) and the plies stack inward from it.
- **Spar caps** sit inside their skin, as the geometry builds them: their rows continue
  inward from the skin's inner face over the stations the cap is bonded to, sharing
  that face's nodes. A cap's ends are free faces normal to the skin.
- **Webs** are straight layered bands between the innermost faces (skin, or cap where
  there is one) of the two skins. Each web ply interface meets the face at a station
  of the skin mesh, so the web's end nodes are the face's nodes: the junction is the
  true geometry, with no overlap and no ties. A cap edge that ends under a web, or
  within one cap thickness of it, is moved to the web's far face, so the web lands on
  one face.
- **Trailing edge**: where the section is thinner than two skins, the skin columns are
  shortened to reach the camber line from each side, so the material there is the
  solid wedge the two skins fill. The two sides share nodes at the tip only, so where the
  skins touch ahead of it no shear flow crosses between them, and a warning says so (D6 SM-038).

The section is placed like the thin-walled one (``thin_walled.from_geometry``):
coordinates ``(y, z) = (x, y)`` of the blade frame, measured from the pitch-axis point.
Laminates are bound as ``thin_walled.from_geometry.laminate_lookup`` binds them (exact
label or a callable ``laminates(wall)``), plies listed from the inside of the
section out on skins and caps and from the leading-edge face to the trailing-edge face
on webs. Each element gets its ply's material, the ply angle ``theta`` and the wall
angle ``alpha`` of its wall direction ``e_s`` (with ``x cross e_s`` along the stacking
direction), so the 2D section and the thin-walled one see the same laminates.

Each element is also tagged with its laminate ply, and every ply gets a node velocity
(``SectionMesh.velocities``), so ``solid.layup_sensitivity`` gives ply-angle and
ply-thickness derivatives of a blade cut. The mid-lines of the geometry stay put, as in
the thin-walled model: a skin stays centred on the skin mid-line, a cap stacks inward
from the skin, a web stays centred on its mid-line and its feet slide along the face.
"""

from __future__ import annotations

import warnings
from typing import Any, Dict, List, Mapping, Optional, Tuple

import numpy as np

from anisotropic_section_model.solid.material import AnySolidMaterial, SolidMaterial, material_from_card
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.thin_walled.from_geometry import laminate_lookup
from anisotropic_section_model.thin_walled.laminate import material_lookup

__all__ = ["section_mesh_from_cut", "write_section_mesh_2d"]


# ----------------------------------------------------------------------------- loop geometry
class _Loop:
    """A closed polyline (the skin midline) with arc length, positions and outward normals."""

    def __init__(self, pts: np.ndarray):
        self.P = np.asarray(pts, float)
        seg = np.diff(np.vstack([self.P, self.P[:1]]), axis=0)
        self.seg_len = np.linalg.norm(seg, axis=1)
        self.s = np.concatenate([[0.0], np.cumsum(self.seg_len)])
        self.length = float(self.s[-1])
        x, y = self.P[:, 0], self.P[:, 1]
        area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)
        self.ccw = area > 0.0

    def at(self, s: float) -> np.ndarray:
        s = float(s) % self.length
        k = int(np.clip(np.searchsorted(self.s, s, side="right") - 1, 0, len(self.P) - 1))
        f = (s - self.s[k]) / self.seg_len[k]
        return (1 - f) * self.P[k] + f * self.P[(k + 1) % len(self.P)]

    def tangent(self, s: float, h: float) -> np.ndarray:
        d = self.at(s + h) - self.at(s - h)
        return d / np.linalg.norm(d)

    def outward(self, s: float, h: float) -> np.ndarray:
        t = self.tangent(s, h)
        left = np.array([-t[1], t[0]])
        return -left if self.ccw else left

    def project(self, p: np.ndarray) -> float:
        """Arc length of the loop point nearest ``p``."""
        A, B = self.P, np.roll(self.P, -1, axis=0)
        AB = B - A
        f = np.clip(np.einsum("ij,ij->i", p - A, AB) / np.maximum(np.einsum("ij,ij->i", AB, AB), 1e-300), 0, 1)
        Q = A + f[:, None] * AB
        k = int(np.argmin(np.linalg.norm(Q - p, axis=1)))
        return float(self.s[k] + f[k] * self.seg_len[k])


def _chain(walls, tol):
    """Skin walls as one closed loop of points (the first point not repeated)."""
    left = [w.xy.copy() for w in walls]
    loop = left.pop(0)
    while left:
        for k, p in enumerate(left):
            if np.linalg.norm(p[0] - loop[-1]) <= tol:
                loop = np.vstack([loop, p[1:]])
                break
            if np.linalg.norm(p[-1] - loop[-1]) <= tol:
                loop = np.vstack([loop, p[::-1][1:]])
                break
        else:
            raise ValueError("the skin walls do not form one closed loop")
        left.pop(k)
    if np.linalg.norm(loop[-1] - loop[0]) > tol:
        raise ValueError("the skin walls do not close")
    loop = loop[:-1]
    keep = np.r_[True, np.linalg.norm(np.diff(loop, axis=0), axis=1) > tol]
    return loop[keep]


def _ray_gap(origin, direction, outer: np.ndarray, skip: float, ccw: bool) -> float:
    """Distance along ``direction`` from ``origin`` (on the polygon ``outer``) to its far side.

    Only edges the ray leaves the polygon through count (their outward normal faces
    the ray), so the edges next to ``origin`` are never hit.
    """
    A, B = outer, np.roll(outer, -1, axis=0)
    d = np.asarray(direction, float)
    best = np.inf
    for a, b in zip(A, B):
        e = b - a
        n_out = np.array([e[1], -e[0]]) if ccw else np.array([-e[1], e[0]])
        if n_out @ d <= 0.0:
            continue
        M = np.array([[d[0], -e[0]], [d[1], -e[1]]])
        det = np.linalg.det(M)
        if abs(det) < 1e-14:
            continue
        lam, mu = np.linalg.solve(M, a - origin)
        if lam > skip and -1e-12 <= mu <= 1 + 1e-12:
            best = min(best, lam)
    return best


def _bisector(before: np.ndarray, corner: np.ndarray, after: np.ndarray, ccw: bool) -> np.ndarray:
    """Outward bisector at ``corner`` of the chords ``before -> corner`` and ``corner -> after``
    of a loop (counter-clockwise if ``ccw``): the mitre of the chords' outward normals, or,
    where the chords fold back onto each other (a cusp), the direction out of the cusp."""
    u0 = (corner - before) / np.linalg.norm(corner - before)
    u1 = (after - corner) / np.linalg.norm(after - corner)

    def outward(u):
        left = np.array([-u[1], u[0]])
        return -left if ccw else left

    b = outward(u0) + outward(u1)
    if np.linalg.norm(b) <= 1e-12:
        b = u0 - u1
    return b / np.linalg.norm(b)


def _medial_depth(origin, direction, outer: np.ndarray, gap: float, ccw: bool) -> float:
    """Distance along ``direction`` from ``origin`` to the medial axis of ``outer``.

    The point where the distance to the far side (edges whose outward normal faces the
    ray) equals the distance travelled; between 0 and ``gap``, found by bisection.
    """
    A, B = outer, np.roll(outer, -1, axis=0)
    E = B - A
    n_out = np.column_stack([E[:, 1], -E[:, 0]]) if ccw else np.column_stack([-E[:, 1], E[:, 0]])
    far = (n_out @ np.asarray(direction, float)) > 0.0
    A, E = A[far], E[far]
    L2 = np.maximum(np.einsum("ij,ij->i", E, E), 1e-300)

    def f(t):
        X = origin + t * direction
        u = np.clip(np.einsum("ij,ij->i", X - A, E) / L2, 0.0, 1.0)
        return float(np.min(np.linalg.norm(A + u[:, None] * E - X, axis=1))) - t

    lo, hi = 0.0, float(gap)
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0.0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _skins_touch(loop: "_Loop", thickness: float) -> bool:
    """Whether the skins' inner faces meet ahead of the trailing edge, where ``loop`` starts.

    They do where the mid-line of the other skin is less than one thickness away along the
    normal. Looked for within four thicknesses of the edge, on both sides, whatever the mesh.
    """
    for s in thickness * np.arange(1.0, 4.25, 0.5):
        for at in (s, loop.length - s):
            n_out = loop.outward(at, 0.05 * thickness)
            if _ray_gap(loop.at(at), -n_out, loop.P, skip=1e-3 * thickness, ccw=loop.ccw) < thickness:
                return True
    return False


# ----------------------------------------------------------------------------- the mesher
#: how far a cap edge ends beyond the foot of a web it reaches under, as a fraction of the cap's thickness
_CAP_MARGIN = 0.02


def section_mesh_from_cut(
    cut,
    laminates: Mapping[str, Any],
    library: Optional[Mapping[int, Any]] = None,
    element_size: Optional[float] = None,
    rows_per_ply: int = 1,
    thickness_tol: float = 0.01,
    origin: str = "pitch_axis",
    materials: Optional[Mapping[object, SolidMaterial]] = None,
    section_id: Optional[int] = None,
    velocities: bool = True,
) -> SectionMesh:
    """Layered ``Q8`` mesh of an implicit-geometry-kernel ``SectionCut``.

    .. deprecated:: 0.22.0
       Removed once the geometry kernel's mesher handles the sections this one does, not
       before 0.26.0; ASM then builds no section geometry of its own. Mesh the cut with the
       kernel (``implicit_geometry_kernel.mesh.section_solid_mesh``, with
       ``split=solid.from_kernel.kernel_layer_split(cut, laminates)``) and bind it with
       ``SectionMesh.from_kernel``. The two differ: the kernel's mesh is on the regions
       that tile the section, and a ply that thickens keeps the outer mould line there
       and the skin's mid-line here.

    Parameters
    ----------
    cut : SectionCut
    laminates, library :
        Laminate binding, as for ``thin_walled_from_cut``.
    element_size : float, optional
        Element length along the walls (default 1 % of the chord).
    rows_per_ply : int
        Element rows through each ply.
    thickness_tol : float
        Allowed relative difference between a skin or cap laminate and its wall.
    origin : {"pitch_axis", "blade"}
    materials : mapping MaterialCard -> SolidMaterial, optional
        3D materials for ply materials (default ``SolidMaterial.from_ply``).
    section_id : int, optional
    velocities : bool
        Fill ``SectionMesh.velocities`` (default). They make ``section_mesh_2d.txt`` several
        times larger (one row per moving node and ply); off, the mesh gives ply-angle
        derivatives only.

    Returns
    -------
    SectionMesh
        With ``labels`` (the geometry label of each element's wall), ``laminates``
        (``{laminate_id: WallLaminate}``: a ``library`` laminate keeps its id, any other gets
        the next free one), ``plies`` (each element's ``(laminate_id, ply)``, plies counted
        in the laminate's own order), ``velocities`` (``d nodes / d t`` of every ply, for
        ply-thickness sensitivities; see ``_thickness_velocities``) and an empty
        ``tie_points`` (the mesh conforms, so it has no ties).
    """
    warnings.warn("solid.from_geometry.section_mesh_from_cut is deprecated and will be removed once the "
                  "geometry kernel's mesher handles the sections this one does, not before 0.26.0: mesh the cut "
                  "with implicit_geometry_kernel.mesh.section_solid_mesh (split=solid.from_kernel."
                  "kernel_layer_split(cut, laminates)) and bind it with SectionMesh.from_kernel",
                  DeprecationWarning, stacklevel=2)
    return _section_mesh_from_cut(cut, laminates, library, element_size, rows_per_ply, thickness_tol, origin,
                                  materials, section_id, velocities)


def _section_mesh_from_cut(
    cut,
    laminates: Mapping[str, Any],
    library: Optional[Mapping[int, Any]] = None,
    element_size: Optional[float] = None,
    rows_per_ply: int = 1,
    thickness_tol: float = 0.01,
    origin: str = "pitch_axis",
    materials: Optional[Mapping[object, SolidMaterial]] = None,
    section_id: Optional[int] = None,
    velocities: bool = True,
) -> SectionMesh:
    """``section_mesh_from_cut`` without its deprecation warning (the package's own callers)."""
    if origin not in ("pitch_axis", "blade"):
        raise ValueError(f"origin must be 'pitch_axis' or 'blade', got {origin!r}")
    if rows_per_ply < 1:
        raise ValueError("rows_per_ply must be at least 1")
    h = float(element_size) if element_size else 0.01 * float(cut.chord)
    o = np.zeros(2) if origin == "blade" else np.asarray(cut.offset, float)
    skins, caps, webs = cut.walls_of("skin"), cut.walls_of("cap"), cut.walls_of("web")
    if not skins:
        raise ValueError("the cut has no skin")
    scale = max(1.0, float(np.abs(np.vstack([w.xy for w in cut.walls])).max()))
    tol = 1e-7 * scale

    # laminate ids for the ply tags: a library laminate keeps its id, any other laminate
    # object gets the next free id, in the order the walls first use it
    lam_ids: Dict[int, int] = {id(v): int(k) for k, v in (library or {}).items()}
    lam_by_id: Dict[int, object] = {}
    next_id = [max((int(k) for k in (library or {})), default=0) + 1]

    def lam_of(wall):
        lam = laminate_lookup(wall, laminates, library)
        if wall.kind != "web" and abs(lam.thickness - wall.thickness) > thickness_tol * wall.thickness:
            raise ValueError(f"wall '{wall.label}' is {wall.thickness * 1e3:.4g} mm thick in the geometry but its "
                             f"laminate is {lam.thickness * 1e3:.4g} mm (thickness_tol {thickness_tol:g})")
        if id(lam) not in lam_ids:
            lam_ids[id(lam)] = next_id[0]
            next_id[0] += 1
        lam_by_id[lam_ids[id(lam)]] = lam
        return lam

    # skin loop, started at the trailing edge (the point farthest along the chord)
    pts = _chain(skins, tol)
    t = np.radians(cut.twist)
    chord_dir = np.array([np.cos(t), -np.sin(t)])
    start = int(np.argmax(pts @ chord_dir))
    loop = _Loop(np.roll(pts, -start, axis=0))
    hn = 0.25 * h                                            # stencil for tangents
    skin_lam = {w.label: lam_of(w) for w in skins}
    # one skin laminate per point of the loop: the label of the skin wall each loop point lies on
    labels_by_s = []
    for w in skins:
        s_pts = np.array([loop.project(p) for p in w.xy])
        lo, hi = s_pts.min(), s_pts.max()
        if hi - lo > 0.5 * loop.length:                       # wraps through s = 0
            labels_by_s.append((w.label, hi, lo + loop.length))
        else:
            labels_by_s.append((w.label, lo, hi))

    def skin_label(s):
        s = s % loop.length
        for label, lo, hi in labels_by_s:
            if lo - 1e-9 <= s <= hi + 1e-9 or lo - 1e-9 <= s + loop.length <= hi + 1e-9:
                return label
        return labels_by_s[int(np.argmin([min(abs(s - lo), abs(s - hi)) for _, lo, hi in labels_by_s]))][0]

    t_skin = {lb: lam.thickness for lb, lam in skin_lam.items()}
    if len({round(v, 12) for v in t_skin.values()}) != 1:
        raise ValueError("section_mesh_from_cut needs one skin thickness around the section")
    ts = next(iter(t_skin.values()))
    if _skins_touch(loop, ts):
        warnings.warn("ASM's own section mesher leaves the two skins apart where they touch ahead of the trailing edge "
                      "(issue 565): the section is too soft in torsion and flapwise shear, its shear centre is too far "
                      "forward, and a finer mesh is worse. Mesh the cut with implicit_geometry_kernel.mesh."
                      "section_solid_mesh (split=solid.from_kernel.kernel_layer_split(cut, laminates)) and bind it with "
                      "SectionMesh.from_kernel", UserWarning, stacklevel=3)

    # caps: the arc of the loop they are bonded to
    cap_ranges = []                                           # (label, s0, s1, laminate)
    for c in caps:
        lam = lam_of(c)
        ss_list: List[float] = []
        for host_label, (_, ih) in c.bonds.items():
            host = next(w for w in skins if w.label == host_label)
            ss_list += [loop.project(host.xy[i]) for i in ih]
        if not ss_list:
            ss_list = [loop.project(p) for p in c.xy]
        ss = np.array(ss_list)
        if ss.max() - ss.min() > 0.5 * loop.length:
            raise ValueError(f"cap '{c.label}' crosses the trailing edge")
        cap_ranges.append([c.label, float(ss.min()), float(ss.max()), lam])

    def cap_at(s):
        for cr in cap_ranges:
            if cr[1] - 1e-12 <= s <= cr[2] + 1e-12:
                return cr
        return None

    def inner_face(s, with_caps=True):
        cr = cap_at(s % loop.length) if with_caps else None
        depth = ts / 2 + (cr[3].thickness if cr is not None else 0.0)
        return loop.at(s) - depth * loop.outward(s, hn)

    # webs: straight bands; each ply interface meets the innermost face of each skin
    web_info = []
    for w in webs:
        lam = lam_of(w)
        a, b = w.xy[0], w.xy[-1]
        d = (b - a) / np.linalg.norm(b - a)
        m = np.array([-d[1], d[0]])
        if m @ chord_dir < 0:                                 # stacking normal towards the TE
            a, b, d, m = b, a, -d, -m
        q = -0.5 * lam.thickness + np.concatenate([[0.0], np.cumsum([p.thickness for p in lam.plies])])
        q_list: List[float] = []
        for k in range(len(lam.plies)):
            q_list += list(np.linspace(q[k], q[k + 1], rows_per_ply + 1)[:-1])
        q_rows = np.array(q_list + [q[-1]])
        web_info.append(dict(wall=w, lam=lam, a=a, b=b, d=d, m=m, q=q_rows, sa=loop.project(a), sb=loop.project(b)))

    def foot(wi, end, with_caps):
        """Loop arc lengths where each web row line meets the face at ``end``."""
        s0 = wi["sa"] if end == 0 else wi["sb"]
        out = []
        for qk in (wi["q"] if True else ()):
            g = lambda s: float((inner_face(s, with_caps) - wi["a"]) @ wi["m"] - qk)
            span = 3 * (wi["lam"].thickness + ts) + 2 * h
            lo, hi = s0 - span, s0 + span
            xs = np.linspace(lo, hi, 61)
            gs = np.array([g(x) for x in xs])
            k = [i for i in range(60) if gs[i] == 0 or gs[i] * gs[i + 1] < 0]
            if not k:
                raise ValueError(f"web '{wi['wall'].label}' does not meet its skin")
            i = min(k, key=lambda i: abs(xs[i] - s0))
            x0, x1 = xs[i], xs[i + 1]
            for _ in range(60):
                xm = 0.5 * (x0 + x1)
                if g(x0) * g(xm) <= 0:
                    x1 = xm
                else:
                    x0 = xm
            out.append(0.5 * (x0 + x1))
        return np.array(out)

    # move cap edges that end under (or just beside) a web to the web's far face
    moved_edges = set()                                       # (cap, 1 or 2): edges that follow a web
    for wi in web_info:
        for end in (0, 1):
            f = foot(wi, end, with_caps=False)
            lo, hi = f.min(), f.max()
            for cr in cap_ranges:
                tc = cr[3].thickness
                for k, edge in ((1, cr[1]), (2, cr[2])):
                    if lo - tc - 2 * ts <= edge <= hi + tc + 2 * ts:
                        centre = 0.5 * (cr[1] + cr[2])
                        if centre > hi:
                            cr[k] = lo
                            moved_edges.add((id(cr), k))
                        elif centre < lo:
                            cr[k] = hi
                            moved_edges.add((id(cr), k))
    # a cap that reaches under a web must cover its whole foot, and end at least a fiftieth of
    # its own thickness beyond it: push the edge out until it does. An edge that lands closer
    # leaves a column of elements a few micrometres wide through the skin and cap, whose
    # round-off spoils a tapered section's 6 x 6 (SM-020)
    pushed = {}                                               # (cap, 1 or 2): that margin's rate per cap thickness
    for wi in web_info:
        for end in (0, 1):
            for cr in cap_ranges:
                centre = 0.5 * (cr[1] + cr[2])
                for _ in range(200):
                    f = foot(wi, end, with_caps=True)
                    lo, hi = f.min(), f.max()
                    if not (cr[1] <= hi + 1e-9 and cr[2] >= lo - 1e-9):
                        break                                 # this cap is not under this web
                    step = _CAP_MARGIN * cr[3].thickness
                    if centre > hi and cr[1] > lo - 0.999 * step:
                        cr[1] = lo - step
                        moved_edges.add((id(cr), 1))
                        pushed[id(cr), 1] = -_CAP_MARGIN
                    elif centre < lo and cr[2] < hi + 0.999 * step:
                        cr[2] = hi + step
                        moved_edges.add((id(cr), 2))
                        pushed[id(cr), 2] = _CAP_MARGIN
                    else:
                        break
    for wi in web_info:
        wi["feet"] = [foot(wi, 0, True), foot(wi, 1, True)]
        for f in wi["feet"]:
            if np.any(np.diff(f) * np.sign(f[-1] - f[0]) <= 0):
                raise ValueError(f"web '{wi['wall'].label}' meets a step in the inner face (cap edge under the web)")

    # loop stations: fixed ones (TE, cap edges, web feet) and fill between them
    fixed_list: List[float] = [0.0]
    no_fill = []
    for cr in cap_ranges:
        fixed_list += [cr[1], cr[2]]
    for wi in web_info:
        for f in wi["feet"]:
            fs = np.sort(f)
            fixed_list += list(fs)
            no_fill += [(fs[i], fs[i + 1]) for i in range(len(fs) - 1)]
    fixed = np.sort(np.mod(fixed_list, loop.length))
    merged = [fixed[0]]
    for x in fixed[1:]:
        if x - merged[-1] > 1e-6 * h:
            merged.append(x)
    if loop.length - merged[-1] <= 1e-6 * h:
        merged.pop()
    fixed = np.append(merged, loop.length)
    station_list = [fixed[0]]
    for a_, b_ in zip(fixed[:-1], fixed[1:]):
        if any(abs(a_ - x) < 1e-9 and abs(b_ - y) < 1e-9 for x, y in no_fill):
            station_list.append(b_)
            continue
        n = max(1, int(np.ceil((b_ - a_) / h - 1e-9)))
        station_list += list(np.linspace(a_, b_, n + 1)[1:])
    stations = np.array(station_list[:-1])                        # the loop closes on station 0
    M = len(stations)

    def half_station(I):
        """Arc length of loop half-index ``I`` (even: station, odd: mid-point)."""
        I %= 2 * M
        if I % 2 == 0:
            return stations[I // 2]
        a_, b_ = stations[I // 2], stations[(I // 2 + 1) % M]
        if b_ < a_:
            b_ += loop.length
        return 0.5 * (a_ + b_)

    # the column direction at each half-station: the loop's outward normal, except at the
    # trailing-edge station. That station sits on the loop's corner, where the tangent
    # stencil straddles the corner and, at a blunt trailing edge shorter than the stencil,
    # tilts its normal towards one surface by up to about 45 degrees, past the chord of the
    # skin element on that side: the column there then runs back along the element and the
    # element inverts (#188). The trailing-edge column takes the bisector of the two skin
    # elements that meet there (the mitre of their chords' outward normals), which lies
    # inside the wedge they enclose.
    te_ray = _bisector(loop.at(stations[-1]), loop.at(stations[0]), loop.at(stations[1 % M]), loop.ccw)

    def ray(I):
        if I % (2 * M) == 0:
            return te_ray
        return loop.outward(half_station(I), hn)

    # trailing-edge shortening: available depth from the OML towards the other side
    outer_poly = np.array([loop.at(s) + 0.5 * ts * loop.outward(s, hn) for s in np.linspace(0, loop.length, 4 * M, endpoint=False)])

    def depth_scale(I):
        s = half_station(I)
        n_out = ray(I)
        O = loop.at(s) + 0.5 * ts * n_out
        gap = _ray_gap(O, -n_out, outer_poly, skip=1e-3 * ts, ccw=loop.ccw)
        if gap >= 2.0 * ts:
            return 1.0
        # where the skins close on each other, each side fills up to the medial axis (the
        # points equidistant from both outer faces), so the two sides never cross
        return min(1.0, _medial_depth(O, -n_out, outer_poly, gap, loop.ccw) / ts)

    # nodes
    pos: List[np.ndarray] = []
    index: Dict[tuple, int] = {}
    # how each node was placed, for the thickness velocities: ("skin", I, s, scale, d),
    # ("cap", I, s, cap range, position in the cap stack) or ("web", u, end node, end node)
    meta: Dict[int, tuple] = {}

    def node(key, p):
        if key not in index:
            index[key] = len(pos)
            pos.append(np.asarray(p, float) - o)
        return index[key]

    elements, kinds, mids, thetas, alphas, labels, plies = [], [], [], [], [], [], []
    station_of: List[Optional[int]] = []                      # wall station of each element
    mat_ids: Dict[int, int] = {}
    mats: Dict[int, AnySolidMaterial] = {}

    def material_id(ply):
        key = id(ply.material)
        if key not in mat_ids:
            mat_ids[key] = len(mat_ids) + 1
            mats[mat_ids[key]] = material_lookup(materials, ply.material) or material_from_card(ply.material)
        return mat_ids[key]

    def rows_of(lam):
        """Row bounds (relative, 0 = first ply's outer... see callers) and the ply of each row."""
        b = np.concatenate([[0.0], np.cumsum([p.thickness for p in lam.plies])])
        r, ply = [], []
        for k in range(len(lam.plies)):
            r += list(np.linspace(b[k], b[k + 1], rows_per_ply + 1)[:-1])
            ply += [k] * rows_per_ply
        return np.array(r + [b[-1]]), ply

    # skin rows: depth measured inward from the OML; skin plies are listed inside first,
    # so the outermost row is the last ply
    def add_q8(c, mid_, label, ply, e_s, tag, station):
        X = np.array([pos[i] for i in c[:4]])
        area = 0.5 * np.sum(X[:, 0] * np.roll(X[:, 1], -1) - np.roll(X[:, 0], -1) * X[:, 1])
        if area < 0:
            c = [c[0], c[3], c[2], c[1], c[7], c[6], c[5], c[4]]
        elements.append(np.array(c))
        kinds.append("Q8")
        mids.append(mid_)
        thetas.append(float(ply.angle))
        alphas.append(float(np.degrees(np.arctan2(e_s[1], e_s[0]))))
        labels.append(label)
        plies.append(tag)
        station_of.append(station)

    # skin rows: one set of interface depths (from the OML) for the whole skin, the union
    # of every skin laminate's, so neighbouring skin laminates share their nodes
    depths = set()
    for lam in skin_lam.values():
        rb, _ = rows_of(lam)
        depths.update(np.round(ts - rb, 15))
    depth_skin = np.array(sorted(depths))
    nr = len(depth_skin) - 1
    scale_cache: Dict[int, float] = {}

    def skin_node(I, J):
        I %= 2 * M
        key = ("skin", I, J)
        if key in index:
            return index[key]
        s = half_station(I)
        if I not in scale_cache:
            # no deeper than the neighbouring half-stations: at a sharp trailing edge the
            # tip's own ray runs along the chord and sees no closure
            scale_cache[I] = min(depth_scale(I + k) for k in (-1, 0, 1))
        d = depth_skin[J // 2] if J % 2 == 0 else 0.5 * (depth_skin[J // 2] + depth_skin[J // 2 + 1])
        n_out = ray(I)
        k = node(key, loop.at(s) + (0.5 * ts - scale_cache[I] * d) * n_out)
        meta[k] = ("skin", I, s, scale_cache[I], d)
        return k

    def ply_at_depth(lam, d):
        """Index of the ply of ``lam`` (plies inside first) at depth ``d`` from the outer face."""
        b = np.concatenate([[0.0], np.cumsum([p.thickness for p in lam.plies])])
        return int(np.clip(np.searchsorted(b, lam.thickness - d) - 1, 0, len(lam.plies) - 1))

    skin_elem_label: List[str] = []

    for i in range(M):
        I0, I1 = 2 * i, 2 * i + 2
        s_mid = half_station(2 * i + 1)
        label = skin_label(s_mid)
        skin_elem_label.append(label)
        lam = skin_lam[label]
        n_out = loop.outward(s_mid, hn)
        e_s = np.array([n_out[1], -n_out[0]])                 # x cross e_s = n_out
        for j in range(nr):
            J0, J1 = 2 * j, 2 * j + 2
            c = [skin_node(I0, J0), skin_node(I1, J0), skin_node(I1, J1), skin_node(I0, J1),
                 skin_node(I0 + 1, J0), skin_node(I1, J0 + 1), skin_node(I0 + 1, J1), skin_node(I0, J0 + 1)]
            k = ply_at_depth(lam, 0.5 * (depth_skin[j] + depth_skin[j + 1]))
            ply = lam.lcm_plies[k]
            add_q8(c, material_id(ply), label, ply, e_s, (lam_ids[id(lam)], k), i)
        # cap rows below the skin
        cr = cap_at(s_mid)
        if cr is not None and cr[1] - 1e-9 <= stations[i] and half_station(I1) <= cr[2] + 1e-9:
            clam = cr[3]
            cb, cply = rows_of(clam)
            depth_cap = ts + (clam.thickness - cb)[::-1]          # outer (skin-side) first
            cply_from_outer = cply[::-1]

            def cap_node(I, J):
                if J == 0:
                    return skin_node(I, 2 * nr)
                s = half_station(I)
                d = depth_cap[J // 2] if J % 2 == 0 else 0.5 * (depth_cap[J // 2] + depth_cap[J // 2 + 1])
                n_out = ray(I)
                k = node(("cap", I % (2 * M), J), loop.at(s) + (0.5 * ts - d) * n_out)
                meta[k] = ("cap", I % (2 * M), s, cr, clam.thickness - (d - ts))
                return k

            for j in range(len(cb) - 1):
                J0, J1 = 2 * j, 2 * j + 2
                c = [cap_node(I0, J0), cap_node(I1, J0), cap_node(I1, J1), cap_node(I0, J1),
                     cap_node(I0 + 1, J0), cap_node(I1, J0 + 1), cap_node(I0 + 1, J1), cap_node(I0, J0 + 1)]
                n_out = loop.outward(s_mid, hn)
                ply = clam.lcm_plies[cply_from_outer[j]]
                add_q8(c, material_id(ply), cr[0], ply, np.array([n_out[1], -n_out[0]]),
                       (lam_ids[id(clam)], int(cply_from_outer[j])), i)

    # the innermost-face node at loop half-index I
    def face_node(I):
        s = half_station(I)
        cr = cap_at(s % loop.length)
        if cr is not None and ("cap", I % (2 * M), 2 * (len(rows_of(cr[3])[0]) - 1)) in index:
            return index[("cap", I % (2 * M), 2 * (len(rows_of(cr[3])[0]) - 1))]
        key = ("skin", I % (2 * M), 2 * nr)
        if key not in index:
            raise ValueError("internal: a web foot is not on a skin node")
        return index[key]

    def station_index(s):
        k = int(np.argmin(np.abs(((stations - s + 0.5 * loop.length) % loop.length) - 0.5 * loop.length)))
        if abs(((stations[k] - s + 0.5 * loop.length) % loop.length) - 0.5 * loop.length) > 1e-7 * loop.length:
            raise ValueError("internal: web foot is not a station")
        return k

    # a cap edge carried to a web's far face follows that face's foot (the nearest end row)
    edge_links = []                                           # (edge station, foot station, cap laminate id, margin rate)
    for cr in cap_ranges:
        for k in (1, 2):
            if (id(cr), k) not in moved_edges:
                continue
            best = None
            for wi in web_info:
                for f in wi["feet"]:
                    x = float(f.min() if k == 1 else f.max())
                    dist = abs(((cr[k] - x + 0.5 * loop.length) % loop.length) - 0.5 * loop.length)
                    if best is None or dist < best[0]:
                        best = (dist, x)
            if best is not None:
                edge_links.append((station_index(cr[k]), station_index(best[1]), lam_ids[id(cr[3])],
                                   pushed.get((id(cr), k), 0.0)))

    web_station0 = M                                          # web columns after the skin's M
    for wn, wi in enumerate(web_info):
        lam = wi["lam"]
        feet = [[station_index(s) for s in f] for f in wi["feet"]]
        wi["foot_stations"] = feet
        nq = len(wi["q"]) - 1
        ends = []
        for f in feet:
            col = []
            for k in range(nq + 1):
                col.append(face_node(2 * f[k]))
                if k < nq:
                    if abs(f[k + 1] - f[k]) != 1 and not (min(f[k], f[k + 1]) == 0 and max(f[k], f[k + 1]) == M - 1):
                        raise ValueError("internal: web rows are not adjacent stations")
                    I_mid = (2 * f[k] + 1) if (f[k + 1] - f[k]) % M == 1 else (2 * f[k + 1] + 1)
                    col.append(face_node(I_mid))
            ends.append(col)
        bot, top = ends
        Lw = float(np.linalg.norm(pos[top[0]] - pos[bot[0]]))
        n_al = max(1, int(np.ceil(Lw / h)))
        _, wply = rows_of(lam)

        def web_node(i2, j2):
            if i2 == 0:
                return bot[j2]
            if i2 == 2 * n_al:
                return top[j2]
            u = i2 / (2 * n_al)
            k = node(("web", wn, i2, j2), (1 - u) * (pos[bot[j2]] + o) + u * (pos[top[j2]] + o))
            meta[k] = ("web", u, bot[j2], top[j2])
            return k

        e_s = np.array([wi["m"][1], -wi["m"][0]])
        for i in range(n_al):
            for j in range(nq):
                I0, I1, J0, J1 = 2 * i, 2 * i + 2, 2 * j, 2 * j + 2
                c = [web_node(I0, J0), web_node(I1, J0), web_node(I1, J1), web_node(I0, J1),
                     web_node(I0 + 1, J0), web_node(I1, J0 + 1), web_node(I0 + 1, J1), web_node(I0, J0 + 1)]
                ply = lam.lcm_plies[wply[j]]
                add_q8(c, material_id(ply), wi["wall"].label, ply, e_s, (lam_ids[id(lam)], int(wply[j])),
                       web_station0 + i)
        web_station0 += n_al

    node_velocities = None if not velocities else _thickness_velocities(
        len(pos), meta, lam_by_id, lam_ids, skin_lam, skin_elem_label, web_info, stations, loop, hn, ts, h,
        face_node, edge_links, ray)
    mesh = SectionMesh(np.array(pos), elements, kinds, mids, thetas, alphas, mats, section_id,
                       plies=plies, velocities=node_velocities, tie_points=[], stations=station_of)
    # extra attributes of cut meshes only, not SectionMesh fields
    mesh.labels = labels  # type: ignore[attr-defined]
    mesh.laminates = dict(sorted(lam_by_id.items()))  # type: ignore[attr-defined]
    return mesh


# ----------------------------------------------------------------------------- thickness velocities
def _ply_rate(lam, p: float) -> np.ndarray:
    """``d p / d t_j`` for the point ``p`` of a stack measured from its first (inner) face.

    A point at fraction ``f`` through ply ``k`` keeps that fraction: the plies before it
    push it by their whole thickness change and its own ply by ``f`` of its change.
    """
    t = np.array([q.thickness for q in lam.plies])
    b = np.concatenate([[0.0], np.cumsum(t)])
    k = int(np.clip(np.searchsorted(b, p, side="right") - 1, 0, len(t) - 1))
    out = np.zeros(len(t))
    out[:k] = 1.0
    out[k] = float(np.clip((p - b[k]) / t[k], 0.0, 1.0))
    return out


def _thickness_velocities(n_nodes, meta, lam_by_id, lam_ids, skin_lam, skin_elem_label, web_info, stations,
                          loop, hn, ts, h, face_node, edge_links, ray) -> Dict[Tuple[int, int], np.ndarray]:
    """``d nodes / d t`` of every ply of every laminate of a cut mesh (``SectionMesh.velocities``).

    The geometry's mid-lines stay put, as in the thin-walled model of the same cut: the skin
    stack stays centred on the skin mid-line (its outer face moves out by half the change
    and its inner face in by half), a cap stacks inward from the skin's inner face, and a
    web stays centred on its mid-line. Each node keeps its fraction through its ply. Where
    the trailing-edge wedge shortens the skin columns, the shortening factor is held. A
    station where a web ply interface meets the inner face slides along the face, so the
    interface still lands on it; its column slides with it, and the mid-side nodes beside
    it by half as much. A cap edge the mesher carried to a web's far face slides with that
    face's foot, less or plus its margin beyond it (``_CAP_MARGIN`` of the cap's thickness).
    A column on a station between two skin laminates moves with their mean, and web nodes
    with the interpolation of their end nodes.
    """
    keys = [(lid, j) for lid in sorted(lam_by_id) for j in range(len(lam_by_id[lid].plies))]
    col = {key: i for i, key in enumerate(keys)}
    P, M = len(keys), len(stations)
    V = np.zeros((n_nodes, P, 2))

    def owners(I):
        i = I // 2
        return [skin_elem_label[i % M]] if I % 2 else [skin_elem_label[(i - 1) % M], skin_elem_label[i % M]]

    def skin_rate(I, dr_of_p, p):
        """Normal-offset rate of a column node, spread over the column's skin laminates."""
        out = np.zeros(P)
        labs = owners(I)
        for lab in labs:
            lam = skin_lam[lab]
            lid = lam_ids[id(lam)]
            dr = dr_of_p(_ply_rate(lam, p))
            for j in range(len(lam.plies)):
                out[col[(lid, j)]] += dr[j] / len(labs)
        return out

    offset: Dict[int, float] = {}
    for k, m in meta.items():
        if m[0] == "skin":
            _, I, s, scale, d = m
            rate = skin_rate(I, lambda dp: 0.5 - scale * (1.0 - dp), ts - d)
            offset[k] = 0.5 * ts - scale * d
        elif m[0] == "cap":
            _, I, s, cr, pc = m
            clam = cr[3]
            rate = skin_rate(I, lambda dp: np.full(dp.shape, -0.5), 0.0)
            lid = lam_ids[id(clam)]
            dpc = _ply_rate(clam, pc)
            for j in range(len(clam.plies)):
                rate[col[(lid, j)]] += dpc[j] - 1.0
            offset[k] = 0.5 * ts - (ts + clam.thickness - pc)
        else:
            continue
        V[k] += rate[:, None] * ray(I)[None, :]

    eps = 1e-4 * h

    def dpos_ds(s, r):
        a = loop.at(s + eps) + r * loop.outward(s + eps, hn)
        b = loop.at(s - eps) + r * loop.outward(s - eps, hn)
        return (a - b) / (2.0 * eps)

    # web feet: the station slides along the face so that m . (face - a) - q stays zero
    sigma: Dict[int, np.ndarray] = {}
    for wi in web_info:
        lam, m = wi["lam"], wi["m"]
        lid = lam_ids[id(lam)]
        for f in wi["foot_stations"]:
            for kq, st in enumerate(f):
                face = face_node(2 * st)
                dg_ds = float(dpos_ds(stations[st], offset[face]) @ m)
                dq = np.zeros(P)
                dp = _ply_rate(lam, wi["q"][kq] + 0.5 * lam.thickness)
                for j in range(len(lam.plies)):
                    dq[col[(lid, j)]] += dp[j] - 0.5
                sigma[st] = sigma.get(st, np.zeros(P)) - (V[face] @ m - dq) / dg_ds
    for edge, foot, lid, margin in edge_links:
        if edge != foot and foot in sigma:
            sigma[edge] = sigma[foot].copy()
            for j in range(len(lam_by_id[lid].plies)):        # the margin grows with the cap
                sigma[edge][col[(lid, j)]] += margin
    if sigma:
        for k, m in meta.items():
            if m[0] == "web":
                continue
            I, s = m[1], m[2]
            i = I // 2
            sig = sigma.get(i) if I % 2 == 0 else \
                0.5 * (sigma.get(i, np.zeros(P)) + sigma.get((i + 1) % M, np.zeros(P))) \
                if (i in sigma or (i + 1) % M in sigma) else None
            if sig is not None:
                V[k] += sig[:, None] * dpos_ds(s, offset[k])[None, :]
    for k, m in meta.items():
        if m[0] == "web":
            _, u, bot, top = m
            V[k] = (1.0 - u) * V[bot] + u * V[top]
    return {key: V[:, i, :].copy() for i, key in enumerate(keys)}


# ----------------------------------------------------------------------------- writer
def write_section_mesh_2d(path: str, meshes: Mapping[int, SectionMesh]) -> None:
    """Write ``section_mesh_2d.txt`` for ``{section_id: SectionMesh}``, with its materials.

    Material ids are renumbered across sections (one ``[Solid_Material]`` row per
    distinct material object). Junction ties (``SectionMesh.ties``) go to a
    ``[Section_Tie]`` block, ply tags (``SectionMesh.plies``) to a ``[Section_Element_Ply]`` block,
    and, when the mesh has them, node velocities (``SectionMesh.velocities``) and tie points
    (``SectionMesh.tie_points``) to ``[Section_Node_Velocity]`` and ``[Section_Tie_Point]``
    blocks, so ply-thickness sensitivities survive the file (``solid.mesh.parse_section_mesh_2d``).
    Wall stations (``SectionMesh.stations``) go to a ``[Section_Element_Station]`` block.
    """
    mat_rows: Dict[int, Tuple[int, SolidMaterial]] = {}
    lines_n, lines_e = ["[Section_Node]", "[section_id] [node_id] [y] [z]"], \
        ["[Section_Element]", "[section_id] [element_id] [type] [nodes...] [material_id] [theta] [alpha]"]
    lines_t = ["[Section_Tie]", "[section_id] [node_id] [master_id] [coefficient]"]
    lines_p = ["[Section_Element_Ply]", "[section_id] [element_id] [laminate_id] [ply]"]
    lines_v = ["[Section_Node_Velocity]", "[section_id] [node_id] [laminate_id] [ply] [dy] [dz]"]
    lines_tp = ["[Section_Tie_Point]", "[section_id] [node_id] [element_id] [xi] [eta]"]
    lines_s = ["[Section_Element_Station]", "[section_id] [element_id] [station]"]
    for sid, mesh in meshes.items():
        if mesh.tilt is not None and any(mesh.tilt):
            raise ValueError(f"section {sid}: section_mesh_2d.txt has no column for a ply's tilt "
                             "(SectionMesh.tilt); solve the mesh directly")
        general = sorted(m for m, mat in mesh.materials.items() if not isinstance(mat, SolidMaterial))
        if general:
            raise ValueError(f"section {sid}: materials {general} are general anisotropic (GeneralSolidMaterial), "
                             "and section_mesh_2d.txt's [Solid_Material] block holds orthotropic constants only")
        velocities = getattr(mesh, "velocities", None)
        if velocities is not None:
            n_before = len(lines_v)
            for (lid, ply), V in sorted(velocities.items()):
                for k in np.flatnonzero(np.any(np.asarray(V) != 0.0, axis=1)):
                    lines_v.append(f"{sid} {k + 1} {int(lid)} {int(ply) + 1} {float(V[k, 0])!r} {float(V[k, 1])!r}")
            if len(lines_v) == n_before:          # velocities, all zero: one row keeps them
                (lid, ply) = next(iter(sorted(velocities)), (1, 0))
                lines_v.append(f"{sid} 1 {int(lid)} {int(ply) + 1} 0.0 0.0")
        for n, e, xi, eta in getattr(mesh, "tie_points", None) or ():
            lines_tp.append(f"{sid} {int(n) + 1} {int(e) + 1} {float(xi)!r} {float(eta)!r}")
        for eid, t in enumerate(getattr(mesh, "plies", None) or (), start=1):
            if t is not None:
                lines_p.append(f"{sid} {eid} {int(t[0])} {int(t[1]) + 1}")
        for eid, st in enumerate(getattr(mesh, "stations", None) or (), start=1):
            if st is not None:
                lines_s.append(f"{sid} {eid} {int(st)}")
        for nid, (y, z) in enumerate(mesh.nodes, start=1):
            lines_n.append(f"{sid} {nid} {float(y)!r} {float(z)!r}")
        for n, row in sorted((getattr(mesh, "ties", None) or {}).items()):
            lines_t += [f"{sid} {int(n) + 1} {int(m) + 1} {float(c)!r}" for m, c in row]
        for e, (conn, kind, m, th, al) in enumerate(zip(mesh.elements, mesh.kinds, mesh.material_ids, mesh.theta,
                                                       mesh.alpha), start=1):
            mat = mesh.materials[m]
            assert isinstance(mat, SolidMaterial)         # refused above otherwise
            key = id(mat)
            if key not in mat_rows:
                mat_rows[key] = (len(mat_rows) + 1, mat)
            gid = mat_rows[key][0]
            lines_e.append(f"{sid} {e} {kind} " + " ".join(str(int(n) + 1) for n in conn) + f" {gid} {float(th)!r} {float(al)!r}")
    lines_m = ["[Solid_Material]", "[material_id] [E1] [E2] [E3] [G12] [G13] [G23] [nu12] [nu13] [nu23] [rho]"]
    for gid, mat in sorted(mat_rows.values(), key=lambda r: r[0]):
        vals = (mat.E1, mat.E2, mat.E3, mat.G12, mat.G13, mat.G23, mat.nu12, mat.nu13, mat.nu23, mat.rho)
        lines_m.append(f"{gid} " + " ".join(repr(float(v)) for v in vals))
    with open(path, "w", encoding="utf-8") as fh:
        blocks = lines_m + [""] + lines_n + [""] + lines_e
        if len(lines_t) > 2:
            blocks += [""] + lines_t
        if len(lines_p) > 2:
            blocks += [""] + lines_p
        if len(lines_v) > 2:
            blocks += [""] + lines_v
        if len(lines_tp) > 2:
            blocks += [""] + lines_tp
        if len(lines_s) > 2:
            blocks += [""] + lines_s
        fh.write("\n".join(blocks) + "\n")
