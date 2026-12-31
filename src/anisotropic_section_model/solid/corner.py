# anisotropic_section_model/solid/corner.py
"""Singular stress fields at corners of a section: free edges, ply ends and material junctions.

Where ply interfaces meet a free surface, or several materials meet at a point, the 3D
stress near the point is singular. In polar coordinates ``(r, phi)`` about the point, the
field is a sum of terms

    u = sum_k K_k r^lambda_k U_k(phi),        sigma = sum_k K_k r^(lambda_k - 1) S_k(phi),

and a term with ``0 < Re lambda < 1`` has unbounded stress. The exponents and shapes depend
only on the sectors' stiffnesses and angles; the intensities ``K_k`` depend on the load.
A finite-element peak at the point grows without bound as the mesh is refined; ``K`` and a
stress averaged over a distance do not (R18).

The local problem is generalised plane deformation: all three displacements depend on
``(y, z)`` only (the beam's own strains are regular there and do not change the exponents).
With ``u = r^lambda U(phi)`` the equilibrium and traction conditions become a quadratic
eigenproblem in ``lambda`` for ``U(phi)``, discretised here with quadratic 1D elements in
the angle (R18 section 3):

    (lambda^2 A + lambda (G - G^T) - K) U = 0,

whose roots come in pairs ``+-lambda``. Faces of the corner that are not shared by two
sectors are traction free; a corner closed all round is periodic.

- ``corner_spectrum(sectors)``: exponents and shapes of a corner given as sectors.
- ``corner_sectors(mesh, node)``: the sectors around a node of a ``SectionMesh``.
- ``corner_field(analysis, node, ...)``: exponents, intensities fitted to the analysis'
  displacements near the node, and the stress averaged over a distance (``CornerField``),
  checked with the ply criteria.

Public API
----------
CornerSector, CornerMode, CornerSpectrum, CornerField, corner_spectrum, corner_sectors, corner_field.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.linalg as sla

from anisotropic_section_model._mode_sign import leading_entry
from anisotropic_section_model.solid.material import material_axes
from anisotropic_section_model.solid.section_analysis import _stress_turn

__all__ = ["CornerSector", "CornerMode", "CornerSpectrum", "CornerField", "corner_spectrum", "corner_sectors",
           "corner_field"]

TWO_PI = 2.0 * np.pi
#: Largest element angle of the 1D discretisation (radians): roots are then good to about
#: 1e-7, so a root is singular only if ``Re lambda`` is below ``1 - _SINGULAR_TOL``.
_MAX_ANGLE = np.pi / 64
_SINGULAR_TOL = 1e-5
#: ``CornerSpectrum.modes`` keeps the roots up to this ``Re lambda`` (all are in ``all_eigenvalues``)
_MODES_UP_TO = 4.0

# Strains [xx, yy, zz, yz, xz, xy] of a field u(y, z) = (u_x, u_y, u_z): eps = DY u_,y + DZ u_,z
_DY = np.zeros((6, 3))
_DZ = np.zeros((6, 3))
_DY[1, 1] = 1.0  # eps_yy = u_y,y
_DY[3, 2] = 1.0  # gamma_yz <- u_z,y
_DY[5, 0] = 1.0  # gamma_xy = u_x,y
_DZ[2, 2] = 1.0  # eps_zz = u_z,z
_DZ[3, 1] = 1.0  # gamma_yz <- u_y,z
_DZ[4, 0] = 1.0  # gamma_xz = u_x,z

# 1D quadratic element on [-1, 1], nodes at -1, 0, 1
_GAUSS = np.polynomial.legendre.leggauss(6)


def _shape1(t: float) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    return (np.array([0.5 * t * (t - 1.0), 1.0 - t * t, 0.5 * t * (t + 1.0)]),
            np.array([t - 0.5, -2.0 * t, t + 0.5]))


def _PQ(phi: float) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """``P = DY cos + DZ sin`` (radial derivative) and ``Q = -DY sin + DZ cos`` (angular)."""
    c, s = np.cos(phi), np.sin(phi)
    return _DY * c + _DZ * s, -_DY * s + _DZ * c


@dataclass(frozen=True)
class CornerSector:
    """One material sector of a corner: angles ``start < end`` (radians, from ``y`` toward
    ``z``), the stiffness ``C`` (6, 6) in section axes (Voigt ``[xx, yy, zz, yz, xz, xy]``)
    and the material axes ``axes`` (3, 3, columns ``e1, e2, e3`` in section axes) for stresses
    in material axes. ``label`` names it (a ``corner_sectors`` sector carries its elements and
    material id)."""

    start: float
    end: float
    C: npt.NDArray[np.float64]
    axes: npt.NDArray[np.float64] = field(default_factory=lambda: np.eye(3))
    label: object = None

    def __post_init__(self) -> None:
        if not self.end > self.start:
            raise ValueError(f"CornerSector needs end > start, got {self.start}, {self.end}")
        if self.end - self.start > TWO_PI + 1e-12:
            raise ValueError("a CornerSector spans at most 2 pi")
        object.__setattr__(self, "C", np.asarray(self.C, dtype=np.float64).reshape(6, 6))
        object.__setattr__(self, "axes", np.asarray(self.axes, dtype=np.float64).reshape(3, 3))

    @classmethod
    def from_material(cls, start: float, end: float, material, theta_deg: float = 0.0, alpha_deg: float = 0.0,
                      tilt_deg: float = 0.0, label: object = None) -> "CornerSector":
        """A sector of a ``SolidMaterial`` or ``GeneralSolidMaterial`` with the ply angles of
        ``SectionMesh`` (``material_axes``)."""
        return cls(start, end, material.stiffness_in_section(theta_deg, alpha_deg, tilt_deg),
                   material_axes(theta_deg, alpha_deg, tilt_deg), label)


@dataclass(frozen=True)
class CornerMode:
    """One root ``lambda`` of the corner with ``Re lambda > 0``.

    The displacement is ``r^lambda U(phi)`` and the stress ``r^(lambda - 1) S(phi)``,
    section axes. The mode is scaled so the largest stress component over all angles is
    ``|S| = 1`` and real positive (``reference``: its component index, Voigt
    ``[xx, yy, zz, yz, xz, xy]``, and angle), so ``K`` is that stress's intensity
    (Pa m^(1 - lambda)). ``singular`` is ``0 < Re lambda < 1``.
    """

    lam: complex
    reference: Tuple[int, float]
    _spectrum: "CornerSpectrum" = field(repr=False, compare=False)
    _vector: npt.NDArray[np.complex128] = field(repr=False, compare=False)

    @property
    def singular(self) -> bool:
        return _SINGULAR_TOL < self.lam.real < 1.0 - _SINGULAR_TOL

    @property
    def exponent(self) -> complex:
        """The stress exponent ``lambda - 1`` (``-delta`` in the free-edge literature)."""
        return self.lam - 1.0

    def displacement(self, phi: npt.ArrayLike) -> npt.NDArray[np.complex128]:
        """``U(phi)`` (n, 3) at angles ``phi`` (radians, inside the corner)."""
        return self._spectrum._interpolate(self._vector, self.lam, np.atleast_1d(phi))[0]

    def stress(self, phi: npt.ArrayLike, sector: Optional[int] = None) -> npt.NDArray[np.complex128]:
        """``S(phi)`` (n, 6), section axes, at angles ``phi``; on a face between two sectors
        ``sector`` picks the side (the sector's index), else the sector that starts there."""
        return self._spectrum._interpolate(self._vector, self.lam, np.atleast_1d(phi), sector)[1]


class CornerSpectrum:
    """Exponents and shapes of a corner (``corner_spectrum``).

    ``modes``: the roots with ``0 < Re lambda <= 4`` (one of each complex pair), ascending, each a
    ``CornerMode``; ``all_eigenvalues``: every root of the discretised corner, both signs."""

    def __init__(self, sectors: Sequence[CornerSector], per_sector: int = 4, closed: Optional[bool] = None,
                 origin: Tuple[float, float] = (0.0, 0.0)):
        secs = sorted(sectors, key=lambda s: s.start)
        if not secs:
            raise ValueError("a corner needs at least one sector")
        tol = 1e-9
        for a, b in zip(secs, secs[1:]):
            if b.start < a.end - tol:
                raise ValueError("corner sectors overlap")
            if b.start > a.end + tol:
                raise ValueError("corner sectors leave a gap inside the corner: give one contiguous run "
                                 "(rotate the angles so the free faces are its ends)")
        span = secs[-1].end - secs[0].start
        if span > TWO_PI + 1e-7:
            raise ValueError("corner sectors span more than 2 pi")
        full = abs(span - TWO_PI) < 1e-7
        self.closed = full if closed is None else bool(closed)
        if self.closed and not full:
            raise ValueError("a closed corner needs sectors all round (2 pi)")
        self.sectors: List[CornerSector] = list(secs)
        self.origin = (float(origin[0]), float(origin[1]))
        self.per_sector = int(per_sector)
        if self.per_sector < 1:
            raise ValueError("per_sector must be at least 1")
        self._build()
        self._solve()

    # ------------------------------------------------------------------ discretisation
    def _build(self) -> None:
        ne = self.per_sector
        elems: List[Tuple[int, float, float, int]] = []   # (sector, phi0, phi1, first node)
        node = 0
        for k, s in enumerate(self.sectors):
            n_k = max(ne, int(np.ceil((s.end - s.start) / _MAX_ANGLE - 1e-9)))
            edges = np.linspace(s.start, s.end, n_k + 1)
            for a, b in zip(edges[:-1], edges[1:]):
                elems.append((k, float(a), float(b), node))
                node += 2
        n_nodes = node + 1
        if self.closed:
            n_nodes -= 1                                  # the last node is the first
        self._elems = elems
        self._n_nodes = n_nodes
        n = 3 * n_nodes
        A = np.zeros((n, n))
        G = np.zeros((n, n))
        K = np.zeros((n, n))
        xg, wg = _GAUSS
        for k, a, b, first in elems:
            C = self.sectors[k].C
            h = 0.5 * (b - a)
            dofs = self._dofs(first)
            for t, w in zip(xg, wg):
                N, dN = _shape1(t)
                phi = a + h * (t + 1.0)
                P, Q = _PQ(phi)
                Nm = np.kron(N[None, :], np.eye(3))          # (3, 9)
                Dm = np.kron(dN[None, :], np.eye(3)) / h     # (3, 9), d/dphi
                PN, QD = P @ Nm, Q @ Dm
                A[np.ix_(dofs, dofs)] += w * h * PN.T @ C @ PN
                G[np.ix_(dofs, dofs)] += w * h * PN.T @ C @ QD
                K[np.ix_(dofs, dofs)] += w * h * QD.T @ C @ QD
        self._A, self._G, self._K = A, G, K

    def _dofs(self, first: int) -> npt.NDArray[np.int64]:
        nodes = np.array([first, first + 1, first + 2]) % self._n_nodes if self.closed else \
            np.array([first, first + 1, first + 2])
        return (3 * nodes[:, None] + np.arange(3)[None, :]).ravel()

    def _solve(self) -> None:
        A, G, K = self._A, self._G, self._K
        n = A.shape[0]
        H = G - G.T
        # lambda^2 A x + lambda H x - K x = 0 with A positive definite: the companion matrix of
        # x'' = A^-1 (K x - H x'), a standard eigenproblem in z = [x, lambda x]
        cho = sla.cho_factor(A)
        top = np.hstack([np.zeros((n, n)), np.eye(n)])
        M = np.vstack([top, np.hstack([sla.cho_solve(cho, K), -sla.cho_solve(cho, H)])])
        w, V = np.linalg.eig(M)
        keep = np.isfinite(w)
        w, V = w[keep], V[:n, keep]
        # real roots carry round-off imaginary parts: make them real
        real = np.abs(w.imag) <= 1e-9 * np.maximum(1.0, np.abs(w))
        w = np.where(real, w.real + 0j, w)
        self.all_eigenvalues: npt.NDArray[np.complex128] = w
        modes: List[CornerMode] = []
        order = np.argsort(np.round(w.real, 10) + 1e-6 * np.abs(w.imag))
        for j in order:
            lam = complex(w[j])
            if lam.real <= 1e-6 or lam.imag < 0.0 or lam.real > _MODES_UP_TO:
                continue
            modes.append(self._mode(lam, V[:, j]))
        self.modes: List[CornerMode] = modes

    def _mode(self, lam: complex, x: npt.NDArray[np.complex128]) -> CornerMode:
        x = np.asarray(x, dtype=np.complex128)
        phis, comps, values = [], [], []
        for k, a, b, first in self._elems:
            for t in np.linspace(-1.0, 1.0, 5):
                phi = a + 0.5 * (b - a) * (t + 1.0)
                S = self._stress_in(x, lam, k, a, b, first, phi)
                i = leading_entry(np.abs(S))
                phis.append(phi)
                comps.append(i)
                values.append(S[i])
        j = leading_entry(np.abs(values))
        x = x / values[j]
        return CornerMode(lam, (comps[j], float(phis[j])), self, x)

    # ------------------------------------------------------------------ evaluation
    def _normalise(self, phi: float) -> float:
        """``phi`` moved by whole turns into the corner's range of angles."""
        lo, hi = self.sectors[0].start, self.sectors[-1].end
        if self.closed:
            return lo + (phi - lo) % TWO_PI
        for shift in (0.0, TWO_PI, -TWO_PI):
            if lo - 1e-9 <= phi + shift <= hi + 1e-9:
                return phi + shift
        raise ValueError(f"angle {phi} is outside the corner's sectors")

    def _locate(self, phi: float, sector: Optional[int]) -> Tuple[Tuple[int, float, float, int], float]:
        """The element holding ``phi`` (on a face, the side ``sector`` or the later sector)."""
        phi = self._normalise(phi)
        cands = [e for e in self._elems if e[1] - 1e-12 <= phi <= e[2] + 1e-12]
        if not cands and self.closed:
            cands = [self._elems[-1]] if abs(phi - self.sectors[-1].end) < 1e-9 else []
        if not cands:
            raise ValueError(f"angle {phi} is outside the corner's sectors")
        if sector is not None:
            cands = [e for e in cands if e[0] == sector % len(self.sectors)] or cands
        return cands[-1], phi

    def _stress_in(self, x, lam, k, a, b, first, phi) -> npt.NDArray[np.complex128]:
        h = 0.5 * (b - a)
        t = (phi - a) / h - 1.0
        N, dN = _shape1(t)
        xe = x[self._dofs(first)].reshape(3, 3)          # (node, component)
        U, dU = N @ xe, (dN @ xe) / h
        P, Q = _PQ(phi)
        return self.sectors[k].C @ (lam * P @ U + Q @ dU)

    def _interpolate(self, x, lam, phis, sector: Optional[int] = None):
        Us, Ss = [], []
        for phi in phis:
            (k, a, b, first), phi = self._locate(float(phi), sector)
            h = 0.5 * (b - a)
            t = float(np.clip((phi - a) / h - 1.0, -1.0, 1.0))
            N, _ = _shape1(t)
            Us.append(N @ x[self._dofs(first)].reshape(3, 3))
            Ss.append(self._stress_in(x, lam, k, a, b, first, a + h * (t + 1.0)))
        return np.array(Us), np.array(Ss)

    # ------------------------------------------------------------------ results
    @property
    def eigenvalues(self) -> npt.NDArray[np.complex128]:
        """The roots with ``Re lambda > 0`` (one of each complex pair), ascending."""
        return np.array([m.lam for m in self.modes])

    @property
    def singular_modes(self) -> List[CornerMode]:
        """Modes with ``0 < Re lambda < 1``: unbounded stress."""
        return [m for m in self.modes if m.singular]

    def sector_at(self, phi: float) -> int:
        """Index of the sector holding angle ``phi``."""
        return self._locate(phi, None)[0][0]


def corner_spectrum(sectors: Sequence[CornerSector], per_sector: int = 4, closed: Optional[bool] = None,
                    origin: Tuple[float, float] = (0.0, 0.0)) -> CornerSpectrum:
    """Exponents and angular shapes of a corner made of ``sectors`` (one contiguous run;
    free faces at its ends unless it closes all round), with at least ``per_sector``
    quadratic elements per sector and none wider than pi/64."""
    return CornerSpectrum(sectors, per_sector, closed, origin)


# ---------------------------------------------------------------------- sectors of a mesh
_CORNERS = {"T6": 3, "Q8": 4, "Q4": 4}


def _edge_tangent(mesh, conn: npt.NDArray[np.int64], kind: str, i: int, j: int) -> npt.NDArray[np.float64]:
    """Direction leaving corner ``i`` along the edge to corner ``j`` of an element, at the corner
    (the quadratic edge's tangent if it has a mid-side node)."""
    X = mesh.nodes
    a, b = X[conn[i]], X[conn[j]]
    if kind == "Q4":
        return b - a
    k = _CORNERS[kind]
    mid = conn[k + i] if (i + 1) % k == j else conn[k + j]   # mid-side node k + m lies between m and m + 1
    return -3.0 * a + 4.0 * X[mid] - b


def corner_sectors(mesh, node: int) -> List[CornerSector]:
    """The sectors of ``mesh`` around corner node ``node``, one per element touching it (each
    element's material, ply, wall and tilt angles), as one contiguous run: angles start at a
    free face when the corner has one, so the run's ends are its free faces. The node must be
    a corner of every element that holds it, and the elements must form one fan."""
    mesh.require("a corner's field (corner_field, corner_sectors)")
    node = int(node)
    raw: List[Tuple[float, float, int]] = []
    for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        where = np.nonzero(conn == node)[0]
        if where.size == 0:
            continue
        i = int(where[0])
        k = _CORNERS[kind]
        if i >= k:
            raise ValueError(f"node {node} is a mid-side node of element {e}: corners must be element corners")
        t_next = _edge_tangent(mesh, conn, kind, i, (i + 1) % k)
        t_prev = _edge_tangent(mesh, conn, kind, i, (i - 1) % k)
        a0 = float(np.arctan2(t_next[1], t_next[0]))
        a1 = float(np.arctan2(t_prev[1], t_prev[0]))
        span = (a1 - a0) % TWO_PI
        raw.append((a0, span, e))
    if not raw:
        raise ValueError(f"node {node} belongs to no element")
    raw.sort()
    # chain the fans: find a sector whose start is no other sector's end (a free face)
    tol = 1e-7
    ends = [(a0 + sp) % TWO_PI for a0, sp, _ in raw]

    def meets(x: float, y: float) -> bool:
        d = abs((x - y + np.pi) % TWO_PI - np.pi)
        return d < tol

    starts_free = [r for r in raw if not any(meets(r[0], en) for en in ends)]
    if len(starts_free) > 1:
        raise ValueError(f"node {node} joins more than one fan of elements (several free gaps): "
                         "a corner must be one contiguous run of sectors")
    first = starts_free[0] if starts_free else raw[0]
    order = [first]
    left = [r for r in raw if r is not first]
    angle = first[0] + first[1]
    while left:
        nxt = [r for r in left if meets(r[0], angle % TWO_PI)]
        if not nxt:
            raise ValueError(f"the elements around node {node} do not form one fan")
        r = nxt[0]
        order.append(r)
        left.remove(r)
        angle += r[1]
    secs: List[CornerSector] = []
    phi = first[0]
    tilt = mesh.tilt
    for a0, span, e in order:
        mat = mesh.materials[mesh.material_ids[e]]
        th, al = mesh.theta[e], mesh.alpha[e]
        ti = 0.0 if tilt is None else tilt[e]
        secs.append(CornerSector.from_material(phi, phi + span, mat, th, al, ti, label=e))
        phi += span
    return _merge(secs)


def _merge(secs: List[CornerSector]) -> List[CornerSector]:
    """Adjacent sectors of one stiffness and axes as one (labels gathered into a tuple)."""
    out: List[CornerSector] = []
    for s in secs:
        if out and np.allclose(out[-1].C, s.C, rtol=1e-12, atol=0.0) and np.allclose(out[-1].axes, s.axes):
            p = out[-1]
            lab = p.label if isinstance(p.label, tuple) else (p.label,)
            out[-1] = CornerSector(p.start, s.end, p.C, p.axes, lab + (s.label,))
        else:
            out.append(CornerSector(s.start, s.end, s.C, s.axes,
                                    s.label if isinstance(s.label, tuple) else (s.label,)))
    return out


# ---------------------------------------------------------------------- intensities
def _locate_point(mesh, y: float, z: float, prefer: Optional[Sequence[int]] = None) -> Tuple[int, float, float]:
    """Element and natural coordinates ``(xi, eta)`` of the point ``(y, z)`` (Newton on the
    elements whose box holds it; ``prefer`` are tried first)."""
    from anisotropic_section_model.solid.elements import shape

    order = list(prefer or []) + [e for e in range(len(mesh.elements)) if e not in set(prefer or [])]
    p = np.array([y, z])
    for e in order:
        conn, kind = mesh.elements[e], mesh.kinds[e]
        X = mesh.nodes[conn]
        lo, hi = X.min(axis=0), X.max(axis=0)
        pad = 1e-9 * max(1.0, float(np.max(hi - lo)))
        if np.any(p < lo - pad) or np.any(p > hi + pad):
            continue
        xi = np.array([1.0 / 3.0, 1.0 / 3.0]) if kind == "T6" else np.zeros(2)
        for _ in range(30):
            N, dN = shape(kind, *xi)
            r = N @ X - p
            J = dN @ X
            step = np.linalg.solve(J.T, r)
            xi = xi - step
            if np.linalg.norm(step) < 1e-13:
                break
        tol = 1e-9
        if kind == "T6":
            inside = xi[0] >= -tol and xi[1] >= -tol and xi[0] + xi[1] <= 1.0 + tol
        else:
            inside = bool(np.all(np.abs(xi) <= 1.0 + tol))
        if inside and np.linalg.norm(shape(kind, *xi)[0] @ X - p) < 1e-9 * max(1.0, float(np.max(hi - lo))):
            return e, float(xi[0]), float(xi[1])
    raise ValueError(f"point ({y}, {z}) is in no element")


@dataclass(frozen=True)
class AveragedStress:
    """The stress averaged along a ray from the corner over ``distance`` (``CornerField.averaged_stress``).

    ``stress``: section axes ``[xx, yy, zz, yz, xz, xy]``; ``stress_material``: the sector's
    material axes ``[11, 22, 33, 23, 13, 12]``; ``singular``: the singular terms' share of
    ``stress`` (section axes); ``sector``: the sector the ray lies in.
    """

    distance: float
    angle: float
    sector: int
    stress: npt.NDArray[np.float64]
    stress_material: npt.NDArray[np.float64]
    singular: npt.NDArray[np.float64]

    def exposures(self, strength, **kwargs) -> Dict[str, npt.NDArray[np.float64]]:
        """The ply criteria (``ply_failure.exposures``) on ``stress_material``."""
        from anisotropic_section_model.ply_failure import exposures

        return exposures(self.stress_material, strength, **kwargs)


class CornerField:
    """The singular field at a corner node of a solved section (``corner_field``).

    ``spectrum``: the corner's ``CornerSpectrum``; ``intensities``: ``K`` of each singular
    mode (complex; the field is ``Re(K r^lambda U)``), in ``spectrum.singular_modes`` order;
    ``residual``: the fit's relative residual over the ``n_points`` nodes within ``radius``.
    """

    def __init__(self, analysis, node: int, displacement: npt.NDArray[np.float64], radius: float,
                 lam_max: float, per_sector: int, forces=None, hygrothermal=None):
        mesh = analysis.mesh
        self.analysis = analysis
        self.node = int(node)
        self.origin: Tuple[float, float] = (float(mesh.nodes[self.node, 0]), float(mesh.nodes[self.node, 1]))
        self.spectrum = CornerSpectrum(corner_sectors(mesh, self.node), per_sector, origin=self.origin)
        self.radius = float(radius)
        self._forces = forces
        self._hygro = hygrothermal
        self._fit(np.asarray(displacement, dtype=np.float64).reshape(-1, 3), float(lam_max))

    def _fit(self, u: npt.NDArray[np.float64], lam_max: float) -> None:
        X = self.analysis.mesh.nodes - np.array(self.origin)
        self.intensities, self.residual, self.n_points = _fit_intensities(self.spectrum, X, u, self.radius, lam_max)

    @property
    def modes(self) -> List[CornerMode]:
        """The singular modes, in the order of ``intensities``."""
        return self.spectrum.singular_modes

    def singular_stress(self, r: float, phi: float, sector: Optional[int] = None) -> npt.NDArray[np.float64]:
        """The singular terms' stress (6,), section axes, at ``(r, phi)`` about the corner."""
        out = np.zeros(6)
        for K, m in zip(self.intensities, self.modes):
            out += (K * r ** (m.lam - 1.0) * m.stress(phi, sector)[0]).real
        return out

    def averaged_stress(self, distance: float, angle: float, sector: Optional[int] = None) -> AveragedStress:
        """The stress averaged along the ray at ``angle`` (radians, about the corner) from the
        corner to ``distance``: the singular terms integrated exactly,
        ``K S(phi) d^(lambda - 1) / lambda``, plus the regular rest, the analysis' stress at
        ``distance`` less its singular terms there (R18 section 5). On a face between two
        sectors (a ply interface) ``sector`` picks the side. Needs the analysis' forces or
        hygrothermal response (``corner_field``)."""
        if self._forces is None and self._hygro is None:
            raise ValueError("averaged_stress needs the forces or the hygrothermal response the field came from")
        d = float(distance)
        if not d > 0.0:
            raise ValueError("distance must be positive")
        sp = self.spectrum
        (k, a, b, _), phi = sp._locate(angle, sector)
        # a point on the ray, nudged into the sector's own side when the ray is on its face
        nudge = 1e-9 * (b - a)
        phi_in = min(max(phi, a + nudge), b - nudge)
        y = self.origin[0] + d * np.cos(phi_in)
        z = self.origin[1] + d * np.sin(phi_in)
        mesh = self.analysis.mesh
        labels = sp.sectors[k].label
        prefer = [int(x) for x in (labels if isinstance(labels, tuple) else ()) if isinstance(x, (int, np.integer))]
        e, xi, eta = _locate_point(mesh, y, z, prefer=prefer)
        fe = self.analysis.stress_at(e, xi, eta, forces=self._forces, hygrothermal=self._hygro).stress
        sing_d = np.zeros(6)
        sing_avg = np.zeros(6)
        for K, m in zip(self.intensities, self.modes):
            S = m.stress(phi, k)[0]
            sing_d += (K * d ** (m.lam - 1.0) * S).real
            sing_avg += (K * d ** (m.lam - 1.0) / m.lam * S).real
        sig = sing_avg + (fe - sing_d)
        T = _stress_turn(self.analysis._point_at(e, xi, eta), sp.sectors[k].axes)
        return AveragedStress(d, float(phi), int(k), sig, np.linalg.solve(T, sig), sing_avg)


def corner_field(analysis, node: int, forces: Optional[npt.ArrayLike] = None, *, hygrothermal=None,
                 displacement: Optional[npt.ArrayLike] = None, radius: Optional[float] = None,
                 lam_max: float = 2.0, per_sector: int = 4) -> CornerField:
    """The singular field at corner node ``node`` of a solved ``SolidSectionAnalysis``.

    The displacement near the node is the analysis' warping for ``forces`` (6,), order
    ``FORCES``, or for a ``hygrothermal`` response (the free beam's nodal warping, plus the
    forces' if both are given), or any nodal field
    ``displacement`` (n_nodes, 3) given directly. The corner's modes with ``Re lambda <=
    lam_max`` and a quadratic polynomial in ``(y, z)`` (the regular part, with the beam's own
    strains) are fitted by least squares to the nodes within ``radius`` of the corner
    (default: 4 times the longest element edge at the corner). ``radius`` must stay inside
    the corner's own neighbourhood (no other corner or free face within it).

    On a section solved with ``taper_rates`` the corner's modes are the straight section's.
    """
    mesh = analysis.mesh
    if displacement is None:
        if hygrothermal is not None:
            W = np.asarray(hygrothermal.warping, dtype=np.float64).reshape(-1, 3)
            if forces is not None:
                W = W + analysis.nodal_warping(forces)
            displacement = W
        elif forces is not None:
            displacement = analysis.nodal_warping(forces)
        else:
            raise ValueError("corner_field needs forces, a hygrothermal response or a displacement field")
    if radius is None:
        node = int(node)
        h = 0.0
        for conn in mesh.elements:
            if node in conn:
                h = max(h, float(np.max(np.linalg.norm(mesh.nodes[conn] - mesh.nodes[node], axis=1))))
        radius = 4.0 * h
    return CornerField(analysis, node, np.asarray(displacement, dtype=np.float64), float(radius), lam_max, per_sector,
                       None if forces is None else np.asarray(forces, dtype=np.float64), hygrothermal)


def _fit_intensities(sp: CornerSpectrum, X: npt.NDArray[np.float64], u: npt.NDArray[np.float64], radius: float,
                     lam_max: float) -> Tuple[npt.NDArray[np.complex128], float, int]:
    """Least-squares fit (R18.5) of the displacements ``u`` (m, 3, corner axes) at points
    ``X`` (m, 2, about the corner) within ``radius``: the corner's modes up to
    ``Re lambda <= lam_max`` plus a quadratic polynomial per component. Returns the
    singular modes' intensities, the relative residual and the number of points used."""
    r = np.hypot(X[:, 0], X[:, 1])
    pts, phis = [], []
    for i in np.nonzero((r > 0.0) & (r <= radius * (1.0 + 1e-12)))[0]:
        phi = float(np.arctan2(X[i, 1], X[i, 0]))
        try:
            sp._normalise(phi)
        except ValueError:
            continue
        pts.append(int(i))
        phis.append(phi)
    if len(pts) < 4:
        raise ValueError(f"only {len(pts)} points within radius {radius} of the corner: give a larger radius")
    idx = np.array(pts)
    rr = r[idx] / radius                                     # scaled radius, so columns are of one size
    phis_a = np.array(phis)
    cols: List[npt.NDArray[np.float64]] = []
    sing: List[Tuple[int, int, int]] = []                    # (mode, column of Re, column of Im or -1)
    for k, m in enumerate(sp.modes):
        if m.lam.real > lam_max:
            continue
        w = (rr[:, None] ** m.lam) * m.displacement(phis_a)    # (n, 3)
        c_re = len(cols)
        cols.append(w.real.ravel())
        c_im = -1
        if m.lam.imag != 0.0:
            c_im = len(cols)
            cols.append(-w.imag.ravel())
        if m.singular:
            sing.append((k, c_re, c_im))
    y, z = X[idx, 0] / radius, X[idx, 1] / radius
    for poly in (np.ones_like(y), y, z, y * y, y * z, z * z):     # regular part (with the beam's own strains)
        for c in range(3):
            col = np.zeros((idx.size, 3))
            col[:, c] = poly
            cols.append(col.ravel())
    M = np.column_stack(cols)
    b = np.asarray(u, dtype=np.float64)[idx].ravel()
    coef, *_ = np.linalg.lstsq(M, b, rcond=None)
    residual = float(np.linalg.norm(M @ coef - b) / max(np.linalg.norm(b - b.mean()), 1e-300))
    K = []
    for k, c_re, c_im in sing:
        lam = sp.modes[k].lam
        a = coef[c_re] + (1j * coef[c_im] if c_im >= 0 else 0.0)
        K.append(complex(a * radius ** (-lam)))                # undo the scaled radius
    return np.array(K, dtype=np.complex128), residual, int(idx.size)
