# anisotropic_section_model/solid/jump.py
"""Jumps between two section meshes at one station: ply drops, web ends and core ramps.

A ply that stops, a web that ends or a core that ramps down changes the section abruptly
at one station ``x = 0``. Each side is a semi-infinite prism: the side ``x < 0`` (``before``)
carries the decaying solutions ``phi e^(lambda x)`` with ``Re lambda > 0``, the side
``x > 0`` (``after``) those with ``Re lambda < 0`` (R13), and both carry the Saint-Venant
solution of the same section forces. At ``x = 0`` the displacements are continuous on the
nodes the two sides share and the axial tractions balance; the end face of whatever stops
is traction free. With every decaying mode of each side this is exact on the discretised
section (R18 section 3.5): the mismatch of the two Saint-Venant states at the jump is the
only load, and the decaying modes carry it away from the jump on both sides.

Both sides share the nodes of the material that continues (plan decision D1): build the
side after a drop from the side before with ``drop_mesh``, removing the dropped elements (a
ply that ends on a free surface, a web that ends) or giving them another material (the
resin pocket of a ply that ends inside a laminate, a core ramp's filler).

- ``drop_mesh(mesh, removed=, pocket=)``: the mesh after the jump and its node map.
- ``SectionJump(before, after, node_map)``: the two sides' spectra; ``solve(forces)`` gives
  a ``JumpResponse``: the field on both sides, its stresses at any ``x``, the decay lengths.
- ``delamination_release(analysis, elements, forces)``: the energy released per unit area
  as a long delamination frees ``elements`` (a dropped ply) from the rest of the section.
- ``ply_end_field(response, node)``: the singular field at a ply end, in the plane through
  the span and the wall normal (B2a's corner eigenproblem there), with its intensities.

Every decaying mode of each side comes from a dense eigensolution (size six times the
side's nodes): exact on the discretised sections, and an exact jump couples the whole face,
so the cost grows as the cube of the nodes (R18 section 3.5: seconds for coupons, about a
minute at 600 nodes, an hour or more for a blade cut of a few thousand nodes).

Public API
----------
SectionJump, JumpResponse, DelaminationRelease, PlyEndField, delamination_release,
drop_mesh, interface_length, ply_end_field.
"""

from __future__ import annotations

import dataclasses
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

from anisotropic_section_model.solid.mesh import SectionMesh

__all__ = ["SectionJump", "JumpResponse", "DelaminationRelease", "PlyEndField", "delamination_release",
           "drop_mesh", "interface_length", "ply_end_field"]

#: The 12th smallest root (the Saint-Venant cluster at 0) must be this far below the 13th
_CENTRAL_GAP = 0.05


def drop_mesh(mesh: SectionMesh, removed: Sequence[int] = (),
              pocket: Optional[Mapping[int, Tuple[int, float]]] = None,
              materials: Optional[Mapping[int, Any]] = None) -> Tuple[SectionMesh, npt.NDArray[np.int64]]:
    """The section after a jump, built from the section before it.

    ``removed``: elements that stop at the jump (a ply ending on a free surface, a web that
    ends). ``pocket``: ``{element: (material id, ply angle)}`` for elements whose material
    changes at the jump (a ply ending inside the laminate leaves a resin pocket), with any
    new materials in ``materials``. Returns the mesh after the jump, its nodes renumbered
    (the nodes only the removed elements used are dropped), and ``node_map``: for each of its
    nodes, the node of ``mesh`` it is.
    """
    mesh.require("taking elements off the section (drop_mesh)")
    removed_set = {int(e) for e in removed}
    pocket = dict(pocket or {})
    if removed_set & set(pocket):
        raise ValueError("an element cannot be both removed and given a pocket material")
    n_el = len(mesh.elements)
    if any(not 0 <= e < n_el for e in removed_set | set(pocket)):
        raise ValueError("removed or pocket names an element the mesh does not have")
    keep = [e for e in range(n_el) if e not in removed_set]
    if not keep:
        raise ValueError("drop_mesh would remove every element")
    used = np.unique(np.concatenate([mesh.elements[e] for e in keep]))
    new_id = -np.ones(mesh.nodes.shape[0], dtype=np.int64)
    new_id[used] = np.arange(used.size)
    mats = dict(mesh.materials)
    mats.update(dict(materials or {}))
    mids, theta = [], []
    for e in keep:
        if e in pocket:
            mid, th = pocket[e]
            mids.append(int(mid))
            theta.append(float(th))
        else:
            mids.append(mesh.material_ids[e])
            theta.append(mesh.theta[e])

    def pick(seq):
        return None if seq is None else [seq[e] for e in keep]

    after = dataclasses.replace(
        mesh, nodes=mesh.nodes[used], elements=[new_id[mesh.elements[e]] for e in keep],
        kinds=[mesh.kinds[e] for e in keep], material_ids=mids, theta=theta,
        alpha=[mesh.alpha[e] for e in keep], materials=mats, ties={}, plies=pick(mesh.plies),
        velocities=None, tie_points=None, stations=pick(mesh.stations), tilt=pick(mesh.tilt))
    return after, used.astype(np.int64)


class _Side:
    """One side's operators and Saint-Venant state; its dense spectrum on demand."""

    def __init__(self, analysis, sign: int):
        an = analysis
        an.mesh.require("a jump between two sections (SectionJump)")
        if an.mesh.ties:
            raise NotImplementedError("SectionJump: meshes with tied nodes are not supported; mesh the "
                                      "junctions conformingly")
        if an._rates is not None or an.taper_rates is not None or an.n_dof != an.n_full:
            raise NotImplementedError("SectionJump: both sides must be straight, prismatic sections")
        self.analysis = an
        self.sign = sign
        m = an._matrices
        n = an.n_full
        rows, cols, vals = [], [], []
        for p in an._points:
            k = p.weight * p.Nx.T @ p.C @ p.Nx
            rr, cc = np.meshgrid(p.dofs, p.dofs, indexing="ij")
            rows.append(rr.ravel())
            cols.append(cc.ravel())
            vals.append(k.ravel())
        M = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(n, n))
        self.M = (0.5 * (M + M.T)).tocsr()
        self.E = (0.5 * (m["E"] + m["E"].T)).tocsr()
        self.Cx = sp.csr_matrix(m["Cx"])
        self.length = float(np.max(np.ptp(an.mesh.nodes, axis=0)))

    def spectrum(self) -> None:
        """Every decaying mode of this side (``lam``, ``phi``, ``p``), dense."""
        if hasattr(self, "lam"):
            return
        n = self.analysis.n_full
        L = self.length
        E, Cx, M = self.E.toarray(), self.Cx.toarray(), self.M.toarray()
        # E g + G g' - M g'' = 0, g = phi e^(mu x / L): mu^2 Mt phi = E phi + mu Gt phi
        Mt = M / L ** 2
        Minv = np.linalg.solve(Mt, np.hstack([E, (Cx - Cx.T) / L]))
        comp = np.block([[np.zeros((n, n)), np.eye(n)], [Minv[:, :n], Minv[:, n:]]])
        mu, V = np.linalg.eig(comp)
        # the 12 roots of the Saint-Venant cluster at 0 (defective: they scatter as a power of
        # round-off) are the 12 smallest; the rest pair as +-mu
        order = np.argsort(np.abs(mu))
        gap = float(np.abs(mu[order[11]]) / np.abs(mu[order[12]]))
        central = np.zeros(mu.size, dtype=bool)
        central[order[:12]] = True
        decaying = (self.sign * mu.real > 0) & ~central
        if gap > _CENTRAL_GAP or int(np.count_nonzero(decaying)) != n - 6:
            raise RuntimeError(f"SectionJump: the 12 Saint-Venant roots do not stand apart (ratio {gap:.2g}) "
                               f"or {int(np.count_nonzero(decaying))} roots decay ({n - 6} expected) on a side "
                               f"with {n} unknowns; the section may be in more than one part or badly scaled")
        self.lam: npt.NDArray[np.complex128] = (mu[decaying] / L).astype(np.complex128)
        Phi = V[:n, decaying]
        self.phi = Phi / np.linalg.norm(Phi, axis=0)
        # axial nodal force on a face of normal +x: p = Cx^T g + M g'
        self.p = Cx.T @ self.phi + M @ (self.phi * self.lam[None, :])

    def saint_venant(self, forces: npt.NDArray[np.float64]) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """``g(0)`` (the warping, no rigid motion) and the axial nodal force ``p`` of the
        Saint-Venant state of ``forces`` at ``x = 0``."""
        an = self.analysis
        sol = an._solution
        P0, W0, W1 = sol["P0"] @ forces, sol["W0"] @ forces, sol["W1"] @ forces
        p = np.zeros(an.n_full)
        for q in an._points:
            eps = q.Z @ P0 + q.B @ W0[q.dofs] + q.Nx @ W1[q.dofs]
            p[q.dofs] += q.weight * q.Nx.T @ (q.C @ eps)
        return np.asarray(W0, dtype=np.float64), p


def _rigid(nodes: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Rigid motions of the face ``x = 0`` (3 translations, 3 rotations), node-major ``(x, y, z)``."""
    n = nodes.shape[0]
    R = np.zeros((3 * n, 6))
    y, z = nodes[:, 0], nodes[:, 1]
    R[0::3, 0] = 1.0
    R[1::3, 1] = 1.0
    R[2::3, 2] = 1.0
    R[1::3, 3], R[2::3, 3] = -z, y            # rotation about x
    R[0::3, 4] = z                              # rotation about y: u_x = theta_y z
    R[0::3, 5] = -y                             # rotation about z: u_x = -theta_z y
    return R


class _ModalField:
    """A side's decaying field ``sum_k a_k phi_k e^(lambda_k x)`` (every mode, dense)."""

    def __init__(self, side: _Side, a: npt.NDArray[np.complex128]):
        self.side, self.a = side, a

    def __call__(self, x: float):
        w = self.a * np.exp(self.side.lam * x)
        return (self.side.phi @ w).real, (self.side.phi @ (w * self.side.lam)).real

    def envelope(self, x: float) -> float:
        return float(np.sum(np.abs(self.a) * np.exp(-np.abs(self.side.lam.real) * abs(x))))


@dataclasses.dataclass
class JumpResponse:
    """The field of a jump under section forces (``SectionJump.solve``).

    ``rigid``: the rigid motion of the side after relative to the side before at the jump;
    ``residual``: the relative residual of the matching equations; ``a_before``,
    ``a_after``: the amplitudes of each side's decaying modes (``SectionJump.eigenvalues``).
    """

    jump: "SectionJump"
    forces: npt.NDArray[np.float64]
    a_before: npt.NDArray[np.complex128]
    a_after: npt.NDArray[np.complex128]
    rigid: npt.NDArray[np.float64]
    residual: float
    _fields: Tuple[Any, Any] = dataclasses.field(repr=False, default=(None, None))

    def _pick(self, x: float, side: Optional[str]):
        if side is None:
            if x == 0.0:
                raise ValueError("at x = 0 say which side: side='before' or 'after'")
            side = "before" if x < 0 else "after"
        if side not in ("before", "after"):
            raise ValueError("side must be 'before' or 'after'")
        if side == "before":
            return self.jump._before, self._fields[0]
        return self.jump._after, self._fields[1]

    def decaying_displacement(self, x: float, side: Optional[str] = None) -> npt.NDArray[np.float64]:
        """The decaying part of the displacement at ``x`` (n_nodes of that side, 3): the end
        effect of the jump. At ``x = 0`` give ``side`` (``"before"`` or ``"after"``)."""
        _, field = self._pick(x, side)
        return field(x)[0].reshape(-1, 3)

    def point_stresses(self, x: float, side: Optional[str] = None):
        """``PointStress`` at every quadrature point of the side's mesh at ``x``: the
        Saint-Venant state of the forces at ``x`` (moments change along the beam with the
        shear forces) plus the jump's decaying field."""
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        s, field = self._pick(x, side)
        an = s.analysis
        g, gp = field(x)
        base = an.point_stresses(self.forces + x * (T_RATE @ self.forces))
        out = []
        for q, ps in zip(an._points, base):
            eps = q.B @ g[q.dofs] + q.Nx @ gp[q.dofs]
            sig = q.C @ eps
            out.append(dataclasses.replace(
                ps, strain=ps.strain + eps, stress=ps.stress + sig,
                stress_material=ps.stress_material + _turn(an, q, ps, sig, "material"),
                stress_wall=ps.stress_wall + _turn(an, q, ps, sig, "wall")))
        return out

    def exposures(self, x: float, strength, side: Optional[str] = None, **kwargs) -> Dict[str, npt.NDArray]:
        """The ply criteria (``ply_failure.exposures``) at every quadrature point of the side's
        mesh at ``x`` (``point_stresses`` in material axes), one strength for all points.
        At a ply end the field is singular (R18 section 3.5): the near-field exposure depends
        on the mesh there, so read it a characteristic distance away from the jump."""
        from anisotropic_section_model.ply_failure import exposures

        s = np.array([p.stress_material for p in self.point_stresses(x, side)])
        return exposures(s, strength, **kwargs)

    def decay_length(self, side: str = "after", tol: float = 1e-3) -> float:
        """The distance from the jump beyond which the decaying displacement on ``side`` stays
        below ``tol`` times its size at the jump: with every mode, where the envelope
        ``sum_k |a_k| e^(-|Re lambda_k| x)`` of the normalised modes falls to ``tol`` of the
        field at the jump."""
        s, field = self._pick(0.0, side)
        sign = -1.0 if side == "before" else 1.0
        g0 = float(np.linalg.norm(field(0.0)[0]))
        if g0 == 0.0:
            return 0.0
        rate = float(np.abs(s.lam.real).min())
        hi = 1.0 / max(rate, 1e-300)
        x = 0.0
        for _ in range(400):
            if field.envelope(sign * x) <= tol * g0 and field.envelope(sign * (x + 0.05 * hi)) <= tol * g0:
                break
            x += 0.05 * hi
        lo_x, hi_x = max(0.0, x - 0.05 * hi), x
        for _ in range(60):
            mid = 0.5 * (lo_x + hi_x)
            if field.envelope(sign * mid) > tol * g0:
                lo_x = mid
            else:
                hi_x = mid
        return float(hi_x)


def _turn(an, q, ps, sig, axes: str) -> npt.NDArray[np.float64]:
    """``sig`` (section axes) in the point's material or wall axes, as ``PointStress`` has them."""
    from laminate_constitutive_model import bond_matrix_3d

    from anisotropic_section_model.solid.material import material_axes

    e = q.element
    mesh = an.mesh
    tilt = 0.0 if mesh.tilt is None else mesh.tilt[e]
    if axes == "material":
        R = material_axes(mesh.theta[e], mesh.alpha[e], tilt)
    else:
        R = material_axes(0.0, mesh.alpha[e], tilt)
    return np.linalg.solve(bond_matrix_3d(R), sig)


class SectionJump:
    """A jump at ``x = 0`` between the section ``before`` (``x < 0``) and ``after`` (``x > 0``),
    both ``SolidSectionAnalysis`` of straight prismatic sections.

    ``node_map[j]`` is the node of ``before`` that node ``j`` of ``after`` is (``drop_mesh``
    gives it; ``-1`` for a node only ``after`` has); nodes of either side that the other lacks
    are on that side's free end face. ``map_before`` instead maps ``before``'s nodes into
    ``after`` (a ply that starts).

    Every decaying mode of each side is kept, from a dense eigensolution of size six times
    the side's nodes: the cost grows as the cube of the nodes (R18 section 3.5).
    """

    def __init__(self, before, after, node_map: Optional[npt.ArrayLike] = None,
                 map_before: Optional[npt.ArrayLike] = None):
        nb, na = before.mesh.nodes.shape[0], after.mesh.nodes.shape[0]
        if (node_map is None) == (map_before is None):
            raise ValueError("give exactly one of node_map (after -> before) or map_before (before -> after)")
        if node_map is not None:
            pairs = [(int(j), int(i)) for j, i in enumerate(np.asarray(node_map, dtype=np.int64))]
            if len(pairs) != na:
                raise ValueError("node_map needs one entry per node of after")
        else:
            mb = np.asarray(map_before, dtype=np.int64)
            if mb.size != nb:
                raise ValueError("map_before needs one entry per node of before")
            pairs = [(int(j), int(i)) for i, j in enumerate(mb)]
        shared = [(i, j) for j, i in pairs if i >= 0 and j >= 0]
        bi = np.array([i for i, _ in shared], dtype=np.int64)
        ai = np.array([j for _, j in shared], dtype=np.int64)
        if bi.size == 0:
            raise ValueError("the two sides share no node")
        if not np.allclose(before.mesh.nodes[bi], after.mesh.nodes[ai], atol=1e-12 * self._scale(before)):
            raise ValueError("node_map pairs nodes at different positions")
        self._shared_before, self._shared_after = bi, ai
        self._before = _Side(before, sign=+1)
        self._after = _Side(after, sign=-1)
        self._before.spectrum()
        self._after.spectrum()

    @staticmethod
    def _scale(an) -> float:
        return float(np.max(np.ptp(an.mesh.nodes, axis=0)))

    @property
    def before(self):
        return self._before.analysis

    @property
    def after(self):
        return self._after.analysis

    def eigenvalues(self, side: str) -> npt.NDArray[np.complex128]:
        """The decaying roots of ``side`` kept (``"before"``: ``Re lambda > 0``; ``"after"``:
        ``< 0``), in the order of ``JumpResponse.a_before`` / ``a_after``."""
        if side not in ("before", "after"):
            raise ValueError("side must be 'before' or 'after'")
        s = self._before if side == "before" else self._after
        return s.lam.copy()

    def solve(self, forces: npt.ArrayLike) -> JumpResponse:
        """The jump's field under section forces ``forces`` (6,), order ``FORCES``, the same on
        both sides at ``x = 0``."""
        F = np.asarray(forces, dtype=np.float64).reshape(6)
        return self._solve(F)

    def _solve(self, F) -> JumpResponse:
        B, A = self._before, self._after
        gB, pB = B.saint_venant(F)
        gA, pA = A.saint_venant(F)
        nb, na = B.analysis.n_full, A.analysis.n_full
        db = (3 * self._shared_before[:, None] + np.arange(3)[None, :]).ravel()
        da = (3 * self._shared_after[:, None] + np.arange(3)[None, :]).ravel()
        Ra = _rigid(A.analysis.mesh.nodes)
        mb, ma = B.phi.shape[1], A.phi.shape[1]
        # unknowns [a_before, a_after, rigid]
        # displacement on shared nodes: phiB a - phiA b - Ra c = gA - gB
        D = np.hstack([B.phi[db], -A.phi[da], -Ra[da].astype(complex)])
        rD = gA[da] - gB[db]
        # traction on before's nodes: pB(a) - S pA(b) = S pA_sv - pB_sv (S scatters after into before)
        Tb = np.zeros((nb, mb + ma + 6), dtype=complex)
        Tb[:, :mb] = B.p
        Tb[db, mb:mb + ma] -= A.p[da]
        rTb = -pB.copy()
        rTb[db] += pA[da]
        # traction on after-only nodes: pA(b) = -pA_sv
        only_a = np.setdiff1d(np.arange(na), da)
        Ta = np.zeros((only_a.size, mb + ma + 6), dtype=complex)
        Ta[:, mb:mb + ma] = A.p[only_a]
        rTa = -pA[only_a]
        # scale the traction rows to the displacement rows
        s = 1.0 / max(np.max(np.abs(B.p)), np.max(np.abs(A.p)))
        Mat = np.vstack([D, s * Tb, s * Ta])
        rhs = np.concatenate([rD, s * rTb, s * rTa]).astype(complex)
        sol, *_ = np.linalg.lstsq(Mat, rhs, rcond=None)
        res = float(np.linalg.norm(Mat @ sol - rhs) / max(np.linalg.norm(rhs), 1e-300))
        a, b = sol[:mb], sol[mb:mb + ma]
        return JumpResponse(self, F, a, b, sol[mb + ma:].real, res, (_ModalField(B, a), _ModalField(A, b)))

#: corners of each edge and its mid-side node, per element type (Gmsh order)
_EDGES: Dict[str, Tuple[Tuple[int, int, Optional[int]], ...]] = {
    "Q8": ((0, 1, 4), (1, 2, 5), (2, 3, 6), (3, 0, 7)),
    "T6": ((0, 1, 3), (1, 2, 4), (2, 0, 5)),
    "Q4": ((0, 1, None), (1, 2, None), (2, 3, None), (3, 0, None)),
    "T3": ((0, 1, None), (1, 2, None), (2, 0, None)),
}


def interface_length(mesh: SectionMesh, elements: Sequence[int]) -> float:
    """Length [m] of the boundary between ``elements`` and the rest of the section: the
    front of a delamination that frees them (edges they share with other elements; a
    quadratic edge measured through its mid-side node)."""
    mesh.require("the length of a delamination's front (interface_length)")
    inside = {int(e) for e in elements}
    owner: Dict[Tuple[int, int], list] = {}
    for e, (conn, kind) in enumerate(zip(mesh.elements, mesh.kinds)):
        for a, b, m in _EDGES[kind]:
            i, j = sorted((int(conn[a]), int(conn[b])))
            key = (i, j)
            owner.setdefault(key, []).append((e, None if m is None else int(conn[m])))
    X = mesh.nodes
    total = 0.0
    for (a, b), es in owner.items():
        if len(es) == 2 and ((es[0][0] in inside) != (es[1][0] in inside)):
            mid = es[0][1]
            if mid is None:
                total += float(np.linalg.norm(X[b] - X[a]))
            else:
                g, w = np.polynomial.legendre.leggauss(4)
                for t, wt in zip(g, w):
                    d = (X[b] - X[a]) / 2 + t * (X[a] + X[b] - 2 * X[mid])
                    total += wt * float(np.linalg.norm(d))
    if total == 0.0:
        raise ValueError("the elements share no edge with the rest of the section")
    return total


@dataclasses.dataclass(frozen=True)
class DelaminationRelease:
    """Energy released by a long delamination (``delamination_release``).

    ``rate``: ``G`` [J/m^2], per unit area of the delamination; ``width``: its front [m];
    ``per_length``: ``G width`` [J/m], per unit length it grows along the span;
    ``flexibility_intact``, ``flexibility_detached``: the 6 x 6 flexibilities of the section
    with and without the freed elements (``FORCES`` order).
    """

    rate: float
    width: float
    per_length: float
    flexibility_intact: npt.NDArray[np.float64]
    flexibility_detached: npt.NDArray[np.float64]


def delamination_release(analysis, elements: Sequence[int], forces: npt.ArrayLike,
                         width: Optional[float] = None) -> DelaminationRelease:
    """The steady energy release rate of a delamination that frees ``elements`` from the rest
    of the section (R18 section 3.6): a dropped ply that delaminates from the plies it covered
    carries no load where it has come off, so as the delamination grows by ``da`` along the
    span, under fixed section forces ``F``,

        G width = 1/2 F^T (S_detached - S_intact) F,

    with ``S`` the section flexibilities with and without the elements. It holds once the
    delamination is longer than the jump's decay lengths (the end effects at its two ends
    then move with it); a short one releases less where the ply end's corner singularity is
    weaker than a crack's. ``width`` defaults to the boundary between ``elements`` and the
    rest (``interface_length``). Straight prismatic sections, conforming meshes.
    """
    an = analysis
    an.mesh.require("the energy release of a delamination (delamination_release)")
    if an.mesh.ties:
        raise NotImplementedError("delamination_release: meshes with tied nodes are not supported")
    if an._rates is not None or an.taper_rates is not None:
        raise NotImplementedError("delamination_release: straight, prismatic sections only")
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    F = np.asarray(forces, dtype=np.float64).reshape(6)
    detached, _ = drop_mesh(an.mesh, removed=elements)
    S0 = np.asarray(an.flexibility, dtype=np.float64)
    S1 = np.asarray(SolidSectionAnalysis(detached).flexibility, dtype=np.float64)
    b = interface_length(an.mesh, elements) if width is None else float(width)
    if not b > 0.0:
        raise ValueError("width must be positive")
    per = 0.5 * float(F @ (S1 - S0) @ F)
    return DelaminationRelease(per / b, b, per, S0, S1)


def _beam_displacement(an, F: npt.NDArray[np.float64], x: float,
                       nodes: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """3D displacement (n_nodes, 3) at ``x`` of the Saint-Venant state of forces ``F`` at
    ``x = 0`` (forces ``F + x T F`` along the beam), rigid at ``x = 0``: the beam's motion
    from its strains ``psi(x) = P0 F(x)`` (R3) plus the warping ``W0 F + x W1 F``."""
    from anisotropic_section_model.thin_walled.section_analysis import T_RATE

    sol = an._solution
    pa, pb = sol["P0"] @ F, sol["P0"] @ (T_RATE @ F)        # psi = pa + x pb

    def i1(k):                                             # int_0^x psi_k
        return pa[k] * x + pb[k] * x ** 2 / 2

    def i2(k):                                             # int_0^x int_0^x psi_k
        return pa[k] * x ** 2 / 2 + pb[k] * x ** 3 / 6

    y, z = nodes[:, 0], nodes[:, 1]
    th_x, th_y, th_z = i1(5), i1(1), i1(2)
    u = np.empty((nodes.shape[0], 3))
    u[:, 0] = i1(0) + z * th_y - y * th_z
    u[:, 1] = i1(3) + i2(2) - z * th_x
    u[:, 2] = i1(4) - i2(1) + y * th_x
    g = (sol["W0"] @ F + x * (sol["W1"] @ F)).reshape(-1, 3)
    return u + g


@dataclasses.dataclass
class PlyEndField:
    """The singular field at a ply end (``ply_end_field``).

    ``spectrum``: the corner's ``CornerSpectrum`` in the plane through the span and the wall
    normal, corner axes ``frame`` (rows: ``X = x cross n`` along the ply end, ``Y = x`` the
    span, ``Z = n`` the wall normal, in section axes ``(x, y, z)``), angles from ``+x``
    toward ``+n``; ``intensities``: ``K`` of each singular mode (``spectrum.singular_modes``
    order; stresses in corner axes); ``residual``: the fit's relative residual over
    ``n_points`` points within ``radius``.
    """

    spectrum: Any
    frame: npt.NDArray[np.float64]
    intensities: npt.NDArray[np.complex128]
    residual: float
    n_points: int
    radius: float

    @property
    def modes(self):
        """The singular modes, in the order of ``intensities``."""
        return self.spectrum.singular_modes

    def singular_stress(self, r: float, phi: float, sector: Optional[int] = None) -> npt.NDArray[np.float64]:
        """The singular terms' stress (6,), corner axes, at ``(r, phi)`` about the ply end."""
        out = np.zeros(6)
        for K, m in zip(self.intensities, self.modes):
            out += (K * r ** (m.lam - 1.0) * m.stress(phi, sector)[0]).real
        return out


def _corner_sector(mesh: SectionMesh, e: int, start: float, end: float, Q: npt.NDArray[np.float64], label):
    from laminate_constitutive_model import rotate_stiffness_to_axes

    from anisotropic_section_model.solid.corner import CornerSector
    from anisotropic_section_model.solid.material import material_axes

    tilt = 0.0 if mesh.tilt is None else mesh.tilt[e]
    axes = Q @ material_axes(mesh.theta[e], mesh.alpha[e], tilt)
    C = rotate_stiffness_to_axes(mesh.materials[mesh.material_ids[e]].stiffness(), axes)
    return CornerSector(start, end, C, axes, label)


def ply_end_field(response: JumpResponse, node: int, normal: Optional[Sequence[float]] = None,
                  radius: Optional[float] = None, lam_max: float = 2.0, per_sector: int = 4,
                  samples: int = 8) -> PlyEndField:
    """The singular field where a dropped ply ends, at node ``node`` of the side before the
    jump (a corner of the dropped ply's end face, on the face it shares with the ply that
    continues).

    Near the ply end the field is that of a corner in the plane through the span ``x`` and
    the wall normal ``n`` (R18 section 3.7): the continuing ply fills ``pi < phi < 2 pi``
    (angles from ``+x`` toward ``+n``), the dropped ply ``pi/2 < phi < pi``, and beyond the
    drop ``0 < phi < pi/2`` holds the resin pocket's material, or is empty with free faces at
    ``phi = 0`` and ``pi/2`` (a surface drop). The corner's eigenproblem (``solid.corner``)
    gives the exponents; the intensities are fitted to the jump's displacement (Saint-Venant
    with the beam's motion, the decaying field and the relative rigid motion) at the nodes on
    the line through ``node`` along ``n``, at ``samples`` stations either side within
    ``radius`` (default 4 times the longest element edge at the node).

    ``normal`` defaults to the direction from the continuing elements at the node to the
    dropped ones. The elements on each side of the interface at the node must be of one
    material and orientation.
    """
    from anisotropic_section_model.solid.corner import CornerSpectrum, _fit_intensities

    J = response.jump
    before, after = J.before.mesh, J.after.mesh
    node = int(node)
    at = [e for e, c in enumerate(before.elements) if node in set(int(i) for i in c)]
    if not at:
        raise ValueError(f"node {node} belongs to no element of the side before the jump")
    # which of them continue (same nodes and material after the jump)
    to_after = -np.ones(before.nodes.shape[0], dtype=np.int64)
    to_after[J._shared_before] = J._shared_after
    kept = {}
    for e, c in enumerate(after.elements):
        kept[tuple(sorted(int(i) for i in c))] = e
    cont, dropped, pocket = [], [], []
    for e in at:
        key = tuple(sorted(int(to_after[i]) for i in before.elements[e]))
        ea = kept.get(key) if -1 not in key else None
        if ea is not None and after.material_ids[ea] == before.material_ids[e] and \
                np.isclose(after.theta[ea], before.theta[e]):
            cont.append(e)
        else:
            dropped.append(e)
            if ea is not None:
                pocket.append(ea)
    if not cont or not dropped:
        raise ValueError(f"node {node} is not where a dropped ply meets one that continues")
    X = before.nodes
    p0 = X[node]

    def centre(mesh, es):
        return np.mean([mesh.nodes[mesh.elements[e]].mean(axis=0) for e in es], axis=0)

    if normal is None:
        nv = centre(before, dropped) - centre(before, cont)
    else:
        nv = np.asarray(normal, dtype=np.float64).reshape(2)
    nv = nv / np.linalg.norm(nv)
    t = np.array([-nv[1], nv[0]])
    n3 = np.array([0.0, nv[0], nv[1]])
    Q = np.array([np.cross([1.0, 0.0, 0.0], n3), [1.0, 0.0, 0.0], n3])
    for es, what in ((cont, "continuing"), (dropped, "dropped")):
        if len({(before.material_ids[e], round(before.theta[e], 9), round(before.alpha[e], 9)) for e in es}) > 1:
            raise ValueError(f"the {what} elements at node {node} differ in material or orientation")
    secs = [_corner_sector(before, cont[0], np.pi, 2 * np.pi, Q, "continuing"),
            _corner_sector(before, dropped[0], 0.5 * np.pi, np.pi, Q, "dropped")]
    if pocket:
        secs.append(_corner_sector(after, pocket[0], 0.0, 0.5 * np.pi, Q, "pocket"))
    spec = CornerSpectrum(secs, per_sector)
    if radius is None:
        lens = [np.linalg.norm(X[c][:, None, :] - X[c][None, :, :], axis=2).max() for c in
                (before.elements[e] for e in at)]
        radius = 4.0 * float(max(lens))
    R = float(radius)
    scale = float(np.max(np.ptp(X, axis=0)))
    F = response.forces
    pts, disp = [], []
    # stations along the span at the distances of the line's nodes from the corner (the
    # section mesh's grading toward the corner, mirrored into x), at least ``samples`` a side
    d0 = X - p0
    line = np.abs(d0 @ nv)[(np.abs(d0 @ t) <= 1e-9 * scale) & (np.abs(d0 @ nv) <= R) & (np.abs(d0 @ nv) > 0)]
    dist = np.unique(np.r_[line, R * np.arange(1, samples + 1) / samples])
    stations = [0.0] + [s * v for v in dist for s in (-1.0, 1.0)]
    Ra = _rigid(after.nodes)
    for x in stations:
        side = "before" if x <= 0.0 else "after"
        s_, field = response._pick(x, side)
        mesh = s_.analysis.mesh
        d = mesh.nodes - p0
        on = np.nonzero((np.abs(d @ t) <= 1e-9 * scale) & (np.abs(d @ nv) <= R))[0]
        if on.size == 0:
            continue
        g = field(x)[0].reshape(-1, 3)
        u = _beam_displacement(s_.analysis, F, x, mesh.nodes) + g
        if side == "after":
            c = response.rigid
            u = u + (Ra @ c).reshape(-1, 3)
            u[:, 1] += c[5] * x                              # the rotations' x terms
            u[:, 2] -= c[4] * x
        for i in on:
            pts.append((x, float(d[i] @ nv)))
            disp.append(Q @ u[i])
    K, res, npts = _fit_intensities(spec, np.array(pts), np.array(disp), R, lam_max)
    return PlyEndField(spec, Q, K, res, npts, R)
