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

Public API
----------
SectionJump, JumpResponse, drop_mesh.
"""

from __future__ import annotations

import dataclasses
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple

import numpy as np
import numpy.typing as npt

from anisotropic_section_model.solid.mesh import SectionMesh

__all__ = ["SectionJump", "JumpResponse", "drop_mesh"]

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
    """One side's operators, Saint-Venant state and decaying modes (all of them)."""

    def __init__(self, analysis, sign: int):
        an = analysis
        if an.mesh.ties:
            raise NotImplementedError("SectionJump: meshes with tied nodes are not supported; mesh the "
                                      "junctions conformingly")
        if an._rates is not None or an.taper_rates is not None or an.n_dof != an.n_full:
            raise NotImplementedError("SectionJump: both sides must be straight, prismatic sections")
        self.analysis = an
        m = an._matrices
        n = an.n_full
        E = m["E"].toarray()
        Cx = m["Cx"].toarray()
        M = np.zeros((n, n))
        for p in an._points:
            M[np.ix_(p.dofs, p.dofs)] += p.weight * p.Nx.T @ p.C @ p.Nx
        M = 0.5 * (M + M.T)
        E = 0.5 * (E + E.T)
        X = an.mesh.nodes
        L = float(np.max(np.ptp(X, axis=0)))
        self.length = L
        G = Cx - Cx.T
        # E g + G g' - M g'' = 0, g = phi e^(mu x / L): mu^2 Mt phi = E phi + mu Gt phi
        Gt, Mt = G / L, M / L ** 2
        Minv_E = np.linalg.solve(Mt, E)
        Minv_G = np.linalg.solve(Mt, Gt)
        comp = np.block([[np.zeros((n, n)), np.eye(n)], [Minv_E, Minv_G]])
        mu, V = np.linalg.eig(comp)
        # the 12 roots of the Saint-Venant cluster at 0 (defective: they scatter as a power of
        # round-off) are the 12 smallest; the rest pair as +-mu
        order = np.argsort(np.abs(mu))
        gap = float(np.abs(mu[order[11]]) / np.abs(mu[order[12]]))
        central = np.zeros(mu.size, dtype=bool)
        central[order[:12]] = True
        decaying = (sign * mu.real > 0) & ~central
        if gap > _CENTRAL_GAP or int(np.count_nonzero(decaying)) != n - 6:
            raise RuntimeError(f"SectionJump: the 12 Saint-Venant roots do not stand apart (ratio {gap:.2g}) "
                               f"or {int(np.count_nonzero(decaying))} roots decay ({n - 6} expected) on a side "
                               f"with {n} unknowns; the section may be in more than one part or badly scaled")
        self.lam: npt.NDArray[np.complex128] = (mu[decaying] / L).astype(np.complex128)
        Phi = V[:n, decaying]
        Phi = Phi / np.linalg.norm(Phi, axis=0)
        self.phi = Phi
        # axial nodal force on a face of normal +x: p = Cx^T g + M g'
        self.p = Cx.T @ Phi + M @ (Phi * self.lam[None, :])
        self.E, self.Cx, self.M = E, Cx, M

    def saint_venant(self, forces: npt.NDArray[np.float64]) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """``g(0)`` (the warping, no rigid motion) and the axial nodal force ``p`` of the
        Saint-Venant state of ``forces`` at ``x = 0``."""
        an = self.analysis
        sol = an._solution
        P0, W0, W1 = sol["P0"] @ forces, sol["W0"] @ forces, sol["W1"] @ forces
        g = W0
        p = np.zeros(an.n_full)
        for q in an._points:
            eps = q.Z @ P0 + q.B @ W0[q.dofs] + q.Nx @ W1[q.dofs]
            p[q.dofs] += q.weight * q.Nx.T @ (q.C @ eps)
        return np.asarray(g, dtype=np.float64), p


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


@dataclasses.dataclass
class JumpResponse:
    """The field of a jump under section forces (``SectionJump.solve``).

    ``a_before``, ``a_after``: the amplitudes of each side's decaying modes;
    ``rigid``: the rigid motion of the side after relative to the side before at the jump;
    ``residual``: the relative residual of the matching equations (round-off when every mode
    is kept).
    """

    jump: "SectionJump"
    forces: npt.NDArray[np.float64]
    a_before: npt.NDArray[np.complex128]
    a_after: npt.NDArray[np.complex128]
    rigid: npt.NDArray[np.float64]
    residual: float

    def _side(self, x: float):
        return (self.jump._before, self.a_before) if x < 0 else (self.jump._after, self.a_after)

    def decaying_displacement(self, x: float, side: Optional[str] = None) -> npt.NDArray[np.float64]:
        """The decaying part of the displacement at ``x`` (n_nodes of that side, 3): the end
        effect of the jump. At ``x = 0`` give ``side`` (``"before"`` or ``"after"``)."""
        s, a = self._pick(x, side)
        return (s.phi @ (a * np.exp(s.lam * x))).real.reshape(-1, 3)

    def _pick(self, x: float, side: Optional[str]):
        if side is None:
            if x == 0.0:
                raise ValueError("at x = 0 say which side: side='before' or 'after'")
            return self._side(x)
        if side not in ("before", "after"):
            raise ValueError("side must be 'before' or 'after'")
        return (self.jump._before, self.a_before) if side == "before" else (self.jump._after, self.a_after)

    def point_stresses(self, x: float, side: Optional[str] = None):
        """``PointStress`` at every quadrature point of the side's mesh at ``x``: the
        Saint-Venant state of the forces at ``x`` (moments change along the beam with the
        shear forces) plus the jump's decaying field."""
        from anisotropic_section_model.thin_walled.section_analysis import T_RATE

        s, a = self._pick(x, side)
        an = s.analysis
        w = a * np.exp(s.lam * x)
        g = s.phi @ w
        gp = s.phi @ (w * s.lam)
        base = an.point_stresses(self.forces + x * (T_RATE @ self.forces))
        out = []
        for q, ps in zip(an._points, base):
            eps = (q.B @ g[q.dofs] + q.Nx @ gp[q.dofs]).real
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
        below ``tol`` times its size at the jump (its slowest excited modes' reach)."""
        s, a = self._pick(0.0, side)
        g0 = np.linalg.norm(s.phi @ a)
        if g0 == 0.0:
            return 0.0
        # the envelope sum_k |a_k| |phi_k| e^(Re lambda x) bounds the field; find where it is tol g0
        amp = np.abs(a)
        rates = np.abs(s.lam.real)
        hi = 1.0 / max(float(rates.min()), 1e-300)
        x = 0.0
        for _ in range(200):
            env = float(np.sum(amp * np.exp(-rates * x)))
            if env <= tol * g0:
                break
            x += 0.05 * hi
        lo_x, hi_x = max(0.0, x - 0.05 * hi), x
        for _ in range(60):
            mid = 0.5 * (lo_x + hi_x)
            if float(np.sum(amp * np.exp(-rates * mid))) > tol * g0:
                lo_x = mid
            else:
                hi_x = mid
        return float(hi_x)


def _turn(an, q, ps, sig, axes: str) -> npt.NDArray[np.float64]:
    """``sig`` (section axes) in the point's material or wall axes, as ``PointStress`` has them."""
    from laminate_constitutive_model.laminate_materials_3d import bond_matrix_3d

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
    gives it); nodes of either side that the other lacks are on that side's free end face.
    ``map_before`` instead maps ``before``'s nodes into ``after`` (a ply that starts: give the
    longer side as ``after``). Every decaying mode of each side is kept, from a dense
    eigensolution of size six times the side's nodes: meshes up to a few hundred nodes.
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
        """The decaying roots of ``side`` (``"before"``: ``Re lambda > 0``; ``"after"``: ``< 0``)."""
        if side not in ("before", "after"):
            raise ValueError("side must be 'before' or 'after'")
        return (self._before if side == "before" else self._after).lam.copy()

    def solve(self, forces: npt.ArrayLike) -> JumpResponse:
        """The jump's field under section forces ``forces`` (6,), order ``FORCES``, the same on
        both sides at ``x = 0``."""
        F = np.asarray(forces, dtype=np.float64).reshape(6)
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
        return JumpResponse(self, F, sol[:mb], sol[mb:mb + ma], sol[mb + ma:].real, res)
