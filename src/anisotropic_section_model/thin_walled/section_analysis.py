# anisotropic_section_model/thin_walled/section_analysis.py
"""Saint-Venant analysis of anisotropic thin-walled sections.

Builds the fully coupled 6 x 6 Timoshenko stiffness of a thin-walled section
from the laminates of its walls, by the Giavotto method applied to wall
mid-lines. Open, closed and multi-cell sections are handled by the same
equations: no shear-flow bookkeeping, cell loops or cut points are needed,
because the warping is solved for directly.

Beam kinematics (right-handed, rotations by the right-hand rule)
----------------------------------------------------------------
The section's rigid motion, its out-of-plane warping and, by default, its movement in its own
plane::

    u_x(x, y, z) = u - y theta_z + z theta_y + warping
    u_y = v - z theta_x + movement,   u_z = w + y theta_x + movement

Generalised strains, in this order (``STRAINS``)::

    psi = [eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]
    eps = u',  kappa_y = theta_y',  kappa_z = theta_z',
    gamma_xy = v' - theta_z,  gamma_xz = w' + theta_y,  phi = theta_x'

and the work-conjugate section forces (``FORCES``)::

    F = [N, M_y, M_z, V_y, V_z, T]
    N = int sigma,  M_y = int z sigma,  M_z = -int y sigma,
    V_y = int tau_xy,  V_z = int tau_xz,  T = int (y tau_xz - z tau_xy)

Beam equilibrium with no distributed load: ``N', V', T' = 0``,
``M_y' = V_z`` and ``M_z' = -V_y``.

Wall kinematics (Kirchhoff walls)
---------------------------------
Each wall carries an axial warping ``w(s)`` of its mid-surface. Through the
thickness the wall follows Kirchhoff plate kinematics (``gamma_xn = 0``). On a
straight wall with tangent ``t``, normal ``n = (-t_z, t_y)``,
``h = y t_z - z t_y`` and ``r_n = y n_z - z n_y``, the wall strains are::

    eps_xx   = eps + z kappa_y - y kappa_z                       + dw/dx
    gamma_xs = t_y gamma_xy + t_z gamma_xz + h phi               + dw/ds
    kappa_xx = n_z kappa_y - n_y kappa_z
               - (n_y gamma_xy' + n_z gamma_xz' + r_n phi')
    kappa_xs = -2 phi

or ``e_w = Z psi + Y psi' + B w_hat + N_x w_hat'`` in discrete form. The
``Y`` term is the wall bending caused by a varying transverse shear strain;
its reaction is the wall's Kirchhoff transverse shear force
``Q_x = dM_xx/dx``. The wall law is the condensed in-plane wall stiffness
(4 x 4, order ``WALL_STRAINS``).

Weak form (Giavotto, Borri et al. 1983; Blasques and Stolpe 2012)
----------------------------------------------------------------
For section forces that vary linearly along the beam, warping and strains are
``w_hat = w0 + x w1`` and ``psi = psi0 + x psi1``. With ``E = int B^T K B``,
``C = int B^T K N_x``, ``R = int B^T K Z``, ``L = int N_x^T K Z``,
``L_y = int B^T K Y``, ``A = int Z^T K Z``, ``Q = int Z^T K Y`` and ``D`` the
warping modes that equal rigid motions (``w = 1, y, z``)::

    [E   R  D] [w1  ]   [0     ]
    [R^T A  0] [psi1] = [T F0  ]
    [D^T 0  0] [lam1]   [0     ]

    [E   R  D] [w0  ]   [-(C - C^T) w1 + (L - L_y) psi1         ]
    [R^T A  0] [psi0] = [F0 - (L - L_y)^T w1 - (Q - Q^T) psi1   ]
    [D^T 0  0] [lam0]   [0                                      ]

``T`` maps forces to their rate along the beam (``M_y' = V_z``,
``M_z' = -V_y``). With ``e_w = Phi F0`` at ``x = 0``, the flexibility is
``int Phi^T K Phi ds`` and the stiffness is its inverse. The derivation is in
docs/proofs/section/saint_venant_thin_walled.md.

In-plane movement (``hoop="deformable"``, the default)
----------------------------------------------------
The walls also move in the section plane as a frame, ``u_s`` along and ``u_n`` across each wall
(``thin_walled.in_plane``), and keep all six wall strains with the full ``ABD``. The movement
joins ``w_hat`` in the same equations: ``eps_ss = du_s/ds`` and ``kappa_ss = -d2u_n/ds2`` in ``B``,
``gamma_xs += du_s/dx`` and ``kappa_xs -= 2 d2u_n/dsdx`` in ``N_x``, and the section's three rigid
motions in its plane in ``D``. ``hoop="free"`` and ``"restrained"`` keep the section rigid in its
plane, as textbook shear flow does.

Discretisation: cubic Lagrange elements for ``w`` along each wall (``n_sub``
per wall), shared at section points. On straight walls the exact warping is
at most cubic, so one element per wall is exact; so is one frame element for the movement.

Public API
----------
STRAINS, FORCES, ThinWalledSectionAnalysis.

See Also
--------
docs/element_library/thin_walled_section_analysis.md
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from functools import cached_property
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Mapping, Optional, Sequence, Set, Tuple, Union

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.stage_log import stage
from anisotropic_section_model.thin_walled.layer_warping import layer_shears, layer_warping
from anisotropic_section_model.thin_walled.laminate import WallLaminate, ply_density
from anisotropic_section_model.thin_walled.thin_walled_geometry import (
    MidlineGeometry,
)
from anisotropic_section_model.thin_walled.wall_stiffness import (
    condensed_wall_stiffness,
)

STRAINS: Tuple[str, ...] = ("eps", "kappa_y", "kappa_z", "gamma_xy", "gamma_xz", "phi")
FORCES: Tuple[str, ...] = ("N", "M_y", "M_z", "V_y", "V_z", "T")
CLASSICAL = (0, 1, 2, 5)  # [eps, kappa_y, kappa_z, phi]
WALL_STRAINS: Tuple[str, ...] = ("eps_xx", "gamma_xs", "kappa_xx", "kappa_xs")
#: second-order section terms (``ThinWalledSectionAnalysis.geometric_terms``)
GEOMETRIC_TERMS: Tuple[str, ...] = ("N", "S_y", "S_z", "W", "V_y", "V_z", "Q_r")

if TYPE_CHECKING:  # pragma: no cover - typing only
    from anisotropic_section_model.thin_walled.hygrothermal import HygrothermalSectionResponse
    from anisotropic_section_model.thin_walled.junctions import Joints
    from anisotropic_section_model.thin_walled.pressure import PressureResponse
    from anisotropic_section_model.thin_walled.skin_contact import SkinContact

#: ``hoop`` options: a section that deforms in its own plane, or one rigid in its plane whose
#: walls are free of hoop resultants or held against hoop curvature (``wall_law``)
HOOP_OPTIONS = ("deformable", "free", "restrained")
#: ``junctions`` options: walls that run to the section points, or that end at each other's faces
JUNCTION_OPTIONS = ("points", "faces")
#: rows of the first end's ``(u_y, u_z, theta)`` among a deformable wall element's unknowns
RIGID_ROWS = [4, 5, 6]
#: the wall strains of ``WALL_STRAINS`` among the six of ``WallLaminate.ABD``
KEPT_ROWS = (0, 2, 3, 5)

# Force-rate map: F' = T_RATE @ F for a beam with no distributed load.
T_RATE = np.zeros((6, 6))
T_RATE[1, 4] = 1.0   # M_y' = V_z
T_RATE[2, 3] = -1.0  # M_z' = -V_y

_XI_NODES = np.array([-1.0, -1.0 / 3.0, 1.0 / 3.0, 1.0])
_GAUSS_X, _GAUSS_W = np.polynomial.legendre.leggauss(5)


def _cubic_lagrange(xi: float) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """Cubic Lagrange shape functions and d/dxi at ``xi`` (nodes -1, -1/3, 1/3, 1)."""
    N = np.ones(4)
    dN = np.zeros(4)
    for i in range(4):
        others = [j for j in range(4) if j != i]
        den = np.prod([_XI_NODES[i] - _XI_NODES[j] for j in others])
        N[i] = np.prod([xi - _XI_NODES[j] for j in others]) / den
        dN[i] = sum(
            np.prod([xi - _XI_NODES[j] for j in others if j != k]) for k in others
        ) / den
    return N, dN


_SPARSE_FROM = 400   # systems this size and larger are factorised sparse (a blade cut has thousands of DOFs)


def _scatter(nd: int, blocks: List[Tuple[npt.NDArray[np.int64], npt.NDArray[np.float64]]]) -> sp.csr_matrix:
    """The ``nd x nd`` sparse sum of square ``blocks``, each on its own dofs.

    A wall element couples only its own nodes. A deformable section of a blade has thousands of
    unknowns, and a beam keeps one analysis per station, so the matrices are never kept dense."""
    rows = np.concatenate([np.repeat(d, len(d)) for d, _ in blocks])
    cols = np.concatenate([np.tile(d, len(d)) for d, _ in blocks])
    M = sp.csr_matrix((np.concatenate([b.ravel() for _, b in blocks]), (rows, cols)), shape=(nd, nd))
    M.eliminate_zeros()
    return M


def _bordered(E: sp.spmatrix, D: npt.NDArray[np.float64]) -> sp.csc_matrix:
    """The saddle matrix ``[[E, D], [D^T, 0]]``."""
    return sp.bmat([[E, sp.csr_matrix(D)], [sp.csr_matrix(D.T), None]], format="csc")


def _solve(S: Union[npt.NDArray[np.float64], sp.spmatrix], rhs: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Solve the section system; a strain with no wall strain (shear-rigid direction) takes the minimum-norm value."""
    if S.shape[0] >= _SPARSE_FROM:
        try:
            x = spla.splu(sp.csc_matrix(S)).solve(np.asarray(rhs, dtype=np.float64))
            if np.all(np.isfinite(x)):
                return x
        except RuntimeError:            # exactly singular
            pass
    dense = S if isinstance(S, np.ndarray) else S.toarray()
    try:
        return np.linalg.solve(dense, rhs)
    except np.linalg.LinAlgError:
        return np.linalg.lstsq(dense, rhs, rcond=None)[0]


def wall_law(laminate: WallLaminate, hoop: str = "free") -> npt.NDArray[np.float64]:
    """Wall stiffness (4, 4) in order ``WALL_STRAINS``, or (6, 6) for ``hoop="deformable"``.

    ``hoop="free"`` (default): the hoop force and moment are free (``N_ss = 0``,
    ``M_ss = 0``).
    ``hoop="restrained"``: the wall's hoop curvature is held at zero
    (``kappa_ss = 0``) while the hoop force stays free, which is stiffer; GBT
    cross-section modes need it, since the modes carry the hoop bending. For walls with ``B = 0`` the two differ only in the wall
    plate-bending terms (through ``D12`` and ``D26``); for unsymmetric walls the
    membrane terms differ too.
    ``hoop="deformable"``: the wall keeps its hoop strains, which the section's movement in its
    own plane gives (``thin_walled.in_plane``), so its law is the full ``ABD``.
    """
    if hoop not in HOOP_OPTIONS:
        raise ValueError(f"hoop must be one of {HOOP_OPTIONS}, got {hoop!r}")
    if hoop == "deformable":
        return np.array(laminate.ABD(), dtype=np.float64)
    if hoop == "restrained":
        ws = condensed_wall_stiffness(laminate, ("N_ss",))
        keep = [ws.index(n) for n in WALL_STRAINS]
        return ws.matrix[np.ix_(keep, keep)].copy()
    ws = condensed_wall_stiffness(laminate, ("N_ss", "M_ss"))
    assert ws.strains == WALL_STRAINS
    return ws.matrix.copy()


@dataclass(frozen=True)
class _GaussPoint:
    """Strain operators at a wall point, on ``n`` wall strains: the four ``WALL_STRAINS`` of a
    section rigid in its plane, or all six of ``WallLaminate.ABD`` of a deformable one, whose
    element unknowns are the wall's warping and then its movement in the section plane."""

    Z: npt.NDArray[np.float64]         # (n, 6)  strains from psi
    Y: npt.NDArray[np.float64]         # (n, 6)  strains from psi'
    B_local: npt.NDArray[np.float64]   # (n, e) strains from the element's unknowns
    Nx_local: npt.NDArray[np.float64]  # (n, e) strains from their x-derivatives
    dofs: npt.NDArray[np.int64]        # (e,) the element's unknowns
    n_dof: int
    K: npt.NDArray[np.float64]         # (n, n)
    weight: float                      # ds weight
    wall_id: int
    position: npt.NDArray[np.float64]
    normal: npt.NDArray[np.float64]
    thickness: float
    U_local: npt.NDArray[np.float64]   # (1 or 3, e) displacement: warping, then u_y, u_z
    deformable: Optional["_GaussPoint"] = None
    rigid: Optional[npt.NDArray[np.float64]] = None   # (e, 3) unknowns when the wall moves with its first end
    warping: int = 4                   # how many of the unknowns, the first ones, are warping
    #: (3,) membrane shear that the rigid arms of the element's ends make, per ``[gamma_xy, gamma_xz, phi]``: part of ``Z``
    arm_shear: Optional[npt.NDArray[np.float64]] = None

    @property
    def across(self) -> bool:
        """Whether this is a point of a line across two skins that touch: no thickness, which the buried ends lack too, but arms."""
        return not self.thickness and self.arm_shear is not None

    @property
    def law(self) -> "_GaussPoint":
        """The point's operators in the section's own Saint-Venant problem: those of the
        deformable section, or this point's."""
        return self if self.deformable is None else self.deformable

    @property
    def kept(self) -> List[int]:
        """Rows of ``WALL_STRAINS`` among this point's wall strains."""
        return list(KEPT_ROWS) if self.K.shape[0] == 6 else [0, 1, 2, 3]

    def strains(self, P0, P1, W0, W1) -> npt.NDArray[np.float64]:
        """Wall strains of beam strains ``P0 + x P1`` and unknowns ``W0 + x W1`` at ``x = 0``."""
        return self.Z @ P0 + self.Y @ P1 + self.warping_strains(W0[self.dofs]) + self.Nx_local @ W1[self.dofs]

    def warping_strains(self, W: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """``B_local @ W``: wall strains of the element's unknowns ``W`` (e,) or (e, m).

        The wall's rigid movement in the section plane strains nothing. It is taken off first,
        or its round-off, over the square of the wall's length, would show in ``kappa_ss``."""
        if self.rigid is not None:
            W = W - self.rigid @ W[RIGID_ROWS]
        return self.B_local @ W

    def _dense(self, local: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        out = np.zeros((local.shape[0], self.n_dof))
        np.add.at(out.T, self.dofs, local.T)  # out[:, dofs] += local, repeated dofs summed
        return out

    @property
    def B(self) -> npt.NDArray[np.float64]:
        """(n, ndof) strains from the unknowns."""
        return self._dense(self.B_local)

    @property
    def Nx(self) -> npt.NDArray[np.float64]:
        """(n, ndof) strains from their x-derivatives."""
        return self._dense(self.Nx_local)


def _mass_moments(lam: WallLaminate) -> Tuple[float, float, float]:
    """``int rho n^k dn``, ``k = 0, 1, 2``, of a wall about its reference line."""
    n = lam.interfaces
    rho = np.array([ply_density(p) for p in lam.lcm_plies])
    m0, m1, m2 = (float(rho @ np.diff(n ** (k + 1))) / (k + 1) for k in range(3))
    return m0, m1, m2


class ThinWalledSectionAnalysis:
    """Saint-Venant stiffness and section properties of a thin-walled section.

    Parameters
    ----------
    section : MidlineGeometry
        Mid-line geometry. Coordinates ``(y, z)``; results are about its origin.
    laminates : mapping int -> WallLaminate
        Laminate of each ``laminate_id`` used by the walls.
    hoop : {"deformable", "free", "restrained"}, optional
        What the section does in its own plane. ``"deformable"`` (default): the walls move
        in the section plane, as a frame, so the Poisson contraction and hoop bending that
        axial, shear and twist strains cause are carried by the walls against each other
        (``thin_walled.in_plane``). The other two keep the section rigid in its plane, the
        assumption of textbook shear flow: ``"free"`` lets every wall contract and bend on its
        own (``N_ss = M_ss = 0``), whether or not the walls fit together, and ``"restrained"``
        holds the walls' hoop curvature at zero; see ``wall_law``.
    n_sub : int, optional
        Cubic elements per wall (default 1, exact for straight walls).
    initial_curvature : tuple of float, optional
        ``(k_X, k_Y, k_Z)``, frame B rates [1/m] at which the section frame turns along the beam: curvatures
        about ``X`` and ``Y`` (prebend, sweep) and the pretwist rate ``k_Z`` about ``+Z``,
        as ``solid.SolidSectionAnalysis(initial_curvature=)``. The stiffness, flexibility,
        centres and mass are then those of the curved and twisted beam: the wall strains to
        first order in the rates times the section size, with the walls free to move in the
        section plane against their hoop stiffness (``thin_walled.initial_curvature``; R12
        section 8).
        Not for ``hoop="restrained"``. Wall strains and the Benscoter and third-order data are
        not available for such a section yet.

    junctions : {"points", "faces"}, optional
        Where a wall's own material ends. ``"points"`` (default): at its section points, so the
        last part of a web is counted inside the wall it stands on. ``"faces"``: at the face of
        the wall it meets (``thin_walled.junctions``). The mid-lines stay where they are; the
        part of a wall between its section point and its own material has no stiffness or mass of
        its own and carries the wall's shear flow with the transverse shear of the wall it stands
        on. Not with ``hoop="free"``. Not built yet: the layup derivatives of the
        Benscoter and second-order terms, of a taper coupling, of a curved section and of the GBT
        matrices.

    Attributes
    ----------
    n_dof : int
        Warping unknowns (``w`` at the nodes of the wall mesh).
    n_law_dof : int
        Unknowns of the section's Saint-Venant problem: the warping ones, followed for a
        deformable section by those of its movement in its plane.
    point_dof : dict
        Warping unknown of each section point.

    Notes
    -----
    All results are in the order ``STRAINS`` / ``FORCES`` and about the
    section's coordinate origin. See the module docstring for the weak form.
    """

    def __init__(
        self,
        section: MidlineGeometry,
        laminates: Mapping[int, WallLaminate],
        hoop: str = "deformable",
        n_sub: int = 1,
        initial_curvature: Optional[Tuple[float, float, float]] = None,
        junctions: str = "points",
    ) -> None:
        if n_sub < 1:
            raise ValueError(f"n_sub must be at least 1, got {n_sub}")
        missing = sorted({w.laminate_id for w in section.walls} - set(laminates))
        if missing:
            raise ValueError(f"no laminate given for laminate ids {missing}")
        self.section = section
        self.laminates = dict(laminates)
        self.hoop = hoop
        self.n_sub = int(n_sub)
        if junctions not in JUNCTION_OPTIONS:
            raise ValueError(f"junctions must be one of {JUNCTION_OPTIONS}, got {junctions!r}")
        self.junctions = junctions
        from anisotropic_section_model.thin_walled.junctions import webs_on_foam

        webs_on_foam(section, self.laminates, warn=True)
        #: the section as it was given; ``section`` has the pieces of a wall slid onto its own material
        #: (``junctions="faces"``, ``thin_walled.junctions.trimmed_walls``)
        self._drawn = section
        #: the joints it shares with its neighbours along a beam (``_joined_as``)
        self._shared: Optional["Joints"] = None
        #: the breaks, stands and foot nodes given by another station (``_joined_as``)
        self._joints_of: Optional[Tuple[Dict, Dict, Dict]] = None
        if junctions == "faces":
            if hoop == "free":
                raise NotImplementedError('junctions="faces" needs hoop="deformable" (or "restrained", the section '
                                          'under the GBT modes): with hoop="free" a section rigid in its plane is '
                                          "textbook shear flow, whose walls run to the section points")
            from anisotropic_section_model.thin_walled.junctions import trimmed_walls

            trimmed = trimmed_walls(section, self.laminates)
            trimmed.warn(stacklevel=2)
            self.section, self._ends = trimmed.section, trimmed.ends
            section = self.section
        else:
            from anisotropic_section_model.thin_walled.junctions import WallEnd

            self._ends = {w.wall_id: (WallEnd(), WallEnd()) for w in section.walls}
        self.initial_curvature: Tuple[float, float, float] = (0.0, 0.0, 0.0)
        self._rates: Optional[Tuple[float, float, float]] = None
        if initial_curvature is not None:
            kX, kY, kZ = (float(v) for v in initial_curvature)
            self.initial_curvature = (kX, kY, kZ)
            if kX or kY or kZ:
                if hoop == "restrained":
                    raise NotImplementedError('initial_curvature needs hoop="deformable" or "free": the walls of a '
                                              "curved or twisted beam bend round the section")
                along = section.tangent(section.walls[0])
                if all(abs(float(along[0] * t[1] - along[1] * t[0])) < 1e-6 for t in map(section.tangent, section.walls)):
                    raise ValueError(f"section {section.section_id}: all walls are on one line and carry no shear across it, so its "
                                     "6 x 6 on a curved or twisted beam is round-off. Use a 2D mesh (solid.SectionMesh) with "
                                     "initial_curvature, or the straight section with SectionAnalysis.with_pretwist")
                # engine (x, y, z) = B's (Z, Y, X), a reflection: the rates change sign
                self._rates = (-kZ, -kY, -kX)
        #: where two skins touch (``section.touching``, ``thin_walled.skin_contact``)
        self._contacts = self._touching()
        used = {w.laminate_id for w in section.walls}
        #: the section moves in its own plane
        self.deformable = hoop == "deformable"
        # a deformable section's warping points (torsional warping, restrained warping, axial
        # stiffness) take the wall law free of hoop resultants
        self._wall_laws = {lid: wall_law(self.laminates[lid], "free" if self.deformable else hoop) for lid in used}
        self._full_laws = {lid: wall_law(self.laminates[lid], "deformable") for lid in used} if self.deformable else {}
        self._build_dofs()

    # ------------------------------------------------------------------ #
    # Discretisation
    # ------------------------------------------------------------------ #
    def _build_dofs(self) -> None:
        sec = self.section
        point_dof: Dict[int, int] = {pid: i for i, pid in enumerate(sorted(sec.points))}
        n = len(point_dof)
        self._set_breaks()
        self._wall_dofs: Dict[int, List[int]] = {}
        self._wall_node_s: Dict[int, npt.NDArray[np.float64]] = {}
        for w in sec.walls:
            ends = self._breaks[w.wall_id]
            wd = [point_dof[w.start]]
            for _ in range(3 * (len(ends) - 1) - 1):
                wd.append(n)
                n += 1
            wd.append(point_dof[w.end])
            self._wall_dofs[w.wall_id] = wd
            self._wall_node_s[w.wall_id] = np.concatenate(
                [np.linspace(a, b, 4)[:-1] for a, b in zip(ends[:-1], ends[1:])] + [ends[-1:]])
        for (wall_id, e), (host, i) in self._stands.items():     # a wall that leans ends on the node under it
            self._wall_dofs[wall_id][-e] = self._wall_dofs[host][3 * i]
        self.n_dof = n
        self.point_dof = point_dof
        self._in_plane_dofs: Dict[int, List[npt.NDArray[np.int64]]] = {}
        #: the slip of a wall's buried end, ``{(wall id, 0 or 1): unknown}`` (``thin_walled.junctions``)
        self._slip_dofs: Dict[Tuple[int, int], int] = {}
        if self.deformable:
            n = self._build_in_plane_dofs(n)
        for w in sec.walls:
            for k, end in enumerate(self._ends[w.wall_id]):
                if end.shear is not None:
                    self._slip_dofs[(w.wall_id, k)] = n
                    n += 1
        if not self.deformable:                   # the slips are warpings of a section rigid in its plane
            self.n_dof = n
        self.n_law_dof = n

    def wall_span(self, wall_id: int) -> Tuple[float, float]:
        """Distances along wall ``wall_id``, from its first section point, between which its own
        material lies: the whole wall, or with ``junctions="faces"`` the part between its ends
        (``thin_walled.junctions``). The wall's elements, strains and stresses are on this part."""
        w = self.section.wall(wall_id)
        first, last = self._ends[wall_id]
        return float(first.clear), self.section.length(w) - float(last.clear)

    def _set_breaks(self) -> None:
        """The ends of each wall's elements, ``n_sub`` equal ones on its own material, and one more
        where a wall that leans stands on it: its shear flow enters there, at the foot of the
        normal through its end (``WallEnd.lean``), so the wall under it has a node there."""
        sec = self.section
        self._breaks: Dict[int, npt.NDArray[np.float64]] = {}
        #: ``{(wall id, end): (the wall under it, the index of its node there)}``
        self._stands: Dict[Tuple[int, int], Tuple[int, int]] = {}
        #: ``{wall id: the indices of the nodes put in for a foot}``
        self._foot_nodes: Dict[int, List[int]] = {}
        if self._joints_of is not None:
            self._breaks, self._stands, self._foot_nodes = self._joints_of
            return
        for w in sec.walls:
            s0, s1 = self.wall_span(w.wall_id)
            self._breaks[w.wall_id] = np.linspace(s0, s1, self.n_sub + 1)
        feet: List[Tuple[int, int, int, float, float]] = []
        for w in sec.walls:
            for e, end in enumerate(self._ends[w.wall_id]):
                if end.host is None:
                    continue
                host = sec.wall(end.host)
                joint = w.end if e else w.start
                pid = joint if end.near is None else end.near
                s = float(end.lean) if host.start == pid else sec.length(host) - float(end.lean)
                s0, s1 = self.wall_span(host.wall_id)
                gap = 0.02 * (s1 - s0) / self.n_sub
                if s0 + gap < s < s1 - gap:
                    feet.append((w.wall_id, e, host.wall_id, s, gap))
                    continue
                # beside a point between two pieces of the wall under it, the end hangs from that point
                side = int(s > 0.5 * (s0 + s1))
                point = host.end if side else host.start
                if point != joint and end.lean > 0.0 and self._runs_on(point):
                    self._stands[(w.wall_id, e)] = (host.wall_id, -1 if side else 0)
        for _, _, under, s, gap in feet:
            ends = self._breaks[under]
            if np.min(np.abs(ends - s)) > gap:
                self._breaks[under] = np.sort(np.append(ends, s))
        for wall_id, e, under, s, _ in feet:
            self._stands[(wall_id, e)] = (under, int(np.argmin(np.abs(self._breaks[under] - s))))
        self._stands = {key: (under, i % len(self._breaks[under])) for key, (under, i) in self._stands.items()}
        for under, ends in self._breaks.items():
            even = np.linspace(ends[0], ends[-1], self.n_sub + 1)
            self._foot_nodes[under] = [i for i, s in enumerate(ends) if np.min(np.abs(even - s)) > 1e-12 * ends[-1]]

    def _runs_on(self, pid: int) -> bool:
        """Whether section point ``pid`` lies between two walls, and no more, that carry on into each other."""
        from anisotropic_section_model.thin_walled.junctions import CARRY_ON

        out = [self.section.tangent(w) * (1.0 if w.start == pid else -1.0) for w in self.section.walls
               if pid in (w.start, w.end)]
        return len(out) == 2 and float(out[0] @ out[1]) <= -np.cos(np.radians(CARRY_ON))

    def _touching(self) -> List["SkinContact"]:
        touching = self.section.touching
        return [] if touching is None else touching.contacts(self.section, self.laminates)

    def _joined_as(self, joints: "Joints", other: Optional["ThinWalledSectionAnalysis"] = None
                   ) -> "ThinWalledSectionAnalysis":
        """This section (``junctions="faces"``) with the ``joints`` it shares with its neighbours along a
        beam (``thin_walled.junctions.shared_joints``): the same walls carry on. With ``other``, a
        neighbour that has them already, the same feet have a node under them too, on the same wall and
        in the same element. Two stations of a beam need that to be compared unknown by unknown
        (``thin_walled.gbt_taper``); each keeps its own faces and lengths."""
        from anisotropic_section_model.thin_walled.junctions import trimmed_walls

        c = type(self)(self._drawn, self.laminates, hoop=self.hoop, n_sub=self.n_sub, junctions=self.junctions)
        c.section, c._ends, _ = trimmed_walls(self._drawn, self.laminates, joints)
        c._shared = joints
        c._contacts = c._touching()
        sec = c.section
        if other is None:
            c._build_dofs()
            return c
        breaks: Dict[int, npt.NDArray[np.float64]] = {}
        for w in sec.walls:
            s0, s1 = c.wall_span(w.wall_id)
            ends = np.linspace(s0, s1, self.n_sub + 1)
            for i in other._foot_nodes[w.wall_id]:
                # its feet, held off the nodes either side
                feet = []
                for (wall_id, e), stand in other._stands.items():
                    if stand == (w.wall_id, i):
                        end = c._ends[wall_id][e]
                        web = sec.wall(wall_id)
                        foot = sec.points[web.end if e else web.start]
                        if end.host is not None:
                            under = sec.wall(end.host)
                            near = (web.end if e else web.start) if end.near is None else end.near
                            foot = sec.points[near] + (float(end.lean) if under.start == near else -float(end.lean)) * sec.tangent(under)
                        feet.append(float((foot - sec.points[w.start]) @ sec.tangent(w)))
                gap = 0.02 * (s1 - s0) / self.n_sub
                ends = np.insert(ends, i, np.clip(np.mean(feet), ends[i - 1] + gap, ends[i] - gap))
            breaks[w.wall_id] = ends
        c._joints_of = (breaks, dict(other._stands), {k: list(v) for k, v in other._foot_nodes.items()})
        c._build_dofs()
        return c

    def _build_in_plane_dofs(self, first: int) -> int:
        """Number the in-plane unknowns from ``first``: ``(u_y, u_z, theta)`` of the section points
        and of the nodes between a wall's elements, then each element's three bubbles."""
        sec = self.section
        self._check_connected()
        n = first + 3 * len(self.point_dof)
        frame_nodes: Dict[int, List[int]] = {}
        for w in sec.walls:
            nodes = [first + 3 * self.point_dof[w.start]]
            for _ in range(len(self._breaks[w.wall_id]) - 2):
                nodes.append(n)
                n += 3
            nodes.append(first + 3 * self.point_dof[w.end])
            frame_nodes[w.wall_id] = nodes
        for (wall_id, e), (host, i) in self._stands.items():
            frame_nodes[wall_id][-e] = frame_nodes[host][i]
        for w in sec.walls:
            nodes = frame_nodes[w.wall_id]
            elements = []
            for i, j in zip(nodes[:-1], nodes[1:]):
                elements.append(np.r_[i:i + 3, j:j + 3, n:n + 3].astype(np.int64))
                n += 3
            self._in_plane_dofs[w.wall_id] = elements
        from anisotropic_section_model.thin_walled.in_plane import FrameNodes

        #: the frame's nodes, by their first unknown
        self._frame = FrameNodes(
            {node: self._frame_node(w, j) for w in sec.walls for j, node in enumerate(frame_nodes[w.wall_id])},
            [(int(d[0]), int(d[3]), float(le), sec.tangent(w)) for w in sec.walls
             for d, le in zip(self._in_plane_dofs[w.wall_id], np.diff(self._breaks[w.wall_id]))])
        return n

    def _check_connected(self) -> None:
        """A deformable section holds together through its walls."""
        parent = {pid: pid for pid in self.section.points}

        def root(a: int) -> int:
            while parent[a] != a:
                a = parent[a]
            return a

        used: Set[int] = set()
        for w in self.section.walls:
            parent[root(w.start)] = root(w.end)
            used.update((w.start, w.end))
        if len({root(p) for p in used}) > 1:
            raise ValueError(f"section {self.section.section_id}: its walls are not joined into one piece, so it has "
                             'no stiffness against moving apart in its plane; take hoop="free" (a section rigid '
                             "in its own plane)")

    def _point(self, w, k: int, xg: float, weight: float = 0.0) -> _GaussPoint:
        """Strain operators at natural coordinate ``xg`` of element ``k`` of wall ``w``.

        The elements lie on the wall's own material (``wall_span``). Where that starts a
        distance ``d`` from the section point, the part in between carries the first node
        rigidly: no shear, ``gamma_xs = 0``, puts the node's warping at
        ``w_point - d (t_y gamma_xy + t_z gamma_xz + h phi + du_s/dx) + slip`` and the frame's
        ``u_n`` at ``u_n + d theta``, with the slip that the wall it stands on allows
        (``_foot_points``). The far end likewise with ``-d``."""
        sec = self.section
        a, _ = sec.endpoints(w)
        t = sec.tangent(w)
        nrm = sec.normal(w)
        ends = self._breaks[w.wall_id]
        s0, s1, last = ends[0], ends[-1], len(ends) - 2
        le = ends[k + 1] - ends[k]
        dof = self._wall_dofs[w.wall_id][3 * k: 3 * k + 4]
        Nsh, dN = _cubic_lagrange(xg)
        dNs = dN * 2.0 / le
        s = ends[k] + 0.5 * le * (1.0 + xg)
        p = a + s * t
        y, z = p
        h = y * t[1] - z * t[0]
        rn = y * nrm[1] - z * nrm[0]
        # (local node, v) of the element's ends that hang off a joint: v runs from the joint to the node
        offs = [(j, v) for j, v, at in ((0, self._arm(w, 0), k == 0), (3, self._arm(w, 1), k == last))
                if at and np.any(v)]
        shear = np.array([0.0, 0.0, 0.0, t[0], t[1], h])
        Z = np.zeros((4, 6))
        Z[0, 0], Z[0, 1], Z[0, 2] = 1.0, z, -y
        Z[1] = shear
        Z[2, 1], Z[2, 2] = nrm[1], -nrm[0]
        Z[3, 5] = -2.0
        Y = np.zeros((4, 6))
        Y[2, 3], Y[2, 4], Y[2, 5] = -nrm[0], -nrm[1], -rn
        arm_shear = None
        for j, v in offs:
            # no shear along v: the node's warping is the joint's less v . (gamma_xy, gamma_xz) + (r x v) phi
            node = a + (s0 if j == 0 else s1) * t
            link = -np.array([0.0, 0.0, 0.0, v[0], v[1], node[0] * v[1] - node[1] * v[0]])
            Z[1] += dNs[j] * link
            arm_shear = dNs[j] * link[3:] + (0.0 if arm_shear is None else arm_shear)
            Y[0] += Nsh[j] * link
        B = np.zeros((4, 4))
        B[1] = dNs
        Nx = np.zeros((4, 4))
        Nx[0] = Nsh
        dofs = np.asarray(dof, dtype=np.int64)
        thickness = self.laminates[w.laminate_id].thickness
        slips = [(j, self._slip_dofs[(w.wall_id, e)]) for j, e, at in ((0, 0, k == 0), (3, 1, k == last))
                 if at and (w.wall_id, e) in self._slip_dofs]
        if not self.deformable:
            if slips:                             # the end's warping is its joint's plus its slip
                B = np.hstack([B, np.zeros((4, len(slips)))])
                Nx = np.hstack([Nx, np.zeros((4, len(slips)))])
                for c, (j, d) in enumerate(slips, start=4):
                    B[1, c], Nx[0, c] = dNs[j], Nsh[j]
                dofs = np.append(dofs, [d for _, d in slips])
            return _GaussPoint(Z, Y, B, Nx, dofs, self.n_dof, self._wall_laws[w.laminate_id], weight * 0.5 * le,
                               w.wall_id, p, nrm, thickness, Nx[:1], arm_shear=arm_shear)
        point = _GaussPoint(Z, Y, B, Nx, dofs, self.n_dof, self._wall_laws[w.laminate_id], weight * 0.5 * le,
                            w.wall_id, p, nrm, thickness, Nx[:1], arm_shear=arm_shear)
        # the same point with all six wall strains: the four above, and those of the wall's
        # movement in the section plane (thin_walled.in_plane)
        from anisotropic_section_model.thin_walled.in_plane import RING_DOFS, ring_rotation, ring_shapes

        ring = ring_shapes(0.5 * (1.0 + xg), le)
        R, V = ring_rotation(t, nrm)
        ne = 4 + RING_DOFS + len(slips)
        kept = list(KEPT_ROWS)
        Z6, Y6 = np.zeros((6, 6)), np.zeros((6, 6))
        B6, N6 = np.zeros((6, ne)), np.zeros((6, ne))
        Z6[kept], Y6[kept] = Z, Y
        B6[kept, :4], N6[kept, :4] = B, Nx
        R0 = R
        for j, v in offs:                         # the end moves with its joint: u + theta x v
            R = R.copy()
            i0 = 0 if j == 0 else 3
            R[i0] += (t[1] * v[0] - t[0] * v[1]) * R0[i0 + 2]
            R[i0 + 1] += (nrm[1] * v[0] - nrm[0] * v[1]) * R0[i0 + 2]
            # and its warping follows the joint's movement along v as it changes along the beam
            N6[2, 4:4 + RING_DOFS] -= dNs[j] * ((v @ t) * R0[i0] + (v @ nrm) * R0[i0 + 1])
        ring9 = slice(4, 4 + RING_DOFS)
        B6[1, ring9], B6[4, ring9] = ring.eps_ss @ R, ring.kappa_ss @ R
        N6[2, ring9] += ring.u_s @ R
        N6[5, ring9] = -2.0 * ring.beta @ R
        for c, (j, _) in enumerate(slips, start=4 + RING_DOFS):
            B6[2, c], N6[0, c] = dNs[j], Nsh[j]
        U = np.zeros((3, ne))
        U[0, :4] = Nsh
        U[1:, ring9] = V @ np.vstack([ring.u_s, ring.u_n]) @ R
        # the ends' movements from the frame's unknowns, those of a short element's far end being
        # relative to its near end: what carries both ends strains nothing, exactly
        own = self._in_plane_dofs[w.wall_id][k]
        i, j = int(own[0]), int(own[3])
        ends_of = self._frame.between(i, j)

        def on_unknowns(rows: npt.NDArray[np.float64], strains: bool = False) -> npt.NDArray[np.float64]:
            moved = [np.zeros((len(rows), 3)) if strains and both else rows[:, 4:7] @ Ti + rows[:, 7:10] @ Tj
                     for _, Ti, Tj, both in ends_of]
            return np.hstack([rows[:, :4], *moved, rows[:, 10:]])

        B6, N6, U = on_unknowns(B6, strains=True), on_unknowns(N6), on_unknowns(U)
        moving = self._frame.rigid(i, j)
        rigid = np.zeros((B6.shape[1], 3))
        rigid[4:4 + len(moving)] = moving
        full = _GaussPoint(Z6, Y6, B6, N6,
                           np.concatenate([dofs, *(np.arange(m, m + 3) for m, *_ in ends_of), own[6:],
                                           np.array([d for _, d in slips], dtype=np.int64)]),
                           self.n_law_dof, self._full_laws[w.laminate_id], weight * 0.5 * le, w.wall_id, p, nrm,
                           thickness, U, rigid=rigid)
        return replace(point, deformable=full)

    def _arm(self, w, e: int) -> npt.NDArray[np.float64]:
        """From the joint that end ``e`` of wall ``w`` hangs from to the wall's first or last node: along
        the wall from its section point, or at a corner along its normal from where the mid-planes meet."""
        end = self._ends[w.wall_id][e]
        if (w.wall_id, e) in self._stands:        # from the node under it on the wall it stands on
            host, i = self._stands[(w.wall_id, e)]
            under = self.section.wall(host)
            start, far = self.section.endpoints(under)
            p = (start if i == 0 else far if i == len(self._breaks[host]) - 1
                 else start + self._breaks[host][i] * self.section.tangent(under))
            a, b = self.section.endpoints(w)
            return (b - float(end.clear) * self.section.tangent(w) if e else a + float(end.clear) * self.section.tangent(w)) - p
        if end.corner:
            return -float(end.rise) * self.section.normal(w)
        return (1.0 if e == 0 else -1.0) * float(end.clear) * self.section.tangent(w)

    def _frame_node(self, w, j: int) -> npt.NDArray[np.float64]:
        """Position of frame node ``j`` (0 to ``n_sub``) of wall ``w``: the joint at its ends."""
        ends = self._breaks[w.wall_id]
        p = self.section.endpoints(w)[0] + ends[j] * self.section.tangent(w)
        if j == 0:
            return p - self._arm(w, 0)
        return p - self._arm(w, 1) if j == len(ends) - 1 else p

    @cached_property
    def _foot_points(self) -> List[_GaussPoint]:
        """The buried ends that slip: one point each, the wall's part between its section point and
        its own material, a length ``d`` that carries the wall's shear flow ``q`` with the slip
        ``q / shear`` of the wall it stands on (``thin_walled.junctions``). As a wall law, a
        membrane shear stiffness ``shear d`` over the length ``d``: ``gamma_xs = slip / d``."""

        out: List[_GaussPoint] = []
        sec = self.section
        for (wall_id, e), slip in self._slip_dofs.items():
            w = sec.wall(wall_id)
            end = self._ends[wall_id][e]
            L = sec.length(w)
            d = float(end.clear)
            if abs(d) < 1e-9 * L:
                d = 1e-9 * L
            a, b = sec.endpoints(w)
            t, nrm = sec.tangent(w), sec.normal(w)
            wd = self._wall_dofs[wall_id]
            dofs = np.asarray(wd[:4] if e == 0 else wd[-4:], dtype=np.int64)
            p = a + 0.5 * d * t if e == 0 else b - 0.5 * d * t
            if not self.deformable:
                B4, K4 = np.zeros((4, 5)), np.zeros((4, 4))
                B4[1, 4] = (1.0 if e == 0 else -1.0) / d
                K4[1, 1] = float(end.shear) * d
                z4 = np.zeros((4, 6))
                out.append(_GaussPoint(z4, z4, B4, np.zeros((4, 5)), np.append(dofs, slip), self.n_dof, K4, d, wall_id,
                                       p, nrm, 0.0, np.zeros((1, 5))))
                continue
            B = np.zeros((6, 5))
            B[2, 4] = (1.0 if e == 0 else -1.0) / d
            K = np.zeros((6, 6))
            K[2, 2] = float(end.shear) * d
            z4, z6 = np.zeros((4, 6)), np.zeros((6, 6))
            full = _GaussPoint(z6, z6, B, np.zeros((6, 5)), np.append(dofs, slip), self.n_law_dof, K, d, wall_id, p,
                               nrm, 0.0, np.zeros((3, 5)))
            out.append(_GaussPoint(z4, z4, np.zeros((4, 4)), np.zeros((4, 4)), dofs, self.n_dof, np.zeros((4, 4)), d,
                                   wall_id, p, nrm, 0.0, np.zeros((1, 4)), deformable=full))
        return out

    @cached_property
    def _law_points(self) -> List[_GaussPoint]:
        """Every point that holds strain energy: the walls' Gauss points, the buried ends and the
        skins' contacts."""
        return self._gauss_points + self._foot_points + self._contact_points

    @cached_property
    def _contact_points(self) -> List[_GaussPoint]:
        return self._points_across(self._contacts)

    def _points_across(self, contacts: Sequence["SkinContact"]) -> List[_GaussPoint]:
        """Where two skins touch (``section.touching``, ``thin_walled.skin_contact``): lines across from
        one reference line to the other, at Gauss points along each contact, that only shear."""
        return [self._across(*line) for line in self._lines_across(contacts)]

    def _lines_across(self, contacts: Sequence["SkinContact"]) -> List[Tuple[_GaussPoint, _GaussPoint, float, float]]:
        """The lines' points on both walls, their weights and their stiffness."""
        out: List[Tuple[_GaussPoint, _GaussPoint, float, float]] = []
        for c in contacts:
            ends = []
            for wall_id, (first, last) in ((c.wall_a, c.along_a), (c.wall_b, c.along_b)):
                L = self.section.length(self.section.wall(wall_id))
                ends.append((wall_id, first * L, last * L, self.wall_span(wall_id)))
            width = 0.5 * sum(abs(v - u) for _, u, v, _ in ends)
            for x, wt in zip(_GAUSS_X, _GAUSS_W):
                a, b = (self.point_at(k, float(np.clip(u + 0.5 * (1.0 + x) * (v - u), *span))) for k, u, v, span in ends)
                out.append((a, b, 0.5 * wt * width, c.shear))
        return out

    def _across(self, a: _GaussPoint, b: _GaussPoint, weight: float, shear: float) -> _GaussPoint:
        """The line from ``a`` to ``b``, points of two walls that touch, as a wall that only shears."""
        d = b.position - a.position
        ell = float(np.linalg.norm(d))
        t = d / ell
        nrm = np.array([-t[1], t[0]])
        p = 0.5 * (a.position + b.position)
        # each end's warping is its element's, less what an arm to a joint takes of the beam's shears (``_point``)
        row = np.array([0.0, 0.0, 0.0, t[0], t[1], p[0] * t[1] - p[1] * t[0]]) + (b.Y[0] - a.Y[0]) / ell

        def point(n: int, at: int, pa: _GaussPoint, pb: _GaussPoint, n_dof: int) -> _GaussPoint:
            dofs, place = np.unique(np.concatenate([pa.dofs, pb.dofs]), return_inverse=True)
            Z, B, Nx, K = np.zeros((n, 6)), np.zeros((n, len(dofs))), np.zeros((n, len(dofs))), np.zeros((n, n))
            Z[at] = row
            K[at, at] = shear * ell**2                # the slip is ``gamma l``
            np.add.at(B[at], place, np.concatenate([-pa.U_local[0], pb.U_local[0]]) / ell)
            U = np.zeros((3 if n == 6 else 1, len(dofs)))
            if n == 6:
                # the walls' mean movement, and along the line what an arm takes of its own wall's
                moved = [(0.5 * np.eye(2) + sign * np.outer(t, q.Y[0, 3:5]) / ell) @ w.U_local[1:]
                         for sign, q, w in ((-1.0, a, pa), (1.0, b, pb))]
                np.add.at(U[1:].T, place, np.hstack(moved).T)
                Nx[at] = t @ U[1:]
            return _GaussPoint(Z, np.zeros((n, 6)), B, Nx, dofs, n_dof, K, weight, a.wall_id, p, nrm, 0.0, U, warping=int(np.sum(dofs < self.n_dof)),
                               arm_shear=(b.Y[0, 3:] - a.Y[0, 3:]) / ell)

        base = point(4, 1, a, b, self.n_dof)
        if not self.deformable:
            return base
        assert a.deformable is not None and b.deformable is not None
        return replace(base, deformable=point(6, 2, a.deformable, b.deformable, self.n_law_dof))

    @cached_property
    def _gauss_points(self) -> List[_GaussPoint]:
        out: List[_GaussPoint] = []
        for w in self.section.walls:
            for k in range(len(self._breaks[w.wall_id]) - 1):
                for xg, wg in zip(_GAUSS_X, _GAUSS_W):
                    out.append(self._point(w, k, xg, wg))
        return out

    def element_ends(self, wall_id: int) -> npt.NDArray[np.float64]:
        """Distances along wall ``wall_id`` of its wall elements' end nodes: ``n_sub + 1``, and one
        more under each wall that leans on it (``junctions="faces"``)."""
        return np.asarray(self._wall_node_s[wall_id][::3], dtype=np.float64)

    def gauss_s(self, wall_id: int) -> npt.NDArray[np.float64]:
        """Distances along wall ``wall_id`` of the section's Gauss points, element by element."""
        ends = self._breaks[wall_id]
        return np.concatenate([a + 0.5 * (b - a) * (1.0 + _GAUSS_X) for a, b in zip(ends[:-1], ends[1:])])

    def point_at(self, wall_id: int, s: float) -> _GaussPoint:
        """Strain operators at distance ``s`` along wall ``wall_id`` (zero weight), within its
        ``wall_span``."""
        w = self.section.wall(wall_id)
        L = self.section.length(w)
        s0, s1 = self.wall_span(wall_id)
        if not s0 - 1e-12 * L <= s <= s1 + 1e-12 * L:
            raise ValueError(f"s = {s} is outside wall {wall_id} (its material runs from {s0} to {s1})")
        k, xi = self._element_at(wall_id, s)
        return self._point(w, k, xi)

    def _element_at(self, wall_id: int, s: float) -> Tuple[int, float]:
        """The element of wall ``wall_id`` that holds distance ``s``, and its natural coordinate there."""
        ends = self._breaks[wall_id]
        k = int(np.clip(np.searchsorted(ends, s, side="right") - 1, 0, len(ends) - 2))
        return k, float(2.0 * (s - ends[k]) / (ends[k + 1] - ends[k]) - 1.0)

    @cached_property
    def _rigid_modes(self) -> npt.NDArray[np.float64]:
        """Warping fields equal to rigid motions: ``w = 1``, ``w = y``, ``w = z`` at the nodes."""
        sec = self.section
        modes = np.zeros((self.n_dof, 3))
        for w in sec.walls:
            a, _ = sec.endpoints(w)
            t = sec.tangent(w)
            for j, s in enumerate(self._wall_node_s[w.wall_id]):
                p = a + s * t
                modes[self._wall_dofs[w.wall_id][j]] = [1.0, p[0], p[1]]
        return modes

    @cached_property
    def _rigid_warping(self) -> npt.NDArray[np.float64]:
        """``_rigid_modes`` with a wall's end that hangs off a joint at the joint: the unknown there is the
        joint's warping, the arm's own follows the beam's shear strains (``_point``)."""
        modes = self._rigid_modes.copy()
        for w in self.section.walls:
            for j in (0, len(self._breaks[w.wall_id]) - 1):
                if np.any(self._arm(w, int(j > 0))):
                    modes[self._wall_dofs[w.wall_id][3 * j]] = [1.0, *self._frame_node(w, j)]
        return modes

    @cached_property
    def _law_rigid_modes(self) -> npt.NDArray[np.float64]:
        """Unknowns equal to rigid motions of the section: the three of the warping
        (``_rigid_modes``) and, when the section is deformable, its translations and rotation in
        its plane."""
        if not self.deformable:
            return self._rigid_modes
        modes = np.zeros((self.n_law_dof, 6))
        modes[:self.n_dof, :3] = self._rigid_modes
        for w in self.section.walls:
            a, b = self.section.endpoints(w)
            for k, d in enumerate(self._in_plane_dofs[w.wall_id]):
                for j, first in ((k, d[0]), (k + 1, d[3])):
                    if self._frame.relative(int(first)):
                        continue                  # carried by the node its unknowns are relative to
                    y, z = self._frame_node(w, j)
                    modes[first:first + 3, 3:] = [[1.0, 0.0, -z], [0.0, 1.0, y], [0.0, 0.0, 1.0]]
        return modes

    @cached_property
    def _matrices(self) -> Dict[str, Any]:
        """The Saint-Venant problem's matrices, on ``n_law_dof`` unknowns (``E`` and ``C`` sparse)."""
        nd = self.n_law_dof
        E, C = [], []
        R = np.zeros((nd, 6))
        Lm = np.zeros((nd, 6))
        Ly = np.zeros((nd, 6))
        A = np.zeros((6, 6))
        Q = np.zeros((6, 6))
        for g in (p.law for p in self._law_points):
            # B and Nx are nonzero only on the element's dofs: assemble by scatter
            d, wt = g.dofs, g.weight
            KB = g.K @ g.B_local
            KZ = g.K @ g.Z
            KY = g.K @ g.Y
            E.append((d, wt * g.B_local.T @ KB))
            C.append((d, wt * KB.T @ g.Nx_local))
            np.add.at(R, d, wt * g.B_local.T @ KZ)
            np.add.at(Lm, d, wt * g.Nx_local.T @ KZ)
            np.add.at(Ly, d, wt * g.B_local.T @ KY)
            A += wt * g.Z.T @ KZ
            Q += wt * g.Z.T @ KY
        D = self._thickness_product @ self._law_rigid_modes
        # Collinear walls make the modes dependent (e.g. w = z vanishes on a strip at z = 0).
        U, sv, Vt = np.linalg.svd(D, full_matrices=False)
        keep = sv > 1e-12 * sv[0]
        #: ``D = M2 modes T``: the layup derivative needs this very ``T``, since a second
        #: decomposition may turn a singular vector's sign
        return {"E": _scatter(nd, E), "C": _scatter(nd, C), "R": R, "L": Lm, "Ly": Ly, "A": A, "Q": Q, "D": U[:, keep],
                "T": Vt[keep].T / sv[keep]}

    @property
    def _thickness_product(self) -> sp.csr_matrix:
        """``int t U^T U`` over the walls, ``U`` the displacement interpolation."""
        return _scatter(self.n_law_dof, [(g.dofs, g.weight * g.thickness * g.U_local.T @ g.U_local)
                                         for g in (p.law for p in self._law_points)])

    @cached_property
    def _system(self) -> sp.csc_matrix:
        """The saddle matrix of the Saint-Venant problem (sparse): warping, beam strains, constraint."""
        m = self._matrices
        R, D = sp.csr_matrix(m["R"]), sp.csr_matrix(m["D"])
        return sp.bmat([[m["E"], R, D], [R.T, sp.csr_matrix(m["A"]), None], [D.T, None, None]], format="csc")

    @cached_property
    def _solution(self) -> Dict[str, npt.NDArray[np.float64]]:
        with stage("anisotropic_section_model", "section_analysis") as rec:
            rec.set("stations", 1)
            m = self._matrices
            nd = self.n_law_dof
            C, Lm, Ly, Q = m["C"], m["L"], m["Ly"], m["Q"]
            S = self._system

            n_tot = S.shape[0]
            rhs1 = np.zeros((n_tot, 6))
            rhs1[nd:nd + 6] = T_RATE
            X1 = _solve(S, rhs1)
            W1, P1 = X1[:nd], X1[nd:nd + 6]

            rhs0 = np.zeros((n_tot, 6))
            rhs0[:nd] = -(C - C.T) @ W1 + (Lm - Ly) @ P1
            rhs0[nd:nd + 6] = np.eye(6) - (Lm - Ly).T @ W1 - (Q - Q.T) @ P1
            X0 = _solve(S, rhs0)
            W0, P0 = X0[:nd], X0[nd:nd + 6]

            flex = np.zeros((6, 6))
            for g in (p.law for p in self._law_points):
                Phi = g.strains(P0, P1, W0, W1)
                flex += g.weight * Phi.T @ g.K @ Phi
            flex = 0.5 * (flex + flex.T)
            return {"W0": W0, "W1": W1, "P0": P0, "P1": P1, "flexibility": flex}

    # ------------------------------------------------------------------ #
    # Stiffness
    # ------------------------------------------------------------------ #
    @cached_property
    def _flexibility(self) -> npt.NDArray[np.float64]:
        """Flexibility of the section: the straight one, or that of the curved and twisted beam."""
        if self._rates is None:
            return self._solution["flexibility"]
        F = np.linalg.inv(self._stiffness)
        return 0.5 * (F + F.T)

    def _require_straight(self, what: str) -> None:
        if self._rates is not None:
            raise NotImplementedError(f"{what} of a section solved with initial_curvature is not available yet")

    @property
    def flexibility(self) -> npt.NDArray[np.float64]:
        """Section compliance (6, 6) about the origin, ``psi = flexibility @ F``."""
        return self._flexibility.copy()

    @cached_property
    def _straight_stiffness(self) -> npt.NDArray[np.float64]:
        F = self._solution["flexibility"]
        ev = np.linalg.eigvalsh(F)
        if ev[0] <= 1e-13 * ev[-1]:
            raise ValueError(
                f"section {self.section.section_id}: the 6 x 6 stiffness is unbounded because the "
                "walls cannot shear in some direction (for example all walls are collinear, so "
                "Kirchhoff walls carry no transverse shear across their thickness). "
                "classical_stiffness is still available."
            )
        K = np.linalg.inv(F)
        return 0.5 * (K + K.T)

    @cached_property
    def _stiffness(self) -> npt.NDArray[np.float64]:
        if self._rates is None:
            return self._straight_stiffness
        from anisotropic_section_model.thin_walled.initial_curvature import curved_stiffness

        with stage("anisotropic_section_model", "section_analysis") as rec:
            rec.set("stations", 1)
            return curved_stiffness(self, self._rates, self._straight_stiffness)

    @property
    def stiffness(self) -> npt.NDArray[np.float64]:
        """Timoshenko section stiffness (6, 6), ``F = stiffness @ psi`` in the order ``STRAINS``."""
        return self._stiffness.copy()

    @property
    def classical_stiffness(self) -> npt.NDArray[np.float64]:
        """Shear-rigid stiffness (4, 4) for ``[eps, kappa_y, kappa_z, phi]``.

        Euler-Bernoulli bending with Saint-Venant torsion: the inverse of the
        flexibility block of ``[N, M_y, M_z, T]``.
        """
        F4 = self._flexibility[np.ix_(CLASSICAL, CLASSICAL)]
        K = np.linalg.inv(F4)
        return 0.5 * (K + K.T)

    def strain_response(self, forces: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Generalised strains (6,) for section forces (6,) in order ``FORCES``."""
        return self._flexibility @ np.asarray(forces, dtype=np.float64)

    def wall_strains(self, forces: npt.ArrayLike) -> List[Tuple[int, npt.NDArray[np.float64], npt.NDArray[np.float64]]]:
        """Wall strains at the Gauss points for section forces ``forces`` (constant shear).

        Returns a list of ``(wall_id, position (2,), strains (4,))`` in order
        ``WALL_STRAINS``.
        """
        self._require_straight("wall_strains")
        return [(g.wall_id, g.position.copy(), self._law_strains(g, forces)[g.law.kept]) for g in self._gauss_points]

    def wall_strains_at(self, wall_id: int, s: float, forces: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Wall strains (4,) in order ``WALL_STRAINS`` at distance ``s`` along a wall.

        The section forces vary along the beam as with no distributed load
        (``F' = T F``), as in ``wall_strains``.
        """
        self._require_straight("wall_strains_at")
        g = self.point_at(wall_id, s)
        return self._law_strains(g, forces)[g.law.kept]

    def _law_strains(self, g: _GaussPoint, forces: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """The wall strains the wall law takes: all six of a deformable section, else four."""
        sol = self._solution
        f = np.asarray(forces, dtype=np.float64)
        return g.law.strains(sol["P0"] @ f, sol["P1"] @ f, sol["W0"] @ f, sol["W1"] @ f)

    def law_strains_at(self, wall_id: int, s: float, forces: npt.ArrayLike) -> npt.NDArray[np.float64]:
        """Wall strains at distance ``s`` along a wall as the section's wall law takes them.

        A deformable section gives all six, ``[eps_xx, eps_ss, gamma_xs, kappa_xx, kappa_ss,
        kappa_xs]``; one rigid in its plane the four ``WALL_STRAINS``, the hoop ones following
        from the wall law (``stress_recovery.mid_surface_strains``, which takes either).
        """
        self._require_straight("law_strains_at")
        return self._law_strains(self.point_at(wall_id, s), forces)

    def pressure(self, pressures, fill=None) -> "PressureResponse":
        """The section under fluid pressure on its walls, with no section force: hoop strains and curvatures
        of the walls, the beam strains and the load's resultant (R2 section 3.22).

        Parameters
        ----------
        pressures : float or mapping int -> float or callable
            A number is a pressure [Pa] round the outside of the section, pushing inward. A mapping gives the
            pressure on each wall by its ``wall_id``, positive along the wall's normal (``e_x`` cross the
            direction from its first point to its second) and net of both its sides, as a number or as a function
            of the position ``(y, z)``; ``thin_walled.outside_walls`` gives the sign that points inward.
        fill : anisotropic_section_model.solid.SolidMaterial or mapping, optional
            Isotropic foam in the section's cells, which holds the walls against the pressure
            (``thin_walled.foam_fill``): one material for every closed cell, or ``{(y, z): material}`` with a point
            inside each filled cell. Default: hollow cells.

        Returns
        -------
        anisotropic_section_model.thin_walled.pressure.PressureResponse
            ``law_strains_at(wall_id, s)`` adds to the same method of this analysis; ``SaintVenantRecovery``
            and ``SectionStrength.from_thin_walled(loads=)`` take it for ply stresses. The thrust on a closed end is
            not in it (``thin_walled.end_thrust``).

        Notes
        -----
        The pressure acts on the walls' mid-lines. Only for a straight section that
        deforms in its plane (``hoop="deformable"``) with ``junctions="points"``.
        """
        from collections.abc import Mapping as MappingABC

        from anisotropic_section_model.thin_walled.pressure import outside_walls, solve

        self._require_straight("pressure")
        if not self.deformable:
            raise NotImplementedError(f'pressure needs hoop="deformable", got {self.hoop!r}: a section rigid in its '
                                      "plane has no hoop strains to carry it")
        if self.junctions != "points":
            raise NotImplementedError(f'pressure needs junctions="points", got {self.junctions!r}')
        if not isinstance(pressures, MappingABC):
            pressures = {k: sign * float(pressures) for k, sign in outside_walls(self.section).items()}
        return solve(self, pressures, fill)

    def hygrothermal(self, load) -> "HygrothermalSectionResponse":
        """The free beam under a temperature and moisture change from the stress-free state.

        Parameters
        ----------
        load : laminate_constitutive_model.HygrothermalState, mapping int -> HygrothermalState, or callable
            laminate-constitutive-model's ``HygrothermalState`` for every wall, one per
            wall id, or ``load(wall_id, (y, z))``; each state is uniform or linear through
            the wall (``thin_walled.hygrothermal.state_function``). The plies' expansion
            coefficients are their material cards' ``hygrothermal``.

        Returns
        -------
        anisotropic_section_model.thin_walled.hygrothermal.HygrothermalSectionResponse
            Free beam strains ``psi_T``, thermal section forces ``F_T = stiffness @ psi_T``
            (so ``F = stiffness @ (psi - psi_T)``) and the warping of the free beam; its
            residual wall forces are self-equilibrated (``thin_walled.hygrothermal``; R14).

        Raises
        ------
        NotImplementedError
            For a section solved with ``initial_curvature``.
        """
        self._require_straight("hygrothermal")
        from anisotropic_section_model.thin_walled.hygrothermal import solve

        return solve(self, load)

    # ------------------------------------------------------------------ #
    # Centres
    # ------------------------------------------------------------------ #
    @property
    def shear_centre(self) -> Tuple[float, float]:
        """Point ``(y, z)`` where a transverse force causes no twist.

        A force ``(V_y, V_z)`` at ``(y, z)`` carries torque ``T = y V_z - z V_y``.
        """
        F = self._flexibility
        y_s = -F[5, 4] / F[5, 5]
        z_s = F[5, 3] / F[5, 5]
        return float(y_s), float(z_s)

    @property
    def tension_centre(self) -> Tuple[float, float]:
        """Point ``(y, z)`` where an axial force causes no bending curvature.

        An axial force ``N`` at ``(y, z)`` gives ``M_y = z N`` and ``M_z = -y N``.
        """
        F = self._flexibility
        # kappa_y, kappa_z rows (1, 2): F[i,0] + F[i,1] z - F[i,2] y = 0
        M = np.array([[-F[1, 2], F[1, 1]], [-F[2, 2], F[2, 1]]])
        rhs = -np.array([F[1, 0], F[2, 0]])
        y_t, z_t = np.linalg.solve(M, rhs)
        return float(y_t), float(z_t)

    # ------------------------------------------------------------------ #
    # Torsional warping and the Vlasov warping constant
    # ------------------------------------------------------------------ #
    @cached_property
    def _in_plane(self) -> Tuple[sp.csc_matrix, npt.NDArray[np.float64]]:
        """The in-plane problem of a deformable section: its saddle matrix (the in-plane unknowns'
        block of ``E``, its three rigid motions held) and those rigid motions."""
        nd = self.n_dof
        E = self._matrices["E"][nd:, nd:]
        modes = self._law_rigid_modes[nd:, 3:]
        D, _ = np.linalg.qr(modes)
        return _bordered(E, D), D

    def _in_plane_response(self, field: Callable[[_GaussPoint], npt.NDArray[np.float64]],
                           n: int) -> npt.NDArray[np.float64]:
        """In-plane unknowns (n_law_dof, n) of a section whose walls carry the wall strains
        ``field(g)`` (4, n) of an axial or warping field, zero for a section rigid in its plane.

        The section deforms so that the wall resultants do no work on any movement in its
        plane: ``int B_u^T K (field + B_u u) = 0``."""
        out = np.zeros((self.n_law_dof, n))
        if not self.deformable:
            return out
        nd = self.n_dof
        for g in self._law_points:
            law = g.law
            f = law.K[:, law.kept] @ field(g)
            out[law.dofs[law.warping:]] -= g.weight * law.B_local[:, law.warping:].T @ f
        S, _ = self._in_plane
        out[nd:] = _solve(S, np.vstack([out[nd:], np.zeros((3, n))]))[:self.n_law_dof - nd]
        return out

    @staticmethod
    def _field_strains(g: _GaussPoint, field: npt.NDArray[np.float64], U: npt.NDArray[np.float64]
                       ) -> npt.NDArray[np.float64]:
        """The wall strains, as the wall law takes them, of ``field`` (4, n) with the in-plane
        response ``U``."""
        law = g.law
        if law is g:
            return field
        W = U[law.dofs]
        W[:law.warping] = 0.0   # the warping is in ``field``
        out = law.warping_strains(W)
        out[law.kept] += field
        return out

    @staticmethod
    def _rigid_axial_field(g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (4, 3) of ``eps``, ``kappa_y`` and ``kappa_z``."""
        return g.Z[:, :3]

    def _torsion_axial_field(self, g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (4, 1) of a unit twist-rate gradient: ``eps_xx = omega``,
        ``kappa_xx = -r_n`` (before ``omega`` is made orthogonal to extension and bending)."""
        y, z = g.position
        out = np.zeros((4, 1))
        out[0, 0] = g.Nx_local[0] @ self._torsion_fields[0][g.dofs] + g.Y[0, 5]
        out[2, 0] = -(y * g.normal[1] - z * g.normal[0])
        return out

    @cached_property
    def _torsion_fields(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """``(omega, x)``: the warping (n_dof,) of a unit twist rate, and the whole solution vector
        with the in-plane unknowns and the constraints' multipliers."""
        m = self._matrices
        nd = self.n_law_dof
        # Only the warping's constant (and the rigid motions in the plane) are fixed: w = y and
        # w = z shear the walls, so constraining them would distort the warping of a twist about
        # the origin (a pole off the shear centre). Their parts are removed afterwards in the
        # axial energy.
        D1 = self._torsion_constraint
        nc = D1.shape[1]
        rhs = np.zeros(nd + nc)
        rhs[:nd] = -m["R"][:, 5]
        x = _solve(_bordered(m["E"], D1), rhs)
        return x[:self.n_dof], x

    @cached_property
    def _torsion_constraint(self) -> npt.NDArray[np.float64]:
        """Columns that fix the constant of the warping and the rigid motions in the plane."""
        modes = self._law_rigid_modes[:, [0] + list(range(3, self._law_rigid_modes.shape[1]))]
        return self._thickness_product @ modes

    @cached_property
    def _axial_response(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """In-plane unknowns of the rigid axial fields (n_law_dof, 3) and of the twist-rate
        gradient's field (n_law_dof, 1)."""
        U = self._in_plane_response(
            lambda g: np.hstack([self._rigid_axial_field(g), self._torsion_axial_field(g)]), 4)
        return U[:, :3], U[:, 3:]

    @cached_property
    def _torsion_warping(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        """Warping per unit twist rate and its rigid-mode coefficients.

        ``omega`` solves the warping equation with ``psi = e_phi`` (a deformable section also
        moving in its plane). The axial strain of a twist-rate gradient is then
        ``eps_xx = omega``, ``kappa_xx = -r_n`` (Kirchhoff secondary warping). The parts equal
        to extension and bending are removed in the axial energy, which puts the
        pole at the shear centre and the constant at the tension centre.
        """
        U3, Ut = self._axial_response
        G = np.zeros((3, 3))
        b = np.zeros(3)
        for g in self._law_points:
            M = self._field_strains(g, self._rigid_axial_field(g), U3)
            a = self._field_strains(g, self._torsion_axial_field(g), Ut)
            KM = g.law.K @ M
            G += g.weight * M.T @ KM
            b += g.weight * (KM.T @ a)[:, 0]
        return self._torsion_fields[0], np.linalg.solve(G, b)

    def _warping_axial_field(self, g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (as the wall law takes them) of a unit twist-rate gradient."""
        _, c = self._torsion_warping
        U3, Ut = self._axial_response
        return (self._field_strains(g, self._torsion_axial_field(g), Ut)[:, 0]
                - self._field_strains(g, self._rigid_axial_field(g), U3) @ c)

    def omega_at(self, wall_id: int, s: float) -> float:
        """Torsional warping ``omega`` (as ``point_warping``) at distance ``s`` along a wall."""
        return self._omega_at(self.point_at(wall_id, s))[0]

    def point_warping(self) -> Dict[int, float]:
        """Torsional warping ``omega`` at each section point (per unit twist rate).

        Taken about the shear centre and orthogonal to extension and bending.
        """
        omega, c = self._torsion_warping
        out = {}
        for pid, d in self.point_dof.items():
            y, z = self.section.points[pid]
            out[pid] = float(omega[d] - (c[0] + c[1] * z - c[2] * y))
        return out

    @property
    def warping_constant(self) -> float:
        """Vlasov warping stiffness ``E Gamma`` (primary plus secondary warping)."""
        total = 0.0
        for g in self._law_points:
            a = self._warping_axial_field(g)
            total += float(g.weight * a @ g.law.K @ a)
        return float(total)

    # ------------------------------------------------------------------ #
    # Benscoter (restrained warping with an independent warping amplitude)
    # ------------------------------------------------------------------ #
    def _omega_at(self, g: _GaussPoint) -> Tuple[float, float]:
        """Torsional warping ``omega`` (about the shear centre, orthogonalised) and ``d omega / ds`` at a Gauss point.

        A wall end that hangs off its joint by a rigid arm warps by the arm's share more than the joint does (``_point``), and
        ``omega`` holds that share. The plane taken off lies along the walls, and along the lines between skins that touch
        (``_across``). A buried end runs through none of them: its ``d omega / ds`` is a slip, which a plane does not have
        (D6 GB-020)."""
        omega, c = self._torsion_warping
        y, z = g.position
        t_y, t_z = g.normal[1], -g.normal[0]
        om = float(g.Nx_local[0] @ omega[g.dofs] + g.Y[0, 5]) - (c[0] + c[1] * z - c[2] * y)
        buried = not g.thickness and not g.across
        arm = 0.0 if g.arm_shear is None else g.arm_shear[2]
        om_s = float(g.B_local[1] @ omega[g.dofs] + arm) - (0.0 if buried else c[1] * t_z - c[2] * t_y)
        return om, om_s

    def _omega_slope_at(self, g: _GaussPoint) -> float:
        """``d omega / dn`` through the wall at a Gauss point (secondary warping, ``-r_n`` about the
        shear centre): the warping at ``n`` from the reference line is ``omega + n`` times it."""
        _, c = self._torsion_warping
        return float(self._torsion_axial_field(g)[2, 0] - self._rigid_axial_field(g)[2] @ c)

    def _benscoter_wall_strains(self, g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (4 or 6, 8) at a Gauss point per unit Benscoter strain ``[psi6, d, psi']``,
        as the wall law takes them (``law_strains_at``)."""
        if self._rates is not None:
            raise ValueError("no Benscoter terms for a section solved with initial_curvature yet")
        sol = self._solution
        Phi = g.law.strains(sol["P0"], sol["P1"], sol["W0"], sol["W1"])
        warp = self._field_strains(g, self._benscoter_field(g), self._benscoter_response)
        return np.hstack([Phi @ self._stiffness, warp])

    def _benscoter_field(self, g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (4, 2) of the warping deviation ``d`` and the amplitude gradient ``psi'``."""
        warp = np.zeros((4, 2))
        # d = psi - phi shears the walls' layers. Not the lines across skins that touch: they run through the walls'
        # thickness, whose shear follows the twist rate (R4 section 3.1)
        warp[1, 0] = float(g.B_local[1] @ self._layer_warping[g.dofs]) if not g.across else 0.0
        warp[0, 1] = self._omega_at(g)[0]                                # psi' stretches the walls
        warp[2, 1] = self._omega_slope_at(g)   # and bends them (secondary warping)
        return warp

    @cached_property
    def _layer_shears(self) -> npt.NDArray[np.float64]:
        return layer_shears(self)

    @cached_property
    def _layer_warping(self) -> npt.NDArray[np.float64]:
        """The torsional warping (n_dof,) of the walls' layers, constant through each wall (``layer_warping``)."""
        return layer_warping(self, *self._torsion_warping, self._layer_shears)

    @cached_property
    def _benscoter_response(self) -> npt.NDArray[np.float64]:
        """In-plane unknowns (n_law_dof, 2) that go with ``_benscoter_field``. ``d`` scales the whole
        torsional warping, so it carries the movement in the plane of a unit twist rate; under
        ``psi'`` the section relaxes in its plane. As the 2D section's
        (``solid.SolidSectionAnalysis.benscoter_stiffness``)."""
        U = self._in_plane_response(self._benscoter_field, 2)
        if self.deformable:
            U[:, 0] = 0.0
            U[self.n_dof:, 0] = self._torsion_fields[1][self.n_dof:self.n_law_dof]
        return U

    @cached_property
    def _benscoter(self) -> Tuple[npt.NDArray[np.float64], float]:
        K6 = self._stiffness
        K8 = np.zeros((8, 8))
        inertia = 0.0
        for g in self._law_points:
            G = self._benscoter_wall_strains(g)
            K8 += g.weight * G.T @ g.law.K @ G
            lam = self.laminates[self.section.wall(g.wall_id).laminate_id]
            if g.thickness:                       # a buried end's mass is the wall's it stands on
                om, _ = self._omega_at(g)
                w = np.array([om, self._omega_slope_at(g)])
                m0, m1, m2 = _mass_moments(lam)
                inertia += g.weight * float(w @ np.array([[m0, m1], [m1, m2]]) @ w)
        K8 = 0.5 * (K8 + K8.T)
        K8[:6, :6] = K6
        K8[6, :6] = K8[:6, 6] = self._benscoter_coupling(K8)
        return K8, float(inertia)

    @staticmethod
    def _benscoter_coupling(K8: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
        """``K[6, :6]``, the work of the beam strains' own stress on ``d`` (R4 section 3.1), from ``K8`` with the walls' sum in it.

        The flow through the walls' rigid arms and the walls' bending do part of that work, so it is not the walls' sum but follows
        from equilibrium, and a uniform beam that is free to warp has no ``d`` and the 6 x 6: the stress does work on a warping as
        fast as its axial part grows along the beam, which is that of the moments ``My' = Vz`` and ``Mz' = -Vy``.
        On sections that hardly warp this can be more than the shear stiffness ``K[6, 6]`` allows.
        The step from the sum to equilibrium then stops where half of the energy that the sum leaves to ``d`` is left, so
        the stiffness never turns negative. Takes a complex ``K8`` (a derivative is the imaginary part over the step)."""
        grown = np.zeros((6, 6))
        grown[1, 4], grown[2, 3] = 1.0, -1.0
        rest = [0, 1, 2, 3, 4, 5, 7]
        scale = np.sqrt(np.maximum(np.diag(K8).real[rest], 1e-300))
        block, summed = K8[np.ix_(rest, rest)] / np.outer(scale, scale), K8[6, rest] / scale
        step = np.zeros(7, dtype=K8.dtype)
        step[:6] = K8[7, :6] @ np.linalg.solve(K8[:6, :6], grown @ K8[:6, :6]) / scale[:6] - summed[:6]
        x, y = np.linalg.solve(block, np.column_stack([summed, step])).T
        square, cross, spare = step @ y, summed @ y, 0.5 * (K8[6, 6] - summed @ x)
        part = 1.0
        if (square + 2.0 * cross).real > spare.real:
            part = (np.sqrt(cross**2 + square * spare) - cross) / square if spare.real > 0.0 else 0.0
        return (summed + part * step)[:6] * scale[:6]

    @property
    def benscoter_stiffness(self) -> npt.NDArray[np.float64]:
        """Benscoter section stiffness (8, 8), right-handed, about the origin.

        Strains ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi, d, psi']`` where the
        warping is the Saint-Venant warping of ``psi[:6]`` plus ``omega * d`` with
        ``d = psi - phi`` (``psi`` the warping amplitude, ``omega`` the torsional warping
        about the shear centre). Then ``eps_xx += omega psi'``, ``kappa_xx += -r_n psi'`` (the
        warping through the wall's thickness) and ``gamma_xs += v_s d``, with ``v`` the warping of the
        walls' layers (``layer_warping``; ``omega`` where laminates are symmetric about their lines).
        The leading 6 x 6 block is ``stiffness``; ``K[6, 6]`` is the warping shear stiffness
        (``G (I_p - J)``-like) and ``K[7, 7]`` is ``warping_constant``.
        """
        return self._benscoter[0].copy()

    def benscoter_wall_strains_at(self, wall_id: int, s: float) -> npt.NDArray[np.float64]:
        """Wall strains (4 or 6, 8, as ``law_strains_at``) at ``s`` along a wall per unit Benscoter
        strain ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi, d, psi']`` of ``benscoter_stiffness``."""
        return self._benscoter_wall_strains(self.point_at(wall_id, s))

    # ------------------------------------------------------------------ #
    # Third-order shear (Reddy, Levinson): shear warping slaved to the shear strain
    # ------------------------------------------------------------------ #
    @cached_property
    def _shear_warping(self) -> npt.NDArray[np.float64]:
        """Saint-Venant warping (n_dof, 2) per unit ``[gamma_xy, gamma_xz]``.

        ``W0 K[:, 3:5]`` with its rigid part (``1, y, z``) removed in the walls' axial
        stiffness, so the axial stress of the slaved warping has no resultant ``N``,
        ``M_y`` or ``M_z`` (the plane-section rotation stays the Timoshenko one).
        """
        if self._rates is not None:
            raise ValueError("no third-order shear terms for a section solved with initial_curvature yet")
        Psi = self._solution["W0"][:self.n_dof] @ self._stiffness[:, 3:5]
        Rm = self._rigid_modes
        fields = np.hstack([Rm, Psi])
        U = self._in_plane_response(lambda g: g.Nx_local @ fields[g.dofs], 5)
        A = np.zeros((5, 5))
        for g in self._law_points:
            e = self._field_strains(g, g.Nx_local @ fields[g.dofs], U)
            A += g.weight * e.T @ g.law.K @ e
        c = np.linalg.lstsq(A[:3, :3], A[:3, 3:], rcond=1e-12)[0]
        return Psi - Rm @ c

    def _third_order_wall_strains(self, g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (4 or 6, 8) at a Gauss point per unit third-order strain
        ``[psi6, chi_y, chi_z]``, as the wall law takes them (``law_strains_at``)."""
        sol = self._solution
        Phi = g.law.strains(sol["P0"], sol["P1"], sol["W0"], sol["W1"])
        warp = self._field_strains(g, self._third_order_field(g), self._third_order_response)
        return np.hstack([Phi @ self._stiffness, warp])

    def _third_order_field(self, g: _GaussPoint) -> npt.NDArray[np.float64]:
        """Wall strains (4, 2) of ``chi``: ``eps_xx = Psi(s) . chi``."""
        return g.Nx_local @ self._shear_warping[g.dofs]

    @cached_property
    def _third_order_response(self) -> npt.NDArray[np.float64]:
        return self._in_plane_response(self._third_order_field, 2)

    @cached_property
    def _third_order(self) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
        K8 = np.zeros((8, 8))
        for g in self._law_points:
            G = self._third_order_wall_strains(g)
            K8 += g.weight * G.T @ g.law.K @ G
        K8 = 0.5 * (K8 + K8.T)
        K8[:6, :6] = self._stiffness
        F = self._solution["flexibility"]
        R = (F @ T_RATE @ self._stiffness)[3:5, :]
        return K8, R

    @property
    def third_order_stiffness(self) -> npt.NDArray[np.float64]:
        """Third-order shear section stiffness (8, 8), right-handed, about the origin.

        Strains ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi, chi_y, chi_z]``. The
        section warps with the Saint-Venant warping of the six beam strains, and the
        shear part of that warping, ``Psi(s) gamma`` with ``Psi = W0 K[:, 3:5]``, is
        slaved to the local shear strain. Where the shear strain changes along the
        beam faster than in the Saint-Venant solution it stretches the walls:
        ``eps_xx += Psi(s) . chi`` with ``chi = gamma' - third_order_rate @ psi6``.
        For a solid rectangle ``Psi`` is Reddy's cubic ``z - 4 z^3 / 3h^2`` field and
        ``K[7, 7] = E I_y / 84``. The leading 6 x 6 block is ``stiffness``.
        """
        return self._third_order[0].copy()

    def third_order_wall_strains_at(self, wall_id: int, s: float) -> npt.NDArray[np.float64]:
        """Wall strains (4 or 6, 8, as ``law_strains_at``) at ``s`` along a wall per unit right-handed
        third-order strain."""
        return self._third_order_wall_strains(self.point_at(wall_id, s))

    @property
    def third_order_rate(self) -> npt.NDArray[np.float64]:
        """``R`` (2, 6): the shear-strain rate of the Saint-Venant solution, ``gamma'_SV = R psi6``."""
        return self._third_order[1].copy()

    @property
    def warping_inertia(self) -> float:
        """Mass moment of the warping amplitude, ``int rho omega^2 dA`` per length, with the warping
        through the walls' thickness."""
        return self._benscoter[1]

    def wall_load_resultant(self, loads: Mapping[int, Tuple[float, float, float]]) -> npt.NDArray[np.float64]:
        """Generalised load per length (7,) on ``[u, v, w, theta_x, theta_y, theta_z, psi]``.

        ``loads`` maps ``wall_id`` to a uniform surface load ``(p_x, p_s, p_n)`` along
        ``x``, the wall tangent and the wall normal. The load is the work-conjugate of
        the rigid-section displacement plus the torsional warping ``omega psi``, so its
        first six entries are ``[N, F_y, F_z, M_x, M_y, M_z]`` per length about the origin.
        """
        unknown = sorted(set(loads) - {w.wall_id for w in self.section.walls})
        if unknown:
            raise ValueError(f"wall loads name unknown walls {unknown}")
        f = np.zeros(7)
        for g in self._gauss_points:
            if g.wall_id not in loads:
                continue
            px, ps, pn = loads[g.wall_id]
            n_y, n_z = g.normal
            t_y, t_z = n_z, -n_y
            py, pz = ps * t_y + pn * n_y, ps * t_z + pn * n_z
            y, z = g.position
            om, _ = self._omega_at(g)
            f += g.weight * np.array([px, py, pz, y * pz - z * py, z * px, -y * px, om * px])
        return f

    # ------------------------------------------------------------------ #
    # Second-order (geometric) section terms
    # ------------------------------------------------------------------ #
    @staticmethod
    def _geometric_rows(
        g: _GaussPoint, G: npt.NDArray[np.float64], G_rate: npt.NDArray[np.float64] | None = None
    ) -> npt.NDArray[np.float64]:
        """Weighted ``GEOMETRIC_TERMS`` rows (7, n) at a Gauss point for wall strains ``G``
        (4 or 6, n), ``g`` the point whose law takes them.

        Through the thickness a point is at ``p + zeta n``, so ``int sigma f dzeta`` of a
        field ``f(p + zeta n)`` is ``N_xx f + M_xx df/dn`` to first order in ``zeta``. The
        shear flow is ``N_xs`` along the wall plus the Kirchhoff transverse shear force
        ``Q_x = dM_xx/dx`` across it, from the wall strain rate ``G_rate`` when given.
        """
        s = (g.K @ G)[g.kept]
        y, z = g.position
        n_y, n_z = g.normal
        t_y, t_z = n_z, -n_y
        Nxx, Nxs, Mxx = s[0], s[1], s[2]
        Qx = (g.K @ G_rate)[g.kept[2]] if G_rate is not None else np.zeros_like(Nxx)
        return g.weight * np.vstack([
            Nxx,
            Nxx * y + Mxx * n_y,
            Nxx * z + Mxx * n_z,
            Nxx * (y * y + z * z) + 2.0 * Mxx * (y * n_y + z * n_z),
            Nxs * t_y + Qx * n_y,
            Nxs * t_z + Qx * n_z,
            Nxs * (y * t_y + z * t_z) + Qx * (y * n_y + z * n_z),
        ])

    @cached_property
    def _geometric(self) -> Dict[str, Optional[npt.NDArray[np.float64]]]:
        sol = self._solution
        H = np.zeros((7, 6))
        Xb = np.zeros((7, 2))
        Xt = np.zeros((7, 2))
        benscoter = third = True
        for g in self._gauss_points:
            Phi = g.law.strains(sol["P0"], sol["P1"], sol["W0"], sol["W1"])
            # forces vary as F' = T_RATE F along the beam, so do the wall strains
            H += self._geometric_rows(g.law, Phi, Phi @ T_RATE)
            if benscoter:
                try:
                    Xb += self._geometric_rows(g.law, self._benscoter_wall_strains(g)[:, 6:])
                except ValueError:  # the section cannot shear: no Benscoter terms
                    benscoter = False
            if third:
                try:
                    Xt += self._geometric_rows(g.law, self._field_strains(
                        g, self._third_order_field(g), self._third_order_response))
                except ValueError:
                    third = False
        # the shear flow of a wall also crosses the part between its section point and its own material
        for w in self.section.walls:
            a, b = self.section.endpoints(w)
            span = self.wall_span(w.wall_id)
            for e, (s, d, p) in enumerate(((span[0], span[0], a), (span[1], self.section.length(w) - span[1], b))):
                if not d or self._ends[w.wall_id][e].corner:     # at a corner the walls' own parts meet
                    continue
                g = self.point_at(w.wall_id, s).law
                q = (g.K @ g.strains(sol["P0"], sol["P1"], sol["W0"], sol["W1"]))[g.kept[1]]
                v = (-1.0 if e else 1.0) * self._arm(w, e)     # from where the end hangs to it, the way the flow runs
                y, z = g.position - (-0.5 if e else 0.5) * v
                H[4:] += np.outer([v[0], v[1], y * v[0] + z * v[1]], q)
        return {"H": H, "benscoter": Xb if benscoter else None, "third_order": Xt if third else None}

    @property
    def axial_points(self) -> npt.NDArray[np.float64]:
        """Section quadrature ``(m, 3)`` of ``[y, z, k]`` with ``k`` the axial wall stiffness weight.

        ``sum k f(y, z)`` approximates ``int E f dA`` along the mid-lines (``K_xx`` of the
        condensed wall law). Used for the fourth-order (large twist) energy.
        """
        return np.array([[g.position[0], g.position[1], g.weight * g.K[0, 0]] for g in self._gauss_points])

    @property
    def geometric_terms(self) -> npt.NDArray[np.float64]:
        """Second-order section terms (7, 6) per unit section force, order ``GEOMETRIC_TERMS``.

        For the Saint-Venant wall stresses of forces ``F`` (order ``FORCES``), ``H @ F`` is
        ``[N, S_y, S_z, W, V_y, V_z, Q_r]`` about the origin::

            N = int sigma,  S_y = int sigma y,  S_z = int sigma z,
            W = int sigma (y^2 + z^2)                       (Wagner term)
            V_y = int q t_y,  V_z = int q t_z,  Q_r = int q (y t_y + z t_z)

        with ``sigma`` the axial stress and ``q`` the shear flow. ``S_z = M_y`` and
        ``S_y = -M_z``; ``W`` holds the polar term about the origin, its shift to the
        shear centre and the Wagner coefficients of the bending moments. They are the
        coefficients of the second-order strain energy of a section that is rigid in its
        own plane (see ``docs/element_library/second_order.md``).
        """
        H = self._geometric["H"]
        assert H is not None  # always computed; only the higher-order terms are optional
        return H.copy()

    @property
    def benscoter_geometric_terms(self) -> npt.NDArray[np.float64]:
        """Second-order terms (7, 2) per unit Benscoter strain ``[d, psi']``.

        The ``psi'`` column is the bimoment's contribution: the axial stress of the
        restrained torsional warping ``E omega psi'`` enters the Wagner term ``W``.
        """
        X = self._geometric["benscoter"]
        if X is None:
            raise ValueError("the section has no Benscoter stiffness")
        return X.copy()

    @property
    def third_order_geometric_terms(self) -> npt.NDArray[np.float64]:
        """Second-order terms (7, 2) per unit third-order strain ``[chi_y, chi_z]``."""
        X = self._geometric["third_order"]
        if X is None:
            raise ValueError("the section has no third-order stiffness")
        return X.copy()

    # ------------------------------------------------------------------ #
    # Mass
    # ------------------------------------------------------------------ #
    @cached_property
    def mass_properties(self) -> Dict[str, float]:
        """Mass per length, mass centre and mass moments of inertia per length.

        Through-thickness distribution is included exactly for straight walls.
        Keys: ``m``, ``y_m``, ``z_m``, ``I_yy`` (int rho z^2), ``I_zz`` (int rho y^2),
        ``I_yz`` (int rho y z), all about the origin, and ``I_p = I_yy + I_zz``.
        With ``initial_curvature`` they are per unit length of the reference axis: the
        area carries the metric ``1 - y k3 + z k2`` (engine rates), as the solid section.
        """
        if self._rates is not None:
            return self._curved_mass_properties()
        sec = self.section
        tot = dict(m=0.0, my=0.0, mz=0.0, yy=0.0, zz=0.0, yz=0.0)
        for w in sec.walls:
            lam = self.laminates[w.laminate_id]
            m0, m1, m2 = _mass_moments(lam)
            s0, s1 = self.wall_span(w.wall_id)
            a = sec.endpoints(w)[0] + s0 * sec.tangent(w)
            b = a + (s1 - s0) * sec.tangent(w)
            L = s1 - s0
            ny, nz = sec.normal(w)
            iy = L * (a[0] + b[0]) / 2
            iz = L * (a[1] + b[1]) / 2
            iyy = L * (a[0] ** 2 + a[0] * b[0] + b[0] ** 2) / 3
            izz = L * (a[1] ** 2 + a[1] * b[1] + b[1] ** 2) / 3
            iyz = L * (2 * a[0] * a[1] + a[0] * b[1] + b[0] * a[1] + 2 * b[0] * b[1]) / 6
            tot["m"] += m0 * L
            tot["my"] += m0 * iy + m1 * ny * L
            tot["mz"] += m0 * iz + m1 * nz * L
            tot["zz"] += m0 * iyy + 2 * m1 * ny * iy + m2 * ny * ny * L
            tot["yy"] += m0 * izz + 2 * m1 * nz * iz + m2 * nz * nz * L
            tot["yz"] += m0 * iyz + m1 * (ny * iz + nz * iy) + m2 * ny * nz * L
        m = tot["m"]
        return {
            "m": m,
            "y_m": tot["my"] / m if m > 0 else 0.0,
            "z_m": tot["mz"] / m if m > 0 else 0.0,
            "I_yy": tot["yy"],
            "I_zz": tot["zz"],
            "I_yz": tot["yz"],
            "I_p": tot["yy"] + tot["zz"],
        }

    def _curved_mass_properties(self) -> Dict[str, float]:
        """``mass_properties`` with the metric: Gauss rules exact for the cubic integrands."""
        assert self._rates is not None
        _, k2, k3 = self._rates
        sec = self.section
        xg, wg = np.polynomial.legendre.leggauss(2)
        tot = dict(m=0.0, my=0.0, mz=0.0, yy=0.0, zz=0.0, yz=0.0)
        for w in sec.walls:
            lam = self.laminates[w.laminate_id]
            n_if = lam.interfaces
            rho = [ply_density(p) for p in lam.lcm_plies]
            a, b = sec.endpoints(w)
            L = sec.length(w)
            if self.junctions != "points":        # the wall's own material
                s0, s1 = self.wall_span(w.wall_id)
                a, b, L = a + s0 * (b - a) / L, a + s1 * (b - a) / L, s1 - s0
            nrm = np.asarray(sec.normal(w), dtype=np.float64)
            for xs, ws in zip(xg, wg):
                mid = a + 0.5 * (1.0 + xs) * (b - a)
                for k, r in enumerate(rho):
                    z0, z1 = n_if[k], n_if[k + 1]
                    for xt, wt in zip(xg, wg):
                        y, z = mid + (0.5 * (z0 + z1) + 0.5 * (z1 - z0) * xt) * nrm
                        dm = r * 0.5 * L * ws * 0.5 * (z1 - z0) * wt * (1.0 - y * k3 + z * k2)
                        tot["m"] += dm
                        tot["my"] += dm * y
                        tot["mz"] += dm * z
                        tot["zz"] += dm * y * y
                        tot["yy"] += dm * z * z
                        tot["yz"] += dm * y * z
        m = tot["m"]
        return {"m": m, "y_m": tot["my"] / m if m > 0 else 0.0, "z_m": tot["mz"] / m if m > 0 else 0.0,
                "I_yy": tot["yy"], "I_zz": tot["zz"], "I_yz": tot["yz"], "I_p": tot["yy"] + tot["zz"]}

    @property
    def principal_axes(self) -> Tuple[float, Tuple[float, float]]:
        """Principal angle and centroidal mass moments of the full thin-walled section.

        Same convention as ``ReducedBeamSection`` and ``SectionAnalysis.principal_axes``:
        the angle is from ``y`` toward ``z``, and the first moment is the larger one.
        """
        from anisotropic_section_model.geometry_to_properties import principal_axes_from_mass

        return principal_axes_from_mass(self.mass_properties)

    @property
    def principal_angle(self) -> float:
        return self.principal_axes[0]

    @property
    def principal_moments(self) -> Tuple[float, float]:
        return self.principal_axes[1]


def translation_matrix(dy: float, dz: float) -> npt.NDArray[np.float64]:
    """Strain map ``psi_new = P @ psi`` when the reference point moves by ``(dy, dz)``.

    A section described about a point at ``(dy, dz)`` (old coordinates) has
    ``eps_new = eps + dz kappa_y - dy kappa_z``, ``gamma_xy_new = gamma_xy - dz phi`` and
    ``gamma_xz_new = gamma_xz + dy phi``; curvatures and twist are unchanged. Then
    ``K_old = P.T @ K_new @ P``.
    """
    P = np.eye(6)
    P[0, 1] = dz
    P[0, 2] = -dy
    P[3, 5] = -dz
    P[4, 5] = dy
    return P


def stiffness_about(K: npt.ArrayLike, y0: float, z0: float) -> npt.NDArray[np.float64]:
    """Stiffness (6, 6) about the point ``(y0, z0)`` from a stiffness about the origin."""
    P = translation_matrix(y0, z0)
    Pinv = np.linalg.inv(P)
    return Pinv.T @ np.asarray(K, dtype=np.float64) @ Pinv
