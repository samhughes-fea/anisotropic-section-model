"""One section's energy on its own nodal unknowns, for a beam that keeps its own section fields.

A beam whose section may deform in any way has, per unit length, the strain energy

    1/2 [U'; U]^T [[xx, xs], [xs^T, ss]] [U'; U]

with ``U`` the displacement of the section's free nodes and ``U'`` its rate along the beam at fixed
material point (R3, R9). ``solid_mode_basis`` projects these matrices on fields it chooses.
``nodal_operators`` hands them over as they are, so a beam code can choose fields of its own, and other
ones at each end of an element. It holds one section at one station: no span, element or beam mesh.

Public API
----------
NodalOperators, nodal_operators.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import numpy.typing as npt
import scipy.sparse as sp

if TYPE_CHECKING:  # pragma: no cover
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
    from anisotropic_section_model.solid.section_loads import SectionLoad

__all__ = ["NodalOperators", "nodal_operators"]


@dataclass(frozen=True)
class NodalOperators:
    """The matrices of ``nodal_operators``, in the mesh's axes: ``x`` along the beam, ``(y, z)`` the nodes'.

    Attributes
    ----------
    xx, xs, ss : csr_matrix (N, N)
        Strain energy per unit length of the beam on ``[U'; U]``; ``xx`` and ``ss`` are symmetric. On a
        section with ``taper_rates`` they hold the drift of the material points and the tilt of the plies.
    mass : csr_matrix (N, N)
        ``1/2 U_t^T mass U_t`` is the kinetic energy per unit length (zero without densities).
    rigid : ndarray (N, 6)
        The section's rigid motions ``[u_x, u_y, u_z, theta_x, theta_y, theta_z]`` about the origin of
        the mesh's axes, ``u = theta x r`` with ``r = (0, y, z)``.
    to_nodes : csr_matrix (3 n_nodes, N)
        The displacement ``(u_x, u_y, u_z)`` of every mesh node, node by node: ``to_nodes @ U``. The
        identity on a mesh without ties.
    strain : csr_matrix (6 p, N)
        The strain ``strain @ U`` that ``U`` alone gives at the section's ``p`` points: six rows a point,
        ``[eps_xx, eps_yy, eps_zz, gamma_yz, gamma_xz, gamma_xy]``. Sections with corresponding meshes have
        the same points in the same order.
    stiffness : csr_matrix (6 p, 6 p)
        The points' material stiffness times their share of the area: ``ss = strain^T stiffness strain``.
    """

    xx: sp.csr_matrix
    xs: sp.csr_matrix
    ss: sp.csr_matrix
    mass: sp.csr_matrix
    rigid: npt.NDArray[np.float64]
    to_nodes: sp.csr_matrix
    strain: sp.csr_matrix
    stiffness: sp.csr_matrix

    @property
    def size(self) -> int:
        """Number of unknowns ``N``."""
        return int(self.xx.shape[0])

    def load(self, load: "SectionLoad") -> npt.NDArray[np.float64]:
        """The vector (N,) whose product with ``U`` is the work of ``load`` per unit length at the station
        (its ``force``; its ``rate`` along the beam is for the beam code)."""
        force = np.asarray(load.force, dtype=np.float64).ravel()
        if force.size != self.to_nodes.shape[0]:
            raise ValueError(f"the load has {force.size // 3} nodes, the section {self.to_nodes.shape[0] // 3}: "
                             "build it on the section's own mesh")
        return np.asarray(self.to_nodes.T @ force)


def nodal_operators(analysis: "SolidSectionAnalysis") -> NodalOperators:
    """The ``NodalOperators`` of a section meshed in 2D, prismatic or with ``taper_rates``.

    Stations of one tapered member have the same unknowns when their meshes correspond: the same elements
    and ties, only the nodes moved. For a beam element between two such meshes take
    ``SolidSectionAnalysis.between``: its nodes lie midway and its rates are their difference over the
    length, which is what makes a rigid motion of the element strain nothing.

    ``strain`` and ``stiffness`` are for a beam code that compares the strains of an element's two ends. Take
    each end's ``strain`` from its own mesh without ``taper_rates``: read on the middle section instead, a
    curved wall that bends without stretching seems to stretch where its curvature changes along the beam.

    A ``WallMesh`` is refused, because its unknowns are not nodal displacements, and so is
    ``initial_curvature``, because a rigid motion of a curved beam is not made of ``rigid`` alone.
    """
    from anisotropic_section_model.solid.mode_basis import _Operators
    from anisotropic_section_model.solid.wall_mesh import WallMesh

    if isinstance(analysis.mesh, WallMesh):
        raise NotImplementedError("nodal_operators needs a section meshed in 2D, not a WallMesh")
    if any(analysis.initial_curvature):
        raise NotImplementedError("nodal_operators does not take a section with initial_curvature")
    T, full = analysis.T, _Operators(analysis).full
    xx, xs, ss, mass = ((T.T @ full[k] @ T).tocsr() for k in ("xx", "xs", "ss", "M"))
    points = analysis._energy_points
    rows = np.arange(6 * len(points)).reshape(-1, 6)
    ij = [np.broadcast_arrays(r[:, None], np.asarray(p.dofs)[None, :]) for r, p in zip(rows, points)]
    strain = sp.csr_matrix((np.concatenate([p.B.ravel() for p in points]),
                            (np.concatenate([i.ravel() for i, _ in ij]), np.concatenate([j.ravel() for _, j in ij]))),
                           shape=(rows.size, T.shape[0]))
    stiffness = sp.bsr_matrix((np.array([p.weight * p.C for p in points]), np.arange(len(points)),
                               np.arange(len(points) + 1))).tocsr()
    return NodalOperators(xx=xx, xs=xs, ss=ss, mass=mass, to_nodes=T, strain=(strain @ T).tocsr(), stiffness=stiffness,
                          rigid=np.asarray(analysis.node_map.restrict(analysis._full_modes)))
