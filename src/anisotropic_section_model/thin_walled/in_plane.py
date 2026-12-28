# anisotropic_section_model/thin_walled/in_plane.py
"""In-plane movement of a thin-walled section: the frame element of a wall.

The walls of a section that may deform in its own plane (``hoop="deformable"``,
``thin_walled.section_analysis``) are a frame in the section plane. A wall's mid-line moves
by ``u_s`` along its tangent ``t`` and ``u_n`` along its normal ``n = (-t_z, t_y)``, and turns
by ``beta = du_n/ds``; the walls stay joined at right angles to each other as they were. With
Kirchhoff walls the movement strains a wall by::

    eps_ss = du_s/ds,    kappa_ss = -d2u_n/ds2                 (the movement itself)
    gamma_xs += du_s/dx,  kappa_xs += -2 dbeta/dx               (its rate along the beam)

Element
-------
Nine unknowns: ``(u_y, u_z, theta)`` at the two ends, which walls share, and three inside:
two bubbles that make ``u_s`` cubic and one that makes ``u_n`` quartic. In the Saint-Venant
solution of a straight wall the resultants are polynomials in ``s`` (``N_ss`` at most linear,
``M_ss`` at most quadratic, as ``N_xx`` and ``N_xs``), so its strains are at most quadratic, its
warping and ``u_s`` cubic and its ``u_n`` quartic: one element per wall is exact, as one cubic
warping element is.

Short elements
--------------
A frame element's bending stiffness grows as ``1 / le^3``. On unknowns that its ends share with
longer walls it swamps their stiffness, and round-off is left: one wall of 1e-8 of a round
section took 99 % off its axial stiffness, and one of 1e-6 spoilt the wall strains alone. So the
far end of an element shorter than ``SHORT_ELEMENT`` of the section takes as unknowns its
movement relative to the near end carried rigidly (``FrameNodes``). The near end's movement then
strains the element by exactly nothing, and the large stiffness stands on the relative movement
alone, along and across the element, whose stiffnesses are as far apart. The displacements are
the same, only the unknowns that describe them differ.

Public API
----------
RING_DOFS, ring_shapes, ring_rotation, SHORT_ELEMENT, FrameNodes.
"""

from __future__ import annotations

from typing import Dict, Iterable, List, Mapping, NamedTuple, Optional, Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["RING_DOFS", "RingShapes", "ring_shapes", "ring_rotation", "SHORT_ELEMENT", "FrameNodes"]

Array = npt.NDArray[np.float64]

#: unknowns of a wall's frame element: ``(u_s, u_n, theta)`` at both ends, then two bubbles
#: of ``u_s`` and one of ``u_n``
RING_DOFS = 9
#: an element shorter than this fraction of the section carries its far end's movement
#: relative to its near end (module docstring)
SHORT_ELEMENT = 1e-3
_S = [0, 3, 6, 7]
_N = [1, 2, 4, 5, 8]


class RingShapes(NamedTuple):
    """Rows (9,) over an element's unknowns in wall axes, at one point."""

    u_s: Array
    u_n: Array
    beta: Array       # du_n/ds
    eps_ss: Array     # du_s/ds
    kappa_ss: Array   # -d2u_n/ds2


def ring_shapes(xi: float, le: float) -> RingShapes:
    """The element's fields at ``s = xi le``, ``xi`` in ``[0, 1]``."""
    x = float(xi)
    us, un, beta, ess, kss = (np.zeros(RING_DOFS) for _ in range(5))
    us[_S] = [1.0 - x, x, 4.0 * x * (1.0 - x), 8.0 * x * (1.0 - x) * (1.0 - 2.0 * x)]
    ess[_S] = np.array([-1.0, 1.0, 4.0 - 8.0 * x, 8.0 * (1.0 - 6.0 * x + 6.0 * x * x)]) / le
    un[_N] = [1 - 3 * x**2 + 2 * x**3, le * (x - 2 * x**2 + x**3), 3 * x**2 - 2 * x**3, le * (-(x**2) + x**3),
              16.0 * x**2 * (1.0 - x) ** 2]
    beta[_N] = [(-6 * x + 6 * x**2) / le, 1 - 4 * x + 3 * x**2, (6 * x - 6 * x**2) / le, -2 * x + 3 * x**2,
                32.0 * x * (1.0 - x) * (1.0 - 2.0 * x) / le]
    kss[_N] = -np.array([(-6 + 12 * x) / le**2, (-4 + 6 * x) / le, (6 - 12 * x) / le**2, (-2 + 6 * x) / le,
                         32.0 * (1.0 - 6.0 * x + 6.0 * x * x) / le**2])
    return RingShapes(us, un, beta, ess, kss)


def ring_rotation(t: npt.ArrayLike, n: npt.ArrayLike) -> Tuple[Array, Array]:
    """``(R, V)``: ``R`` (9, 9) takes the element's global unknowns (``u_y``, ``u_z`` at the ends) to
    its wall axes, and ``V`` (2, 2) has columns ``t`` and ``n``: ``(u_y, u_z) = V (u_s, u_n)``."""
    t, n = np.asarray(t, dtype=np.float64), np.asarray(n, dtype=np.float64)
    R = np.eye(RING_DOFS)
    for j in (0, 3):
        R[j, j:j + 2] = t
        R[j + 1, j:j + 2] = n
    return R, np.column_stack([t, n])


def _carried(r: Array) -> Array:
    """(3, 3): ``(u_y, u_z, theta)`` a distance ``r = (y, z)`` from a point of a rigid body, from the point's."""
    return np.array([[1.0, 0.0, -r[1]], [0.0, 1.0, r[0]], [0.0, 0.0, 1.0]])


class FrameNodes:
    """The nodes of a section's frame, and what each node's three unknowns stand for.

    ``positions`` maps a node to its ``(y, z)`` and ``elements`` lists ``(node, node, length, t)``,
    ``t`` the unit tangent.
    A node's unknowns are its movement ``(u_y, u_z, theta)``, except at the far end of an
    element shorter than ``SHORT_ELEMENT`` of the section, where they are the movement
    relative to the near end carried rigidly, as ``(u_s, u_n, theta)`` of that element. Short elements that follow each other chain.
    """

    def __init__(self, positions: Mapping[int, Array],
                 elements: Iterable[Tuple[int, int, float, Array]]) -> None:
        self._at = {node: np.asarray(p, dtype=np.float64) for node, p in positions.items()}
        P = np.array(list(self._at.values()))
        short = SHORT_ELEMENT * float(np.max(np.ptp(P, axis=0)))
        near: Dict[int, List[Tuple[int, Array]]] = {}
        for i, j, le, t in elements:
            if le < short:
                near.setdefault(i, []).append((j, t))
                near.setdefault(j, []).append((i, t))
        self._before: Dict[int, Optional[int]] = {}
        self._axes: Dict[int, Array] = {}
        for root in near:
            if root in self._before:
                continue
            self._before[root] = None
            reached = [root]
            for i in reached:
                for j, t in near[i]:
                    if j not in self._before:
                        self._before[j] = i
                        self._axes[j] = np.array([[t[0], -t[1], 0.0], [t[1], t[0], 0.0], [0.0, 0.0, 1.0]])
                        reached.append(j)

    def relative(self, node: int) -> bool:
        """Whether the node's unknowns are relative to another node's."""
        return self._before.get(node) is not None

    def carriers(self, node: int) -> List[Tuple[int, Array]]:
        """``[(m, T), ...]``, from a node with its own movement to ``node``: its movement is ``sum T x_m``."""
        chain = [node]
        while (before := self._before.get(chain[-1])) is not None:
            chain.append(before)
        out = []
        for m in reversed(chain):
            T = np.eye(3) if m == node else _carried(self._at[node] - self._at[m])
            out.append((m, T @ self._axes[m] if m in self._axes else T))
        return out

    def between(self, i: int, j: int) -> List[Tuple[int, Array, Array, bool]]:
        """``[(m, T_i, T_j, both), ...]`` for an element from node ``i`` to node ``j``: the nodes whose
        unknowns move it, how they move its ends, and whether they carry it as a rigid body.
        The first node carries end ``i``."""
        ti, tj = dict(self.carriers(i)), dict(self.carriers(j))
        none = np.zeros((3, 3))
        return [(m, ti.get(m, none), tj.get(m, none), m in ti and m in tj) for m in {**ti, **tj}]

    def rigid(self, i: int, j: int) -> Array:
        """``(3 k, 3)``: the unknowns of the ``k`` nodes of ``between(i, j)`` when the element moves as a
        rigid body with the movement of the first of them."""
        nodes = [m for m, *_ in self.between(i, j)]
        return np.vstack([np.zeros((3, 3)) if self.relative(m) else _carried(self._at[m] - self._at[nodes[0]])
                          for m in nodes])
