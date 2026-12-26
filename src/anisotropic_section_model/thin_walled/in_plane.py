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

Public API
----------
RING_DOFS, ring_shapes, ring_rotation, ring_rigid.
"""

from __future__ import annotations

from typing import NamedTuple, Tuple

import numpy as np
import numpy.typing as npt

__all__ = ["RING_DOFS", "RingShapes", "ring_shapes", "ring_rotation", "ring_rigid"]

Array = npt.NDArray[np.float64]

#: unknowns of a wall's frame element: ``(u_s, u_n, theta)`` at both ends, then two bubbles
#: of ``u_s`` and one of ``u_n``
RING_DOFS = 9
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


def ring_rigid(r: npt.ArrayLike) -> Array:
    """(9, 3): the element's global unknowns when it moves as a rigid body with ``(u_y, u_z, theta)``
    of its first end; ``r = (y, z)`` runs from the first end to the second."""
    y, z = np.asarray(r, dtype=np.float64)
    out = np.zeros((RING_DOFS, 3))
    out[:3] = out[3:6] = np.eye(3)
    out[3:5, 2] = -z, y
    return out
