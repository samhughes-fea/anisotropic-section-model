"""The warping of a uniform beam in a thin-walled section's cross-section modes (R5 section 3.13)."""
from __future__ import annotations

from typing import Any, Callable, Tuple

import numpy as np
import numpy.typing as npt

#: Singular values below this, of the plane fields' energy or of a uniform beam's strains per section force, are directions that a section does not have.
NOT_CARRIED = 1e-12


def solve_carried(K: npt.NDArray[np.float64], rhs: npt.NDArray[np.float64], scale: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``K^-1 rhs``, with nothing for what the section does not have: a flat strip has no plane field across itself, and its walls carry no shear
    force that way. ``scale`` brings the rows and columns of ``K`` to the same units."""
    u, sv, vt = np.linalg.svd(scale[:, None] * K * scale)
    if sv[-1] > NOT_CARRIED * sv[0]:
        return np.linalg.solve(K, rhs)
    kept = sv > NOT_CARRIED * sv[0]
    return scale[:, None] * (vt[kept].T @ ((u[:, kept].T @ (scale[:, None] * rhs)) / sv[kept][:, None]))


def pairs(d: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``(6,)`` energies or flexibilities with the larger of the two in bending, and of the two in shear, in place of each."""
    return np.repeat([d[0], d[1:3].max(), d[3:5].max(), d[5]], [1, 2, 2, 1])


def unit_energy(flexibility: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Size (6,) of each section force at unit strain energy; none for a force that the walls do not carry."""
    d = np.diag(flexibility)
    carried = d > NOT_CARRIED * pairs(d)
    return np.where(carried, 1.0 / np.sqrt(np.where(carried, d, 1.0)), 0.0)


def uniform_strains(g: Any, solution: Any) -> npt.NDArray[np.float64]:
    """GBT wall strains (5, 6) at a wall point of a uniform beam per section force, where the bending moments are those given: they grow
    along it under a shear force, and its curvatures and warping with them."""
    out = np.zeros((5, 6))
    out[[0, 1, 2, 4]] = (g.Z @ solution["P0"] + g.B_local @ solution["W0"][g.dofs]
                         + g.Y @ solution["P1"] + g.Nx_local @ solution["W1"][g.dofs])
    return out


def uniform_work(modes: Any, X: npt.NDArray[np.float64], Om: npt.NDArray[np.float64],
                 law: Callable[[npt.NDArray[np.float64]], npt.NDArray[np.float64]]) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """The work of a uniform beam's stress, per section force at unit strain energy, in walls of the law ``law(wall law)``: (6, 6) on its
    own strains, (6, n) on those of ``modes.stiffness``, and (6, p) the growth of its axial stress along the beam on the warping fields."""
    an = modes.analysis
    solution, p = an._solution, Om.shape[1]
    own, on, growth = np.zeros((6, 6)), np.zeros((6, 6 + 2 * p + 3 * X.shape[1])), np.zeros((6, p))
    for g in an._gauss_points:
        H, e = modes._strain_map(g, X, Om)
        u = uniform_strains(g, solution)
        stress = g.weight * u.T @ law(modes._laws[e["wall"].laminate_id])
        own += stress @ u
        on += stress @ H
        growth += np.outer(g.weight * g.K[0] @ (g.Z @ solution["P1"] + g.B_local @ solution["W1"][g.dofs]), H[0, 6:6 + p])
    for g in an._foot_points:
        stress = g.weight * g.K[1, 1] * (g.B_local[1] @ solution["W0"][g.dofs])
        own += np.outer(stress, g.B_local[1] @ solution["W0"][g.dofs])
        on[:, 6 + p:6 + 2 * p] += np.outer(stress, g.B_local[1] @ Om[g.dofs])
    scale = unit_energy(an._solution["flexibility"])
    return scale[:, None] * own * scale, scale[:, None] * on, scale[:, None] * growth


def lag_work(own: npt.NDArray[np.float64], on: npt.NDArray[np.float64], growth: npt.NDArray[np.float64], lag: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The work of a uniform beam's stress on the arms' part of the lag ``b - M psi`` of the warping, per strain of ``CrossSectionModes.stiffness``: its
    flow runs on through the rigid arms, which do not shear (R5 section 3.13).

    ``own``, ``on`` and ``growth``: ``uniform_work``. ``lag`` (p, 6 + p): the lag per ``[psi6, b]``. On the warping itself the stress does the work
    ``growth``, by equilibrium, and that stays. The uniform beam is the nearest one, in strain energy, to the walls' strains but the arms'.
    What stays of the energy is a sum of squares, so the stiffness is never negative."""
    n, p = on.shape[1], len(lag)
    if not p:
        return np.zeros((n, n))
    b = np.arange(6 + p, 6 + 2 * p)
    at = np.r_[:6, b]
    rest = on.copy()                                                   # on the strains of psi6, b' and the modes, of b = M psi6, and of the lag but the arms'
    rest[:, b] = 0.0
    rest[:, :6] -= on[:, b] @ lag[:, :6]
    rest[:, at] += growth @ lag
    work = np.zeros((n, n))
    work[:, at] = rest.T @ np.linalg.solve(own + NOT_CARRIED * np.eye(6), on[:, b] - growth) @ lag
    return work + work.T
