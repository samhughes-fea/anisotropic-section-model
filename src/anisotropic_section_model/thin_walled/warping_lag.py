"""The warping of a uniform beam in a thin-walled section's cross-section modes (R5 section 3.13)."""
from __future__ import annotations

from typing import Any, Callable, List, Optional, Tuple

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


def shear_reach(share: npt.NDArray[np.float64], analysis: Any) -> npt.NDArray[np.float64]:
    """``share^-T`` (3, 3), with nothing for a shear force that the walls do not carry along themselves: the one across a flat strip."""
    units = np.array([1.0, 1.0, float(np.linalg.norm(np.ptp(np.array(list(analysis.section.points.values())), axis=0)))])
    return np.asarray(np.linalg.pinv(share * units / units[:, None], rcond=1e-9).T * units / units[:, None])


def uniform_strains(g: Any, solution: Any) -> npt.NDArray[np.float64]:
    """GBT wall strains (5, 6) at a wall point of a uniform beam per section force, where the bending moments are those given: they grow
    along it under a shear force, and its curvatures and warping with them."""
    out = np.zeros((5, 6))
    out[[0, 1, 2, 4]] = (g.Z @ solution["P0"] + g.B_local @ solution["W0"][g.dofs]
                         + g.Y @ solution["P1"] + g.Nx_local @ solution["W1"][g.dofs])
    return out


def uniform_work(modes: Any, X: npt.NDArray[np.float64], Om: npt.NDArray[np.float64], law: Callable[[npt.NDArray[np.float64]], npt.NDArray[np.float64]],
                 tapered: Optional[Tuple[List[npt.NDArray[np.float64]], npt.NDArray[np.float64]]] = None) -> Tuple[npt.NDArray[np.float64], ...]:
    """The work of a uniform beam's stress, per section force at unit strain energy, in walls of the law ``law(wall law)``: ``own`` (6, 6) on its
    own strains, ``on`` (6, n) on those of ``modes.stiffness``, and ``beyond`` (6, p), the part of its work on the warping fields that is not the growth
    of its axial stress along the beam. That is its work on the arms.

    ``tapered``: the strains (5, n) at the walls' points of a section that changes along the beam, and the warping (n_dof, n) at the ends that slip.
    ``on`` is then on those. The arms stay the station's."""
    an = modes.analysis
    solution, p = an._solution, Om.shape[1]
    own, on, beyond = np.zeros((6, 6)), np.zeros((6, 6 + 2 * p + 3 * X.shape[1])), np.zeros((6, p))
    b = slice(6 + p, 6 + 2 * p)
    for i, g in enumerate(an._gauss_points):
        H, e = modes._strain_map(g, X, Om)
        at = tapered[0][i] if tapered else H
        u = uniform_strains(g, solution)
        stress = g.weight * u.T @ law(modes._laws[e["wall"].laminate_id])
        own += stress @ u
        on += stress @ at
        beyond += stress @ H[:, b] - np.outer(g.weight * g.K[0] @ (g.Z @ solution["P1"] + g.B_local @ solution["W1"][g.dofs]), H[0, 6:6 + p])
    for g in an._foot_points:
        stress = g.weight * g.K[1, 1] * (g.B_local[1] @ solution["W0"][g.dofs])
        slip = g.B_local[1] @ Om[g.dofs]
        own += np.outer(stress, g.B_local[1] @ solution["W0"][g.dofs])
        on[:, b] += np.outer(stress, slip)
        beyond += np.outer(stress, slip)
        if tapered:
            on += np.outer(stress, g.B_local[1] @ tapered[1][g.dofs])
            on[:, b] -= np.outer(stress, slip)
    scale = unit_energy(an._solution["flexibility"])[:, None]
    return scale * own * scale.T, scale * on, scale * beyond


def lag_work(lag: npt.NDArray[np.float64], own: npt.NDArray[np.float64], on: npt.NDArray[np.float64], beyond: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The work of a uniform beam's stress on the arms' part of the lag ``b - M psi`` of the warping, per strain of ``CrossSectionModes.stiffness``: its
    flow runs on through the rigid arms, which do not shear (R5 section 3.13).

    ``own``, ``on`` and ``beyond``: ``uniform_work``. ``lag`` (p, 6 + p): the lag per ``[psi6, b]``. The uniform beam is the nearest one, in strain
    energy, to the walls' strains but the arms'. What stays of the energy is a sum of squares, so the stiffness is never negative."""
    n, p = on.shape[1], len(lag)
    if not p:
        return np.zeros((n, n))
    b = np.arange(6 + p, 6 + 2 * p)
    at = np.r_[:6, b]

    def rest(work: npt.NDArray[np.float64], part: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:   # on all strains but ``part`` of the lag's
        out = work.copy()
        out[:, b] = 0.0
        out[:, :6] -= work[:, b] @ lag[:, :6]
        out[:, at] += (work[:, b] - part) @ lag
        return out

    work = np.zeros((n, n))
    work[:, at] = rest(on, beyond).T @ np.linalg.solve(own + NOT_CARRIED * np.eye(6), beyond) @ lag
    return work + work.T
