"""The lag of a thin-walled section's warping amplitudes behind a uniform beam's: the work that the GBT stiffness leaves out
(R5 sections 3.13 and 3.15). ``modes`` is a ``CrossSectionModes``, whose module imports this one."""
from __future__ import annotations

from typing import Any, Callable, Tuple

import numpy as np
import numpy.typing as npt

#: Singular values below this are warping fields that no section force of a uniform beam brings.
SAME_WARPING = 1e-8
#: Singular values below this, of the plane fields' energy or of a uniform beam's strains per section force, are directions that a section does not have.
NOT_CARRIED = 1e-12


def without_torsion(law: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The wall law without the moment that twists a wall free of shear flow. It is not ``M_xs``, which holds the flow times the
    offset of the material from the line, but the same for every line."""
    flow = law[4] - law[4, 1] / law[1, 1] * law[1]
    return law - np.outer(flow, flow) / flow[4]


def section_size(analysis: Any) -> float:
    return float(np.linalg.norm(np.ptp(np.array(list(analysis.section.points.values())), axis=0)))


def strain_scale(analysis: Any) -> npt.NDArray[np.float64]:
    """What makes the six beam strains, and the forces that go with them, comparable: the section's size on curvatures and twist."""
    size = section_size(analysis)
    return np.array([1.0, size, size, 1.0, 1.0, size])


def pairs(d: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``(6,)`` energies or flexibilities with the larger of the two in bending, and of the two in shear, in place of each."""
    return np.repeat([d[0], d[1:3].max(), d[3:5].max(), d[5]], [1, 2, 2, 1])


def unit_energy(flexibility: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Size (6,) of each section force at unit strain energy; none for a force that the walls do not carry."""
    d = np.diag(flexibility)
    carried = d > NOT_CARRIED * pairs(d)
    return np.where(carried, 1.0 / np.sqrt(np.where(carried, d, 1.0)), 0.0)


def energy_axes(flexibility: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``L`` (6, k), section forces whose strain energies add up, each of unit energy: ``L L^T`` is the stiffness. Another origin or direction
    of the section's axes only turns them among each other, so a least-squares fit over them is the same in every frame."""
    scale = unit_energy(flexibility)
    size, turn = np.linalg.eigh(scale[:, None] * flexibility * scale)
    kept = size > NOT_CARRIED
    return scale[:, None] * turn[:, kept] / np.sqrt(size[kept])


def carried_fields(W: npt.NDArray[np.float64], E: npt.NDArray[np.float64], tol: float) -> npt.NDArray[np.float64]:
    """The combinations of the warping fields ``W`` of section forces of unit complementary energy (``energy_axes``) whose own shear energy ``E`` is more
    than ``tol`` of it. The ratio does not depend on the section, and forces that warp a section alike are told from round-off, about any axes."""
    size, turn = np.linalg.eigh(W.T @ E @ W)
    return W @ turn[:, size > tol]


def uniform_amplitudes(modes: Any) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """``(M0, rho)`` (n_sv, 6) and (3, 6), per unit section force: the Saint-Venant warping in the warping fields, whose
    columns are orthogonal in the walls' axial stiffness, and its plane part in ``1, y, z``."""
    sol, A, n = modes.analysis._solution, modes._axial_warping_stiffness, modes._n_field
    Om, plane = modes._warping_basis[0][:, :modes.n_sv_warping], modes.analysis._rigid_warping[:n]
    W = np.vstack([sol["W0"], sol["P0"][3:6]])[:n]
    M0 = np.linalg.solve(Om.T @ A @ Om, Om.T @ A @ W)
    return M0, solve_carried(plane.T @ A @ plane, plane.T @ A @ W, np.array([1.0, *[1.0 / section_size(modes.analysis)] * 2]))


def uniform_warping(modes: Any) -> npt.NDArray[np.float64]:
    """``M`` (n_sv, 6): the amplitudes of the warping fields in a uniform beam per unit ``psi6``.

    The Saint-Venant warping has a plane part ``y`` or ``z`` beside them, which shears the walls as ``gamma_xy`` and
    ``gamma_xz`` do. So the walls are at the strains ``P0`` of the Saint-Venant solution plus that shear, where the
    beam is at ``psi6``. Laminates with coupled stretch and shear make the two differ under an axial force and
    moments too (R5 section 3.13)."""
    M0, rho = modes._uniform_amplitudes
    walls, reach = modes.analysis._solution["P0"].copy(), np.eye(6)
    walls[3:5] += rho[1:]
    reach[3:, 3:] = np.linalg.pinv(modes._shear_flow_share, rcond=NOT_CARRIED).T
    return M0 @ solve_carried(walls, reach, strain_scale(modes.analysis))


def twist_of_modes(modes: Any) -> npt.NDArray[np.float64]:
    """The twist rate that each warping mode stands for in the walls' own twist: that of ``CrossSectionModes._twist_carried``.

    Laminates that couple stretch with shear warp under an axial force and moments too, and the warping of a twist may then
    be a combination of others. No choice gives every uniform beam its own twist, and this is the nearest
    one: least squares over the section forces, by strain energy (``energy_axes``). The twist rate is the walls' own, ``P0``. The flexibility's
    differs under a shear force, whose work also counts the bending that grows along the beam."""
    twist = modes._twist_carried[0] @ modes._warping_basis[0]
    k = modes.n_sv_warping
    if k > len(modes._twist_warping[3]) > 0:
        solution = modes.analysis._solution
        L = energy_axes(solution["flexibility"])
        twist[:k] = solution["P0"][5] @ L @ np.linalg.pinv(modes._uniform_amplitudes[0] @ L, rcond=SAME_WARPING)
    return twist


def solve_carried(K: npt.NDArray[np.float64], rhs: npt.NDArray[np.float64], scale: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """``K^-1 rhs``, with nothing for what the section does not have: a flat strip has no plane field across itself, and its walls carry no shear
    force that way. ``scale`` brings the rows and columns of ``K`` to the same units."""
    u, sv, vt = np.linalg.svd(scale[:, None] * K * scale)
    if sv[-1] > NOT_CARRIED * sv[0]:
        return np.linalg.solve(K, rhs)
    kept = sv > NOT_CARRIED * sv[0]
    return scale[:, None] * (vt[kept].T @ ((u[:, kept].T @ (scale[:, None] * rhs)) / sv[kept][:, None]))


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


def lag_work(energy: npt.NDArray[np.float64], free: npt.NDArray[np.float64], own: npt.NDArray[np.float64], on: npt.NDArray[np.float64],
             growth: npt.NDArray[np.float64], lag: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Stress that does no work on the lag ``b - M psi`` of the warping, but does in the wall energy ``energy``, per strain of
    ``CrossSectionModes.stiffness``. ``free``: the energy of walls ``without_torsion``; ``own``, ``on`` and ``growth``: ``uniform_work`` in them;
    ``lag`` (p, 6 + p): the lag per ``[psi6, b]``.

    Along a wall the flow of a uniform beam does none over the section, with the rigid arms of walls that end at faces,
    through which it runs on. Through a wall the lag's twist is half of its strain and ``gamma_xn``, which
    the wall law does not have, the other half, and the walls' own torsion does none over both.

    On the warping fields themselves the uniform beam's stress does the work ``growth``, by equilibrium, and that stays. The uniform beam is
    the nearest one, in the energy ``free``, to the walls' strains but those of the arms and the twist. What stays of the energy is a sum of squares, so the stiffness is never negative."""
    n, p = len(energy), len(lag)
    if not p:
        return np.zeros((n, n))
    b = np.arange(6 + p, 6 + 2 * p)
    at = np.r_[:6, b]

    def rest(work: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:   # on the strains of psi6, b' and the modes, and of b = M psi6
        out = work.copy()
        out[:, b] = 0.0
        out[:, :6] -= work[:, b] @ lag[:, :6]
        return out

    work = np.zeros((n, n))
    uniform = rest(on)
    uniform[:, at] += growth @ lag
    work[:, at] = (rest((energy - free)[b]).T + uniform.T @ np.linalg.solve(own + NOT_CARRIED * np.eye(6), on[:, b] - growth)) @ lag
    return work + work.T
