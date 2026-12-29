"""The lag of a thin-walled section's warping amplitudes behind a uniform beam's: the work that the GBT stiffness leaves out
(R5 sections 3.13 and 3.15)."""
from __future__ import annotations

from typing import TYPE_CHECKING, Tuple

import numpy as np
import numpy.typing as npt

if TYPE_CHECKING:
    from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes

#: Added to the energy of a uniform beam's strains in walls without torsion of their own, over that with it: a twist of an open section has none.
TWIST_ONLY = 1e-12
#: Singular values below this are warping fields that no section force of a uniform beam brings.
SAME_WARPING = 1e-8


def without_torsion(law: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """The wall law without the moment that twists a wall free of shear flow. It is not ``M_xs``, which holds the flow times the
    offset of the material from the line, but the same for every line."""
    flow = law[4] - law[4, 1] / law[1, 1] * law[1]
    return law - np.outer(flow, flow) / flow[4]


def uniform_amplitudes(modes: CrossSectionModes) -> Tuple[npt.NDArray[np.float64], npt.NDArray[np.float64]]:
    """``(M0, rho)`` (n_sv, 6) and (3, 6), per unit section force: the Saint-Venant warping in the warping fields, whose
    columns are orthogonal in the walls' axial stiffness, and its plane part in ``1, y, z``."""
    sol, A, n = modes.analysis._solution, modes._axial_warping_stiffness, modes._n_field
    Om, plane = modes._warping_basis[0][:, :modes.n_sv_warping], modes.analysis._rigid_warping[:n]
    W = np.vstack([sol["W0"], sol["P0"][3:6]])[:n]
    M0, rho = (np.linalg.solve(Q.T @ A @ Q, Q.T @ A @ W) for Q in (Om, plane))
    return M0, rho


def uniform_warping(modes: CrossSectionModes) -> npt.NDArray[np.float64]:
    """``M`` (n_sv, 6): the amplitudes of the warping fields in a uniform beam per unit ``psi6``.

    The Saint-Venant warping has a plane part ``y`` or ``z`` beside them, which shears the walls as ``gamma_xy`` and
    ``gamma_xz`` do. So the walls are at the strains ``P0`` of the Saint-Venant solution plus that shear, where the
    beam is at ``psi6``. Laminates with coupled stretch and shear make the two differ under an axial force and
    moments too (R5 section 3.13)."""
    M0, rho = modes._uniform_amplitudes
    walls, reach = modes.analysis._solution["P0"].copy(), np.eye(6)
    walls[3:5] += rho[1:]
    reach[3:, 3:] = modes._shear_reach
    return M0 @ np.linalg.solve(walls, reach)


def twist_of_modes(modes: CrossSectionModes) -> npt.NDArray[np.float64]:
    """The twist rate that each warping mode stands for in the walls' own twist: that of ``CrossSectionModes._twist_carried``.

    Laminates that couple stretch with shear warp under an axial force and moments too, and the warping of a twist may then
    be a combination of others. No choice gives every uniform beam its own twist, and this is the nearest
    one: least squares over the six section forces, each at unit strain energy."""
    twist = modes._twist_carried[0] @ modes._warping_basis[0]
    k = modes.n_sv_warping
    if k > len(modes._twist_warping[3]) > 0:
        S = np.linalg.inv(modes.analysis.stiffness)
        scale = 1.0 / np.sqrt(np.diag(S))
        twist[:k] = (S[5] * scale) @ np.linalg.pinv(modes._uniform_amplitudes[0] * scale, rcond=SAME_WARPING)
    return twist


def lag_work(energy: npt.NDArray[np.float64], free: npt.NDArray[np.float64], lag: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    """Stress that does no work on the lag ``b - M psi`` of the warping, but does in the wall energy ``energy``, per strain of
    ``CrossSectionModes.stiffness``. ``free``: the energy of walls ``without_torsion``; ``lag`` (p, 6 + p): the lag per ``[psi6, b]``.

    Along a wall the flow of a uniform beam does none over the section, with the rigid arms of walls that end at faces,
    through which it runs on. Through a wall the lag's twist is half of its strain and ``gamma_xn``, which
    the wall law does not have, the other half, and the walls' own torsion does none over both.

    With ``s``, ``v`` and ``c`` the wall strains of the uniform beam, of ``b'`` and the modes, and of the lag, the
    work is that of the part of ``s + v`` in the span of the uniform beam's strains and of any twist
    of the walls. What stays is a sum of squares, so the stiffness is never negative."""
    n, p = len(energy), len(lag)
    if not p:
        return np.zeros((n, n))
    rest, b = np.r_[6:6 + p, 6 + 2 * p:n], np.arange(6 + p, 6 + 2 * p)
    beam = np.zeros((n, 6))                                            # the uniform beam's psi and b
    beam[:6], beam[b] = np.eye(6), -lag[:, :6]
    on = np.zeros((n, p))
    on[:6] = beam.T @ energy[:, b]
    on[rest] = energy[np.ix_(rest, b)] - free[np.ix_(rest, b)]
    # a uniform beam that only twists its walls has no energy in ``free``, and does no work there
    ss = beam.T @ free @ beam + TWIST_ONLY * np.diag(np.diag(beam.T @ energy @ beam))
    on[rest] += free[rest] @ beam @ np.linalg.solve(ss, beam.T @ free[:, b])
    work = np.zeros((n, n))
    work[:, np.r_[:6, b]] = on @ lag
    return work + work.T
