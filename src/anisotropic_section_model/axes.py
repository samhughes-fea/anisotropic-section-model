"""The package's one axis convention, and every conversion out of it.

Public frame: the geometry kernel's blade frame B
-------------------------------------------------
Every public result of this package (``ThinWalledSection``, ``SolidSection``,
``BeamDynBlade``, the stiffness and mass matrices, the centres, the section points) is in
the geometry kernel's blade frame B (implicit-geometry-kernel R1, decision 0025), the
frame every tool of the suite exchanges vectors in:

- ``X`` flapwise, towards the suction side;
- ``Y`` edgewise, towards the trailing edge;
- ``Z`` the beam axis, from root to tip; ``(X, Y, Z)`` is right-handed;
- generalised strains and forces are in BeamDyn's order, ``STRAINS`` against ``FORCES``:
  ``[gamma_X, gamma_Y, eps, kappa_X, kappa_Y, kappa_Z]`` against
  ``[F_X, F_Y, N, M_X, M_Y, M_Z]``, with ``gamma_X = u_X' - theta_Y`` and
  ``gamma_Y = u_Y' + theta_X``. A Vlasov or Benscoter warping degree of freedom is a
  seventh entry (its force is the bimoment);
- second moments keep the kernel's names: ``EI_XX = int E Y^2`` (edgewise),
  ``EI_YY = int E X^2`` (flapwise), ``EI_XY = int E X Y``;
- twist (``BeamDynBlade.from_sections``, ``BeamDynBlade.twist``) is the kernel's theta
  (R1.3), in degrees: positive moves the leading edge towards the pressure side (towards
  feather). It is the same number as BeamDyn's ``initial_twist`` and windIO 2.0's
  ``outer_shape.twist``. As a rotation it is ``-theta`` about ``+Z``: a section twisted by
  ``t`` is the untwisted one turned by ``rotation6(-t)``.

B is BeamDyn's blade frame (``X_r`` towards the suction side, ``Y_r`` towards the
trailing edge), so BeamDyn and windIO tables need only the twist taken off.

Frames at the boundaries
------------------------
Two other frames appear only inside the package or where it reads other code. This
module holds the conversion to each, so nothing else spells them out.

- **Swapped order** (the kernel's Cartesian order): ``SectionCut`` walls and shell
  meshes are built in ``(x, y, z)`` with ``x = Y`` (towards the trailing edge),
  ``y = X`` (towards the suction side) and ``z = Z``, also right-handed. It is a
  reflection of B (kernel R1.27 to R1.29): points and forces swap ``x`` and ``y``;
  moments, rotations, curvatures and twist rates also change sign
  (``SWAPPED_TO_B``, ``from_swapped``, ``to_swapped``). The section solvers compute in
  this order; ``ThinWalledSection`` and ``SolidSection`` convert at their edges.
- **Engine frame** (``thin_walled``, ``solid``): the section solvers moved from 1d-fem
  work with the beam along ``x`` and section axes ``(y, z)``, strains ``ENGINE_STRAINS``
  = ``[eps, kappa_y, kappa_z, gamma_xy, gamma_xz, phi]``. It is a cyclic relabelling of
  the swapped order, engine ``(x, y, z)`` = swapped ``(z, x, y)`` (``FROM_ENGINE``,
  ``TO_ENGINE``), so engine section coordinates ``(y, z)`` are B's ``(Y, X)``.
  ``from_engine`` and ``to_engine`` go between the engine frame and B.
- ``section_analysis.SectionAnalysis`` is in B since section contract v3; its builders
  convert the solvers' engine-frame results once. A beam code whose elements use another
  frame (1d-fem) converts each section itself.
- **Geometry kernel twist input** (``Station(twist=...)``, ``SectionCut.twist``): the
  kernel's ``BladeGeometry`` takes a nose-up twist ``tau = -theta`` (kernel R1.11), so
  ``twist_from_kernel`` and ``twist_to_kernel`` change its sign. The kernel's own
  ``write_windio`` writes that input sign.

Public API
----------
STRAINS, FORCES, DISPLACEMENTS, SWAPPED_STRAINS, SWAPPED_FORCES, ENGINE_STRAINS,
ENGINE_FORCES, FROM_ENGINE, TO_ENGINE, SWAPPED_TO_B, from_engine, to_engine, from_swapped,
to_swapped, point_from_swapped, point_to_swapped, stiffness_about, mass_matrix, rotation6,
to_beamdyn_frame, twist_from_kernel, twist_to_kernel. ``MIRROR`` is deprecated
(``SWAPPED_TO_B``).
"""

from __future__ import annotations

import warnings
from typing import Any, Tuple

import numpy as np
import numpy.typing as npt

#: public generalised strains (frame B, BeamDyn's order)
STRAINS: Tuple[str, ...] = ("gamma_X", "gamma_Y", "eps", "kappa_X", "kappa_Y", "kappa_Z")
#: public generalised forces, work-conjugate to ``STRAINS``
FORCES: Tuple[str, ...] = ("F_X", "F_Y", "N", "M_X", "M_Y", "M_Z")
#: public displacements and rotations (``TimoshenkoBeam``, the mass matrix)
DISPLACEMENTS: Tuple[str, ...] = ("u_X", "u_Y", "u_Z", "theta_X", "theta_Y", "theta_Z")

#: strains in the swapped order, the kernel's Cartesian order (x to the TE, y to the suction side)
SWAPPED_STRAINS: Tuple[str, ...] = ("gamma_x", "gamma_y", "eps", "kappa_x", "kappa_y", "kappa_z")
#: forces in the swapped order, work-conjugate to ``SWAPPED_STRAINS``
SWAPPED_FORCES: Tuple[str, ...] = ("Fx", "Fy", "N", "Mx", "My", "Mz")

#: engine strains (``thin_walled``, ``solid``: beam axis x, section axes (y, z))
ENGINE_STRAINS: Tuple[str, ...] = ("eps", "kappa_y", "kappa_z", "gamma_xy", "gamma_xz", "phi")
#: engine forces, work-conjugate to ``ENGINE_STRAINS``
ENGINE_FORCES: Tuple[str, ...] = ("N", "M_y", "M_z", "V_y", "V_z", "T")

#: swapped-order entry ``i`` is engine entry ``FROM_ENGINE[i]`` (a relabelling, no signs)
FROM_ENGINE: Tuple[int, ...] = (3, 4, 0, 1, 2, 5)
#: engine entry ``i`` is swapped-order entry ``TO_ENGINE[i]``
TO_ENGINE: Tuple[int, ...] = tuple(int(i) for i in np.argsort(FROM_ENGINE))

_SWAP = np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
#: a force-moment (strain, or displacement-rotation) 6-vector from the swapped order to B:
#: x and y swap, and moments and rotations (pseudo-vectors) change sign (kernel R1.29).
#: Its own inverse.
SWAPPED_TO_B = np.block([[_SWAP, np.zeros((3, 3))], [np.zeros((3, 3)), -_SWAP]])
SWAPPED_TO_B.setflags(write=False)


def __getattr__(name: str) -> Any:
    if name == "MIRROR":
        warnings.warn("axes.MIRROR is axes.SWAPPED_TO_B: the public frame is now B, which is "
                      "BeamDyn's frame; MIRROR is removed in 1.0", DeprecationWarning, stacklevel=2)
        return SWAPPED_TO_B
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def _check(a: npt.ArrayLike) -> npt.NDArray[np.float64]:
    a = np.asarray(a, dtype=np.float64)
    n = a.shape[-1]
    if n < 6 or (a.ndim >= 2 and a.shape[-2] != n):
        raise ValueError(f"expected a vector of 6 or more entries or a square matrix, got {a.shape}")
    return a


def _apply(a: npt.NDArray[np.float64], T: npt.NDArray[np.float64]) -> npt.NDArray[np.float64]:
    if a.ndim == 1:
        return T @ a
    return T @ a @ T.T


def _swapped_to_b_matrix(n: int) -> npt.NDArray[np.float64]:
    """n x n map from the swapped order to B: ``SWAPPED_TO_B`` on the first six entries,
    a sign change on a seventh (warping: the derivative of ``kappa_Z``, a pseudo-scalar),
    and later entries (GBT mode amplitudes, defined on the section itself) unchanged."""
    T = np.eye(n)
    T[:6, :6] = SWAPPED_TO_B
    if n > 6:
        T[6, 6] = -1.0
    return T


def _engine_to_swapped_matrix(n: int) -> npt.NDArray[np.float64]:
    T = np.zeros((n, n))
    idx = list(FROM_ENGINE) + list(range(6, n))
    T[np.arange(n), idx] = 1.0
    return T


def _engine_to_b_matrix(n: int) -> npt.NDArray[np.float64]:
    """n x n map ``T`` with ``v_B = T v_engine`` (so ``v_engine = T.T v_B``)."""
    return _swapped_to_b_matrix(n) @ _engine_to_swapped_matrix(n)


def from_swapped(a: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Strains, forces, displacements or a 6 x 6 (or larger) matrix from the swapped order
    to B. ``a`` is one vector of n >= 6 entries or a stack of square matrices
    (``(..., n, n)``); a seventh (warping) entry changes sign."""
    a = _check(a)
    return _apply(a, _swapped_to_b_matrix(a.shape[-1]))


def to_swapped(a: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Inverse of ``from_swapped`` (the same map: it is its own inverse)."""
    return from_swapped(a)


def from_engine(a: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Strains, forces or a stiffness from the engine frame to B.

    ``a`` is one vector of n >= 6 entries or a stack of square matrices
    (``(..., n, n)``); a seventh (warping) entry stays last and changes sign.
    """
    a = _check(a)
    return _apply(a, _engine_to_b_matrix(a.shape[-1]))


def to_engine(a: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Inverse of ``from_engine``: B to the engine frame."""
    a = _check(a)
    return _apply(a, _engine_to_b_matrix(a.shape[-1]).T)


def point_from_swapped(p: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Section points ``(..., 2)`` from the swapped order ``(x, y)`` to B ``(X, Y)``."""
    p = np.asarray(p, dtype=np.float64)
    if p.shape[-1:] != (2,):
        raise ValueError(f"points must have shape (..., 2); got {p.shape}")
    return p[..., ::-1].copy()


def point_to_swapped(p: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Section points ``(..., 2)`` from B ``(X, Y)`` to the swapped order ``(x, y)``."""
    return point_from_swapped(p)


def rotation6(angle_deg: float) -> npt.NDArray[np.float64]:
    """6 x 6 rotation of a force-moment (or strain, or displacement-rotation) vector by
    ``angle_deg`` about ``Z``, right-handed: the same 3 x 3 rotation on both halves. In B a
    section twisted by ``t`` is the untwisted one turned by ``rotation6(-t)``."""
    t = np.radians(float(angle_deg))
    c, s = np.cos(t), np.sin(t)
    R = np.array([[c, -s, 0.0], [s, c, 0.0], [0.0, 0.0, 1.0]])
    return np.block([[R, np.zeros((3, 3))], [np.zeros((3, 3)), R]])


def to_beamdyn_frame(matrix: npt.ArrayLike, twist: float = 0.0) -> npt.NDArray[np.float64]:
    """A public (B) 6 x 6 stiffness or mass matrix to BeamDyn's local frame.

    ``matrix`` is in B with the section twisted by ``twist`` degrees (the kernel's theta,
    BeamDyn's sign). The result is in the untwisted, chord-aligned frame; B is BeamDyn's
    frame, so nothing else changes.
    """
    T = rotation6(float(twist))
    return T @ np.asarray(matrix, dtype=np.float64) @ T.T


def twist_from_kernel(twist: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """The geometry kernel's ``BladeGeometry`` twist input (``SectionCut.twist``, nose up,
    tau) to the public twist theta (degrees)."""
    return -np.asarray(twist, dtype=np.float64)


def twist_to_kernel(twist: npt.ArrayLike) -> npt.NDArray[np.float64]:
    """Public twist theta (degrees) to the kernel's ``Station(twist=...)`` input (tau)."""
    return -np.asarray(twist, dtype=np.float64)


def _mass_matrix_swapped(mass: dict, reference=(0.0, 0.0)) -> npt.NDArray[np.float64]:
    """The 6 x 6 mass matrix in the swapped order about ``reference`` (swapped (x, y))."""
    xr, yr = float(reference[0]), float(reference[1])
    m = float(mass["m"])
    xm, ym = float(mass["y_m"]), float(mass["z_m"])
    ixx = mass["I_yy"] - 2.0 * yr * m * ym + m * yr * yr
    iyy = mass["I_zz"] - 2.0 * xr * m * xm + m * xr * xr
    ixy = mass["I_yz"] - xr * m * ym - yr * m * xm + m * xr * yr
    xc, yc = xm - xr, ym - yr
    M = np.zeros((6, 6))
    M[0, 0] = M[1, 1] = M[2, 2] = m
    M[0, 5] = M[5, 0] = -m * yc
    M[1, 5] = M[5, 1] = m * xc
    M[2, 3] = M[3, 2] = m * yc
    M[2, 4] = M[4, 2] = -m * xc
    M[3, 3], M[4, 4], M[5, 5] = ixx, iyy, ixx + iyy
    M[3, 4] = M[4, 3] = -ixy
    return M


def mass_matrix(mass: dict, reference=(0.0, 0.0)) -> npt.NDArray[np.float64]:
    """Public (B) 6 x 6 sectional mass matrix about ``reference`` (X, Y) from an engine
    ``mass_properties`` dictionary (``m``, ``y_m``, ``z_m``, ``I_yy`` = int rho z^2,
    ``I_zz`` = int rho y^2, ``I_yz``, about the origin; engine (y, z) are B's (Y, X)).

    BeamDyn's order and form: [u_X, u_Y, u_Z, theta_X, theta_Y, theta_Z],

        [[m, 0, 0, 0, 0, -m Yc], [0, m, 0, 0, 0, m Xc], [0, 0, m, m Yc, -m Xc, 0],
         [0, 0, m Yc, i_XX, -i_XY, 0], [0, 0, -m Xc, -i_XY, i_YY, 0],
         [-m Yc, m Xc, 0, 0, 0, i_XX + i_YY]]

    with (Xc, Yc) the mass centre from ``reference``, i_XX = int rho (Y - Y_r)^2,
    i_YY = int rho (X - X_r)^2 and i_XY = int rho (X - X_r)(Y - Y_r) per unit length.
    """
    return from_swapped(_mass_matrix_swapped(mass, (float(reference[1]), float(reference[0]))))


def stiffness_about(K_engine: npt.ArrayLike, reference=(0.0, 0.0)) -> npt.NDArray[np.float64]:
    """An engine 6 x 6 stiffness about the origin, as the public (B) 6 x 6 about
    ``reference`` (X, Y); engine (y, z) are B's (Y, X)."""
    from anisotropic_section_model.thin_walled.section_analysis import stiffness_about as _about

    return from_engine(_about(K_engine, float(reference[1]), float(reference[0])))


def ply_angle_from_laminate_frame(angle_deg: float, normal_alignment: float = 1.0) -> Tuple[float, bool]:
    """This package's ply angle ``theta`` and stacking order for a ply given in the geometry
    kernel's laminate frame E (as plybook gives a layup).

    On a blade wall the kernel's E (``mesh.shell.frames.reference_frames``) has ``e1`` the
    span axis projected onto the wall, ``e3`` the wall normal (out of the section on skins
    and caps, towards the trailing edge on webs) and ``e2 = e3 x e1``; a ply angle turns
    from ``e1`` towards ``e2`` and plies are listed along ``e3``. A wall here has axes
    ``(x, s, n)``: ``x`` the beam axis, ``s`` along the wall, ``n = x cross s`` the stacking
    direction, and ``theta`` turns from ``x`` towards ``s``. As ``x = e1`` and
    ``s = n cross x``, the two agree where ``n = e3`` (``normal_alignment`` +1, the case for
    every wall ``thin_walled_from_cut`` builds): ``theta`` is the angle and the plies keep
    their order. Where ``n = -e3`` (-1), ``s = -e2``: ``theta`` is minus the angle and the
    plies are listed in reverse.

    Parameters
    ----------
    angle_deg : float
        Ply angle about ``e3`` from ``e1`` towards ``e2``, in degrees.
    normal_alignment : float
        The sign of ``n . e3``.

    Returns
    -------
    (float, bool)
        ``theta`` in degrees, and whether the plies are listed in reverse.
    """
    if normal_alignment == 0.0:
        raise ValueError("normal_alignment must be the sign of n . e3, not 0")
    if normal_alignment > 0.0:
        return float(angle_deg), False
    return -float(angle_deg) + 0.0, True


__all__ = [
    "ply_angle_from_laminate_frame",
    "DISPLACEMENTS",
    "ENGINE_FORCES",
    "ENGINE_STRAINS",
    "FORCES",
    "FROM_ENGINE",
    "STRAINS",
    "SWAPPED_FORCES",
    "SWAPPED_STRAINS",
    "SWAPPED_TO_B",
    "TO_ENGINE",
    "from_engine",
    "from_swapped",
    "mass_matrix",
    "point_from_swapped",
    "point_to_swapped",
    "rotation6",
    "stiffness_about",
    "to_beamdyn_frame",
    "to_engine",
    "to_swapped",
    "twist_from_kernel",
    "twist_to_kernel",
]
