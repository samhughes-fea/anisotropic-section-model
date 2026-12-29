# anisotropic_section_model/thin_walled/layer_warping.py
"""The torsional warping of the walls' layers: what shears a thin-walled section when its warping
deviates from the twist rate (theory: ``docs/r/R4_restrained_torsion.md`` section 3.1).

A wall's warping in a unit twist rate also varies through the wall, because its normals and the rigid
arms of its ends turn with the section. That part follows the twist rate, not the warping amplitude.
The rest, ``v``, is constant through each wall and continuous over the section::

    v = omega + A,      min over A of  int A_66 (A_s - arm + B_66 / A_66)^2 ds,

so ``v`` slopes along the walls as nearly as it can like the warping of their layers, at
``B_66 / A_66`` from the line, where a shear flow does not twist the wall.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import numpy.typing as npt

__all__ = ["layer_shears", "layer_shears_rate", "layer_warping"]

_Array = npt.NDArray[np.float64]
_TWIST = np.array([0.0, 0.0, 1.0])


def _normal_equations(an, laminate_id: Optional[int] = None, dlaw: Optional[_Array] = None):
    """``(blocks, rhs)`` of the least squares for ``A``; with ``dlaw`` their change with one laminate's law (rows and
    columns in the order of ``GaussPoint.K``)."""
    laminate_of = {w.wall_id: w.laminate_id for w in an.section.walls}
    blocks, rhs = [], np.zeros((an.n_dof, 3))
    for g in an._gauss_points:
        if dlaw is None:
            K = g.K
        elif laminate_of[g.wall_id] == laminate_id:
            K = dlaw
        else:
            continue
        B = g.B_local[1]
        arm = np.zeros(3) if g.arm_shear is None else g.arm_shear
        blocks.append((g.dofs, g.weight * K[1, 1] * np.outer(B, B)))
        rhs[g.dofs] += g.weight * np.outer(B, K[1, 1] * arm - K[1, 3] * _TWIST)
    if dlaw is None:
        for g in an._foot_points:                      # a buried end slips; it has no layer
            B = g.B_local[1]
            blocks.append((g.dofs, g.weight * g.K[1, 1] * np.outer(B, B)))
    return blocks, rhs


def layer_shears(an) -> _Array:
    """``A`` (n_dof, 3), the warping that takes the lines to their walls' layers per ``[gamma_xy, gamma_xz, phi]``."""
    from anisotropic_section_model.thin_walled.section_analysis import _scatter, _solve

    blocks, rhs = _normal_equations(an)
    A = np.zeros_like(rhs)
    if rhs.any():                                      # a constant shears no wall: one value is held
        A[1:] = _solve(_scatter(an.n_dof, blocks)[1:, 1:], rhs[1:])
    return A


def layer_shears_rate(an, laminate_id: int, dlaw: _Array) -> _Array:
    """``d layer_shears`` (n_dof, 3) for a change ``dlaw`` (4, 4) of one laminate's law."""
    from anisotropic_section_model.thin_walled.section_analysis import _scatter, _solve

    blocks, _ = _normal_equations(an)
    dblocks, drhs = _normal_equations(an, laminate_id, dlaw)
    drhs = drhs - _scatter(an.n_dof, dblocks) @ an._layer_shears
    dA = np.zeros_like(drhs)
    dA[1:] = _solve(_scatter(an.n_dof, blocks)[1:, 1:], drhs[1:])
    return dA


def layer_warping(an, omega: _Array, c: _Array, A: _Array) -> _Array:
    """``v`` (n_dof,) of the warping ``omega`` less extension and bending ``c`` (3,), whose fields are taken at the
    walls' layers as well."""
    plane = an._rigid_warping.copy()
    plane[:, 1:] -= A[:, :2]
    return omega + A[:, 2] - plane @ np.array([c[0], -c[2], c[1]])
