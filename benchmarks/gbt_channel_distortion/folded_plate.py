"""How a clamped channel distorts under a torque, by folded-plate theory: the reference of ``tests/test_warping_lag.py``.

Walls are isotropic Kirchhoff plates that keep their length around the section and are free of the force across it, so the
membrane carries ``E t`` along the beam and ``G t`` in shear, and the bending is a plate's. Around the section the
displacement is cubic normal to a wall and linear along it, along the beam it is cubic: no mode is chosen.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

YOUNG, DEPTH, TORQUE = 70e9, 0.12, 20.0


def _hermite(z, l):
    """Values, slopes and curvatures of the four cubic shape functions at ``z`` in 0 to 1 of a length ``l``."""
    return np.array([[1 - 3 * z**2 + 2 * z**3, l * (z - 2 * z**2 + z**3), 3 * z**2 - 2 * z**3, l * (z**3 - z**2)],
                     [(6 * z**2 - 6 * z) / l, 1 - 4 * z + 3 * z**2, (6 * z - 6 * z**2) / l, 3 * z**2 - 2 * z],
                     [(12 * z - 6) / l**2, (6 * z - 4) / l, (6 - 12 * z) / l**2, (6 * z - 2) / l]])


def _section(xy, walls, t, nu):
    """``M[a, c]``: the energy between the ``a``-th and ``c``-th derivative along the beam of the section's freedoms, which are
    ``y, z``, the rotation and the displacement along the beam at each point. The stretch around the section is held by a penalty."""
    stretch, shear, plate = YOUNG * t, YOUNG * t / (2 + 2 * nu), YOUNG * t**3 / (12 * (1 - nu**2))
    law = np.diag([stretch, shear, 1e3 * stretch, plate, plate, 0.5 * plate * (1 - nu)])
    law[3, 4] = law[4, 3] = nu * plate
    M = np.zeros((3, 3, 4 * len(xy), 4 * len(xy)))
    for i, j in walls:
        l = np.linalg.norm(xy[j] - xy[i])
        along = (xy[j] - xy[i]) / l
        normal = np.array([-along[1], along[0]])
        at = np.r_[4 * i:4 * i + 4, 4 * j:4 * j + 4]
        for x, w in zip(*np.polynomial.legendre.leggauss(3)):
            z = 0.5 * (1 + x)
            n, dn = np.array([1 - z, z]), np.array([-1.0, 1.0]) / l
            w0, w1, w2 = (np.r_[h[0] * normal, h[1], 0.0, h[2] * normal, h[3], 0.0] for h in _hermite(z, l))
            S = np.zeros((3, 6, 8))
            S[1, 0], S[0, 1] = np.kron(n, [0, 0, 0, 1]), np.kron(dn, [0, 0, 0, 1])
            S[1, 1], S[0, 2] = np.kron(n, np.r_[along, 0, 0]), np.kron(dn, np.r_[along, 0, 0])
            S[2, 3], S[0, 4], S[1, 5] = -w0, -w2, -2 * w1
            M[:, :, at[:, None], at] += 0.5 * l * w * np.einsum("aki,kl,clj->acij", S, law, S)
    return M


def opening(t, flange, nu, length, warps, across=4, along=36, grade=1.15):
    """The turn of a flange's chord less the web's [rad] a quarter from the clamp. The tip keeps its shape; ``warps``: it may
    warp, else it is a rigid plate."""
    corners = np.array([(flange, -DEPTH / 2), (0.0, -DEPTH / 2), (0.0, DEPTH / 2), (flange, DEPTH / 2)])
    xy = np.vstack([corners[:1]] + [a + (b - a) * np.arange(1, across + 1)[:, None] / across for a, b in zip(corners, corners[1:])])
    M = _section(xy, [(i, i + 1) for i in range(len(xy) - 1)], t, nu)
    m = 4 * len(xy)
    h = grade ** np.arange(along // 2)
    h = np.r_[h, h[::-1]] * length / (2 * h.sum())
    x = np.r_[0.0, np.cumsum(h)]
    size = (along + 1) * 2 * m
    K = sp.csr_matrix((size, size))
    for e, le in enumerate(h):
        Ke = sum(0.5 * le * w * sum(np.kron(np.outer(H[a], H[c]), M[a, c]) for a in range(3) for c in range(3))
                 for s, w in zip(*np.polynomial.legendre.leggauss(4)) for H in [_hermite(0.5 * (1 + s), le)])
        P = sp.csr_matrix((np.ones(4 * m), (np.arange(4 * m), e * 2 * m + np.arange(4 * m))), shape=(4 * m, size))
        K = K + P.T @ sp.csr_matrix(Ke) @ P
    # the clamp frees only the stretch along the beam; the tip moves as a rigid section
    y, z, u = np.arange(0, m, 4), np.arange(1, m, 4), np.arange(3, m, 4)
    R = np.zeros((2 * m, 3))
    R[y, 0] = R[z, 1] = R[y + 2, 2] = 1.0
    R[y, 2], R[z, 2] = -xy[:, 1], xy[:, 0]
    if warps:
        free = np.eye(2 * m)[:, np.r_[u, m:2 * m]]
    else:
        plane = np.zeros((2 * m, 3))
        plane[u] = np.c_[np.ones(len(xy)), xy]
        plane[m + y, 1] = plane[m + z, 2] = -1.0
        free = np.hstack([plane, np.eye(2 * m)[:, m + u]])
    Z = sp.block_diag([np.eye(2 * m)[:, m + u], sp.eye((along - 1) * 2 * m), np.hstack([R, free])]).tocsc()
    f = np.zeros(Z.shape[1])
    f[len(u) + (along - 1) * 2 * m + 2] = TORQUE
    A = (Z.T @ K @ Z).tocsc()
    d = sp.diags(1 / np.sqrt(A.diagonal()))
    q = (Z @ (d @ spsolve(d @ A @ d, d @ f))).reshape(along + 1, 2, m)
    e = np.searchsorted(x, length / 4) - 1
    q = np.einsum("i,ij->j", _hermite((length / 4 - x[e]) / h[e], h[e])[0], np.vstack([q[e], q[e + 1]]))
    foot, head = 4 * across, 8 * across
    return (q[1] - q[foot + 1]) / flange + (q[head] - q[foot]) / DEPTH


if __name__ == "__main__":
    print("wall  flange  nu   length  rigid tip    tip that warps")
    for t, flange, nu in ((0.002, 0.10, 0.3), (0.004, 0.14, 0.3), (0.002, 0.10, 0.0), (0.004, 0.14, 0.0)):
        for length in (0.6, 1.2, 2.4):
            print(f"{t:.3f}  {flange:.2f}   {nu:.1f}  {length:.1f}    " + "    ".join(f"{opening(t, flange, nu, length, w):.4e}" for w in (False, True)), flush=True)
