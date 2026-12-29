"""How far open sections with caps of angled plies twist, by folded-plate theory: the reference of D6 GB-029.

The walls are laminated Kirchhoff plates that are free of the force across them. The section keeps its shape, as in GBT without
distortional modes, but its warping is free: linear along each strip of a wall, cubic along the beam, with no field chosen.
"""

from __future__ import annotations

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = card_from_constants(140e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, 1600.0)
CHANNEL = {1: (0.1, -0.06), 2: (0.0, -0.06), 3: (0.0, 0.06), 4: (0.1, 0.06)}, [(1, 2, 1), (2, 3, 2), (3, 4, 1)]
I_BEAM = {1: (-0.05, -0.1), 2: (0.0, -0.1), 3: (0.05, -0.1), 4: (-0.05, 0.1), 5: (0.0, 0.1), 6: (0.05, 0.1)}, [
    (1, 2, 1), (2, 3, 1), (4, 5, 1), (5, 6, 1), (2, 5, 2)]


def _hermite(z, l):
    """Values, slopes and curvatures of the four cubic shape functions at ``z`` in 0 to 1 of a length ``l``."""
    return np.array([[1 - 3 * z**2 + 2 * z**3, l * (z - 2 * z**2 + z**3), 3 * z**2 - 2 * z**3, l * (z**3 - z**2)],
                     [(6 * z**2 - 6 * z) / l, 1 - 4 * z + 3 * z**2, (6 * z - 6 * z**2) / l, 3 * z**2 - 2 * z],
                     [(12 * z - 6) / l**2, (6 * z - 4) / l, (6 - 12 * z) / l**2, (6 * z - 2) / l]])


def section(shape, caps, web, n_sub=1):
    """A carbon section with 4 mm walls: laminate 1 on the caps, 2 on the web."""
    points, walls = shape
    laminates = {i: WallLaminate([make_ply(CARBON, 4e-3 / len(plies), a) for a in plies]) for i, plies in ((1, caps), (2, web))}
    return ThinWalledSectionAnalysis(MidlineGeometry(points, [MidlineWall(k, *w) for k, w in enumerate(walls, 1)]), laminates,
                                     hoop="restrained", n_sub=n_sub)


def plates(analysis, length, warps, across=8, along=40, grade=1.15):
    """Tip twist per unit torque. The clamp holds the warping; ``warps``: the tip may warp, else it is a rigid plate."""
    sec = analysis.section
    ids = list(sec.points)
    xy, strips = [np.array(sec.points[i], dtype=float) for i in ids], []
    for wall in sec.walls:
        a, b = ids.index(wall.start), ids.index(wall.end)
        inner = range(len(xy), len(xy) + across - 1)
        xy += [xy[a] + (xy[b] - xy[a]) * k / across for k in range(1, across)]
        chain = [a, *inner, b]
        strips += [(i, j, wall.laminate_id) for i, j in zip(chain, chain[1:])]
    xy = np.array(xy)
    m = 4 * len(xy)                                              # y, z, the rotation and the warping at each point
    M = np.zeros((3, 3, m, m))
    for i, j, lid in strips:
        abd, k = np.asarray(analysis.laminates[lid].ABD()), [0, 2, 3, 4, 5]
        law = abd[np.ix_(k, k)] - np.outer(abd[k, 1], abd[1, k]) / abd[1, 1]
        l = np.linalg.norm(xy[j] - xy[i])
        along_wall = (xy[j] - xy[i]) / l
        normal = np.array([-along_wall[1], along_wall[0]])
        at = np.r_[4 * i:4 * i + 4, 4 * j:4 * j + 4]
        for x, w in zip(*np.polynomial.legendre.leggauss(3)):
            z = 0.5 * (1 + x)
            n, dn = np.array([1 - z, z]), np.array([-1.0, 1.0]) / l
            w0, w1, w2 = (np.r_[h[0] * normal, h[1], 0.0, h[2] * normal, h[3], 0.0] for h in _hermite(z, l))
            S = np.zeros((3, 5, 8))
            S[1, 0], S[0, 1], S[1, 1] = np.kron(n, [0, 0, 0, 1]), np.kron(dn, [0, 0, 0, 1]), np.kron(n, np.r_[along_wall, 0, 0])
            S[2, 2], S[0, 3], S[1, 4] = -w0, -w2, -2 * w1
            M[:, :, at[:, None], at] += 0.5 * l * w * np.einsum("aki,kl,clj->acij", S, law, S)
    y, z, u = np.arange(0, m, 4), np.arange(1, m, 4), np.arange(3, m, 4)
    R, U = np.zeros((m, 3)), np.eye(m)[:, u]
    R[y, 0] = R[z, 1] = R[y + 2, 2] = 1.0
    R[y, 2], R[z, 2] = -xy[:, 1], xy[:, 0]
    T = np.hstack([R, U])                                        # a station moves as a rigid section and warps
    M, q, nu = np.einsum("ia,xyij,jb->xyab", T, M, T), 3 + len(u), len(u)
    h = grade ** np.arange(along // 2)
    h = np.r_[h, h[::-1]] * length / (2 * h.sum())
    K = sp.lil_matrix(((along + 1) * 2 * q,) * 2)
    for e, le in enumerate(h):
        s = slice(e * 2 * q, (e + 2) * 2 * q)
        K[s, s] = K[s, s] + sum(0.5 * le * w * sum(np.kron(np.outer(H[a], H[c]), M[a, c]) for a in range(3) for c in range(3))
                                for x, w in zip(*np.polynomial.legendre.leggauss(4)) for H in [_hermite(0.5 * (1 + x), le)])
    one = np.eye(2 * q)
    grow = one[:, q + 3:]                                        # at both ends the warping may grow along the beam
    if warps:
        free = one[:, 3:q + 3]
    else:
        free = np.zeros((2 * q, 3))
        free[3:q] = np.c_[np.ones(nu), xy]
        free[q, 1] = free[q + 1, 2] = -1.0
    Z = sp.block_diag([grow, sp.eye((along - 1) * 2 * q), np.hstack([one[:, :3], free, grow])]).tocsc()
    turn = nu + (along - 1) * 2 * q + 2
    f = np.zeros(Z.shape[1])
    f[turn] = 1.0
    A = (Z.T @ K.tocsc() @ Z).tocsc()
    d = sp.diags(1 / np.sqrt(A.diagonal()))
    return float((d @ spsolve((d @ A @ d).tocsc(), d @ f))[turn])


def beam(analysis, n_shear, length, warps, n=48):
    """The same twist by a beam with the GBT stiffness for ``n_shear`` shear-lag modes, integrated at mid-element."""
    K = SectionAnalysis.from_thin_walled(analysis, gbt=True, gbt_shear_modes=n_shear).gbt_stiffness
    p, h = (len(K) - 6) // 2, length / n
    A = np.zeros(((n + 1) * (6 + p),) * 2)
    B = np.zeros((6 + 2 * p, 2 * (6 + p)))
    for o, D in ((0, -1 / h), (6 + p, 1 / h)):
        B[:6, o:o + 6] = D * np.eye(6)
        B[0, o + 4], B[1, o + 3] = -0.5, 0.5                     # shear strains less the rotations
        B[6:6 + p, o + 6:o + 6 + p], B[6 + p:, o + 6:o + 6 + p] = D * np.eye(p), 0.5 * np.eye(p)
    for e in range(n):
        s = slice(e * (6 + p), (e + 2) * (6 + p))
        A[s, s] += h * B.T @ K @ B
    free = np.arange(6 + p, len(A) - (0 if warps else p))
    turn = n * (6 + p) + 5 - (6 + p)
    return float(np.linalg.inv(A[np.ix_(free, free)])[turn, turn])


if __name__ == "__main__":
    print("section  caps  web                     tip    length  plates      GBT over plates with 0, 2 and all shear-lag modes")
    web = [45.0, -45.0, 0.0, 0.0, -45.0, 45.0]
    for name, shape in (("channel", CHANNEL), ("I", I_BEAM)):
        for caps, side in (([30.0], web), ([30.0], [*web[:2], 0.01, *web[3:]]), ([30.0], [0.0]), ([0.0], [0.0])):
            an = section(shape, caps, side)
            every = CrossSectionModes(an).n_shear_modes
            for warps in (False, True):
                for length in (1.5, 4.0):
                    ref = plates(an, length, warps)
                    print(f"{name:8s} {caps[0]:3.0f}  {str([round(a, 2) for a in side]):34s} {'warps' if warps else 'held '} {length:4.1f}   {ref:.3e}  ",
                          *(f"{beam(an, k, length, warps) / ref:.3f}" for k in (0, 2, every)), flush=True)
