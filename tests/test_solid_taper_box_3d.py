"""A thin closed box whose depth grows along the beam, solved as a 3D body (R9 sections 3.5, 3.6).

An aluminium box 0.3 x 0.1 with 10 mm walls, its depth growing as ``exp(0.5 x)`` so every
station has the same relative rate (``dz/dx = 0.5 z``, a depth slope of 0.05 at the middle),
3 m long, clamped at ``x = 0`` with a torque at the tip. An independent hex8 model of the
whole body (two elements through each wall, 0.025 m along) gives the strain energy of the
slab from 1.3 to 1.7 m, far from both end zones (the slowest decays over 0.33 m).

The taper raises the slab's torsional energy by 12 % over the prismatic stations': the box's
aspect ratio changes along the beam, so its torsional warping does too, and that axial
warping gradient carries energy. ASM's first-order solved taper has it within 1 % (0.5 %
after the hex mesh's own 0.3 % offset on the untapered box). The second order overshoots by
3 % here: on this box the taper is fast against the section's end zones (R9 section 6).
This is the check behind #283 (OpenSG's segment law has none of the 12 %).
"""

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh

RATE, LENGTH, MIDDLE, SLAB, NX = 0.5, 3.0, 1.5, (1.3, 1.7), 120
NU = 0.33
MATERIAL = SolidMaterial.isotropic(1.0, NU, 1.0)


def _box(n=2, depth=0.1, width=0.3, t=0.01) -> SectionMesh:
    e = t / n
    nw, nd = int(round((width - 2 * t) / e)), int(round((depth - 2 * t) / e))
    y0, z0 = -width / 2, -depth / 2
    patches = [rectangle_patch(y0, depth / 2 - t, width, t, nw + 2 * n, n, lambda u, v: (1, 0.0)),
               rectangle_patch(y0, z0, width, t, nw + 2 * n, n, lambda u, v: (1, 0.0)),
               rectangle_patch(y0, z0 + t, t, depth - 2 * t, n, nd, lambda u, v: (1, 0.0)),
               rectangle_patch(width / 2 - t, z0 + t, t, depth - 2 * t, n, nd, lambda u, v: (1, 0.0))]
    return structured_mesh(patches, {1: MATERIAL}, "Q4")


def _scale(x):
    return np.exp(RATE * (x - MIDDLE))


def _hex_slab_energy() -> float:
    """Strain energy in ``SLAB`` of the hex8 body under a unit tip torque."""
    base = _box()
    n2 = base.nodes.shape[0]
    xs = np.linspace(0.0, LENGTH, NX + 1)
    X = np.vstack([np.column_stack([np.full(n2, x), base.nodes[:, 0], base.nodes[:, 1] * _scale(x)]) for x in xs])
    quads = np.array([np.asarray(c) for c in base.elements])
    els = np.vstack([np.hstack([quads + i * n2, quads + (i + 1) * n2]) for i in range(NX)])
    lam, mu = NU / ((1 + NU) * (1 - 2 * NU)), 1.0 / (2 * (1 + NU))
    D = np.zeros((6, 6))
    D[:3, :3] = lam
    D[np.arange(3), np.arange(3)] += 2 * mu
    D[3:, 3:] = mu * np.eye(3)
    q4 = [(-1, -1), (1, -1), (1, 1), (-1, 1)]
    nat = np.array([(-1, *q) for q in q4] + [(1, *q) for q in q4], float)
    g = np.array([-1.0, 1.0]) / np.sqrt(3.0)
    XE = X[els]
    ne = len(els)
    Ke = np.zeros((ne, 24, 24))
    states = []
    for p in [(a, b, c) for a in g for b in g for c in g]:
        dn = 0.125 * np.array([nat[:, 0] * (1 + nat[:, 1] * p[1]) * (1 + nat[:, 2] * p[2]),
                               nat[:, 1] * (1 + nat[:, 0] * p[0]) * (1 + nat[:, 2] * p[2]),
                               nat[:, 2] * (1 + nat[:, 0] * p[0]) * (1 + nat[:, 1] * p[1])])
        J = np.einsum("an,enj->eaj", dn, XE)
        dx = np.linalg.solve(J, np.broadcast_to(dn, (ne, 3, 8)))
        B = np.zeros((ne, 6, 24))
        for k in range(3):
            B[:, k, k::3] = dx[:, k]
        B[:, 3, 1::3], B[:, 3, 2::3] = dx[:, 2], dx[:, 1]
        B[:, 4, 0::3], B[:, 4, 2::3] = dx[:, 2], dx[:, 0]
        B[:, 5, 0::3], B[:, 5, 1::3] = dx[:, 1], dx[:, 0]
        w = np.abs(np.linalg.det(J))
        Ke += np.einsum("e,eia,ij,ejb->eab", w, B, D, B)
        states.append((B, w))
    dofs = (3 * els[:, :, None] + np.arange(3)).reshape(ne, 24)
    n = 3 * len(X)
    K = sp.csr_matrix((Ke.ravel(), (np.repeat(dofs, 24, axis=1).ravel(), np.tile(dofs, (1, 24)).ravel())),
                      shape=(n, n))
    # unit torque at the tip, as shear linear in the radius over the end face's lumped areas
    area = np.zeros(n2)
    for q in base.quadrature_points():
        area[q.nodes] += q.weight * q.N * _scale(LENGTH)
    tip = NX * n2 + np.arange(n2)
    yz = X[tip, 1:]
    polar = np.sum(area * (yz ** 2).sum(axis=1))
    f = np.zeros(n)
    f[3 * tip + 1] = -yz[:, 1] * area / polar
    f[3 * tip + 2] = yz[:, 0] * area / polar
    free = np.arange(3 * n2, n)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    inside = (XE[:, :, 0].mean(axis=1) > SLAB[0]) & (XE[:, :, 0].mean(axis=1) < SLAB[1])
    ue = u[dofs[inside]]
    energy = 0.0
    for B, w in states:
        eps = np.einsum("eij,ej->ei", B[inside], ue)
        energy += 0.5 * np.sum(w[inside] * np.einsum("ei,ij,ej->e", eps, D, eps))
    return float(energy)


def _beam_slab_energy(order: int) -> float:
    """``1/2 int T^2 S_66(x) dx`` over ``SLAB`` for a unit torque, from the stations."""
    base = _box()
    gx, gw = np.polynomial.legendre.leggauss(6)
    half = 0.5 * (SLAB[1] - SLAB[0])
    energy = 0.0
    for t, w in zip(gx, gw):
        x = 0.5 * (SLAB[0] + SLAB[1]) + half * t
        m = SectionMesh(np.column_stack([base.nodes[:, 0], base.nodes[:, 1] * _scale(x)]), base.elements,
                        base.kinds, base.material_ids, base.theta, base.alpha, base.materials)
        V, A = np.zeros_like(m.nodes), np.zeros_like(m.nodes)
        V[:, 1], A[:, 1] = RATE * m.nodes[:, 1], RATE ** 2 * m.nodes[:, 1]
        if order == 0:
            an = SolidSectionAnalysis(m)
        elif order == 1:
            an = SolidSectionAnalysis(m, taper_rates=V)
        else:
            an = SolidSectionAnalysis(m, taper_rates=V, taper_order=2, taper_accelerations=A)
        energy += half * w * 0.5 * an.flexibility[5, 5]
    return energy


@pytest.mark.slow
def test_tapered_box_torsion_against_a_3d_body():
    ref = _hex_slab_energy()
    prismatic, first, second = (_beam_slab_energy(k) / ref - 1 for k in range(3))
    assert prismatic < -0.10                  # the taper adds 12 % to the torsional energy
    assert abs(first) < 0.012                 # 0.8 % (0.5 % after the hex mesh's own offset)
    assert abs(second) < 0.04                 # 3.4 %: the second order overshoots on this box
