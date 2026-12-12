"""Sections solved on a beam that is curved or twisted and tapered at once (P6a).

``SolidSectionAnalysis(initial_curvature=, taper_rates=)``: the taper's operator rates
(``_taper_rates``) carry the metric ``sqrt(g)`` of the curved beam and the twist's gradient
term, the drift and fibre tilt divide by ``sqrt(g)``, and the forces turn with the frame.

- A curved, tapered strip (nu = 0) against a plane-stress model of the whole arch: the slab
  energy to 3e-6, where adding the curvature's and the taper's changes separately misses
  by 25 times more.
- A tapered tube (a cone) with a pretwist is the same body as without it: the twisted and
  untwisted stiffnesses agree to the mesh's axisymmetry, isotropic and with fibres along
  the axis (whose tilt follows the cone).
- Rates that tend to zero give the tapered and the curved sections.
"""

import numpy as np
import pytest
import scipy.linalg as sl
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model import SolidSection
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis, _rate_map
from anisotropic_section_model.solid.structured import Patch, structured_mesh

from test_solid_taper_solved import _q8, _strip_rates

LENGTH, SLAB = 6.0, (1.5, 4.5)
UNIT = SolidMaterial.isotropic(1.0, 0.0, 1.0)


def _arch_slab_energy(h, R0, nx=64, nz=10):
    """Energy in ``SLAB`` of an arch of unit thickness: centreline a circle of radius ``R0``
    (arclength ``s``), depth ``h(s)`` along radial sections, clamped at ``s = 0`` with a unit
    parabolic shear along the tip section at ``s = LENGTH`` (plane stress, nu = 0, Q8)."""
    S, Et = np.linspace(0, LENGTH, 2 * nx + 1), np.linspace(-1, 1, 2 * nz + 1)
    idx = -np.ones((S.size, Et.size), int)
    xy, sz = [], []
    for i in range(S.size):
        for j in range(Et.size):
            if i % 2 == 0 or j % 2 == 0:
                idx[i, j] = len(xy)
                s, z = S[i], Et[j] * h(S[i]) / 2
                xy.append(((R0 + z) * np.sin(s / R0), (R0 + z) * np.cos(s / R0)))
                sz.append((s, z))
    xy, sz = np.array(xy), np.array(sz)
    els = [[idx[i, j], idx[i + 2, j], idx[i + 2, j + 2], idx[i, j + 2], idx[i + 1, j], idx[i + 2, j + 1],
            idx[i + 1, j + 2], idx[i, j + 1]] for i in range(0, 2 * nx, 2) for j in range(0, 2 * nz, 2)]
    g, gw = np.polynomial.legendre.leggauss(3)
    Dm = np.diag([1.0, 1.0, 0.5])

    def bmat(conn, a, b):
        _, dN = _q8(a, b)
        J = dN.T @ xy[conn]
        dx = dN @ np.linalg.inv(J).T
        B = np.zeros((3, 16))
        B[0, 0::2], B[1, 1::2], B[2, 0::2], B[2, 1::2] = dx[:, 0], dx[:, 1], dx[:, 1], dx[:, 0]
        return B, abs(np.linalg.det(J))

    rows, cols, vals = [], [], []
    for conn in els:
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        Ke = np.zeros((16, 16))
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj = bmat(conn, a, b)
                Ke += wa * wb * dj * B.T @ Dm @ B
        r, c = np.meshgrid(dofs, dofs, indexing="ij")
        rows += list(r.ravel())
        cols += list(c.ravel())
        vals += list(Ke.ravel())
    n = 2 * len(xy)
    K = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    f = np.zeros(n)
    hL, th = h(LENGTH), LENGTH / R0
    ez = np.array([np.sin(th), np.cos(th)])                  # along the tip section, outwards
    for j in range(0, 2 * nz, 2):
        conn = np.array([idx[2 * nx, j], idx[2 * nx, j + 1], idx[2 * nx, j + 2]])
        for a, wa in zip(g, gw):
            Nl = np.array([0.5 * a * (a - 1), 1 - a * a, 0.5 * a * (a + 1)])
            z = Nl @ sz[conn, 1]
            dz = np.array([a - 0.5, -2 * a, a + 0.5]) @ sz[conn, 1]
            for k in range(2):
                f[2 * conn + k] += wa * Nl * 1.5 / hL * (1 - (2 * z / hL) ** 2) * ez[k] * dz
    fixed = np.ravel([[2 * idx[0, j], 2 * idx[0, j] + 1] for j in range(Et.size)])
    free = np.setdiff1d(np.arange(n), fixed)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    U = 0.0
    for conn in els:
        if not SLAB[0] <= sz[conn, 0].mean() <= SLAB[1]:
            continue
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj = bmat(conn, a, b)
                e = B @ u[dofs]
                U += 0.5 * wa * wb * dj * e @ Dm @ e
    return U


def _beam_slab_energy(flexibility, Tk):
    """``1/2 int F^T S F ds`` over ``SLAB`` for a unit tip shear ``V_z``, ``F' = Tk F``."""
    gx, gw = np.polynomial.legendre.leggauss(16)
    x1, x2 = SLAB
    U = 0.0
    for t, w in zip(gx, gw):
        x = 0.5 * (x1 + x2) + 0.5 * (x2 - x1) * t
        F = sl.expm(Tk * (x - LENGTH)) @ np.array([0, 0, 0, 0, 1.0, 0])
        U += 0.5 * (x2 - x1) * w * 0.5 * F @ flexibility(x) @ F
    return U


def test_curved_tapered_strip_has_the_plane_stress_energy():
    R0, taper = 3.0, 0.25

    def h(x):
        return 1.0 - taper * x / LENGTH

    hp = -taper / LENGTH
    curvature = (0.0, 1.0 / R0, 0.0)                         # frame B: k_Y bends in the depth's plane

    def mesh(x):
        return SectionMesh.rectangle(1.0, h(x), 2, 12, UNIT)

    def solved(x, curved=True, tapered=True):
        m = mesh(x)
        return SolidSectionAnalysis(m, initial_curvature=curvature if curved else None,
                                    taper_rates=_strip_rates(m, hp, h(x)) if tapered else None)

    def separate(x):
        K = solved(x, tapered=False).stiffness + solved(x, curved=False).stiffness \
            - solved(x, False, False).stiffness
        return np.linalg.inv(K)

    Tk = _rate_map(solved(0.0)._rates)
    ref = _arch_slab_energy(h, R0)
    err = _beam_slab_energy(lambda x: solved(x).flexibility, Tk) / ref - 1
    assert abs(err) < 1e-5
    assert abs(_beam_slab_energy(separate, Tk) / ref - 1) > 10 * abs(err)
    assert abs(_beam_slab_energy(lambda x: solved(x, tapered=False).flexibility, Tk) / ref - 1) > 1e-4


def _annulus(a, b, mat, n_theta=24, n_r=3):
    patch = Patch(lambda u, v: ((a + v * (b - a)) * np.cos(-2 * np.pi * u), (a + v * (b - a)) * np.sin(-2 * np.pi * u)),
                  n_theta, n_r, lambda u, v: (1, 0.0))
    return structured_mesh([patch], {1: mat}, "Q8")


@pytest.mark.parametrize("material", [
    SolidMaterial.isotropic(1.0, 0.3),
    SolidMaterial(10.0, 1.0, 1.0, 0.4, 0.4, 0.4, 0.25, 0.25, 0.25),       # fibres along the axis
], ids=["isotropic", "axial fibres"])
def test_pretwist_of_a_cone_changes_nothing(material):
    """An axisymmetric body described in a twisting frame is the same body: the cone's stiffness
    with a pretwist is its stiffness without, although the taper changes it by 6 to 19 %."""
    mesh = _annulus(0.6, 1.0, material)
    rates = -0.05 * mesh.nodes                               # a cone: r' = -0.05 r
    tapered = SolidSectionAnalysis(mesh, taper_rates=rates).stiffness
    twisted = SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.0, 0.3), taper_rates=rates).stiffness
    straight = SolidSectionAnalysis(mesh).stiffness
    scale = np.sqrt(np.outer(np.diag(straight), np.diag(straight)))
    assert np.abs((tapered - straight) / scale).max() > 0.05
    assert np.abs((twisted - tapered) / scale).max() < 1e-6


def test_small_rates_tend_to_the_tapered_and_the_curved_sections():
    mesh = SectionMesh.rectangle(0.3, 0.1, 6, 4, SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4),
                                 theta=30.0)
    rates = np.column_stack([0.02 * mesh.nodes[:, 0], -0.05 * mesh.nodes[:, 1]])
    k = (0.4, -0.3, 0.5)
    tapered = SolidSectionAnalysis(mesh, taper_rates=rates).stiffness
    curved = SolidSectionAnalysis(mesh, initial_curvature=k).stiffness
    tiny_k = SolidSectionAnalysis(mesh, initial_curvature=tuple(1e-7 * v for v in k), taper_rates=rates).stiffness
    tiny_t = SolidSectionAnalysis(mesh, initial_curvature=k, taper_rates=1e-7 * rates).stiffness
    assert np.abs(tiny_k - tapered).max() < 1e-5 * np.abs(tapered).max()
    assert np.abs(tiny_t - curved).max() < 1e-5 * np.abs(curved).max()


def test_solid_section_and_contract_take_both():
    mesh = SectionMesh.rectangle(0.1, 0.04, 6, 3, SolidMaterial.isotropic(70e9, 0.3, 2700.0))
    rates = np.column_stack([0.02 * mesh.nodes[:, 0], -0.05 * mesh.nodes[:, 1]])
    an = SolidSectionAnalysis(mesh, initial_curvature=(0.0, 0.5, 0.2), taper_rates=rates)
    sec = SectionAnalysis.from_solid(an)
    assert sec.taper_solved and sec.initial_curvature == (0.0, 0.5, 0.2)
    b = SolidSection(mesh, initial_curvature=(0.0, 0.5, 0.2), node_rates=rates[:, ::-1])
    np.testing.assert_allclose(b.analysis.stiffness, an.stiffness, rtol=1e-12, atol=0)
