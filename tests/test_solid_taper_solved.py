"""Sections solved on a tapered beam (``SolidSectionAnalysis(taper_rates=)``, R9 section 3.5).

- Zero rates give the prismatic section bit for bit.
- A linearly tapered strip (nu = 0) against plane-stress elasticity: the strain energy of an
  interior slab of a tapered cantilever, from a Q8 finite-element model of the whole strip,
  against the beam energy ``1/2 int F^T S(x) F dx`` of the stations' flexibilities. The
  prismatic stations and the Resal modifier (``with_taper``) both miss it by about 1e-3.
- A layered strip (stiff faces on a softer core) against the same plane-stress model.
- A thin composite box of varying depth: its coupling first order in the taper and near the
  Resal closed form (R9.5).
- The contract field and the refusals.
"""

import sys
import os

import numpy as np
import pytest
import scipy.linalg as sl
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.solid.layup_sensitivity import LayupParameter, solid_section_derivative
from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh
from anisotropic_section_model.solid.taper import solid_section_taper
from anisotropic_section_model.thin_walled import WallLaminate
from anisotropic_section_model.thin_walled.laminate import Ply
from anisotropic_section_model.thin_walled.section_analysis import T_RATE

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import test_taper as tt  # noqa: E402

H0, LENGTH = 1.0, 6.0
SLAB = (1.5, 4.5)


def _strip_rates(mesh, hp, h):
    V = np.zeros_like(mesh.nodes)
    V[:, 1] = mesh.nodes[:, 1] * hp / h          # depth along z, scaling about z = 0
    return V


# ---------------------------------------------------------------- plane-stress reference
def _q8(xi, eta):
    nat = ((-1, -1), (1, -1), (1, 1), (-1, 1), (0, -1), (1, 0), (0, 1), (-1, 0))
    N, dN = np.zeros(8), np.zeros((8, 2))
    for i, (a, b) in enumerate(nat):
        if i < 4:
            N[i] = 0.25 * (1 + a * xi) * (1 + b * eta) * (a * xi + b * eta - 1)
            dN[i] = 0.25 * a * (1 + b * eta) * (2 * a * xi + b * eta), 0.25 * b * (1 + a * xi) * (a * xi + 2 * b * eta)
        elif a == 0:
            N[i] = 0.5 * (1 - xi * xi) * (1 + b * eta)
            dN[i] = -xi * (1 + b * eta), 0.5 * b * (1 - xi * xi)
        else:
            N[i] = 0.5 * (1 + a * xi) * (1 - eta * eta)
            dN[i] = 0.5 * a * (1 - eta * eta), -eta * (1 + a * xi)
    return N, dN


def _plane_stress_slab_energy(h, L, nx=48, nz=8, E=1.0, modulus=None):
    """Energy in ``SLAB`` of a strip of depth ``h(x)`` and unit thickness, clamped at ``x = 0``,
    with a unit parabolic shear load at ``x = L`` (nu = 0, plane stress, Q8). ``modulus(eta)``,
    if given, is E across the depth (eta from -1 to 1 at the element row's middle)."""
    X, Et = np.linspace(0, L, 2 * nx + 1), np.linspace(-1, 1, 2 * nz + 1)
    idx = -np.ones((X.size, Et.size), int)
    xy = []
    for i in range(X.size):
        for j in range(Et.size):
            if i % 2 == 0 or j % 2 == 0:
                idx[i, j] = len(xy)
                xy.append((X[i], Et[j] * h(X[i]) / 2))
    xy = np.array(xy)
    els = [[idx[i, j], idx[i + 2, j], idx[i + 2, j + 2], idx[i, j + 2], idx[i + 1, j], idx[i + 2, j + 1],
            idx[i + 1, j + 2], idx[i, j + 1]] for i in range(0, 2 * nx, 2) for j in range(0, 2 * nz, 2)]
    mods = [E if modulus is None else modulus(0.5 * (Et[j] + Et[j + 2]))
            for i in range(0, 2 * nx, 2) for j in range(0, 2 * nz, 2)]
    g, gw = np.polynomial.legendre.leggauss(3)

    def bmat(conn, a, b):
        _, dN = _q8(a, b)
        J = dN.T @ xy[conn]
        dx = dN @ np.linalg.inv(J).T
        B = np.zeros((3, 16))
        B[0, 0::2], B[1, 1::2], B[2, 0::2], B[2, 1::2] = dx[:, 0], dx[:, 1], dx[:, 1], dx[:, 0]
        return B, np.linalg.det(J)

    rows, cols, vals = [], [], []
    for conn, Ee in zip(els, mods):
        Dm = np.diag([Ee, Ee, Ee / 2])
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
    hL = h(L)
    for j in range(0, 2 * nz, 2):
        conn = np.array([idx[2 * nx, j], idx[2 * nx, j + 1], idx[2 * nx, j + 2]])
        for a, wa in zip(g, gw):
            Nl = np.array([0.5 * a * (a - 1), 1 - a * a, 0.5 * a * (a + 1)])
            z = Nl @ xy[conn, 1]
            dz = np.array([a - 0.5, -2 * a, a + 0.5]) @ xy[conn, 1]
            f[2 * conn + 1] += wa * Nl * 1.5 / hL * (1 - (2 * z / hL) ** 2) * dz
    fixed = np.ravel([[2 * idx[0, j], 2 * idx[0, j] + 1] for j in range(Et.size)])
    free = np.setdiff1d(np.arange(n), fixed)
    u = np.zeros(n)
    u[free] = spla.spsolve(K[free][:, free].tocsc(), f[free])
    U = 0.0
    for conn, Ee in zip(els, mods):
        if not SLAB[0] <= xy[conn, 0].mean() <= SLAB[1]:
            continue
        Dm = np.diag([Ee, Ee, Ee / 2])
        dofs = np.ravel([[2 * c, 2 * c + 1] for c in conn])
        for a, wa in zip(g, gw):
            for b, wb in zip(g, gw):
                B, dj = bmat(conn, a, b)
                e = B @ u[dofs]
                U += 0.5 * wa * wb * dj * e @ Dm @ e
    return U


def _beam_slab_energy(flexibility):
    """``1/2 int F^T S F dx`` over ``SLAB`` for a unit tip shear ``V_z`` at ``x = LENGTH``."""
    gx, gw = np.polynomial.legendre.leggauss(12)
    x1, x2 = SLAB
    U = 0.0
    for t, w in zip(gx, gw):
        x = 0.5 * (x1 + x2) + 0.5 * (x2 - x1) * t
        F = sl.expm(T_RATE * (x - LENGTH)) @ np.array([0, 0, 0, 0, 1.0, 0])
        U += 0.5 * (x2 - x1) * w * 0.5 * F @ flexibility(x) @ F
    return U


@pytest.mark.parametrize("taper", [0.125, 0.25])
def test_tapered_strip_has_the_plane_stress_energy(taper):
    mat = SolidMaterial.isotropic(1.0, 0.0, 1.0)

    def h(x):
        return H0 * (1 - taper * x / LENGTH)

    hp = -taper * H0 / LENGTH

    def mesh(x):
        return SectionMesh.rectangle(1.0, h(x), 2, 12, mat)

    def solved(x):
        m = mesh(x)
        return SolidSectionAnalysis(m, taper_rates=_strip_rates(m, hp, h(x))).flexibility

    def prismatic(x):
        return SolidSectionAnalysis(mesh(x)).flexibility

    def resal(x):
        K = SolidSectionAnalysis(mesh(x)).stiffness + solid_section_taper(mesh(x - 1e-3), mesh(x + 1e-3),
                                                                           2e-3)._engine_matrix()
        return np.linalg.inv(K)

    ref = _plane_stress_slab_energy(h, LENGTH)
    assert _beam_slab_energy(solved) == pytest.approx(ref, rel=3e-6)
    # what the taper changes, and what the two older models make of it
    assert abs(_beam_slab_energy(prismatic) / ref - 1) > 1e-3
    assert abs(_beam_slab_energy(resal) / ref - 1) > 1e-3


@pytest.mark.parametrize("core", [0.5, 0.1])
def test_tapered_layered_strip_has_the_plane_stress_energy(core):
    """SM-002 (#150): stiff faces (a fifth of the depth each here, one element row of the
    reference) on a softer core. The tapered solve was never called, so the stations missed
    4 to 6 % of the change the taper makes (core 0.5: -7e-5 of the energy, against 2e-6 now)."""
    taper, face = 0.125, 0.2
    mats = {1: SolidMaterial.isotropic(1.0, 0.0, 1.0), 2: SolidMaterial.isotropic(core, 0.0, 1.0)}

    def h(x):
        return H0 * (1 - taper * x / LENGTH)

    hp = -taper * H0 / LENGTH

    def mesh(x):
        f = face * h(x)
        return structured_mesh([rectangle_patch(-0.5, -h(x) / 2, 1, f, 2, 2, lambda u, v: (1, 0.0)),
                                rectangle_patch(-0.5, -h(x) / 2 + f, 1, h(x) - 2 * f, 2, 6, lambda u, v: (2, 0.0)),
                                rectangle_patch(-0.5, h(x) / 2 - f, 1, f, 2, 2, lambda u, v: (1, 0.0))], mats, "Q8")

    def solved(x):
        m = mesh(x)
        return SolidSectionAnalysis(m, taper_rates=_strip_rates(m, hp, h(x))).flexibility

    def prismatic(x):
        return SolidSectionAnalysis(mesh(x)).flexibility

    ref = _plane_stress_slab_energy(h, LENGTH, nz=5, modulus=lambda eta: 1.0 if abs(eta) > 1 - 2 * face else core)
    change = _beam_slab_energy(prismatic) / ref - 1
    assert abs(change) > 1e-3
    assert abs(_beam_slab_energy(solved) / ref - 1) < 1e-3 * abs(change)

def test_prismatic_strip_energy_is_the_beam_energy():
    """The plane-stress reference itself: a prismatic strip's slab energy is ``M^2/2EI + V^2/2kGA``."""
    ref = _plane_stress_slab_energy(lambda x: H0, LENGTH)
    bending = 12.0 * ((LENGTH - SLAB[0]) ** 3 - (LENGTH - SLAB[1]) ** 3) / 3.0 / 2.0
    shear = (SLAB[1] - SLAB[0]) / (2 * (5 / 6) * 0.5)
    assert ref == pytest.approx(bending + shear, rel=2e-6)


def test_thin_box_coupling_is_first_order_and_near_resal():
    """A thin composite box of varying depth: the solved coupling is linear in the taper (the
    same share of Resal's at two depth rates) and near Resal's closed form (R9.5). Its caps
    couple extension and shear, which Resal's fibre model leaves out (R9 A2), so the two part
    by about 7 % here (example 42 has the other boxes)."""
    lams = {k: WallLaminate([Ply(p.material, p.angle_deg, 0.25 * p.thickness) for p in v.plies])
            for k, v in tt._lams().items()}
    x, dx = 0.8, 1e-3
    ratios = []
    for h1 in (0.119, 0.1199):
        def depth(s):
            return tt.H0 + (h1 - tt.H0) * s / tt.LENGTH

        a = SectionMesh.from_thin_walled(tt._box(depth(x - dx / 2)), lams, elements_along=6)
        b = SectionMesh.from_thin_walled(tt._box(depth(x + dx / 2)), lams, elements_along=6)
        an = SolidSectionAnalysis.between(a, b, dx)
        K = an.stiffness
        np.testing.assert_allclose(K, K.T, rtol=0, atol=1e-12 * np.abs(K).max())
        K0 = SolidSectionAnalysis(an.mesh).stiffness
        ratios.append((K[1, 4] - K0[1, 4]) / solid_section_taper(a, b, dx).coupling[1, 1])
    assert ratios[0] == pytest.approx(ratios[1], rel=2e-3)
    assert 1.0 < ratios[1] < 1.25


def test_zero_rates_are_the_prismatic_section_bit_for_bit():
    mesh = SectionMesh.rectangle(0.1, 0.02, 6, 2, SolidMaterial.isotropic(70e9, 0.3, 2700.0))
    a0 = SolidSectionAnalysis(mesh)
    a = SolidSectionAnalysis(mesh, taper_rates=np.zeros_like(mesh.nodes))
    assert a.taper_rates is None
    np.testing.assert_array_equal(a.stiffness, a0.stiffness)


def test_between_is_the_mean_mesh_with_its_rates():
    mat = SolidMaterial.isotropic(70e9, 0.3, 2700.0)
    a, b = SectionMesh.rectangle(0.1, 0.05, 4, 4, mat), SectionMesh.rectangle(0.1, 0.04, 4, 4, mat)
    an = SolidSectionAnalysis.between(a, b, 0.5)
    np.testing.assert_allclose(an.mesh.nodes, 0.5 * (a.nodes + b.nodes))
    np.testing.assert_allclose(an.taper_rates, (b.nodes - a.nodes) / 0.5)
    with pytest.raises(ValueError, match="distance"):
        SolidSectionAnalysis.between(a, b, 0.0)


def test_contract_field_and_refusals():
    mat = SolidMaterial.isotropic(70e9, 0.3, 2700.0)
    a, b = SectionMesh.rectangle(0.1, 0.05, 4, 4, mat), SectionMesh.rectangle(0.1, 0.04, 4, 4, mat)
    an = SolidSectionAnalysis.between(a, b, 0.5)
    sec = SectionAnalysis.from_solid(an)
    assert sec.taper_solved
    assert not SectionAnalysis.from_solid(SolidSectionAnalysis(an.mesh)).taper_solved
    # the Benscoter block carries the tapered 6 x 6, as with_taper does
    np.testing.assert_array_equal(an.benscoter_stiffness[:6, :6], an.stiffness)
    with pytest.raises(ValueError, match="twice"):
        sec.with_taper(solid_section_taper(a, b, 0.5))
    with pytest.raises(NotImplementedError, match="GBT"):
        SectionAnalysis.from_solid(an, gbt_modes=2)
    with pytest.raises(NotImplementedError, match="taper_rates"):
        solid_section_derivative(an, LayupParameter(1, 0, "angle"))
    with pytest.raises(NotImplementedError, match="initial_curvature and taper_rates"):
        SolidSectionAnalysis(a, initial_curvature=(0.1, 0, 0), taper_rates=np.ones_like(a.nodes))
    with pytest.raises(ValueError, match="n_nodes"):
        SolidSectionAnalysis(a, taper_rates=np.ones((3, 2)))


def test_solid_section_takes_node_rates_in_b():
    """``SolidSection(node_rates=)`` takes ``(dX/dZ, dY/dZ)`` per node in B, the mesh's
    ``(z, y)``; the deprecated ``taper_rates`` in the mesh's axes gives the same section."""
    from anisotropic_section_model.solid_section import SolidSection

    mat = SolidMaterial.isotropic(70e9, 0.3, 2700.0)
    mesh = SectionMesh.rectangle(0.1, 0.04, 6, 3, mat)
    rates = np.column_stack([0.02 * mesh.nodes[:, 0], -0.05 * mesh.nodes[:, 1]])   # mesh axes (y, z)
    ref = SolidSectionAnalysis(mesh, taper_rates=rates)
    b = SolidSection(mesh, node_rates=rates[:, ::-1])                               # B: (X, Y) = (z, y)
    np.testing.assert_array_equal(b.analysis.taper_rates, rates)
    np.testing.assert_array_equal(b.analysis.stiffness, ref.stiffness)
    with pytest.warns(DeprecationWarning, match="node_rates"):
        old = SolidSection(mesh, taper_rates=rates)
    np.testing.assert_array_equal(old.analysis.stiffness, ref.stiffness)
    with pytest.raises(ValueError, match="not both"):
        SolidSection(mesh, taper_rates=rates, node_rates=rates)
