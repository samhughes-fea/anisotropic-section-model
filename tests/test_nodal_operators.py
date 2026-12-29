"""``solid.nodal_operators``: one section's energy on its own nodal unknowns (R3 section 3.6)."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from anisotropic_section_model.solid import (SectionLoad, SectionMesh, SolidMaterial, SolidSectionAnalysis, WallMesh,
                                             nodal_operators, solid_mode_basis)
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants
from laminate_constitutive_model import Ply

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
LENGTH = 0.7


def _block(theta=30.0):
    return SectionMesh.rectangle(0.3, 0.1, 4, 2, CARBON, theta=theta)


def _far_end(mesh):
    """The mesh at the other end of the member: sides shrink at different rates and the section shears."""
    y, z = mesh.nodes.T
    return dataclasses.replace(mesh, nodes=np.column_stack([0.8 * y + 0.1 * z + 0.02, 0.6 * z + 0.05 * y * z]))


def _tied():
    """Two blocks side by side, the second one's edge tied to the first one's."""
    a = SectionMesh.rectangle(0.2, 0.1, 2, 2, CARBON, theta=20.0)
    b, n = dataclasses.replace(a, nodes=a.nodes + [0.2, 0.0]), len(a.nodes)
    ties = {n + int(i): [(int(np.argmin(np.hypot(*(a.nodes - b.nodes[i]).T))), 1.0)]
            for i in np.flatnonzero(np.isclose(b.nodes[:, 0], b.nodes[:, 0].min()))}
    twice = {k: [*getattr(a, k), *getattr(a, k)] for k in ("kinds", "material_ids", "theta", "alpha")}
    return dataclasses.replace(a, nodes=np.vstack([a.nodes, b.nodes]), ties=ties, **twice,
                               elements=[*a.elements, *(np.asarray(e) + n for e in a.elements)])


def _energy(ops, dU, U):
    X = dU.T @ (ops.xs @ U)
    return dU.T @ (ops.xx @ dU) + X + X.T + U.T @ (ops.ss @ U)


@pytest.mark.parametrize("build", [_block, _tied])
def test_a_rigid_motion_of_a_tapered_member_strains_nothing(build):
    start = build()
    end = _far_end(start)
    ops = nodal_operators(SolidSectionAnalysis.between(start, end, LENGTH))
    P1, P2 = (nodal_operators(SolidSectionAnalysis(m)).rigid for m in (start, end))
    A, B = P1.copy(), P2.copy()                               # u = theta x (x, y, z), x from the middle
    for P, x in ((A, -LENGTH / 2), (B, LENGTH / 2)):
        P[:, 4], P[:, 5] = P[:, 4] - x * P[:, 2], P[:, 5] + x * P[:, 1]
    E = _energy(ops, (B - A) / LENGTH, (A + B) / 2)
    stretch = _energy(ops, ops.rigid[:, :1], 0.0 * ops.rigid[:, :1])[0, 0]
    assert np.abs(E).max() < 1e-12 * stretch
    # the same nodes without the taper's drift do strain
    plain = nodal_operators(SolidSectionAnalysis(SolidSectionAnalysis.between(start, end, LENGTH).mesh))
    assert np.abs(_energy(plain, (B - A) / LENGTH, (A + B) / 2)).max() > 1e-6 * stretch


@pytest.mark.parametrize("build", [_block, _tied])
def test_projected_on_a_mode_basis_they_give_its_matrices(build):
    an = SolidSectionAnalysis(build())
    mb, ops = solid_mode_basis(an, "spectral", 4), nodal_operators(an)
    Phi = an.node_map.restrict(mb.fields)
    assert np.allclose(ops.to_nodes @ Phi, mb.fields, atol=1e-12 * np.abs(mb.fields).max())
    K = np.block([[Phi.T @ (ops.xx @ Phi), Phi.T @ (ops.xs @ Phi)], [(ops.xs @ Phi).T @ Phi, Phi.T @ (ops.ss @ Phi)]])
    assert np.abs(K - mb.stiffness).max() < 1e-9 * np.abs(mb.stiffness).max()
    assert np.abs(Phi.T @ (ops.mass @ Phi) - mb.mass).max() < 1e-9 * np.abs(mb.mass).max()


@pytest.mark.parametrize("build", [_block, _tied])
def test_the_energy_of_a_tapered_station_is_never_negative(build):
    start = build()
    ops = nodal_operators(SolidSectionAnalysis.between(start, _far_end(start), LENGTH))
    xx, xs, ss = (np.asarray(A.todense()) for A in (ops.xx, ops.xs, ops.ss))
    K = np.block([[xx, xs], [xs.T, ss]])
    s = 1.0 / np.sqrt(np.diag(K))
    lam = np.linalg.eigvalsh(s[:, None] * K * s)
    assert lam[0] > -1e-13 * lam[-1]


@pytest.mark.parametrize("build", [_block, _tied])
def test_the_points_strains_and_stiffness_give_ss(build):
    start = build()
    end = _far_end(start)
    ends = [nodal_operators(SolidSectionAnalysis(m)) for m in (start, end)]
    for ops in (*ends, nodal_operators(SolidSectionAnalysis.between(start, end, LENGTH))):
        assert ops.strain.shape == (ops.stiffness.shape[0], ops.size)
        assert abs(ops.strain.T @ ops.stiffness @ ops.strain - ops.ss).max() < 1e-12 * abs(ops.ss).max()
    # on its own nodes a section's turn strains nothing; on the other end's nodes it does
    turn = ends[0].rigid[:, 3]
    size = np.abs(ends[0].strain).max() * np.abs(turn).max()
    assert np.abs(ends[0].strain @ turn).max() < 1e-12 * size
    assert np.abs(ends[1].strain @ turn).max() > 1e-3 * size
    # the shears' order: sections sliding along x by their own y
    slide = ends[0].to_nodes.T @ np.kron(start.nodes[:, 0], [1.0, 0.0, 0.0])
    if not start.ties:
        assert np.allclose((ends[0].strain @ slide).reshape(-1, 6), [0, 0, 0, 0, 0, 1])


def test_mass_load_and_sizes():
    mesh = _tied()
    an = SolidSectionAnalysis(mesh)
    ops = nodal_operators(an)
    assert ops.size == an.n_dof == 3 * (len(mesh.nodes) - len(mesh.ties))
    M = ops.rigid.T @ (ops.mass @ ops.rigid)
    assert np.allclose(np.diag(M)[:3], 1500.0 * 0.4 * 0.1)
    weight = ops.load(SectionLoad.gravity(mesh, (0.0, 0.0, -9.81)))
    assert np.allclose(ops.rigid[:, :3].T @ weight, [0.0, 0.0, -9.81 * 60.0], atol=1e-9)
    assert (ops.rigid.T @ weight)[3] == pytest.approx(-9.81 * 60.0 * 0.1)         # its centre is at y = 0.1
    with pytest.raises(ValueError, match="own mesh"):
        ops.load(SectionLoad.gravity(_block(), (0.0, 0.0, -9.81)))


def test_what_is_refused():
    with pytest.raises(NotImplementedError, match="initial_curvature"):
        nodal_operators(SolidSectionAnalysis(_block(), initial_curvature=(0.1, 0.0, 0.0)))
    ply = Ply(card_from_constants(E1=70e9, E2=70e9, G12=27e9, nu12=0.3, G13=27e9, G23=27e9, rho=2700.0), 2e-3, 0.0)
    strip = MidlineGeometry({1: (0.0, 0.0), 2: (0.2, 0.0)}, [MidlineWall(1, 1, 2, 1)])
    with pytest.raises(NotImplementedError, match="WallMesh"):
        nodal_operators(SolidSectionAnalysis(WallMesh.from_thin_walled(strip, {1: WallLaminate([ply])})))
