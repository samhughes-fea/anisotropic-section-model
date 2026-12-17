"""Section dynamics, part 1 (B1 of the parity plan, R17): prestress and spin softening.

- the geometric stiffness of the beam basis per unit section force holds R11's
  ``geometric_terms`` on the rigid in-plane motion (axial force, bending moments and the
  Wagner term on the twist, the shear-flow terms);
- ``ModeBasis.geometric`` is ``prestress_stiffness`` of the Saint-Venant stresses;
- a shaft spinning about its own axis: the in-plane centrifugal prestress and the spin
  softening together leave a rigid rotation about the spin axis free of energy (exact on
  the section, any material);
- a blade section spinning about an axis normal to it: the propeller moment on the twist is
  ``omega^2 (int rho y^2 - int rho z^2)`` (exact for a section whose stresses do not vary
  along the beam);
- the mass blocks sum to the mass, hold the rigid section's ``SectionAnalysis.mass_blocks``
  and give the rigid spin softening; the contract in frame B keeps every energy;
- curved, twisted and tapered sections: the same outputs, continuous at the straight limit.
"""

from __future__ import annotations

import dataclasses
import warnings

import numpy as np
import pytest

from anisotropic_section_model.section_analysis import SECTION_API_VERSION, SectionAnalysis, _D6, _T6
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.section_dynamics import (gyroscopic, mass_blocks, prestress_stiffness,
                                                              spin_softening)
from anisotropic_section_model.solid.section_loads import SectionLoad
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import Ply, PlyMaterial

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
CURVED = (0.5, -1.0, 0.8)


def _box(angle: float) -> SolidSectionAnalysis:
    E, nu = 70e9, 0.3
    G = E / (2.0 * (1.0 + nu))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        mat = PlyMaterial(E1=E, E2=0.1 * E if angle else E, G12=G, nu12=nu, G13=G, G23=G, rho=2700.0)
        lam = WallLaminate([Ply(mat, angle, 1e-3), Ply(mat, angle, 1e-3)])
    b, h = 0.3, 0.12
    pts = {1: (-b / 2, -h / 2), 2: (b / 2, -h / 2), 3: (b / 2, h / 2), 4: (-b / 2, h / 2)}
    walls = [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1), MidlineWall(3, 3, 4, 1), MidlineWall(4, 4, 1, 1)]
    return SolidSectionAnalysis(SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=6))


@pytest.fixture(scope="module", params=[0.0, 30.0], ids=["isotropic", "coupled"])
def box(request):
    return _box(request.param)


def _sv_stresses(an):
    sol = an._solution
    return np.array([p.C @ an._phi(p, sol["P0"], sol["W0"], sol["W1"]) for p in an._points])


def _loads(mesh, **kw):
    return {"spin_z": SectionLoad.centrifugal(mesh, 1.0, (0.0, 0.0, 1.0), **kw),
            "spin_x": SectionLoad.centrifugal(mesh, 1.0, (1.0, 0.0, 0.0), **kw)}


def test_contract_version():
    assert SECTION_API_VERSION == (3, 17)


def test_beam_basis_geometric_holds_the_rigid_second_order_terms(box):
    """``K_sigma`` per unit force on ``(v', w', theta_x')`` and ``theta_x`` against R11's
    ``[N, S_X, S_Y, W, V_X, V_Y, Q_r]`` (engine: ``S_y = int sigma y``, ``S_z = int sigma z``)."""
    mb = solid_mode_basis(box, "beam", geometric=True)
    n = mb.n
    H = box.geometric_terms
    v, w, t = 1, 2, 3
    for f in range(6):
        K = mb.geometric[f]
        scale = np.abs(H).max()
        assert np.isclose(K[v, v], H[0, f], atol=1e-9 * scale)
        assert np.isclose(K[w, w], H[0, f], atol=1e-9 * scale)
        assert np.isclose(K[t, t], H[3, f], atol=1e-9 * scale)          # Wagner
        assert np.isclose(K[v, t], -H[2, f], atol=1e-9 * scale)         # -int sigma z
        assert np.isclose(K[w, t], H[1, f], atol=1e-9 * scale)          # int sigma y
        assert np.isclose(K[w, n + t], H[4, f], atol=1e-9 * scale)      # int tau_xy
        assert np.isclose(K[v, n + t], -H[5, f], atol=1e-9 * scale)     # -int tau_xz
        assert np.isclose(K[t, n + t], H[6, f], atol=1e-9 * scale)      # Q_r


@pytest.mark.parametrize("kind,n_modes", [("beam", 0), ("solid_gbt", 2), ("spectral", 2)])
def test_geometric_is_the_prestress_stiffness_of_the_unit_force_states(box, kind, n_modes):
    mb = solid_mode_basis(box, kind, n_modes, geometric=True)
    assert mb.geometric.shape == (6, 2 * mb.n, 2 * mb.n)
    S = _sv_stresses(box)
    ref = prestress_stiffness(box, mb.fields, S)
    assert np.abs(mb.geometric - ref).max() <= 1e-12 * np.abs(ref).max()
    assert np.abs(mb.geometric - mb.geometric.transpose(0, 2, 1)).max() == 0.0
    F = np.array([1.0, -2.0, 0.5, 3.0, -1.0, 0.25])
    one = prestress_stiffness(box, mb.fields, S @ F)[0]
    assert np.abs(mb.prestress_stiffness(F) - one).max() <= 1e-10 * np.abs(one).max()


@pytest.mark.parametrize("kind,n_modes", [("beam", 0), ("spectral", 2)])
def test_a_shaft_spinning_about_its_axis_leaves_its_rotation_free(box, kind, n_modes):
    """Rotation about the spin axis is a symmetry: on ``q`` the centrifugal prestress and
    the spin softening cancel on it, ``(K_sigma + K_soft) [0; e_theta_x] = 0``."""
    mb = solid_mode_basis(box, kind, n_modes, prestress_loads=_loads(box.mesh))
    n = mb.n
    K = mb.load_geometric["spin_x"].copy()
    K[n:, n:] += mb.spin_softening(1.0, (1.0, 0.0, 0.0))
    e = np.zeros(2 * n)
    e[n + 3] = 1.0
    assert np.abs(K[n:] @ e).max() <= 1e-8 * np.abs(K).max()
    # a translation in the plane of the spin is softened by the whole mass (whirl)
    assert np.isclose(mb.spin_softening(2.0, (1.0, 0.0, 0.0))[1, 1], -4.0 * box.mass_properties["m"])


def test_propeller_moment_of_a_section_spinning_about_a_normal_axis():
    an = _box(0.0)
    mp = an.mass_properties
    mb = solid_mode_basis(an, "beam", prestress_loads=_loads(an.mesh))
    n = mb.n
    k = mb.load_geometric["spin_z"][n + 3, n + 3] + mb.spin_softening(1.0, (0.0, 0.0, 1.0))[3, 3]
    exact = mp["I_zz"] - mp["I_yy"]                       # int rho y^2 - int rho z^2
    assert np.isclose(k, exact, rtol=1e-7)


def test_mass_blocks_sum_to_the_mass_and_hold_the_rigid_section(box):
    mb = solid_mode_basis(box, "spectral", 2)
    J = mb.mass_blocks
    assert J.shape == (3, 3, mb.n, mb.n)
    assert np.abs(np.einsum("kkij->ij", J) - mb.mass).max() <= 1e-12 * np.abs(mb.mass).max()
    assert np.abs(J - J.transpose(1, 0, 3, 2)).max() <= 1e-12 * np.abs(J).max()
    sa = SectionAnalysis.from_solid(box)
    eng = dataclasses.replace(sa, frame="engine")
    rigid = np.einsum("ka,lb,ij,abjm,nm->klin", _D6[:3, :3].T, _D6[:3, :3].T, _D6.T, sa.mass_blocks(), _D6.T)
    assert np.abs(J[:, :, :6, :6] - rigid).max() <= 1e-10 * np.abs(rigid).max()
    assert np.abs(np.einsum("kkij->ij", sa.mass_blocks()) - sa.mass_matrix()).max() <= 1e-12 * np.abs(sa.mass_matrix()).max()
    del eng
    for axis in [(0.0, 0.0, 1.0), (0.3, -0.4, 0.8)]:
        Ks = spin_softening(J, 1.7, axis)
        assert np.all(np.linalg.eigvalsh(Ks) <= 1e-9 * np.abs(Ks).max())
        Gy = gyroscopic(J, 1.7, axis)
        assert np.abs(Gy + Gy.T).max() == 0.0
        assert np.abs(Ks[:6, :6] - spin_softening(rigid, 1.7, axis)).max() <= 1e-10 * np.abs(Ks).max()


def test_mass_blocks_from_the_full_mass(box):
    from anisotropic_section_model.solid.mode_basis import _Operators

    mb = solid_mode_basis(box, "beam")
    J = mass_blocks(_Operators(box).full["M"], mb.fields)
    assert np.abs(J - mb.mass_blocks).max() == 0.0


def test_section_contract_carries_the_dynamics_in_b(box):
    loads = _loads(box.mesh)
    sa = SectionAnalysis.from_solid(box, mode_basis="spectral", mode_basis_modes=2, mode_basis_geometric=True,
                                    prestress_loads=loads)
    eng = solid_mode_basis(box, "spectral", 2, geometric=True, prestress_loads=loads)
    mb = sa.mode_basis
    assert mb.frame == "B"
    n = mb.n
    Lq = np.eye(n)
    Lq[:6, :6] = _D6
    L2 = np.kron(np.eye(2), Lq)
    rng = np.random.default_rng(3)
    q_e = rng.standard_normal(2 * n)
    q_b = L2 @ q_e
    F_e = rng.standard_normal(6)
    F_b = _T6 @ F_e
    assert np.isclose(q_b @ mb.prestress_stiffness(F_b) @ q_b, q_e @ eng.prestress_stiffness(F_e) @ q_e, rtol=1e-10)
    assert np.isclose(q_b @ mb.load_geometric["spin_z"] @ q_b, q_e @ eng.load_geometric["spin_z"] @ q_e, rtol=1e-10)
    a_e = np.array([0.2, -0.5, 0.7])
    a_b = _D6[3:, 3:] @ a_e          # a spin axis maps as a rotation (B is the engine frame mirrored)
    for f in ("spin_softening", "gyroscopic"):
        X_b, X_e = getattr(mb, f)(3.0, a_b), getattr(eng, f)(3.0, a_e)
        assert np.isclose(q_b[n:] @ X_b @ q_b[:n], q_e[n:] @ X_e @ q_e[:n], rtol=1e-10)
    # the rigid block of the B basis is the B rigid section's
    assert np.abs(mb.mass_blocks[:, :, :6, :6] - sa.mass_blocks()).max() <= 1e-10 * np.abs(sa.mass_blocks()).max()
    with pytest.raises(ValueError):
        SectionAnalysis.from_solid(box, mode_basis_geometric=True)


@pytest.mark.parametrize("geometry", ["curved", "tapered", "curved_tapered"])
def test_curved_twisted_and_tapered_sections_are_continuous_at_the_straight_limit(geometry):
    block = SectionMesh.rectangle(0.3, 0.1, 6, 3, CARBON, theta=30.0)
    rates = np.column_stack([0.15 * block.nodes[:, 0], -0.3 * block.nodes[:, 1]])
    curv = geometry.startswith("curved")
    taper = geometry.endswith("tapered")

    def basis(scale):
        an = SolidSectionAnalysis(block, initial_curvature=tuple(scale * c for c in CURVED) if curv else None,
                                  taper_rates=scale * rates if taper else None)
        kw = dict(initial_curvature=an.initial_curvature if curv else None,
                  taper_rates=scale * rates if taper else None)
        return an, solid_mode_basis(an, "beam", geometric=True,
                                    prestress_loads={"spin": SectionLoad.centrifugal(block, 1.0, (0, 0, 1), **kw)})

    an0 = SolidSectionAnalysis(block)
    ref = solid_mode_basis(an0, "beam", geometric=True,
                           prestress_loads={"spin": SectionLoad.centrifugal(block, 1.0, (0, 0, 1))})
    _, near = basis(1e-7)
    _, far = basis(1.0)
    for X0, X1, X2, moves in [(ref.geometric, near.geometric, far.geometric, True),
                              (ref.load_geometric["spin"], near.load_geometric["spin"], far.load_geometric["spin"], True),
                              (ref.mass_blocks, near.mass_blocks, far.mass_blocks, curv)]:
        s = np.abs(X0).max()
        assert np.abs(X1 - X0).max() <= 1e-5 * s
        assert np.isfinite(X2).all()
        if moves:   # a tapered station keeps its mesh, so its mass
            assert np.abs(X2 - X0).max() > 1e-4 * s
    assert np.abs(far.geometric - far.geometric.transpose(0, 2, 1)).max() == 0.0
    if taper:
        assert far.mass_blocks_rate is not None
        assert np.abs(np.einsum("kkij->ij", far.mass_blocks_rate) - far.mass_rate).max() <= \
            1e-10 * np.abs(far.mass_rate).max()
    else:
        assert far.mass_blocks_rate is None
