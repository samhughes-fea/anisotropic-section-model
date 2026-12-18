"""Sections whose material changes along the beam (B2c of the parity plan, R18 section 3.8).

A gradual layup change (ply angles steered along the span, ``angle_rates``) or a material
that grades along it (``stiffness_rates``, ``loss_stiffness_rates``) is a rate ``dC/dx`` of
each point's stiffness, which the first-order tapered operator carries beside the node
velocities (R13 section 6d):

- zero rates are the prismatic section, and bad rates are refused;
- every rate (stiffness, spectrum, mode basis, GBT) is the change along the beam of the
  station moved by its rates (``SolidSectionAnalysis._moved``), with the fields held;
- a strip whose bottom face stiffens along the span has the plane-stress energy;
- a uniformly heated graded section stays stress free, and one loss factor on a steered or
  graded section gives ``damping = eta * stiffness``;
- a block whose plies turn along the beam matches the body solved along the span (slow).
"""

from __future__ import annotations

import dataclasses
import os
import sys

import numpy as np
import pytest
from laminate_constitutive_model import DampingProperties, HygrothermalState

from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.cross_section_modes import SolidCrossSectionModes
from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.structured import rectangle_patch, structured_mesh

sys.path.insert(0, os.path.dirname(__file__))
import test_solid_taper_solved as strip  # noqa: E402

CARBON = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)
ALU = SolidMaterial.isotropic(70e9, 0.3, rho=2700.0, alpha=23e-6)
STEER = 10.0                                                  # deg/m


def _layup(mesh):
    """Top half +30, bottom half -30 degrees, steered at +STEER and -STEER/2 deg/m."""
    top = np.array([mesh.nodes[c][:, 1].mean() > 0 for c in mesh.elements])
    return (dataclasses.replace(mesh, theta=list(np.where(top, 30.0, -30.0))),
            np.where(top, STEER, -0.5 * STEER), top)


@pytest.fixture(scope="module")
def steered():
    mesh, rates, _ = _layup(SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON))
    return mesh, rates


@pytest.fixture(scope="module")
def graded():
    """The block's top half stiffens along x (``C_xx`` by a fifth per metre). Scaling a
    region's whole stiffness would leave every lambda of this symmetric block still at first
    order (a uniform scale leaves lambda alone, and each mode's energy is shared evenly)."""
    mesh, _, top = _layup(SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON))
    S = np.zeros((len(top), 6, 6))
    for e in np.flatnonzero(top):
        S[e, 0, 0] = 0.2 * mesh.element_stiffness(e)[0, 0]
    return mesh, S


def _cases(steered, graded):
    (m1, a), (m2, S) = steered, graded
    return {"steered": SolidSectionAnalysis(m1, angle_rates=a), "graded": SolidSectionAnalysis(m2, stiffness_rates=S)}


# -- inputs -----------------------------------------------------------------------------

def test_zero_rates_are_the_prismatic_section(steered):
    mesh, a = steered
    prismatic = SolidSectionAnalysis(mesh)
    for an in (SolidSectionAnalysis(mesh, angle_rates=0 * a),
               SolidSectionAnalysis(mesh, stiffness_rates=np.zeros((len(a), 6, 6)))):
        assert not an.has_material_rates and an.taper_rates is None
        np.testing.assert_array_equal(an.stiffness, prismatic.stiffness)


def test_bad_rates_are_refused(steered):
    mesh, a = steered
    n = len(a)
    with pytest.raises(ValueError):
        SolidSectionAnalysis(mesh, angle_rates=np.ones(n + 1))
    with pytest.raises(ValueError):
        SolidSectionAnalysis(mesh, stiffness_rates=np.ones((n, 6, 5)))
    skew = np.zeros((n, 6, 6))
    skew[:, 0, 1] = 1.0
    with pytest.raises(ValueError, match="symmetric"):
        SolidSectionAnalysis(mesh, stiffness_rates=skew)
    with pytest.raises(NotImplementedError):
        SolidSectionAnalysis(mesh, angle_rates=a, taper_order=2)


def test_material_rates_alone_solve_the_tapered_operator(steered):
    mesh, a = steered
    an = SolidSectionAnalysis(mesh, angle_rates=a)
    assert an.has_material_rates and an.taper_rates is not None and not np.any(an.taper_rates)
    assert an.angle_rates.shape == (len(a), 2) and not np.any(an.angle_rates[:, 1])
    assert np.abs(an.stiffness - SolidSectionAnalysis(mesh).stiffness).max() > 1e-6 * np.abs(an.stiffness).max()


def test_layup_derivatives_are_refused(steered):
    from anisotropic_section_model.solid.operator_derivative import point_rates

    mesh, a = steered
    with pytest.raises(NotImplementedError, match="R18 section 3.8"):
        point_rates(SolidSectionAnalysis(mesh, angle_rates=a), {}, None)


# -- rates are the change along the beam -----------------------------------------------------

@pytest.mark.parametrize("case", ["steered", "graded"])
def test_the_spectrum_rates_are_the_moved_stations(steered, graded, case):
    an = _cases(steered, graded)[case]
    spec = SectionSpectrum(an, n_modes=4)
    h = an._rate_step(1e-4)
    plus, minus = (SectionSpectrum(an._moved(d), n_modes=4).eigenvalues for d in (h, -h))
    for m in spec.modes:
        fd = (plus[np.argmin(abs(plus - m.lam))] - minus[np.argmin(abs(minus - m.lam))]) / (2 * h)
        assert abs(m.lam_rate - fd) <= 1e-5 * abs(fd), (m.lam, m.lam_rate, fd)


def _matrices(analysis, Phi):
    o = _Operators(analysis).full
    A, B, C = (Phi.T @ o[k] @ Phi for k in ("xx", "xs", "ss"))
    K = np.block([[A, B], [B.T, C]])
    return 0.5 * (K + K.T)


@pytest.mark.parametrize("case", ["steered", "graded"])
def test_the_mode_basis_rate_is_the_moved_stations(steered, graded, case):
    an = _cases(steered, graded)[case]
    mb = solid_mode_basis(an)
    h = an._rate_step()
    Kp, Km = (_matrices(an._moved(d), mb.fields) for d in (h, -h))
    assert np.abs((Kp - Km) / (2 * h) - mb.stiffness_rate).max() < 1e-5 * np.abs(mb.stiffness_rate).max()
    assert np.abs(mb.mass_rate).max() == 0.0 or np.abs(mb.mass_rate).max() < 1e-12 * np.abs(mb.mass).max()


@pytest.mark.parametrize("case", ["steered", "graded"])
def test_the_gbt_rate_is_the_moved_stations(steered, graded, case):
    an = _cases(steered, graded)[case]
    modes = SolidCrossSectionModes(an)
    Kx = modes.stiffness_rate(3)
    assert np.allclose(Kx, Kx.T)
    h = an._rate_step()
    moved = []
    for d in (h, -h):
        m = SolidCrossSectionModes(an._moved(d))
        m._station = modes._station                         # the same fields, carried by the points
        moved.append(m.stiffness(3))
    assert np.abs((moved[0] - moved[1]) / (2 * h) - Kx).max() < 1e-5 * np.abs(Kx).max()


# -- physics ------------------------------------------------------------------------------

@pytest.mark.parametrize("g", [0.5, 0.25])
def test_a_graded_face_has_the_plane_stress_energy(g):
    """Faces a fifth of the depth on a core of a tenth their modulus; the bottom face
    stiffens to ``1 + g`` times along the strip. Prismatic stations miss ~1e-4 of the energy."""
    face, core, H0, L = 0.2, 0.1, strip.H0, strip.LENGTH

    def mesh_at(x):
        mats = {1: SolidMaterial.isotropic(1.0, 0.0, 1.0), 2: SolidMaterial.isotropic(core, 0.0, 1.0),
                3: SolidMaterial.isotropic(1.0 + g * x / L, 0.0, 1.0)}
        return structured_mesh([rectangle_patch(-0.5, -H0 / 2, 1, face, 2, 2, lambda u, v: (3, 0.0)),
                                rectangle_patch(-0.5, -H0 / 2 + face, 1, H0 - 2 * face, 2, 6, lambda u, v: (2, 0.0)),
                                rectangle_patch(-0.5, H0 / 2 - face, 1, face, 2, 2, lambda u, v: (1, 0.0))],
                               mats, "Q8")

    C1 = SolidMaterial.isotropic(1.0, 0.0, 1.0).stiffness()

    def solved(x):
        m = mesh_at(x)
        S = np.array([(g / L) * C1 if m.material_ids[e] == 3 else np.zeros((6, 6)) for e in range(len(m.elements))])
        return SolidSectionAnalysis(m, stiffness_rates=S).flexibility

    def prismatic(x):
        return SolidSectionAnalysis(mesh_at(x)).flexibility

    def modulus(x, eta):
        return 1.0 + g * x / L if eta < -1 + 2 * face else (1.0 if eta > 1 - 2 * face else core)

    ref = strip._plane_stress_slab_energy(lambda x: H0, L, nz=5, graded=modulus)
    assert strip._beam_slab_energy(solved) == pytest.approx(ref, rel=3e-6)
    assert abs(strip._beam_slab_energy(prismatic) / ref - 1) > 5e-5


def test_uniform_heating_of_a_graded_section_is_stress_free_to_second_order():
    """Free expansion is the exact body solution whatever the stiffness does along the beam;
    the first-order section leaves stresses of second order in the grading."""
    mesh = SectionMesh.rectangle(0.04, 0.02, 8, 4, ALU)
    top = np.array([mesh.nodes[c][:, 1].mean() > 0 for c in mesh.elements])
    left = []
    for a in (0.3, 0.15):
        S = np.array([a * mesh.element_stiffness(e) if top[e] else np.zeros((6, 6)) for e in range(len(top))])
        an = SolidSectionAnalysis(mesh, stiffness_rates=S)
        r = an.hygrothermal(HygrothermalState(delta_temperature=100.0))
        assert r.free_strains[0] == pytest.approx(23e-6 * 100.0, rel=1e-6)
        s = np.array([q.stress for q in an.point_stresses(np.zeros(6), hygrothermal=r)])
        left.append(np.abs(s).max() / (70e9 * 23e-6 * 100.0))
    assert left[0] < 1e-4
    assert left[0] / left[1] == pytest.approx(4.0, rel=0.1)


def test_one_loss_factor_gives_stiffness_proportional_damping(steered, graded):
    eta = 0.02
    damped = dataclasses.replace(CARBON, damping=DampingProperties.uniform(eta))
    (m1, a), (m2, S) = steered, graded
    m1 = dataclasses.replace(m1, materials={k: damped for k in m1.materials})
    m2 = dataclasses.replace(m2, materials={k: damped for k in m2.materials})
    for an in (SolidSectionAnalysis(m1, angle_rates=a),
               SolidSectionAnalysis(m2, stiffness_rates=S, loss_stiffness_rates=eta * S)):
        K = an.stiffness
        assert np.abs(an.damping_matrix - eta * K).max() < 1e-9 * eta * np.abs(K).max()


# -- the steered block against the body solved along the span ---------------------------------------

def _steered_body(mesh_at, length, n_el, F_L):
    """Kantorovich body: the station's own fields at each node along the span, linear in x,
    clamped at ``x = 0`` and loaded by the Saint-Venant traction of ``F_L`` at ``x = length``."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla

    from anisotropic_section_model.solid.jump import _Side

    xs = np.linspace(0.0, length, n_el + 1)
    ops = []
    for x in xs:
        side = _Side(SolidSectionAnalysis(mesh_at(x)), 1)
        T = side.analysis.T
        ops.append((T.T @ side.E @ T, T.T @ side.Cx @ T, T.T @ side.M @ T))
    n = ops[0][0].shape[0]
    grid = [[None] * (n_el + 1) for _ in range(n_el + 1)]
    gq = 0.5 / np.sqrt(3.0)
    for e in range(n_el):
        h = xs[e + 1] - xs[e]
        for s in (0.5 - gq, 0.5 + gq):
            E, C, M = ((1 - s) * p + s * q for p, q in zip(ops[e], ops[e + 1]))
            N, dN = (1 - s, s), (-1 / h, 1 / h)
            for i in range(2):
                for j in range(2):
                    k = 0.5 * h * (N[i] * N[j] * E + N[i] * dN[j] * C + dN[i] * N[j] * C.T + dN[i] * dN[j] * M)
                    grid[e + i][e + j] = k if grid[e + i][e + j] is None else grid[e + i][e + j] + k
    end = _Side(SolidSectionAnalysis(mesh_at(length)), -1)
    rhs = np.zeros((n_el + 1) * n)
    rhs[n_el * n:] = end.analysis.T.T @ end.saint_venant(F_L)[1]
    K = sp.bmat(grid, format="csr")
    free = np.arange(n, (n_el + 1) * n)
    U = np.zeros((n_el + 1) * n)
    U[free] = spla.spsolve(K[free][:, free].tocsc(), rhs[free])
    return xs, U.reshape(n_el + 1, n)


@pytest.mark.slow
def test_a_steered_block_matches_the_body():
    """Mid-span stresses of a 2 m block whose plies turn at 10 and -5 deg/m, under end loads:
    the first-order section is about seven times closer to the body than the prismatic
    station (1.6e-3 against 1.2e-2 of the largest stress, at 400 elements along the span)."""
    from anisotropic_section_model.thin_walled.section_analysis import T_RATE

    base, rates, _ = _layup(SectionMesh.rectangle(0.3, 0.1, 8, 4, CARBON))
    theta0 = np.array(base.theta)

    def mesh_at(x):
        return dataclasses.replace(base, theta=list(theta0 + x * rates))

    length, n_el = 2.0, 400
    F_L = np.array([1e4, 2e3, 1e3, 3e3, 5e3, 1e3])
    xs, U = _steered_body(mesh_at, length, n_el, F_L)
    k = n_el // 2
    hx = xs[1] - xs[0]
    F = F_L + (xs[k] - length) * (T_RATE @ F_L)
    first = SolidSectionAnalysis(mesh_at(xs[k]), angle_rates=rates)
    prismatic = SolidSectionAnalysis(mesh_at(xs[k]))
    g, gd = first.T @ U[k], first.T @ (U[k + 1] - U[k - 1]) / (2 * hx)
    body = np.array([p.C @ (p.B @ g[p.dofs] + p.Nx @ gd[p.dofs]) for p in prismatic._points])
    err = {name: np.abs(np.array([q.stress for q in an.point_stresses(F)]) - body).max() / np.abs(body).max()
           for name, an in (("first", first), ("prismatic", prismatic))}
    assert err["first"] < 2.5e-3
    assert err["first"] < 0.2 * err["prismatic"]
