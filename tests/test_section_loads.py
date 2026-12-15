"""Load-dependent solutions of a 2D section (``solid.SectionLoads``, P4, #218).

Closed forms: Lamé's thick tube under internal pressure, Timoshenko and Goodier's beam under
a uniform edge load (plane stress) and a thick cylinder spinning about its own axis.
"""

from __future__ import annotations

import numpy as np
import pytest

from anisotropic_section_model.solid import (SectionLoad, SectionLoads, SectionMesh, SolidMaterial,
                                             SolidSectionAnalysis)
from anisotropic_section_model.solid.section_loads import boundary_edges
from anisotropic_section_model.solid.structured import arc_patch, structured_mesh

CFRP = SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0)


def _tube(a, b, material, n_around=64, n_through=4):
    return structured_mesh([arc_patch((0.0, 0.0), a, b, 0.0, 2 * np.pi, n_around, n_through, lambda u, v: (1, 0.0))],
                           {1: material})


def _polar(sxx, srr, stt, y, z):
    r = np.hypot(y, z)
    c, s = y / r, z / r
    return np.array([sxx, srr * c * c + stt * s * s, srr * s * s + stt * c * c, (srr - stt) * c * s, 0.0, 0.0])


def test_central_states_have_psi_equal_s_f():
    """Beam strains defined by work reproduce the 6 x 6 on every central state, shears too."""
    an = SolidSectionAnalysis(SectionMesh.rectangle(0.1, 0.04, 8, 4, CFRP, theta=30.0))
    sl = SectionLoads(an)
    V = sl._spectrum.central_basis
    psi, F = sl._strain_map @ V, sl._force_map @ V
    assert np.abs(psi - an.flexibility @ F).max() < 1e-10 * np.abs(psi).max()


def test_lame_tube_under_internal_pressure():
    a, b, E, nu, p = 0.08, 0.1, 70e9, 0.3, 1e6
    mesh = _tube(a, b, SolidMaterial.isotropic(E, nu))
    r = SectionLoads(SolidSectionAnalysis(mesh)).response(
        SectionLoad.pressure(mesh, p, where=lambda y, z: np.hypot(y, z) < 0.5 * (a + b)))
    A, B = p * a * a / (b * b - a * a), p * a * a * b * b / (b * b - a * a)
    assert r.strain_offset[0] == pytest.approx(-2 * nu * A / E, rel=1e-9)          # open ends
    assert np.abs(r.strain_offset[1:]).max() < 1e-5 * abs(r.strain_offset[0])      # bending [1/m], shear, twist
    err = max(np.abs(s - _polar(0.0, A - B / (y * y + z * z), A + B / (y * y + z * z), y, z)).max()
              for _, y, z, s in r.stresses)
    assert err < 1e-2 * p
    assert np.abs(r.resultant).max() < 1e-8 * p * a


def test_timoshenko_goodier_beam_under_a_uniform_load():
    """A thin strip (plane stress) loaded by q on its edge y = -c, at the section with no force."""
    E, nu, q, c, t = 200e9, 0.3, 1e6, 0.1, 0.002
    mesh = SectionMesh.rectangle(2 * c, t, 40, 1, SolidMaterial.isotropic(E, nu))
    r = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.pressure(mesh, q, where=lambda y, z: y < -0.99 * c))
    I = 2 * c ** 3 / 3

    def sx(y):
        return q / (2 * I) * (2 / 3 * y ** 3 - 2 / 5 * c * c * y)

    def sy(y):
        return -q / (2 * I) * (y ** 3 / 3 - c * c * y + 2 / 3 * c ** 3)

    for _, y, _, s in r.stresses:
        assert s[0] == pytest.approx(sx(y), abs=1e-3 * q)
        assert s[1] == pytest.approx(sy(y), abs=1e-3 * q)
    yy = np.linspace(-c, c, 20001)
    eps = (sx(yy) - nu * sy(yy)) / E
    assert r.strain_offset[0] == pytest.approx(np.trapezoid(eps, yy) / (2 * c), rel=1e-6)    # nu q / 2E
    assert r.strain_offset[2] == pytest.approx(-np.trapezoid(eps * yy, yy) / I, rel=1e-5)
    assert r.resultant[3] == pytest.approx(q * t, rel=1e-12)
    assert np.abs(r.force_rate + r.resultant).max() < 1e-10 * q * t


def test_spinning_thick_cylinder_with_free_ends():
    a, b, E, nu, rho, w = 0.05, 0.1, 70e9, 0.3, 2700.0, 300.0
    mesh = _tube(a, b, SolidMaterial.isotropic(E, nu, rho), n_through=8)
    r = SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad.centrifugal(mesh, w, axis=(1.0, 0.0, 0.0)))
    k = rho * w * w / (8 * (1 - nu))
    eps = -nu * rho * w * w * (a * a + b * b) / (2 * E)
    assert r.strain_offset[0] == pytest.approx(eps, rel=1e-6)
    peak = k * ((3 - 2 * nu) * (2 * b * b + a * a) - (1 + 2 * nu) * a * a)        # hoop stress at r = a
    for _, y, z, s in r.stresses:
        r2 = y * y + z * z
        srr = k * (3 - 2 * nu) * (a * a + b * b - a * a * b * b / r2 - r2)
        stt = k * ((3 - 2 * nu) * (a * a + b * b + a * a * b * b / r2) - (1 + 2 * nu) * r2)
        assert np.abs(s - _polar(nu * (srr + stt) + E * eps, srr, stt, y, z)).max() < 5e-3 * peak


@pytest.mark.parametrize("kind", ["centrifugal", "gravity", "pressure"])
def test_equilibrium_and_the_offset_along_the_beam(kind):
    """``F' = T F - r`` at x = 0, and ``psi - S F`` constant along a uniformly loaded beam."""
    mesh = SectionMesh.rectangle(0.2, 0.05, 12, 4, CFRP, theta=30.0)
    an = SolidSectionAnalysis(mesh)
    sl = SectionLoads(an)
    load = {"centrifugal": SectionLoad.centrifugal(mesh, 1.0, axis=(0.0, 0.0, 1.0), radius=10.0),
            "gravity": SectionLoad.gravity(mesh, (0.0, -9.81, 0.0)),
            "pressure": SectionLoad.pressure(mesh, 1e4, where=lambda y, z: z > 0.02)}[kind]
    r = sl.response(load)
    assert np.abs(r.force_rate + r.resultant).max() < 1e-10 * np.abs(r.resultant).max()
    sol = sl._solve(load)
    offsets = [sl._strain_map @ sl._state(sol, xi) - an.flexibility @ (sl._force_map @ sl._state(sol, xi))
               for xi in (0.0, 0.5, 2.0)]
    scale = np.abs(offsets[0]).max()
    tol = 1e-6 if kind == "centrifugal" else 1e-9           # the centrifugal load grows along the beam
    for o in offsets[1:]:
        assert np.abs(o - offsets[0]).max() < tol * scale
    assert np.abs(r.strain_offset - offsets[0]).max() < 1e-9 * scale


def test_load_vectors():
    mesh = SectionMesh.rectangle(0.2, 0.05, 4, 2, SolidMaterial.isotropic(70e9, 0.3, 2700.0))
    assert len(boundary_edges(mesh)) == 2 * (4 + 2)
    whole = SectionLoad.pressure(mesh, 1e5)
    assert np.abs(whole.force.sum(axis=0)).max() < 1e-9                       # a closed outline
    top = SectionLoad.pressure(mesh, 1e5, where=lambda y, z: z > 0.02)
    assert top.force.sum(axis=0) == pytest.approx([0.0, 0.0, -1e5 * 0.2])
    g = SectionLoad.gravity(mesh, (0.0, 0.0, -9.81))
    assert g.force[:, 2].sum() == pytest.approx(-2700.0 * 9.81 * 0.01)
    cf = SectionLoad.centrifugal(mesh, 2.0, axis=(0.0, 0.0, 1.0), radius=5.0)
    assert cf.force[:, 0].sum() == pytest.approx(2700.0 * 4.0 * 5.0 * 0.01)
    assert cf.rate[:, 0].sum() == pytest.approx(2700.0 * 4.0 * 0.01)
    both = 2.0 * (g + cf)
    assert both.force == pytest.approx(2.0 * (g.force + cf.force))


def test_wrong_loads_are_refused():
    mesh = SectionMesh.rectangle(0.1, 0.04, 4, 2, CFRP)
    with pytest.raises(ValueError, match="nodes"):
        SectionLoads(SolidSectionAnalysis(mesh, taper_rates=np.full(mesh.nodes.shape, 0.01))).response(
            SectionLoad(np.zeros((3, 3))))
    with pytest.raises(ValueError, match="taper_rates"):
        SectionLoad.gravity(mesh, (0.0, 0.0, -9.81), taper_rates=np.zeros((3, 2)))
    with pytest.raises(ValueError, match="nodes"):
        SectionLoads(SolidSectionAnalysis(mesh)).response(SectionLoad(np.zeros((3, 3))))
