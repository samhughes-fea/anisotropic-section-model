"""Lateral loads and body forces on a section of a curved or twisted beam (P6c).

``SectionLoads`` on a ``SolidSectionAnalysis`` solved with ``initial_curvature``: the load
solution runs on the curved operators and the central space of ``SectionSpectrum``
(``central_generator``); ``SectionLoad`` takes the same ``initial_curvature`` so its forces
are per unit length of the reference axis (the metric ``sqrt(g)``, and the twist's tilt of
the lateral surface).

- A thick ring under internal pressure (nu = 0) against Lame: the response plus the
  central state of the ring's hoop force and moment is Lame's state, to the mesh.
- A pressurised tube with a pretwist is the same body as without it: the same strain
  offsets and stresses.
- Beam equilibrium ``F' = -r`` on a section curved and twisted at once, for pressure,
  gravity and centrifugal loads.
"""

import numpy as np
import pytest

from anisotropic_section_model.solid.material import SolidMaterial
from anisotropic_section_model.solid.mesh import SectionMesh
from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis
from anisotropic_section_model.solid.section_loads import SectionLoad, SectionLoads
from anisotropic_section_model.solid.structured import Patch, structured_mesh

UNIT = SolidMaterial.isotropic(1.0, 0.0, 1.0)


@pytest.mark.parametrize("R, tol", [(2.0, 1e-3), (10.0, 1e-5)])
def test_pressurised_thick_ring_is_lames(R, tol):
    h, p = 1.0, 1.0
    a, b = R - h / 2, R + h / 2
    mesh = SectionMesh.rectangle(1.0, h, 2, 16, UNIT)
    curvature = (0.0, -1.0 / R, 0.0)            # frame B: k_Y = -1/R puts the centre at z = -R
    an = SolidSectionAnalysis(mesh, initial_curvature=curvature)
    load = SectionLoad.pressure(mesh, p, where=lambda y, z: z < -0.49 * h, initial_curvature=curvature)
    res = SectionLoads(an).response(load)
    np.testing.assert_allclose(res.force_rate, -res.resultant, atol=1e-12 * p)
    A, B = p * a * a / (b * b - a * a), p * a * a * b * b / (b * b - a * a)

    def hoop(r):
        return A + B / r ** 2

    def radial(r):
        return A - B / r ** 2

    zg, wg = np.polynomial.legendre.leggauss(30)
    zz, ww = 0.5 * h * zg, 0.5 * h * wg
    forces = np.array([(ww * hoop(R + zz)).sum(), (ww * zz * hoop(R + zz)).sum(), 0, 0, 0, 0])
    assert forces[0] == pytest.approx(p * a)    # the hoop force carries the pressure
    central = an.point_stresses(forces)
    err = max(np.abs(s + c.stress - np.array([hoop(R + z), 0, radial(R + z), 0, 0, 0])).max()
              for (_, _, z, s), c in zip(res.stresses, central))
    assert err < tol * hoop(a)


def _annulus(a, b, mat, n_theta=32, n_r=4):
    patch = Patch(lambda u, v: ((a + v * (b - a)) * np.cos(-2 * np.pi * u), (a + v * (b - a)) * np.sin(-2 * np.pi * u)),
                  n_theta, n_r, lambda u, v: (1, 0.0))
    return structured_mesh([patch], {1: mat}, "Q8")


def test_pressurised_tube_with_a_pretwist_is_the_same_tube():
    mesh = _annulus(0.6, 1.0, SolidMaterial.isotropic(1.0, 0.3, 1.0))

    def inner(y, z):
        return y * y + z * z < 0.8 ** 2

    out = []
    for curvature in (None, (0.0, 0.0, 0.4)):
        an = SolidSectionAnalysis(mesh, initial_curvature=curvature)
        out.append(SectionLoads(an).response(SectionLoad.pressure(mesh, 1.0, where=inner,
                                                                  initial_curvature=curvature)))
    straight, twisted = out
    assert straight.strain_offset[0] < -0.3          # the tube shortens by Poisson
    np.testing.assert_allclose(twisted.strain_offset, straight.strain_offset, atol=1e-8)
    assert max(np.abs(a[3] - b[3]).max() for a, b in zip(twisted.stresses, straight.stresses)) < 1e-4


def test_equilibrium_on_a_curved_and_twisted_section():
    mat = SolidMaterial(140.0, 10.0, 10.0, 5.0, 5.0, 3.5, 0.3, 0.3, 0.4, rho=1.5)
    mesh = SectionMesh.rectangle(0.3, 0.1, 8, 4, mat, theta=30.0, centre=(0.02, -0.01))
    curvature = (0.4, -0.3, 0.5)
    an = SolidSectionAnalysis(mesh, initial_curvature=curvature)
    loads = SectionLoads(an)
    for load in (SectionLoad.pressure(mesh, 1.0, where=lambda y, z: z > 0, initial_curvature=curvature),
                 SectionLoad.gravity(mesh, (0.0, 0.0, -9.81), initial_curvature=curvature),
                 SectionLoad.centrifugal(mesh, 2.0, (0.0, 0.0, 1.0), radius=3.0, initial_curvature=curvature)):
        res = loads.response(load)
        r = res.resultant
        assert np.abs(res.force_rate + r).max() <= 1e-9 * np.abs(r).max()


def test_twist_inclines_the_pressure():
    """On a twisted beam the lateral surface is helical: a pressure on a flat face off the
    axis has an axial part ``k1 (y t_y + z t_z)`` per unit arc, which straight sections lack."""
    mesh = SectionMesh.rectangle(0.3, 0.1, 6, 2, UNIT)
    top = SectionLoad.pressure(mesh, 1.0, where=lambda y, z: z > 0.04)
    twisted = SectionLoad.pressure(mesh, 1.0, where=lambda y, z: z > 0.04, initial_curvature=(0.0, 0.0, 0.5))
    assert top.force[:, 0].sum() == 0.0
    # sum over the top face of k1 (y t_y + z t_z) with t = -e_y: odd in y, so no net axial force
    assert abs(twisted.force[:, 0].sum()) < 1e-14
    assert np.abs(twisted.force[:, 0]).max() > 1e-4
