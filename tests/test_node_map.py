"""The solid engine reads a section's unknowns only through its mesh's ``NodeMap``.

A mesh whose free unknowns are turned among themselves (any orthogonal mix of the axial ones,
and any of the in-plane ones) is the same section written on other unknowns, with no nodal row
that holds an unknown. Every result must stay the same; code that still counts on three
unknowns per node, or on rows of the nodal field, fails here.
"""

import dataclasses

import numpy as np
import pytest
import scipy.sparse as sp
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid.mode_basis import solid_mode_basis
from anisotropic_section_model.solid.mode_basis_derivative import mode_basis_derivative
from anisotropic_section_model.solid.node_map import NodeMap
from anisotropic_section_model.solid.section_loads import SectionLoad, SectionLoads
from anisotropic_section_model.solid.section_loads_derivative import section_load_derivative
from anisotropic_section_model.solid.spectrum import SectionSpectrum
from anisotropic_section_model.solid.layup_sensitivity import solid_section_derivative
from anisotropic_section_model.thin_walled.layup_sensitivity import LayupParameter

CARBON = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0),
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
PARAMETER = LayupParameter(1, 0, "angle")


class TurnedMesh(SectionMesh):
    """The same mesh with its free unknowns turned among themselves."""

    def node_map(self) -> NodeMap:
        plain = super().node_map()
        rng = np.random.default_rng(3)
        Q = np.zeros((plain.n_free, plain.n_free))
        for part in (plain.axial, plain.in_plane):
            Q[np.ix_(part, part)] = np.linalg.qr(rng.standard_normal((part.size, part.size)))[0]
        own = sp.csr_matrix((np.ones(plain.n_free), (np.arange(plain.n_free), plain.rows)),
                            shape=(plain.n_free, plain.n_full))
        return NodeMap(sp.csr_matrix(plain.T @ Q), plain.axial, plain.in_plane, left=sp.csr_matrix(Q.T @ own),
                       index=plain.index)


def _mesh(cls):
    m = SectionMesh.rectangle(0.3, 0.1, 4, 2, CARBON, theta=30.0)
    return cls(**{f.name: getattr(m, f.name) for f in dataclasses.fields(m)} | {"plies": [(1, 0)] * len(m.elements)})


GEOMETRIES = {"straight": (None, 0.0), "curved and twisted": ((0.8, -1.0, 0.5), 0.0), "tapered": (None, 0.1)}


@pytest.fixture(scope="module", params=list(GEOMETRIES))
def pair(request):
    k, taper = GEOMETRIES[request.param]
    out = []
    for cls in (SectionMesh, TurnedMesh):
        mesh = _mesh(cls)
        V = taper * mesh.nodes * np.array([1.0, -0.5]) if taper else None
        out.append(SolidSectionAnalysis(mesh, initial_curvature=k, taper_rates=V))
    return out


def _close(a, b, rtol=1e-8):
    a, b = np.asarray(a), np.asarray(b)
    np.testing.assert_allclose(b, a, rtol=0, atol=rtol * np.abs(a).max())


def test_section_and_benscoter_stiffness(pair):
    a, b = pair
    _close(a.stiffness, b.stiffness)
    _close(a.benscoter_stiffness, b.benscoter_stiffness)
    _close([s.stress for s in a.point_stresses(forces=np.ones(6))], [s.stress for s in b.point_stresses(forces=np.ones(6))])


def test_spectrum_and_mode_bases(pair):
    a, b = pair
    sa, sb = (SectionSpectrum(an, n_modes=4) for an in pair)
    _close([m.lam for m in sa.modes], [m.lam for m in sb.modes], 1e-7)
    _close(sa.cut_on_frequencies(3), sb.cut_on_frequencies(3), 1e-7)
    _close(solid_mode_basis(a, "beam").stiffness, solid_mode_basis(b, "beam").stiffness)
    _close(np.linalg.eigvalsh(solid_mode_basis(a, "spectral", 2).mass),
           np.linalg.eigvalsh(solid_mode_basis(b, "spectral", 2).mass), 1e-7)


def test_distributed_and_thermal_loads(pair):
    out = []
    for an in pair:
        kw = {}
        if an.taper_rates is not None:
            kw["taper_rates"] = an.taper_rates
        if any(an.initial_curvature):
            kw["initial_curvature"] = an.initial_curvature
        load = SectionLoad.gravity(an.mesh, (0.0, 0.0, -9.81), **kw)
        r = SectionLoads(an).response(load)
        out.append((r.strain_offset, r.displacement, [s[-1] for s in r.stresses],
                    an.hygrothermal(HygrothermalState(delta_temperature=100.0)).free_strains,
                    section_load_derivative(an, load, PARAMETER).stresses))
    for x, y in zip(*out):
        _close(x, y, 1e-6)


def test_layup_derivatives(pair):
    a, b = (solid_section_derivative(an, PARAMETER, benscoter=True) for an in pair)
    _close(a.stiffness, b.stiffness, 1e-7)
    _close(a.benscoter_stiffness, b.benscoter_stiffness, 1e-7)
    a, b = (mode_basis_derivative(an, PARAMETER, "beam") for an in pair)
    _close(a.stiffness, b.stiffness, 1e-6)


def test_a_map_needs_one_way_back():
    plain = _mesh(SectionMesh).node_map()
    with pytest.raises(ValueError, match="left inverse"):
        NodeMap(plain.T, plain.axial, plain.in_plane)
