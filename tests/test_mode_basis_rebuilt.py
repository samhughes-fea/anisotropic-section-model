"""Mode bases of tapered sections for a beam that takes a basis at each station
(``solid_mode_basis(description="rebuilt")``, R5 section 3.15; bug SM-024).

- a rigid motion of the beam strains nothing (a carried basis' frozen station strains it);
- along a span, one basis per element gives the response of the whole tapered body (every
  nodal motion of the section kept along the beam), which carried and prismatic bases miss;
- ``fields_rate`` is the change of the bases that ``align_mode_basis`` continues from
  station to station;
- stresses, load vectors and geometric terms hold the same strain as the stiffness;
- the section contract in frame B, and the refusals.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState, StrengthProperties3D

from anisotropic_section_model import SECTION_API_VERSION
from anisotropic_section_model.mode_basis_alignment import align_mode_basis
from anisotropic_section_model.section_analysis import SectionAnalysis
from anisotropic_section_model.section_strength import SectionStrength
from anisotropic_section_model.solid import SectionMesh, SolidMaterial, SolidSectionAnalysis
from anisotropic_section_model.solid import mode_basis as mode_basis_module
from anisotropic_section_model.solid import section_dynamics as dyn
from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, WallLaminate
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply

CARBON = dataclasses.replace(SolidMaterial.transversely_isotropic(140e9, 10e9, 5e9, 0.3, 3.5e9, rho=1500.0),
                             hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
CURVED = (0.5, -1.0, 0.8)


@pytest.fixture(scope="module")
def block():
    return SectionMesh.rectangle(0.3, 0.1, 6, 3, CARBON, theta=30.0)


def _rates(mesh, scale=0.2):
    """A taper that is not a similarity: the two sides shrink at different rates, and shear."""
    y, z = mesh.nodes.T
    return scale * np.column_stack([0.15 * y, -0.3 * z + 0.05 * y])


def _rigid_states(basis):
    """``[q'; q]`` (2n, 6) of the rigid motions of the beam: no beam strain, no other field."""
    n = basis.n
    S = basis.beam_strain_map()
    keep = np.r_[0:6, n:n + 6]
    _, _, Vt = np.linalg.svd(S[:, keep])
    out = np.zeros((2 * n, 6))
    out[keep] = Vt[6:].T
    return out


@pytest.mark.parametrize("curvature", [None, CURVED])
@pytest.mark.parametrize("kind, modes", [("beam", 0), ("spectral", 4), ("solid_gbt", 2)])
def test_a_rigid_motion_strains_nothing(block, kind, modes, curvature):
    an = SolidSectionAnalysis(block, taper_rates=_rates(block), initial_curvature=curvature)
    basis = solid_mode_basis(an, kind, modes, description="rebuilt")
    R = _rigid_states(basis)
    scale = np.abs(basis.stiffness[:6, :6]).max()
    assert np.abs(basis.stiffness @ R).max() < 1e-10 * scale
    assert np.linalg.eigvalsh(basis.stiffness).min() > -1e-10 * scale
    carried = solid_mode_basis(an, kind, modes)
    assert np.abs(carried.stiffness @ R).max() > 1e-3 * scale


def _box():
    G = 70e9 / 2.6
    lam = WallLaminate([make_ply(card_from_constants(70e9, 70e9, G, 0.3, G, G, 2700.0), 2e-3, 0.0)])
    pts = {1: (-0.15, -0.06), 2: (0.15, -0.06), 3: (0.15, 0.06), 4: (-0.15, 0.06)}
    walls = [MidlineWall(k, k, k % 4 + 1, 1) for k in pts]
    return SectionMesh.from_thin_walled(MidlineGeometry(pts, walls), {1: lam}, elements_along=2)


def _strain_rows(n, h):
    """``[q'; q]`` at the middle of a two-node element of length ``h``."""
    one = sp.identity(n)
    return sp.bmat([[-one / h, one / h], [0.5 * one, 0.5 * one]]).tocsr()


def _tip_flexibility(stiffnesses, h, tip):
    """Flexibility (6, 6) of a cantilever at its rigid tip section, one stiffness (2n, 2n) on
    ``[q'; q]`` per element: every field held at the root, ``q = tip a`` at the end."""
    n, n_el = stiffnesses[0].shape[0] // 2, len(stiffnesses)
    B = _strain_rows(n, h)
    K = sp.csr_matrix((n * (n_el + 1),) * 2)
    for e, k in enumerate(stiffnesses):
        ke = (h * B.T @ sp.csr_matrix(k) @ B).tocoo()
        K = K + sp.csr_matrix((ke.data, (ke.row + n * e, ke.col + n * e)), shape=K.shape)
    inner = sp.identity(n * (n_el - 1))
    Z = sp.vstack([sp.csr_matrix((n, inner.shape[0] + 6)), sp.block_diag([inner, sp.csr_matrix(tip)])]).tocsc()
    F = np.zeros((Z.shape[1], 6))
    F[-6:] = np.eye(6)
    return spla.splu((Z.T @ K @ Z).tocsc()).solve(F)[-6:]


def test_along_a_span_it_is_the_tapered_body():
    """A 4 m cantilever box whose depth falls by 4 %/m. The reference keeps every nodal
    motion of the section along the beam (each station's exact operators on the nodes, which
    follow the material), on the same span mesh. Every beam here is a little stiff at the
    clamped root (0.3 to 0.5 %, prismatic or not)."""
    base, length, n_el, slope = _box(), 4.0, 8, -0.04
    h = length / n_el
    V = base.nodes * [0.0, slope]
    whole = []
    sections = {"rebuilt": [], "carried": [], "prismatic": []}
    last = {}
    for x in (np.arange(n_el) + 0.5) * h - 0.5 * length:
        mesh = dataclasses.replace(base, nodes=base.nodes * [1.0, 1.0 + slope * x])
        an = SolidSectionAnalysis(mesh, taper_rates=V)
        ops, T = _Operators(an).full, an.T
        xx, xs, ss = (T.T @ ops[k] @ T for k in ("xx", "xs", "ss"))
        whole.append(sp.bmat([[xx, xs], [xs.T, ss]]))
        for name in sections:
            section = SolidSectionAnalysis(mesh) if name == "prismatic" else an
            basis = solid_mode_basis(section, "solid_gbt", 2,
                                     description="rebuilt" if name == "rebuilt" else "carried")
            if name in last:
                basis, info = align_mode_basis(last[name], basis)
                assert info["match"] > 0.99
            last[name] = basis
            sections[name].append(basis.stiffness)
    end = SolidSectionAnalysis(dataclasses.replace(base, nodes=base.nodes * [1.0, 1.0 + 0.5 * slope * length]))
    ref = _tip_flexibility(whole, h, end.node_map.restrict(end._full_modes))
    n = last["rebuilt"].n
    error = {name: np.diag(_tip_flexibility(K, h, np.eye(n)[:, :6])) / np.diag(ref) - 1.0
             for name, K in sections.items()}
    assert np.abs(error["rebuilt"]).max() < 0.007
    assert abs(error["rebuilt"][3]) < 0.003                         # torsion
    assert error["prismatic"][3] > 0.015                            # the taper's distortion left out
    assert np.abs(error["carried"][[2, 4]]).min() > 0.08            # flap: spurious strain


@pytest.mark.parametrize("kind, modes", [("beam", 0), ("spectral", 4), ("solid_gbt", 2)])
def test_the_fields_rate_is_that_of_aligned_neighbours(block, kind, modes):
    V = _rates(block)
    an = SolidSectionAnalysis(block, taper_rates=V)
    basis = solid_mode_basis(an, kind, modes, description="rebuilt")
    h = 0.01
    ahead, behind = (align_mode_basis(basis, solid_mode_basis(SolidSectionAnalysis(
        dataclasses.replace(block, nodes=block.nodes + s * V)), kind, modes))[0].fields for s in (h, -h))
    rate = (ahead - behind) / (2.0 * h)
    assert np.abs(rate - basis.fields_rate).max() < 5e-3 * np.abs(basis.fields_rate).max()


def test_stresses_and_loads_hold_the_same_strain(block):
    """The energy of the recovered stresses is the stiffness', a thermal load's vector is the
    work of its eigenstress, and a rigid motion is free of both."""
    hot = HygrothermalState(delta_temperature=50.0)
    an = SolidSectionAnalysis(block, taper_rates=_rates(block))
    basis = solid_mode_basis(an, "spectral", 4, loads={"hot": hot}, description="rebuilt")
    sig = dyn.mode_stresses(an, basis.fields, basis.fields_rate)
    strain = np.array([np.linalg.solve(p.C, s) for p, s in zip(an._points, sig)])
    w = np.array([p.weight for p in an._points])
    K = np.einsum("p,pia,pib->ab", w, strain, sig)
    assert np.abs(K - basis.stiffness).max() < 1e-10 * np.abs(K).max()
    state = np.random.default_rng(0).standard_normal(2 * basis.n)
    points = np.array([p.stress for p in an.point_stresses(mode_basis=basis, modes=state)])
    assert np.abs(points - sig @ state).max() < 1e-10 * np.abs(points).max()
    eps_T = an.hygrothermal(hot).free_strain_points
    f = np.einsum("p,pia,pi->a", w, sig, eps_T)
    assert np.abs(f - basis.loads["hot"]).max() < 1e-9 * np.abs(f).max()
    R = _rigid_states(basis)
    assert np.abs(basis.loads["hot"] @ R).max() < 1e-9 * np.abs(f).max()
    check = SectionStrength.from_solid(an, StrengthProperties3D(Xt=1500e6, Xc=900e6, Yt=27e6, Yc=200e6, S12=80e6),
                                       mode_basis=basis)
    assert np.abs(check._mode_influence @ R).max() < 1e-9 * np.abs(check._mode_influence).max()


def test_the_geometric_terms_count_the_fields_rate(block):
    """Under a rigid rotation about the axis nothing changes along the beam, so a prestress
    does ``1/2 int (sigma_yy + sigma_zz) dA`` of second-order work: no axial stress in it."""
    an = SolidSectionAnalysis(block, taper_rates=_rates(block))
    basis = solid_mode_basis(an, geometric_tensor=True, geometric=True, brazier=True, description="rebuilt")
    n = basis.n
    sig = dyn.mode_stresses(an, basis.fields, basis.fields_rate)
    w = np.array([p.weight for p in an._points])
    want = np.einsum("p,pa->a", w, sig[:, 1] + sig[:, 2])
    got = basis.geometric_tensor[:, n + 3, n + 3]
    scale = np.abs(np.einsum("p,pa->a", w, sig[:, 0])).max()
    assert np.abs(got - want).max() < 1e-10 * scale
    # a rigid motion is free of stress, so it prestresses nothing
    R = _rigid_states(basis)
    assert np.abs(np.einsum("iab,ir->rab", basis.geometric_tensor, R)).max() < 1e-9 * np.abs(basis.geometric_tensor).max()
    assert np.abs(basis.brazier[0] @ R).max() < 1e-9 * np.abs(basis.brazier[0]).max()


def test_the_contract_carries_it_in_frame_b(block):
    assert SECTION_API_VERSION >= (3, 23)
    an = SolidSectionAnalysis(block, taper_rates=_rates(block))
    engine = solid_mode_basis(an, description="rebuilt")
    sa = SectionAnalysis.from_solid(an, mode_basis="beam", mode_basis_description="rebuilt")
    basis = sa.mode_basis
    assert (basis.frame, basis.description, engine.frame) == ("B", "rebuilt", "engine")
    assert basis.stiffness_rate is None and basis.mass_rate is None and basis.reach is None
    assert basis.mass_blocks_rate is None and basis.load_rates == {}
    # the fields, their rates and the stiffness still go together in the new frame
    ops = _Operators(an).full
    K = mode_basis_module._projected(ops["xx"], ops["xs"], ops["ss"], basis.fields, basis.fields_rate)
    assert np.abs(K - basis.stiffness).max() < 1e-12 * np.abs(K).max()
    assert SectionAnalysis.from_solid(an, mode_basis="beam").mode_basis.description == "carried"


def test_on_a_prismatic_section_the_descriptions_agree(block):
    an = SolidSectionAnalysis(block)
    carried, rebuilt = (solid_mode_basis(an, description=d) for d in mode_basis_module.DESCRIPTIONS)
    assert rebuilt.fields_rate is None
    assert np.array_equal(carried.stiffness, rebuilt.stiffness)


def test_refusals(block, monkeypatch):
    an = SolidSectionAnalysis(block, taper_rates=_rates(block))
    with pytest.raises(ValueError, match="unknown description"):
        solid_mode_basis(an, description="moved")
    with pytest.raises(ValueError, match="need a mode_basis"):
        SectionAnalysis.from_solid(an, mode_basis_description="rebuilt")
    monkeypatch.setattr(mode_basis_module, "_MIN_COSINE", 1.1)
    with pytest.raises(ValueError, match="does not continue along the taper"):
        solid_mode_basis(an, description="rebuilt")
