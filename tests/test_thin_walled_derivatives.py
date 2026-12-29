"""Layup derivatives of the thin-walled engine (B3.5 of the parity plan, R8 sections 3.17-3.19).

Each output the thin-walled engine gives is checked against a five-point difference of
rebuilt sections, for a ply's angle and thickness on a box with two laminates:

- the 6 x 6 stiffness and the mass of straight, curved, twisted and curved-and-twisted
  sections (the ring model's tangent solve, R8.23);
- the free beam of a uniform and a linear temperature field, both wall laws (R8.24), and
  the contract field that carries it;
- the GBT stiffness, mass and geometric tensors with Kirchhoff and Mindlin walls (R8.25),
  the modes' bases aligned to the base section's (a GBT beam does not see a change of basis
  within the kept modes).
"""

from __future__ import annotations

import numpy as np
import pytest
from laminate_constitutive_model import HygrothermalProperties, HygrothermalState

from anisotropic_section_model.section_analysis import _FIELD_MAPS, SectionAnalysis
from anisotropic_section_model.thin_walled import MidlineGeometry, MidlineWall, ThinWalledSectionAnalysis, WallLaminate
from anisotropic_section_model.thin_walled.cross_section_modes import CrossSectionModes
from anisotropic_section_model.thin_walled.hygrothermal import LinearSectionField
from anisotropic_section_model.thin_walled.hygrothermal_derivative import hygrothermal_derivative
from anisotropic_section_model.thin_walled.laminate import card_from_constants, make_ply
from anisotropic_section_model.thin_walled.layup_sensitivity import (LayupParameter, _engine_gbt_section_derivative,
                                                                     _engine_section_derivative, section_derivative)

CFRP = card_from_constants(135e9, 10e9, 5e9, 0.3, 5e9, 3.8e9, rho=1550.0,
                           hygrothermal=HygrothermalProperties(-0.5e-6, 30e-6))
GLASS = card_from_constants(E1=39e9, E2=8.6e9, G12=3.8e9, nu12=0.28, G13=3.8e9, G23=3.0e9, rho=1900.0)
FOAM = card_from_constants(E1=105e6, E2=105e6, G12=40e6, nu12=0.31, G13=40e6, G23=40e6, rho=100.0)
#: (card, thickness, angle) per ply of each laminate: laminate 1 on the flanges, 2 on the webs
COMPOSITE = {1: [(CFRP, 1e-3, 30.0), (CFRP, 1e-3, -30.0), (CFRP, 1e-3, 0.0), (CFRP, 1e-3, 60.0)],
             2: [(CFRP, 1e-3, 45.0), (CFRP, 1e-3, -45.0), (CFRP, 1.5e-3, 0.0)]}
UNBALANCED = {1: [(CFRP, 4e-3, 20.0)], 2: [(CFRP, 2e-3, 45.0), (CFRP, 1.5e-3, 0.0)]}
SANDWICH = {1: [(GLASS, 0.7e-3, 0.0), (GLASS, 0.7e-3, 45.0), (FOAM, 10e-3, 0.0), (GLASS, 0.7e-3, -30.0)],
            2: [(GLASS, 1e-3, 30.0), (GLASS, 1e-3, -30.0)]}
#: initial rates in the engine's order (k_X, k_Y, k_Z of frame B)
GEOMETRIES = {"straight": None, "curved": (0.0, -1.0, 0.5), "twisted": (0.8, 0.0, 0.0),
              "curved and twisted": (0.3, -1.0, 0.8)}
PARAMETERS = {"flange angle": (LayupParameter(1, 1, "angle"), 0.02),
              "flange thickness": (LayupParameter(1, 2, "thickness"), 1e-6),
              "web thickness": (LayupParameter(2, 0, "thickness"), 1e-6),
              "flange thickness, outer face held": (LayupParameter(1, 2, "thickness", "top"), 1e-6),
              "web thickness, inner face held": (LayupParameter(2, 0, "thickness", "bottom"), 1e-6)}


def _box(n_sub=2):
    return MidlineGeometry({1: (-0.15, -0.1), 2: (0.15, -0.1), 3: (0.15, 0.1), 4: (-0.15, 0.1)},
                           [MidlineWall(w, w, w % 4 + 1, 1 if w in (1, 3) else 2) for w in range(1, 5)])


def _ellipse(n=16):
    """A curved wall in ``n`` straight pieces, of one laminate above and another below."""
    a = 2.0 * np.pi * np.arange(n) / n
    return MidlineGeometry({i: (0.15 * np.cos(v), 0.1 * np.sin(v)) for i, v in enumerate(a)},
                           [MidlineWall(i, i, (i + 1) % n, 1 if i < n // 2 else 2) for i in range(n)])


def _laminates(plies, param=None, h=0.0, offset=0.0):
    out = {}
    for lid, stack in plies.items():
        rows = []
        for j, (card, t, a) in enumerate(stack):
            hit = param is not None and param.laminate_id == lid and param.ply == j
            rows.append(make_ply(card, t + (h if hit and param.kind == "thickness" else 0.0),
                                 a + (h if hit and param.kind == "angle" else 0.0)))
        out[lid] = WallLaminate(rows, offset=offset)
        if param is not None and param.laminate_id == lid and param.kind == "thickness":
            grown = {"mid-plane": 0.0, "top": -0.5 * h, "bottom": 0.5 * h}[param.fixed_surface]
            out[lid] = WallLaminate(rows, offset=offset + grown)
    return out


def _analysis(param=None, h=0.0, plies=COMPOSITE, offset=0.0, section=None, **kw):
    return ThinWalledSectionAnalysis(section or _box(), _laminates(plies, param, h, offset), **kw)


def _five_point(values, h):
    return (values[0] - 8.0 * values[1] + 8.0 * values[2] - values[3]) / (12.0 * h)


def _close(d, fd, rtol):
    d, fd = np.asarray(d, dtype=float), np.asarray(fd, dtype=float)
    scale = np.abs(fd).max()
    assert scale > 0.0
    assert np.abs(d - fd).max() <= rtol * scale, np.abs(d - fd).max() / scale


def _mass(an):
    mp = an.mass_properties
    return np.array([mp["m"], mp["m"] * mp["y_m"], mp["m"] * mp["z_m"], mp["I_yy"], mp["I_zz"], mp["I_yz"]])


@pytest.mark.parametrize("parameter", sorted(PARAMETERS))
@pytest.mark.parametrize("geometry", sorted(GEOMETRIES))
def test_stiffness_and_mass_on_every_geometry(geometry, parameter):
    param, h = PARAMETERS[parameter]
    k = GEOMETRIES[geometry]
    d = _engine_section_derivative(_analysis(initial_curvature=k), param)
    rebuilt = [_analysis(param, s * h, initial_curvature=k) for s in (-2, -1, 1, 2)]
    _close(d.stiffness, _five_point([a.stiffness for a in rebuilt], h), 1e-6)
    _close(d.flexibility, _five_point([a.flexibility for a in rebuilt], h), 1e-6)
    dm = d.mass
    if param.kind == "thickness":
        _close([dm["m"], dm["my"], dm["mz"], dm["yy"], dm["zz"], dm["yz"]],
               _five_point([_mass(a) for a in rebuilt], h), 1e-8)
    else:
        assert all(v == 0.0 for v in dm.values())


def test_curved_derivative_in_frame_b_and_refusals():
    an = _analysis(initial_curvature=GEOMETRIES["curved and twisted"])
    param = PARAMETERS["flange thickness"][0]
    d = section_derivative(an, param)
    np.testing.assert_allclose(d.stiffness, _FIELD_MAPS["stiffness"](_engine_section_derivative(an, param).stiffness,
                                                                      True))
    assert d.warping_fields is None and d.beam_strains is None
    with pytest.raises(ValueError, match="Benscoter"):
        section_derivative(an, param, benscoter=True)
    with pytest.raises(ValueError, match="second-order"):
        section_derivative(an, param, geometric=True)


LOADS = {"uniform": HygrothermalState(delta_temperature=100.0), "linear": LinearSectionField(50.0, (300.0, -800.0))}


@pytest.mark.parametrize("hoop", ["deformable", "free", "restrained"])
@pytest.mark.parametrize("parameter", sorted(PARAMETERS))
@pytest.mark.parametrize("load", sorted(LOADS))
def test_thermal_free_beam(load, parameter, hoop):
    param, h = PARAMETERS[parameter]
    d = hygrothermal_derivative(_analysis(hoop=hoop), LOADS[load], param)
    rebuilt = [_analysis(param, s * h, hoop=hoop).hygrothermal(LOADS[load]) for s in (-2, -1, 1, 2)]
    _close(d.free_strains, _five_point([r.free_strains for r in rebuilt], h), 1e-8)
    _close(d.forces, _five_point([r.forces for r in rebuilt], h), 1e-8)


@pytest.mark.parametrize("hoop", ["deformable", "free", "restrained"])
def test_thermal_derivative_whatever_the_signs_of_the_singular_vectors(hoop, monkeypatch):
    """The warping constraint's derivative holds for any signs LAPACK gives its basis (TW-004)."""
    svd, rng = np.linalg.svd, np.random.default_rng(0)

    def turned(a, **kw):
        U, s, Vt = svd(a, **kw)
        sign = rng.choice([-1.0, 1.0], len(s))
        return U * sign, s, Vt * sign[:, None]

    monkeypatch.setattr(np.linalg, "svd", turned)
    for parameter in ("flange thickness", "web thickness"):
        for _ in range(3):
            test_thermal_free_beam("linear", parameter, hoop)


def test_thermal_contract_field():
    """``section_derivative(hygrothermal=)`` fills the field that ``section_analysis_derivative``
    passes on, in frame B, matching the station's own field."""
    from anisotropic_section_model.thin_walled.layup_sensitivity import section_analysis_derivative

    param, h = PARAMETERS["flange thickness"]
    loads = {"hot": LOADS["linear"]}
    an = _analysis()
    sa = SectionAnalysis.from_thin_walled(an, hygrothermal=loads)
    dsa = section_analysis_derivative(sa, section_derivative(an, param, hygrothermal=loads))
    rebuilt = [SectionAnalysis.from_thin_walled(_analysis(param, s * h), hygrothermal=loads).hygrothermal["hot"]
               for s in (-2, -1, 1, 2)]
    for f in ("free_strains", "forces"):
        _close(getattr(dsa.hygrothermal["hot"], f), _five_point([getattr(r, f) for r in rebuilt], h), 1e-8)


GBT_MODES = 3


def _sv_warping(modes):
    """The Saint-Venant warping span less its rigid part (``_warping_derivative``'s ``D``)."""
    an = modes.analysis
    A = modes._axial_warping_stiffness
    sol = an._solution
    W = np.hstack([sol["W0"], sol["W1"]])
    U, sv, _ = np.linalg.svd(an._rigid_modes, full_matrices=False)
    Q = U[:, sv > 1e-12 * sv[0]]
    return W - Q @ np.linalg.solve(Q.T @ A @ Q, Q.T @ A @ W)


def _gbt_values(modes, base=None):
    """The GBT matrices, with the kept modes in the base section's basis: ``X0^T C0 X`` and the
    Saint-Venant warping's coefficients held, as the derivative holds them."""
    if base is not None:
        X0, C0 = base._modes[1][:, :GBT_MODES], base._frame_matrices["C"]
        lam, X = modes._modes
        X = X.copy()
        X[:, :GBT_MODES] = X[:, :GBT_MODES] @ np.linalg.solve(X0.T @ C0 @ X[:, :GBT_MODES], X0.T @ C0 @ X0)
        modes.__dict__["_modes"] = (lam, X)
        Om, n_sv, mu = base._warping_basis
        T, *_ = np.linalg.lstsq(_sv_warping(base), Om[:, :n_sv], rcond=None)
        modes.__dict__["_warping_basis"] = (_sv_warping(modes) @ T, n_sv, mu[:n_sv])
    TX, TY = modes.geometric_tensor(GBT_MODES, 0)
    return [modes.stiffness(GBT_MODES, 0), modes.mass(GBT_MODES, 0), TX, TY]


@pytest.mark.parametrize("parameter", sorted(PARAMETERS))
@pytest.mark.parametrize("theory", ["kirchhoff", "mindlin"])
def test_gbt_matrices(theory, parameter):
    """A foam-cored flange: Mindlin walls' interpolation moves with the ring's shear stiffness
    (LCM's ``transverse_shear_derivatives``)."""
    param, h = PARAMETERS[parameter]
    if param.laminate_id == 1 and param.kind == "thickness":
        param = LayupParameter(1, 2, "thickness", param.fixed_surface)       # the foam core
    _check_gbt(theory, param, h, SANDWICH)


@pytest.mark.parametrize("parameter", ["flange angle", "flange thickness", "web thickness"])
def test_gbt_matrices_of_walls_off_their_lines(parameter):
    """The walls' twist under a lag of the warping amplitudes is large there (D6 GB-015)."""
    param, h = PARAMETERS[parameter]
    _check_gbt("kirchhoff", param, h, COMPOSITE, offset=0.02)


@pytest.mark.parametrize("parameter", ["flange angle", "flange thickness", "web thickness"])
def test_gbt_matrices_of_unbalanced_walls(parameter):
    """An axial force warps such a section too, and the warping of a twist is a combination of others (R5 section 3.15)."""
    param, h = PARAMETERS[parameter]
    if param.kind == "thickness":
        param = LayupParameter(param.laminate_id, 0, "thickness", param.fixed_surface)
    _check_gbt("kirchhoff", param if param.kind == "thickness" else LayupParameter(1, 0, "angle"), h, UNBALANCED, offset=-0.005)


@pytest.mark.parametrize("offset", [0.0, 0.01])
@pytest.mark.parametrize("parameter", ["flange angle", "flange thickness"])
def test_gbt_matrices_of_a_curved_wall_in_pieces(parameter, offset):
    """There the walls' twist goes with the shear of the torsional warping, which the ply moves, and with where the laminate is."""
    param, h = PARAMETERS[parameter]
    _check_gbt("kirchhoff", param, h, COMPOSITE, section=_ellipse(), n_sub=1, offset=offset)


def test_a_flat_strip_has_no_gbt_derivative():
    """It carries no shear force across itself. Before, the derivative was a wrong number."""
    strip = MidlineGeometry({1: (-0.3, 0.0), 2: (0.1, 0.0), 3: (0.3, 0.0)}, [MidlineWall(1, 1, 2, 1), MidlineWall(2, 2, 3, 1)])
    base = CrossSectionModes(ThinWalledSectionAnalysis(strip, {1: WallLaminate([make_ply(CFRP, 0.004, 20.0)])}, hoop="restrained"))
    param = LayupParameter(1, 0, "angle")
    with pytest.raises(ValueError, match="flat strip"):
        _engine_gbt_section_derivative(base, _engine_section_derivative(base.analysis, param), 0, 0)


def _check_gbt(theory, param, h, plies, offset=0.0, section=None, n_sub=3):
    kw = dict(plies=plies, hoop="restrained", n_sub=n_sub, offset=offset, section=section)
    base = CrossSectionModes(_analysis(**kw), theory)
    d = _engine_section_derivative(base.analysis, param)
    dK, dM, (dTX, dTY) = _engine_gbt_section_derivative(base, d, GBT_MODES, 0)
    rebuilt = [_gbt_values(CrossSectionModes(_analysis(param, s * h, **kw), theory), base) for s in (-2, -1, 1, 2)]
    for value, i in ((dK, 0), (dM, 1), (dTX, 2), (dTY, 3)):
        _close(value, _five_point([r[i] for r in rebuilt], h), 1e-6)


def _check(param=None, h=0.0, hoop="free"):
    from anisotropic_section_model.ply_failure import material_strength
    from anisotropic_section_model.section_strength import SectionStrength

    strength = material_strength(Xt=1.5e9, Xc=1.2e9, Yt=50e6, Yc=200e6, S12=80e6)
    return SectionStrength.from_thin_walled(_analysis(param, h, hoop=hoop), strength, points_per_wall=3,
                                            loads=LOADS)


@pytest.mark.parametrize("hoop", ["deformable", "free", "restrained"])
@pytest.mark.parametrize("parameter", sorted(PARAMETERS))
def test_superposed_thermal_ply_stresses(parameter, hoop):
    """A thin-walled check's thermal load blocks (ply stresses of the free beam, interlaminar
    ones included) against rebuilt checks: the sampling heights keep their fraction through
    their ply, as the check's own derivative does."""
    param, h = PARAMETERS[parameter]
    d = _check(hoop=hoop).load_influence_derivative(param)
    rebuilt = [_check(param, s * h, hoop)._load_influence for s in (-2, -1, 1, 2)]
    for name in LOADS:
        fd = _five_point([r[name] for r in rebuilt], h)
        # interlaminar stresses come from an s stencil of the rebuilt fields: round-off 1e-6
        _close(d[name][:, [0, 1, 5]], fd[:, [0, 1, 5]], 1e-7)
        _close(d[name], fd, 1e-5)


def test_superposed_thermal_exposure_derivative():
    """``SectionStrength.derivative(loads=)`` of a thin-walled check against rebuilt checks."""
    param, h = PARAMETERS["flange thickness"]
    forces, loads = np.array([2e3, 1e4, -3e3, 5e5, 2e3, -1e3]), {"uniform": 1.0, "linear": 0.5}
    d = _check().derivative(param, forces, loads=loads)
    rebuilt = [_check(param, s * h).evaluate(forces, loads=loads) for s in (-2, -1, 1, 2)]
    _close(d.d_stress, _five_point([r.stress for r in rebuilt], h), 1e-5)
    for c in d.d_exposures:
        _close(d.d_exposures[c], _five_point([r.exposures[c] for r in rebuilt], h), 1e-5)
