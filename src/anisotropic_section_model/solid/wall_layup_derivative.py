# anisotropic_section_model/solid/wall_layup_derivative.py
"""Layup derivatives of sections on shear-deformable walls (``solid.WallMesh``, R8 section 3.21).

A ply's thickness moves the faces of its wall, and with them the plies' heights, the laws of the
corners and joints the wall meets, the ends of the walls that stand on it, and a curved wall's
thickening. Each derivative here is the five-point central difference of the output on the walls
built anew with the ply changed (``WallMesh.with_ply_change``)::

    dX = (X(-2h) - 8 X(-h) + 8 X(h) - X(2h)) / 12 h

A section on walls has some hundred unknowns, so four solves cost less than one on a 2D mesh.

The functions stand behind those of the 2D meshes (``solid_section_derivative``,
``point_stress_derivative``, ``hygrothermal_derivative``, ``section_load_derivative``,
``spectrum_derivative``, ``mode_basis_derivative``, ``end_zone_derivative``), which hand a
``WallMesh`` over to them, and return the same. Modes and fields are first turned to the station's
own, as those derivatives hold them: a mode's norm and phase, a basis' decaying fields as near as
they can be in the area metric.
"""

from __future__ import annotations

from typing import Any, Callable, Dict, Iterable, List, Sequence

import numpy as np
import numpy.typing as npt

from laminate_constitutive_model import bond_matrix_3d

from anisotropic_section_model.solid.end_zone_derivative import EndZoneDerivative
from anisotropic_section_model.solid.wall_mesh import WallMesh

__all__ = ["on_walls"]

Array = npt.NDArray[np.float64]

#: the steps of the differences: degrees of angle and of tilt (a mode basis' fields can turn by much of
#: themselves in a degree), and the share of a ply's thickness
_STEPS = {"angle": 0.05, "tilt": 0.05, "thickness": 3e-4}
#: the points of the difference, in steps, and their weights
_AT = (-2, -1, 1, 2)
_WEIGHTS = (1.0 / 12.0, -8.0 / 12.0, 8.0 / 12.0, -1.0 / 12.0)


def on_walls(an, param) -> bool:
    """Whether ``an`` is a section on shear-deformable walls that holds the ply of ``param``."""
    mesh = an.mesh
    return isinstance(mesh, WallMesh) and (param.laminate_id, param.ply) in (mesh.plies or ())


def _rebuilt(an, mesh: WallMesh):
    """``an`` on another mesh of the same walls."""
    from anisotropic_section_model.solid.section_analysis import SolidSectionAnalysis

    return SolidSectionAnalysis(mesh, initial_curvature=an.initial_curvature, taper_rates=an.taper_rates,
                                taper_accelerations=an.taper_accelerations, taper_order=an.taper_order,
                                angle_rates=an.angle_rates, stiffness_rates=an.stiffness_rates,
                                loss_stiffness_rates=an.loss_stiffness_rates, wall_rates=an.wall_rates)


class _Difference:
    """The sections of a difference for one parameter: ``of(f)`` is the derivative of ``f(an)``."""

    def __init__(self, an, param) -> None:
        self.step = _STEPS[param.kind]
        if param.kind == "thickness":
            laminate = an.mesh.made_from[1][param.laminate_id] if an.mesh.made_from else None
            self.step *= laminate.lcm_plies[param.ply].thickness if laminate is not None else 1.0
        self.sections = [_rebuilt(an, an.mesh.with_ply_change(param, k * self.step)) for k in _AT]

    def __call__(self, values: Sequence[Any]) -> Any:
        """The derivative from the ``values`` on the four sections: arrays, or dicts of them."""
        first = values[0]
        if isinstance(first, dict):
            return {k: self([v[k] for v in values]) for k in first}
        if first is None:
            return None
        return sum((w * np.asarray(v) for w, v in zip(_WEIGHTS, values)), 0.0 * np.asarray(first)) / self.step

    def of(self, f: Callable[[Any], Any]) -> Any:
        return self([f(an) for an in self.sections])


def _difference(an, param) -> _Difference:
    """The sections of a parameter's difference, kept with ``an``: several outputs share them."""
    kept = an.__dict__.setdefault("_ply_differences", {})
    if param not in kept:
        kept.clear()                                              # those of one parameter at a time
        kept[param] = _Difference(an, param)
    return kept[param]


def _to_material(an, stresses: Iterable[Array]) -> Array:
    """Stresses (6, ...) in section axes at the points of ``an``, in each point's material axes."""
    from anisotropic_section_model.solid.section_analysis import material_axes

    mesh = an.mesh
    return np.array([np.linalg.solve(bond_matrix_3d(material_axes(mesh.theta[p.element], p.alpha, mesh.tilt_of(p.element))), s)
                     for p, s in zip(an._points, stresses)])


def _mass_integrals(an) -> Dict[str, float]:
    m = an.mass_properties
    return {"m": m["m"], "my": m["m"] * m["y_m"], "mz": m["m"] * m["z_m"], "yy": m["I_yy"], "zz": m["I_zz"], "yz": m["I_yz"]}


def section(an, param, benscoter: bool, geometric: bool):
    """``solid_section_derivative`` in the engine frame."""
    from anisotropic_section_model.solid.layup_sensitivity import SectionDerivative, _mass_matrix_of

    d = _difference(an, param)
    points = d.of(lambda a: a.axial_points)
    mass = {k: float(v) for k, v in d.of(_mass_integrals).items()}
    return SectionDerivative(param, d.of(lambda a: a._solution["flexibility"]), d.of(lambda a: a._stiffness), mass, _mass_matrix_of(mass),
                             d.of(lambda a: a._benscoter[0]) if benscoter else None,
                             float(d.of(lambda a: a._benscoter[1])) if benscoter else 0.0, d.of(lambda a: a.geometric_terms) if geometric else None,
                             points[:, 2], 0.0, axial_positions=points[:, :2] if param.kind == "thickness" else None,
                             damping=d.of(lambda a: a._damping) if an.has_damping else None)


def point_stresses(an, param) -> Array:
    """``point_stress_derivative``: (points, 6, 6)."""
    def values(a):
        s = a._solution
        return _to_material(a, [p.C @ a._phi(p, s["P0"], s["W0"], s["W1"]) for p in a._points])

    return np.asarray(_difference(an, param).of(values))


def hygrothermal(an, load, param):
    """``hygrothermal_derivative``."""
    from anisotropic_section_model.solid.hygrothermal_derivative import HygrothermalDerivative

    def values(a):
        r = a.hygrothermal(load)
        at = a.point_stresses(hygrothermal=r)
        return {"psi": r.free_strains, "F": r.forces, "g": r.warping, "free": r.free_strain_points,
                "s": np.array([q.stress for q in at]), "m": np.array([q.stress_material for q in at])}

    v = _difference(an, param).of(values)
    return HygrothermalDerivative(v["psi"], v["F"], v["g"], v["free"], v["s"], v["m"])


def load_response(an, load, param, dload):
    """``section_load_derivative``: the load's nodal forces held but for ``dload``."""
    from anisotropic_section_model.solid.section_loads import SectionLoads
    from anisotropic_section_model.solid.section_loads_derivative import LoadResponseDerivative

    d = _difference(an, param)
    values = []
    for a, k in zip(d.sections, _AT):
        r = SectionLoads(a).response(load if dload is None else load + (k * d.step) * dload)
        s = np.array([row[3] for row in r.stresses])
        values.append({"F": r.force_rate, "psi": r.strain_offset, "u": r.displacement, "s": s, "m": _to_material(a, s)})
    v = d(values)
    return LoadResponseDerivative(v["F"], v["psi"], v["u"], v["s"], v["m"])


def _nearest(lams: Iterable[complex], found: Sequence[complex]) -> List[int]:
    """The place in ``found`` of each of ``lams``: the nearest one not yet taken."""
    left, out = list(range(len(found))), []
    for lam in lams:
        i = min(left, key=lambda k: abs(found[k] - lam))
        left.remove(i)
        out.append(i)
    return out


def spectrum(spec, param):
    """``spectrum_derivative``."""
    from anisotropic_section_model.solid.spectrum import SectionSpectrum
    from anisotropic_section_model.solid.spectrum_derivative import SpectrumDerivative, _area

    an = spec.tapered if spec.tapered is not None else spec.analysis
    base = spec.modes
    A = _area(spec.analysis)
    first = ("lam_rate", "lam_shift", "transport") if spec.tapered is not None else ()

    def values(a):
        # one mode more, so that a pair at the end of the list does not swap out of it
        found = SectionSpectrum(a, n_modes=spec.n_modes + 2, shift=spec.shift, omega=spec.omega, spin=spec.spin,
                                prestress=spec.prestress, turning=spec.turning).modes
        found = [found[i] for i in _nearest([m.lam for m in base], [m.lam for m in found])]
        phi = []
        for m, m0 in zip(found, base):
            c = np.vdot(m0.phi, A @ m.phi.ravel())
            phi.append(m.phi * np.conj(c) / abs(c))
        return {"lam": np.array([m.lam for m in found]), "phi": np.array(phi),
                **{k: np.array([getattr(m, k) for m in found]) for k in first}}

    return SpectrumDerivative(**_difference(an, param).of(values))


def mode_basis(an, param, kind: str, n_modes: int, loads, geometric: bool, prestress_loads):
    """``mode_basis_derivative``."""
    from anisotropic_section_model.solid.mode_basis import _Operators, solid_mode_basis
    from anisotropic_section_model.solid.mode_basis_derivative import ModeBasisDerivative

    def basis(a):
        return solid_mode_basis(a, kind, n_modes, loads=loads, geometric=geometric, prestress_loads=prestress_loads)

    b0 = basis(an)
    n = b0.mass.shape[0]
    metric = _Operators(an).metric
    turned = [i for i, label in enumerate(b0.labels) if label.kind == "decaying"]

    def values(a):
        b = basis(a)
        Q = np.eye(n)
        if turned:
            W, _, V = np.linalg.svd(b.fields[:, turned].T @ (metric @ b0.fields[:, turned]))
            Q[np.ix_(turned, turned)] = W @ V
        Q2 = np.kron(np.eye(2), Q)

        def both(X):
            return None if X is None else Q2.T @ X @ Q2

        def blocks(J):
            return None if J is None else np.einsum("ai,klab,bj->klij", Q, J, Q)

        return {"stiffness": both(b.stiffness), "mass": Q.T @ b.mass @ Q, "fields": b.fields @ Q, "mass_blocks": blocks(b.mass_blocks),
                "damping": both(b.damping), "loads": {k: Q2.T @ v for k, v in b.loads.items()},
                "stiffness_rate": both(b.stiffness_rate), "mass_rate": None if b.mass_rate is None else Q.T @ b.mass_rate @ Q,
                "load_rates": {k: Q2.T @ v for k, v in b.load_rates.items()}, "mass_blocks_rate": blocks(b.mass_blocks_rate),
                "geometric": None if b.geometric is None else np.array([both(G) for G in b.geometric]),
                "load_geometric": {k: both(v) for k, v in b.load_geometric.items()}}

    return ModeBasisDerivative(**_difference(an, param).of(values))


class WallEndZoneDerivative(EndZoneDerivative):
    """An ``EndZoneDerivative`` whose stresses at any ``x`` are differences of the zones'."""

    def __init__(self, zone, param) -> None:
        from anisotropic_section_model.solid.hygrothermal import HygrothermalEndZone

        d = _difference(zone.analysis, param)
        zones = [HygrothermalEndZone(a, zone.response.load, n_modes=zone.lams.size, end=zone.end, side=zone.side) for a in d.sections]
        size = zone.amplitudes
        shares = [z._sigma_modes * z.amplitudes for z in zones]
        order = [_nearest(zone.lams, list(z.lams)) for z in zones]
        with np.errstate(divide="ignore", invalid="ignore"):          # the modes' shares, on the zone's own amplitudes
            d_modes = np.where(size == 0.0, 0.0, d([s[..., i] for s, i in zip(shares, order)]) / size)
        super().__init__(zone, d([z.lams[i] for z, i in zip(zones, order)]), size, d([z._sigma_T for z in zones]), zone._sigma_modes,
                         d_modes, np.zeros_like(size), d([z.rigid for z in zones]))
        object.__setattr__(self, "_zones", (d, zones))

    def point_stresses(self, x: float) -> Array:
        d, zones = self.__dict__["_zones"]
        return np.asarray(d([z.point_stresses(x) for z in zones]), dtype=np.float64)

