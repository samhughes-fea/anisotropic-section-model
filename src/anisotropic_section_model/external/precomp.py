"""PreComp, through WISDEM: the inputs of a blade section, the run, and its stiffnesses.

PreComp (Bir, NREL/TP-500-38929, 2006) is a thin-wall section code: it measures each wall
inward from the outer surface, stacks every lamina at its full thickness and returns
EA, the flap and edge bending stiffnesses, GJ, the centres and the mass. The bending
stiffnesses are about the centroid of the two surfaces alone, webs left out, which is not the
tension centre of a section with webs. WISDEM ships it as ``wisdem.precomp`` (Apache-2.0). This adapter takes a section as
plain inputs (:class:`PrecompSection`), calls WISDEM's ``properties`` and returns the
numbers with the WISDEM version that made them (:class:`PrecompResult`).

Optional: nothing in ASM imports this module, and WISDEM is not a dependency
(``pip install wisdem``). :func:`precomp_available` says whether it can run here.

Axes are PreComp's: x flapwise (towards the suction side) and y chordwise (aft positive),
both from the pitch axis; lengths in metres; angles in degrees.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import List, Optional, Sequence, Tuple

import numpy as np

__all__ = ["PrecompMaterial", "PrecompLamina", "PrecompSurface", "PrecompWeb", "PrecompSection",
           "PrecompResult", "precomp_available", "precomp_version", "run_precomp",
           "aerofoil_nodes"]


@dataclass(frozen=True)
class PrecompMaterial:
    """In-plane orthotropic constants PreComp takes (Pa, kg/m^3)."""

    E1: float
    E2: float
    G12: float
    nu12: float
    rho: float


@dataclass(frozen=True)
class PrecompLamina:
    """One lamina: ``material`` is an index into ``PrecompSection.materials`` (from 0);
    ``thickness`` is the ply thickness, repeated ``n_plies`` times; ``angle`` in degrees."""

    material: int
    thickness: float
    angle: float = 0.0
    n_plies: int = 1


@dataclass(frozen=True)
class PrecompSurface:
    """One surface (upper or lower): sector boundaries along the chord, from 0 (leading edge)
    to 1 (trailing edge), and each sector's laminae from the outer surface inward."""

    boundaries: Sequence[float]
    sectors: Sequence[Sequence[PrecompLamina]]

    def __post_init__(self) -> None:
        if len(self.boundaries) != len(self.sectors) + 1:
            raise ValueError("a surface needs one more boundary than sectors")
        if self.boundaries[0] != 0.0 or self.boundaries[-1] != 1.0:
            raise ValueError("sector boundaries run from 0 (leading edge) to 1 (trailing edge)")


@dataclass(frozen=True)
class PrecompWeb:
    """A straight web at ``position`` (fraction of the chord), its laminae from left to right."""

    position: float
    laminae: Sequence[PrecompLamina]


@dataclass(frozen=True)
class PrecompSection:
    """A section as PreComp takes it.

    ``xnode``, ``ynode`` are the aerofoil in chord fractions, from the leading edge round the
    upper surface to the trailing edge and back along the lower one (:func:`aerofoil_nodes`
    builds them from the two surfaces). ``le_loc`` is the pitch axis as a fraction of the
    chord aft of the leading edge. PreComp takes at most two webs here."""

    chord: float
    le_loc: float
    xnode: Sequence[float]
    ynode: Sequence[float]
    materials: Sequence[PrecompMaterial]
    upper: PrecompSurface
    lower: PrecompSurface
    webs: Sequence[PrecompWeb] = field(default_factory=tuple)
    twist: float = 0.0
    twist_rate: float = 0.0


@dataclass(frozen=True)
class PrecompResult:
    """PreComp's section properties (SI units, PreComp's axes) and the program that made them.

    ``x_sc, y_sc`` are what WISDEM returns as the shear centre. That value is the
    modulus-weighted centroid of PreComp's first pass (``q11ya / eabar`` in
    ``precomp.properties``), so it sits within about a millimetre of the tension centre
    ``x_tc, y_tc``. It is not a shear centre: on a two-web blade section the solid
    section's shear centre is centimetres away (worked example 46). PreComp's GJ is that of
    the outer cell alone; it leaves out the webs.

    ``EI_flap``, ``EI_edge`` and ``EI_flap_edge`` are about ``x_sc, y_sc``, the surfaces'
    centroid without the webs, not about ``x_tc, y_tc`` (verification V8)."""

    EA: float
    EI_flap: float
    EI_edge: float
    EI_flap_edge: float
    GJ: float
    x_sc: float
    y_sc: float
    x_tc: float
    y_tc: float
    x_cg: float
    y_cg: float
    mass: float
    area: float
    program_version: str


def aerofoil_nodes(upper: np.ndarray, lower: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
    """PreComp's node order from the two surfaces, each given leading edge first as (n, 2) in
    chord fractions and sharing the leading-edge point; a closed trailing edge is not repeated."""
    upper, lower = np.asarray(upper, float), np.asarray(lower, float)
    if not np.allclose(upper[0], lower[0]):
        raise ValueError("the two surfaces must start at the same leading-edge point")
    x = np.concatenate([upper[:, 0], lower[1:, 0][::-1]])
    y = np.concatenate([upper[:, 1], lower[1:, 1][::-1]])
    if np.hypot(*(upper[-1] - lower[-1])) < 1e-12:
        x, y = x[:-1], y[:-1]
    return x, y


def precomp_available() -> bool:
    """Whether WISDEM's PreComp can be imported here."""
    try:
        from wisdem.precomp import properties  # noqa: F401
    except ImportError:
        return False
    return True


def precomp_version() -> Optional[str]:
    """The WISDEM version that carries PreComp, or ``None`` when it is not installed."""
    try:
        import wisdem
    except ImportError:
        return None
    return str(getattr(wisdem, "__version__", "unknown"))


def _flatten(surface_or_webs: Sequence[Sequence[PrecompLamina]]):
    n_lam = [len(s) for s in surface_or_webs]
    flat: List[PrecompLamina] = [lam for s in surface_or_webs for lam in s]
    return (n_lam, [lam.n_plies for lam in flat], [lam.thickness for lam in flat],
            [lam.angle for lam in flat], [lam.material + 1 for lam in flat])


def run_precomp(section: PrecompSection) -> PrecompResult:
    """Run PreComp on ``section``. Raises ``ImportError`` when WISDEM is not installed."""
    from wisdem.precomp import properties

    if len(section.webs) > 2:
        raise ValueError("PreComp takes at most two webs here")
    m = section.materials
    surfaces = []
    for s in (section.upper, section.lower):
        surfaces.append([list(s.boundaries), *_flatten(s.sectors)])
    if section.webs:
        web_inputs = [[w.position for w in section.webs], *_flatten([w.laminae for w in section.webs])]
    else:
        web_inputs = [[0], [0], [0], [0], [0], [0]]
    out = properties.properties(
        section.chord, section.twist, section.twist_rate, section.le_loc,
        np.asarray(section.xnode, float), np.asarray(section.ynode, float),
        [x.E1 for x in m], [x.E2 for x in m], [x.G12 for x in m], [x.nu12 for x in m], [x.rho for x in m],
        *surfaces[0], *surfaces[1], len(section.webs), *web_inputs)
    (eif, eil, gj, ea, eifl, _sf, _sl, _sft, _slt, _sat, x_sc, y_sc, x_tc, y_tc, mass, area, _iflap,
     _ilag, _tw, x_cg, y_cg) = (float(np.squeeze(v)) for v in out)
    return PrecompResult(EA=ea, EI_flap=eif, EI_edge=eil, EI_flap_edge=eifl, GJ=gj, x_sc=x_sc, y_sc=y_sc,
                         x_tc=x_tc, y_tc=y_tc, x_cg=x_cg, y_cg=y_cg, mass=mass, area=area,
                         program_version=f"WISDEM {precomp_version()}")
